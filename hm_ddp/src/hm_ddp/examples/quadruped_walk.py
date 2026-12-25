"""ANYmal C walks 1 m without being told which feet step or when (experimental).

1. ``search``: at every 40 ms, simulate random joint motions and random steps for 0.4 s, and
   follow the best one. This finds a walk, but with sliding feet and jerky motion.
2. ``sketch``: read the step times and footholds off that walk. A foot that was dragged gets extra steps.
3. ``refine``: HM-DDP solves for the whole motion, with friction made stiffer in stages.

Some seeds fail. With several ``--seeds``, the valid walk that slides least is kept.
"""

import argparse
import time

import mujoco
import numpy as np
from mujoco import rollout
from scipy.ndimage import gaussian_filter1d

from hm_ddp import HMDDP, MujocoCPU, Options, Problem
from hm_ddp.examples.systems import FEET, FOOTPRINT, LEG_TORQUE, LEGS, anymal, anymal_spec, bounds, settle, stance
from hm_ddp.examples.video import add_geom, save_video
from hm_ddp.statespace import StateSpace

DISTANCE, SPEED = 1.0, 0.25  # m, m/s
RADIUS = 0.027  # height of a foot's centre when it stands
KP, KD = 100.0, 4.0  # joint controller of the search
WINDOW, KNOTS, EVERY = 40, 4, 4  # steps simulated, knots of a random motion, steps followed
ELITE, ROUNDS, SPREAD = 10, 2, 0.35
# (impratio, steps per phase to try). Stiffer friction from the start takes far longer.
STAGES = ((10, (2,)), (30, (8, 4, 2)), (45, (8, 4)))
REACH = 0.1  # m; walks whose footholds are further out of reach are not refined
COLORS = ((0.9, 0.2, 0.2, 1), (0.2, 0.4, 0.9, 1), (0.95, 0.6, 0.1, 1), (0.2, 0.7, 0.3, 1))


def start():
    """The standing state, the torques that hold it and the foot positions."""
    m = anymal()
    return settle(m, stance(m, [0, 0, 0.5, 1, 0, 0, 0], FOOTPRINT, LEGS))


def smooth(s):
    s = np.clip(s, 0, 1)
    return s * s * (3 - 2 * s)


def foot_positions(model, xs):
    d, ids, out = mujoco.MjData(model), [model.geom(f).id for f in FEET], []
    for x in xs:
        d.qpos[:] = x[: model.nq]
        mujoco.mj_kinematics(model, d)
        out.append(d.geom_xpos[ids].copy())
    return np.array(out)


def sliding(model, xs):
    """Metres that each foot moves along the floor while it touches it."""
    feet = foot_positions(model, xs)
    down = feet[..., 2] < RADIUS
    step = np.linalg.norm(np.diff(feet[..., :2], axis=0), axis=-1)
    return (step * (down[1:] & down[:-1])).sum(0)


class Search:
    def __init__(self, samples=1024, threads=4):
        self.samples, self.threads = samples, threads
        self.x0, hold, self.feet = start()
        spec = anymal_spec()
        for f in FEET:
            for kind in (mujoco.mjtSensor.mjSENS_FRAMEPOS, mujoco.mjtSensor.mjSENS_FRAMELINVEL):
                spec.add_sensor(type=kind, objtype=mujoco.mjtObj.mjOBJ_GEOM, objname=f)
        m = self.model = spec.compile()
        m.opt.impratio = 100
        # joint position controllers in place of the torque motors
        m.actuator_gainprm[:, 0], m.actuator_biastype[:] = KP, mujoco.mjtBias.mjBIAS_AFFINE
        m.actuator_biasprm[:, 1], m.actuator_biasprm[:, 2] = -KP, -KD
        m.actuator_forcelimited[:], m.actuator_forcerange[:] = 1, [-LEG_TORQUE, LEG_TORQUE]
        self.sag = hold / KP
        self.rest = self.x0[7:19].copy()
        self.stand = self.rest + self.sag  # targets that keep it standing
        self.data = [mujoco.MjData(m) for _ in range(threads)]
        self.nstate = mujoco.mj_stateSize(m, mujoco.mjtState.mjSTATE_FULLPHYSICS)
        at = np.arange(WINDOW) * (KNOTS - 1) / WINDOW
        self.shape = np.maximum(0, 1 - np.abs(at[:, None] - np.arange(KNOTS)))
        # joint motion for a small foot motion, at the standing pose
        d, J, self.inverse = mujoco.MjData(m), np.zeros((3, m.nv)), []
        d.qpos[:] = self.x0[:19]
        mujoco.mj_forward(m, d)
        for i, f in enumerate(FEET):
            mujoco.mj_jacGeom(m, d, J, None, m.geom(f).id)
            self.inverse.append(np.linalg.inv(J[:, 6 + 3 * i : 9 + 3 * i]))

    def simulate(self, pool, x, us):
        full = np.zeros((len(us), self.nstate))
        full[:, 1 : 1 + len(x)] = x
        out, sensors = pool.rollout(self.model, self.data, full, us)
        return out[:, :, 1 : 1 + len(x)], sensors.reshape(*sensors.shape[:2], 4, 2, 3)

    def cost(self, xs, sensors, x):
        x0, goal = self.x0, self.x0[0] + DISTANCE
        want = np.minimum(x[0] + SPEED * np.arange(1, WINDOW + 1) * 0.01, goal)
        c = 20 * (xs[..., 0] - want) ** 2 + 20 * xs[..., 1] ** 2 + 60 * (xs[..., 2] - x0[2]) ** 2
        c = c + 20 * (xs[..., 4:7] ** 2).sum(-1) + 0.5 * ((xs[..., 7:19] - self.rest) ** 2).sum(-1)
        c = c + 2 * ((xs[..., 19] - np.where(want < goal, SPEED, 0)) ** 2 + xs[..., 20] ** 2)
        c = c + 0.3 * xs[..., 21] ** 2 + 0.1 * (xs[..., 22:25] ** 2).sum(-1) + 0.0005 * (xs[..., 25:] ** 2).sum(-1)
        # feet: no motion near the floor, under the hips, and no higher than 10 cm
        height = sensors[..., 0, 2] - RADIUS
        speed = np.sqrt((sensors[..., 1, :2] ** 2).sum(-1) + 0.03**2) - 0.03
        c = c + 6 * (speed * np.exp(-np.maximum(height, 0) / 0.02)).sum(-1)
        off = sensors[..., 0, :2] - self.feet[:, :2] - np.stack([want - x0[0], 0 * want], -1)[None, :, None]
        c = c + 60 * (off**2).sum((-1, -2)) + 100 * (np.maximum(height - 0.1, 0) ** 2).sum(-1)
        c[:, -1] *= 5
        return np.nan_to_num(c.mean(-1), nan=np.inf)

    def random_steps(self, rng, x, n):
        """Joint motions for random steps of random legs, with a random drift of the trunk."""
        t = np.arange(1, WINDOW + 1)[None, :, None]
        on = rng.random((n, 1, 4)) < rng.choice([0, 0.25, 0.5, 0.5], size=(n, 1, 1))
        now = foot_positions(self.model, [x])[0, :, :2]
        # half of the samples step only with the foot that is furthest behind
        behind = np.argmin((now - self.feet[:, :2])[:, 0])
        on[rng.random(n) < 0.5] = np.arange(4) == behind
        begin = rng.uniform(-10, WINDOW * 0.7, (n, 1, 4))
        together = rng.random((n, 1, 1)) < 0.5
        begin = np.where(together, begin[..., :1], begin)
        s = np.clip((t - begin) / rng.uniform(15, 35, (n, 1, 1)), 0, 1)
        land = rng.normal(size=(n, 1, 4, 2)) * [0.2, 0.2 / 3]
        ahead = min(x[0] + SPEED * 0.4, self.x0[0] + DISTANCE) - self.x0[0]
        aim = self.feet[:, :2] + [ahead, 0] - now  # where the foot belongs 0.4 s from now
        land = land * 0.4 + np.where(rng.random((n, 1, 1, 1)) < 0.8, 1.0, 0.0) * aim
        move = np.zeros((n, WINDOW, 4, 3))
        move[..., :2] = (on * smooth(s))[..., None] * land
        move[..., 2] = on * np.sin(np.pi * s) ** 2 * rng.uniform(0.03, 0.12, (n, 1, 1))
        drift = rng.normal(size=(n, 1, 1, 3)) * [0.3, 0.1, 0.05] * (rng.random((n, 1, 1, 1)) < 0.6)
        drift[..., 0] += SPEED * (rng.random((n, 1, 1)) < 0.6) * (x[0] < self.x0[0] + DISTANCE - 0.05)
        move -= drift * (t * 0.01)[..., None]
        # legs in the air hand their load to the others
        air = on * (s > 0) * (s < 1)
        count = air.sum(-1, keepdims=True)
        load = np.where(air > 0, -1.0, count / np.maximum(4 - count, 1))
        load = (load[..., None] * self.sag.reshape(4, 3)).reshape(n, WINDOW, 12)
        return np.einsum("ijk,ntik->ntij", np.array(self.inverse), move).reshape(n, WINDOW, 12) + load

    def run(self, seed, duration=5.5):
        """States of the walk that was found, one per 10 ms. It stops early if the robot falls."""
        rng, n, half = np.random.default_rng(seed), self.samples, self.samples // 2
        x, us, xs = self.x0.copy(), np.tile(self.stand, (WINDOW, 1)), [self.x0]
        with rollout.Rollout(nthread=self.threads) as pool:
            while (len(xs) - 1) * 0.01 < duration and x[2] > 0.25:
                size = rng.choice([0.15, 0.5, 1.0], size=(n, 1, 1)) * SPREAD
                some = (rng.random((n, 1, 4)) < rng.choice([0.3, 0.6, 1.0], size=(n, 1, 1))).repeat(3, -1)
                knots = rng.normal(size=(n, KNOTS, 12)) * size * some
                knots[0] = 0
                tries = us + self.shape @ knots
                noise = 0.3 * (tries[half:] - us)
                tries[half:] = us[0] + self.random_steps(rng, x, n - half) + noise * (rng.random((n - half, 1, 1)) < 0.5)
                tries[1] = self.stand
                c = self.cost(*self.simulate(pool, x, tries), x)
                for _ in range(ROUNDS):  # search again around the average of the best
                    best = tries[np.argmin(c)]
                    i = np.argsort(c)[:ELITE]
                    w = np.exp(-(c[i] - c[i[0]]) / (c[i[-1]] - c[i[0]] + 1e-9) * 3)
                    mean = np.einsum("i,ijk->jk", w / w.sum(), tries[i])
                    knots = rng.normal(size=(half, KNOTS, 12)) * SPREAD * rng.choice([0.05, 0.15, 0.3], size=(half, 1, 1))
                    tries = mean + self.shape @ knots
                    tries[0], tries[1] = mean, best
                    c = self.cost(*self.simulate(pool, x, tries), x)
                us = tries[np.argmin(c)]
                done = self.simulate(pool, x, us[None])[0][0, :EVERY]
                xs += list(done)
                x, us = done[-1], np.r_[us[EVERY:], np.tile(us[-1], (EVERY, 1))]
        return np.array(xs)


def runs(b):
    edges = np.flatnonzero(np.diff(np.r_[0, b.astype(int), 0]))
    return list(zip(edges[::2].tolist(), edges[1::2].tolist()))


def step_times(foot, longest):
    """When a foot of the search is in a step: a mask over time."""
    up = foot[:, 2] > RADIUS + 0.01
    for a, b in runs(~up):  # no stance shorter than 60 ms
        if b - a < 6 and a > 0 and b < len(foot):
            up[a:b] = True
    for a, b in runs(up):  # no swing shorter than 80 ms
        if b - a < 8:
            up[a:b] = False
    moved = np.r_[0, np.abs(np.diff(foot[:, 0]))]
    for a, b in runs(up):  # of a long swing, keep the part where the foot travels most
        if b - a > longest:
            k = a + int(np.argmax(np.convolve(moved[a:b], np.ones(longest), "valid")))
            up[a:k] = up[k + longest : b] = False
    return up


def footholds(found, feet, lift=0.07, longest=45, drag=0.15, extra=35):
    """Foot positions that step like ``found`` but stand still in between, and the step times.

    A foot that ``found`` drags further than ``drag`` gets an extra step in the middle, at the
    time when the fewest other feet are in the air.
    """
    n, target, swings = len(found), np.empty_like(found), []
    ups = np.array([step_times(found[:, i], longest) for i in range(4)]).T
    for i in range(4):
        for a, b in runs(~ups[:, i]):
            moved = found[b - 1, i, 0] - found[a, i, 0]
            pieces = 1 + int(moved // drag) if b - a > 2 * extra else 1
            for k in range(1, pieces):  # where the foot has covered k equal parts of the way
                at = a + int(np.argmax(found[a:b, i, 0] >= found[a, i, 0] + moved * k / pieces))
                begins = np.arange(max(a + 6, at - extra), min(b - extra - 6, at) + 1)
                if len(begins):
                    others = np.delete(ups, i, axis=1).sum(1)
                    busy = [others[t : t + extra].sum() + 0.01 * abs(t + extra // 2 - at) for t in begins]
                    t = begins[int(np.argmin(busy))]
                    ups[t : t + extra, i] = True
    for i in range(4):
        up = ups[:, i]
        stands = runs(~up)
        places = [np.r_[found[a:b, i, :2].mean(0), feet[i, 2]] for a, b in stands]
        places[0] = feet[i]
        for (a, b), place in zip(stands, places):
            target[a:b, i] = place
        for k, ((_, a), (b, _)) in enumerate(zip(stands, stands[1:])):
            s = (np.arange(a, b) - a + 1) / (b - a + 1)
            target[a:b, i] = places[k] + (places[k + 1] - places[k]) * smooth(s)[:, None]
            target[a:b, i, 2] = feet[i, 2] + lift * np.sin(np.pi * s) ** 2
        swings.append(runs(up))
    return target, swings


def sketch(model, found, x0, feet):
    """Reference states: a smoothed, level trunk with the feet as close to ``footholds`` as they get."""
    target, swings = footholds(foot_positions(model, found), feet)
    trunk = gaussian_filter1d(found[:, :3], 8, axis=0, mode="nearest")
    trunk[:, 2] = np.minimum(trunk[:, 2], x0[2])
    d, J, ids = mujoco.MjData(model), np.zeros((3, model.nv)), [model.geom(f).id for f in FEET]
    d.qpos[:], qs = x0[:19], []
    for t in range(len(found)):
        d.qpos[:7] = np.r_[trunk[t], x0[3:7]]
        for _ in range(30):
            mujoco.mj_forward(model, d)
            for i, g in enumerate(ids):
                mujoco.mj_jacGeom(model, d, J, None, g)
                leg = J[:, 6 + 3 * i : 9 + 3 * i]
                step = leg.T @ np.linalg.solve(leg @ leg.T + 1e-3 * np.eye(3), target[t, i] - d.geom_xpos[g])
                d.qpos[7 + 3 * i : 10 + 3 * i] += np.clip(step, -0.2, 0.2)
        qs.append(d.qpos.copy())
    xs = np.c_[qs, np.zeros((len(qs), model.nv))]
    xs[1:-1, 19:] = StateSpace(model).diff(xs[2:], xs[:-2])[:, :18] / (2 * model.opt.timestep)
    xs[0] = x0
    return xs, swings


def valid(r):
    return r.max_violation < 1e-6 and r.max_gap < 1e-8 and r.terminal_error < 1e-3


def refine(found, threads=None):
    """Returns (model, result, step times); the result is None if no stage gave a valid motion."""
    model = anymal()
    x0, hold, feet = start()
    xs, swings = sketch(model, found, x0, feet)
    target, _ = footholds(foot_positions(model, found), feet)
    miss = np.abs(foot_positions(model, xs) - target).max()
    if miss > REACH:  # a foot was dragged too far instead of stepping
        print(f"  skipped: the legs miss the footholds by {100 * miss:.0f} cm", flush=True)
        return model, None, swings
    N, us, best, friction = len(xs) - 1, np.tile(hold, (len(xs) - 1, 1)), None, None
    path, path_jac = bounds([LEG_TORQUE] * 12, 36)
    p = Problem(x0, xs, N, Q=np.diag(np.r_[[20] * 6, [2] * 12, [0.02] * 18]), R=1e-4 * np.eye(12),
                Qf=np.diag(np.r_[[20] * 6, [2] * 12, [1] * 18]), path=path, path_jac=path_jac,
                terminal_idx=(0, 1, 2, 3, 4, 5), uref=hold)
    for impratio, lengths in STAGES:
        model.opt.impratio = impratio
        for length in lengths:  # always from the last valid motion
            options = Options(phases=N // length, max_outer=12, restarts=0)
            r = HMDDP(MujocoCPU(model, nthread=threads), p, options).solve(xs, us)
            slide = f" feet slide {100 * sliding(model, r.xs).sum():.0f} cm in total" if valid(r) else ""
            print(f"  impratio {impratio}, {length} steps per phase: {'valid' if valid(r) else 'NOT valid'}, "
                  f"cost={r.cost:.3f} iterations={len(r.history)}{slide}", flush=True)
            if valid(r):
                best, friction, xs, us = r, impratio, r.xs, r.us
                break
        else:
            break
    model.opt.impratio = friction or STAGES[0][0]
    return model, best, swings


def contact_dots(model, xs):
    """A ``decorate`` function that marks where each foot has touched the floor."""
    feet = foot_positions(model, xs)

    def decorate(scene, t):
        for i in range(4):
            last = np.full(2, np.inf)
            for p in feet[: t + 1 : 3, i]:
                if p[2] < RADIUS + 0.003 and not np.linalg.norm(p[:2] - last) <= 0.015:
                    last = p[:2]
                    add_geom(scene, mujoco.mjtGeom.mjGEOM_SPHERE, [0.012] * 3, [*last, 0.004], rgba=COLORS[i])

    return decorate


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seeds", type=int, nargs="+", default=[4])
    ap.add_argument("--samples", type=int, default=1024)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--save", metavar="NPZ")
    ap.add_argument("--video", metavar="MP4")
    args = ap.parse_args()

    search, best = Search(args.samples, args.threads), None
    for seed in args.seeds:
        t0 = time.perf_counter()
        found = search.run(seed)
        fell = found[-1, 2] < 0.35
        print(f"seed {seed}: {'FELL' if fell else 'walked'} {found[-1, 0] - found[0, 0]:.2f} m "
              f"in the search ({time.perf_counter() - t0:.0f} s)", flush=True)
        if fell:
            continue
        model, r, swings = refine(found, args.threads)
        if r is None:
            continue
        slide = sliding(model, r.xs)
        print(f"  walked {r.xs[-1, 0] - r.xs[0, 0]:.2f} m, feet slide "
              + ", ".join(f"{f} {100 * s:.0f}" for f, s in zip(FEET, slide))
              + f" cm ({time.perf_counter() - t0:.0f} s in all)\n  steps (10 ms): {dict(zip(FEET, swings))}", flush=True)
        if best is None or slide.sum() < best[0]:
            best = slide.sum(), seed, model, r
    if best is None:
        raise SystemExit("no valid walk; try other --seeds")
    _, seed, model, r = best
    # simulate the torques again, so that the video shows the simulator and not the plan
    dyn, xs = MujocoCPU(model, nthread=1), [r.xs[0]]
    for u in r.us:
        xs.append(dyn.step(xs[-1][None], u[None])[0])
    xs = np.array(xs)
    print(f"kept seed {seed}; simulating its torques again ends "
          f"{np.abs(xs[-1, :3] - r.xs[-1, :3]).max():.1e} m from the plan")
    if args.save:
        np.savez(args.save, xs=r.xs, us=r.us, impratio=model.opt.impratio)
    if args.video:
        save_video(model, xs, args.video, (0.5, 0, 0.3), 2.6, 110, -12, decorate=contact_dots(model, xs))


if __name__ == "__main__":
    main()
