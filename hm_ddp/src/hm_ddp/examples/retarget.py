"""Unitree G1 repeats a recorded human motion.

    uv run python -m hm_ddp.examples.retarget squat --video videos/g1_squat.mp4

Three stages: ``fit`` matches the poses frame by frame and ignores all forces. ``plan``
turns that sketch into a motion that the dynamics, the contacts and the torque, joint and
self-collision limits allow. ``perform`` lets a robot with stiffer contacts and dry joint
friction follow the plan with MPC, in real time.
"""

import argparse
import time
from dataclasses import replace
from pathlib import Path

import mujoco
import numpy as np

from hm_ddp import HMDDP, MPC, MujocoCPU, Options, Problem
from hm_ddp.examples.humanoid import FEET, SOLE, Kinematics, g1, limb_distances, limb_limits, pendulum
from hm_ddp.examples.mpc_trot import simulate
from hm_ddp.examples.systems import bounds
from hm_ddp.examples.uncertainty import different_robot
from hm_ddp.examples.video import add_geom, push_arrows, save_video
from hm_ddp.statespace import StateSpace, quat_log

DATA = Path(__file__).parent / "assets" / "cmu_mocap"
# Recording, start and end [s], and the direction that the person faces [deg]
CLIPS = {"squat": ("13_29", 31.4, 34.8, 0), "reach_down": ("13_29", 15.2, 18.1, 0), "twist": ("13_29", 4.0, 7.8, 0),
         "golf": ("64_01", 0.3, 4.0, 89),
         "scoop": ("02_06", 8.4, 11.2, 20), "wash": ("14_10", 17.0, 21.0, 9),
         "lambada": ("55_02", 9.85, 17.0), "charleston": ("93_03", 0.1, 3.65)}
DANCES = {"lambada": 1.0, "charleston": 0.8}  # the clips with steps, and their speeds
GRIP = 0.8  # share of the friction that the plans rely on
CMU_SCALE = 0.0254 / 0.45  # the length unit of the CMU recordings in metres


class Bvh:
    """World positions and rotations of the joints in a BVH file, with z up and x forward."""

    def __init__(self, filename, scale=CMU_SCALE):
        words = Path(filename).read_text().split()
        motion = words.index("MOTION")
        self.names, parent, offset, channels, open_ = [], [], [], [], []
        i = 0
        while i < motion:
            w = words[i]
            if w in ("ROOT", "JOINT", "End"):
                self.names.append(words[i + 1] if w != "End" else self.names[open_[-1]] + "End")
                parent.append(open_[-1] if open_ else -1)
                offset.append(None)
                channels.append([])
                i += 1
            elif w == "{":
                open_.append(len(self.names) - 1)
            elif w == "}":
                open_.pop()
            elif w == "OFFSET":
                offset[open_[-1]] = [float(v) for v in words[i + 1 : i + 4]]
                i += 3
            elif w == "CHANNELS":
                n = int(words[i + 1])
                channels[open_[-1]] = words[i + 2 : i + 2 + n]
                i += 1 + n
            i += 1
        n, self.dt = int(words[motion + 2]), float(words[motion + 5])
        values = np.array(words[motion + 6 :], float).reshape(n, -1).T
        k, pos, rot = 0, [], []
        for up, o, names in zip(parent, offset, channels):
            p, R = np.tile(o, (n, 1)), np.tile(np.eye(3), (n, 1, 1))
            for name in names:
                axis, v = "XYZ".index(name[0]), values[k]
                k += 1
                if name.endswith("rotation"):
                    a, b, c, s = (axis + 1) % 3, (axis + 2) % 3, np.cos(np.radians(v)), np.sin(np.radians(v))
                    S = np.tile(np.eye(3), (n, 1, 1))
                    S[:, a, a], S[:, a, b], S[:, b, a], S[:, b, b] = c, -s, s, c
                    R = R @ S
                elif up < 0:
                    p[:, axis] = v
            pos.append(p if up < 0 else pos[up] + np.einsum("nij,nj->ni", rot[up], p))
            rot.append(R if up < 0 else rot[up] @ R)
        P = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]])  # from y up to z up
        self.pos = np.stack(pos, 1) @ P.T * scale
        self.rot = P @ np.stack(rot, 1) @ P.T

    def clip(self, start, end, dt, speed=1.0, ease=0.5):
        """Positions and rotations as {joint: (N+1, ...)} every ``dt`` seconds, slightly smoothed.

        The motion starts and ends at rest: its speed ramps up and down over ``ease`` seconds.
        """
        N = 2 * round(((end - start) / speed + ease) / dt / 2)
        s = (np.arange(N) + 0.5) * dt
        rate = np.clip(np.minimum(s, N * dt - s) / ease, 0, 1)
        t = start + (end - start) * np.r_[0, np.cumsum(rate)] / rate.sum()
        times, width = np.arange(len(self.pos)) * self.dt, 0.025
        W = np.exp(-0.5 * ((t[:, None] - times) / width) ** 2)
        W /= W.sum(1, keepdims=True)
        pos, rot = np.einsum("tn,nji->tji", W, self.pos), np.einsum("tn,njik->tjik", W, self.rot)
        U, _, V = np.linalg.svd(rot)  # back to rotations
        return {n: pos[:, i] for i, n in enumerate(self.names)}, {n: (U @ V)[:, i] for i, n in enumerate(self.names)}


def recording(clip, dt, speed=None):
    """``Bvh.clip`` for a name in ``CLIPS`` or (file, start, end), turned to face along x."""
    speed = speed or DANCES.get(clip, 1.0)
    file, start, end, *facing = CLIPS[clip] if isinstance(clip, str) else clip
    pos, rot = Bvh(DATA / f"{file}.bvh" if isinstance(clip, str) else file).clip(start, end, dt, speed)
    x, y = np.median(rot["Hips"][:, :2, 0], axis=0)
    a = np.radians(facing[0]) if facing else np.arctan2(y, x)
    R = np.array([[np.cos(a), np.sin(a), 0], [-np.sin(a), np.cos(a), 0], [0, 0, 1]])
    return {n: p @ R.T for n, p in pos.items()}, {n: R @ r for n, r in rot.items()}


TALLEST, WIDEST = 0.765, 0.16  # of the pelvis and of a foot from the middle, for G1 [m]
SIDES = (("left", "Left"), ("right", "Right"))
# (body, its parent, joint, its parent): the arm segments point in the same directions
ARMS = [link for s, S in SIDES for link in (
    (f"{s}_elbow_link", f"{s}_shoulder_roll_link", f"{S}ForeArm", f"{S}Arm"),
    (f"{s}_wrist_yaw_link", f"{s}_elbow_link", f"{S}Hand", f"{S}ForeArm"))]


def runs(mask):
    """The [start, end) of every stretch of True."""
    return np.flatnonzero(np.diff(np.r_[0, mask.astype(int), 0])).reshape(-1, 2)


def footsteps(pos, dt, scale, ankle, width=(0.19, 0.34), still=0.35, low=0.04, lift=0.04):
    """Footsteps from a recording in which the person faces along x.

    Returns the foot positions (N+1, 2, 3), their directions (N+1, 2) [rad], a path
    (N+1, 2) for the centre of mass, and how far (N+1, 2) each foot is into the air (0 to 1).

    A foot stands while its toes are low and slow. It then stays at one place, flat on the
    floor. In between it moves like the recorded foot, at least ``lift`` [m] high. Steps to
    the side shrink until the distance between the feet stays within ``width`` [m]: the
    ankles of G1 roll by only 15 degrees.
    """
    N, on, feet, turns = len(pos["Hips"]), [], [], []
    ramp = lambda n: 0.5 - 0.5 * np.cos(np.pi * (np.arange(n) + 1) / (n + 1))
    for _, S in SIDES:
        toe = pos[f"{S}ToeBase"]
        speed = np.linalg.norm(np.gradient(toe[:, :2], dt, axis=0), axis=1)
        flat = (speed < still) & (toe[:, 2] < np.percentile(toe[:, 2], 10) + low)
        flat[[0, -1]] = True
        for a, b in runs(~flat):  # no swings shorter than 0.12 s, no stands shorter than 0.06 s
            flat[a:b] |= b - a < 0.12 / dt
        for a, b in runs(flat):
            flat[a:b] &= b - a >= 0.06 / dt or a == 0 or b == N
        on.append(flat)
    both = round(0.03 / dt)  # half of the shortest time with both feet on the floor
    for foot, other in (on, on[::-1]):
        for _, a in runs(foot)[:-1]:
            if other[a - 2 * both : a + 1].all():
                continue
            b = a + np.argmax(other[a:])  # the other foot lands
            if (b - a) * dt > 0.2:
                raise ValueError(f"both feet are in the air for {(b - a) * dt:.2f} s, {a * dt:.2f} s into the clip")
            foot[a : (a + b) // 2 + both] = other[(a + b) // 2 - both : b] = True
    on = np.stack(on, 1)
    beside = np.abs((pos["LeftFoot"] - pos["RightFoot"])[:, 0]) * scale < 0.2
    gap = (pos["LeftFoot"] - pos["RightFoot"])[:, 1]
    near, far = gap[beside].min(), gap[on.all(1)].max()
    side = min(scale, (width[1] - width[0]) / (far - near))
    shift = max(0, width[0] - side * near) / 2  # people put their feet closer together than G1 can
    scales, air = np.array([scale, side, scale]), np.zeros((N, 2))
    for i, (_, S) in enumerate(SIDES):
        place, way = pos[f"{S}Foot"] * scales + [0, shift * (1 - 2 * i), 0], pos[f"{S}ToeBase"] - pos[f"{S}Foot"]
        turn = np.unwrap(np.arctan2(way[:, 1], way[:, 0]))
        path, stand = np.c_[place[:, :2], turn], runs(on[:, i])
        goal, height = np.zeros_like(path), np.full(N, ankle)
        for a, b in stand:
            goal[a:b] = np.median(path[a:b], 0)
        for (_, a), (b, _) in zip(stand[:-1], stand[1:]):
            s = ramp(b - a)[:, None]
            goal[a:b] = path[a:b] + (1 - s) * (goal[a - 1] - path[a - 1]) + s * (goal[b] - path[b])
            goal[a:b, 2] = goal[a - 1, 2] + s[:, 0] * (goal[b, 2] - goal[a - 1, 2])  # a raised foot may point down
            up = place[a:b, 2] - (1 - s[:, 0]) * place[a - 1, 2] - s[:, 0] * place[b, 2]
            bump = np.sin(np.pi * (np.arange(b - a) + 1) / (b - a + 1)) ** 2
            air[a:b, i] = bump
            height[a:b] += np.maximum(up, 0) * np.minimum(1, 3 * bump) + lift * bump
        feet.append(np.c_[goal[:, :2], height])
        turns.append(goal[:, 2])
    feet, turns = np.stack(feet, 1), np.stack(turns, 1)
    # The weight is on the standing foot, and between two standing feet it follows the hips
    soles = feet[:, :, :2] + SOLE * np.stack([np.cos(turns), np.sin(turns)], -1)
    span = soles[:, 1] - soles[:, 0]
    hips = pos["Hips"][:, :2] * scales[:2] - soles[:, 0]
    share = np.clip((hips * span).sum(1) / (span**2).sum(1), 0.1, 0.9)
    known = ~on.all(1)
    share[known] = on[known, 1]
    for a, b in runs(on.all(1)):
        margin = round(0.15 / dt)
        known[a + (margin if a else 0) : b - (margin if b < N else 0)] = True
    share = np.interp(np.arange(N), np.flatnonzero(known), share[known])
    return feet, turns, pendulum(soles[:, 0] + share[:, None] * span, 0.66, dt), air


def fit(m, pos, rot, q0, steps=False):
    """Joint positions (N+1, nq) of G1 for a recording. Without ``steps``, both feet stay
    in place.

    Damped Gauss-Newton on: the feet, the height of the pelvis (scaled to G1), the
    directions of the trunk, pelvis and arms, a centre of mass over the feet, and limbs
    that do not touch.
    """
    d, nv, apart = mujoco.MjData(m), m.nv, limb_distances(m, hips=steps)
    d.qpos[:] = q0
    mujoco.mj_forward(m, d)
    size = {b: np.linalg.norm(d.xpos[m.body(b).id] - d.xpos[m.body(a).id]) for b, a, *_ in ARMS}
    soles = [m.site(n).id for n in FEET]
    ankle, n = d.site_xpos[soles[0], 2], len(pos["Hips"])
    stand = {S: np.median(pos[f"{S}Foot"], axis=0) for _, S in SIDES}
    middle = (stand["Left"] + stand["Right"]) / 2
    length = lambda a, b: np.linalg.norm(a - b, axis=-1)
    legs = length(pos["LeftUpLeg"], pos["LeftLeg"]) + length(pos["LeftLeg"], pos["LeftFoot"])
    place = {n: d.xpos[m.body(f"left_{n}_link").id].copy() for n in ("hip_pitch", "knee", "ankle_roll")}
    ratio = (length(place["hip_pitch"], place["knee"]) + length(place["knee"], place["ankle_roll"])) / legs[0]
    above = d.xpos[m.body("pelvis").id, 2] - place["hip_pitch"][2]
    hips = (pos["LeftUpLeg"] + pos["RightUpLeg"])[:, 2] / 2
    heights = np.minimum(ankle + ratio * (hips - middle[2]) + above, TALLEST)
    if steps:
        origin = (pos["LeftFoot"][0] + pos["RightFoot"][0]) / 2 * [1, 1, 0]
        feet, turns, com_path, air = footsteps({k: p - origin for k, p in pos.items()}, m.opt.timestep, ratio, ankle)
    else:
        feet = []
        for _, S in SIDES:
            x, y = (stand[S] - middle)[:2] * ratio
            feet.append(np.array([x, np.sign(y) * np.clip(abs(y), 0.09, WIDEST), ankle]))
        com_path = np.tile(np.r_[SOLE, 0] + np.mean(feet, 0)[:2], (n, 1))
        feet, turns, air = np.tile(feet, (n, 1, 1)), np.zeros((n, 2)), np.zeros((n, 2))
    high = np.clip((feet[:, :, 2] - ankle - 0.04) / 0.08, 0, 1)
    flat = (30 - 27 * air) * (1 - high) + 0.3 * high  # a foot that is high up may hang down
    margin, gap = (0.1, 0.04) if steps else (0.03, 0.022)  # [rad] and [m], the planner wants 0 and 0.02
    lo, hi = m.jnt_range[1:].T + np.array([[margin], [-margin]])
    if steps:
        joint = lambda name: m.joint(f"{name}_joint").qposadr[0] - 7
        lo[[joint("left_knee"), joint("right_knee")]] = 0.15  # a straight knee cannot lift or lower the body
        lo[joint("left_shoulder_roll")], hi[joint("right_shoulder_roll")] = 0.3, -0.3  # hands pass beside the hips
        hi[joint("waist_pitch")] -= 0.1
        heights = np.minimum(heights, 0.74)
    rest, q, out = q0[7:].copy(), q0.copy(), []
    Jp, Jr, Js = np.zeros((3, nv)), np.zeros((3, nv)), np.zeros((3, nv))
    pelvis, torso = m.body("pelvis").id, m.body("torso_link").id

    def turn(R, target):
        quat = np.zeros(4)
        mujoco.mju_mat2Quat(quat, (target @ R.T).ravel())
        return quat_log(quat)

    for t in range(n):
        for _ in range(100 if t == 0 else 20):
            d.qpos[:] = q
            mujoco.mj_kinematics(m, d)
            mujoco.mj_comPos(m, d)
            res, jac = [], []

            def add(weight, e, J):
                res.append(weight * np.atleast_1d(e))
                jac.append(weight * np.atleast_2d(J))

            for i, s in enumerate(soles):
                mujoco.mj_jacSite(m, d, Jp, Jr, s)
                add(100, feet[t, i] - d.site_xpos[s], Jp)
                a, b = np.cos(turns[t, i]), np.sin(turns[t, i])
                add(flat[t, i], turn(d.site_xmat[s].reshape(3, 3), np.array([[a, -b, 0], [b, a, 0], [0, 0, 1]])), Jr)
            mujoco.mj_jacBody(m, d, Jp, Jr, pelvis)
            add(10, heights[t] - d.xpos[pelvis, 2], Jp[2])
            add(1, turn(d.xmat[pelvis].reshape(3, 3), rot["Hips"][t]), Jr)
            mujoco.mj_jacBody(m, d, None, Jr, torso)
            add(3, turn(d.xmat[torso].reshape(3, 3), rot["Spine1"][t]), Jr)
            for body, parent, joint, above in ARMS:
                a, b = m.body(body).id, m.body(parent).id
                mujoco.mj_jacBody(m, d, Jp, None, a)
                mujoco.mj_jacBody(m, d, Js, None, b)
                way = pos[joint][t] - pos[above][t]
                add(5, way / np.linalg.norm(way) * size[body] - (d.xpos[a] - d.xpos[b]), Jp - Js)
            mujoco.mj_jacSubtreeCom(m, d, Jp, 0)
            com = com_path[t] - d.subtree_com[1, :2]
            out_of = com - np.clip(com, [-0.03, -0.04], [0.03, 0.04])
            add(20 if steps else 3, com, Jp[:2])
            add(50, out_of, Jp[:2] * (out_of != 0)[:, None])
            add(0.1, rest - q[7:], np.eye(nv)[6:])
            if t:
                add(0.5, out[-1][7:] - q[7:], np.eye(nv)[6:])
            e, J, free = np.concatenate(res), np.concatenate(jac), np.ones(nv, bool)
            x = np.r_[q, np.zeros(nv)]
            missing, Jm = 100 * (gap - apart(x)), -100 * apart.jac(x)[:, :nv]
            close = missing > 0
            for _ in range(8):  # joints at a limit stay there, and limbs that would touch are pushed apart
                step = np.zeros(nv)
                A, b = np.r_[J, -Jm[close]][:, free], np.r_[e, missing[close]]
                step[free] = np.linalg.solve(A.T @ A + 1e-3 * np.eye(free.sum()), A.T @ b)
                stuck = np.r_[np.zeros(6, bool), ((q[7:] <= lo) & (step[6:] < 0)) | ((q[7:] >= hi) & (step[6:] > 0))]
                touch = missing + Jm @ step > 0
                if not stuck.any() and (touch == close).all():
                    break
                free &= ~stuck
                close = touch
            step *= min(1, 0.3 / np.abs(step).max())
            mujoco.mj_integratePos(m, q, step, 1)
            q[7:] = np.clip(q[7:], lo, hi)
            if np.abs(step).max() < 1e-5:
                break
        out.append(q.copy())
    out = np.array(out)
    if steps:  # small jerks of the pose need forces that one standing foot cannot give
        times = np.arange(n) * m.opt.timestep
        W = np.exp(-0.5 * ((times[:, None] - times) / 0.03) ** 2)
        out = W @ out / W.sum(1, keepdims=True)
        out[:, 3:7] /= np.linalg.norm(out[:, 3:7], axis=1, keepdims=True)
    return out


def retarget_problem(clip="squat", model=None, speed=None, steps=None):
    """G1 follows a clip, a name in ``CLIPS`` or (file, start, end) in seconds.

    ``steps`` tells if the feet leave their places, and is known for the clips in ``CLIPS``.
    """
    m = model or g1()
    dt = m.opt.timestep
    q0 = m.key_qpos[0].copy()
    for leg in (7, 13):
        q0[leg], q0[leg + 3], q0[leg + 4] = -0.25, 0.5, -0.25
    steps = clip in DANCES if steps is None else steps
    qs = fit(m, *recording(clip, dt, speed), q0, steps)
    lowered, hold, rest = Kinematics(m).balance(qs[0])
    qs[:, 2] += lowered[2] - qs[0, 2]
    xs = np.c_[qs, np.zeros((len(qs), m.nv))]
    xs[1:-1, m.nq :] = StateSpace(m).diff(xs[2:], xs[:-2])[:, : m.nv] / (2 * dt)
    N, limit = len(xs) - 1, m.actuator_forcerange[:, 1]
    lo, hi = m.jnt_range[1:].T
    limbs = limb_limits(m, hips=steps)

    def extra(x):
        q = x[..., 7 : m.nq]
        return np.concatenate([limbs["extra"](x), 10 * (q - hi), 10 * (lo - q)], -1)

    def extra_jac(x):
        J = np.zeros((*x.shape[:-1], len(lo), 2 * m.nv))
        J[..., 6 : m.nv] = 10 * np.eye(len(lo))
        return np.concatenate([limbs["extra_jac"](x), J, -J], -2)

    path, jac = bounds(limit, 2 * m.nv, extra=extra, extra_jac=extra_jac)
    # With large weights on the speeds, G1 hops off the floor to keep up with a kick
    pelvis, speeds, last = (50, 0.005, 0.02) if steps else (10, 0.02, 1)
    w = np.r_[[pelvis] * 6, [2.0] * m.nu, [speeds] * m.nv]
    p = Problem(xs[0], xs, N, Q=np.diag(w), R=np.diag(1e-4 * (88 / limit) ** 2), path=path, path_jac=jac, uref=hold,
                Qf=np.diag(np.r_[[pelvis] * 6, [2.0] * m.nu, [last] * m.nv]))
    return m, p, xs, np.tile(hold, (N, 1))


def track(p, dyn, limit):
    """Follow the reference with MPC on the planning model itself, which gives a valid motion."""
    mpc = MPC(MujocoCPU(dyn.model, central=False), p, horizon=40, tau=0.01)
    xs, us = [p.x0], []
    for t in range(p.N):
        us.append(np.clip(mpc.plan(t, xs[-1])[1][0], -limit, limit))
        xs.append(dyn.step(xs[-1][None], us[-1][None])[0])
        if not xs[-1][2] > 0.2:
            raise RuntimeError(f"the robot fell after {t} steps")
    return np.array(xs), np.array(us)


def plan(p, dyn, limit, rounds=5, verbose=False):
    """A valid motion close to the reference: the full problem, started from an MPC run.

    There is one phase, so the motion stays free of gaps from the start. With contacts the
    solver rarely meets its strict stopping test. This stops once the motion is valid and
    another round lowers the cost by less than 1 %.
    """
    xs, us = track(p, dyn, limit)
    best, cost, penalty = (xs, us), p.cost(xs, us, dyn), None
    if verbose:
        print(f"MPC: cost={cost:.4f}", flush=True)
    for i in range(rounds):
        try:
            r = HMDDP(dyn, p, Options(phases=1, tau0=0.01, max_outer=1, max_inner=80)).solve(xs, us, penalty)
        except ValueError:  # diverged in the last round
            break
        if verbose:
            print(f"round {i}: cost={r.cost:.4f} violation={r.max_violation:.1e}", flush=True)
        xs, us, penalty = r.xs, r.us, r.penalty
        if r.max_violation < 1e-6 and r.cost < cost:
            gain, cost, best = 1 - r.cost / cost, r.cost, (xs, us)
            if gain < 0.01:
                break
    return best


def perform(p, dyn, motion, robot, pushes=(), latency="measured", after=60):
    """``robot`` follows a plan with MPC. Returns the same as ``simulate``."""
    p = replace(p, xf=motion[0], uref=motion[1])
    return simulate(MPC(dyn, p, horizon=40, tau=0.01, feedback=0.5), robot, p, pushes=pushes, extra_steps=after,
                    limit=robot.actuator_forcerange[:, 1], fallen=0.2, latency=latency)


def errors(m, xs, target):
    """RMS and largest joint error [deg] and largest pelvis distance [m] to a motion."""
    n = min(len(xs), len(target))
    e = StateSpace(m).diff(xs[:n], target[:n])
    joints = np.degrees(e[:, 6 : m.nv])
    return np.sqrt((joints**2).mean()), np.abs(joints).max(), np.linalg.norm(e[:, :3], axis=1).max()


# The skeleton in the videos: chains of recorded joints and their colors
CHAINS = [(("Hips", "Spine", "Neck", "Neck1", "Head", "HeadEnd"), (0.95, 0.95, 0.95, 1))] + [
    ((start, *(S + j for j in joints)), color)
    for S, color in (("Left", (0.15, 0.55, 1, 1)), ("Right", (1, 0.45, 0.1, 1)))
    for start, joints in (("Neck", ("Arm", "ForeArm", "Hand", "HandIndex1End")),
                          ("Hips", ("UpLeg", "Leg", "Foot", "ToeBase", "ToeBaseEnd")))]


def draw_skeleton(pos, aside=1.15, scale=0.77):
    """A ``decorate`` function that draws the recorded joints and bones next to the robot."""
    middle = (pos["LeftFoot"][0] + pos["RightFoot"][0]) / 2 * [1, 1, 0]
    capsule, sphere = mujoco.mjtGeom.mjGEOM_CAPSULE, mujoco.mjtGeom.mjGEOM_SPHERE

    def decorate(scene, t):
        at = {n: (p[min(t, len(p) - 1)] - middle) * scale + [0, aside, 0] for n, p in pos.items()}
        for chain, color in CHAINS:
            for a, b in zip(chain, chain[1:]):
                add_geom(scene, capsule, [0] * 3, [0] * 3, rgba=color)
                mujoco.mjv_connector(scene.geoms[scene.ngeom - 1], capsule, 0.011, at[a], at[b])
                add_geom(scene, sphere, [0.024] * 3, at[b], rgba=color)
        add_geom(scene, sphere, [0.024] * 3, at["Hips"], rgba=CHAINS[0][1])

    return decorate


def save(m, xs, clip, filename, pushes=()):
    """Video of the robot next to the skeleton of the recorded person, scaled to its size."""
    pos, _ = recording(clip, m.opt.timestep)
    skeleton, arrows = draw_skeleton(pos), push_arrows(xs, pushes, 0.3)

    def decorate(scene, t):
        skeleton(scene, t)
        arrows(scene, t)

    save_video(m, xs, filename, (0, 0.55, 0.62), 3.0, 180, -8, decorate=decorate)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("clip", nargs="?", choices=CLIPS, default="squat")
    ap.add_argument("--bvh", help="another recording from the CMU database, with --from and --to")
    ap.add_argument("--from", type=float, dest="start", help="seconds")
    ap.add_argument("--to", type=float, dest="end", help="seconds")
    ap.add_argument("--steps", action="store_true", help="with --bvh: the feet do not stay in place")
    ap.add_argument("--push", type=float, nargs=2, metavar=("X", "Y"), help="N s, on the trunk")
    ap.add_argument("--push-at", type=float, default=1.5, help="seconds")
    ap.add_argument("--threads", type=int)
    ap.add_argument("--video", metavar="MP4")
    args = ap.parse_args()
    if len({args.bvh is None, args.start is None, args.end is None}) > 1:
        ap.error("--bvh, --from and --to go together")

    clip = (args.bvh, args.start, args.end) if args.bvh else args.clip
    m = different_robot(g1(), "torso_link", friction=GRIP)
    _, p, xs, _ = retarget_problem(clip, m, steps=args.steps or None)
    start = time.perf_counter()
    motion = plan(p, MujocoCPU(m, nthread=args.threads), m.actuator_forcerange[:, 1], verbose=True)
    print(f"plan: {time.perf_counter() - start:.0f} s, joints off by {errors(m, motion[0], xs)[0]:.1f} deg (RMS)")
    pushes = [(round(args.push_at / m.opt.timestep), np.r_[args.push, 0])] if args.push else []
    robot = g1(soft=False, timestep=0.002)
    x, _, times, up = perform(p, MujocoCPU(m, nthread=args.threads, central=False), motion, robot, pushes)
    rms, worst, pelvis = errors(m, x, xs)
    print(f"{'done' if up else 'FELL'}: joints off by {rms:.1f} deg (RMS), {worst:.0f} at most, pelvis by "
          f"{100 * pelvis:.1f} cm at most, planning {1e3 * np.median(times):.0f} ms for every 20 ms")
    if args.video:
        save(m, x, clip, args.video, pushes)


if __name__ == "__main__":
    main()
