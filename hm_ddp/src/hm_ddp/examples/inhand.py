"""A Sharpa Wave hand turns a magic cube to a target pose, without dropping it.

    uv run python -m hm_ddp.examples.inhand left back --video cube.mp4

Only the target pose is given. Two methods share the work:

1. Search. The fingers have to let go and grip again, and every such step first looks
   worse, so DDP alone gets stuck after about 10 degrees. Random finger motions are
   simulated from the current state instead, and the best one is carried out for a moment.
2. Placement. Once the cube is near the target, HM-DDP plans how the fingers that hold it
   move it to the exact pose.

Before the hand carries out a motion, the best candidates are simulated again at a finer
time step with less, normal and more friction, and compared by their average result.
"""

import argparse
import os
import time
from dataclasses import dataclass, replace
from pathlib import Path

import mujoco
import numpy as np
from mujoco import rollout
from scipy.spatial.transform import Rotation

from hm_ddp import HMDDP, MujocoCPU, Options, Problem
from hm_ddp.examples.video import add_geom, save_video

HAND = Path(__file__).parent / "assets" / "sharpa_wave" / "right_hand.xml"
JOINTS = 22  # thumb 5, index, middle and ring finger 4 each, little finger 5
DT, FINE = 0.01, 5  # planning time step, and simulation steps in it
CUBE, CUBE_MASS = 0.057, 0.09  # edge length and mass of a magic cube
COLORS = [(.8, .1, .1), (1, .45, .05), (.95, .95, .95), (1, .85, .1), (.1, .35, .85), (.1, .6, .25)]
TILT = 30  # degrees by which the fingers point up, so that the cube rests against the palm
FINGER = [0.75, 0, 0.8, 0.5]
GRASP = np.array([1.5, 0, 0.2, 0, 0.5, *FINGER, *FINGER, *FINGER, 0.1, *FINGER])  # joint targets
# Rotation vectors in degrees: x points along the fingers, y to the left and z up
TARGETS = {"left": (0, 0, 90), "right": (0, 0, -90), "forward": (0, 90, 0), "back": (0, -90, 0),
           "roll": (90, 0, 0)}
HANDOVER = 10.0, 0.015  # degrees and meters from the target at which the placement takes over
REACHED = 5.0, 0.01  # and what counts as the target pose at the end


def hand(timestep=DT, friction=1.0, mass=1.0, stickers=False):
    """The hand with its palm up, holding a cube. The controls are joint targets.

    The position controllers, their force limits and the joint friction are Menagerie's.
    ``friction`` and ``mass`` scale the friction of all contacts and the mass of the cube.
    """
    spec = mujoco.MjSpec.from_file(str(HAND))
    spec.option.timestep = timestep
    lean = Rotation.from_euler("y", -TILT, degrees=True)
    turn = lean * Rotation.from_matrix([[0, 0, 1], [0, -1, 0], [1, 0, 0]])  # palm up, fingers along x
    base = spec.body("right_hand_C_MC")
    base.pos, base.quat = [-0.1, 0, 0], turn.as_quat(scalar_first=True)
    cube = spec.worldbody.add_body(name="cube", pos=base.pos + turn.apply([0.05, 0, 0.1]),
                                   quat=lean.as_quat(scalar_first=True))
    cube.add_freejoint(name="cube")
    box, half = mujoco.mjtGeom.mjGEOM_BOX, CUBE / 2
    cube.add_geom(name="cube", type=box, size=[half] * 3, mass=CUBE_MASS * mass, rgba=[.03, .03, .03, 1])
    if stickers:
        for face, color in enumerate(COLORS):
            for i, j in np.ndindex(3, 3):
                offset = np.array([1.5 - 3 * (face % 2), i - 1, j - 1]) * CUBE / 3
                size = np.array([0.0004, 0.143 * CUBE, 0.143 * CUBE])
                cube.add_geom(type=box, pos=np.roll(offset, face // 2), size=np.roll(size, face // 2),
                              mass=0, contype=0, conaffinity=0, rgba=[*color, 1])
    for g in spec.geoms:
        g.friction[0] *= friction
    spec.worldbody.add_light(pos=[0, -0.5, 1], dir=[0, 0.4, -1], diffuse=[0.6] * 3)
    spec.add_texture(type=mujoco.mjtTexture.mjTEXTURE_SKYBOX, width=64, height=384,
                     builtin=mujoco.mjtBuiltin.mjBUILTIN_GRADIENT, rgb1=[.95, .97, 1], rgb2=[.6, .72, .85])
    return spec.compile()


def grasp(model):
    """The state after closing the fingers around the cube for 1 s."""
    d = mujoco.MjData(model)
    d.qpos[:JOINTS] = d.ctrl[:] = np.clip(GRASP, *model.actuator_ctrlrange.T)
    for _ in range(round(1 / model.opt.timestep)):
        mujoco.mj_step(model, d)
    return np.r_[d.qpos, d.qvel]


@dataclass
class Goal:
    """The target pose of the cube."""

    pos: np.ndarray
    rot: Rotation

    def errors(self, x):
        """Rotation (degrees) and distance (m) from the target for states (n, nx)."""
        x = np.atleast_2d(x)
        turn = self.rot * Rotation.from_quat(x[:, 25:29], scalar_first=True).inv()
        return np.rad2deg(turn.magnitude()), np.linalg.norm(x[:, 22:25] - self.pos, axis=1)

    def within(self, x, limits):
        angle, distance = self.errors(x)
        return (angle < limits[0]) & (distance < limits[1])

    def towards(self, x, degrees):
        """The orientation at most ``degrees`` from that of ``x`` on the way to the target."""
        now = Rotation.from_quat(x[25:29], scalar_first=True)
        turn = (self.rot * now.inv()).as_rotvec()
        size = np.linalg.norm(turn)
        return (Rotation.from_rotvec(turn * min(1, np.deg2rad(degrees) / max(size, 1e-9))) * now)


@dataclass
class Settings:
    samples: int = 512  # motions per search
    finalists: int = 12  # of them, simulated again with different friction
    frictions: tuple = (0.8, 1.0, 1.25)
    horizon: int = 50  # steps of a motion
    knots: int = 5  # of the piecewise linear change of a motion
    spread: float = 0.6  # of the changes, rad
    every: int = 5  # steps between two searches
    lead: float = 30.0  # degrees, how far the search tries to turn the cube within a motion
    weights: tuple = (10.0, 2000.0, 0.05, 5e-4, 0.01)  # rotation, position, joints, joint speed, spin


class Hand:
    """Plans for the hand: search, HM-DDP and the comparison of candidates."""

    def __init__(self, goal, settings=None, seed=0, threads=None):
        self.goal, self.s, self.rng = goal, settings or Settings(), np.random.default_rng(seed)
        self.model = hand()
        self.fine = [hand(DT / FINE, f) for f in self.s.frictions]
        self.low, self.high = self.model.actuator_ctrlrange.T
        self.rest = np.clip(GRASP, self.low, self.high)
        threads = threads or os.cpu_count() or 1
        self.dyn = MujocoCPU(self.model, nthread=threads, eps=1e-5)
        self.pool, self.data = rollout.Rollout(nthread=threads), [mujoco.MjData(self.model) for _ in range(threads)]
        self.nstate = mujoco.mj_stateSize(self.model, mujoco.mjtState.mjSTATE_FULLPHYSICS)

    def simulate(self, models, x, us, substeps=1):
        """States (n, steps, nx) after each step, for joint targets (n, steps, 22) from ``x``."""
        start = np.zeros((len(us), self.nstate))
        start[:, 1 : 1 + len(x)] = x
        out, _ = self.pool.rollout(models, self.data, start, np.repeat(us, substeps, axis=1))
        return out[:, substeps - 1 :: substeps, 1 : 1 + len(x)]

    def cost(self, xs, us, target):
        """Average cost of motions (n, steps, ...), with the last step weighted more."""
        rot, pos, joints, speed, spin = self.s.weights
        quat = target.as_quat(scalar_first=True)
        angle = 2 * np.arccos(np.clip(np.abs(xs[..., 25:29] @ quat), 0, 1))
        c = rot * angle**2 + pos * ((xs[..., 22:25] - self.goal.pos) ** 2).sum(-1)
        c = c + joints * ((xs[..., :JOINTS] - self.rest) ** 2).sum(-1) + spin * (xs[..., -3:] ** 2).sum(-1)
        c = c + speed * (xs[..., 29:51] ** 2).sum(-1) + 0.05 * ((us - self.rest) ** 2).sum(-1)
        c[..., -1] *= 8
        return np.nan_to_num(c.mean(-1), nan=np.inf)

    def compare(self, x, us, cost):
        """The index of the best candidate over all frictions, by simulation at the fine step."""
        n, k = len(us), len(self.fine)
        models = [m for m in self.fine for _ in range(n)]
        return int(np.argmin(cost(self.simulate(models, x, np.tile(us, (k, 1, 1)), FINE),
                                  np.tile(us, (k, 1, 1))).reshape(k, n).mean(0)))

    def search(self, x, us):
        """The best of many random changes of the motion ``us``, and the grasp itself."""
        s, n = self.s, self.s.samples
        target = self.goal.towards(x, s.lead)
        size = self.rng.choice([0.1, 0.4, 1.0], size=(n, 1, 1)) * s.spread * np.minimum(self.high - self.low, 1)
        some = self.rng.random((n, 1, JOINTS)) < self.rng.choice([0.3, 0.6, 1.0], size=(n, 1, 1))
        knots = self.rng.normal(size=(n, s.knots, JOINTS)) * size * some
        knots[0] = 0
        at = np.arange(s.horizon) * (s.knots - 1) / s.horizon
        shape = np.maximum(0, 1 - np.abs(at[:, None] - np.arange(s.knots)))
        motions = np.clip(us + shape @ knots, self.low, self.high)
        motions[1] = self.rest

        def cost(xs, u):
            return self.cost(xs, u, target)

        best = np.argsort(cost(self.simulate(self.model, x, motions), motions))[: s.finalists]
        return motions[best[self.compare(x, motions[best], cost)]]

    def place(self, x, us, steps=30):
        """The best of three HM-DDP plans that move the held cube to the target, the last motion,
        a search and keeping still. Also returns whether it is one of HM-DDP's."""
        now = us[0]
        goal = np.r_[x[:JOINTS], self.goal.pos, self.goal.rot.as_quat(scalar_first=True), np.zeros(28)]
        weights = np.r_[[0] * 22, [1e4] * 3, [50] * 3, [0.02] * 22, [0.05] * 6]
        eye, zero = np.eye(JOINTS), np.zeros((2 * JOINTS, 56))
        both = np.r_[eye, -eye]
        p = Problem(x, goal, steps, Q=np.diag(weights), R=eye, Qf=0.2 * np.diag(weights), uref=now,
                    path=lambda x, u: np.concatenate([u - self.high, self.low - u], -1),
                    path_jac=lambda x, u: (np.broadcast_to(zero, (*u.shape[:-1], *zero.shape)),
                                           np.broadcast_to(both, (*u.shape[:-1], *both.shape))))
        # A single phase: with more, the plan can end with gaps at contacts, and slip
        options = Options(phases=1, max_outer=1, max_inner=10, n_alphas=8, tau0=1e-2, merge=False)
        still = np.tile(now, (steps, 1))
        plans = [still, us[:steps], self.search(x, us)[:steps]]
        for effort in (0.1, 1.0, 5.0):
            r = HMDDP(self.dyn, replace(p, R=effort * eye), options).solve(np.tile(x, (steps + 1, 1)), still)
            plans.append(np.clip(r.us, self.low, self.high))
        plans = np.array([np.r_[u, np.tile(u[-1], (steps, 1))] for u in plans])  # then keep still

        def cost(xs, u):
            late = xs[:, steps // 2 :].reshape(-1, xs.shape[-1])
            angle, distance = self.goal.errors(late)
            c = 50 * np.deg2rad(angle) ** 2 + 1e4 * distance**2 + 0.05 * (late[:, -6:] ** 2).sum(-1)
            return np.nan_to_num(c.reshape(len(xs), -1).mean(-1), nan=np.inf)

        i = self.compare(x, plans, cost)
        return plans[i], i >= 3


@dataclass
class Run:
    xs: np.ndarray  # states every 10 ms
    us: np.ndarray  # joint targets
    goal: Goal
    start: int | None  # step at which the final placement started
    placed: int  # how many plans of HM-DDP were carried out
    seconds: float  # of planning

    @property
    def errors(self):
        angle, distance = self.goal.errors(self.xs)
        return angle, 1000 * distance

    @property
    def success(self):
        """The cube is at the target after the whole placement."""
        return self.start is not None and bool(self.goal.within(self.xs[-1], REACHED)[0])


def turn(target, seed=0, robot=None, settings=None, seconds=3.0, placement=2.0, threads=None):
    """Turn the cube by the rotation vector ``target`` (degrees), then place it for ``placement`` s.

    ``robot`` is the simulated hand, by default the same model at the fine step.
    """
    robot = robot or hand(DT / FINE)
    d, x = mujoco.MjData(robot), grasp(robot)
    d.qpos[:], d.qvel[:] = x[: robot.nq], x[robot.nq :]
    now = Rotation.from_quat(x[25:29], scalar_first=True)
    goal = Goal(x[22:25].copy(), Rotation.from_rotvec(target, degrees=True) * now)
    planner = Hand(goal, settings, seed, threads)
    s = planner.s
    us = np.tile(planner.rest, (s.horizon, 1))
    xs, sent, start, placed, t0 = [x], [], None, 0, time.perf_counter()
    while len(sent) * DT < seconds if start is None else len(sent) - start < placement / DT:
        if goal.within(x, HANDOVER)[0]:
            start = len(sent) if start is None else start
            us, solver = planner.place(x, us)
            placed, every = placed + solver, 2 * s.every
        else:  # not there yet, or slipped
            start = None
            us, every = planner.search(x, us), s.every
        for u in us[:every]:
            d.ctrl[:] = u
            mujoco.mj_step(robot, d, FINE)
            x = np.r_[d.qpos, d.qvel]
            xs.append(x)
            sent.append(u)
        us = np.r_[us[every:], np.tile(us[-1], (max(0, s.horizon - len(us) + every), 1))]
        if x[24] < goal.pos[2] - 0.05:  # dropped
            start = None
            break
    return Run(np.array(xs), np.array(sent), goal, start, placed, time.perf_counter() - t0)


def solve(target, tries=12, seed=0, **options):
    """Turn the cube, with a new seed after each failure. Returns the last run and its seed."""
    for seed in range(seed, seed + tries):
        r = turn(target, seed, **options)
        angle, distance = r.errors
        print(f"seed {seed}: {'at the target' if r.success else 'failed'}, off by {angle[-1]:.1f} deg and "
              f"{distance[-1]:.1f} mm after {len(r.us) * DT:.1f} s, planned in {r.seconds:.0f} s")
        if r.success:
            break
    return r, seed


def save(runs, filename):
    """A video of the runs one after another, with a small cube in the target pose beside the hand."""
    model, pause = hand(stickers=True), 50
    xs = np.concatenate([np.r_[np.tile(r.xs[0], (pause, 1)), r.xs, np.tile(r.xs[-1], (pause, 1))] for r in runs])
    which = np.repeat(np.arange(len(runs)), [len(r.xs) + 2 * pause for r in runs])
    stickers = np.flatnonzero(model.geom_bodyid == model.body("cube").id)

    def target(scene, t):
        rot = runs[which[t]].goal.rot
        for g in stickers:
            add_geom(scene, model.geom_type[g], 0.7 * model.geom_size[g],
                     [0, 0.12, 0.07] + rot.apply(0.7 * model.geom_pos[g]), rot.as_matrix(), model.geom_rgba[g])

    save_video(model, xs, filename, (-0.005, 0.035, 0.05), 0.33, 15, -52, decorate=target, hold=0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("targets", choices=TARGETS, nargs="+")
    ap.add_argument("--seed", type=int, default=0, help="of the first try")
    ap.add_argument("--tries", type=int, default=12, help="with a new seed each")
    ap.add_argument("--threads", type=int)
    ap.add_argument("--video", metavar="MP4", help="save a video of the last try for each target")
    args = ap.parse_args()
    runs = []
    for name in args.targets:
        print(name)
        runs.append(solve(TARGETS[name], args.tries, args.seed, threads=args.threads)[0])
    if args.video:
        save(runs, args.video)


if __name__ == "__main__":
    main()
