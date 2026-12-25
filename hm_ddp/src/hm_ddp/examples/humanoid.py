"""Unitree G1 walks: a plan for the whole motion, or model predictive control.

    uv run python -m hm_ddp.examples.humanoid --push 0 20 --video videos/g1_mpc.mp4
    uv run python -m hm_ddp.examples.humanoid --plan --video videos/g1_plan.mp4

As for the trot in ``systems.py``, the timing, footholds and a kinematic sketch are
given, and the torques, contact forces and actual motion are optimized. The controller
plans with a softened model, and the simulated robot keeps the original one.
"""

import argparse
import time
from pathlib import Path

import mujoco
import numpy as np

from hm_ddp import HMDDP, MPC, MujocoCPU, Options, Problem
from hm_ddp.examples.limbs import LimbDistances
from hm_ddp.examples.mpc_trot import simulate
from hm_ddp.examples.stepping import Gait, Stepper, StepMPC
from hm_ddp.examples.systems import bounds, replay
from hm_ddp.examples.uncertainty import NoisySensor, different_robot
from hm_ddp.examples.video import push_arrows, save_video
from hm_ddp.statespace import StateSpace, quat_log, quat_mul

G1 = Path(__file__).parent / "assets" / "unitree_g1" / "g1.xml"
FEET = ("left_foot", "right_foot")
SOLE = 0.035  # x of the middle of the four contact points, in the foot frame
KNEE_BEND = 0.5  # rad, in the initial guess for the inverse kinematics


def limb_of(body):
    """0 and 1: left and right leg, 2 and 3: left and right forearm, None: anything else."""
    side = int(body.startswith("right"))
    if any(k in body for k in ("hip", "knee", "ankle")):
        return side
    return 2 + side if any(k in body for k in ("elbow", "wrist")) else None


def g1(soft=True, timestep=0.01):
    """G1 with torque motors on a floor.

    ``soft`` is the planning model: the contact force builds up over 3 mm, damping
    replaces the dry friction of the joints, and only the feet have contacts. In the
    other model, the simulated robot, the legs and forearms can also hit each other.
    """
    spec = mujoco.MjSpec.from_file(str(G1))
    spec.option.timestep = timestep
    spec.option.cone, spec.option.impratio = mujoco.mjtCone.mjCONE_PYRAMIDAL, 10
    for g in spec.geoms:
        g.contype = g.conaffinity = 0
        if g.classname.name == "foot":
            g.contype = 1
            if soft:
                g.solimp[:3] = [0.3, 0.95, 0.003]
        elif not soft and g.classname.name == "collision":
            limb = limb_of(g.parent.name)
            if limb is not None:  # one bit per limb: no contacts within a limb
                g.contype, g.conaffinity = 2 << limb, (0b11110 & ~(2 << limb))
    if not soft:
        for limb, side in enumerate(("left", "right")):  # the sole, for contacts with the other leg
            spec.body(f"{side}_ankle_roll_link").add_geom(
                type=mujoco.mjtGeom.mjGEOM_BOX, size=[0.095, 0.033, 0.012], pos=[0.035, 0, -0.022], mass=0,
                contype=2 << limb, conaffinity=0b11110 & ~(2 << limb), group=3)
    if soft:
        for j in spec.joints:
            if j.type == mujoco.mjtJoint.mjJNT_HINGE:
                j.frictionloss, j.damping = 0, [0.5, 0, 0]
    for a in spec.actuators:
        a.set_to_motor()  # keeps the force range, which gives the torque limits
        a.ctrllimited = False
    spec.worldbody.add_geom(type=mujoco.mjtGeom.mjGEOM_PLANE, size=[8, 8, 0.1], contype=0,
                            conaffinity=1, rgba=[0.6, 0.6, 0.6, 1])
    spec.worldbody.add_light(pos=[0, -2, 4], dir=[0, 0.4, -1], diffuse=[0.5] * 3)
    spec.add_texture(type=mujoco.mjtTexture.mjTEXTURE_SKYBOX, width=64, height=384,
                     builtin=mujoco.mjtBuiltin.mjBUILTIN_GRADIENT, rgb1=[.95, .97, 1], rgb2=[.6, .72, .85])
    return spec.compile()


def limb_distances(model, hips=False):
    """Distances between the legs, and between each forearm or hand and its thigh.
    ``hips`` adds those between each forearm or hand and its hip."""
    capsules = {}
    for s in ("left", "right"):
        capsules |= {
            f"{s} thigh": (f"{s}_hip_yaw_link", (0, 0, -0.03), (-0.07, 0, -0.18), 0.055),
            f"{s} hip": (f"{s}_hip_roll_link", (0.005, 0, 0.03), (0.027, 0, -0.1), 0.058),
            f"{s} shin": (f"{s}_knee_link", (0.01, 0, 0), (0, 0, -0.29), 0.045),
            f"{s} foot": (f"{s}_ankle_roll_link", (-0.03, 0, -0.01), (0.105, 0, -0.01), 0.038),
            f"{s} forearm": (f"{s}_elbow_link", (0, 0, -0.005), (0.18, 0, -0.01), 0.04),
            f"{s} hand": (f"{s}_wrist_yaw_link", (0, 0, 0), (0.13, 0, 0), 0.04)}
    leg = ("thigh", "shin", "foot")
    pairs = [(f"left {a}", f"right {b}") for a in leg for b in leg]
    pairs += [(f"{s} {a}", f"{s} thigh") for s in ("left", "right") for a in ("forearm", "hand")]
    if hips:
        pairs += [(f"{s} {a}", f"{s} hip") for s in ("left", "right") for a in ("forearm", "hand")]
    return LimbDistances(model, capsules, pairs)


class Kinematics:
    """Whole-body poses with given foot positions (flat, facing x) and centre of mass."""

    def __init__(self, model):
        self.m, self.d = model, mujoco.MjData(model)
        self.sites = [model.site(n).id for n in FEET]

    def solve(self, qpos, feet, com, height):
        """Move the pelvis (upright) and legs of ``qpos``; ``com`` is its x, y goal."""
        m, d = self.m, self.d
        q, J = qpos.copy(), np.zeros((6, m.nv))
        q[2], q[3:7] = height, [1, 0, 0, 0]
        for _ in range(100):
            d.qpos[:] = q
            mujoco.mj_forward(m, d)
            shift = com - d.subtree_com[1, :2]
            err = np.abs(shift).max()
            q[:2] += shift
            for i, s in enumerate(self.sites):
                mujoco.mj_jacSite(m, d, J[:3], J[3:], s)
                quat = np.zeros(4)
                mujoco.mju_mat2Quat(quat, d.site_xmat[s])
                e = np.r_[feet[i] - d.site_xpos[s] - np.r_[shift, 0], -quat_log(quat)]
                err = max(err, np.abs(e).max())
                leg = slice(6 + 6 * i, 12 + 6 * i)
                q[7:][6 * i : 6 * i + 6] += np.clip(np.linalg.solve(J[:, leg], e), -0.2, 0.2)
            if err < 1e-9:
                return q
        raise ValueError("the feet cannot reach these positions")

    def balance(self, q):
        """Lower ``q`` until the floor carries the weight. Returns it and the torques."""
        m, d = self.m, self.d
        lo, hi = 0.0, 0.02
        for _ in range(60):
            depth = (lo + hi) / 2
            d.qpos[:], d.qvel[:], d.qacc[:] = q, 0, 0
            d.qpos[2] -= depth
            mujoco.mj_inverse(m, d)
            lo, hi = (depth, hi) if d.qfrc_inverse[2] > 0 else (lo, depth)
        return d.qpos.copy(), d.qfrc_inverse[6:].copy(), d.qfrc_inverse[:6].copy()


def pendulum(zmp, height, dt):
    """Path of a linear inverted pendulum whose support point follows ``zmp`` (N+1, 2)."""
    n, k = len(zmp), height / (9.81 * dt**2)
    A = np.diag(np.full(n, 1 + 2 * k)) - k * (np.eye(n, k=1) + np.eye(n, k=-1))
    A[0], A[-1] = np.eye(n)[0], np.eye(n)[-1]  # start and end at rest over the support
    return np.linalg.solve(A, zmp)


def walk_sketch(feet, dt, steps, length, swing=0.4, both=0.12, start=0.5, lift=0.06):
    """Foot positions (N+1, 2, 3) and support point (N+1, 2) for walking along x."""
    ss = lambda s: np.clip(s, 0, 1) ** 2 * (3 - 2 * np.clip(s, 0, 1))
    T = 2 * start + steps * (swing + both) - both
    t = np.arange(round(T / dt) + 1) * dt
    pos, sole = np.tile(feet, (len(t), 1, 1)), np.r_[SOLE, 0]
    middle = lambda p: p[:, :2].mean(0) + sole
    now = feet.copy()
    knots, points = [0.0, start - 0.3], [middle(now), middle(now)]
    for k in range(steps):
        i, a = k % 2, start + k * (swing + both)  # the left foot first
        x = length * (k + 1) if k < steps - 1 else now[1 - i, 0] - feet[1 - i, 0]
        support = now[1 - i, :2] + sole
        knots += [a, a + swing]
        points += [support, support]
        s = (t - a) / swing
        pos[:, i, 0] = np.where(s > 0, now[i, 0] + (feet[i, 0] + x - now[i, 0]) * ss(s), pos[:, i, 0])
        pos[:, i, 2] += np.where((s > 0) & (s < 1), lift * np.sin(np.pi * np.clip(s, 0, 1)) ** 2, 0)
        now[i, 0] = feet[i, 0] + x
    knots += [T - start + 0.3, T]
    points += [middle(now), middle(now)]
    zmp = np.stack([np.interp(t, knots, np.array(points)[:, c]) for c in range(2)], 1)
    return pos, zmp


def limb_limits(m, clearance=0.02, stiffness=100.0, fade=0.04, hips=False):
    """The extra constraints for ``bounds`` that keep the limbs ``clearance`` [m] apart."""
    apart = limb_distances(m, hips)

    # The barrier pushes even far from its limit, which would hold the arms away from
    # the body. Bending the constraint flat over ``fade`` [m] ends its effect there.
    def limit_distance(x):
        d = np.minimum(apart(x) - clearance, fade)
        return -stiffness * np.where(d > 0, d - d**2 / (2 * fade), d)

    def limit_distance_jac(x):
        d = np.minimum(apart(x) - clearance, fade)
        return -stiffness * (1 - np.maximum(d, 0) / fade)[..., None] * apart.jac(x)

    return dict(extra=limit_distance, extra_jac=limit_distance_jac)


def walk_problem(steps=6, length=0.25, height=0.74, model=None, clearance=0.02, stiffness=100.0):
    """G1 takes ``steps`` steps, the last one to close the stance, and stands still.

    The limbs keep ``clearance`` [m] from each other. ``stiffness`` scales this constraint
    against the torque limits [N m]; None leaves it out.
    """
    m = model or g1()
    kin, dt = Kinematics(m), m.opt.timestep
    q = m.key_qpos[0].copy()
    for leg in (7, 13):
        q[leg], q[leg + 3], q[leg + 4] = -KNEE_BEND / 2, KNEE_BEND, -KNEE_BEND / 2
    feet = np.array([[0, 0.11, 0.035], [0, -0.11, 0.035]])
    q = kin.solve(q, feet, np.array([SOLE, 0]), height)
    q, hold, _ = kin.balance(q)
    x0 = np.r_[q, np.zeros(m.nv)]
    depth = height - q[2]
    feet[:, 2] -= depth
    pos, zmp = walk_sketch(feet, dt, steps, length)
    com = pendulum(zmp, height=0.66, dt=dt)
    qs = [q]
    for f, c in zip(pos[1:], com[1:]):
        qs.append(kin.solve(qs[-1], f, c, q[2]))
    xs = np.c_[qs, np.zeros((len(qs), m.nv))]
    xs[1:-1, m.nq :] = StateSpace(m).diff(xs[2:], xs[:-2])[:, : m.nv] / (2 * dt)
    N, limit = len(xs) - 1, m.actuator_forcerange[:, 1]
    joints = np.r_[[2.0] * 12, [2.0] * 3, [0.5] * 14]
    w = np.r_[[20] * 6, joints, [.02] * m.nv]
    limbs = limb_limits(m, clearance, stiffness) if stiffness is not None else {}
    path, jac = bounds(limit, 2 * m.nv, **limbs)
    p = Problem(x0, xs, N, Q=np.diag(w), R=np.diag(1e-4 * (88 / limit) ** 2), path=path, path_jac=jac, uref=hold,
                Qf=np.diag(np.r_[[20] * 6, joints, [1] * m.nv]), terminal_idx=(0, 1, 2, 3, 4, 5))
    return m, p, xs, np.tile(hold, (N, 1))


def controller(model, p, threads=None, steps=None, length=0.25, grip=0.6):
    """MPC for the walk. With ``steps``, the footholds adapt to the measured state;
    otherwise it follows the fixed sketch in ``p``.

    ``grip`` is the share of the floor's friction that the planner relies on. With less,
    it also takes shorter catching steps, because a far foot pushes at a flat angle.
    """
    model = different_robot(model, "torso_link", friction=grip)
    reach = 0.25 + 0.75 * grip
    dyn = MujocoCPU(model, nthread=threads, central=False)
    mpc = MPC(dyn, p, horizon=40, tau=0.1, feedback=0.5)
    if steps is None:
        return mpc
    return StepMPC(mpc, Stepper(model, p.x0, steps, SOLE, gait=Gait(
        length=length, ahead=(-0.35 * reach, 0.45 * reach), aside=(0.17, 0.42 * reach))))


def walk(c, p, robot, pushes=(), **kwargs):
    """Simulate the controller ``c`` on ``robot``, see ``simulate``."""
    return simulate(c, robot, p, pushes=pushes, limit=robot.actuator_forcerange[:, 1], fallen=0.5, **kwargs)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", action="store_true", help="solve the whole motion once instead of MPC")
    ap.add_argument("--steps", type=int, default=8)
    ap.add_argument("--length", type=float, default=0.25, help="distance between footholds [m]")
    ap.add_argument("--fixed", action="store_true", help="keep the planned footholds")
    ap.add_argument("--grip", type=float, default=0.6, help="share of the friction that the planner relies on")
    ap.add_argument("--noise", type=float, default=0, help="errors of the state estimate, 1 is typical")
    ap.add_argument("--payload", type=float, default=0, help="kg on the torso, unknown to the planner")
    ap.add_argument("--floor", type=float, default=1, help="factor on the friction, unknown to the planner")
    ap.add_argument("--strength", type=float, default=1, help="factor on the torques, unknown to the planner")
    ap.add_argument("--push", type=float, nargs=2, metavar=("X", "Y"), default=(0, 20), help="N s")
    ap.add_argument("--push-at", type=float, nargs="*", default=(1.6, 3.4), help="seconds; the direction alternates")
    ap.add_argument("--phases", type=int, default=50, help="for --plan")
    ap.add_argument("--threads", type=int)
    ap.add_argument("--video", metavar="MP4")
    args = ap.parse_args()

    model, p, xs, us = walk_problem(args.steps, args.length)
    view = (p.goal[0] / 2, 0, 0.65), 2 + 0.55 * p.goal[0], 125, -10
    if args.plan:
        while p.N % args.phases:
            args.phases -= 1
        dyn, start = MujocoCPU(model, nthread=args.threads), time.perf_counter()
        r = HMDDP(dyn, p, Options(phases=args.phases, verbose=True)).solve(xs, us)
        seconds = time.perf_counter() - start
        xs = replay(model, p.x0, r.us, r.xs, r.K, dyn.space)
        print(f"status={r.status} cost={r.cost:.4f} violation={r.max_violation:.1e} "
              f"terminal={r.terminal_error:.1e} iterations={len(r.history)} time={seconds:.1f}s "
              f"replay drift={np.abs(dyn.space.diff(xs, r.xs)).max():.1e}")
        if args.video:
            save_video(model, xs, args.video, *view, goal=p.goal)
        return
    robot = different_robot(g1(soft=False, timestep=0.002), "torso_link", args.payload, args.floor, args.strength)
    sensor = NoisySensor(StateSpace(robot), robot.opt.timestep, args.noise) if args.noise else None
    dt = model.opt.timestep
    pushes = [(round(t / dt), (-1) ** i * np.r_[args.push, 0]) for i, t in enumerate(args.push_at)]
    c = controller(model, p, args.threads, None if args.fixed else args.steps, args.length, args.grip)
    xs, us, times, up = walk(c, p, robot, pushes, extra_steps=60 if args.fixed else 800,
                            latency="measured", sensor=sensor)
    print(f"{'walked' if up else 'FELL after'} {xs[-1, 0] - xs[0, 0]:.3f} m in {len(us) * dt:.2f} s, "
          f"final pelvis error {np.linalg.norm(xs[-1, :3] - p.goal[:3]):.3f} m, "
          f"largest torque {(np.abs(us) / robot.actuator_forcerange[:, 1]).max():.0%} of its limit, "
          f"planning time {1e3 * np.median(times):.0f} ms (median) {1e3 * times.max():.0f} ms (max) for every 20 ms")
    if args.video:
        save_video(model, xs, args.video, *view, decorate=push_arrows(xs, pushes, 0.3), goal=p.goal)


if __name__ == "__main__":
    main()
