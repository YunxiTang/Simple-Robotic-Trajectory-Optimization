"""Harder test systems.

    uv run python -m hm_ddp.examples.systems acrobot
    uv run python -m hm_ddp.examples.systems quadruped --film quadruped.png
    uv run --extra warp python -m hm_ddp.examples.systems arm7 --backend warp --polish

Each builder returns (model, problem, xs_guess, us_guess, options).
"""

import argparse
import time
from dataclasses import replace
from pathlib import Path

import mujoco
import numpy as np

from hm_ddp import HMDDP, MujocoCPU, Options, Problem, SiteKinematics
from hm_ddp.examples.video import add_path, save_video
from hm_ddp.statespace import StateSpace


SKY = """<asset><texture type="skybox" builtin="gradient" rgb1=".95 .97 1" rgb2=".6 .72 .85" width="64" height="384"/></asset>"""


def load(xml):
    return mujoco.MjModel.from_xml_string(xml.replace("<worldbody>", SKY + "<worldbody>", 1))


def bounds(ulim, ndx, state=(), extra=None, extra_jac=None):
    """|u| <= ulim, state bounds [(index, low, high)] and optional state constraints.

    State indices must refer to entries that are plain (not part of a quaternion)
    and have the same index in the state and its tangent.
    """
    ulim = np.asarray(ulim, float)
    nu, idx = len(ulim), [s[0] for s in state]
    lo, hi = np.array([s[1] for s in state]), np.array([s[2] for s in state])
    I, Iu = np.eye(ndx)[idx], np.eye(nu)

    def path(x, u):
        c = [u - ulim, -u - ulim, x[..., idx] - hi, lo - x[..., idx]]
        if extra:
            c.append(extra(x))
        return np.concatenate(c, axis=-1)

    def path_jac(x, u):
        b, m = x.shape[:-1], len(idx)
        jx = [np.zeros((*b, 2 * nu, ndx)), np.broadcast_to(np.concatenate([I, -I]), (*b, 2 * m, ndx))]
        if extra:
            jx.append(extra_jac(x))
        cx = np.concatenate(jx, axis=-2)
        cu = np.zeros((*b, cx.shape[-2], nu))
        cu[..., :nu, :], cu[..., nu : 2 * nu, :] = Iu, -Iu
        return cx, cu

    return path, path_jac


def line(x0, xf, N):
    s = np.linspace(0, 1, N + 1)[:, None]
    return (1 - s) * x0 + s * xf


def acrobot():
    """Swing up a double pendulum with a motor only at the elbow."""
    m = load("""
    <mujoco><option timestep="0.01" integrator="RK4"><flag contact="disable"/></option>
    <worldbody><light pos="0 -3 3"/><camera name="side" pos="0 -7 0" xyaxes="1 0 0 0 0 1"/>
      <body><joint name="q1" axis="0 1 0"/>
        <geom type="capsule" fromto="0 0 0 0 0 -1" size=".05" mass="1" rgba=".2 .5 .8 1"/>
        <body pos="0 0 -1"><joint name="q2" axis="0 1 0"/>
          <geom type="capsule" fromto="0 0 0 0 0 -1" size=".05" mass="1" rgba=".9 .5 .2 1"/>
        </body></body></worldbody>
    <actuator><motor joint="q2"/></actuator></mujoco>""")
    N, x0, xf = 500, np.zeros(4), np.array([np.pi, 0, 0, 0])
    path, jac = bounds([15.0], 4)
    p = Problem(x0, xf, N, Q=0.01 * np.eye(4), R=0.01 * np.eye(1), Qf=np.eye(4),
                path=path, path_jac=jac, terminal_idx=(0, 1, 2, 3))
    return m, p, line(x0, xf, N), np.zeros((N, 1)), Options(phases=50)


def cart_double_pendulum():
    """Swing up two poles on a cart with a short track."""
    m = load("""
    <mujoco><option timestep="0.01" integrator="RK4"><flag contact="disable"/></option>
    <worldbody><light pos="0 -3 3"/><camera name="side" pos="0 -4 0" xyaxes="1 0 0 0 0 1"/>
      <geom type="box" size="1 .02 .01" rgba=".5 .5 .5 1"/>
      <body><joint name="x" type="slide" axis="1 0 0"/>
        <geom type="box" size=".12 .06 .05" mass="1" rgba=".3 .3 .3 1"/>
        <body><joint name="q1" axis="0 1 0"/>
          <geom type="capsule" fromto="0 -.1 0 0 -.1 -.5" size=".025" mass=".3" rgba=".2 .5 .8 1"/>
          <body pos="0 0 -.5"><joint name="q2" axis="0 1 0"/>
            <geom type="capsule" fromto="0 -.1 0 0 -.1 -.5" size=".025" mass=".3" rgba=".9 .5 .2 1"/>
          </body></body></body></worldbody>
    <actuator><motor joint="x"/></actuator></mujoco>""")
    N, x0, xf = 300, np.zeros(6), np.array([0, np.pi, 0, 0, 0, 0])
    path, jac = bounds([30.0], 6, state=[(0, -0.8, 0.8)])
    p = Problem(x0, xf, N, Q=0.01 * np.eye(6), R=0.01 * np.eye(1), Qf=np.eye(6),
                path=path, path_jac=jac, terminal_idx=tuple(range(6)))
    return m, p, line(x0, xf, N), np.zeros((N, 1)), Options(phases=30)


ARM_TORQUE = np.array([320, 320, 176, 176, 110, 40, 40.0])
ARM_LIMIT = np.deg2rad([170, 120, 170, 120, 170, 120, 175])
ARM_BALL, ARM_BALL_R, ARM_TARGET = np.array([0.55, 0.0, 0.55]), 0.18, np.array([0.45, -0.45, 0.45])


def arm7():
    """Move the hand of a 7-joint arm (iiwa-like) around a ball to a point, and stop."""
    lengths, masses = [.34, .2, .2, .2, .2, .13, .1], [4, 4, 3, 2.7, 1.7, 1.8, .4]
    body, z = "", 0.0
    for i, (l, w) in enumerate(zip(lengths, masses)):
        lim = np.rad2deg(ARM_LIMIT[i])
        body += f"""<body pos="0 0 {z}"><joint name="j{i}" axis="{'0 0 1' if i % 2 == 0 else '0 1 0'}"
          range="{-lim} {lim}" damping="0.5" armature="0.1"/>
          <geom type="capsule" fromto="0 0 0 0 0 {l}" size=".05" mass="{w}" rgba=".9 .6 .2 1"/>
          <site name="s{i}" pos="0 0 {l}"/>"""
        z = l
    m = load(f"""
    <mujoco><option timestep="0.01" integrator="implicitfast"><flag contact="disable" limit="disable"/></option>
    <worldbody><light pos="1 -2 3"/><camera name="side" pos="1.7 -1.7 1.3" xyaxes=".7 .7 0 -.3 .3 .9"/>
      <geom type="sphere" size="{ARM_BALL_R}" pos="{' '.join(map(str, ARM_BALL))}" rgba=".6 .6 .6 1"/>
      <geom type="sphere" size=".07" pos="{' '.join(map(str, ARM_TARGET))}" rgba=".1 .8 .2 .4"/>
      {body}{'</body>' * 7}</worldbody>
    <actuator>{''.join(f'<motor joint="j{i}"/>' for i in range(7))}</actuator></mujoco>""")
    links, hand = SiteKinematics(m, ["s3", "s4", "s5", "s6"]), SiteKinematics(m, ["s6"])
    clear = ARM_BALL_R + 0.07  # ball radius, link radius and 2 cm

    def ball(x):
        return clear**2 - ((links.pos(x) - ARM_BALL) ** 2).sum(-1)

    def ball_jac(x):
        return -2 * np.einsum("...si,...sij->...sj", links.pos(x) - ARM_BALL, links.jac(x))

    N, x0 = 200, np.r_[0.7, 0.7, 0, -1.3, 0, 0.6, 0, np.zeros(7)]
    path, jac = bounds(ARM_TORQUE, 14, [(i, -l, l) for i, l in enumerate(ARM_LIMIT)], ball, ball_jac)
    d = mujoco.MjData(m)
    d.qpos[:] = x0[:7]
    mujoco.mj_forward(m, d)
    hold = d.qfrc_bias.copy()
    p = Problem(x0, x0, N, Q=np.diag([0.1] * 7 + [0.1] * 7), R=1e-4 * np.eye(7), Qf=0.01 * np.eye(14),
                path=path, path_jac=jac, terminal_idx=tuple(range(7, 14)), uref=hold,
                terminal_fn=lambda x: hand.pos(x)[..., 0, :] - ARM_TARGET,
                terminal_jac=lambda x: hand.jac(x)[0])
    return m, p, np.tile(x0, (N + 1, 1)), np.tile(hold, (N, 1)), Options(phases=20)


PILLARS = np.array([[1.3, 0.1, 0.45], [2.7, -0.15, 0.45]])  # x, y, radius (with margin)


def quadrotor3d():
    """Fly between pillars and turn around by 180 degrees, starting tilted."""
    rotors = "".join(f'<site name="r{i}" pos="{x} {y} 0"/>' for i, (x, y) in
                     enumerate([(.17, .17), (-.17, .17), (-.17, -.17), (.17, -.17)]))
    pillars = "".join(f'<geom type="cylinder" size="{r - .2} 1" pos="{x} {y} 1" rgba=".6 .6 .6 1"/>'
                      for x, y, r in PILLARS)
    m = load(f"""
    <mujoco><option timestep="0.01" integrator="RK4"><flag contact="disable"/></option>
    <worldbody><light pos="2 -3 5"/><camera name="side" pos="2 -3.5 4.5" xyaxes="1 0 0 0 .75 .65"/>
      <geom type="plane" size="4 3 .1" pos="2 0 0" rgba=".6 .6 .6 1"/>{pillars}
      <body><freejoint/><inertial pos="0 0 0" mass="1" diaginertia=".01 .01 .02"/>
        <geom type="box" size=".17 .02 .01" euler="0 0 45" rgba=".2 .5 .8 1"/>
        <geom type="box" size=".17 .02 .01" euler="0 0 -45" rgba=".9 .5 .2 1"/>{rotors}</body>
    </worldbody><actuator>{''.join(f'<motor site="r{i}" gear="0 0 1 0 0 {(-1) ** i * .05}"/>'
                                   for i in range(4))}</actuator></mujoco>""")

    def pillar(x):
        return PILLARS[:, 2] ** 2 - ((x[..., None, :2] - PILLARS[:, :2]) ** 2).sum(-1)

    def rest(x, u):
        return np.concatenate([pillar(x), 0.2 - x[..., 2:3], u - 6.0, 0.2 - u], axis=-1)

    def rest_jac(x, u):
        cx, cu = np.zeros((*x.shape[:-1], 11, 12)), np.zeros((*x.shape[:-1], 11, 4))
        cx[..., :2, :2] = -2 * (x[..., None, :2] - PILLARS[:, :2])
        cx[..., 2, 2] = -1
        cu[..., 3:7, :], cu[..., 7:11, :] = np.eye(4), -np.eye(4)
        return cx, cu

    N = 300
    a = 0.5
    x0 = np.r_[0, 0, 1, np.cos(a / 2), np.sin(a / 2), 0, 0, np.zeros(6)]
    xf = np.r_[4, 0, 1, 0, 0, 0, 1, np.zeros(6)]
    Q = np.diag([.1] * 3 + [.1] * 3 + [.1] * 6)
    p = Problem(x0, xf, N, Q=Q, R=0.05 * np.eye(4), Qf=10 * np.eye(12), path=rest, path_jac=rest_jac,
                terminal_idx=tuple(range(12)), uref=np.full(4, 9.81 / 4))
    xs = np.tile(x0, (N + 1, 1))
    xs[:, :3] = line(x0[:3], xf[:3], N)
    return m, p, xs, np.full((N, 4), 9.81 / 4), Options(phases=30)


LEGS = np.array([0, 0.8, -1.4, 0, 0.8, -1.4, 0, -0.8, 1.4, 0, -0.8, 1.4])  # knees inward
FOOTPRINT = np.array([[0.36, 0.22, 0.027], [0.36, -0.22, 0.027], [-0.36, 0.22, 0.027], [-0.36, -0.22, 0.027]])
ANYMAL = Path(__file__).parent / "assets" / "anymal_c" / "anymal_c.xml"
FEET = ("LF", "RF", "LH", "RH")
LEG_TORQUE = 80.0  # the actuator force limit in the ANYmal model


def anymal():
    """ANYmal C on a floor, with torque motors and contacts only at the feet."""
    spec = mujoco.MjSpec.from_file(str(ANYMAL))
    spec.option.timestep = 0.01
    spec.option.integrator = mujoco.mjtIntegrator.mjINT_IMPLICITFAST
    # Simplified like Menagerie's MJX version of this model. A higher impratio lets loaded
    # feet creep less, but at 100 (Menagerie's value) the solver converges far slower.
    spec.option.cone, spec.option.impratio = mujoco.mjtCone.mjCONE_PYRAMIDAL, 10
    for j in spec.joints:
        if j.type == mujoco.mjtJoint.mjJNT_HINGE:
            j.frictionloss = 0
    for g in spec.geoms:
        g.contype = g.conaffinity = 0
        if g.classname.name == "foot":
            g.contype, g.condim = 1, 3
            g.name = g.parent.name[:2]
    for a in spec.actuators:
        a.set_to_motor()
        a.forcelimited = a.ctrllimited = False  # the solver enforces the limits
    spec.worldbody.add_geom(type=mujoco.mjtGeom.mjGEOM_PLANE, size=[8, 8, 0.1], contype=0,
                            conaffinity=1, rgba=[0.6, 0.6, 0.6, 1])
    spec.worldbody.add_light(pos=[0, -2, 4], dir=[0, 0.4, -1], diffuse=[0.5] * 3)
    spec.worldbody.add_camera(name="side", pos=[2, -2.4, 1.3], xyaxes=[0.77, 0.64, 0, -0.22, 0.27, 0.94])
    spec.add_texture(type=mujoco.mjtTexture.mjTEXTURE_SKYBOX, width=64, height=384,
                     builtin=mujoco.mjtBuiltin.mjBUILTIN_GRADIENT, rgb1=[.95, .97, 1], rgb2=[.6, .72, .85])
    return spec.compile()


def stance(m, trunk, feet, legs):
    """Joint positions that put the feet at ``feet`` for a trunk pose, starting from ``legs``."""
    d, J, ids = mujoco.MjData(m), np.zeros((3, m.nv)), [m.geom(n).id for n in FEET]
    d.qpos[:] = np.r_[trunk, legs]
    for _ in range(100):
        mujoco.mj_forward(m, d)
        for i, g in enumerate(ids):
            mujoco.mj_jacGeom(m, d, J, None, g)
            leg = slice(3 * i, 3 * i + 3)
            step = np.linalg.solve(J[:, 6:][:, leg], feet[i] - d.geom_xpos[g])
            d.qpos[7:][leg] += np.clip(step, -0.2, 0.2)
        if np.abs(d.geom_xpos[ids] - feet).max() < 1e-10:
            break
    mujoco.mj_forward(m, d)
    if not np.allclose(d.geom_xpos[ids], feet, atol=1e-8):
        raise ValueError("the feet cannot reach these positions")
    return d.qpos.copy()


def settle(m, qpos):
    """Hold a pose with joint PD control until at rest. Returns the state and torques."""
    d = mujoco.MjData(m)
    d.qpos[:] = qpos
    # at a 1 ms step, since the controller is too stiff for 10 ms
    dt, m.opt.timestep = m.opt.timestep, 0.001
    for _ in range(3000):
        d.ctrl[:] = np.clip(800 * (qpos[7:] - d.qpos[7:]) - 20 * d.qvel[6:], -LEG_TORQUE, LEG_TORQUE)
        mujoco.mj_step(m, d)
    m.opt.timestep = dt
    return np.r_[d.qpos, d.qvel], d.ctrl.copy(), d.geom_xpos[[m.geom(n).id for n in FEET]].copy()


def quadruped():
    """ANYmal C stands up from a crouch and twists its trunk, with all feet in contact."""
    m = anymal()
    crouch = stance(m, [0, 0, 0.36, 1, 0, 0, 0], FOOTPRINT, LEGS)
    x0, hold, feet = settle(m, crouch)
    # goal: higher and twisted, with the feet where they stand
    yaw = 0.3
    trunk = [*x0[:2], 0.52, np.cos(yaw / 2), 0, 0, np.sin(yaw / 2)]
    xf = np.r_[stance(m, trunk, feet, x0[7:19]), np.zeros(18)]
    N = 100
    w = np.r_[[1] * 6, [.01] * 12, [.01] * 18]
    path, jac = bounds([LEG_TORQUE] * 12, 36)
    p = Problem(x0, xf, N, Q=np.diag(w), R=1e-4 * np.eye(12), Qf=np.diag(w * 10 + np.r_[[0] * 18, [1] * 18]),
                path=path, path_jac=jac, terminal_idx=(0, 1, 2, 3, 4, 5))
    return m, p, np.tile(x0, (N + 1, 1)), np.tile(hold, (N, 1)), Options(phases=10)


def trot_sketch(feet, com, dt, steps, swing, stand, height):
    """Trunk travel (N+1,) and foot positions (N+1, 4, 3) for a trot along x.

    Diagonal pairs swing in turn. Every foothold is centred under the hip at the middle
    of the stance that follows, so this is only kinematics and says nothing on forces.
    """
    ss = lambda s: np.clip(s, 0, 1) ** 2 * (3 - 2 * np.clip(s, 0, 1))
    period = swing + stand
    T = 2 * 0.2 + steps * period  # 0.2 s of standing at each end
    t = np.arange(round(T / dt) + 1) * dt
    # constant speed, with a ramp of one step at each end
    speed = lambda t: ss((t - 0.1) / period) * ss((T - 0.1 - t) / period)
    travel = np.r_[0, np.cumsum(speed(t[:-1] + dt / 2)) * dt]
    travel *= com / travel[-1]
    pos = np.tile(feet, (len(t), 1, 1))
    for i in range(4):
        starts = 0.2 + period * np.arange(i in (1, 2), steps, 2)  # LF + RH, then RF + LH
        x = 0.0
        for k, a in enumerate(starts):
            b = a + swing
            mid = (b + starts[k + 1]) / 2 if k + 1 < len(starts) else T
            new = np.interp(mid, t, travel)
            s = (t - a) / swing
            pos[:, i, 0] = np.where(s > 0, feet[i, 0] + x + (new - x) * ss(s), pos[:, i, 0])
            pos[:, i, 2] += np.where((s > 0) & (s < 1), height * np.sin(np.pi * np.clip(s, 0, 1)) ** 2, 0)
            x = new
    return travel, pos


def trot_problem(com, steps):
    """ANYmal C walks ``com`` metres with a trot, from standing to standing."""
    m = anymal()
    x0, hold, feet = settle(m, stance(m, [0, 0, 0.50, 1, 0, 0, 0], FOOTPRINT, LEGS))
    dt = m.opt.timestep
    travel, pos = trot_sketch(feet, com, dt, steps, swing=0.3, stand=0.06, height=0.08)
    q, legs = [], x0[7:19]
    for x, p in zip(travel, pos):
        q.append(stance(m, x0[:7] + np.r_[x, np.zeros(6)], p, legs))
        legs = q[-1][7:]
    xs = np.c_[q, np.zeros((len(q), 18))]
    xs[1:-1, 19:] = StateSpace(m).diff(xs[2:], xs[:-2])[:, :18] / (2 * dt)
    N = len(xs) - 1
    w = np.r_[[20] * 6, [2] * 12, [.02] * 18]
    path, jac = bounds([LEG_TORQUE] * 12, 36)
    p = Problem(x0, xs, N, Q=np.diag(w), R=1e-4 * np.eye(12), Qf=np.diag(np.r_[[20] * 6, [2] * 12, [1] * 18]),
                path=path, path_jac=jac, terminal_idx=(0, 1, 2, 3, 4, 5), uref=hold)
    return m, p, xs, np.tile(hold, (N, 1))


def quadruped_trot():
    """ANYmal C walks 1.2 m with a trot, from standing to standing.

    Only the gait timing and a kinematic sketch are given (as the reference and the
    guess). The torques, contact forces and the motion that they allow are optimized.
    """
    m, p, xs, us = trot_problem(com=1.2, steps=6)
    return m, p, xs, us, Options(phases=p.N // 2)


SYSTEMS = {f.__name__: f for f in (acrobot, cart_double_pendulum, arm7, quadrotor3d, quadruped, quadruped_trot)}


# Contacts need more care in float32: finite-difference steps for (positions, velocities,
# controls), see MujocoWarp, and solver options that end stalled passes early.
WARP_EPS = dict.fromkeys(["quadruped", "quadruped_trot"], (5e-5, 3e-3, 2e-2))
WARP_OPTIONS = {"quadruped": dict(phases=5, merge=True, max_inner=40)}


# Camera (lookat, distance, azimuth, elevation) for the videos
VIEWS = {
    "acrobot": ((0, 0, 0), 5.5, 90, 0),
    "cart_double_pendulum": ((0, 0, 0), 3.2, 90, -8),
    "arm7": ((0.2, -0.1, 0.6), 2.4, 60, -15),
    "quadrotor3d": ((2, 0, 1), 5, 90, -89),
    "quadruped": ((0, 0, 0.32), 2.6, 125, -15),
    "quadruped_trot": ((0.6, 0, 0.3), 3.6, 110, -12),
}


def replay(model, x0, us, xs=None, K=None, space=None):
    """Plain mj_step simulation, open loop or with the solver's feedback gains."""
    d = mujoco.MjData(model)
    d.qpos[:], d.qvel[:] = x0[: model.nq], x0[model.nq :]
    out = [x0]
    for t, u in enumerate(us):
        d.ctrl[:] = u if K is None else u + K[t] @ space.diff(out[-1], xs[t])
        mujoco.mj_step(model, d)
        out.append(np.r_[d.qpos, d.qvel])
    return np.array(out)


def film(model, xs, filename, frames=6, size=(320, 320)):
    from PIL import Image

    d, images = mujoco.MjData(model), []
    with mujoco.Renderer(model, *size) as r:
        for t in np.linspace(0, len(xs) - 1, frames).astype(int):
            d.qpos[:] = xs[t, : model.nq]
            mujoco.mj_forward(model, d)
            r.update_scene(d, camera="side")
            images.append(r.render())
    Image.fromarray(np.concatenate(images, axis=1)).save(filename)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("system", choices=SYSTEMS)
    ap.add_argument("--backend", choices=["cpu", "warp"], default="cpu")
    ap.add_argument("--device")
    ap.add_argument("--threads", type=int)
    ap.add_argument("--polish", action="store_true", help="refine the result with the cpu backend")
    ap.add_argument("--film", metavar="PNG", help="save snapshots of the motion")
    ap.add_argument("--video", metavar="MP4", help="save a video of the replayed motion")
    args = ap.parse_args()
    model, p, xs, us, options = SYSTEMS[args.system]()
    options.verbose = True
    polish_options = options
    if args.backend == "warp":
        options = replace(options, **WARP_OPTIONS.get(args.system, {}))
        from hm_ddp.warp_dynamics import MujocoWarp

        dyn = MujocoWarp(model, device=args.device, eps=WARP_EPS.get(args.system, 2e-2))
    else:
        dyn = MujocoCPU(model, nthread=args.threads)
    t0 = time.perf_counter()
    r = HMDDP(dyn, p, options).solve(xs, us)
    t1 = time.perf_counter() - t0
    if args.polish:
        print("polishing with float64 MuJoCo")
        dyn = MujocoCPU(model, nthread=args.threads)
        r = HMDDP(dyn, p, polish_options).solve(r.xs, r.us, r.penalty)
    closed = replay(model, p.x0, r.us, r.xs, r.K, dyn.space)
    drift = np.abs(dyn.space.diff(closed, r.xs)).max()
    print(f"{args.system}: status={r.status} cost={r.cost:.5f} violation={r.max_violation:.1e} "
          f"terminal={r.terminal_error:.1e} gap={r.max_gap:.1e} iterations={len(r.history)} "
          f"time={t1:.2f}s replay drift={drift:.1e}")
    if args.film:
        film(model, r.xs, args.film)
    if args.video:
        path = closed[::6, :3] if args.system == "quadrotor3d" else ()
        goal = None if args.system == "arm7" else p.goal  # the arm's goal is a point
        save_video(model, closed, args.video, *VIEWS[args.system],
                   decorate=lambda scene, _: add_path(scene, path), goal=goal)


if __name__ == "__main__":
    main()
