"""Harder test systems.

    uv run python -m hm_ddp.examples.systems acrobot
    uv run python -m hm_ddp.examples.systems quadruped --film quadruped.png
    uv run --extra warp python -m hm_ddp.examples.systems ur5e --backend warp --polish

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


UR5E = Path(__file__).parent / "assets" / "universal_robots_ur5e" / "ur5e.xml"
X2 = Path(__file__).parent / "assets" / "skydio_x2" / "assets"  # only the look of the quadrotor
UR5E_TORQUE = np.array([150, 150, 150, 28, 28, 28.0])  # the actuator force limits in the model
UR5E_SPEED = np.pi  # rad/s, the data sheet's limit for all joints
UR5E_POSE = np.deg2rad([-145, -70, 90, -110, -90, 0])  # the tool points down
BALL, BALL_R, UR5E_TARGET = np.array([0.55, 0.0, 0.4]), 0.15, np.array([0.4, -0.45, 0.3])


def ur5e_model():
    """A UR5e on the floor, driven by joint torques, with a ball in its way."""
    spec = mujoco.MjSpec.from_file(str(UR5E))
    spec.option.timestep = 0.01
    for items in (spec.keys, spec.actuators):
        for item in list(items):
            spec.delete(item)
    for g in spec.geoms:
        g.contype = g.conaffinity = 0
    for j in spec.joints:
        spec.add_actuator(name=j.name, target=j.name, trntype=mujoco.mjtTrn.mjTRN_JOINT)
    for i in range(5):
        spec.body("forearm_link").add_site(name=f"forearm{i}", pos=[0, 0, 0.098 * i])
    for i in (1, 2, 3):
        spec.body(f"wrist_{i}_link").add_site(name=f"wrist{i}")

    def scenery(name, kind, pos, size, rgba):
        spec.worldbody.add_geom(name=name, type=kind, pos=pos, size=size, rgba=rgba, contype=0, conaffinity=0)

    sphere = mujoco.mjtGeom.mjGEOM_SPHERE
    scenery("floor", mujoco.mjtGeom.mjGEOM_PLANE, [0, 0, 0], [3, 3, 0.1], [0.8, 0.8, 0.8, 1])
    scenery("ball", sphere, BALL, [BALL_R, 0, 0], [0.8, 0.45, 0.35, 1])
    scenery("target", sphere, UR5E_TARGET, [0.03, 0, 0], [0.1, 0.8, 0.2, 0.5])
    spec.worldbody.add_light(pos=[1, -1, 3], dir=[-0.2, 0.3, -1], diffuse=[0.6] * 3, cutoff=80)
    spec.worldbody.add_camera(name="side", pos=[1.7, -1.4, 1.2], xyaxes=[0.7, 0.7, 0, -0.3, 0.3, 0.9])
    spec.add_texture(type=mujoco.mjtTexture.mjTEXTURE_SKYBOX, width=64, height=384,
                     builtin=mujoco.mjtBuiltin.mjBUILTIN_GRADIENT, rgb1=[.95, .97, 1], rgb2=[.6, .72, .85])
    return spec.compile()


def ur5e():
    """A UR5e moves its tool around a ball to a point, and stops there with the tool pointing down."""
    m = ur5e_model()
    links = SiteKinematics(m, [f"forearm{i}" for i in range(5)] + ["wrist2", "wrist3", "attachment_site"])
    tool = SiteKinematics(m, ["attachment_site", "wrist3"])
    clear = BALL_R + 0.07  # ball radius, link radius (4 cm) and 3 cm

    def ball(x):
        return clear**2 - ((links.pos(x) - BALL) ** 2).sum(-1)

    def ball_jac(x):
        return -2 * np.einsum("...si,...sij->...sj", links.pos(x) - BALL, links.jac(x))

    def goal(x):
        tip, wrist = np.moveaxis(tool.pos(x), -2, 0)
        return np.concatenate([tip - UR5E_TARGET, (tip - wrist)[..., :2]], -1)

    def goal_jac(x):
        tip, wrist = tool.jac(x)
        return np.concatenate([tip, (tip - wrist)[:2]])

    N, x0 = 200, np.r_[UR5E_POSE, np.zeros(6)]
    limits = [(i, *m.jnt_range[i]) for i in range(6)] + [(6 + i, -UR5E_SPEED, UR5E_SPEED) for i in range(6)]
    path, jac = bounds(UR5E_TORQUE, 12, limits, ball, ball_jac)
    d = mujoco.MjData(m)
    d.qpos[:] = UR5E_POSE
    mujoco.mj_forward(m, d)
    hold = d.qfrc_bias.copy()
    p = Problem(x0, x0, N, Q=0.1 * np.eye(12), R=1e-4 * np.eye(6), Qf=0.01 * np.eye(12),
                path=path, path_jac=jac, terminal_idx=tuple(range(6, 12)), uref=hold,
                terminal_fn=goal, terminal_jac=goal_jac)
    return m, p, np.tile(x0, (N + 1, 1)), np.tile(hold, (N, 1)), Options(phases=20)


# Obstacles of the 3D quadrotor, with a margin of 0.2 m (drawn without it)
# A gate of two pillars with a ball between them, a pillar in the middle, and another gate. The
# straight line misses the centres a little: through a centre, the gradient would not push it away.
PILLARS = np.array([[1.0, 0.7, 0.45], [1.0, -0.6, 0.45], [1.8, 0.12, 0.45], [1.8, 1.4, 0.45],
                    [1.8, -1.2, 0.45], [2.6, 0.6, 0.45], [2.6, -0.7, 0.45]])  # x, y, radius
BALLS = np.array([[1.0, 0.05, 0.85, 0.5], [2.6, -0.05, 1.15, 0.5]])  # x, y, z, radius


def quadrotor3d():
    """Fly through a cluster of pillars and floating balls and turn around by 180 degrees,
    starting tilted."""
    rotors = "".join(f'<site name="r{i}" pos="{x} {y} 0"/>' for i, (x, y) in
                     enumerate([(.17, .17), (-.17, .17), (-.17, -.17), (.17, -.17)]))
    obstacles = "".join(f'<geom type="cylinder" size="{r - .2} .8" pos="{x} {y} .8" rgba=".6 .6 .6 1"/>'
                        for x, y, r in PILLARS)
    obstacles += "".join(f'<geom type="sphere" size="{r - .2}" pos="{x} {y} {z}" rgba=".6 .6 .6 1"/>'
                         for x, y, z, r in BALLS)
    # Looks like a Skydio X2 at half size, so that it clears the obstacles (massless mesh, rotors
    # near z = 0); mass, inertia and rotors are its own
    m = load(f"""
    <mujoco><compiler meshdir="{X2}" texturedir="{X2}"/>
    <option timestep="0.01" integrator="RK4"><flag contact="disable"/></option>
    <asset><texture type="2d" file="X2_lowpoly_texture_SpinningProps_1024.png"/>
      <material name="x2" texture="X2_lowpoly_texture_SpinningProps_1024"/>
      <mesh file="X2_lowpoly.obj" scale=".005 .005 .005"/></asset>
    <worldbody><light pos="2 -3 5"/><camera name="side" pos="2 -3.5 4.5" xyaxes="1 0 0 0 .75 .65"/>
      <geom type="plane" size="8 8 .1" pos="2 0 0" rgba=".6 .6 .6 1"/>{obstacles}
      <body><freejoint/><inertial pos="0 0 0" mass="1" diaginertia=".01 .01 .02"/>
        <geom type="mesh" mesh="X2_lowpoly" material="x2" quat="0 0 1 1" pos="0 0 -.0325" mass="0"
              contype="0" conaffinity="0" group="2"/>{rotors}</body>
    </worldbody><actuator>{''.join(f'<motor site="r{i}" gear="0 0 1 0 0 {(-1) ** i * .05}"/>'
                                   for i in range(4))}</actuator></mujoco>""")
    n = len(PILLARS) + len(BALLS)

    def rest(x, u):
        pillar = PILLARS[:, 2] ** 2 - ((x[..., None, :2] - PILLARS[:, :2]) ** 2).sum(-1)
        ball = BALLS[:, 3] ** 2 - ((x[..., None, :3] - BALLS[:, :3]) ** 2).sum(-1)
        return np.concatenate([pillar, ball, 0.2 - x[..., 2:3], u - 6.0, 0.2 - u], axis=-1)

    def rest_jac(x, u):
        cx, cu = np.zeros((*x.shape[:-1], n + 9, 12)), np.zeros((*x.shape[:-1], n + 9, 4))
        cx[..., :len(PILLARS), :2] = -2 * (x[..., None, :2] - PILLARS[:, :2])
        cx[..., len(PILLARS):n, :3] = -2 * (x[..., None, :3] - BALLS[:, :3])
        cx[..., n, 2] = -1
        cu[..., n + 1:n + 5, :], cu[..., n + 5:n + 9, :] = np.eye(4), -np.eye(4)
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
    return anymal_spec().compile()


def anymal_spec():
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
    return spec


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


TIDYBOT = Path(__file__).parent / "assets" / "stanford_tidybot" / "tidybot.xml"
TIDYBOT_POSE = [0, 0, 0, 0, 0.26179939, np.pi, -2.26892803, 0, 0.95993109, np.pi / 2]  # Menagerie's "home"
TABLES = np.array([[0.62, 0.0], [4.3, 1.2]])  # the second one is wider and higher
TABLE_R, TABLE_H = np.array([0.22, 0.32]), np.array([0.70, 0.90])
POSTS, POST_R = np.array([[2.2, -0.15], [2.2, 0.85]]), 0.12
BASE_R, LINK_R = 0.32, 0.08  # of the robot's base and arm, with margins of about 3 cm
CUP_R, CUP_H, CUP_TILT = 0.04, 0.12, np.deg2rad(3)
CUP_GOAL = np.array([*TABLES[1], TABLE_H[1] + 0.01])  # bottom of the cup, 1 cm above the table


def tidybot():
    """TidyBot, a base that drives in any direction with a 7-joint arm, holding a cup.

    There are no contacts: the fingers are fixed and the cup is a part of the hand.
    """
    spec = mujoco.MjSpec.from_file(str(TIDYBOT))
    spec.option.timestep = 0.02
    fingers = [j for j in spec.joints if not j.name.startswith("joint_")]
    for items in (spec.keys, spec.equalities, spec.actuators, spec.tendons, spec.excludes, fingers):
        for item in list(items):
            spec.delete(item)
    for g in spec.geoms:
        g.contype = g.conaffinity = 0
    for j in spec.joints:
        spec.add_actuator(name=j.name, target=j.name, trntype=mujoco.mjtTrn.mjTRN_JOINT)
    # the y axis of the hand points down in TIDYBOT_POSE, and the cup is between the pads
    hand, middle, down = spec.body("bracelet_link"), np.array([0, 0, -0.193]), np.array([0, CUP_H / 2, 0])
    hand.add_geom(name="cup", type=mujoco.mjtGeom.mjGEOM_CYLINDER, fromto=[*(middle + down), *(middle - down)],
                  size=[CUP_R, 0, 0], mass=0.3, contype=0, conaffinity=0, rgba=[0.2, 0.5, 0.9, 1])
    hand.add_site(name="cup_bottom", pos=middle + down)
    hand.add_site(name="cup_top", pos=middle - down)
    for name in ("forearm", "spherical_wrist_1", "spherical_wrist_2", "bracelet"):
        spec.body(f"{name}_link").add_site(name=name)
    spec.body("forearm_link").add_site(name="mid_forearm", pos=[0, -0.12, 0])

    def scenery(kind, pos, size, rgba):
        spec.worldbody.add_geom(type=kind, pos=pos, size=size, rgba=rgba, contype=0, conaffinity=0)

    cylinder = mujoco.mjtGeom.mjGEOM_CYLINDER
    scenery(mujoco.mjtGeom.mjGEOM_PLANE, [2, 0.5, 0], [8, 8, 0.1], [0.8, 0.8, 0.8, 1])
    for (x, y), radius, h in zip(TABLES, TABLE_R, TABLE_H):
        scenery(cylinder, [x, y, h - 0.015], [radius, 0.015, 0], [0.75, 0.6, 0.45, 1])
        scenery(cylinder, [x, y, h / 2 - 0.015], [0.04, h / 2 - 0.015, 0], [0.4, 0.4, 0.4, 1])
    for x, y in POSTS:
        scenery(cylinder, [x, y, 0.6], [POST_R, 0.6, 0], [0.8, 0.45, 0.35, 1])
    scenery(cylinder, CUP_GOAL + [0, 0, CUP_H / 2], [CUP_R * 1.1, CUP_H / 2, 0], [0.1, 0.8, 0.2, 0.4])
    spec.worldbody.add_light(pos=[2, -1, 6], dir=[0, 0.2, -1], diffuse=[0.6] * 3, cutoff=80)
    spec.worldbody.add_camera(name="side", pos=[2.2, -4.2, 3.2], xyaxes=[1, 0, 0, 0, 0.5, 0.87])
    spec.add_texture(type=mujoco.mjtTexture.mjTEXTURE_SKYBOX, width=64, height=384,
                     builtin=mujoco.mjtBuiltin.mjBUILTIN_GRADIENT, rgb1=[.95, .97, 1], rgb2=[.6, .72, .85])
    return spec.compile()


def mobile_manipulator():
    """TidyBot carries a full cup between two posts to a higher and wider table.

    The cup stays within 3 degrees of upright. Only its final position is given: where the
    base stops and how the arm lifts and reaches are up to the solver.
    """
    m = tidybot()
    cup = SiteKinematics(m, ["cup_bottom", "cup_top"])
    arm = SiteKinematics(m, ["forearm", "mid_forearm", "spherical_wrist_1", "spherical_wrist_2", "bracelet",
                             "cup_bottom"])
    margin = np.r_[np.full(5, 0.055), 0.005]  # height of these points above the tables
    obstacles = np.r_[POSTS, TABLES]  # for the base; the arm only avoids the posts
    clear_base = np.r_[[POST_R + BASE_R] * 2, TABLE_R + BASE_R] ** 2
    clear_arm = (POST_R + LINK_R) ** 2
    tilt = np.sin(CUP_TILT) / np.sqrt(2)  # for both directions together

    def floor(xy):
        """The height to stay above, a smooth step up to the second table, and its gradient."""
        d = (xy - TABLES[1]) / 0.65
        s = (d**2).sum(-1)
        rise = (TABLE_H[1] - TABLE_H[0]) * np.exp(-(s**4))
        return TABLE_H[0] + rise, -8 / 0.65 * (rise * s**3)[..., None] * d

    def keep(x):
        """The base and the arm clear the obstacles, the cup is upright and both stay above the tables."""
        base = clear_base - ((x[..., None, :2] - obstacles) ** 2).sum(-1)
        pos, ends = arm.pos(x), cup.pos(x)[..., :2]
        far = clear_arm - ((pos[..., None, :2] - POSTS) ** 2).sum(-1)
        low = floor(pos[..., :2])[0] + margin - pos[..., 2]
        lean = (ends[..., 1, :] - ends[..., 0, :]) / CUP_H  # horizontal part of the cup's axis
        return np.concatenate([base, far.reshape(*x.shape[:-1], -1), lean - tilt, -lean - tilt, low], -1)

    def keep_jac(x):
        b = x.shape[:-1]
        base = np.zeros((*b, len(obstacles), 20))
        base[..., :2] = -2 * (x[..., None, :2] - obstacles)
        xy, J, ends = arm.pos(x)[..., :2], arm.jac(x), cup.jac(x)[..., :2, :]
        far = -2 * np.einsum("...spi,...sij->...spj", xy[..., None, :] - POSTS, J[..., :2, :]).reshape(*b, -1, 20)
        low = np.einsum("...si,...sij->...sj", floor(xy)[1], J[..., :2, :]) - J[..., 2, :]
        lean = (ends[..., 1, :, :] - ends[..., 0, :, :]) / CUP_H
        return np.concatenate([base, far, lean, -lean, low], -2)

    N, x0 = 300, np.r_[TIDYBOT_POSE, np.zeros(10)]
    force = np.array([150, 150, 60] + [105] * 4 + [52] * 3)  # assumed for the base, N and N m
    speed = [1, 1, 1.5] + [1.39] * 4 + [1.22] * 3  # m/s and rad/s, also assumed for the base
    limits = [(3 + j, *m.jnt_range[3 + j]) for j in (1, 3, 5)] + [(10 + j, -v, v) for j, v in enumerate(speed)]
    path, jac = bounds(force, 20, limits, keep, keep_jac)
    d = mujoco.MjData(m)
    d.qpos[:] = x0[:10]
    mujoco.mj_forward(m, d)
    hold = d.qfrc_bias.copy()
    p = Problem(x0, x0, N, Q=np.diag([0] * 3 + [0.2] * 7 + [0.1] * 10), R=np.diag(0.1 / force**2),
                Qf=np.diag([0] * 3 + [0.2] * 7 + [0.1] * 10), path=path, path_jac=jac,
                terminal_idx=tuple(range(10, 20)), uref=hold,
                terminal_fn=lambda x: cup.pos(x)[..., 0, :] - CUP_GOAL, terminal_jac=lambda x: cup.jac(x)[0])
    # guess: the base moves in a straight line and the arm does not
    xs = np.tile(x0, (N + 1, 1))
    xs[:, :2] = line(np.zeros(2), TABLES[1] - [0.7, 0], N)
    return m, p, xs, np.tile(hold, (N, 1)), Options(phases=10)


SYSTEMS = {f.__name__: f for f in (acrobot, cart_double_pendulum, ur5e, quadrotor3d, quadruped, quadruped_trot,
                                   mobile_manipulator)}


# Contacts need more care in float32: finite-difference steps for (positions, velocities,
# controls), see MujocoWarp, and solver options that end stalled passes early.
WARP_EPS = dict.fromkeys(["quadruped", "quadruped_trot"], (5e-5, 3e-3, 2e-2))
WARP_EPS["ur5e"] = (2e-2, 2e-2, 1.0)  # small torques hardly move the arm, so rounding would dominate
WARP_OPTIONS = {"quadruped": dict(phases=5, merge=True, max_inner=40)}


# Camera (lookat, distance, azimuth, elevation) for the videos
VIEWS = {
    "acrobot": ((0, 0, 0), 5.5, 90, 0),
    "cart_double_pendulum": ((0, 0, 0), 3.2, 90, -8),
    "ur5e": ((0.25, -0.02, 0.36), 1.75, 145, -22),
    "quadrotor3d": ((2, 0.1, 0.9), 5.0, 90, -60),
    "quadruped": ((0, 0, 0.32), 2.6, 125, -15),
    "quadruped_trot": ((0.6, 0, 0.3), 3.6, 110, -12),
    "mobile_manipulator": ((1.95, 0.45, 0.6), 4.9, 75, -28),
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


def refine(model, p, r, options, impratio, threads=None):
    """Solve again from the solution ``r`` with stiffer friction, in one stage for each ``impratio``.

    Loaded feet creep less then, but solving with a high value from the start takes far longer.
    Changes ``model``.
    """
    for value in impratio:
        model.opt.impratio = value
        r = HMDDP(MujocoCPU(model, nthread=threads), p, options).solve(r.xs, r.us)
        print(f"impratio {value:g}: status={r.status} cost={r.cost:.5f} iterations={len(r.history)}")
    return r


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
    ap.add_argument("--impratio", type=float, nargs="+", default=[], metavar="X",
                    help="then refine with stiffer friction, e.g. 30 100 for quadruped_trot (cpu)")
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
    if args.impratio:
        r = refine(model, p, r, polish_options, args.impratio, args.threads)
        t1 = time.perf_counter() - t0
    closed = replay(model, p.x0, r.us, r.xs, r.K, dyn.space)
    drift = np.abs(dyn.space.diff(closed, r.xs)).max()
    print(f"{args.system}: status={r.status} cost={r.cost:.5f} violation={r.max_violation:.1e} "
          f"terminal={r.terminal_error:.1e} gap={r.max_gap:.1e} iterations={len(r.history)} "
          f"time={t1:.2f}s replay drift={drift:.1e}")
    if args.film:
        film(model, r.xs, args.film)
    if args.video:
        path = closed[::6, :3] if args.system == "quadrotor3d" else ()
        goal = None if args.system in ("ur5e", "mobile_manipulator") else p.goal  # their goal is a point
        save_video(model, closed, args.video, *VIEWS[args.system],
                   decorate=lambda scene, _: add_path(scene, path), goal=goal)


if __name__ == "__main__":
    main()
