import mujoco
import numpy as np
import pytest

from hm_ddp import MujocoCPU
from hm_ddp.dynamics import central_difference, forward_difference
from hm_ddp.examples import humanoid
from hm_ddp.examples.stepping import Stepper


@pytest.fixture(scope="module")
def setup():
    return humanoid.walk_problem(steps=4)


def test_sketch_starts_balanced_and_keeps_the_feet_down(setup):
    model, p, xs, us = setup
    kin = humanoid.Kinematics(model)
    kin.d.qpos[:] = p.x0[: model.nq]
    _, _, root = kin.balance(p.x0[: model.nq] + np.r_[0, 0, 0.005, np.zeros(model.nq - 3)])
    assert np.abs(root).max() < 0.1  # N, N m: the floor carries the robot
    assert (np.abs(us) < model.actuator_forcerange[:, 1]).all()
    assert np.isclose(p.goal[0] - p.x0[0], 3 * 0.25, atol=1e-6)


def test_forward_difference(setup):
    model, _, xs, us = setup
    dyn = MujocoCPU(model)
    for a, b in zip(forward_difference(dyn.step, dyn.space, xs[:5], us[:5], 1e-6),
                    central_difference(dyn.step, dyn.space, xs[:5], us[:5], 1e-6)):
        assert np.abs(a - b).max() < 1e-2 * np.abs(b).max()


@pytest.mark.parametrize("push", [None, (0, 10, 0)])
def test_mpc_walks_on_the_original_contacts(setup, push):
    model, p, _, _ = setup
    robot = humanoid.g1(soft=False, timestep=0.002)
    pushes = [(150, push)] if push else []
    xs, us, _, up = humanoid.walk(humanoid.controller(model, p), p, robot, pushes)
    assert up
    assert np.linalg.norm(xs[-1, :3] - p.goal[:3]) < 0.05


def test_leg_kinematics(setup):
    model, p, _, _ = setup
    s = Stepper(model, p.x0, 4, humanoid.SOLE)
    a, b = np.array([[-0.1, 0.02, 0], [0.12, 0, 0.06]]), np.array([[0.1, 0, 0.05], [-0.1, 0.03, 0]])
    u = np.linspace(0, 1, 30)[:, None, None]
    feet = s.home - p.x0[:3] + a + (b - a) * u
    q = s.ik.solve(feet, p.x0[7:19])
    for i in range(2):
        reached = np.array([s.ik.forward(i, y[6 * i : 6 * i + 6]) for y in q])
        np.testing.assert_allclose(reached, feet[:, i], atol=1e-6)
    # targets out of reach: no jumps between leg configurations
    far = s.ik.solve(s.home - p.x0[:3] + 4 * (a + (b - a) * u), p.x0[7:19])
    assert np.abs(np.diff(far, axis=0)).max() < 0.3


def test_landing_offset_matches_the_pendulum(setup):
    model, p, _, _ = setup
    s = Stepper(model, p.x0, 4, humanoid.SOLE, adapt=False)
    com = s.reference(0, p.x0, p.N - 1)[:, :2] + s.offset
    xi = com + np.gradient(com, s.dt, axis=0) / s.w
    _, _, feet = s.measure(p.x0)
    for k, step in enumerate(s.steps):
        feet[step.foot, :2] = s.usual(k, feet[1 - step.foot, :2])
        before = feet.copy()
        np.testing.assert_allclose(xi[round(step.end / s.dt)] - feet[step.foot, :2] - s.sole,
                                   s.landing_offset(k, before), atol=3e-3)


def test_adapted_footholds_recover_from_a_push_that_fells_the_fixed_ones(setup):
    model, p, _, _ = setup
    robot = humanoid.g1(soft=False, timestep=0.002)
    pushes = [(120, 40 * np.r_[np.cos(5.11), np.sin(5.11), 0])]
    assert not humanoid.walk(humanoid.controller(model, p, grip=1), p, robot, pushes)[3]
    c = humanoid.controller(model, p, steps=4)
    xs, _, _, up = humanoid.walk(c, p, robot, pushes, extra_steps=700)
    assert up and c.finished(len(xs))
    assert np.linalg.norm(xs[-1, :2] - p.goal[:2]) < 0.1


def test_limb_distances(setup):
    model, p, xs, _ = setup
    apart = humanoid.limb_distances(model)
    assert apart(xs).min() > 0.05  # the sketch keeps the limbs apart
    x = np.tile(p.x0, (20, 1))
    x[:, 7:36] += np.random.default_rng(0).normal(0, 0.3, (20, 29))
    J = apart.jac(x)
    assert not J[..., :6].any() and not J[..., model.nv :].any()
    for j in range(29):
        d = np.zeros(model.nq + model.nv)
        d[7 + j] = 1e-6
        np.testing.assert_allclose(J[..., 6 + j], (apart(x + d) - apart(x - d)) / 2e-6, atol=1e-6)
    # the same distance from MuJoCo's kinematics, between the shins
    data = mujoco.MjData(model)
    data.qpos[:] = x[0, : model.nq]
    mujoco.mj_kinematics(model, data)
    u, line = np.linspace(0, 1, 401)[:, None], []
    for side in ("left", "right"):
        b = data.body(f"{side}_knee_link")
        ends = b.xpos + np.array([[0.01, 0, 0], [0, 0, -0.29]]) @ b.xmat.reshape(3, 3).T
        line.append(ends[0] + (ends[1] - ends[0]) * u)
    gap = np.linalg.norm(line[0][:, None] - line[1][None], axis=-1).min() - 0.09
    assert abs(apart(x)[0, apart.pairs.index(("left shin", "right shin"))] - gap) < 1e-5


def test_limbs_collide_on_the_simulated_robot(setup):
    _, p, _, _ = setup
    robot = humanoid.g1(soft=False, timestep=0.002)
    data = mujoco.MjData(robot)

    def limb_contacts(q):
        data.qpos[:] = q
        mujoco.mj_forward(robot, data)
        return sum(0 not in robot.geom_bodyid[c.geom] for c in data.contact)

    q = p.x0[: robot.nq].copy()
    assert limb_contacts(q) == 0
    q[8] -= 0.4  # left hip roll, towards the right leg
    assert limb_contacts(q) > 0


def test_limb_constraint_has_no_effect_when_the_limbs_are_far_apart(setup):
    model, p, xs, us = setup
    torque_limits = 2 * model.nu
    assert not p.path_jac(xs[:-1], us)[0][:, torque_limits:].any()
    x = np.tile(p.x0, (30, 1))
    x[:, 8] -= np.linspace(0, 0.4, 30)  # left hip roll, towards the right leg
    c, J = p.path(x, us[:30])[:, torque_limits:], p.path_jac(x, us[:30])[0][:, torque_limits:, 7]
    apart = humanoid.limb_distances(model)(x)
    np.testing.assert_array_equal(c > 0, apart < 0.02)
    assert (c > 0).any()
    d = np.eye(model.nq + model.nv)[8] * 1e-6
    slope = (p.path(x + d, us[:30]) - p.path(x - d, us[:30]))[:, torque_limits:] / 2e-6
    np.testing.assert_allclose(J, slope, atol=1e-2)
