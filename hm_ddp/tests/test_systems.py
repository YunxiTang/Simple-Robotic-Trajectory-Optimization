import mujoco
import numpy as np
import pytest

from hm_ddp import HMDDP, MujocoCPU
from hm_ddp.examples.systems import FEET, SYSTEMS, UR5E_TARGET, replay
from hm_ddp.penalty import AugmentedBarrier


@pytest.mark.parametrize("name", SYSTEMS)
def test_system_converges_and_replays(name):
    model, p, xs, us, options = SYSTEMS[name]()
    dyn = MujocoCPU(model)
    r = HMDDP(dyn, p, options).solve(xs, us)
    assert r.status == "converged"
    assert max(r.max_violation, r.terminal_error) < 1e-6 and r.max_gap < 1e-8
    # plain MuJoCo stepping with the feedback gains reproduces the trajectory
    closed = replay(model, p.x0, r.us, r.xs, r.K, dyn.space)
    assert np.abs(dyn.space.diff(closed, r.xs)).max() < 1e-5
    if name == "quadruped_trot":
        assert_trots(model, r.xs)
    if name == "mobile_manipulator":
        assert_carries(model, r.xs)
    if name == "ur5e":
        assert_reaches(model, r.xs)


def assert_trots(model, xs):
    """The robot travels, and the diagonal pairs lift their feet in turn."""
    d, ids, z = mujoco.MjData(model), [model.geom(n).id for n in FEET], []
    for x in xs:
        d.qpos[:] = x[: model.nq]
        mujoco.mj_kinematics(model, d)
        z.append(d.geom_xpos[ids, 2].copy())
    up = np.array(z) > 0.03 + 0.03  # the foot radius and 3 cm
    pairs = up[:, [0, 1]] & up[:, [3, 2]]  # LF + RH, RF + LH
    assert xs[-1, 0] - xs[0, 0] > 1.19
    assert ((np.diff(pairs.astype(int), axis=0) == 1).sum(0) == 3).all()  # 3 swings each
    assert not pairs.all(1).any()


def assert_carries(model, xs):
    """The real shapes stay apart, though the solver only sees circles and points."""
    d, solid = mujoco.MjData(model), mujoco.mjtGeom.mjGEOM_CYLINDER
    robot = [g for g in range(model.ngeom)
             if model.geom_bodyid[g] and (model.geom_group[g] == 3 or model.geom(g).name == "cup")]
    scene = [g for g in range(model.ngeom)
             if not model.geom_bodyid[g] and model.geom_type[g] == solid and model.geom_rgba[g, 3] == 1]
    assert len(robot) > 15 and len(scene) == 6  # two tables with a leg each, and two posts
    cup = [model.site("cup_bottom").id, model.site("cup_top").id]
    for x in xs[::5]:
        d.qpos[:] = x[: model.nq]
        mujoco.mj_forward(model, d)
        assert min(mujoco.mj_geomDistance(model, d, a, b, 0.1, None) for a in robot for b in scene) > 0
        axis = np.diff(d.site_xpos[cup], axis=0)[0]
        assert axis[2] / np.linalg.norm(axis) > np.cos(np.deg2rad(3.01))
    np.testing.assert_allclose(d.site_xpos[cup[0]], [4.3, 1.2, 0.91], atol=1e-6)


def assert_reaches(model, xs):
    """The real shapes clear the ball, the floor and each other, and the tool ends at the target, pointing down."""
    d, ball, floor = mujoco.MjData(model), model.geom("ball").id, model.geom("floor").id
    robot = [g for g in range(model.ngeom) if model.geom_bodyid[g] and model.geom_group[g] in (2, 3)]
    solid = [g for g in robot if model.geom_group[g] == 3]  # the capsules, not the meshes
    body = model.geom_bodyid
    pairs = [(g, ball) for g in robot] + [(g, floor) for g in solid if body[g] > model.body("shoulder_link").id]
    pairs += [(a, b) for a in solid for b in solid if body[b] - body[a] > 1]
    assert len(robot) == 29 and len(pairs) > 50
    for x in xs[::2]:
        d.qpos[:] = x[: model.nq]
        mujoco.mj_forward(model, d)
        assert min(mujoco.mj_geomDistance(model, d, a, b, 0.1, None) for a, b in pairs) > 0.005
    tip, wrist = d.site("attachment_site").xpos, d.site("wrist3").xpos
    np.testing.assert_allclose(tip, UR5E_TARGET, atol=1e-6)
    np.testing.assert_allclose(tip - wrist, [0, 0, -0.1], atol=1e-6)


def test_merge_closes_gaps():
    model, p, xs, us, options = SYSTEMS["ur5e"]()
    dyn = MujocoCPU(model)
    solver = HMDDP(dyn, p, options)
    x, u, gaps = solver.initialize(xs + 0.01, us)
    assert np.abs(gaps).max() > 1e-4
    pen = AugmentedBarrier(p.path(x[:-1], u).shape, p.terminal(x[-1], dyn).shape, 0.1)
    K = np.zeros((p.N, dyn.nu, dyn.space.ndx))
    X, U, G = solver._merge(x, u, K, pen)
    assert np.abs(G).max() == 0 and len(solver.starts) == 1
    np.testing.assert_allclose(dyn.step(X[:-1], U), X[1:], atol=1e-12)
    # unstable feedback: the simulation strays far away, so the phases are kept
    solver._set_phases(options.phases)
    x, u, _ = solver.initialize(xs + 0.01, us)
    K[:, :, :6] = 1e4 * np.eye(6)
    assert solver._merge(x, u, K, pen) is None and len(solver.starts) == options.phases


def test_diverging_guess_is_reported():
    model, p, xs, us, options = SYSTEMS["ur5e"]()
    with pytest.raises(ValueError, match="diverges"):
        HMDDP(MujocoCPU(model), p, options).solve(xs, us + 1e5)
