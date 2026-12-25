import numpy as np
import pytest

pytest.importorskip("mujoco_warp")
import mujoco

from hm_ddp import HMDDP, MujocoCPU, Options
from hm_ddp.examples import systems
from hm_ddp.examples.planar_quadrotor import initial_guess, make_model, make_problem
from hm_ddp.warp_dynamics import MujocoWarp


@pytest.fixture(scope="module")
def cpu():
    d = MujocoCPU(make_model(), nthread=2)
    yield d
    d.close()


@pytest.fixture(scope="module")
def warp():
    return MujocoWarp(make_model())


@pytest.fixture
def batch():
    rng = np.random.default_rng(0)
    return rng.normal(size=(64, 6)), rng.uniform(0.1, 5, size=(64, 2))


def test_step_matches_cpu(cpu, warp, batch):
    np.testing.assert_allclose(warp.step(*batch), cpu.step(*batch), atol=2e-6)


def test_linearize_matches_cpu(cpu, warp, batch):
    for a, b in zip(warp.linearize(*batch), cpu.linearize(*batch)):
        np.testing.assert_allclose(a, b, atol=1e-4)


def test_diverged_world_does_not_affect_later_calls(warp, batch):
    x, u = batch
    ref = warp.step(x, u)
    bad = x.copy()
    bad[3] = np.nan
    y = warp.step(bad, u)
    assert np.isnan(y[3]).all()
    np.testing.assert_array_equal(np.delete(y, 3, 0), np.delete(ref, 3, 0))
    np.testing.assert_array_equal(warp.step(x, u), ref)


def test_running_out_of_contact_space_is_an_error():
    model = mujoco.MjModel.from_xml_string("""
    <mujoco><worldbody><geom type="plane" size="1 1 1"/>
      <body pos="0 0 0.09"><joint name="z" type="slide" axis="0 0 1"/>
        <geom type="box" size="0.1 0.1 0.1" mass="1"/></body>
    </worldbody><actuator><motor joint="z"/></actuator></mujoco>""")
    x, u = np.zeros((2, 2)), np.zeros((2, 1))
    assert np.isfinite(MujocoWarp(model, nconmax=8, njmax=64).step(x, u)).all()
    with pytest.raises(RuntimeError, match="njmax"):
        MujocoWarp(model, nconmax=8, njmax=1).step(x, u)


def test_solve_then_polish(cpu, warp):
    p = make_problem()
    coarse = HMDDP(warp, p, Options()).solve(*initial_guess(p))
    assert coarse.converged
    assert coarse.cost == pytest.approx(21.91654, abs=1e-3)
    assert coarse.max_violation < 2e-4

    fine = HMDDP(cpu, p, Options()).solve(coarse.xs, coarse.us, coarse.penalty)
    assert fine.converged and fine.max_violation < 1e-6
    assert fine.cost == pytest.approx(21.91654, abs=1e-5)
    assert len(fine.history) < 25


def test_contact_jacobian_needs_a_small_position_step():
    model, p, xs, us, _ = systems.quadruped()
    A, B = MujocoCPU(model, nthread=2).linearize(xs[:1], us[:1])
    a, b = MujocoWarp(model, eps=systems.WARP_EPS["quadruped"]).linearize(xs[:1], us[:1])
    assert np.abs(a - A).max() < 0.01 * np.abs(A).max()
    np.testing.assert_allclose(b, B, atol=1e-4)
    a, _ = MujocoWarp(model).linearize(xs[:1], us[:1])
    assert np.abs(a - A).max() > 0.1 * np.abs(A).max()


def test_arm_then_polish():
    model, p, xs, us, options = systems.ur5e()
    r = HMDDP(MujocoWarp(model, eps=systems.WARP_EPS["ur5e"]), p, options).solve(xs, us)
    assert r.converged
    q = HMDDP(MujocoCPU(model, nthread=2), p, options).solve(r.xs, r.us, r.penalty)
    assert q.converged and len(q.history) < 10
    assert abs(r.cost - q.cost) < 1e-4


def test_rollout_matches_cpu():
    model, p, _, us, _ = systems.quadruped()
    u = us[0] * np.random.default_rng(0).uniform(0.9, 1.1, size=(6, 10, 12))
    cpu = MujocoCPU(model, nthread=2)
    y = cpu.rollout(p.x0, u)
    np.testing.assert_allclose(MujocoWarp(model).rollout(p.x0, u), y, atol=1e-4)
    x = np.tile(p.x0, (6, 1))
    for t in range(10):
        x = cpu.step(x, u[:, t])
    np.testing.assert_allclose(y[:, -1], x, atol=1e-10)


def test_actuator_states_match_cpu():
    model = mujoco.MjModel.from_xml_string("""
    <mujoco><worldbody><body><joint name="x" type="slide"/><geom size="0.1" mass="1"/></body></worldbody>
      <actuator><general joint="x" dyntype="filter" dynprm="0.2" gainprm="1"/></actuator></mujoco>""")
    x, u = np.array([[0.1, 0.2, 0.3], [0, 0, 0]]), np.array([[1.0], [-1.0]])
    cpu, warp = MujocoCPU(model, nthread=2), MujocoWarp(model)
    np.testing.assert_allclose(warp.step(x, u), cpu.step(x, u), atol=1e-6)
    for a, b in zip(warp.linearize(x, u), cpu.linearize(x, u)):
        np.testing.assert_allclose(a, b, atol=1e-4)
