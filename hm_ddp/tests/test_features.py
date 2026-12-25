"""Restarts, automatic constraint Jacobians, actuator states and uneven phases."""

import dataclasses

import mujoco
import numpy as np
import pytest

from hm_ddp import HMDDP, MujocoCPU, Options, Problem
from hm_ddp.examples import systems
from hm_ddp.examples.planar_quadrotor import initial_guess, make_model, make_problem

# A cart pushed by a motor whose force lags behind the command by 0.2 s, and a free ball
# that makes the state differ from its tangent vector.
LAGGED = """
<mujoco><option timestep="0.02" gravity="0 0 0"/>
  <worldbody>
    <body><freejoint/><geom size="0.1" pos="0 3 0"/></body>
    <body><joint name="x" type="slide" axis="1 0 0"/><geom size="0.1" mass="1"/></body>
  </worldbody>
  <actuator><general joint="x" dyntype="filter" dynprm="0.2" gainprm="1"/></actuator>
</mujoco>"""


def lagged_problem(m, N=100):
    x0 = np.r_[m.qpos0, np.zeros(m.nv + m.na)]
    xf = x0.copy()
    xf[7] = 0.3  # the cart
    ndx = 2 * m.nv + m.na
    return Problem(
        x0=x0, xf=xf, N=N, Q=np.zeros((ndx, ndx)), R=0.1 * np.eye(1), Qf=np.zeros((ndx, ndx)),
        path=lambda x, u: np.concatenate([u - 1, -1 - u, x[..., -1:] - 0.5], axis=-1),
        terminal_idx=(6, 13, 14),  # position, velocity and motor force
    )


def test_actuator_states():
    m = mujoco.MjModel.from_xml_string(LAGGED)
    dyn, p = MujocoCPU(m, nthread=2), lagged_problem(m)
    assert (dyn.nx, dyn.space.ndx) == (16, 15)
    r = HMDDP(dyn, p, Options(phases=10)).solve(np.tile(p.x0, (101, 1)), np.zeros((100, 1)))
    assert r.converged and abs(r.xs[-1, 7] - 0.3) < 1e-6
    assert r.xs[:, -1].max() < 0.5 + 1e-6 and r.xs[:, -1].max() > 0.4  # the force, near its limit
    d = mujoco.MjData(m)  # and MuJoCo itself gets the same motion
    for u, x in zip(r.us, r.xs[1:]):
        d.ctrl[:] = u
        mujoco.mj_step(m, d)
        np.testing.assert_allclose(np.r_[d.qpos, d.qvel, d.act], x, atol=1e-7)


@pytest.mark.parametrize("name", ["quadrotor3d", "ur5e", "mobile_manipulator", "quadruped"])
def test_automatic_jacobians_match_the_written_ones(name):
    m, p, xs, us, _ = systems.SYSTEMS[name]()
    dyn, rng = MujocoCPU(m, nthread=2), np.random.default_rng(0)
    # off the guess, where distances to obstacles can have kinks
    xs = dyn.space.integrate(xs[:20], rng.normal(size=(20, dyn.space.ndx)) * 0.05)
    auto = dataclasses.replace(p, path_jac=None, terminal_jac=None)
    for a, b in zip(auto.path_jacobian(xs, us[:20], dyn), p.path_jacobian(xs, us[:20], dyn)):
        np.testing.assert_allclose(a, b, atol=1e-5 * (1 + np.abs(b).max()))
    np.testing.assert_allclose(auto.terminal_jacobian(xs[-1], dyn), p.terminal_jacobian(xs[-1], dyn), atol=1e-6)


def test_solves_without_jacobians_and_with_uneven_phases():
    p = dataclasses.replace(make_problem(), path_jac=None)
    solver = HMDDP(MujocoCPU(make_model(), nthread=2), p, Options(phases=70))  # 600 steps
    assert set(solver.lengths) == {8, 9} and solver.lengths.sum() == 600
    r = solver.solve(*initial_guess(p))
    assert r.converged and r.cost == pytest.approx(21.91654, abs=1e-4)
    assert np.abs(solver.dyn.step(r.xs[:-1], r.us) - r.xs[1:]).max() < 1e-7


def test_restarts_get_past_a_blocked_point():
    m, p, xs, us, options = systems.quadrotor3d()
    dyn, options = MujocoCPU(m, nthread=2), dataclasses.replace(options, phases=60)
    r = HMDDP(dyn, p, dataclasses.replace(options, restarts=0)).solve(xs, us)
    assert r.status == "infeasible" and r.restarts == 0
    solver = HMDDP(dyn, p, options)
    r = solver.solve(xs, us)
    assert r.converged and r.restarts >= 1 and r.max_violation < 1e-6
    # the changes are random but repeatable, and keep both ends in place
    y, z = (solver._shake(xs, np.random.default_rng(3)) for _ in range(2))
    np.testing.assert_array_equal(y, z)
    assert np.abs(y - xs)[1:-1, :6].max() > 0.05
    np.testing.assert_allclose(y[[0, -1], :6], xs[[0, -1], :6], atol=1e-12)
