import dataclasses
from pathlib import Path

import numpy as np
import pytest
from scipy.io import loadmat

from hm_ddp import HMDDP, MujocoCPU, Options
from hm_ddp.examples.planar_quadrotor import initial_guess, make_model, make_problem, path

# solution of the former MATLAB solver, ddp/al_barrier/Planar_Quadrotor in the git history
MATLAB = Path(__file__).parent / "data/matlab_planar_quadrotor"


@pytest.fixture(scope="module")
def dyn():
    d = MujocoCPU(make_model(), nthread=2)
    yield d
    d.close()


# The problem has two local optima: weaving between the obstacles, or passing over
# both upper ones. Single shooting ends up in the second from this guess.
BETWEEN, OVER = 21.91654, 22.07042


@pytest.mark.parametrize("phases, cost", [(1, OVER), (10, BETWEEN), (100, BETWEEN), (600, BETWEEN)])
def test_solves_for_any_phase_count(dyn, phases, cost):
    p = make_problem()
    r = HMDDP(dyn, p, Options(phases=phases)).solve(*initial_guess(p))
    assert r.converged
    assert r.max_violation < 1e-6
    assert r.terminal_error < 1e-6
    # the returned trajectory really follows the dynamics
    assert np.abs(dyn.step(r.xs[:-1], r.us) - r.xs[1:]).max() < 1e-7
    assert r.cost == pytest.approx(cost, abs=1e-4)


def test_no_worse_than_matlab(dyn):
    """The MATLAB terminal constraint is effectively soft, so compare without it."""
    X = loadmat(MATLAB / "x_sol.mat")["xsol"].T
    U = loadmat(MATLAB / "u_sol.mat")["usol"].T
    p = dataclasses.replace(make_problem(), terminal_idx=())
    r = HMDDP(dyn, p, Options()).solve(*initial_guess(p))
    assert r.converged and path(r.xs[:-1], r.us).max() < 1e-6
    assert r.cost <= p.cost(X, U, dyn)
    assert np.abs(r.xs - X)[:, :3].max() < 0.05


def scenario(monkeypatch, obstacles, x0, xf):
    import hm_ddp.examples.planar_quadrotor as q

    monkeypatch.setattr(q, "OBSTACLES", np.array(obstacles))
    return dataclasses.replace(make_problem(), x0=np.array(x0), xf=np.array(xf))


def test_terminal_multipliers_do_not_cycle(dyn, monkeypatch):
    """Skipping the inner step after a multiplier update used to cause a limit cycle."""
    p = scenario(
        monkeypatch,
        [[2.00709, 2.27028, 0.6], [2.78650, 1.26919, 0.5], [3.88710, 1.95400, 0.6]],
        [4.96621556, 1.72759741, 0.20281049, 0.03814331, -0.17026828, 0],
        [3.29756213, 0.58267734, 0, 0, 0, 0],
    )
    r = HMDDP(dyn, p, Options()).solve(*initial_guess(p))
    assert r.converged and r.terminal_error < 1e-6


def test_restarts_get_past_a_blocked_guess(dyn, monkeypatch):
    """The straight-line guess passes between two obstacles that overlap."""
    p = scenario(
        monkeypatch,
        [[1.75139, 1.84209, 0.6], [3.18076, 1.04930, 0.5], [3.75648, 1.95988, 0.6]],
        [4.40746291, 0.84101606, 0.19027023, 0.45626725, -0.21579884, 0],
        [2.58376812, 2.26039571, 0, 0, 0, 0],
    )
    r = HMDDP(dyn, p, Options(restarts=0)).solve(*initial_guess(p))
    assert r.status == "infeasible" and r.max_violation > 1e-3
    r = HMDDP(dyn, p, Options()).solve(*initial_guess(p))
    assert r.converged and r.restarts > 0 and r.max_violation < 1e-6


def test_impossible_goal_is_reported_as_infeasible(dyn, monkeypatch):
    p = scenario(monkeypatch, [[2.0, 2.0, 0.6], [3.0, 1.0, 0.5], [4.0, 2.0, 0.6]],
                 [5.0, 2.5, 0.2, 0, 0, 0], [2.0, 1.6, 0, 0, 0, 0])  # inside the first obstacle
    r = HMDDP(dyn, p, Options(restarts=2)).solve(*initial_guess(p))
    assert r.status == "infeasible" and max(r.max_violation, r.terminal_error) > 1e-3
