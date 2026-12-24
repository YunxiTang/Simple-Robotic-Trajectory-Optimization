import mujoco
import numpy as np
import pytest

from hm_ddp import HMDDP, MujocoCPU
from hm_ddp.examples.systems import FEET, SYSTEMS, replay


@pytest.mark.parametrize("name", SYSTEMS)
def test_system_converges_and_replays(name):
    model, p, xs, us, options = SYSTEMS[name]()
    dyn = MujocoCPU(model)
    r = HMDDP(dyn, p, options).solve(xs, us)
    assert r.status == "converged"
    assert max(r.max_violation, r.terminal_error) < 1e-6 and r.max_gap < 1e-8
    # plain MuJoCo stepping with the feedback gains reproduces the trajectory
    closed = replay(model, p.x0, r.us, r.xs, r.K, dyn.space)
    # (walking amplifies rounding more than the other motions)
    drift = np.abs(dyn.space.diff(closed, r.xs)).max()
    assert drift < (5e-3 if name == "quadruped_trot" else 1e-5)
    if name == "quadruped_trot":
        assert_trots(model, r.xs)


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


def test_merge_closes_gaps():
    model, p, xs, us, options = SYSTEMS["arm7"]()
    dyn = MujocoCPU(model)
    solver = HMDDP(dyn, p, options)
    x, u, gaps = solver.initialize(xs + 0.01, us)
    assert np.abs(gaps).max() > 1e-4
    X, U, G = solver._merge(x, u, np.zeros((p.N, dyn.nu, dyn.space.ndx)))
    assert np.abs(G).max() == 0 and len(solver.starts) == 1
    np.testing.assert_allclose(dyn.step(X[:-1], U), X[1:], atol=1e-12)


def test_diverging_guess_is_reported():
    model, p, xs, us, options = SYSTEMS["arm7"]()
    with pytest.raises(ValueError, match="diverges"):
        HMDDP(MujocoCPU(model), p, options).solve(xs, us + 1e5)
