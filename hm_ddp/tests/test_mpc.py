import numpy as np
import pytest

from hm_ddp import MPC, MujocoCPU
from hm_ddp.examples.mpc_trot import fine_plant, simulate
from hm_ddp.examples.systems import trot_problem


@pytest.fixture(scope="module")
def trot():
    model, p, *_ = trot_problem(1.2, 6)
    return model, p, MujocoCPU(model)


def test_plan_starts_at_the_measured_state(trot):
    _, p, dyn = trot
    c = MPC(dyn, p)
    c.plan(0, p.x0)
    x = p.x0.copy()
    x[20] += 0.2  # sideways speed
    xs, us, K = c.plan(2, x)
    np.testing.assert_allclose(xs[0], x, atol=1e-12)
    assert len(xs) == 41 and us.shape == (40, 12) and K.shape == (40, 12, 36)


@pytest.mark.parametrize("push", [None, (0, 30, 0), (-30, 0, 0)])
def test_trot_recovers_from_pushes(trot, push):
    """With computation delay and a plant with a finer time step than the plans."""
    model, p, dyn = trot
    pushes = [(100, push)] if push else []
    xs, us, _, up = simulate(MPC(dyn, p), fine_plant(model), p, pushes=pushes)
    assert up
    assert np.linalg.norm(xs[-1, :3] - p.goal[:3]) < 0.03
