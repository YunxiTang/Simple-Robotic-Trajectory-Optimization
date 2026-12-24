import numpy as np
import pytest

from hm_ddp import MujocoCPU
from hm_ddp.dynamics import central_difference, forward_difference
from hm_ddp.examples import humanoid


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
