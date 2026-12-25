import mujoco
import numpy as np
import pytest

from hm_ddp import HMDDP, MujocoCPU, Options
from hm_ddp.examples.humanoid import FEET, g1
from hm_ddp.examples.retarget import CLIPS, DANCES, GRIP, SIDES, errors, footsteps, perform, plan, recording, retarget_problem, runs, track
from hm_ddp.examples.uncertainty import different_robot


@pytest.fixture(scope="module")
def model():
    return different_robot(g1(), "torso_link", friction=GRIP)


@pytest.mark.parametrize("clip", [c for c in CLIPS if c not in DANCES])
def test_sketch_keeps_the_feet_and_the_limits(model, clip):
    m, p, xs, us = retarget_problem(clip, model=model)
    assert p.path(xs[:-1], us).max() < 0
    assert np.abs(xs[:, m.nq + 6 :]).max() < 10  # no jumps, rad/s
    d, feet = mujoco.MjData(m), []
    for x in xs[::10]:
        d.qpos[:] = x[: m.nq]
        mujoco.mj_kinematics(m, d)
        feet.append(d.site_xpos[[m.site(n).id for n in FEET]].copy())
    assert np.ptp(feet, axis=0).max() < 2e-3


@pytest.mark.parametrize("clip, swings", [("lambada", (8, 7)), ("charleston", (4, 2))])
def test_sketch_of_a_dance(model, clip, swings):
    pos, _ = recording(clip, 0.01)
    feet, turns, _, air = footsteps(pos, 0.01, 0.77, 0.035)
    assert (air.min(1) == 0).all()  # one foot is always on the floor
    for i in range(len(SIDES)):
        assert len(runs(air[:, i] > 0)) == swings[i]
        for a, b in runs(air[:, i] == 0):
            assert np.ptp(feet[a:b, i], axis=0).max() == np.ptp(turns[a:b, i]) == 0  # no sliding
    assert np.abs(np.diff(feet, axis=0)).max() / 0.01 < 4  # no jumps, m/s


@pytest.mark.parametrize("clip", DANCES)
def test_dance(model, clip):
    m, p, xs, _ = retarget_problem(clip, model=model)
    assert np.abs(xs[:, m.nq + 6 :]).max() < 20  # rad/s, in a kick
    motion = track(p, MujocoCPU(m), m.actuator_forcerange[:, 1])
    assert p.path(motion[0][:-1], motion[1]).max() < 0
    assert errors(m, motion[0], xs)[0] < 3


def test_squat(model):
    m, p, xs, _ = retarget_problem("squat", model=model)
    assert xs[:, 2].min() < 0.35  # a deep one
    dyn = MujocoCPU(m)
    motion = plan(p, dyn, m.actuator_forcerange[:, 1])
    assert p.path(motion[0][:-1], motion[1]).max() < 1e-6
    assert errors(m, motion[0], xs)[0] < 1.5
    # an unstable motion of 4 s, so this fails if x0 is only equal up to rounding
    replayed = HMDDP(dyn, p, Options(phases=1)).initialize(*motion)[0]
    np.testing.assert_array_equal(replayed, motion[0])
    robot = g1(soft=False, timestep=0.002)
    done, _, _, up = perform(p, MujocoCPU(m, central=False), motion, robot, latency=0.0)
    assert up and errors(m, done, xs)[0] < 3
