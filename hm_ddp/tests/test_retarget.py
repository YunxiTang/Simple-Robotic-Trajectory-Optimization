import mujoco
import numpy as np
import pytest

from hm_ddp import HMDDP, MujocoCPU, Options
from hm_ddp.examples.human import Human
from hm_ddp.examples.humanoid import FEET, g1
from hm_ddp.examples.retarget import CLIPS, DATA, GRIP, Bvh, errors, perform, plan, retarget_problem
from hm_ddp.examples.uncertainty import different_robot


@pytest.fixture(scope="module")
def model():
    return different_robot(g1(), "torso_link", friction=GRIP)


@pytest.mark.parametrize("clip", CLIPS)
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


def test_human_body_follows_the_recording():
    bvh = Bvh(DATA)
    pos, rot = bvh.clip(*CLIPS["squat"], 0.01)
    human = Human(pos, rot, bvh.offset)
    deepest = int(np.argmin(pos["Hips"][:, 2]))
    stand, squat = human.at(0), human.at(deepest)
    assert 1.5 < np.ptp(stand[:, 2]) < 1.8 and np.ptp(squat[:, 2]) < 1.2
    for v in (stand, squat):
        assert abs(v[:, 2].min()) < 0.04  # on the floor
    g1(extra=human.add_to)  # compiles
