import mujoco
import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from hm_ddp.examples.inhand import DT, FINE, HANDOVER, REACHED, TARGETS, Goal, Hand, grasp, hand, turn


@pytest.fixture(scope="module")
def held():
    return grasp(hand(DT / FINE))


def goal(x, rotvec, shift=(0, 0, 0)):
    now = Rotation.from_quat(x[25:29], scalar_first=True)
    return Goal(x[22:25] + shift, Rotation.from_rotvec(rotvec, degrees=True) * now)


def test_grasp_holds_the_cube(held):
    m = hand(DT / FINE)
    d = mujoco.MjData(m)
    d.qpos[:], d.qvel[:] = held[: m.nq], held[m.nq :]
    d.ctrl[:] = np.clip(Hand(goal(held, (0, 0, 0))).rest, *m.actuator_ctrlrange.T)
    mujoco.mj_step(m, d, round(1 / m.opt.timestep))
    assert np.linalg.norm(d.qpos[22:25] - held[22:25]) < 0.004


def test_goal(held):
    g = goal(held, TARGETS["left"], (0.003, 0.004, 0))
    angle, distance = g.errors(held)
    assert angle[0] == pytest.approx(90) and distance[0] == pytest.approx(0.005)
    x = held.copy()
    x[25:29] = g.towards(held, 30).as_quat(scalar_first=True)
    assert g.errors(x)[0][0] == pytest.approx(60)
    assert not g.within(x, HANDOVER)[0]


def test_stickers_do_not_change_the_motion(held):
    out = []
    for stickers in (False, True):
        m = hand(stickers=stickers)
        d = mujoco.MjData(m)
        d.qpos[:], d.qvel[:] = held[: m.nq], held[m.nq :]
        mujoco.mj_step(m, d, 20)
        out.append(d.qpos.copy())
    np.testing.assert_allclose(*out, atol=1e-9)


def test_placement_corrects_a_small_error():
    r = turn((0, 0, 6), placement=1.0)  # near enough to start without a search
    assert r.start == 0 and r.placed > 3
    assert r.errors[0][0] == pytest.approx(6) and r.errors[0][-1] < 2 and r.errors[1][-1] < 2


def test_turn():
    r = turn(TARGETS["forward"], seed=1)
    assert r.success and r.placed > 5
    angle, distance = r.errors
    assert angle[0] == pytest.approx(90) and angle[-1] < REACHED[0] and distance[-1] < 1000 * REACHED[1]
    m = hand()
    assert (r.us >= m.actuator_ctrlrange[:, 0]).all() and (r.us <= m.actuator_ctrlrange[:, 1]).all()
    assert r.xs[:, 24].min() > r.goal.pos[2] - 0.05  # never dropped
