import numpy as np

from hm_ddp.examples import humanoid
from hm_ddp.examples.uncertainty import Noise, NoisySensor, different_robot
from hm_ddp.statespace import StateSpace


def test_noise_has_the_given_size_and_memory():
    model = humanoid.g1()
    space, x = StateSpace(model), np.r_[model.qpos0, np.zeros(model.nv)]
    sensor, n = NoisySensor(space, 0.01, scale=2, seed=1), Noise()
    e = space.diff(np.array([sensor(x) for _ in range(40000)]), x)
    size, nv = e.std(0), model.nv
    for part, value in ((slice(0, 3), n.position), (slice(3, 6), n.tilt), (slice(6, nv), n.joint),
                        (slice(nv, nv + 3), n.velocity), (slice(nv + 3, nv + 6), n.gyro),
                        (slice(nv + 6, None), n.joint_velocity)):
        np.testing.assert_allclose(size[part], 2 * value, rtol=0.12)
    lag = round(n.memory / 0.01)  # the correlation falls to 1/e after ``memory``
    assert abs((e[lag:, 0] * e[:-lag, 0]).mean() / size[0] ** 2 - np.exp(-1)) < 0.1
    assert abs((e[1:, 10] * e[:-1, 10]).mean() / size[10] ** 2) < 0.03


def test_different_robot_leaves_the_original_alone():
    model = humanoid.g1()
    mass, friction = model.body_subtreemass[1], model.geom_friction.copy()
    other = different_robot(model, "torso_link", payload=3, friction=0.5, strength=0.9)
    np.testing.assert_allclose(other.body_subtreemass[1], mass + 3)
    np.testing.assert_allclose(other.geom_friction[:, 0], 0.5 * friction[:, 0])
    np.testing.assert_allclose(other.actuator_gainprm[:, 0], 0.9 * model.actuator_gainprm[:, 0])
    assert model.body_subtreemass[1] == mass and (model.geom_friction == friction).all()


def test_walks_with_noise_on_a_different_robot():
    model, p, *_ = humanoid.walk_problem(steps=4)
    robot = different_robot(humanoid.g1(soft=False, timestep=0.002), "torso_link", 3, 0.6, 0.9)
    sensor = NoisySensor(StateSpace(robot), 0.002)
    c = humanoid.controller(model, p, steps=4)
    xs, _, _, up = humanoid.walk(c, p, robot, [(150, (0, 15, 0))], extra_steps=100, sensor=sensor)
    assert up
    assert np.linalg.norm(xs[-1, :2] - p.goal[:2]) < 0.4
