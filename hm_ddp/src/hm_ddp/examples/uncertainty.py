"""Errors that a planner does not know about: a noisy state estimate and a different robot."""

import copy
from dataclasses import dataclass

import mujoco
import numpy as np


@dataclass
class Noise:
    """Standard deviations of the errors of a state estimate."""

    position: float = 0.01  # of the trunk [m]
    tilt: float = 0.01  # [rad]
    velocity: float = 0.05  # of the trunk [m/s]
    gyro: float = 0.05  # [rad/s]
    joint: float = 0.003  # [rad]
    joint_velocity: float = 0.2  # [rad/s]
    memory: float = 0.2  # correlation time of the errors of position, tilt and velocity [s]


class NoisySensor:
    """State estimate with random errors, for ``simulate(..., sensor=...)``.

    The errors of the trunk's position, tilt and velocity come from a state estimator, so
    they drift slowly. The errors of the gyro and the joints are independent samples.
    """

    def __init__(self, space, timestep, scale=1.0, seed=0, noise=None):
        n = noise or Noise()
        nj = space.nv - 6
        self.slow = scale * np.r_[[n.position] * 3, [n.tilt] * 3, np.zeros(nj), [n.velocity] * 3, np.zeros(3 + nj)]
        self.fast = scale * np.r_[np.zeros(6), [n.joint] * nj, np.zeros(3), [n.gyro] * 3, [n.joint_velocity] * nj]
        self.keep = np.exp(-timestep / n.memory)
        self.space, self.rng = space, np.random.default_rng(seed)
        self.drift = self.rng.normal(size=len(self.slow))

    def __call__(self, x):
        new = self.rng.normal(size=(2, len(self.slow)))
        self.drift = self.keep * self.drift + np.sqrt(1 - self.keep**2) * new[0]
        return self.space.integrate(x, self.slow * self.drift + self.fast * new[1])


def different_robot(model, body, payload=0.0, friction=1.0, strength=1.0):
    """Copy of ``model`` with ``payload`` [kg] on ``body``, and with the friction of the
    contacts and the torque of the motors multiplied by ``friction`` and ``strength``."""
    model = copy.copy(model)
    model.body_mass[model.body(body).id] += payload
    model.geom_friction[:, 0] *= friction
    model.actuator_gainprm[:, 0] *= strength
    mujoco.mj_setConst(model, mujoco.MjData(model))
    return model
