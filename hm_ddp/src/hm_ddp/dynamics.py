"""Batched dynamics backends.

The solver only uses ``step`` and ``linearize`` on a batch of states, so another
backend can replace this one (see ``warp_dynamics.py``).
"""

import copy
import os
from typing import Protocol

import mujoco
import numpy as np
from mujoco import rollout

from .statespace import StateSpace


class Dynamics(Protocol):
    space: StateSpace
    nx: int
    nu: int
    dt: float
    precision: float  # machine epsilon of the simulation, sets the solver tolerances

    def step(self, x: np.ndarray, u: np.ndarray) -> np.ndarray:
        """Advance states ``x`` (B, nx) by one time step under ``u`` (B, nu)."""

    def linearize(self, x: np.ndarray, u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return A (B, ndx, ndx) and B (B, ndx, nu) at each row."""


def central_difference(step, space, x, u, eps):
    """Linearize ``step`` using one batch of 2 * B * (ndx + nu) single steps.

    ``eps`` is one step size, or an array with one for each of the ndx + nu directions.
    """
    nb, ndx, nu = len(x), space.ndx, u.shape[1]
    n = ndx + nu
    d = eps * np.concatenate([np.eye(n), -np.eye(n)])
    xp = space.integrate(x[:, None], d[None, :, :ndx]).reshape(-1, space.nx)
    up = (u[:, None] + d[None, :, ndx:]).reshape(-1, nu)
    y = step(xp, up).reshape(nb, 2, n, space.nx)
    jac = np.swapaxes(space.diff(y[:, 0], y[:, 1]), 1, 2) / (2 * eps)
    return jac[:, :, :ndx], jac[:, :, ndx:]


def forward_difference(step, space, x, u, eps):
    """Like ``central_difference`` at half the cost, with an error of order ``eps``."""
    nb, ndx, nu = len(x), space.ndx, u.shape[1]
    n = ndx + nu
    d = np.concatenate([np.zeros((1, n)), eps * np.eye(n)])
    xp = space.integrate(x[:, None], d[None, :, :ndx]).reshape(-1, space.nx)
    up = (u[:, None] + d[None, :, ndx:]).reshape(-1, nu)
    y = step(xp, up).reshape(nb, 1 + n, space.nx)
    jac = np.swapaxes(space.diff(y[:, 1:], y[:, :1]), 1, 2) / eps
    return jac[:, :, :ndx], jac[:, :, ndx:]


class MujocoCPU:
    """Float64 MuJoCo, multithreaded over the batch. State is [qpos, qvel, act]."""

    precision = float(np.finfo(float).eps)
    max_value = 1e6  # states or controls beyond this count as diverged

    def __init__(self, model: mujoco.MjModel, nthread: int | None = None, eps: float = 1e-6,
                 central: bool = True):
        self.space = StateSpace(model)
        # By default MuJoCo resets a diverged state to qpos0, which would look like a
        # valid step. ``step`` returns NaN for such rows instead.
        model = copy.copy(model)
        model.opt.disableflags |= mujoco.mjtDisableBit.mjDSBL_AUTORESET
        self.model = model
        self.nx = self.space.nx
        self.nu = model.nu
        self.dt = model.opt.timestep
        self.eps = eps
        self.difference = central_difference if central else forward_difference
        nthread = nthread or os.cpu_count() or 1
        self._data = [mujoco.MjData(model) for _ in range(nthread)]
        self._pool = rollout.Rollout(nthread=nthread)
        # FULLPHYSICS is [time, qpos, qvel, act, ...]
        self._nstate = mujoco.mj_stateSize(model, mujoco.mjtState.mjSTATE_FULLPHYSICS)
        if self._nstate != 1 + self.nx:
            raise NotImplementedError("Plugin states and delays are not supported")

    def rollout(self, x, us, models=None, substeps=1):
        """States (B, T, nx) after each step, from ``x`` (nx) or (B, nx) under ``us`` (B, T, nu).

        ``models`` simulates each row with its own model instead, e.g. with other friction, and
        with ``substeps`` steps for each control. Diverged states are not marked.
        """
        state = np.zeros((len(us), self._nstate))
        state[:, 1:] = x
        out, _ = self._pool.rollout(models or self.model, self._data, state, np.repeat(us, substeps, axis=1))
        return out[:, substeps - 1 :: substeps, 1:]

    def step(self, x, u):
        with np.errstate(invalid="ignore"):
            bad = ~((np.abs(x) < self.max_value).all(1) & (np.abs(u) < self.max_value).all(1))
        if bad.any():
            x, u = np.where(bad[:, None], 0.0, x), np.where(bad[:, None], 0.0, u)
        state = np.zeros((len(x), self._nstate))
        state[:, 1 : 1 + self.nx] = x
        out, _ = self._pool.rollout(
            self.model, self._data, state, np.ascontiguousarray(u)[:, None, :]
        )
        y = out[:, 0, 1 : 1 + self.nx]
        y[bad] = np.nan
        return y

    def linearize(self, x, u):
        return self.difference(self.step, self.space, x, u, self.eps)

    def close(self):
        self._pool.close()
