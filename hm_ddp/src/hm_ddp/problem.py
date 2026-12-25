from dataclasses import dataclass
from typing import Callable

import mujoco
import numpy as np

EPS = 1e-6  # finite-difference step of the constraint Jacobians


@dataclass
class Problem:
    """Quadratic tracking cost with path inequalities and terminal equalities.

    minimize   sum_t dt/2 * (|x_t - xf|_Q^2 + |u_t - uref|_R^2) + 1/2 |x_N - xf|_Qf^2
    subject to x_{t+1} = step(x_t, u_t),  path(x_t, u_t) <= 0,  terminal(x_N) == 0

    ``xf`` is a goal state, or a reference trajectory (N+1, nx) whose last state is the
    goal. Likewise ``uref`` may be (nu,) or (N, nu).

    State differences and state Jacobians use the tangent space (``ndx = 2 * nv + na``
    entries), which equals the plain state unless there are free or ball joints.

    ``path`` maps (..., nx), (..., nu) to (..., nc) and ``path_jac`` returns its
    Jacobians, (..., nc, ndx) and (..., nc, nu). The terminal constraint is
    ``(x_N - goal)[terminal_idx]`` followed by ``terminal_fn(x)``, whose Jacobian
    ``terminal_jac(x)`` is (m, ndx). Without ``path_jac`` or ``terminal_jac``, finite
    differences are used, which call the constraint ``2 * (ndx + nu)`` times as often.
    """

    x0: np.ndarray
    xf: np.ndarray
    N: int
    Q: np.ndarray
    R: np.ndarray
    Qf: np.ndarray
    path: Callable
    path_jac: Callable | None = None
    terminal_idx: tuple[int, ...] = ()
    terminal_fn: Callable | None = None
    terminal_jac: Callable | None = None
    uref: np.ndarray | float = 0.0

    @property
    def goal(self):
        return self.xf if self.xf.ndim == 1 else self.xf[-1]

    def cost(self, xs, us, dyn):
        """Cost without penalties, for (..., N+1, nx) and (..., N, nu)."""
        e, v = dyn.space.diff(xs, self.xf), us - self.uref
        run = np.einsum("...i,ij,...j->...", e[..., :-1, :], self.Q, e[..., :-1, :])
        run = run + np.einsum("...i,ij,...j->...", v, self.R, v)
        ef = e[..., -1, :]
        return 0.5 * dyn.dt * run.sum(-1) + 0.5 * np.einsum("...i,ij,...j->...", ef, self.Qf, ef)

    def path_jacobian(self, xs, us, dyn):
        """Jacobians of ``path`` at the nodes (N, nx), (N, nu)."""
        if self.path_jac is not None:
            return self.path_jac(xs, us)
        # The directions come first, so that ``path`` may treat each time step differently
        x, u, ndx = xs[None], us[None], dyn.space.ndx
        dx, du = EPS * np.eye(ndx)[:, None], EPS * np.eye(dyn.nu)[:, None]
        cx = self.path(dyn.space.integrate(x, dx), np.broadcast_to(u, (ndx, *us.shape)))
        cx = cx - self.path(dyn.space.integrate(x, -dx), np.broadcast_to(u, (ndx, *us.shape)))
        x = np.broadcast_to(x, (dyn.nu, *xs.shape))
        cu = self.path(x, u + du) - self.path(x, u - du)
        return np.moveaxis(cx, 0, -1) / (2 * EPS), np.moveaxis(cu, 0, -1) / (2 * EPS)

    def terminal(self, x, dyn):
        """Terminal constraint values for final states (..., nx)."""
        c = dyn.space.diff(x, self.goal)[..., list(self.terminal_idx)]
        if self.terminal_fn is not None:
            c = np.concatenate([c, self.terminal_fn(x)], axis=-1)
        return c

    def terminal_jacobian(self, x, dyn):
        J = dyn.space.diff_jac(dyn.space.diff(x, self.goal))[list(self.terminal_idx)]
        if self.terminal_jac is not None:
            J = np.concatenate([J, self.terminal_jac(x)])
        elif self.terminal_fn is not None:
            d = EPS * np.eye(dyn.space.ndx)
            c = self.terminal_fn(dyn.space.integrate(x[None], d))
            c = c - self.terminal_fn(dyn.space.integrate(x[None], -d))
            J = np.concatenate([J, c.T / (2 * EPS)])
        return J


class SiteKinematics:
    """World positions of sites, and their Jacobians, for batches of states."""

    def __init__(self, model: mujoco.MjModel, sites):
        self.model, self.data = model, mujoco.MjData(model)
        self.ids = [model.site(s).id for s in sites]

    def _each(self, x, com):
        for i, q in enumerate(x.reshape(-1, x.shape[-1])[:, : self.model.nq]):
            self.data.qpos[:] = q
            mujoco.mj_kinematics(self.model, self.data)
            if com:
                mujoco.mj_comPos(self.model, self.data)
            yield i

    def pos(self, x):
        """(..., nx) -> (..., nsite, 3)"""
        out = np.empty((int(np.prod(x.shape[:-1])), len(self.ids), 3))
        for i in self._each(x, com=False):
            out[i] = self.data.site_xpos[self.ids]
        return out.reshape(*x.shape[:-1], len(self.ids), 3)

    def jac(self, x):
        """(..., nx) -> (..., nsite, 3, ndx)"""
        nv, ndx = self.model.nv, 2 * self.model.nv + self.model.na
        out = np.zeros((int(np.prod(x.shape[:-1])), len(self.ids), 3, ndx))
        J = np.zeros((3, nv))
        for i in self._each(x, com=True):
            for s, sid in enumerate(self.ids):
                mujoco.mj_jacSite(self.model, self.data, J, None, sid)
                out[i, s, :, :nv] = J
        return out.reshape(*x.shape[:-1], len(self.ids), 3, ndx)
