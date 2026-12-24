"""Model predictive control: solve a short window again and again from the measured state."""

from dataclasses import replace

import numpy as np

from .dynamics import Dynamics
from .problem import Problem
from .solver import HMDDP, Options


class MPC:
    """Track the reference of a long ``problem`` over a moving window.

    ``problem.xf`` must be a trajectory; after its end the last state is repeated.
    Each plan starts from the previous one, shifted in time, and takes only
    ``iterations`` DDP steps. If even 1/8 of a step does not help, the shifted plan is
    kept, which bounds the planning time. The guess does not have to start at the measured state:
    the difference is a gap at the first node, which the step closes. The terminal
    equality of the long problem is dropped, and ``Qf`` is applied to the end of the
    window.

    ``feedback`` scales the returned gains. They are computed for the planned contacts, so
    less than 1 can be steadier when the real contacts differ.
    """

    def __init__(self, dyn: Dynamics, problem: Problem, horizon: int = 40,
                 iterations: int = 1, tau: float = 1e-2, phases: int | None = None,
                 feedback: float = 1.0):
        self.dyn, self.horizon, self.feedback = dyn, horizon, feedback
        self.problem = replace(problem, N=horizon, terminal_idx=(), terminal_fn=None)
        self.xref = problem.xf
        self.uref = np.broadcast_to(problem.uref, (problem.N, dyn.nu))
        self.options = Options(phases=phases or horizon, max_outer=1, max_inner=iterations,
                               tau0=tau, merge=False, n_alphas=4)
        self.t = self.xs = self.us = None

    def plan(self, t: int, x: np.ndarray, xref: np.ndarray | None = None,
             uref: np.ndarray | None = None):
        """Plan from state ``x`` at step ``t``. Returns states, controls and gains.

        ``xref`` (horizon + 1, nx) and ``uref`` (horizon, nu) replace the references of the
        long problem.
        """
        nodes = t + np.arange(self.horizon + 1)
        if xref is None:
            xref = self.xref[np.minimum(nodes, len(self.xref) - 1)]
        if uref is None:
            uref = self.uref[np.minimum(nodes[:-1], len(self.uref) - 1)]
        if self.xs is None:
            xs, us = xref.copy(), uref.copy()
        else:
            i = np.arange(self.horizon + 1) + t - self.t
            xs = np.where((i <= self.horizon)[:, None], self.xs[np.minimum(i, self.horizon)], xref)
            us = np.where((i[:-1] < self.horizon)[:, None],
                          self.us[np.minimum(i[:-1], self.horizon - 1)], uref)
        p = replace(self.problem, x0=x, xf=xref, uref=uref)
        r = HMDDP(self.dyn, p, self.options).solve(xs, us)
        self.t, self.xs, self.us = t, r.xs, r.us
        return r.xs, r.us, self.feedback * r.K
