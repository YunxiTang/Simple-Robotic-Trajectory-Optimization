"""MuJoCo Warp backend: one world per batch row, in float32.

Install with ``uv sync --extra warp``. Runs on an NVIDIA GPU, or on the CPU for
development. Import this module explicitly; ``hm_ddp`` does not import Warp.
"""

import mujoco
import mujoco_warp as mjw
import numpy as np
import warp as wp

from .dynamics import central_difference
from .statespace import StateSpace


_O = mjw.OverflowType
_OUT_OF_SPACE = (_O.NEFC | _O.NJMAX_NNZ | _O.BROADPHASE | _O.NARROWPHASE
                 | _O.CCD | _O.HFIELD | _O.EPA_HORIZON)


class MujocoWarp:
    precision = float(np.finfo(np.float32).eps)

    def __init__(self, model: mujoco.MjModel, device: str | None = None,
                 eps: float | tuple[float, float, float] = 2e-2, **data_kwargs):
        """``data_kwargs`` go to ``mujoco_warp.make_data`` (e.g. nconmax, njmax).

        ``eps`` is the finite-difference step, either one for all directions or a tuple
        for (positions, velocities, controls). It is large because float32 rounding in
        the difference is divided by it. With contacts the position step has to be far
        smaller than the penetration (about 1 mm), or it makes and breaks contacts.
        """
        self.space = StateSpace(model)
        self.nq, self.nx, self.nu = model.nq, model.nq + model.nv, model.nu
        self.dt = float(model.opt.timestep)
        self.eps = np.repeat(np.broadcast_to(eps, 3), [model.nv, model.nv, model.nu])
        self.device = wp.get_device(device)
        self._mjm, self._data_kwargs = model, data_kwargs
        with wp.ScopedDevice(self.device):
            self._model = mjw.put_model(model)
            # Diverged line-search candidates are expected; ``step`` returns NaN for them
            self._model.opt.warn_overflow &= ~_O.BADQACC
        self._batches = {}

    def _batch(self, n):
        """Simulation data for ``n`` worlds. The solver only uses a few sizes."""
        if n not in self._batches:
            d = mjw.make_data(self._mjm, nworld=n, **self._data_kwargs)
            graph = None
            if self.device.is_cuda:
                with wp.ScopedCapture() as capture:
                    mjw.step(self._model, d)
                graph = capture.graph
            self._batches[n] = d, graph
        return self._batches[n]

    def step(self, x, u):
        with wp.ScopedDevice(self.device):
            d, graph = self._batch(len(x))
            d.qpos.assign(x[:, : self.nq].astype(np.float32))
            d.qvel.assign(x[:, self.nq :].astype(np.float32))
            d.ctrl.assign(u.astype(np.float32))
            # Rows are unrelated between calls, so carry nothing over. A world that
            # diverged earlier would otherwise pass its NaNs on through the warm start.
            d.time.zero_()
            d.qacc_warmstart.zero_()
            d.overflow.zero_()
            if graph is None:
                mjw.step(self._model, d)
            else:
                wp.capture_launch(graph)
            flags = d.overflow.numpy()
            diverged = (flags & _O.BADQACC) != 0
            if (flags[~diverged] & _OUT_OF_SPACE).any():
                raise RuntimeError(
                    "MuJoCo Warp ran out of contact or constraint space; "
                    "pass larger nconmax / njmax to MujocoWarp"
                )
            y = np.concatenate([d.qpos.numpy(), d.qvel.numpy()], axis=1).astype(float)
            y[diverged] = np.nan
            return y

    def linearize(self, x, u):
        return central_difference(self.step, self.space, x, u, self.eps)

    def close(self):
        self._batches.clear()
