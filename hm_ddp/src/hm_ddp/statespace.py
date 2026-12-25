"""State differences for models with free and ball joints.

A state is [qpos, qvel, act] with ``nx = nq + nv + na`` entries, where ``act`` are the
activations of actuators with their own dynamics (often none). Perturbations live in the
tangent space with ``ndx = 2 * nv + na`` entries. Conventions match MuJoCo's
``mj_integratePos``: rotation perturbations are in the body frame, q * exp(w).
All functions work on arrays with any leading batch dimensions.
"""

import mujoco
import numpy as np


def quat_mul(a, b):
    aw, av, bw, bv = a[..., :1], a[..., 1:], b[..., :1], b[..., 1:]
    return np.concatenate([aw * bw - (av * bv).sum(-1, keepdims=True),
                           aw * bv + bw * av + np.cross(av, bv)], axis=-1)


def quat_exp(w):
    angle = np.linalg.norm(w, axis=-1, keepdims=True)
    return np.concatenate([np.cos(angle / 2), 0.5 * np.sinc(angle / (2 * np.pi)) * w], axis=-1)


def quat_log(q):
    q = np.where(q[..., :1] < 0, -q, q)  # shortest rotation
    n = np.linalg.norm(q[..., 1:], axis=-1, keepdims=True)
    small = n < 1e-10
    scale = np.where(small, 2.0, 2 * np.arctan2(n, q[..., :1]) / np.where(small, 1.0, n))
    return scale * q[..., 1:]


def log_jacobian(w):
    """d log(exp(w) exp(d)) / dd at d = 0 (inverse right Jacobian of SO(3))."""
    a2 = (w**2).sum(-1)[..., None, None]
    a = np.sqrt(a2)
    small = a < 1e-4
    s = np.where(small, 1.0, a)
    c = np.where(small, 1 / 12, 1 / s**2 - 1 / (2 * s * np.tan(s / 2)))
    W = np.zeros((*w.shape[:-1], 3, 3))
    W[..., 0, 1], W[..., 0, 2], W[..., 1, 2] = -w[..., 2], w[..., 1], -w[..., 0]
    W[..., 1, 0], W[..., 2, 0], W[..., 2, 1] = w[..., 2], -w[..., 1], w[..., 0]
    return np.eye(3) + 0.5 * W + c * (W @ W)


class StateSpace:
    def __init__(self, model: mujoco.MjModel):
        self.nq, self.nv, self.na = model.nq, model.nv, model.na
        self.nx, self.ndx = model.nq + model.nv + model.na, 2 * model.nv + model.na
        self.quats, qi, vi = [], [], []  # quaternion (qpos, dof) addresses; plain entries
        for j in range(model.njnt):
            q, v, kind = model.jnt_qposadr[j], model.jnt_dofadr[j], model.jnt_type[j]
            if kind == mujoco.mjtJoint.mjJNT_FREE:
                qi += [q, q + 1, q + 2]
                vi += [v, v + 1, v + 2]
                self.quats.append((q + 3, v + 3))
            elif kind == mujoco.mjtJoint.mjJNT_BALL:
                self.quats.append((q, v))
            else:
                qi.append(q)
                vi.append(v)
        self.xi = np.array(qi + [self.nq + i for i in range(self.nv + self.na)])
        self.di = np.array(vi + [self.nv + i for i in range(self.nv + self.na)])

    def diff(self, x, x0):
        """The tangent vector d with x = integrate(x0, d)."""
        if not self.quats:
            return x - x0
        x, x0 = np.broadcast_arrays(x, x0)
        d = np.empty((*x.shape[:-1], self.ndx))
        d[..., self.di] = x[..., self.xi] - x0[..., self.xi]
        for q, v in self.quats:
            conj = x0[..., q : q + 4] * [1, -1, -1, -1]
            d[..., v : v + 3] = quat_log(quat_mul(conj, x[..., q : q + 4]))
        return d

    def integrate(self, x0, d):
        if not self.quats:
            return x0 + d
        shape = np.broadcast_shapes(x0.shape[:-1], d.shape[:-1])
        x0, d = np.broadcast_to(x0, (*shape, self.nx)), np.broadcast_to(d, (*shape, self.ndx))
        x = np.empty((*shape, self.nx))
        x[..., self.xi] = x0[..., self.xi] + d[..., self.di]
        for q, v in self.quats:
            y = quat_mul(x0[..., q : q + 4], quat_exp(d[..., v : v + 3]))
            x[..., q : q + 4] = y / np.linalg.norm(y, axis=-1, keepdims=True)
        return x

    def diff_jac(self, d):
        """Jacobian of diff(x, x0) with respect to a tangent change of x."""
        J = np.broadcast_to(np.eye(self.ndx), (*d.shape[:-1], self.ndx, self.ndx))
        if self.quats:
            J = J.copy()
            for _, v in self.quats:
                J[..., v : v + 3, v : v + 3] = log_jacobian(d[..., v : v + 3])
        return J
