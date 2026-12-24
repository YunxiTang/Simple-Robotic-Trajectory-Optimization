"""Distances between capsules on a robot with hinge joints, for self-collision constraints.

Everything is computed in the frame of the root body, so the distances and their
derivatives only depend on the joint angles.
"""

import mujoco
import numpy as np
from numba import njit


@njit(cache=True)
def _closest(p, u, q, v):
    """Closest points of the segments p + s u and q + t v, with s and t in [0, 1]."""
    a = b = c = d = e = 0.0
    for i in range(3):
        w = p[i] - q[i]
        a, b, c, d, e = a + u[i] * u[i], b + u[i] * v[i], c + v[i] * v[i], d + u[i] * w, e + v[i] * w
    den = a * c - b * b
    s = min(max((b * e - c * d) / den, 0.0), 1.0) if den > 1e-9 * a * c else 0.5
    t = min(max((b * s + e) / c, 0.0), 1.0)
    s = min(max((b * t - d) / a, 0.0), 1.0)
    return s, t


@njit(cache=True)
def _distances(parent, pos, rot, axis, body, start, along, radius, pairs, above, Q, derivative):
    """Distances (n, pairs) for joint angles ``Q`` (n, joints), and their Jacobian."""
    n, nb, nc, npair = len(Q), len(parent), len(body), len(pairs)
    out = np.empty((n, npair))
    jac = np.zeros((n if derivative else 0, npair, nb))
    O, D, R = np.empty((nb, 3)), np.empty((nb, 3)), np.empty((nb, 3, 3))
    P, V = np.empty((nc, 3)), np.empty((nc, 3))
    S, x, y, m = np.empty((3, 3)), np.empty(3), np.empty(3), np.empty(3)
    for k in range(n):
        for j in range(nb):
            up = parent[j]
            if up < 0:
                O[j], S[:] = pos[j], rot[j]
            else:
                for i in range(3):
                    O[j, i] = O[up, i] + R[up, i, 0] * pos[j, 0] + R[up, i, 1] * pos[j, 1] + R[up, i, 2] * pos[j, 2]
                    for l in range(3):
                        S[i, l] = R[up, i, 0] * rot[j, 0, l] + R[up, i, 1] * rot[j, 1, l] + R[up, i, 2] * rot[j, 2, l]
            ax, ay, az = axis[j]
            s, c = np.sin(Q[k, j]), np.cos(Q[k, j])
            d = 1 - c
            for i in range(3):
                a, b, e = S[i]
                D[j, i] = a * ax + b * ay + e * az
                R[j, i, 0] = a * (c + d * ax * ax) + b * (d * ax * ay + s * az) + e * (d * ax * az - s * ay)
                R[j, i, 1] = a * (d * ax * ay - s * az) + b * (c + d * ay * ay) + e * (d * ay * az + s * ax)
                R[j, i, 2] = a * (d * ax * az + s * ay) + b * (d * ay * az - s * ax) + e * (c + d * az * az)
        for g in range(nc):
            j = body[g]
            for i in range(3):
                P[g, i] = O[j, i] + R[j, i, 0] * start[g, 0] + R[j, i, 1] * start[g, 1] + R[j, i, 2] * start[g, 2]
                V[g, i] = R[j, i, 0] * along[g, 0] + R[j, i, 1] * along[g, 1] + R[j, i, 2] * along[g, 2]
        for r in range(npair):
            f, g = pairs[r]
            s, t = _closest(P[f], V[f], P[g], V[g])
            size = 0.0
            for i in range(3):
                x[i], y[i] = P[f, i] + s * V[f, i], P[g, i] + t * V[g, i]
                m[i] = x[i] - y[i]
                size += m[i] * m[i]
            size = np.sqrt(size)
            out[k, r] = size - radius[f] - radius[g]
            if not derivative:
                continue
            for i in range(3):
                m[i] /= max(size, 1e-9)
            for sign, z, b in ((1.0, x, body[f]), (-1.0, y, body[g])):
                for j in range(nb):
                    if above[b, j]:  # the joint moves this capsule
                        a0, a1, a2 = z[0] - O[j, 0], z[1] - O[j, 1], z[2] - O[j, 2]
                        jac[k, r, j] += sign * (m[0] * (D[j, 1] * a2 - D[j, 2] * a1)
                                                + m[1] * (D[j, 2] * a0 - D[j, 0] * a2)
                                                + m[2] * (D[j, 0] * a1 - D[j, 1] * a0))
    return out, jac


class LimbDistances:
    """Distances between capsules on a floating robot whose other joints are hinges.

    ``capsules`` maps names to (body, start, end, radius) in the frame of the body, and
    ``pairs`` lists the pairs of names to compare.
    """

    def __init__(self, model, capsules, pairs):
        joints = np.arange(1, model.njnt)
        if (model.jnt_type[joints] != mujoco.mjtJoint.mjJNT_HINGE).any() or model.jnt_pos[joints].any():
            raise ValueError("only hinges at the body origins are supported")
        bodies = model.jnt_bodyid[joints]
        index = {b: j for j, b in enumerate(bodies)}
        root = model.jnt_bodyid[0]
        if any(model.body_parentid[b] not in (root, *index) for b in bodies) or len(index) != len(bodies):
            raise ValueError("every body between a hinge and the root needs exactly one hinge")
        parent = np.array([index.get(model.body_parentid[b], -1) for b in bodies])
        rot = np.empty((len(bodies), 9))
        for R, b in zip(rot, bodies):
            mujoco.mju_quat2Mat(R, model.body_quat[b])
        above = np.zeros((len(bodies),) * 2, bool)
        for j in range(len(bodies)):
            i = j
            while i >= 0:
                above[j, i], i = True, parent[i]
        names = list(capsules)
        body = np.array([index[model.body(capsules[n][0]).id] for n in names])
        start, end = (np.array([capsules[n][k] for n in names], float) for k in (1, 2))
        self.pairs = [tuple(q) for q in pairs]
        self.args = (parent, model.body_pos[bodies].copy(), rot.reshape(-1, 3, 3), model.jnt_axis[joints].copy(),
                     body, start, end - start, np.array([capsules[n][3] for n in names], float),
                     np.array([[names.index(a), names.index(b)] for a, b in pairs]), above)
        self.nq, self.nv, self.joints = model.nq, model.nv, len(joints)

    def _run(self, x, derivative):
        q = np.ascontiguousarray(x[..., 7 : self.nq].reshape(-1, self.joints))
        return _distances(*self.args, np.where(np.isfinite(q), q, 0.0), derivative)

    def __call__(self, x):
        """States (..., nx) -> distances (..., pairs)"""
        return self._run(x, False)[0].reshape(*x.shape[:-1], len(self.pairs))

    def jac(self, x):
        """States (..., nx) -> Jacobian (..., pairs, 2 nv) in the tangent space"""
        J = np.zeros((*x.shape[:-1], len(self.pairs), 2 * self.nv))
        J[..., 6 : self.nv] = self._run(x, True)[1].reshape(*x.shape[:-1], len(self.pairs), self.joints)
        return J
