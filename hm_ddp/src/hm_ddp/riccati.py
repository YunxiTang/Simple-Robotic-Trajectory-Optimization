"""Sequential parts of a DDP iteration, compiled with Numba.

The explicit loops avoid per-step NumPy call overhead, which dominates for the
small state and input sizes used here.
"""

import numpy as np
from numba import njit


@njit(cache=True)
def _quad(P, V, S, out):
    """out += P' V S."""
    n, a, b = V.shape[0], P.shape[1], S.shape[1]
    for j in range(b):
        for i in range(n):
            vs = 0.0
            for m in range(n):
                vs += V[i, m] * S[m, j]
            for r in range(a):
                out[r, j] += P[i, r] * vs


@njit(cache=True)
def _chol_solve(H, rhs):
    """Factor H in place and solve H y = rhs in place. False if H is not PD."""
    n = H.shape[0]
    for j in range(n):
        d = H[j, j]
        for m in range(j):
            d -= H[j, m] ** 2
        if not d > 0.0:  # also catches NaN
            return False
        d = np.sqrt(d)
        H[j, j] = d
        for i in range(j + 1, n):
            s = H[i, j]
            for m in range(j):
                s -= H[i, m] * H[j, m]
            H[i, j] = s / d
    for c in range(rhs.shape[1]):
        for i in range(n):
            for m in range(i):
                rhs[i, c] -= H[i, m] * rhs[m, c]
            rhs[i, c] /= H[i, i]
        for i in range(n - 1, -1, -1):
            for m in range(i + 1, n):
                rhs[i, c] -= H[m, i] * rhs[m, c]
            rhs[i, c] /= H[i, i]
    return True


@njit(cache=True)
def backward(A, B, gaps, lx, lu, lxx, luu, lux, vx, vxx, reg):
    """Riccati recursion with gaps. Returns (ok, k, K, V); not ok if Quu is not PD.

    V[t] is the Hessian of the value function (cost to go) at x_t.
    """
    N, nx, nu = B.shape
    k, K = np.zeros((N, nu)), np.zeros((N, nu, nx))
    vx, vxx = vx.copy(), vxx.copy()
    V = np.empty((N + 1, nx, nx))
    V[N] = vxx
    vxp = np.empty(nx)
    rhs = np.empty((nu, 1 + nx))
    for t in range(N - 1, -1, -1):
        for i in range(nx):
            vxp[i] = vx[i]
            for m in range(nx):
                vxp[i] += vxx[i, m] * gaps[t, m]
        Qx, Qu = lx[t].copy(), lu[t].copy()
        for i in range(nx):
            for j in range(nx):
                Qx[j] += A[t, i, j] * vxp[i]
            for j in range(nu):
                Qu[j] += B[t, i, j] * vxp[i]
        Qxx, Quu, Qux = lxx[t].copy(), luu[t].copy(), lux[t].copy()
        _quad(A[t], vxx, A[t], Qxx)
        _quad(B[t], vxx, B[t], Quu)
        _quad(B[t], vxx, A[t], Qux)

        H = Quu.copy()
        for i in range(nu):
            H[i, i] += reg
            rhs[i, 0] = -Qu[i]
            for j in range(nx):
                rhs[i, 1 + j] = -Qux[i, j]
        if not _chol_solve(H, rhs):
            return False, k, K, V
        k[t], K[t] = rhs[:, 0], rhs[:, 1:]

        # vx = Qx + K'(Quu k + Qu) + Qux' k,  vxx = Qxx + K'(Quu K + Qux) + Qux' K
        for i in range(nx):
            vx[i] = Qx[i]
            for j in range(nx):
                vxx[i, j] = Qxx[i, j]
        for a in range(nu):
            w = Qu[a]
            for b in range(nu):
                w += Quu[a, b] * k[t, b]
            for i in range(nx):
                vx[i] += K[t, a, i] * w + Qux[a, i] * k[t, a]
            for j in range(nx):
                w = Qux[a, j]
                for b in range(nu):
                    w += Quu[a, b] * K[t, b, j]
                for i in range(nx):
                    vxx[i, j] += K[t, a, i] * w + Qux[a, i] * K[t, a, j]
        for i in range(nx):
            for j in range(i):
                vxx[i, j] = vxx[j, i] = 0.5 * (vxx[i, j] + vxx[j, i])
        V[t] = vxx
    return True, k, K, V


@njit(cache=True)
def linear_rollout(A, B, gaps, k, K):
    """Full (alpha = 1) step of the linearized problem; it scales with alpha."""
    N, nx, nu = B.shape
    dx, du = np.zeros((N + 1, nx)), np.empty((N, nu))
    for t in range(N):
        for a in range(nu):
            s = k[t, a]
            for j in range(nx):
                s += K[t, a, j] * dx[t, j]
            du[t, a] = s
        for i in range(nx):
            s = gaps[t, i]
            for j in range(nx):
                s += A[t, i, j] * dx[t, j]
            for a in range(nu):
                s += B[t, i, a] * du[t, a]
            dx[t + 1, i] = s
    return dx, du


@njit(cache=True)
def costates(A, lx, lxx, lux, vx, vxx, dx, du):
    """Multipliers p[t] of the linearized dynamics into x_t, for t = 1..N."""
    N, nx = lx.shape
    nu = du.shape[1]
    p = np.zeros((N + 1, nx))
    for i in range(nx):
        p[N, i] = vx[i]
        for j in range(nx):
            p[N, i] += vxx[i, j] * dx[N, j]
    for t in range(N - 1, 0, -1):
        for i in range(nx):
            s = lx[t, i]
            for j in range(nx):
                s += lxx[t, i, j] * dx[t, j] + A[t, j, i] * p[t + 1, j]
            for a in range(nu):
                s += lux[t, a, i] * du[t, a]
            p[t, i] = s
    return p
