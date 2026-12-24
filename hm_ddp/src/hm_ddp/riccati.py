"""Sequential parts of a DDP iteration, compiled with Numba.

Compiling the loop over time avoids NumPy call overhead, which matters for small
systems. The matrix products use BLAS (through SciPy), which matters for large ones.
"""

import numpy as np
from numba import njit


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
    """Riccati recursion with gaps. Returns (ok, k, K, v, V); not ok if Quu is not PD.

    v[t] and V[t] are the gradient and Hessian of the value function (cost to go) at x_t.
    """
    N, nx, nu = B.shape
    k, K = np.zeros((N, nu)), np.zeros((N, nu, nx))
    vx, vxx = vx.copy(), vxx.copy()
    v, V = np.empty((N + 1, nx)), np.empty((N + 1, nx, nx))
    v[N], V[N] = vx, vxx
    vxp = np.empty(nx)
    rhs = np.empty((nu, 1 + nx))
    for t in range(N - 1, -1, -1):
        for i in range(nx):
            vxp[i] = vx[i]
            for m in range(nx):
                vxp[i] += vxx[i, m] * gaps[t, m]
        At, Bt = np.ascontiguousarray(A[t]), np.ascontiguousarray(B[t])
        Qx, Qu = lx[t] + At.T @ vxp, lu[t] + Bt.T @ vxp
        VA, VB = vxx @ At, vxx @ Bt
        Qxx, Quu, Qux = lxx[t] + At.T @ VA, luu[t] + Bt.T @ VB, lux[t] + Bt.T @ VA

        H = Quu.copy()
        for i in range(nu):
            H[i, i] += reg
            rhs[i, 0] = -Qu[i]
            for j in range(nx):
                rhs[i, 1 + j] = -Qux[i, j]
        if not _chol_solve(H, rhs):
            return False, k, K, v, V
        k[t], K[t] = rhs[:, 0], rhs[:, 1:]

        kt, Kt = k[t], K[t]
        vx = Qx + Kt.T @ (Quu @ kt + Qu) + Qux.T @ kt
        vxx = Qxx + Kt.T @ (Quu @ Kt + Qux) + Qux.T @ Kt
        for i in range(nx):
            for j in range(i):
                vxx[i, j] = vxx[j, i] = 0.5 * (vxx[i, j] + vxx[j, i])
        v[t], V[t] = vx, vxx
    return True, k, K, v, V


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
