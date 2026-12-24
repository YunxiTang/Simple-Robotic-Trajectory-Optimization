import numpy as np
import pytest

from hm_ddp import MujocoCPU
from hm_ddp.examples.planar_quadrotor import make_model, path, path_jac
from hm_ddp.penalty import AugmentedBarrier
from hm_ddp.riccati import backward, linear_rollout


def matlab_rk4(x, u, dt=0.01, m=0.8, g=9.81, l=0.3):
    """Port of @planar_quadrotor/planar_quadrotor.m."""
    J = 0.2 * m * l * l

    def f(x):
        F, th = u.sum(-1), x[:, 2]
        acc = np.stack([-F * np.sin(th) / m, F * np.cos(th) / m - g,
                        l / 2 * (u[:, 1] - u[:, 0]) / J], axis=1)
        return np.concatenate([x[:, 3:], acc], axis=1)

    k1 = f(x)
    k2 = f(x + 0.5 * dt * k1)
    k3 = f(x + 0.5 * dt * k2)
    k4 = f(x + dt * k3)
    return x + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)


@pytest.fixture(scope="module")
def dyn():
    d = MujocoCPU(make_model(), nthread=2)
    yield d
    d.close()


@pytest.fixture
def batch():
    rng = np.random.default_rng(0)
    return rng.normal(size=(50, 6)), rng.uniform(0.1, 5, size=(50, 2))


def test_step_matches_matlab_model(dyn, batch):
    np.testing.assert_allclose(dyn.step(*batch), matlab_rk4(*batch), atol=1e-12)


def test_linearize(dyn, batch):
    x, u = batch
    A, B = dyn.linearize(x, u)
    h = 1e-5
    for i in range(6):
        d = h * np.eye(6)[i]
        ref = (matlab_rk4(x + d, u) - matlab_rk4(x - d, u)) / (2 * h)
        np.testing.assert_allclose(A[:, :, i], ref, atol=1e-7)
    for i in range(2):
        d = h * np.eye(2)[i]
        ref = (matlab_rk4(x, u + d) - matlab_rk4(x, u - d)) / (2 * h)
        np.testing.assert_allclose(B[:, :, i], ref, atol=1e-7)


def test_path_jacobian(batch):
    x, u = batch
    cx, cu = path_jac(x, u)
    h = 1e-6
    for i in range(6):
        d = h * np.eye(6)[i]
        np.testing.assert_allclose(cx[:, :, i], (path(x + d, u) - path(x - d, u)) / (2 * h), atol=1e-7)
    for i in range(2):
        d = h * np.eye(2)[i]
        np.testing.assert_allclose(cu[:, :, i], (path(x, u + d) - path(x, u - d)) / (2 * h), atol=1e-7)


@pytest.mark.parametrize("kind", ["ineq", "eq"])
def test_penalty_derivatives(kind):
    c = np.linspace(-1, 0.5, 42)
    pen = AugmentedBarrier(c.shape, c.shape, tau=0.3, lam0=0.7)
    pen.lam_eq[:] = -0.4
    p, h = getattr(pen, kind), 1e-6
    _, d1, d2 = p(c)
    np.testing.assert_allclose(d1, (p(c + h)[0] - p(c - h)[0]) / (2 * h), rtol=1e-5, atol=1e-7)
    np.testing.assert_allclose(d2, (p(c + h)[1] - p(c - h)[1]) / (2 * h), rtol=1e-5, atol=1e-7)


def test_penalty_reaches_exact_solution_at_fixed_tau():
    """min 1/2 (x - 2)^2 s.t. x <= 1 has x = 1, lam = 1; tau is never reduced."""
    pen, x = AugmentedBarrier((1,), (0,), tau=0.5, lam0=5.0), np.zeros(1)
    for _ in range(60):
        for _ in range(30):
            _, d1, d2 = pen.ineq(x - 1)
            x = x - (x - 2 + d1) / (1 + d2)
        pen.update(x - 1, np.zeros(0))
    np.testing.assert_allclose([x[0], pen.lam[0]], 1, atol=1e-8)


def test_diverged_rows_are_nan_not_reset(dyn, batch, tmp_path, monkeypatch):
    """MuJoCo's auto-reset would otherwise return a plausible state near qpos0."""
    monkeypatch.chdir(tmp_path)  # MuJoCo logs warnings to the working directory
    x, u = batch[0][:4].copy(), batch[1][:4].copy()
    x[1, 3], x[2, 0], u[3, 0] = 1e11, np.nan, 1e13
    y = dyn.step(x, u)
    np.testing.assert_allclose(y[0], matlab_rk4(x[:1], u[:1])[0], atol=1e-12)
    assert np.isnan(y[1:]).all()
    assert not list(tmp_path.iterdir())


def test_backward_matches_dense_kkt():
    """The DDP step must solve the equality-constrained QP it is derived from."""
    rng = np.random.default_rng(1)
    N, nx, nu = 5, 3, 2
    A, B = rng.normal(size=(N, nx, nx)), rng.normal(size=(N, nx, nu))
    gaps, lx, lu = rng.normal(size=(N, nx)), rng.normal(size=(N, nx)), rng.normal(size=(N, nu))
    M = rng.normal(size=(N, nx + nu, nx + nu))
    H = M @ M.transpose(0, 2, 1) + np.eye(nx + nu)
    vx, vxx = rng.normal(size=nx), 2 * np.eye(nx)
    ok, k, K, v, V = backward(A, B, gaps, lx, lu, H[:, :nx, :nx].copy(), H[:, nx:, nx:].copy(),
                        H[:, nx:, :nx].copy(), vx, vxx, 0.0)
    dx, du = linear_rollout(A, B, gaps, k, K)

    # unknowns [x0 u0 x1 u1 ... xN], constraints x0 = 0 and the linear dynamics
    n, s = N * (nx + nu) + nx, nx + nu
    P, q = np.zeros((n, n)), np.zeros(n)
    C, d = np.zeros(((N + 1) * nx, n)), np.zeros((N + 1) * nx)
    C[:nx, :nx] = np.eye(nx)
    for t in range(N):
        z, row = slice(t * s, (t + 1) * s), slice((t + 1) * nx, (t + 2) * nx)
        P[z, z], q[z] = H[t], np.concatenate([lx[t], lu[t]])
        C[row, z] = -np.concatenate([A[t], B[t]], axis=1)
        C[row, (t + 1) * s : (t + 1) * s + nx] = np.eye(nx)
        d[row] = gaps[t]
    P[-nx:, -nx:], q[-nx:] = vxx, vx
    kkt = np.block([[P, C.T], [C, np.zeros((len(d), len(d)))]])
    sol = np.linalg.solve(kkt, np.concatenate([-q, d]))[:n]
    assert ok
    ref = np.concatenate([np.concatenate([dx[t], du[t]]) for t in range(N)] + [dx[N]])
    np.testing.assert_allclose(ref, sol, atol=1e-9)


def test_backward_rejects_indefinite():
    I = np.eye(2)[None]
    z = np.zeros((1, 2))
    args = (I, I, z, z, z, I, -5 * I, 0 * I, np.zeros(2), np.eye(2))
    assert not backward(*args, 0.0)[0]
    assert backward(*args, 10.0)[0]
