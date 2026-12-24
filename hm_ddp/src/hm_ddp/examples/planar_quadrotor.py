"""Planar quadrotor among circular obstacles.

Same problem as in the former MATLAB solvers (ddp/al_barrier/Planar_Quadrotor in the git
history), except that the terminal pose is a hard equality.
"""

import argparse
import time
from pathlib import Path

import mujoco
import numpy as np

from hm_ddp import HMDDP, MujocoCPU, Options, Problem
from hm_ddp.examples.video import add_geom, add_path, save_video

OBSTACLES = np.array([[2.0, 2.0, 0.6], [3.0, 1.0, 0.5], [4.0, 2.0, 0.6]])  # x, z, radius
U_MIN, U_MAX, TILT = 0.1, 5.0, np.deg2rad(30)


def make_model():
    return mujoco.MjModel.from_xml_path(str(Path(__file__).with_name("planar_quadrotor.xml")))


def path(x, u):
    d = x[..., None, :2] - OBSTACLES[:, :2]
    obstacles = OBSTACLES[:, 2] ** 2 - (d**2).sum(-1)
    th = x[..., 2:3]
    return np.concatenate(
        [obstacles, -x[..., 1:2], th - TILT, -th - TILT, u - U_MAX, U_MIN - u], axis=-1
    )


def path_jac(x, u):
    cx, cu = np.zeros((*x.shape[:-1], 10, 6)), np.zeros((*x.shape[:-1], 10, 2))
    cx[..., :3, :2] = -2 * (x[..., None, :2] - OBSTACLES[:, :2])
    cx[..., 3, 1] = -1
    cx[..., 4, 2], cx[..., 5, 2] = 1, -1
    cu[..., 6:8, :], cu[..., 8:10, :] = np.eye(2), -np.eye(2)
    return cx, cu


def make_problem():
    return Problem(
        x0=np.array([5.0, 2.5, 0.2, 0, 0, 0]),
        xf=np.array([1.0, 1.5, 0, 0, 0, 0]),
        N=600, Q=np.eye(6), R=0.1 * np.eye(2), Qf=50 * np.eye(6),
        path=path, path_jac=path_jac, terminal_idx=(0, 1, 2),
    )


def initial_guess(p):
    """Straight line between the end states, with hover thrust."""
    s = np.linspace(0, 1, p.N + 1)[:, None]
    return (1 - s) * p.x0 + s * p.xf, np.full((p.N, 2), 0.8 * 9.81 / 2)


def plot(xs, us, dt, filename):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4))
    for ox, oz, r in OBSTACLES:
        a.add_patch(plt.Circle((ox, oz), r, color="0.7"))
    a.plot(xs[:, 0], xs[:, 1])
    a.plot(*xs[0, :2], "ko", label="start")
    a.plot(*xs[-1, :2], "k*", ms=10, label="goal")
    a.set(xlabel="x [m]", ylabel="z [m]", aspect="equal")
    a.legend()
    b.plot(np.arange(len(us)) * dt, us, label=["u1", "u2"])
    b.set(xlabel="t [s]", ylabel="thrust [N]")
    b.legend()
    fig.tight_layout()
    fig.savefig(filename, dpi=150)


def video(model, p, xs, filename):
    side = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]])  # cylinder axis along y

    def scenery(scene, _):
        for ox, oz, r in OBSTACLES:
            add_geom(scene, mujoco.mjtGeom.mjGEOM_CYLINDER, [r, 0.005, 0], [ox, 0, oz], side, (0.4, 0.42, 0.45, 1))
        for x, rgba in ((p.x0, (0.2, 0.2, 0.2, 1)), (p.xf, (0.1, 0.8, 0.1, 1))):
            add_geom(scene, mujoco.mjtGeom.mjGEOM_SPHERE, [0.04] * 3, [x[0], 0, x[1]], rgba=rgba)

        add_path(scene, np.c_[xs[::8, 0], np.full(len(xs[::8]), 0.05), xs[::8, 1]])

    save_video(model, xs, filename, (3, 0, 1.6), 4.6, 90, 0, decorate=scenery, goal=p.xf)


def run(dyn, p, options, *start):
    t0 = time.perf_counter()
    r = HMDDP(dyn, p, options).solve(*start)
    print(f"{type(dyn).__name__}: status={r.status} cost={r.cost:.6f} "
          f"violation={r.max_violation:.2e} terminal={r.terminal_error:.2e} "
          f"gap={r.max_gap:.2e} iterations={len(r.history)} "
          f"time={time.perf_counter() - t0:.2f}s\n")
    return r


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--phases", type=int, default=100)
    ap.add_argument("--threads", type=int, default=None)
    ap.add_argument("--backend", choices=["cpu", "warp"], default="cpu")
    ap.add_argument("--device", help="Warp device, e.g. cuda:0 or cpu")
    ap.add_argument("--polish", action="store_true",
                    help="refine a Warp solution with float64 CPU MuJoCo")
    ap.add_argument("--plot", metavar="PNG")
    ap.add_argument("--video", metavar="MP4")
    args = ap.parse_args()

    p = make_problem()
    model, options = make_model(), Options(phases=args.phases, verbose=True)
    if args.backend == "warp":
        from hm_ddp.warp_dynamics import MujocoWarp

        dyn = MujocoWarp(model, device=args.device)
    else:
        dyn = MujocoCPU(model, nthread=args.threads)
    r = run(dyn, p, options, *initial_guess(p))
    if args.backend == "warp" and args.polish:
        dyn.close()
        dyn = MujocoCPU(model, nthread=args.threads)
        r = run(dyn, p, options, r.xs, r.us, r.penalty)
    if args.plot:
        plot(r.xs, r.us, dyn.dt, args.plot)
    if args.video:
        video(model, p, r.xs, args.video)
    dyn.close()


if __name__ == "__main__":
    main()
