"""Where does the time go on a GPU? Run it on a PC with an NVIDIA GPU, from hm_ddp/:

    uv sync --extra warp
    uv run --extra warp python tools/benchmark_gpu.py

It takes a few minutes, prints its results and saves them to benchmark_gpu.json. The first
call for each batch size compiles or allocates, and is not counted.
"""

import argparse
import json
import os
import platform
import time

import mujoco
import numpy as np
import warp as wp

from hm_ddp import HMDDP, MujocoCPU, Options
from hm_ddp.examples import inhand, systems
from hm_ddp.examples.planar_quadrotor import initial_guess, make_model, make_problem
from hm_ddp.riccati import backward, linear_rollout
from hm_ddp.warp_dynamics import MujocoWarp


def clock(f, seconds=1.0):
    """Median time of a call in ms, after one that does not count."""
    f()
    times, end = [], time.perf_counter() + seconds
    while len(times) < 3 or time.perf_counter() < end:
        t = time.perf_counter()
        f()
        times.append(time.perf_counter() - t)
    return round(1000 * float(np.median(times)), 3)


def cases():
    """Name, model, state, control and arguments of MujocoWarp."""
    m = make_model()
    yield "planar_quadrotor", m, np.array([5.0, 2.5, 0.2, 0, 0, 0]), np.full(2, 3.9), {}
    m, p, _, us, _ = systems.quadruped()
    yield "quadruped", m, p.x0, us[0], dict(eps=systems.WARP_EPS["quadruped"], nconmax=16, njmax=96)
    m = inhand.hand()
    yield "hand", m, inhand.grasp(m), np.clip(inhand.GRASP, *m.actuator_ctrlrange.T), dict(nconmax=96, njmax=400)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--device")
    ap.add_argument("--sizes", type=int, nargs="+", default=[512, 2048, 8192])
    ap.add_argument("--steps", type=int, default=50, help="of a rollout")
    ap.add_argument("--output", default="benchmark_gpu.json")
    args = ap.parse_args()
    device = wp.get_device(args.device)
    out = dict(device=device.name, cuda=device.is_cuda, memory_gb=round(device.total_memory / 1e9, 1),
               system=platform.platform(), cpus=os.cpu_count(), warp=wp.__version__, mujoco=mujoco.__version__)
    print(out)
    if not device.is_cuda:
        print("This is not a CUDA device, so the times say little about a GPU.")

    def record(name, f):
        try:
            out[name] = clock(f)
        except Exception as e:  # e.g. out of memory: note it and go on
            out[name] = f"{type(e).__name__}: {e}"
        print(f"{name}: {out[name]}", flush=True)

    rng = np.random.default_rng(0)
    for name, model, x0, u0, kwargs in cases():
        gpu, cpu = MujocoWarp(model, device=args.device, **kwargs), MujocoCPU(model)
        for n in args.sizes:
            x = np.tile(x0, (n, 1))
            u = np.tile(u0, (n, 1)) * rng.uniform(0.95, 1.05, (n, len(u0)))
            us = np.repeat(u[:, None], args.steps, axis=1)
            record(f"{name} {n} step gpu", lambda: gpu.step(x, u))
            record(f"{name} {n} step cpu", lambda: cpu.step(x, u))
            record(f"{name} {n} rollout gpu", lambda: gpu.rollout(x0, us))
            record(f"{name} {n} rollout cpu", lambda: cpu.rollout(x0, us))

            def copies():  # the transfers of one step
                with wp.ScopedDevice(gpu.device):
                    d = gpu._start(x)[0]
                    d.ctrl.assign(u.astype(np.float32))
                    return [a.numpy() for a in (d.qpos, d.qvel, d.overflow)]

            record(f"{name} {n} copies of one step", copies)
        # the same states on both, to see whether the physics agrees
        a, b = gpu.step(x[:512], u[:512]), cpu.step(x[:512], u[:512])
        out[f"{name} largest difference"] = float(np.abs(a - b).max())
        print(f"{name} largest difference: {out[f'{name} largest difference']:.1e}")
        N, ndx, nu = 100, cpu.space.ndx, cpu.nu
        xs, us = np.tile(x0, (N, 1)), np.tile(u0, (N, 1))
        record(f"{name} linearize {N} steps gpu", lambda: gpu.linearize(xs, us))
        record(f"{name} linearize {N} steps cpu", lambda: cpu.linearize(xs, us))
        A, B = cpu.linearize(xs, us)
        zero, eye = np.zeros((N, ndx)), np.eye(ndx)

        def pass_():
            r = backward(A, B, zero, zero, np.zeros((N, nu)), np.tile(0.01 * eye, (N, 1, 1)),
                         np.tile(0.01 * np.eye(nu), (N, 1, 1)), np.zeros((N, nu, ndx)), zero[0], eye, 1e-6)
            linear_rollout(A, B, zero, r[1], r[2])

        record(f"{name} backward pass {N} steps", pass_)
        gpu.close()
        cpu.close()

    p, dyn = make_problem(), MujocoWarp(make_model(), device=args.device)
    HMDDP(dyn, p, Options(max_outer=1, max_inner=2)).solve(*initial_guess(p))
    t = time.perf_counter()
    r = HMDDP(dyn, p, Options()).solve(*initial_guess(p))
    out["planar_quadrotor solve"] = dict(status=r.status, cost=r.cost, iterations=len(r.history),
                                         seconds=round(time.perf_counter() - t, 2))
    print("planar_quadrotor solve:", out["planar_quadrotor solve"])
    with open(args.output, "w") as f:
        json.dump(out, f, indent=1)
    print("saved", args.output)


if __name__ == "__main__":
    main()
