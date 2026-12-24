"""ANYmal C trots under model predictive control and recovers from pushes.

    uv run python -m hm_ddp.examples.mpc_trot --push 0 40 --video mpc.mp4

The simulated robot runs at a 2 ms step, while the plans use 10 ms. A plan only takes
effect one planning period after the measurement it is based on, or later if computing
it took longer.
"""

import argparse
import copy
import math
import time

import mujoco
import numpy as np

from hm_ddp import MPC, MujocoCPU
from hm_ddp.examples.systems import LEG_TORQUE, trot_problem
from hm_ddp.examples.video import push_arrows, save_video


def simulate(controller, plant, p, every=2, delay=True, pushes=(), extra_steps=60,
             limit=LEG_TORQUE, fallen=0.25, latency=0.0, sensor=None):
    """Run the controller on ``plant``, which may differ from the planning model.

    Planning starts every ``every`` steps, for the state predicted at the end of that
    period, and the plan takes effect there. If planning takes longer, the robot follows
    the old plan until the new one is ready, and only then the next planning starts.
    ``latency`` is the assumed planning time in seconds, a function of the number of the
    plan that returns it, or "measured" for the real time. ``delay=False`` applies plans
    immediately.

    ``sensor`` turns the true state into the one that the controller sees; it is called
    once per step of ``plant``. The returned states are the true ones.
    ``pushes`` holds (step, impulse): a change of trunk momentum in N s, world frame.
    A controller with a method ``finished(t)`` can end the simulation early.
    ``limit`` is the torque limit and ``fallen`` the trunk height that counts as a fall.
    Returns states and controls at the planning step, planning times, and whether the
    trunk stayed up.
    """
    dyn = controller.dyn
    sub = round(dyn.dt / plant.opt.timestep)
    d = mujoco.MjData(plant)
    nq, mass = plant.nq, plant.body_subtreemass[1]
    d.qpos[:], d.qvel[:] = p.x0[:nq], p.x0[nq:]
    sensor = sensor or (lambda x: x)
    x, states, controls, times = sensor(p.x0.copy()), [p.x0.copy()], [], []

    def control(plan, t, x):
        t0, (xs, us, K) = plan
        i = min(t - t0, len(us) - 1)
        return np.clip(us[i] + K[i] @ dyn.space.diff(x, xs[i]), -limit, limit)

    plan = following = (0, controller.plan(0, x))
    ready = 0
    finished = getattr(controller, "finished", lambda t: False)
    for t in range(p.N + extra_steps):
        if finished(t):
            break
        for step, impulse in pushes:
            if step == t:
                d.qvel[:3] += np.asarray(impulse) / mass
                x = sensor(np.r_[d.qpos, d.qvel])
        if t == ready:
            start, at = x, t
            if delay:
                # switch to the finished plan, and make the next one for the state where
                # this one should lead
                plan, ahead = following, x[None]
                for i in range(t, t + every):
                    ahead = dyn.step(ahead, control(plan, i, ahead[0])[None])
                start, at = ahead[0], t + every
            begin = time.perf_counter()
            following = at, controller.plan(at, start)
            times.append(time.perf_counter() - begin)
            ready = t + every
            if delay:
                wait = (times[-1] if latency == "measured" else
                        latency(len(times) - 1) if callable(latency) else latency)
                ready = t + max(every, math.ceil(wait / dyn.dt - 1e-9))
            else:
                plan = following
        for _ in range(sub):
            d.ctrl[:] = control(plan, t, x)
            mujoco.mj_step(plant, d)
            x = sensor(np.r_[d.qpos, d.qvel])
        states.append(np.r_[d.qpos, d.qvel])
        controls.append(d.ctrl.copy())
        if d.qpos[2] < fallen:
            return np.array(states), np.array(controls), np.array(times), False
    return np.array(states), np.array(controls), np.array(times), True


def fine_plant(model, timestep=0.002):
    """The same robot simulated with a smaller step."""
    plant = copy.copy(model)
    plant.opt.timestep = timestep
    return plant


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--distance", type=float, default=2.4, help="metres")
    ap.add_argument("--steps", type=int, default=12)
    ap.add_argument("--push", type=float, nargs=2, metavar=("X", "Y"), default=(0, 40), help="N s")
    ap.add_argument("--push-at", type=float, nargs="*", default=(1.0, 2.6), help="seconds; the direction alternates")
    ap.add_argument("--horizon", type=int, default=40)
    ap.add_argument("--threads", type=int)
    ap.add_argument("--video", metavar="MP4")
    args = ap.parse_args()

    model, p, *_ = trot_problem(args.distance, args.steps)
    dyn = MujocoCPU(model, nthread=args.threads, central=False)
    pushes = [(round(t / dyn.dt), (-1) ** i * np.r_[args.push, 0]) for i, t in enumerate(args.push_at)]
    xs, us, times, up = simulate(MPC(dyn, p, args.horizon), fine_plant(model), p, pushes=pushes,
                                 latency="measured")
    print(f"{'walked' if up else 'FELL after'} {xs[-1, 0] - xs[0, 0]:.3f} m in {len(us) * dyn.dt:.2f} s, "
          f"final trunk error {np.linalg.norm(xs[-1, :3] - p.goal[:3]):.3f} m, "
          f"peak torque {np.abs(us).max():.0f} N m, planning time {1e3 * np.median(times):.0f} ms "
          f"(median) {1e3 * times.max():.0f} ms (max) for every {2e3 * dyn.dt:.0f} ms")
    if args.video:
        save_video(model, xs, args.video, (args.distance / 2, 0, 0.3), 2.2 + 0.9 * args.distance,
                   145, -20, decorate=push_arrows(xs, pushes), goal=p.goal)


if __name__ == "__main__":
    main()
