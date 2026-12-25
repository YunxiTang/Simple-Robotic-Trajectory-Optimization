"""Run the MPC examples for the paper's plots, with and without pushes.

    cd hm_ddp && uv run python tools/paper/mpc_data.py OUT.npz [anymal] [g1]

ANYmal C trots 1.2 m (the problem of Table II) with a 40 N s push to the side at 1.0 s.
G1 walks 8 steps with adaptive footholds and two 40 N s pushes, at 1.6 s and 3.4 s, to
alternating sides. Planning times are ignored: each plan takes effect one control period after its measurement,
so that the results do not depend on the load of the computer. Saved: true states, torques,
planning times, whether the robot stayed up, and for G1 the positions of the feet.
"""

import sys

import mujoco
import numpy as np

from hm_ddp import MPC, MujocoCPU
from hm_ddp.examples import humanoid as H
from hm_ddp.examples.mpc_trot import fine_plant, simulate
from hm_ddp.examples.systems import trot_problem


def anymal(push):
    model, p, *_ = trot_problem(com=1.2, steps=6)
    dyn = MujocoCPU(model, central=False)
    pushes = [(round(1.0 / dyn.dt), np.r_[0, push, 0])] if push else []
    xs, us, times, up = simulate(MPC(dyn, p, 40), fine_plant(model), p, pushes=pushes, latency=0.0)
    print(f"anymal push {push}: {'up' if up else 'FELL'}, {xs[-1, 0] - xs[0, 0]:.2f} m, plans "
          f"{1e3 * np.median(times):.1f} ms median {1e3 * times.max():.1f} ms max", flush=True)
    return {"xs": xs, "us": us, "times": times, "up": np.array(up), "ref": p.xf[:, :3],
            "info": np.array([dyn.dt, 1.0, push])}


def g1(push):
    model, p, *_ = H.walk_problem(8, 0.25)
    robot = H.different_robot(H.g1(soft=False, timestep=0.002), "torso_link")
    dt = model.opt.timestep
    pushes = [(round(t / dt), (-1) ** i * np.r_[0, push, 0]) for i, t in enumerate((1.6, 3.4))] if push else []
    c = H.controller(model, p, None, 8, 0.25, 0.6)
    xs, us, times, up = H.walk(c, p, robot, pushes, extra_steps=800, latency=0.0)
    d, feet = mujoco.MjData(robot), []
    for x in xs:
        d.qpos[:] = x[: robot.nq]
        mujoco.mj_kinematics(robot, d)
        feet.append([d.site(f).xpos.copy() for f in H.FEET])
    print(f"g1 push {push}: {'up' if up else 'FELL'}, {xs[-1, 0] - xs[0, 0]:.2f} m in {len(us) * dt:.1f} s, "
          f"plans {1e3 * np.median(times):.1f} ms median {1e3 * times.max():.1f} ms max, "
          f"late {np.mean(times > 2 * dt):.1%}", flush=True)
    return {"xs": xs, "us": us, "times": times, "up": np.array(up), "feet": np.array(feet),
            "ref": p.xf[:, :3], "info": np.array([dt, 1.6, push]),
            "limit": robot.actuator_forcerange[:, 1]}


if __name__ == "__main__":
    which = sys.argv[2:] or ["anymal", "g1"]
    data = {}
    for name, run in (("anymal", anymal), ("g1", g1)):
        if name in which:
            for push in (0, 40):
                data.update({f"{name}{push}/{k}": v for k, v in run(push).items()})
    np.savez_compressed(sys.argv[1], **data)
