"""Retarget the recorded motions for the paper's plots: fit, plan and performance per clip.

    cd hm_ddp && uv run python tools/paper/retarget_data.py OUT.npz [clip ...]

Saved per clip: the RMS joint error over time of the plan and of the performed motion to
the fitted one, the plan's cost before (MPC run) and after optimization, and the joint
angles of the fit, the plan and the performance, without a push. Planning times are ignored in the performance (see mpc_data.py).
"""

import sys
import time

import numpy as np

from hm_ddp import MujocoCPU
from hm_ddp.examples import retarget as R
from hm_ddp.statespace import StateSpace


def joint_error(m, xs, target):
    n = min(len(xs), len(target))
    e = np.degrees(StateSpace(m).diff(xs[:n], target[:n])[:, 6 : m.nv])
    return np.sqrt((e**2).mean(1))


def run(clip):
    m = R.different_robot(R.g1(), "torso_link", friction=R.GRIP)
    _, p, fit, _ = R.retarget_problem(clip, m)
    dyn = MujocoCPU(m)
    t0 = time.perf_counter()
    guess = R.track(p, dyn, m.actuator_forcerange[:, 1])
    xs, us = R.plan(p, dyn, m.actuator_forcerange[:, 1])
    seconds = time.perf_counter() - t0
    robot = R.g1(soft=False, timestep=0.002)
    done, _, times, up = R.perform(p, MujocoCPU(m, central=False), (xs, us), robot, latency=0.0)
    costs = np.array([p.cost(*guess, dyn), p.cost(xs, us, dyn)])
    print(f"{clip}: cost {costs[0]:.3f} -> {costs[1]:.3f}, planned in {seconds:.0f} s, "
          f"{'stood' if up else 'FELL'}, RMS {R.errors(m, done, fit)[0]:.1f} deg", flush=True)
    return {"plan_err": joint_error(m, xs, fit), "done_err": joint_error(m, done, fit),
            "q_fit": fit[:, 7 : m.nq], "q_plan": xs[:, 7 : m.nq], "q_done": done[:, 7 : m.nq],
            "costs": costs, "info": np.array([m.opt.timestep, seconds, up])}


if __name__ == "__main__":
    data = {}
    for clip in sys.argv[2:] or list(R.CLIPS):
        data.update({f"{clip}/{k}": v for k, v in run(clip).items()})
    np.savez_compressed(sys.argv[1], **data)
