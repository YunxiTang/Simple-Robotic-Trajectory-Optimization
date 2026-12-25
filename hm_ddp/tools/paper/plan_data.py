"""Solve the planning examples once and save what the paper's plots need.

    cd hm_ddp && uv run python tools/paper/plan_data.py OUT.npz [system ...]

For every accepted inner step: cost, constraint violation, terminal error, largest defect
and the barrier parameter. The solver evaluates the cost of each accepted step on that
step's states and controls, so a wrapper around ``Problem.cost`` measures the violation and
terminal error at the same point without changing the solver.
Also saved: the replayed trajectories and the constrained quantities along them.
"""

import sys
import time

import numpy as np

from hm_ddp import HMDDP, MujocoCPU, SiteKinematics
from hm_ddp.examples import systems as S


def solve(name):
    model, p, xs, us, options = S.SYSTEMS[name]()
    dyn = MujocoCPU(model)
    record, cost = [], p.cost

    def logged(xs, us, dyn):
        J = cost(xs, us, dyn)
        if np.ndim(J) == 0:  # one trajectory, not the batch of a line search
            viol = max(0.0, float(p.path(xs[:-1], us).max()))
            term = float(np.abs(p.terminal(xs[-1], dyn)).max(initial=0.0))
            record.append((float(J), viol, term))
        return J

    p.cost = logged
    t0 = time.perf_counter()
    r = HMDDP(dyn, p, options).solve(xs, us)
    seconds = time.perf_counter() - t0
    # The cost is also evaluated for single trajectories at the start and when the phases are
    # merged, so each step is matched to its record by its cost, which the history keeps
    h, rows, i = r.history, [], 0
    for e in h:
        while record[i][0] != e["cost"]:
            i += 1
        rows.append((e["cost"], record[i][1], record[i][2], e["gap"], e["tau"]))
        i += 1
    steps = np.array(rows)
    closed = S.replay(model, p.x0, r.us, r.xs, r.K, dyn.space)
    print(f"{name}: {r.status} cost={r.cost:.4f} iterations={len(h)} time={seconds:.1f}s", flush=True)
    out = {f"{name}/steps": steps, f"{name}/xs": closed, f"{name}/us": r.us,
           f"{name}/info": np.array([r.cost, len(h), seconds, model.opt.timestep])}
    out.update({f"{name}/{k}": v for k, v in quantities(name, model, closed, r.us).items()})
    return out


def quantities(name, model, xs, us):
    """Constrained quantities along the replayed motion, in physical units."""
    if name == "acrobot":
        return {"torque": us[:, 0], "limit": np.array([15.0])}
    if name == "cart_double_pendulum":
        return {"force": us[:, 0], "cart": xs[:, 0], "limit": np.array([30.0, 0.8])}
    if name == "quadrotor3d":
        pillar = np.linalg.norm(xs[:, None, :2] - S.PILLARS[:, :2], axis=-1) - S.PILLARS[:, 2]
        ball = np.linalg.norm(xs[:, None, :3] - S.BALLS[:, :3], axis=-1) - S.BALLS[:, 3]
        return {"clearance": np.c_[pillar, ball].min(1), "thrust": us}  # to the obstacles with their margins
    if name == "ur5e":
        links = SiteKinematics(model, [f"forearm{i}" for i in range(5)] + ["wrist2", "wrist3", "attachment_site"])
        ball = np.linalg.norm(links.pos(xs) - S.BALL, axis=-1).min(1) - (S.BALL_R + 0.07)
        return {"torque": np.abs(us).max(1) / S.UR5E_TORQUE.max(),
                "torque_rel": (np.abs(us) / S.UR5E_TORQUE).max(1),
                "speed_rel": np.abs(xs[:, 6:12]).max(1) / S.UR5E_SPEED, "ball": ball}
    if name == "mobile_manipulator":
        cup = SiteKinematics(model, ["cup_bottom", "cup_top"]).pos(xs)
        axis = cup[:, 1] - cup[:, 0]
        tilt = np.degrees(np.arccos(np.clip(axis[:, 2] / np.linalg.norm(axis, axis=1), -1, 1)))
        base = np.linalg.norm(xs[:, None, :2] - np.r_[S.POSTS, S.TABLES], axis=-1)
        base = (base - np.r_[[S.POST_R + S.BASE_R] * 2, S.TABLE_R + S.BASE_R]).min(1)
        return {"tilt": tilt, "base": base, "limit": np.array([np.degrees(S.CUP_TILT)])}
    if name in ("quadruped", "quadruped_trot"):
        return {"torque_rel": np.abs(us).max(1) / S.LEG_TORQUE}
    return {}


if __name__ == "__main__":
    names = sys.argv[2:] or list(S.SYSTEMS)
    data = {}
    for n in names:
        data.update(solve(n))
    np.savez_compressed(sys.argv[1], **data)
