"""Plots of the planning examples for the paper, from the file of plan_data.py.

    cd hm_ddp && uv run --extra dev python tools/paper/plot_plan.py plan.npz OUTDIR

Writes OUTDIR/plan_convergence.pdf and OUTDIR/plan_constraints.pdf, one IEEE column wide.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from style import COLORS, LIMIT, TOL, column, label

NAMES = {"acrobot": "Acrobot", "cart_double_pendulum": "Cart pendulum", "quadrotor3d": "Quadrotor",
         "ur5e": "UR5e", "mobile_manipulator": "TidyBot", "quadruped": "ANYmal stand-up",
         "quadruped_trot": "ANYmal trot"}  # in the order of Fig. 1, which also fixes the colours
FLOOR = 1e-10  # zero is drawn here on the log scales


def convergence(d, out):
    fig, axes = plt.subplots(2, 2, figsize=column(2.5), sharex=True)
    panels = [("Cost / final cost", lambda s: s[:, 0] / s[-1, 0]), ("Constraint violation", lambda s: s[:, 1]),
              ("Terminal error", lambda s: s[:, 2]), ("Largest defect", lambda s: s[:, 3])]
    for ax, (title, f), tag in zip(axes.flat, panels, "abcd"):
        for (name, text), c in zip(NAMES.items(), COLORS):
            s = d[f"{name}/steps"]
            ax.plot(np.arange(1, len(s) + 1), np.maximum(f(s), FLOOR), color=c, lw=1.0, label=text)
        ax.set_yscale("log")
        if tag != "a":
            ax.axhline(TOL[tag], **LIMIT)
            ax.set_ylim(FLOOR / 3, 30)
            ax.set_yticks([FLOOR, 1e-6, 1e-2, 1e2][:3], ["0", "$10^{-6}$", "$10^{-2}$"])
            ax.minorticks_off()
        label(ax, f"({tag}) {title}")
    for ax in axes[1]:
        ax.set_xlabel("Accepted step")
    axes[0, 0].set_ylim(0.8, 10)
    axes[0, 0].set_yticks([1, 2, 5, 10], ["1", "2", "5", "10"])
    axes[0, 0].minorticks_off()
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, 1.0), handlelength=1.4, columnspacing=1.0)
    fig.tight_layout(rect=(0, 0, 1, 0.86), h_pad=0.6, w_pad=0.8)
    fig.savefig(out / "plan_convergence.pdf")


def constraints(d, out):
    fig, axes = plt.subplots(2, 2, figsize=column(2.3))
    t = lambda name, n: np.arange(n) * d[f"{name}/info"][3]

    ax = axes[0, 0]
    u = d["quadrotor3d/thrust"]
    ax.plot(t("quadrotor3d", len(u)), u, color=COLORS[2], lw=0.7)
    for lim in (0.2, 6.0):
        ax.axhline(lim, **LIMIT)
    ax.set_ylabel("N")
    label(ax, "(a) Quadrotor, rotor thrusts")

    ax = axes[0, 1]
    c = d["quadrotor3d/clearance"]
    ax.plot(t("quadrotor3d", len(c)), c, color=COLORS[2], lw=1.0)
    ax.axhline(0, **LIMIT)
    ax.set_ylabel("m")
    label(ax, "(b) Quadrotor, obstacle clearance")

    ax = axes[1, 0]
    c = d["ur5e/ball"]
    ax.plot(t("ur5e", len(c)), c, color=COLORS[3], lw=1.0)
    ax.axhline(0, **LIMIT)
    ax.set_ylabel("m")
    label(ax, "(c) UR5e, arm clearance to the ball")

    ax = axes[1, 1]
    a, lim = d["mobile_manipulator/tilt"], d["mobile_manipulator/limit"][0]
    ax.plot(t("mobile_manipulator", len(a)), a, color=COLORS[4], lw=1.0)
    ax.axhline(lim, **LIMIT)
    ax.set_ylabel("deg")
    label(ax, "(d) TidyBot, cup tilt")
    for ax in axes[1]:
        ax.set_xlabel("Time [s]")
    fig.tight_layout(h_pad=0.6, w_pad=0.8)
    fig.savefig(out / "plan_constraints.pdf")


if __name__ == "__main__":
    data, out = np.load(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    convergence(data, out)
    constraints(data, out)
