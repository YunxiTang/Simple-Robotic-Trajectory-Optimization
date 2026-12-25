"""Plot of the retargeting example for the paper, from the file of retarget_data.py.

    cd hm_ddp/tools/paper && uv run --project ../.. python plot_retarget.py retarget.npz OUTDIR
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mujoco
import numpy as np

from hm_ddp.examples.humanoid import g1
from style import COLORS, INK, column, label

CLIPS = {"squat": "Squat", "reach_down": "Reach down", "twist": "Twist", "golf": "Golf swing",
         "scoop": "Scoop and lift", "wash": "Window washing", "lambada": "Lambada", "charleston": "Charleston"}


def main(d, out, example="golf"):
    fig, axes = plt.subplots(2, 1, figsize=column(2.6))
    ax = axes[0]
    for (clip, text), c in zip(CLIPS.items(), COLORS):
        e, dt = d[f"{clip}/done_err"], d[f"{clip}/info"][0]
        ax.plot(np.arange(len(e)) * dt, e, color=c, lw=0.9, label=text)
    ax.set_ylabel("deg")
    ax.set_xlabel("Time [s]")
    label(ax, "(a) Joint error of the robot to the fitted motion (RMS over joints)")
    fig.legend(*ax.get_legend_handles_labels(), frameon=False, ncol=4, loc="upper center",
               bbox_to_anchor=(0.5, 1.02), handlelength=1.4, columnspacing=0.9)

    ax = axes[1]
    fit, plan, done = (d[f"{example}/q_{k}"] for k in ("fit", "plan", "done"))
    j = int(np.argmax(np.ptp(fit, axis=0)))  # the joint that moves most
    model = g1()
    name = mujoco.mj_id2name(model, mujoco.mjtObj.mjOBJ_JOINT, j + 1).replace("_joint", "").replace("_", " ")
    dt = d[f"{example}/info"][0]
    for q, text, style in ((fit, "fitted to the person", dict(color=INK, lw=0.8, ls="--")),
                           (plan, "plan", dict(color=COLORS[0], lw=1.0)),
                           (done, "robot", dict(color=COLORS[1], lw=1.0))):
        ax.plot(np.arange(len(q)) * dt, np.degrees(q[:, j]), label=text, **style)
    ax.set_ylabel("deg")
    ax.set_xlabel("Time [s]")
    label(ax, f"(b) {CLIPS[example]}, {name}")
    ax.legend(frameon=False, loc="best", handlelength=1.8)
    fig.tight_layout(rect=(0, 0, 1, 0.9), h_pad=0.6)
    fig.savefig(out / "retarget.pdf")


if __name__ == "__main__":
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    main(np.load(sys.argv[1]), out)
