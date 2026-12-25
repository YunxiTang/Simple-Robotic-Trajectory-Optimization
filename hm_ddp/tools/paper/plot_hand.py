"""Plot of the in-hand example for the paper, from the file of hand_data.py.

    cd hm_ddp/tools/paper && uv run --project ../.. python plot_hand.py hand.npz OUTDIR
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from style import COLORS, LIMIT, column, label

TARGETS = {"left": "left", "right": "right", "forward": "forward", "back": "back", "roll": "roll"}
HANDOVER, REACHED = (10.0, 15.0), (5.0, 10.0)  # degrees and mm, as in examples/inhand.py


def main(d, out):
    fig, axes = plt.subplots(1, 2, figsize=column(1.55))
    for i, (key, unit, tag) in enumerate((("angle", "deg", "(a) Rotation error"), ("mm", "mm", "(b) Position error"))):
        ax = axes[i]
        for (name, text), c in zip(TARGETS.items(), COLORS):
            v, info = d[f"{name}/{key}"], d[f"{name}/info"]
            t = np.arange(len(v)) * info[4]
            ax.plot(t, v, color=c, lw=1.0, label=text)
            if info[1] >= 0:  # where HM-iLQR takes over the placement
                k = int(info[1])
                ax.plot(t[k], v[k], "o", ms=3, mfc=c, mec="white", mew=0.6)
        ax.axhline(HANDOVER[i], **LIMIT)
        ax.axhline(REACHED[i], color=LIMIT["color"], lw=0.7, ls=":")
        if i == 0:
            ax.set_yscale("log")
        ax.set_ylabel(unit)
        ax.set_xlabel("Time [s]")
        label(ax, tag)
    axes[0].set_yticks([1, 5, 10, 30, 90], ["1", "5", "10", "30", "90"])
    axes[1].set_yticks([0, 10, 20, 30])
    axes[1].set_ylim(0, 32)
    for ax in axes:
        ax.minorticks_off()
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=5, frameon=False,
               bbox_to_anchor=(0.5, 1.02), handlelength=1.4, columnspacing=1.0)
    fig.tight_layout(rect=(0, 0, 1, 0.88), w_pad=0.8)
    fig.savefig(out / "hand_errors.pdf")


if __name__ == "__main__":
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    main(np.load(sys.argv[1]), out)
