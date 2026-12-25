"""Plots of the MPC examples for the paper, from the file of mpc_data.py.

    cd hm_ddp/tools/paper && uv run --project ../.. python plot_mpc.py mpc.npz OUTDIR [SNAPDIR]

Writes OUTDIR/mpc_anymal.pdf and OUTDIR/mpc_g1.pdf, one IEEE column wide. With SNAPDIR, the
folder of the Blender renders anymal_push.png and g1_push.png (tools/blender, scenes anymal_push
and g1_push), each figure also shows its render as panel (a), cropped to the robots.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec

from style import COLORS, INK, LIMIT, MUTED, column, label

RUNS = (("0", "no push"), ("40", "40 N s push"))


def pushes(d, run):
    """Push times [s] and sideways directions of a run."""
    dt, first, size = d[f"{run}/info"]
    if not size:
        return []
    return [(first, 1)] if run.startswith("anymal") else [(1.6, 1), (3.4, -1)]


def mark(ax, d, run):
    for t, _ in pushes(d, run):
        ax.axvline(t, color=MUTED, lw=0.6, ls=":")


def snapshot(path, white=246, margin=6, right=1.0):
    """A render as an RGB array, cropped to where it is not nearly white (soft shadow tails go) and
    to the given fraction of its width (to drop a long shadow)."""
    from PIL import Image

    im = np.asarray(Image.open(path).convert("RGB"))
    im = im[:, :int(round(right * im.shape[1]))]
    ys, xs = np.nonzero(im.min(-1) < white)
    h, w = im.shape[:2]
    return im[max(ys.min() - margin, 0):min(ys.max() + margin, h), max(xs.min() - margin, 0):min(xs.max() + margin, w)]


def picture(ax, im, text):
    ax.imshow(im, interpolation="none")
    ax.set_axis_off()
    label(ax, text)


def anymal(d, out, snaps=None):
    if snaps is None:
        fig, axes = plt.subplots(2, 2, figsize=column(2.3), sharex=True)
        names = "abcd"
    else:
        im = snapshot(snaps / "anymal_push.png")
        fig = plt.figure(figsize=column(3.75))
        gs = GridSpec(3, 2, figure=fig, height_ratios=(1.45, 1, 1))
        picture(fig.add_subplot(gs[0, :]), im, "(a) With the push, at 0.4, 1.2 and 2.4 s")
        axes = np.array([[fig.add_subplot(gs[r, c]) for c in range(2)] for r in (1, 2)])
        for ax in axes[0]:
            ax.sharex(axes[1, 0])
            ax.tick_params(labelbottom=False)
        axes[1, 1].sharex(axes[1, 0])
        names = "bcde"
    nq = 19
    for (key, text), c in zip(RUNS, COLORS):
        run = f"anymal{key}"
        xs, us, dt = d[f"{run}/xs"], d[f"{run}/us"], d[f"{run}/info"][0]
        t = np.arange(len(xs)) * dt
        axes[0, 0].plot(t, xs[:, 1], color=c, lw=1.0, label=text)
        axes[0, 1].plot(t, xs[:, nq + 1], color=c, lw=1.0)
        axes[1, 0].plot(t, xs[:, 0], color=c, lw=1.0)
        axes[1, 1].plot(t[1:], np.abs(us).max(1) / 80.0, color=c, lw=0.8)
    ref = d["anymal0/ref"]
    axes[1, 0].plot(np.arange(len(ref)) * d["anymal0/info"][0], ref[:, 0], color=INK, lw=0.7, ls="--", label="reference")
    axes[1, 1].axhline(1, **LIMIT)
    for ax in axes.flat:
        mark(ax, d, "anymal40")
    for ax, n, (text, unit) in zip(axes.flat, names, [("Trunk, sideways", "m"), ("Trunk, sideways speed", "m/s"),
                                                      ("Trunk, forward", "m"), ("Largest torque", "of the limit")]):
        label(ax, f"({n}) {text}")
        ax.set_ylabel(unit)
    axes[1, 0].legend(frameon=False, loc="lower right", handlelength=1.8)
    for ax in axes[1]:
        ax.set_xlabel("Time [s]")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", ncol=2, frameon=False,
               bbox_to_anchor=(0.5, 1.02), handlelength=1.8)
    fig.tight_layout(rect=(0, 0, 1, 0.92 if snaps is None else 0.955), h_pad=0.6, w_pad=0.8)
    fig.savefig(out / "mpc_anymal.pdf")


def footholds(feet, low=0.012, still=0.004):
    """Mean positions of the stretches where a foot stays down."""
    spots = []
    for f in range(feet.shape[1]):
        p = feet[:, f]
        down = (p[:, 2] < p[:, 2].min() + low) & (np.r_[0, np.linalg.norm(np.diff(p[:, :2], axis=0), axis=1)] < still)
        edges = np.flatnonzero(np.diff(np.r_[0, down.astype(int), 0]))
        for a, b in zip(edges[::2], edges[1::2]):
            if b - a >= 5:
                spots.append(p[a:b, :2].mean(0))
    return np.array(spots)


def g1(d, out, snaps=None):
    if snaps is None:
        fig, (top, side) = plt.subplots(2, 1, figsize=column(2.5), gridspec_kw=dict(height_ratios=(1.25, 1)))
        names = "ab"
    else:
        # the render beside the view from above, the speed under both: half the height of a stack
        im = snapshot(snaps / "g1_push.png", right=0.8)  # the shadows fall to the right, past the arrow
        fig = plt.figure(figsize=column(2.7))
        gs = GridSpec(2, 2, figure=fig, height_ratios=(1.8, 1), width_ratios=(1, 1.6))
        picture(fig.add_subplot(gs[0, 0]), im, "(a) From the front")
        top, side = fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])
        names = "bc"
    for (key, text), c in zip(RUNS, COLORS):
        run = f"g1{key}"
        xs, dt = d[f"{run}/xs"], d[f"{run}/info"][0]
        spots = footholds(d[f"{run}/feet"])
        top.plot(spots[:, 0], spots[:, 1], "s", ms=3.2, mfc="white" if key == "0" else c, mec=c, mew=0.8, ls="none")
        top.plot(xs[:, 0], xs[:, 1], color=c, lw=1.0, label=text)
        t = np.arange(len(xs)) * dt
        side.plot(t, xs[:, 36 + 1], color=c, lw=1.0)
    xs = d["g140/xs"]
    for t, sign in pushes(d, "g140"):
        k = int(round(t / d["g140/info"][0]))
        if k < len(xs):
            top.annotate("", xy=(xs[k, 0], xs[k, 1]), xytext=(xs[k, 0] - 0.0, xs[k, 1] - sign * 0.3),
                         arrowprops=dict(arrowstyle="-|>", color=COLORS[7], lw=1.2, mutation_scale=8,
                                         shrinkA=0, shrinkB=1))
            top.text(xs[k, 0] + 0.04, xs[k, 1] - sign * 0.2, f"{t:g} s", color=COLORS[7], fontsize=6)
    mark(side, d, "g140")
    top.set_aspect("equal")
    top.set_ylim(-0.5, 0.75) if snaps is None else top.set_ylim(-0.36, 0.8)
    top.set_xlabel("x [m]")
    top.set_ylabel("y [m]")
    label(top, f"({names[0]}) Pelvis and footholds, from above" if snaps else "(a) Pelvis and footholds (squares), from above")
    side.set_xlabel("Time [s]")
    side.set_ylabel("m/s")
    label(side, f"({names[1]}) Pelvis, sideways speed")
    fig.legend(*top.get_legend_handles_labels(), loc="upper center", ncol=2, frameon=False,
               bbox_to_anchor=(0.5, 1.02), handlelength=1.8)
    fig.tight_layout(rect=(0, 0, 1, 0.93 if snaps is None else 0.94), h_pad=0.6, w_pad=0.6)
    fig.savefig(out / "mpc_g1.pdf")


if __name__ == "__main__":
    data, out = np.load(sys.argv[1]), Path(sys.argv[2])
    snaps = Path(sys.argv[3]) if len(sys.argv) > 3 else None
    out.mkdir(parents=True, exist_ok=True)
    anymal(data, out, snaps)
    g1(data, out, snaps)
