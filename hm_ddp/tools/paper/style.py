"""Shared look of the paper's plots: IEEE column width, Times-like text, fixed colours."""

import matplotlib.pyplot as plt

COLUMN = 3.45  # inches, one column of the IEEE conference template
# Categorical colours in a fixed order, checked for colour-vision deficiency on white
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
INK, MUTED = "#191919", "#666666"
LIMIT = dict(color=MUTED, lw=0.7, ls=(0, (3, 2)))  # limits and tolerances
TOL = {"b": 1e-6, "c": 1e-6, "d": 1e-8}  # the solver's tolerances on violation, terminal error, defect

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman", "Times", "STIXGeneral"],
    "mathtext.fontset": "stix", "font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
    "text.color": INK, "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.minor.width": 0.4, "ytick.minor.width": 0.4, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.4,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.01, "pdf.fonttype": 42,
})


def column(height):
    return (COLUMN, height)


def label(ax, text):
    """A panel title at the top left, in the text colour."""
    ax.set_title(text, loc="left", pad=2)
