"""Shared modern theme for MetaGEAR manuscript figures (matches the final Figure 2).

Editorial style: Arial, despined axes with subtle y-gridlines, vivid web palette
(Healthy=blue / IBD=red / CRC=purple), per-panel bold titles + letters, frameless
legends, no patterns.
"""
from __future__ import annotations
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm

GROUPS = ["Healthy", "IBD", "CRC"]
GC = {"Healthy": "#2166ac", "IBD": "#d73027", "CRC": "#762a83"}          # disease groups
DIR = {"enriched": "#d73027", "neutral": "#cccccc", "depleted": "#2166ac"}  # effect direction
INK, MUT, FAINT = "#222222", "#5b5b5b", "#ececec"


def set_theme():
    base = "/usr/share/fonts/truetype/msttcorefonts/"
    for f in ("Arial.ttf", "Arial_Bold.ttf", "Arial_Italic.ttf"):
        try:
            fm.fontManager.addfont(base + f)
        except Exception:
            pass
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 8.5, "text.color": INK,
        "axes.edgecolor": "#c9c9c9", "axes.linewidth": 0.8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlesize": 9, "axes.titleweight": "bold", "axes.titlecolor": INK,
        "axes.titlelocation": "left", "axes.titlepad": 7,
        "axes.labelsize": 8, "axes.labelcolor": MUT,
        "xtick.color": MUT, "ytick.color": MUT, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
        "xtick.major.size": 0, "ytick.major.size": 0, "xtick.major.pad": 3, "ytick.major.pad": 2,
        "axes.grid": True, "axes.grid.axis": "y", "grid.color": FAINT, "grid.linewidth": 0.9, "axes.axisbelow": True,
        "legend.frameon": False, "legend.fontsize": 7, "legend.handlelength": 1.1, "legend.handletextpad": 0.5,
        "legend.columnspacing": 1.0, "figure.facecolor": "white", "savefig.facecolor": "white",
        "savefig.dpi": 600, "savefig.bbox": "tight",
        "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold", "mathtext.cal": "Arial", "mathtext.sf": "Arial", "mathtext.tt": "Arial",
    })


def head(ax, letter, title):
    """Bold panel letter (top-left margin) + left-aligned title."""
    ax.set_title(title, loc="left")
    ax.annotate(letter, xy=(0, 1), xycoords="axes fraction", xytext=(-26, 10), textcoords="offset points",
                fontsize=12, fontweight="bold", color=INK, ha="right", va="bottom", annotation_clip=False)
