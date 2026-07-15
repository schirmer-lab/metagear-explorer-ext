#!/usr/bin/env python3
"""narG Figure 2 — sequence search -> domain pivot (cross-cohort association).

Modern editorial redesign: Arial, despined axes with subtle y-gridlines, a clean
accessible Tableau-10 palette (Healthy/IBD/CRC = blue/red/purple semantics kept),
per-panel titles, minimal chrome, no patterns.

  A) Search configuration (BLAST thresholds + NarG Pfam architecture + outcome).
  B) Detection prevalence by cohort group: narG gene vs NarG domains.
  C) Cohort-effect direction (enriched / neutral / depleted), by search & disease.
  D) E. coli share: narG gene (~99%) vs NarG domains (diluted).
  E) Taxa beyond E. coli recovered by the domain search; Veillonella in IBD.

PNG only, 600 dpi.
"""
from __future__ import annotations
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # scripts/
from case_paths import data_dir, out_figures  # noqa: E402

J = data_dir("narG")          # tracked reference API responses (read)
FIG = out_figures()           # output/figures (git-ignored)
GROUPS = ["Healthy", "IBD", "CRC"]
# Website palette (vivid) — Healthy=blue / IBD=red / CRC=purple
GC = {"Healthy": "#2166ac", "IBD": "#d73027", "CRC": "#762a83"}
DIR = {"enriched": "#d73027", "neutral": "#cccccc", "depleted": "#2166ac"}
GENE, DOMS = "$\\it{narG}$ gene", "NarG domains"
INK, MUT, FAINT = "#222222", "#5b5b5b", "#ececec"
TAXA_E = ["Klebsiella spp.", "Veillonella spp.", "Other", "Unclassified"]
TAXA_LBL = {"Klebsiella spp.": "$\\it{Klebsiella}$", "Veillonella spp.": "$\\it{Veillonella}$",
            "Other": "Other", "Unclassified": "Unclassified"}


def load(n): return json.loads((J / n).read_text())

def prevalence(d):
    p = d["evidence_summary"]["prevalencePct"]; return {"Healthy": p["healthy"], "IBD": p["ibd"], "CRC": p["crc"]}

def ecoli_share(d):
    s = d["evidence_summary"]["taxonomyShift"]["ecoliSharePct"]
    return {"Healthy": float(s.get("global", 0)), "IBD": float(s.get("ibd", 0)), "CRC": float(s.get("crc", 0))}

def composition(d, g):
    key = {"Healthy": "topLeavesGlobal", "IBD": "topLeavesIbd", "CRC": "topLeavesCrc"}[g]
    out = {"E. coli": 0.0, "Klebsiella spp.": 0.0, "Veillonella spp.": 0.0, "Unclassified": 0.0}
    for lf in d["evidence_summary"]["taxonomyShift"].get(key, []):
        nm, p = lf["name"], float(lf["pct"])
        if "Escherichia" in nm or nm == "E. coli": out["E. coli"] += p
        elif nm.startswith("Klebsiella"): out["Klebsiella spp."] += p
        elif nm.startswith("Veillonella"): out["Veillonella spp."] += p
        elif nm.lower() == "ungrouped": out["Unclassified"] += p
    out["Other"] = max(0.0, 100 - sum(out.values())); return out

def direction_counts(d, dis):
    # Count per-comparison directions directly from the per-comparison points (the same data
    # and p <= 0.05 classification used by Figure 3B and Supplementary Table 3), so the bar is
    # comparison-level throughout and enriched/neutral/depleted sum to the number of testable
    # sub-group comparisons. The platform Overview panel instead derives neutral from nCohorts
    # (nNeutral = max(nCohorts - nPositive - nNegative, 0)); because nPositive counts CD/UC
    # sub-group comparisons it can exceed nCohorts, which dropped the one neutral IBD
    # comparison (IjazUZ CD) from view.
    SIG = 1.30  # -log10(0.05)
    sp = d["details"][dis.upper()]["scatter_plot_data"]
    enr = sum(1 for p in sp if p["log10_pval"] >= SIG and p["mean_FC"] > 0)
    dep = sum(1 for p in sp if p["log10_pval"] >= SIG and p["mean_FC"] < 0)
    return enr, len(sp) - enr - dep, dep


def set_theme():
    base = "/usr/share/fonts/truetype/msttcorefonts/"
    for f in ("Arial.ttf", "Arial_Bold.ttf", "Arial_Italic.ttf"):
        try: fm.fontManager.addfont(base + f)
        except Exception: pass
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
        "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
        "mathtext.cal": "Arial", "mathtext.sf": "Arial", "mathtext.tt": "Arial",
    })


def head(ax, letter, title):
    ax.set_title(title, loc="left")
    ax.annotate(letter, xy=(0, 1), xycoords="axes fraction", xytext=(-26, 10), textcoords="offset points",
                fontsize=12, fontweight="bold", color=INK, ha="right", va="bottom", annotation_clip=False)


def panel_a(ax, bl):
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    ax.annotate("A", xy=(0, 1), xycoords="axes fraction", xytext=(-10, 10), textcoords="offset points",
                fontsize=12, fontweight="bold", color=INK, ha="right", va="bottom", annotation_clip=False)
    ax.text(0.0, 1.0, "Search configuration", ha="left", va="bottom", fontsize=9, fontweight="bold")
    def rule(y): ax.plot([0.0, 1.0], [y, y], color=FAINT, lw=0.9, transform=ax.transAxes, clip_on=False)
    f = bl["search"]["filters"]
    ax.text(0.0, 0.90, "BLAST THRESHOLDS", fontsize=6.6, fontweight="bold", color=MUT)
    rows = [("Identity", f"≥ {float(f['identityPercent']):.0f}%"), ("Coverage", f"≥ {float(f['coverage']):.0f}%"),
            ("E-value", f"≤ {f['eValue']}"), ("Bit score", f"≥ {float(f['bitscore']):.0f}")]
    y = 0.80
    for name, val in rows:
        ax.text(0.04, y, name, fontsize=7.5, color=INK); ax.text(0.60, y, val, fontsize=7.5, color=INK); y -= 0.075
    rule(0.50)
    ax.text(0.0, 0.43, "NarG PFAM ARCHITECTURE", fontsize=6.6, fontweight="bold", color=MUT)
    for i, dnm in enumerate(["PF14710", "PF00384", "PF01568"]):
        x = 0.02 + i * 0.255
        ax.add_patch(FancyBboxPatch((x, 0.29), 0.235, 0.085, boxstyle="round,pad=0.004,rounding_size=0.02",
                                    fc="#eef2f7", ec="#a9bdd4", lw=0.9, mutation_aspect=0.5))
        ax.text(x + 0.117, 0.332, dnm, ha="center", va="center", fontsize=6.0, color="#33506e")
    rule(0.20)
    ax.text(0.0, 0.115, r"Sequence (BLASTn)  $\rightarrow$  1 gene family ($\it{E.\ coli}$)", fontsize=7, color=INK)
    ax.text(0.0, 0.02, r"Domain pivot  $\rightarrow$  160 gene families", fontsize=7, color=INK, fontweight="bold")


def vlabel(v):  # uniform 2 decimals; a clean 100 prints as "100" (avoids false-precision 100.00)
    r = round(v, 2)
    return "100" if r == 100 else f"{r:.2f}"


def _grouped(ax, cats, series_vals, lblsize=6.2, ymax=None):
    x = np.arange(len(cats)); w = 0.26
    for i, g in enumerate(GROUPS):
        vals = series_vals[g]
        bars = ax.bar(x + (i - 1) * w, vals, w, color=GC[g], edgecolor="none", label=g, zorder=3)
        for b, v in zip(bars, vals):
            if v is not None and (v >= 0.8):
                ax.text(b.get_x() + b.get_width() / 2, v + (ymax or 1) * 0.012, vlabel(v),
                        ha="center", va="bottom", fontsize=lblsize, color=MUT)
    ax.set_xticks(x)


def panel_b(ax, bl, dm):
    head(ax, "B", "Detection prevalence (%)")
    sv = {g: [prevalence(bl)[g], prevalence(dm)[g]] for g in GROUPS}
    _grouped(ax, [GENE, DOMS], sv, ymax=70)
    ax.set_xticklabels([f"{GENE}\n(Sequence search)", f"{DOMS}\n(Domain search)"], fontsize=7)
    ax.set_ylim(0, 70)
    ax.set_ylabel("Detection prevalence (%)")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.0))
    for s in ("left",): ax.spines[s].set_visible(True)


def panel_c(ax, bl, dm):
    head(ax, "C", "Cohort-effect direction (n)")
    searches = [(GENE, bl), (DOMS, dm)]
    xs, data, dlabels, centers = [], [], [], []
    pos = 0.0
    for sname, d in searches:
        start = pos
        for dis in ("ibd", "crc"):
            xs.append(pos); data.append(direction_counts(d, dis)); dlabels.append(dis.upper()); pos += 1
        centers.append((start + pos - 1) / 2); pos += 0.7
    enr = [c[0] for c in data]; neu = [c[1] for c in data]; dep = [c[2] for c in data]
    ax.bar(xs, enr, 0.78, color=DIR["enriched"], label="enriched", edgecolor="white", linewidth=0.8, zorder=3)
    ax.bar(xs, neu, 0.78, bottom=enr, color=DIR["neutral"], label="neutral", edgecolor="white", linewidth=0.8, zorder=3)
    ax.bar(xs, dep, 0.78, bottom=[e + n for e, n in zip(enr, neu)], color=DIR["depleted"], label="depleted",
           edgecolor="white", linewidth=0.8, zorder=3)
    for x, (e, n, dp) in zip(xs, data):
        if e: ax.text(x, e / 2, str(e), ha="center", va="center", fontsize=6, color="white")
        if n: ax.text(x, e + n / 2, str(n), ha="center", va="center", fontsize=6, color="#444")
        if dp: ax.text(x, e + n + dp / 2, str(dp), ha="center", va="center", fontsize=6, color="white")
    ax.set_xticks(xs); ax.set_xticklabels(dlabels, fontsize=6.8)
    for c, (sname, _) in zip(centers, searches):
        ax.annotate(sname, xy=(c, 0), xycoords=ax.get_xaxis_transform(), xytext=(0, -13),
                    textcoords="offset points", ha="center", va="top", fontsize=7, annotation_clip=False)
    ax.set_ylim(0, 12)
    ax.set_ylabel("Number of comparisons")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=3)


def panel_d(ax, bl, dm):
    head(ax, "D", "$\\it{E.\\ coli}$ share (%)")
    sv = {g: [ecoli_share(bl)[g], ecoli_share(dm)[g]] for g in GROUPS}
    _grouped(ax, [GENE, DOMS], sv, ymax=100)
    ax.set_xticklabels([GENE, DOMS], fontsize=7.5)
    ax.set_ylim(0, 112)
    ax.set_ylabel(r"$\it{E.\ coli}$ share (%)")
    ax.legend(loc="upper right")


def panel_e(ax, dm):
    head(ax, "E", r"Taxa beyond $\it{E.\ coli}$  (domain search, %)")
    comp = {g: composition(dm, g) for g in GROUPS}
    _grouped(ax, TAXA_E, {g: [comp[g][t] for t in TAXA_E] for g in GROUPS}, ymax=24)
    ax.set_xticklabels([TAXA_LBL[t] for t in TAXA_E], fontsize=7.5)
    ax.set_ylim(0, 24)
    ax.set_ylabel("Taxonomic share (%)")
    ax.legend(loc="upper left", ncol=3)


def main():
    set_theme(); FIG.mkdir(parents=True, exist_ok=True)
    bl, dm = load("narG_blastn.json"), load("narG_domain.json")
    fig = plt.figure(figsize=(9.6, 6.4))
    outer = fig.add_gridspec(2, 1, hspace=0.45)
    top = outer[0].subgridspec(1, 3, wspace=0.40)
    bot = outer[1].subgridspec(1, 2, width_ratios=[2, 3], wspace=0.24)
    panel_a(fig.add_subplot(top[0]), bl)
    panel_b(fig.add_subplot(top[1]), bl, dm)
    panel_c(fig.add_subplot(top[2]), bl, dm)
    panel_d(fig.add_subplot(bot[0]), bl, dm)
    panel_e(fig.add_subplot(bot[1]), dm)
    out = FIG / "narG_search_and_pivot.png"
    fig.savefig(str(out), dpi=600); print(f"[*] saved {out}"); plt.close(fig)


if __name__ == "__main__":
    main()
