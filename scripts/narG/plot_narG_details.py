#!/usr/bin/env python3
"""narG Figure 3 — disease details & pangenome exploration (matches Figure 2 theme).

  A) Disease sub-group detection prevalence, grouped by cohort type:
     IBD cohorts {Control, CD, UC} and CRC cohorts {Control, CRC}.
  B) Cross-cohort association: per-comparison fold change vs significance,
     IBD (circles) + CRC (squares); coloured enriched / neutral / depleted
     (significant = p <= 0.05).
  C) Matched gene families: the 160 NarG gene families, Healthy vs IBD prevalence.
  D) Representative E. coli NarG MSP (MG-MSP-60629035): disease prevalence +
     open pangenome / IBD enrichment.

PNG only, 600 dpi.
"""
from __future__ import annotations
import json, sys
from pathlib import Path
from collections import Counter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # scripts/
from figtheme import set_theme, head, GC, DIR, INK, MUT, FAINT  # noqa: E402
from case_paths import data_dir, out_figures  # noqa: E402

J = data_dir("narG")          # tracked reference API responses (read)
FIG = out_figures()           # output/figures (git-ignored)
MSP_ACC = "MG-MSP-60629035"
SIG = 1.30  # -log10(p); p = 0.05


def load(n): return json.loads((J / n).read_text())

def classify(p):
    if p["log10_pval"] >= SIG:
        return "enriched" if p["mean_FC"] > 0 else "depleted"
    return "neutral"


def vlabel(v):  # uniform 2 decimals; a clean 100 prints as "100" (avoids false-precision 100.00)
    r = round(v, 2)
    return "100" if r == 100 else f"{r:.2f}"


def panel_a(ax, dm):
    head(ax, "A", "Detection prevalence by disease sub-group")
    ibd = {r["disease"]: r["value"] for r in dm["details"]["IBD"]["prec_data"]}
    crc = {r["disease"]: r["value"] for r in dm["details"]["CRC"]["prec_data"]}
    CTRL = "#b0b0b0"
    bars = [(0.0, "Control", ibd["control"], CTRL), (1.0, "CD", ibd["CD"], "#d73027"),
            (2.0, "UC", ibd["UC"], "#fc8d59"),
            (3.5, "Control", crc["control"], CTRL), (4.5, "CRC", crc["CRC"], "#762a83")]
    for x, lab, v, c in bars:
        ax.bar(x, v, 0.82, color=c, edgecolor="none", zorder=3)
        ax.text(x, v + 0.8, vlabel(v), ha="center", va="bottom", fontsize=6.3, color=MUT)
    ax.set_xticks([b[0] for b in bars]); ax.set_xticklabels([b[1] for b in bars], fontsize=7)
    for cx, lab in [(1.0, "IBD cohorts"), (4.0, "CRC cohorts")]:
        ax.annotate(lab, xy=(cx, 0), xycoords=ax.get_xaxis_transform(), xytext=(0, -13),
                    textcoords="offset points", ha="center", va="top", fontsize=7.2, fontweight="bold")
    ax.set_ylim(0, 70); ax.set_xlim(-0.7, 5.2); ax.set_ylabel("Detection prevalence (%)")
    ax.axvline(2.75, color=FAINT, lw=1.0, zorder=0)


def panel_b(ax, dm):
    head(ax, "B", "Cohort-effect: fold change vs. significance")
    ax.axhline(SIG, color="#bbbbbb", lw=0.9, ls="--", zorder=1)
    ax.axvline(0, color="#e2e2e2", lw=0.9, zorder=0)
    pts = [("o", p) for p in dm["details"]["IBD"]["scatter_plot_data"]] + \
          [("s", p) for p in dm["details"]["CRC"]["scatter_plot_data"]]
    for mk, p in pts:
        cls = classify(p)
        ax.scatter(p["mean_FC"], p["log10_pval"], s=34, marker=mk, color=DIR[cls],
                   edgecolor="white", linewidth=0.5, zorder=3)
    ax.text(0.015, SIG + 0.15, "p = 0.05", transform=ax.get_yaxis_transform(), fontsize=6, color=MUT, va="bottom")
    ax.set_xlabel("mean fold change (log$_{10}$)"); ax.set_ylabel("$-$log$_{10}$($p$)")
    ax.set_ylim(0, 11.5)
    sig_h = [Line2D([0], [0], marker="o", linestyle="none", markerfacecolor=DIR[k], markeredgecolor="white",
                    markersize=6, label=k) for k in ("enriched", "neutral", "depleted")]
    grp_h = [Line2D([0], [0], marker=m, linestyle="none", markerfacecolor="#8a8a8a", markeredgecolor="white",
                    markersize=6, label=l) for m, l in (("o", "IBD"), ("s", "CRC"))]
    leg1 = ax.legend(handles=sig_h, loc="upper left", bbox_to_anchor=(0.0, 1.0), fontsize=6.3, handletextpad=0.4,
                     frameon=True, fancybox=False, facecolor="white", edgecolor="#c9c9c9", framealpha=0.95)
    leg1.get_frame().set_linewidth(0.6)
    ax.add_artist(leg1)
    leg2 = ax.legend(handles=grp_h, loc="upper left", bbox_to_anchor=(0.0, 0.63), fontsize=6.3, handletextpad=0.4,
                     frameon=True, fancybox=False, facecolor="white", edgecolor="#c9c9c9", framealpha=0.95)
    leg2.get_frame().set_linewidth(0.6)


def panel_c(ax, dm):
    head(ax, "C", "Matched gene families (160)")
    ents = dm["matches"]["mcgcEntries"]
    h = np.array([e["healthyMatchedPrevalencePct"] for e in ents])
    i = np.array([e["ibdMatchedPrevalencePct"] for e in ents])
    enr = i > h
    lim = max(h.max(), i.max()) * 1.6
    ax.plot([0, lim], [0, lim], ls="--", lw=0.9, color="#bbbbbb", zorder=1)
    ax.scatter(h[~enr], i[~enr], s=18, color=DIR["neutral"], edgecolor="white", linewidth=0.3, zorder=2)
    ax.scatter(h[enr], i[enr], s=20, color=DIR["enriched"], edgecolor="white", linewidth=0.3, zorder=3)
    ax.set_xscale("symlog", linthresh=0.3, linscale=0.4); ax.set_yscale("symlog", linthresh=0.3, linscale=0.4)
    ax.set_xlim(-0.04, lim); ax.set_ylim(-0.04, lim)
    ax.set_xticks([0, 0.3, 1, 3, 10]); ax.set_yticks([0, 0.3, 1, 3, 10])
    ax.set_xticklabels(["0", "0.3", "1", "3", "10"]); ax.set_yticklabels(["0", "0.3", "1", "3", "10"])
    ax.set_xlabel("Healthy prevalence (%)"); ax.set_ylabel("IBD prevalence (%)")
    ax.text(0.96, 0.05, f"{int(enr.sum())} of 160\nhigher in IBD", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=6.3, color=MUT)


def panel_d(ax):
    head(ax, "D", r"$\it{E.\ coli}$ NarG MSP (prevalence, %)")
    det = load(f"msp_{MSP_ACC}_detail.json"); pg = load(f"msp_{MSP_ACC}_pangenome.json")
    dp = {r["diseaseBucket"]: r for r in det["diseasePrevalence"]}
    groups = [g for g in ("Healthy", "IBD", "CRC") if g in dp]
    for k, g in enumerate(groups):
        ax.bar(k, dp[g]["prevalencePct"], 0.62, color=GC[g], edgecolor="none", zorder=3)
        ax.text(k, dp[g]["prevalencePct"] + 1.0, vlabel(dp[g]["prevalencePct"]), ha="center", va="bottom", fontsize=7, color=MUT)
    cat = Counter(n.get("geneCategory") for n in pg["nodes"])
    acc = cat.get("accessory", 0) + cat.get("shared_accessory", 0); tot = sum(cat.values())
    enr = det["enrichment"]["ibd"]; ibd_enr = 100.0 * enr["enriched"] / max(enr["total"], 1)
    ax.set_xticks(range(len(groups))); ax.set_xticklabels(groups, fontsize=7.5)
    ax.set_ylim(0, 70)
    ax.set_ylabel("Detection prevalence (%)")
    ax.text(0.5, 0.97, f"{MSP_ACC}\n{det['geneBreakdown']['total']:,} genes · {acc/tot*100:.0f}% accessory · {ibd_enr:.0f}% IBD-enriched",
            transform=ax.transAxes, ha="center", va="top", fontsize=5.9, color=MUT, linespacing=1.4)


def main():
    set_theme(); FIG.mkdir(parents=True, exist_ok=True)
    dm = load("narG_domain.json")
    fig, axes = plt.subplots(2, 2, figsize=(8.4, 6.8))
    fig.subplots_adjust(hspace=0.5, wspace=0.30, top=0.93, bottom=0.10)
    panel_a(axes[0, 0], dm); panel_b(axes[0, 1], dm); panel_c(axes[1, 0], dm); panel_d(axes[1, 1])
    out = FIG / "narG_details_and_pangenome.png"
    fig.savefig(str(out), dpi=600); print(f"[*] saved {out}"); plt.close(fig)


if __name__ == "__main__":
    main()
