#!/usr/bin/env python3
"""Colibactin case-study composite figure (manuscript Figure 4) — shared theme.

  A) Two-layer prevalence dynamic (broken y-axis): clbS / ClbS-like-1 / Combined
     (sequence) vs the PF08020 (DUF1706) domain family.
  B) DUF1706 taxonomic composition by cohort group (broken y-axis, RELATIVE
     shares): the unclassified commensal-associated majority recedes in IBD and
     E. coli enters. (Absolute loss is shown by A + D.)
  C) Sequence-search E. coli share: clbS (~94%) vs ClbS-like-1 (25->62% IBD).
  D) Dominant unclassified family MG-Gene-11365671 prevalence (the absolute loss).

Matches Figure 2/3 (figtheme). PNG only, 600 dpi.
"""
from __future__ import annotations
import csv, json, sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # scripts/
from figtheme import set_theme, head, GC, MUT, FAINT  # noqa: E402
from case_paths import data_dir, out_figures  # noqa: E402

DATA = data_dir("colibactin")     # tracked reference API responses (read, flat)
FIG = out_figures()               # output/figures (git-ignored)
GROUPS = ["Healthy", "IBD", "CRC"]
# taxon palette for panel B (accessible, distinct): E. coli=red(disease), commensal=green, other=amber, uncl=gray
TAXC = {"E. coli": "#d73027", "Commensal Lachnospiraceae": "#1b9e77", "Other": "#fdae61", "Unclassified": "#d9d9d9"}
TAXTC = {"E. coli": "white", "Commensal Lachnospiraceae": "white", "Other": "#333", "Unclassified": "#333"}
PA_KEYS = ["clbS-1", "clbS-like-1", "Combined_All", "PF08020"]
PA_LAB = {"clbS-1": "clbS", "clbS-like-1": "ClbS-like-1", "Combined_All": "Combined\n(all 5)", "PF08020": "PF08020\n(domain)"}


def load(p): return json.loads(Path(p).read_text())
def sf(v, d=0.0):
    try: return float(v)
    except (TypeError, ValueError): return d

def prevalence(d):
    p = d["evidence_summary"]["prevalencePct"]; return {"Healthy": sf(p.get("healthy")), "IBD": sf(p.get("ibd")), "CRC": sf(p.get("crc"))}
def ecoli_share(d):
    s = d["evidence_summary"]["taxonomyShift"]["ecoliSharePct"]; return {"Healthy": sf(s.get("global")), "IBD": sf(s.get("ibd")), "CRC": sf(s.get("crc"))}
def pf_comp(d, g):
    ts = d["evidence_summary"]["taxonomyShift"]
    key = {"Healthy": "topLeavesGlobal", "IBD": "topLeavesIbd", "CRC": "topLeavesCrc"}[g]
    u = e = la = 0.0
    for l in ts.get(key, []):
        nm, p = l.get("name", ""), sf(l.get("pct"))
        if nm.lower() == "ungrouped": u += p
        elif "Escherichia" in nm or "coli" in nm: e += p
        elif nm.startswith("Roseburia") or nm.startswith("Lachnospira"): la += p
    return {"E. coli": e, "Commensal Lachnospiraceae": la, "Other": max(0.0, 100 - u - e - la), "Unclassified": u}
def dominant(pf):
    t = max(pf["matches"]["mcgcEntries"], key=lambda e: sf(e.get("totalMatchedPrevalencePct")))
    return {"total": sf(t["totalMatchedPrevalencePct"]), "Healthy": sf(t["healthyMatchedPrevalencePct"]),
            "IBD": sf(t["ibdMatchedPrevalencePct"]), "CRC": sf(t["crcMatchedPrevalencePct"]), "cohorts": t["cohortCount"]}


def vlabel(v):  # uniform 2 decimals; a clean 100 prints as "100" (avoids false-precision 100.00)
    r = round(v, 2)
    return "100" if r == 100 else f"{r:.2f}"


def break_marks(at, ab):
    d = .012
    for x0, x1 in [(-d, d), (1 - d, 1 + d)]:
        at.plot((x0, x1), (-d * 2, d * 2), transform=at.transAxes, color="#777", lw=0.8, clip_on=False)
        ab.plot((x0, x1), (1 - d * 2, 1 + d * 2), transform=ab.transAxes, color="#777", lw=0.8, clip_on=False)


def panel_a(at, ab, dm):
    x = np.arange(len(PA_KEYS)); w = 0.26
    for i, g in enumerate(GROUPS):
        vals = [prevalence(dm[k])[g] for k in PA_KEYS]
        for ax in (at, ab):
            ax.bar(x + (i - 1) * w, vals, w, color=GC[g], edgecolor="none", label=g if ax is ab else None, zorder=3)
        for xi, v in zip(x + (i - 1) * w, vals):
            if v >= 78: at.text(xi, v + 0.5, vlabel(v), ha="center", va="bottom", fontsize=5.2, rotation=90, color=MUT)
            elif v > 0: ab.text(xi, v + 0.25, vlabel(v), ha="center", va="bottom", fontsize=5.2, rotation=90, color=MUT)
    at.set_ylim(78, 105); ab.set_ylim(0, 20); at.set_yticks([80, 90, 100]); ab.set_yticks([0, 5, 10, 15])
    at.set_xticks([]); ab.set_xticks(x); ab.set_xticklabels([PA_LAB[k] for k in PA_KEYS], fontsize=6.6)
    for ax in (at, ab):
        ax.axvline(2.5, color=FAINT, lw=1.0, zorder=0)
    at.spines["bottom"].set_visible(False); ab.spines["top"].set_visible(False)
    break_marks(at, ab)
    ab.set_ylabel("Detection prevalence (%)")
    ab.yaxis.set_label_coords(-0.17, 0.9)
    head(at, "A", "Detection prevalence (%)")
    ab.legend(loc="upper left", bbox_to_anchor=(0.0, 1.0), fontsize=6.5)


def panel_b(at, ab, dm):
    cats = ["E. coli", "Commensal Lachnospiraceae", "Other", "Unclassified"]
    x = np.arange(len(GROUPS))
    for ax in (at, ab):
        bottoms = np.zeros(len(GROUPS))
        for cat in cats:
            vals = np.array([pf_comp(dm["PF08020"], g)[cat] for g in GROUPS])
            lbl = (r"$\it{E.\ coli}$" if cat == "E. coli" else cat)
            ax.bar(x, vals, 0.62, bottom=bottoms, color=TAXC[cat], edgecolor="white", linewidth=0.7,
                   label=lbl if ax is ab else None, zorder=3)
            if ax is ab:  # label classified taxa in the lower axis
                for xi, (v, bo) in enumerate(zip(vals, bottoms)):
                    if cat != "Unclassified" and v >= 3 and (bo + v / 2) <= 30:
                        ax.text(xi, bo + v / 2, vlabel(v), ha="center", va="center", fontsize=5.6, color=TAXTC[cat])
            bottoms += vals
    # always label the (top) Unclassified segment in the upper axis, for every group
    for xi, g in enumerate(GROUPS):
        at.text(xi, 85, vlabel(pf_comp(dm['PF08020'], g)['Unclassified']), ha="center", va="center", fontsize=5.8, color="#333")
    at.set_ylim(62, 100); ab.set_ylim(0, 32); at.set_yticks([70, 90]); ab.set_yticks([0, 10, 20, 30])
    at.set_xticks([]); ab.set_xticks(x); ab.set_xticklabels(GROUPS)
    at.spines["bottom"].set_visible(False); ab.spines["top"].set_visible(False)
    break_marks(at, ab)
    ab.set_ylabel("Relative share (%)")
    ab.yaxis.set_label_coords(-0.16, 0.9)
    head(at, "B", "DUF1706 composition (relative %)")
    ab.legend(loc="upper center", bbox_to_anchor=(0.5, -0.30), ncol=2, fontsize=6.3, handlelength=1.3)


def panel_c(ax, dm):
    head(ax, "C", r"$\it{E.\ coli}$ share — sequence (%)")
    queries = [("clbS", "clbS-1"), ("ClbS-like-1", "clbS-like-1")]
    x = np.arange(len(queries)); w = 0.26
    for i, g in enumerate(GROUPS):
        vals = [ecoli_share(dm[k])[g] for _, k in queries]
        bars = ax.bar(x + (i - 1) * w, vals, w, color=GC[g], edgecolor="none", label=g, zorder=3)
        for b, v in zip(bars, vals):
            ax.text(b.get_x() + b.get_width() / 2, v + 1.5, vlabel(v), ha="center", va="bottom", fontsize=6, color=MUT)
    ax.set_xticks(x); ax.set_xticklabels([q for q, _ in queries], fontsize=7.5)
    ax.set_ylim(0, 112); ax.set_ylabel(r"$\it{E.\ coli}$ share (%)")
    ax.legend(loc="upper right", ncol=3, fontsize=6.5)


def panel_d(ax, dm):
    head(ax, "D", "MG-Gene-11365671 prevalence (%)")
    info = dominant(dm["PF08020"]); vals = [info[g] for g in GROUPS]
    for k, g in enumerate(GROUPS):
        ax.bar(k, vals[k], 0.62, color=GC[g], edgecolor="none", zorder=3)
        ax.text(k, vals[k] + 1.0, vlabel(vals[k]), ha="center", va="bottom", fontsize=7, color=MUT)
    ax.set_xticks(range(len(GROUPS))); ax.set_xticklabels(GROUPS, fontsize=7.5)
    ax.set_ylim(0, 80)
    ax.set_ylabel("Detection prevalence (%)")
    ax.text(0.5, 0.97, f"Dominant unclassified family\n{vlabel(info['total'])}% overall · {info['cohorts']}/24 cohorts · 100% ungrouped",
            transform=ax.transAxes, ha="center", va="top", fontsize=5.9, color=MUT, linespacing=1.4)


def export_csv(dm):
    with open(FIG / "figure4_panel_b.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["Group", "E_coli_%", "Commensal_Lachnospiraceae_%", "Other_%", "Unclassified_%"])
        for g in GROUPS:
            c = pf_comp(dm["PF08020"], g); w.writerow([g, f"{c['E. coli']:.1f}", f"{c['Commensal Lachnospiraceae']:.1f}", f"{c['Other']:.1f}", f"{c['Unclassified']:.1f}"])


def main():
    set_theme(); FIG.mkdir(parents=True, exist_ok=True)
    dm = {n: load(DATA / f"{n}.json") for n in ["clbS-1", "clbS-like-1", "Combined_All"]}
    dm["PF08020"] = load(DATA / "PF08020.json")
    export_csv(dm)
    fig = plt.figure(figsize=(8.4, 7.0))
    outer = fig.add_gridspec(2, 2, hspace=0.5, wspace=0.32, bottom=0.10, top=0.93)
    gsa = outer[0, 0].subgridspec(2, 1, height_ratios=[1, 1.25], hspace=0.10)
    panel_a(fig.add_subplot(gsa[0]), fig.add_subplot(gsa[1]), dm)
    gsb = outer[0, 1].subgridspec(2, 1, height_ratios=[1, 1.25], hspace=0.12)
    panel_b(fig.add_subplot(gsb[0]), fig.add_subplot(gsb[1]), dm)
    panel_c(fig.add_subplot(outer[1, 0]), dm)
    panel_d(fig.add_subplot(outer[1, 1]), dm)
    out = FIG / "colibactin_case_study.png"
    fig.savefig(str(out), dpi=600); print(f"[*] saved {out}"); plt.close(fig)


if __name__ == "__main__":
    main()
