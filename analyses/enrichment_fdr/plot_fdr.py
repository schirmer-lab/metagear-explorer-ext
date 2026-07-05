#!/usr/bin/env python3
"""Plot the enrichment-label support distribution and empirical false-discovery rate.

Reads only the three summary CSVs in this folder (no database, no raw data). Produces
``enrichment_fdr_supplementary.png``.

    python plot_fdr.py
"""
import csv, os
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
COL = {"IBD": "#c0392b", "CRC": "#7d3c98"}


def read(name):
    with open(os.path.join(HERE, name)) as f:
        return list(csv.DictReader(f))


# ---- data ----
supp = defaultdict(lambda: defaultdict(int))
for r in read("support_distribution.csv"):
    supp[r["disease"]][int(r["n_cohorts"])] += int(r["n_labels"])

emp = {(r["disease"], int(r["min_cohort_floor"])): float(r["fdr_percent"])
       for r in read("fdr_summary.csv") if r["null_method"] == "empirical_permutation"}

# ---- figure ----
fig, (axA, axB) = plt.subplots(1, 2, figsize=(11, 4.2))

# A: support distribution (% of displayed labels by cohort count)
for i, dis in enumerate(["IBD", "CRC"]):
    ks = sorted(supp[dis]); tot = sum(supp[dis].values())
    pct = [100 * supp[dis][k] / tot for k in ks]
    axA.bar([k + (i - 0.5) * 0.4 for k in ks], pct, width=0.4, label=dis, color=COL[dis])
    for k, p in zip(ks, pct):
        if p > 4:
            axA.text(k + (i - 0.5) * 0.4, p + 0.5, f"{p:.0f}", ha="center", va="bottom", fontsize=7)
axA.set_xlabel("cohorts supporting the label (k)")
axA.set_ylabel("% of displayed labels")
axA.set_title("A  Most displayed labels rest on a single cohort")
axA.legend(frameon=False)

# B: empirical FDR by cohort floor (log scale)
floors, labels = [1, 2, 3], ["no floor", "k>=2", "k>=3"]
x = np.arange(len(floors))
for i, dis in enumerate(["IBD", "CRC"]):
    vals = [emp[(dis, fl)] for fl in floors]
    axB.bar(x + (i - 0.5) * 0.4, vals, width=0.4, label=dis, color=COL[dis])
    for j, v in enumerate(vals):
        axB.text(j + (i - 0.5) * 0.4, v * 1.15, f"{v:.2g}%", ha="center", va="bottom", fontsize=7)
axB.set_yscale("log")
axB.set_xticks(x); axB.set_xticklabels(labels)
axB.set_xlabel("minimum-cohort floor applied to labels")
axB.set_ylabel("empirical FDR (%, log scale)")
axB.set_title("B  A 3-cohort floor drops the FDR below 0.1%")
axB.legend(frameon=False)

fig.tight_layout()
out = os.path.join(HERE, "enrichment_fdr_supplementary.png")
fig.savefig(out, dpi=300)
print("saved", out)
