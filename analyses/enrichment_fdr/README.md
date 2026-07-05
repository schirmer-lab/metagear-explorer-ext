# Pre-emptive false-discovery assessment of the cross-cohort enrichment labels

This folder documents how reliable the platform's **"IBD" / "CRC" enrichment labels** are, and why
they are restricted to genes detected in **at least three cohorts**. It contains **only summarized,
de-identified exports** — there is no database connection, no per-sample data, and no internal
catalog identifiers.

## The labelling rule

For each gene family (or MSP) and each disease:

1. **Per cohort, per sub-group** (CD / UC / CRC vs. that cohort's controls): a two-sided
   Mann–Whitney U test on RPKM. A comparison counts as **enriched** (or **depleted**) only when it is
   **significant (p ≤ 0.05)** *and* in that direction — non-significant comparisons are neutral
   (the vote is significance-gated, not sign-only).
2. A cohort votes "enriched" if ≥1 of its sub-groups is enriched.
3. A gene receives a displayed label only when it is testable in **≥ 3 cohorts** *and*
   **≥ 75 %** of those cohorts agree on a significant direction.

No per-feature multiple-testing correction is applied: the claim is not that a single gene is
significant within one study, but that its effect direction **reproduces across independent
cohorts** — cross-study replication is itself the multiplicity safeguard.

## How the false-discovery rate was measured (permutation null)

Disease/healthy labels were permuted **within each cohort** and the per-cohort Mann–Whitney vote was
recomputed, giving the rate `q` at which a cohort produces a *false* directional vote by chance
(`per_cohort_null_q.csv`). Propagating these empirical rates through the consensus rule gives the
expected number of false labels, hence the empirical FDR (`fdr_summary.csv`).

**Result:** without a cohort floor the catalog-wide labels carry an empirical FDR of ~18–19 %, because
~85 % of them rest on a single cohort and therefore reproduce nothing. A **≥ 3-cohort floor removes
those single-cohort calls and drops the FDR below 0.1 %** (IBD ≈ 0.05 %, CRC ≈ 0.07 %).

## Files

| File | Contents |
|---|---|
| `support_distribution.csv` | number of displayed (≥75 %) labels by disease, direction, and number of supporting cohorts `k` |
| `per_cohort_null_q.csv` | per-cohort false-vote rate `q` under within-cohort label permutation (the empirical null) |
| `fdr_summary.csv` | expected false labels and FDR (%) by disease and minimum-cohort floor, for the empirical-permutation null and two analytic nulls (q = 0.025, 0.05) as a sensitivity check |
| `plot_fdr.py` | regenerates the figure below from the CSVs (no database) |
| `enrichment_fdr_supplementary.png` | (A) support distribution; (B) empirical FDR vs. cohort floor |

Reproduce the figure: `python plot_fdr.py`.

The underlying per-sample abundances and the queries against the production database are **not**
distributed; only the aggregated quantities above are shared. See the manuscript Methods
(*"Detection prevalence and replication-based cross-cohort enrichment"*) for context.
