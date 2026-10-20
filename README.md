# MetaGEAR Explorer — case-study analyses

Reproducible, API-driven analyses behind the two case studies in the MetaGEAR
Explorer manuscript: the **narG** nitrate-reductase walkthrough and the
**colibactin** (ClbS / DUF1706) case study. Every figure is produced by scripts
that query the MetaGEAR Explorer **public REST API** and render the retrieved
data, so the figures are simply re-rendered public-API output.

- **Web platform:** https://metagear-explorer.schirmerlab.de
- **API documentation (OpenAPI):** https://metagear-explorer.schirmerlab.de/api/docs
- **Underlying gene/protein/MSP catalogs:** described in the accompanying study (Jin et al.).

> The production web-application source is not part of this repository: MetaGEAR
> Explorer is a freely accessible hosted service, and every result here is
> reproducible through its documented public API.

## Repository structure

Organised by artefact type, split by case study (`narG`, `colibactin`):

```
input/<case>/      query sequences / domain definitions             (tracked, reference)
scripts/<case>/    fetch_*.py (API queries) + plot_*.py (figures)
scripts/case_paths.py   shared path resolution (reference vs. output)
scripts/figtheme.py     shared matplotlib style
data/<case>/       raw API responses used to render the figures      (tracked, reference)
figures/<case>/    the reference figures used in the manuscript       (tracked, reference)
output/            everything a run regenerates                       (git-ignored)
```

`input/`, `data/`, and `figures/` are the **tracked reference** — the exact
inputs, API responses, and figures behind the manuscript. **Scripts never
overwrite them.** A run writes regenerated artefacts under `output/`
(`output/data/<case>/`, `output/figures/<case>/`), which is git-ignored. To check
reproducibility, run the scripts and compare `output/` against `data/`/`figures/`.

## What reproduces what

| Manuscript figure | Fetch (API → data) | Plot (data → figure) |
|---|---|---|
| **Figure 2 — narG search & domain pivot** | `scripts/narG/fetch_narG_data.py` → `data/narG/narG_blastn.json`, `narG_domain.json` | `scripts/narG/plot_narG_search.py` → `figures/narG_search_and_pivot.png` |
| **Figure 3 — narG disease details & pangenome** | `fetch_narG_data.py` + `scripts/narG/fetch_narG_msp.py` → `data/narG/{narG_*,msp_*}.json` | `scripts/narG/plot_narG_details.py` → `figures/narG_details_and_pangenome.png` |
| **Figure 4 — colibactin two-layered ecology** | `scripts/colibactin/fetch_colibactin_data.py` (BLASTp) → `data/colibactin/*.json` (5 variants + `Combined_All`), then `scripts/colibactin/fetch_colibactin_data.py --domain PF08020 --no-family-details` → `data/colibactin/PF08020.json` | `scripts/colibactin/plot_colibactin.py` → `figures/colibactin_case_study.png` |

The domain search is a second invocation: a default run fetches only the BLASTp
queries. Pass `--no-family-details` with it. The domain search matches several
thousand gene and protein families, and the per-family MSP-context and
neighborhood requests are two per family, which exceeds the API's per-session
hourly rate limit many times over; the figure reads only the matched-family
table and the evidence summary, so those requests are not needed to reproduce it.

## Setup

```bash
conda env create -f environment.yml && conda activate metagear-explorer-ext
# or:  pip install -r requirements.txt
```

## Reproduce the figures (offline, from the committed reference data)

No network needed — the plot scripts read the committed `data/<case>/` and write
to `output/figures/<case>/`:

```bash
python scripts/narG/plot_narG_search.py
python scripts/narG/plot_narG_details.py
python scripts/colibactin/plot_colibactin.py
```

Then compare `output/figures/<case>/*.png` against the reference
`figures/<case>/*.png`.

## Re-fetch from the live API (optional)

Re-query the public API; responses are written to `output/data/<case>/`, leaving
the committed reference untouched:

```bash
python scripts/narG/fetch_narG_data.py
python scripts/narG/fetch_narG_msp.py
python scripts/colibactin/fetch_colibactin_data.py

diff -rq output/data data        # expect no differences
```

Notes:
- Each case study uses a single API **session id** (the pseudo-quota is counted
  per session). One is generated and cached per case at `output/.session/<case>`;
  set `MGE_SESSION_ID` to pin a specific id.
- Each query counts toward that quota; the fetch scripts skip a query whose
  output JSON already exists under `output/data/<case>/`.
- The host certificate may not be in your local trust store, so the scripts use
  `verify=False` (a local-trust convenience, not a security choice).
- To **update** the published reference after a catalog re-release: re-fetch,
  review, copy `output/data/<case>/` over `data/<case>/`, then re-plot.
- The colibactin fetcher is a `click` CLI (run with `--help`): `--sequence`,
  `--all-sequences`, `--api-target {production,local}`, `--search-only`.

## Licensing

- **Code** (`*.py`): MIT License — see `LICENSE`.
- **Data & figures** (`*.json`, `*.csv`, `*.png`): CC-BY-4.0 — see `LICENSE.data`.

## Citation

Please cite the MetaGEAR Explorer manuscript and this repository (see `CITATION.cff`).
