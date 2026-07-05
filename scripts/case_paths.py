#!/usr/bin/env python3
"""Shared path resolution for the MetaGEAR Explorer case-study scripts.

Tracked, version-controlled *reference* material lives at the repository root:

    input/<case>/      query sequences / domain definitions (read by fetch)
    data/<case>/       raw API responses used to render the figures (read by plot)
    figures/<case>/    the reference figures shipped with the manuscript

Scripts never overwrite that reference. Everything a run *regenerates* is written
under ``output/`` (git-ignored), mirroring the same layout:

    output/data/<case>/      re-fetched API responses (written by fetch scripts)
    output/figures/<case>/   re-rendered figures      (written by plot scripts)

So a fresh clone can be re-run end to end without touching the committed files;
compare ``output/`` against ``data/`` and ``figures/`` to confirm reproducibility.

Usage from a script under ``scripts/<case>/``::

    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # scripts/
    from case_paths import data_dir, out_figures
"""
import os
import uuid
from pathlib import Path

# this module lives in scripts/ ; its parent is the repository root
REPO = Path(__file__).resolve().parent.parent

# 'case' is a case-study name, i.e. "narG" or "colibactin".


def input_dir(case: str) -> Path:
    """Tracked query inputs (read-only)."""
    return REPO / "input" / case


def data_dir(case: str) -> Path:
    """Tracked reference API responses (read by the plot scripts)."""
    return REPO / "data" / case


def figures_dir() -> Path:
    """Tracked reference figures (flat; the figures are named by case)."""
    return REPO / "figures"


def out_data(case: str) -> Path:
    """Git-ignored destination for re-fetched API responses (created on demand)."""
    d = REPO / "output" / "data" / case
    d.mkdir(parents=True, exist_ok=True)
    return d


def out_figures() -> Path:
    """Git-ignored destination for re-rendered figures (flat; created on demand)."""
    d = REPO / "output" / "figures"
    d.mkdir(parents=True, exist_ok=True)
    return d


def session_for(case: str) -> str:
    """Return one API session id per case study.

    The MetaGEAR Explorer API counts requests per ``session-id`` toward a
    pseudo-quota, so every fetch script in a case should reuse a single id. Set
    ``$MGE_SESSION_ID`` to pin a specific id; otherwise one is generated and
    cached (git-ignored) at ``output/.session/<case>`` so repeated runs in the
    same case reuse it.
    """
    env = os.environ.get("MGE_SESSION_ID")
    if env:
        return env.strip()
    cache = REPO / "output" / ".session" / case
    if cache.exists():
        return cache.read_text().strip()
    sid = str(uuid.uuid4())
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(sid)
    return sid
