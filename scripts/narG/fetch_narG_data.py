#!/usr/bin/env python3
"""Lean fetch of narG case-study data from the MetaGEAR Explorer public API.

Pulls only what the manuscript narG figure needs (NOT the heavy per-family
msp-context/neighborhood enrichment): search status, matched-family counts,
evidence summary (prevalence, cohort effect, taxonomy shift), extraction, and
IBD/CRC disease details.

Two queries:
  - BLASTn of E. coli narG (single gene family)            -> narG_blastn.json
  - Domain search PF14710+PF00384+PF01568 (NarG arch.)     -> narG_domain.json

The query nucleotide sequence is bundled in this repository at
``input/narG/narG_ecoli.fna`` so the script is self-contained.

API notes: the host wildcard certificate's CA chain may not be in your local
trust store, so verify=False is used (this is a local-trust convenience, not a
security stance). The session id is passed via the `session-id` header and
counts toward a request quota. BLAST searches require an explicit
POST /extraction trigger; domain (functional_group) searches extract
automatically.

Reproducibility: the reference API responses are committed under ``data/narG/``
and are read by the plot scripts, so the figures regenerate offline. This fetch
script writes freshly retrieved responses to ``output/data/narG/`` (git-ignored)
and skips any query whose output JSON already exists there.
"""
from __future__ import annotations
import json, os, sys, time, uuid
from pathlib import Path
import requests, urllib3

urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # scripts/
from case_paths import input_dir, out_data, session_for  # noqa: E402

BASE = "https://metagear-explorer.schirmerlab.de/api"
NARG_NT = input_dir("narG") / "narG_ecoli.fna"   # tracked reference query
OUT = out_data("narG")                            # output/data/narG (git-ignored)
DOMAIN_IDS = "PF14710, PF00384, PF01568"
FILTERS = {"eValue": "0.01", "identityPercent": "95", "bitscore": "0.0", "coverage": "90"}

SID = session_for("narG")   # one session id per case (API pseudo-quota)
HDR = {"accept": "application/json, text/plain, */*", "session-id": SID,
       "user-agent": "MetaGearNargFetch/1.1"}


def req(method, path, **kw):
    headers = {**HDR, **kw.pop("headers", {})}
    timeout = kw.pop("timeout", 60)
    return requests.request(method, f"{BASE}{path}", headers=headers, verify=False, timeout=timeout, **kw)


def parse_id(resp):
    try:
        v = resp.json()
    except ValueError:
        v = resp.text.strip().strip('"')
    return v.get("id") if isinstance(v, dict) else str(v)


def wait_done(path, label, interval=15, retries=80):
    for i in range(retries):
        r = req("get", path)
        if r.status_code == 200:
            d = r.json(); st = str(d.get("status", "")).lower()
            extra = f"MCGC={d.get('MCGCsCount')}" if "MCGCsCount" in d else ""
            print(f"   [{label}] poll {i}: {st} {extra}")
            if st == "done":
                return d
            if st in {"error", "failed"}:
                raise RuntimeError(f"{label} failed: {d.get('errorMessage')}")
        time.sleep(interval)
    raise TimeoutError(f"{label} timed out")


def enrich(search_id, search_obj, name, search_type):
    rec = {"sequence_name": name, "search_type": search_type, "session_id": SID,
           "search": search_obj, "matches": {}, "evidence_summary": {},
           "extraction": {}, "details": {"IBD": {}, "CRC": {}}}
    for key, path in [("matches", f"/search/{search_id}/matches"),
                      ("evidence_summary", f"/search/{search_id}/evidence-summary"),
                      ("extraction", f"/extraction/{search_id}")]:
        params = {"scope": "strict"} if key == "matches" else None
        r = req("get", path, params=params)
        if r.status_code == 200:
            rec[key] = r.json()
    for dis in ("IBD", "CRC"):
        dd = req("get", f"/extraction/{search_id}/details/{dis}")
        rec["details"][dis] = dd.json() if dd.status_code == 200 else {"error": dd.status_code}
    return rec


def run_blastn():
    if (OUT / "narG_blastn.json").exists():
        print("\n[=] BLASTn — narG_blastn.json exists, skipping"); return
    # By default, submit a fresh BLASTn search. To resume a previously completed
    # server-side search (e.g. to avoid re-running BLAST against your quota), set
    # the NARG_RESUME_SEARCH_ID environment variable to that search id.
    resume = os.environ.get("NARG_RESUME_SEARCH_ID", "")
    if resume:
        sid = resume; sobj = req("get", f"/search/{sid}").json()
        print(f"\n[=] BLASTn (resume {sid}, status={sobj.get('status')})")
    else:
        print("\n[=] BLASTn (fresh submit of E. coli narG nucleotide)")
        content = NARG_NT.read_text(encoding="utf-8")
        sub = req("post", "/search", params={"type": "blastn"},
                  files={"file": ("narG.fna", content, "text/plain")})
        if sub.status_code != 200:
            print(f"   [!] submit failed HTTP {sub.status_code}: {sub.text[:200]}"); return
        sid = parse_id(sub); print(f"   submitted blastn, id={sid}")
        sobj = wait_done(f"/search/{sid}", "blastn-search")
    # BLAST searches need an explicit extraction trigger
    print("   triggering extraction...")
    ex = req("post", "/extraction", headers={**HDR, "Content-Type": "application/json"},
             json={"searchId": sid, "filters": FILTERS})
    if ex.status_code != 200:
        print(f"   [!] extraction submit failed HTTP {ex.status_code}: {ex.text[:200]}"); return
    wait_done(f"/extraction/{sid}", "blastn-extraction")
    rec = enrich(sid, sobj, "narG_blastn", "blastn")
    (OUT / "narG_blastn.json").write_text(json.dumps(rec, indent=2))
    pv = rec["evidence_summary"].get("prevalencePct", {})
    print(f"   saved narG_blastn.json  MCGC={sobj.get('MCGCsCount')} "
          f"H={pv.get('healthy')} IBD={pv.get('ibd')} CRC={pv.get('crc')}")


def run_domain():
    if (OUT / "narG_domain.json").exists():
        print("\n[=] Domain — narG_domain.json exists, skipping"); return
    print(f"\n[=] Domain search ({DOMAIN_IDS})")
    content = f">domain structure\n{DOMAIN_IDS}\n"
    sub = req("post", "/search", params={"type": "functional_group"},
              files={"file": ("domain.fasta", content, "text/plain")})
    if sub.status_code != 200:
        print(f"   [!] submit failed HTTP {sub.status_code}: {sub.text[:200]}"); return
    sid = parse_id(sub); print(f"   submitted domain, id={sid}")
    sobj = wait_done(f"/search/{sid}", "domain-search")
    rec = enrich(sid, sobj, "narG_domain", "functional_group")
    (OUT / "narG_domain.json").write_text(json.dumps(rec, indent=2))
    pv = rec["evidence_summary"].get("prevalencePct", {})
    print(f"   saved narG_domain.json  MCGC={sobj.get('MCGCsCount')} "
          f"H={pv.get('healthy')} IBD={pv.get('ibd')} CRC={pv.get('crc')}")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    print(f"[*] session-id={SID}\n[*] base={BASE}")
    run_blastn()
    run_domain()


if __name__ == "__main__":
    main()
