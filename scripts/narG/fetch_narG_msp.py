#!/usr/bin/env python3
"""Fetch MSP detail + pangenome-graph data for the narG E. coli MSP (Fig 4/5 data)."""
from __future__ import annotations
import json, sys, uuid
from pathlib import Path
import requests, urllib3
urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # scripts/
from case_paths import out_data, session_for  # noqa: E402

BASE = "https://metagear-explorer.schirmerlab.de/api"
OUT = out_data("narG")   # output/data/narG (git-ignored)
ACC = sys.argv[1] if len(sys.argv) > 1 else "MG-MSP-60629035"
HDR = {"accept": "application/json", "session-id": session_for("narG"), "user-agent": "MetaGearMspFetch/1.0"}


def get(path, **kw):
    return requests.get(f"{BASE}{path}", headers=HDR, verify=False, timeout=60, **kw)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    st = get("/explore/msp/catalog/status")
    print("catalog/status:", st.status_code, str(st.json())[:160] if st.status_code == 200 else st.text[:160])

    for kind in ("detail", "pangenome"):
        r = get(f"/explore/msp/{ACC}/{kind}")
        print(f"\n/explore/msp/{ACC}/{kind} -> HTTP {r.status_code}")
        if r.status_code == 200:
            d = r.json()
            (OUT / f"msp_{ACC}_{kind}.json").write_text(json.dumps(d, indent=2))
            if isinstance(d, dict):
                print("  top keys:", list(d.keys()))
                for k, v in d.items():
                    if isinstance(v, list):
                        print(f"    {k}: list({len(v)})  sample={json.dumps(v[0])[:140] if v else None}")
                    elif isinstance(v, dict):
                        print(f"    {k}: dict keys={list(v.keys())[:12]}")
                    else:
                        print(f"    {k}: {str(v)[:80]}")
        else:
            print("  body:", r.text[:200])


if __name__ == "__main__":
    main()
