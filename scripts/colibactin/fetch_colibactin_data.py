#!/usr/bin/env python3
"""Fetch MetaGEAR search/extraction outputs for the colibactin case study.

This script is intentionally path-stable: defaults are derived from its own location.
"""

from __future__ import annotations

import csv
import json
import os
import time
import uuid
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Dict, List
import threading

import click
import requests
import urllib3

urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # scripts/
from case_paths import session_for  # noqa: E402

DEFAULT_PRODUCTION_BASE_URL = "https://metagear-explorer.schirmerlab.de/api"
DEFAULT_LOCAL_BASE_URL = "http://localhost:8080"
DEFAULT_POLL_INTERVAL_SECONDS = 30
DEFAULT_MAX_RETRIES = 40
DEFAULT_FILTERS = {
    "eValue": "0.01",
    "identityPercent": "95",
    "bitscore": "0.0",
    "coverage": "90",
}

DEFAULT_SEQUENCE_ORDER = [
    "clbS-1",
    "clbS-2",
    "clbS-like-1",
    "clbS-like-2",
    "clbS-like-5",
]

LOG_WRITE_LOCK = threading.Lock()


def infer_case_dir() -> Path:
    return Path(__file__).resolve().parent.parent


def infer_case_paths() -> tuple[Path, Path]:
    # input/ is the tracked reference (protein .faa queries, used for BLASTp);
    # regenerated data goes under output/ (git-ignored).
    repo = Path(__file__).resolve().parents[2]
    return (repo / "input" / "colibactin",
            repo / "output" / "data" / "colibactin")


def resolve_api_base_url(api_target: str, base_url: str | None) -> str:
    if base_url:
        return str(base_url).rstrip("/")

    if api_target == "local":
        # Reuse local dev API base URL if available.
        return os.getenv("WEB_API_BASE_URL", DEFAULT_LOCAL_BASE_URL).rstrip("/")

    return DEFAULT_PRODUCTION_BASE_URL.rstrip("/")


def normalize_requested_sequences(raw_values: List[str]) -> List[str]:
    names: List[str] = []
    seen = set()
    for raw in raw_values:
        for part in raw.split(","):
            name = part.strip()
            if not name:
                continue
            if name not in seen:
                names.append(name)
                seen.add(name)
    return names


def parse_single_fasta(path: Path) -> str:
    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if not lines:
        raise ValueError(f"Empty FASTA file: {path}")
    if not lines[0].startswith(">"):
        raise ValueError(f"Missing FASTA header in: {path}")
    if len(lines) < 2:
        raise ValueError(f"Missing FASTA sequence body in: {path}")
    return "\n".join([lines[0], "".join(lines[1:])])


def load_sequences(input_dir: Path) -> Dict[str, str]:
    if not input_dir.exists():
        raise FileNotFoundError(f"Input directory not found: {input_dir}")

    sequences: Dict[str, str] = {}
    for ext in ("*.fna", "*.faa", "*.fa", "*.fasta"):
        for fasta_path in sorted(input_dir.glob(ext)):
            key = fasta_path.stem.split("_UniRef", 1)[0]
            if key not in sequences:
                sequences[key] = parse_single_fasta(fasta_path)

    if not sequences:
        raise RuntimeError(f"No FASTA files (.fna/.faa/.fa/.fasta) found under: {input_dir}")
    return sequences


def detect_search_type(fasta_content: str) -> str:
    """Detect whether a FASTA sequence is nucleotide or protein.

    Strips the header line and checks if the sequence body contains only
    standard nucleotide characters (ACGTNRYSWKMBDHV-).  If so, returns
    ``blastn``; otherwise returns ``blastp``.
    """
    body = ""
    for line in fasta_content.splitlines():
        if not line.startswith(">"):
            body += line.strip()
    body_upper = body.upper()
    nucleotide_chars = set("ACGTNRYSWKMBDHV-")
    if body_upper and set(body_upper).issubset(nucleotide_chars):
        return "blastn"
    return "blastp"


def ensure_output_dirs(output_dir: Path) -> tuple[Path, Path, Path]:
    # Flat layout: JSON records are written directly under output_dir (one folder
    # per case study), mirroring data/<case>/.
    output_dir.mkdir(parents=True, exist_ok=True)
    return output_dir / "summary_v2.csv", output_dir / "debug.log", output_dir


def make_filters(evalue: str, identity: str, bitscore: str, coverage: str) -> Dict[str, str]:
    return {
        "eValue": str(evalue),
        "identityPercent": str(identity),
        "bitscore": str(bitscore),
        "coverage": str(coverage),
    }


def log_debug(log_file: Path, message: str) -> None:
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    with LOG_WRITE_LOCK:
        with log_file.open("a", encoding="utf-8") as handle:
            handle.write(f"[{timestamp}] {message}\n")


def log(log_file: Path, message: str) -> None:
    """Print to console AND write to the debug log."""
    print(message)
    log_debug(log_file, message)


@dataclass
class RunContext:
    base_url: str
    poll_interval: int
    max_retries: int
    timeout: int
    verify_tls: bool
    filters: Dict[str, str]
    summary_csv: Path
    debug_log: Path
    json_dir: Path
    skip_family_details: bool = False


class MetaGearAutomator:
    def __init__(self, context: RunContext, session_id: str | None = None, log_init: bool = True):
        self.ctx = context
        self.session_id = str(session_id) if session_id else session_for("colibactin")
        self.headers = {
            "accept": "application/json, text/plain, */*",
            "session-id": self.session_id,
            "user-agent": "MetaGearCaseStudyAutomator/3.0",
            "dnt": "1",
            "pragma": "no-cache",
            "cache-control": "no-cache",
        }
        if log_init:
            log_debug(self.ctx.debug_log, f"Initialized Session ID: {self.session_id}")
            print(f"[*] Initialized Session ID: {self.session_id}")

    def _request(self, method: str, endpoint: str, **kwargs) -> requests.Response:
        url = f"{self.ctx.base_url}{endpoint}"
        req_kwargs = {
            "headers": self.headers,
            "verify": self.ctx.verify_tls,
            "timeout": self.ctx.timeout,
        }
        req_kwargs.update(kwargs)

        response = requests.request(method=method.upper(), url=url, **req_kwargs)
        if response.status_code >= 400:
            log_debug(self.ctx.debug_log, f"ERROR {response.status_code} on {method.upper()} {url}")
            log_debug(self.ctx.debug_log, f"Response Body: {response.text[:500]}")
        return response

    def _wait_for_done(self, endpoint: str, stage_name: str) -> Dict:
        for _ in range(self.ctx.max_retries):
            resp = self._request("get", endpoint)
            if resp.status_code == 200:
                data = resp.json()
                status = str(data.get("status", "")).lower()
                if status == "done":
                    return data
                if status in {"error", "failed"}:
                    raise RuntimeError(f"{stage_name} failed: {status}")
            time.sleep(self.ctx.poll_interval)
        raise TimeoutError(f"{stage_name} polling timed out")

    def _submit_search(self, content: str, search_type: str) -> str:
        files = {"file": ("sequence.fasta", content, "text/plain")}
        search_resp = self._request("post", "/search", params={"type": search_type}, files=files)
        if search_resp.status_code != 200:
            raise RuntimeError(f"Search submit failed (status={search_resp.status_code})")
        try:
            search_id = search_resp.json()
        except ValueError:
            search_id = search_resp.text.strip().replace('"', "")
        if isinstance(search_id, dict):
            search_id = search_id.get("id") or str(search_id)
        return str(search_id)

    def _fetch_enrichment(self, name: str, search_id: str, record: Dict) -> None:
        dl = self.ctx.debug_log

        # -- Matches --
        log(dl, f"    -> Fetching matched families...")
        matches_resp = self._request("get", f"/search/{search_id}/matches", params={"scope": "strict"})
        if matches_resp.status_code == 200:
            record["matches"] = matches_resp.json()
            mcgc_n = len(record["matches"].get("mcgcEntries") or [])
            mcpc_n = len(record["matches"].get("mcpcEntries") or [])
            log(dl, f"       Matched families: {mcgc_n} MCGC, {mcpc_n} MCPC")
        else:
            log(dl, f"       Matches fetch failed (HTTP {matches_resp.status_code})")

        # -- Extraction results (already done for FG, needed for BLAST) --
        log(dl, f"    -> Fetching extraction results...")
        ext_resp = self._request("get", f"/extraction/{search_id}")
        if ext_resp.status_code == 200:
            record["extraction"] = ext_resp.json()
            log_debug(dl, f"       Extraction fetched OK")
        else:
            log(dl, f"       Extraction fetch failed (HTTP {ext_resp.status_code})")

        # -- Disease details --
        for disease in ("IBD", "CRC"):
            log(dl, f"    -> Fetching {disease} details...")
            detail_resp = self._request("get", f"/extraction/{search_id}/details/{disease}")
            if detail_resp.status_code == 200:
                record["details"][disease] = detail_resp.json()
                log_debug(dl, f"       {disease} details fetched OK")
            else:
                record["details"][disease] = {"error": detail_resp.status_code}
                log(dl, f"       {disease} details failed (HTTP {detail_resp.status_code})")

        # -- Evidence summary --
        log(dl, f"    -> Fetching evidence summary...")
        ev_resp = self._request("get", f"/search/{search_id}/evidence-summary")
        if ev_resp.status_code == 200:
            record["evidence_summary"] = ev_resp.json()
            prev = record["evidence_summary"].get("prevalencePct", {})
            log(dl, f"       Prevalence: H={prev.get('healthy', '?')}% IBD={prev.get('ibd', '?')}% CRC={prev.get('crc', '?')}%")
        else:
            log(dl, f"       Evidence summary failed (HTTP {ev_resp.status_code})")

        # CSV evidence summaries are not part of the reproducible figure inputs
        # (the plots read the JSON records), so the CSV download is skipped.

        # -- Per-family MSP context and neighborhood --
        all_family_entries: List[Dict] = []
        matches_data = record.get("matches") or {}
        for key in ("mcgcEntries", "mcpcEntries"):
            all_family_entries.extend(matches_data.get(key) or [])

        if all_family_entries and self.ctx.skip_family_details:
            # Two requests per family against a per-session hourly cap: for a domain
            # search over a large family set this exceeds the quota many times over,
            # and the server answers 429 without this client backing off. The figures
            # read only matches and evidence_summary, so the loop is skippable.
            log(dl, f"    -> Skipping per-family details for "
                    f"{len(all_family_entries)} families (--no-family-details)")
            all_family_entries = []

        if all_family_entries:
            log(dl, f"    -> Fetching family details for {len(all_family_entries)} families...")

        for i, entry in enumerate(all_family_entries, 1):
            rep_id = entry.get("representativeId", "")
            family_type = entry.get("familyType", "MCGC")
            if not rep_id:
                continue

            family_record: Dict = {"representativeId": rep_id, "familyType": family_type}

            msp_resp = self._request(
                "get",
                f"/search/{search_id}/families/{family_type}/{rep_id}/msp-context",
            )
            if msp_resp.status_code == 200:
                family_record["msp_context"] = msp_resp.json()

            nbr_resp = self._request(
                "get",
                f"/search/{search_id}/families/{family_type}/{rep_id}/neighborhood",
                params={"window": 5, "minSupportPct": 10},
            )
            if nbr_resp.status_code == 200:
                family_record["neighborhood"] = nbr_resp.json()

            record["families"][rep_id] = family_record

            if i % 50 == 0 or i == len(all_family_entries):
                log_debug(dl, f"       Family progress: {i}/{len(all_family_entries)}")

        log_debug(dl, f"       Enrichment complete for {name}: {len(record['families'])} families collected")

    def process_domain_search(self, name: str, domain_ids: str) -> Dict:
        """Run a functional_group (domain) search.  Extraction is automatic."""
        dl = self.ctx.debug_log
        log(dl, f"\n[=] Processing domain search: {name}")
        log_debug(dl, f"--- START Domain search: {name} ---")

        record: Dict = {
            "sequence_name": name,
            "search_type": "functional_group",
            "timestamp": datetime.now().isoformat(),
            "session_id": self.session_id,
            "status": "Init",
            "domain_ids": domain_ids,
            "search": {},
            "matches": {},
            "evidence_summary": {},
            "families": {},
            "extraction": {},
            "details": {"IBD": {}, "CRC": {}},
        }

        try:
            fasta_content = f">domain structure\n{domain_ids}\n"
            log(dl, f"    -> Step 1: Submitting domain search ({domain_ids})...")
            search_id = self._submit_search(fasta_content, "functional_group")
            record["search"]["id"] = search_id
            log(dl, f"       Search ID: {search_id}")

            log(dl, f"    -> Step 2: Polling search (extraction is automatic)...")
            record["search"] = self._wait_for_done(f"/search/{search_id}", "Search")

            mcgcs = int(record["search"].get("MCGCsCount") or 0)
            mcpcs = int(record["search"].get("MCPCsCount") or 0)
            log(dl, f"    -> Found MCGCs: {mcgcs}, MCPCs: {mcpcs}")

            if mcgcs == 0 and mcpcs == 0:
                log(dl, f"    -> No hits — skipping enrichment")
                record["status"] = "Skipped (No Hits)"
                return record

            self._fetch_enrichment(name, search_id, record)
            record["status"] = "Success"
            log(dl, f"    -> Domain search completed successfully")

        except Exception as exc:
            message = str(exc)
            log(dl, f"    [!] Error: {message}")
            record["status"] = f"Error: {message}"
        finally:
            log_debug(dl, f"--- END Domain search: {name} ---")

        return record

    def process_sequence(self, name: str, sequence_content: str, search_only: bool, search_type: str = "blastn") -> Dict:
        dl = self.ctx.debug_log
        log(dl, f"\n[=] Processing: {name} ({search_type})")
        log_debug(dl, f"--- START Processing: {name} (type={search_type}) ---")

        record: Dict = {
            "sequence_name": name,
            "search_type": search_type,
            "timestamp": datetime.now().isoformat(),
            "session_id": self.session_id,
            "status": "Init",
            "filters_used": self.ctx.filters,
            "search": {},
            "matches": {},
            "evidence_summary": {},
            "families": {},
            "extraction": {},
            "details": {"IBD": {}, "CRC": {}},
        }

        try:
            log(dl, f"    -> Step 1: Submitting search ({search_type})...")
            search_id = self._submit_search(sequence_content, search_type)
            record["search"]["id"] = search_id
            log(dl, f"       Search ID: {search_id}")

            log(dl, f"    -> Step 2: Polling search...")
            record["search"] = self._wait_for_done(f"/search/{search_id}", "Search")

            if search_only:
                log(dl, f"    -> Search-only mode — skipping extraction")
                record["status"] = "SearchOnlySuccess"
                return record

            mcgcs = int(record["search"].get("MCGCsCount") or 0)
            mcpcs = int(record["search"].get("MCPCsCount") or 0)
            log(dl, f"    -> Step 3: Validating (MCGCs: {mcgcs}, MCPCs: {mcpcs})")

            if mcgcs == 0 and mcpcs == 0:
                log(dl, f"    -> No hits — skipping enrichment")
                record["status"] = "Skipped (No Hits)"
                return record

            log(dl, f"    -> Step 4: Initiating extraction...")
            extraction_headers = dict(self.headers)
            extraction_headers["Content-Type"] = "application/json"
            extraction_payload = {"searchId": search_id, "filters": self.ctx.filters}
            extraction_resp = requests.post(
                f"{self.ctx.base_url}/extraction",
                headers=extraction_headers,
                json=extraction_payload,
                verify=self.ctx.verify_tls,
                timeout=self.ctx.timeout,
            )
            if extraction_resp.status_code != 200:
                raise RuntimeError("Extraction submit failed")

            log(dl, f"    -> Step 5: Polling extraction...")
            record["extraction"] = self._wait_for_done(f"/extraction/{search_id}", "Extraction")

            self._fetch_enrichment(name, search_id, record)
            record["status"] = "Success"
            log(dl, f"    -> Sequence completed successfully")

        except Exception as exc:
            message = str(exc)
            log(dl, f"    [!] Error: {message}")
            record["status"] = f"Error: {message}"

        finally:
            log_debug(dl, f"--- END Processing: {name} ---")

        return record


def process_sequence_task(
    sequence_name: str,
    sequence_content: str,
    context: RunContext,
    search_only: bool,
    search_type: str = "blastn",
) -> Dict:
    automator = MetaGearAutomator(context)
    return automator.process_sequence(sequence_name, sequence_content, search_only=search_only, search_type=search_type)


def build_worker_error_record(sequence_name: str, message: str, filters: Dict[str, str]) -> Dict:
    return {
        "sequence_name": sequence_name,
        "timestamp": datetime.now().isoformat(),
        "status": f"Error: {message}",
        "filters_used": filters,
        "search": {},
        "matches": {},
        "evidence_summary": {},
        "families": {},
        "extraction": {},
        "details": {"IBD": {}, "CRC": {}},
    }


def save_json_record(json_dir: Path, sequence_name: str, data: Dict) -> None:
    destination = json_dir / f"{sequence_name}.json"
    destination.write_text(json.dumps(data, indent=2), encoding="utf-8")


def append_summary(summary_csv: Path, data: Dict) -> None:
    fieldnames = [
        "Sequence_Name",
        "Search_ID",
        "Status",
        "MCGCs_Count",
        "MCPCs_Count",
        "JSON_File",
    ]
    row = {
        "Sequence_Name": data.get("sequence_name"),
        "Search_ID": data.get("search", {}).get("id"),
        "Status": data.get("status"),
        "MCGCs_Count": data.get("search", {}).get("MCGCsCount"),
        "MCPCs_Count": data.get("search", {}).get("MCPCsCount"),
        "JSON_File": f"json/{data.get('sequence_name')}.json",
    }

    write_header = not summary_csv.exists()
    with summary_csv.open("a", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        if write_header:
            writer.writeheader()
        writer.writerow(row)




@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option(
    "--api-target",
    type=click.Choice(["production", "local"], case_sensitive=False),
    default="production",
    show_default=True,
    help="Target API preset. Ignored when --base-url is provided.",
)
@click.option(
    "--base-url",
    default=None,
    help="Override API base URL directly.",
)
@click.option(
    "--input-dir",
    type=click.Path(path_type=Path, file_okay=False, dir_okay=True),
    default=lambda: str(infer_case_paths()[0]),
    show_default=False,
)
@click.option(
    "--output-dir",
    type=click.Path(path_type=Path, file_okay=False, dir_okay=True),
    default=lambda: str(infer_case_paths()[1]),
    show_default=False,
)
@click.option(
    "--sequence",
    "sequence_values",
    multiple=True,
    help="Sequence key(s) to process (repeatable or comma-separated).",
)
@click.option(
    "--all-sequences",
    is_flag=True,
    default=False,
    show_default=True,
    help="Use every .fna sequence under --input-dir.",
)
@click.option(
    "--skip-combined",
    is_flag=True,
    default=False,
    show_default=True,
    help="Do not run the Combined_All multi-FASTA search.",
)
@click.option(
    "--search-only",
    is_flag=True,
    default=False,
    show_default=True,
    help="Run search stage only (skip extraction and disease details).",
)
@click.option("--poll-interval", type=int, default=DEFAULT_POLL_INTERVAL_SECONDS, show_default=True)
@click.option("--max-retries", type=int, default=DEFAULT_MAX_RETRIES, show_default=True)
@click.option("--timeout", type=int, default=120, show_default=True)
@click.option(
    "--verify-tls",
    is_flag=True,
    default=False,
    show_default=True,
    help="Verify TLS certificates for API calls.",
)
@click.option("--evalue", default=DEFAULT_FILTERS["eValue"], show_default=True)
@click.option("--identity", default=DEFAULT_FILTERS["identityPercent"], show_default=True)
@click.option("--bitscore", default=DEFAULT_FILTERS["bitscore"], show_default=True)
@click.option("--coverage", default=DEFAULT_FILTERS["coverage"], show_default=True)
@click.option(
    "--search-type",
    "search_type",
    type=click.Choice(["auto", "blastn", "blastp"], case_sensitive=False),
    default="auto",
    show_default=True,
    help="BLAST search type. 'auto' detects from sequence content (nucleotide → blastn, protein → blastp).",
)
@click.option(
    "--domain",
    "domain_ids",
    default=None,
    help="Run a domain (functional_group) search instead of BLAST.  Comma-separated Pfam IDs, e.g. PF08020.",
)
@click.option(
    "--no-family-details",
    "skip_family_details",
    is_flag=True,
    default=False,
    show_default=True,
    help="Skip the per-family MSP-context and neighborhood requests. Two requests per "
         "matched family, so a domain search over thousands of families otherwise far "
         "exceeds the per-session hourly rate limit. The figures do not read them.",
)
@click.option(
    "--append",
    is_flag=True,
    default=False,
    show_default=True,
    help="Append to existing summary/debug files instead of replacing them.",
)
@click.option(
    "--force",
    is_flag=True,
    default=False,
    show_default=True,
    help="Re-fetch sequences even if their JSON output already exists.",
)
def main(
    api_target: str,
    base_url: str | None,
    input_dir: Path,
    output_dir: Path,
    sequence_values: tuple[str, ...],
    all_sequences: bool,
    skip_combined: bool,
    search_only: bool,
    poll_interval: int,
    max_retries: int,
    timeout: int,
    verify_tls: bool,
    skip_family_details: bool,
    evalue: str,
    identity: str,
    bitscore: str,
    coverage: str,
    search_type: str,
    domain_ids: str | None,
    append: bool,
    force: bool,
) -> None:
    resolved_base_url = resolve_api_base_url(api_target.lower(), base_url)

    input_dir = Path(input_dir).resolve()
    base_output_dir = Path(output_dir).resolve()

    filters = make_filters(evalue, identity, bitscore, coverage)

    # -- Domain search mode --
    if domain_ids:
        # Flat layout: domain record shares the case folder (e.g. PF08020.json).
        output_dir_resolved = base_output_dir
        summary_csv, debug_log, json_dir = ensure_output_dirs(output_dir_resolved)

        if not append:
            if summary_csv.exists():
                summary_csv.unlink()
            if debug_log.exists():
                debug_log.unlink()

        context = RunContext(
            base_url=resolved_base_url,
            poll_interval=poll_interval,
            max_retries=max_retries,
            timeout=timeout,
            verify_tls=verify_tls,
            skip_family_details=skip_family_details,
            filters=filters,
            summary_csv=summary_csv,
            debug_log=debug_log,
            json_dir=json_dir,
        )
        log(debug_log, f"[*] API target: {api_target}")
        log(debug_log, f"[*] API base URL: {resolved_base_url}")
        log(debug_log, f"[*] Output dir: {output_dir_resolved}")
        log(debug_log, f"[*] Domain search: {domain_ids}")

        domain_name = domain_ids.replace(",", "_").replace(" ", "").strip()
        existing_json = json_dir / f"{domain_name}.json"
        if existing_json.exists() and not force:
            log(debug_log, f"[*] Skipping {domain_name}: {existing_json} already exists (use --force to re-fetch)")
            return

        automator = MetaGearAutomator(context)
        record = automator.process_domain_search(domain_name, domain_ids)
        save_json_record(json_dir, domain_name, record)
        append_summary(summary_csv, record)

        log(debug_log, f"\n[*] Done")
        log(debug_log, f"    JSON output: {json_dir / (domain_name + '.json')}")
        log(debug_log, f"    Summary CSV: {summary_csv}")
        return

    # -- Sequence search mode --
    sequences = load_sequences(input_dir)

    if all_sequences:
        selected_names = sorted(sequences.keys())
    else:
        requested = normalize_requested_sequences(list(sequence_values))
        selected_names = requested or DEFAULT_SEQUENCE_ORDER

    missing = [name for name in selected_names if name not in sequences]
    if missing:
        raise KeyError(
            "Missing requested sequence key(s): "
            + ", ".join(missing)
            + f". Available: {', '.join(sorted(sequences.keys()))}"
        )

    # Determine the effective search type for all sequences to pick the output subdir.
    # In auto mode, detect from the first sequence (all inputs should be the same type).
    if search_type == "auto":
        first_content = sequences[selected_names[0]]
        effective_type = detect_search_type(first_content)
    else:
        effective_type = search_type.lower()

    # Flat layout: sequence records share the case folder (e.g. clbS-1.json).
    output_dir_resolved = base_output_dir
    summary_csv, debug_log, json_dir = ensure_output_dirs(output_dir_resolved)

    if not append:
        if summary_csv.exists():
            summary_csv.unlink()
        if debug_log.exists():
            debug_log.unlink()

    context = RunContext(
        base_url=resolved_base_url,
        poll_interval=poll_interval,
        max_retries=max_retries,
        timeout=timeout,
        verify_tls=verify_tls,
        skip_family_details=skip_family_details,
        filters=filters,
        summary_csv=summary_csv,
        debug_log=debug_log,
        json_dir=json_dir,
    )

    log(debug_log, f"[*] API target: {api_target}")
    log(debug_log, f"[*] API base URL: {resolved_base_url}")
    log(debug_log, f"[*] Input dir: {input_dir}")
    log(debug_log, f"[*] Output dir: {output_dir_resolved}")
    log(debug_log, f"[*] Search type: {effective_type} (requested: {search_type})")
    log(debug_log, f"[*] Sequences: {', '.join(selected_names)}")
    log(debug_log, f"[*] Filters: e={evalue} id={identity} bits={bitscore} cov={coverage}")

    # Build tasks with per-sequence search type detection, skipping cached.
    tasks: List[tuple[str, str, str]] = []  # (name, content, blast_type)
    skipped: List[str] = []
    for name in selected_names:
        existing_json = json_dir / f"{name}.json"
        if existing_json.exists() and not force:
            skipped.append(name)
            continue
        content = sequences[name]
        if search_type == "auto":
            blast_type = detect_search_type(content)
        else:
            blast_type = search_type.lower()
        tasks.append((name, content, blast_type))

    if not skip_combined:
        existing_combined = json_dir / "Combined_All.json"
        if existing_combined.exists() and not force:
            skipped.append("Combined_All")
        else:
            combined_fasta = "\n".join(sequences[name] for name in selected_names)
            if search_type == "auto":
                combined_blast_type = detect_search_type(combined_fasta)
            else:
                combined_blast_type = search_type.lower()
            tasks.append(("Combined_All", combined_fasta, combined_blast_type))

    if skipped:
        log(debug_log, f"[*] Skipping {len(skipped)} cached: {', '.join(skipped)} (use --force to re-fetch)")

    if not tasks:
        log(debug_log, f"[*] All sequences already cached. Nothing to do.")
        return

    type_summary = {t for _, _, t in tasks}
    log(debug_log, f"[*] Tasks: {len(tasks)} sequences, search type(s): {', '.join(sorted(type_summary))}")

    max_workers = min(3, max(1, len(tasks)))
    log(debug_log, f"[*] Parallel workers: {max_workers}")

    all_records: List[Dict] = []
    records_by_name: Dict[str, Dict] = {}
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        futures = {
            executor.submit(process_sequence_task, name, content, context, search_only, blast_type): name
            for name, content, blast_type in tasks
        }
        for future in as_completed(futures):
            sequence_name = futures[future]
            try:
                record = future.result()
            except Exception as exc:
                message = str(exc)
                log(debug_log, f"    [!] Worker failed for {sequence_name}: {message}")
                record = build_worker_error_record(sequence_name, message, filters)

            # Write immediately so completed results survive crashes.
            records_by_name[sequence_name] = record
            all_records.append(record)
            save_json_record(json_dir, sequence_name, record)
            append_summary(summary_csv, record)
            log(debug_log, f"    [saved] {json_dir / (sequence_name + '.json')} (status: {record.get('status', '?')})")

    log(debug_log, f"\n[*] Done — {len(all_records)} processed, {len(skipped)} cached")
    log(debug_log, f"    JSON output: {json_dir}")
    log(debug_log, f"    Summary CSV: {summary_csv}")
    log(debug_log, f"    Debug log:   {debug_log}")


if __name__ == "__main__":
    main()
