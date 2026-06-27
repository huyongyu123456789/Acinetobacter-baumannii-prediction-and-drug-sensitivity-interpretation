#!/usr/bin/env python3
"""Cadence-aware public-database monitor for the A. baumannii AMR prediction tool.

Monitoring policy implemented in this version
---------------------------------------------
1. Daily monitoring: check NCBI, BV-BRC, CARD latest, PubMLST profiles,
   AMRFinderPlus version, and BacWGSTdb status/signatures.
2. Weekly summary: aggregate what changed over the previous monitoring window,
   including newly observed A. baumannii genome counts, AST phenotype proxy counts,
   PubMLST profile counts, CARD status, and AMRFinderPlus status.
3. Monthly or trigger-based model-update review: create an update-review queue only
   when configured thresholds are met. The program never automatically retrains or
   replaces model binaries.

This script intentionally stages updates for manual review. Public AMR databases can
change breakpoints, phenotype labels, species assignments, MLST schemes, or AMR gene
ontologies; those changes must be reviewed before they are used for training.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
import shutil
import subprocess
import sys
import time
import zipfile
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

VERSION = "1.2.0"
ROOT = Path(__file__).resolve().parent
DEFAULT_CONFIG = ROOT / "configs" / "database_monitor_config.json"
DEFAULT_STATE = ROOT / ".database_monitor_state.json"
DEFAULT_OUTPUT_DIR = ROOT / "reports"
DEFAULT_QUEUE_DIR = ROOT / "update_queue"


def utc_now_dt() -> datetime:
    return datetime.now(timezone.utc).replace(microsecond=0)


def utc_now() -> str:
    return utc_now_dt().isoformat()


def parse_utc(value: str | None) -> datetime | None:
    if not value:
        return None
    try:
        return datetime.fromisoformat(value.replace("Z", "+00:00"))
    except ValueError:
        return None


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_json(path: Path, default: Any) -> Any:
    if not path.exists():
        return default
    try:
        with path.open("r", encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, json.JSONDecodeError):
        return default


def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, ensure_ascii=False, sort_keys=True)
        fh.write("\n")


def safe_int(value: Any) -> int | None:
    if value is None:
        return None
    try:
        return int(str(value).replace(",", ""))
    except (TypeError, ValueError):
        return None


def extract_text_metrics(body: bytes, source: dict[str, Any]) -> dict[str, Any]:
    text = body.decode("utf-8", "replace")
    non_empty = [line for line in text.splitlines() if line.strip()]
    metrics: dict[str, Any] = {
        "body_bytes": len(body),
        "line_count": len(non_empty),
    }
    metric_key = source.get("metric_key")
    if metric_key and source.get("metric_from") == "line_count_minus_header":
        metrics[metric_key] = max(0, len(non_empty) - 1)
    elif metric_key and source.get("metric_from") == "line_count":
        metrics[metric_key] = len(non_empty)
    return metrics


def extract_json_metrics(body: bytes, source: dict[str, Any]) -> dict[str, Any]:
    metrics: dict[str, Any] = {}
    try:
        data = json.loads(body.decode("utf-8", "replace"))
    except json.JSONDecodeError:
        return metrics
    metric_key = source.get("metric_key")
    if isinstance(data, list):
        metrics["json_record_count_sample"] = len(data)
        if metric_key and source.get("metric_from") in {"json_record_count", "json_record_count_sample"}:
            metrics[metric_key] = len(data)
    elif isinstance(data, dict):
        # BV-BRC/Solr-like endpoints sometimes expose response.numFound.
        num_found = None
        if isinstance(data.get("response"), dict):
            num_found = data["response"].get("numFound")
        for key in ("total", "count", "numFound"):
            if num_found is None and key in data:
                num_found = data.get(key)
        if metric_key and source.get("metric_from") in {"json_num_found", "json_count", "json_total"}:
            metrics[metric_key] = safe_int(num_found)
        if num_found is not None:
            metrics["json_num_found"] = safe_int(num_found)
    return {k: v for k, v in metrics.items() if v is not None}


def extract_card_zip_metrics(body: bytes) -> dict[str, Any]:
    """Best-effort CARD latest-data zip metrics.

    CARD downloads may be large and may change format. The monitor therefore treats
    this as optional: if the response is not a complete zip within max_bytes, it still
    records the download hash and marks detailed ARO counts unavailable.
    """
    metrics: dict[str, Any] = {}
    try:
        with zipfile.ZipFile(io.BytesIO(body)) as zf:
            names = zf.namelist()
            metrics["card_zip_file_count"] = len(names)
            metrics["card_zip_members_hash"] = sha256_bytes("\n".join(sorted(names)).encode("utf-8"))
            # Common CARD member names may include aro_index.tsv or card.json.
            aro_candidates = [n for n in names if n.lower().endswith("aro_index.tsv")]
            if aro_candidates:
                with zf.open(aro_candidates[0]) as fh:
                    text = fh.read().decode("utf-8", "replace")
                rows = [r for r in text.splitlines() if r.strip()]
                metrics["card_aro_count"] = max(0, len(rows) - 1)
            elif any(n.lower().endswith("card.json") for n in names):
                card_name = next(n for n in names if n.lower().endswith("card.json"))
                with zf.open(card_name) as fh:
                    obj = json.loads(fh.read().decode("utf-8", "replace"))
                # CARD JSON is object-like; count ARO-like model entries when available.
                if isinstance(obj, dict):
                    metrics["card_json_top_level_count"] = len(obj)
    except (zipfile.BadZipFile, RuntimeError, KeyError, json.JSONDecodeError, UnicodeDecodeError):
        metrics["card_zip_parse_status"] = "unavailable_or_truncated"
    return metrics


def fetch_url(url: str, timeout: int, max_bytes: int, source: dict[str, Any]) -> dict[str, Any]:
    req = Request(url, headers={"User-Agent": f"abaumannii-amr-monitor/{VERSION}"})
    started = time.time()
    with urlopen(req, timeout=timeout) as resp:  # noqa: S310 - public URLs are user/config controlled
        body = resp.read(max_bytes + 1)
        truncated = len(body) > max_bytes
        if truncated:
            body = body[:max_bytes]
        headers = {k.lower(): v for k, v in resp.headers.items()}
        status = getattr(resp, "status", None) or resp.getcode()
        elapsed_ms = int((time.time() - started) * 1000)
        content_type = headers.get("content-type", "")
        metrics = extract_text_metrics(body, source)
        if "json" in content_type or source.get("kind") == "http_json_or_text":
            metrics.update(extract_json_metrics(body, source))
        if source.get("kind") == "card_latest_zip":
            metrics.update(extract_card_zip_metrics(body))
        signature_material = {
            "final_url": resp.geturl(),
            "etag": headers.get("etag"),
            "last_modified": headers.get("last-modified"),
            "content_length": headers.get("content-length"),
            "content_type": content_type,
            "body_hash": sha256_bytes(body),
            "body_bytes_hashed": len(body),
            "truncated": truncated,
            "metrics": metrics,
        }
        return {
            "ok": True,
            "status": "OK",
            "http_status": status,
            "elapsed_ms": elapsed_ms,
            "signature": signature_material,
        }


def fetch_ncbi_count(url: str, timeout: int, max_bytes: int, source: dict[str, Any]) -> dict[str, Any]:
    result = fetch_url(url, timeout, max_bytes, source)
    if not result.get("ok"):
        return result
    req = Request(url, headers={"User-Agent": f"abaumannii-amr-monitor/{VERSION}"})
    with urlopen(req, timeout=timeout) as resp:  # noqa: S310
        data = json.loads(resp.read(max_bytes).decode("utf-8", "replace"))
    count = data.get("esearchresult", {}).get("count")
    metric_key = source.get("metric_key", "ncbi_count")
    metrics = result.setdefault("signature", {}).setdefault("metrics", {})
    if count is not None:
        metrics[metric_key] = safe_int(count)
        metrics["ncbi_count"] = safe_int(count)
        result["signature"]["body_hash"] = sha256_bytes(str(count).encode("utf-8"))
    return result


def run_command(command: list[str], timeout: int) -> dict[str, Any]:
    exe = shutil.which(command[0]) if command else None
    if not exe:
        return {
            "ok": False,
            "status": "WARN",
            "error": f"Executable not found: {command[0] if command else '<empty>'}",
            "signature": {"command": command, "available": False, "metrics": {}},
        }
    started = time.time()
    proc = subprocess.run(command, capture_output=True, text=True, timeout=timeout, check=False)
    elapsed_ms = int((time.time() - started) * 1000)
    text = (proc.stdout or "") + (proc.stderr or "")
    metrics: dict[str, Any] = {}
    version_match = re.search(r"(?:AMRFinderPlus|amrfinder)\s+v?([0-9][^\s,;]*)", text, flags=re.I)
    if version_match:
        metrics["amrfinderplus_version"] = version_match.group(1)
    db_match = re.search(r"database\s+version\s*[:=]?\s*([^\n\r]+)", text, flags=re.I)
    if db_match:
        metrics["amrfinderplus_database_version"] = db_match.group(1).strip()[:120]
    return {
        "ok": proc.returncode == 0,
        "status": "OK" if proc.returncode == 0 else "WARN",
        "returncode": proc.returncode,
        "elapsed_ms": elapsed_ms,
        "stdout": proc.stdout.strip(),
        "stderr": proc.stderr.strip(),
        "signature": {
            "command": command,
            "available": True,
            "returncode": proc.returncode,
            "output_hash": sha256_bytes(text.encode("utf-8")),
            "output_preview": text.strip()[:1000],
            "metrics": metrics,
        },
    }


def should_skip_for_mode(source: dict[str, Any], mode: str) -> bool:
    cadence = source.get("monitor_cadence", "daily")
    if mode == "daily":
        return cadence not in {"daily", "always"}
    if mode == "weekly":
        return cadence not in {"daily", "weekly", "always"}
    if mode == "monthly":
        return cadence not in {"daily", "weekly", "monthly", "always"}
    return False


def monitor_source(source: dict[str, Any], config: dict[str, Any], args: argparse.Namespace) -> dict[str, Any]:
    name = source.get("name", "unknown")
    timeout = int(source.get("timeout_seconds", config.get("default_timeout_seconds", 30)))
    max_bytes = int(source.get("max_bytes_for_hash", config.get("max_bytes_for_hash", 2_000_000)))
    kind = source.get("kind", "http_text")
    record = {
        "name": name,
        "kind": kind,
        "enabled": bool(source.get("enabled", True)),
        "required": bool(source.get("required", False)),
        "description": source.get("description", ""),
        "monitor_cadence": source.get("monitor_cadence", "daily"),
        "metric_role": source.get("metric_role"),
        "metric_key": source.get("metric_key"),
        "checked_at_utc": utc_now(),
    }
    if not record["enabled"]:
        record.update({"ok": True, "status": "SKIPPED", "signature": {"metrics": {}}})
        return record
    if should_skip_for_mode(source, args.mode):
        record.update({"ok": True, "status": f"SKIPPED_{args.mode.upper()}_CADENCE", "signature": {"metrics": {}}})
        return record
    if args.no_network and (kind.startswith("http") or kind in {"ncbi_esearch_count", "card_latest_zip"}):
        record.update({"ok": True, "status": "SKIPPED_NO_NETWORK", "signature": {"url": source.get("url"), "metrics": {}}})
        return record
    try:
        if kind == "ncbi_esearch_count":
            result = fetch_ncbi_count(source["url"], timeout, max_bytes, source)
        elif kind.startswith("http") or kind == "card_latest_zip":
            result = fetch_url(source["url"], timeout, max_bytes, source)
        elif kind == "local_command":
            result = run_command(source.get("command", []), timeout)
        else:
            result = {"ok": False, "status": "WARN", "error": f"Unsupported source kind: {kind}", "signature": {"metrics": {}}}
        record.update(result)
    except HTTPError as exc:
        record.update({"ok": False, "status": "WARN", "http_status": exc.code, "error": str(exc), "signature": {"url": source.get("url"), "metrics": {}}})
    except (URLError, TimeoutError, subprocess.TimeoutExpired, OSError, json.JSONDecodeError) as exc:
        record.update({"ok": False, "status": "WARN", "error": f"{type(exc).__name__}: {exc}", "signature": {"url": source.get("url"), "command": source.get("command"), "metrics": {}}})
    except Exception as exc:  # defensive monitor: report, do not crash full run
        record.update({"ok": False, "status": "WARN", "error": f"Unexpected {type(exc).__name__}: {exc}", "signature": {"url": source.get("url"), "command": source.get("command"), "metrics": {}}})
    if "url" in source:
        record.setdefault("signature", {})["url"] = source["url"]
    record.setdefault("signature", {}).setdefault("metrics", {})
    return record


def compare_with_state(records: list[dict[str, Any]], previous_state: dict[str, Any]) -> list[dict[str, Any]]:
    previous_sources = previous_state.get("sources", {})
    compared = []
    for rec in records:
        name = rec["name"]
        old_sig = previous_sources.get(name, {}).get("signature")
        new_sig = rec.get("signature")
        old_metrics = (old_sig or {}).get("metrics", {}) if isinstance(old_sig, dict) else {}
        new_metrics = (new_sig or {}).get("metrics", {}) if isinstance(new_sig, dict) else {}
        metric_deltas: dict[str, Any] = {}
        for key, new_val in new_metrics.items():
            old_val = old_metrics.get(key)
            if isinstance(new_val, int) and isinstance(old_val, int):
                metric_deltas[key] = new_val - old_val
        if old_sig is None:
            rec["change_status"] = "NEW_SOURCE_OR_FIRST_RUN"
            rec["changed"] = True
        elif old_sig != new_sig:
            rec["change_status"] = "CHANGED"
            rec["changed"] = True
        else:
            rec["change_status"] = "UNCHANGED"
            rec["changed"] = False
        rec["metric_deltas_since_last_run"] = metric_deltas
        compared.append(rec)
    return compared


def source_map_from_run(run: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {s.get("name"): s for s in run.get("sources", []) if s.get("name")}


def select_baseline_run(previous_state: dict[str, Any], mode: str) -> dict[str, Any] | None:
    runs = previous_state.get("history_runs", [])
    now = utc_now_dt()
    if mode == "weekly":
        target = now - timedelta(days=7)
    elif mode == "monthly":
        target = now - timedelta(days=30)
    else:
        target = now - timedelta(days=1)
    parsed = []
    for run in runs:
        dt = parse_utc(run.get("run_finished_at_utc") or run.get("run_started_at_utc"))
        if dt:
            parsed.append((dt, run))
    older = [(dt, run) for dt, run in parsed if dt <= target]
    if older:
        return max(older, key=lambda item: item[0])[1]
    if parsed:
        return min(parsed, key=lambda item: item[0])[1]
    return None


def metric_value(source: dict[str, Any], key: str | None = None) -> int | None:
    metrics = source.get("signature", {}).get("metrics", {})
    if key:
        return safe_int(metrics.get(key))
    source_key = source.get("metric_key")
    if source_key:
        return safe_int(metrics.get(source_key))
    return None


def build_cadence_summary(report: dict[str, Any], previous_state: dict[str, Any], config: dict[str, Any], mode: str) -> dict[str, Any]:
    baseline = select_baseline_run(previous_state, "weekly" if mode in {"weekly", "daily", "auto"} else "monthly")
    current_sources = source_map_from_run(report)
    baseline_sources = source_map_from_run(baseline or {})
    metric_rows = []
    role_deltas: dict[str, int] = {}
    for source_cfg in config.get("sources", []):
        name = source_cfg.get("name")
        key = source_cfg.get("metric_key")
        role = source_cfg.get("metric_role")
        if not key and not role:
            continue
        cur = current_sources.get(name, {})
        base = baseline_sources.get(name, {})
        cur_val = metric_value(cur, key)
        base_val = metric_value(base, key)
        delta = None
        if cur_val is not None and base_val is not None:
            delta = cur_val - base_val
            if role:
                role_deltas[role] = role_deltas.get(role, 0) + delta
        metric_rows.append({
            "source": name,
            "metric_key": key,
            "metric_role": role,
            "current_value": cur_val,
            "baseline_value": base_val,
            "delta": delta,
            "status": cur.get("status"),
            "change_status": cur.get("change_status"),
        })
    changed_names = [s["name"] for s in report.get("sources", []) if s.get("changed") and s.get("status") not in {"SKIPPED", "SKIPPED_NO_NETWORK"}]
    summary = {
        "created_at_utc": utc_now(),
        "mode": mode,
        "monitor_version": VERSION,
        "baseline_run_at_utc": (baseline or {}).get("run_finished_at_utc") or (baseline or {}).get("run_started_at_utc"),
        "current_run_at_utc": report.get("run_finished_at_utc"),
        "changed_sources": changed_names,
        "metrics": metric_rows,
        "aggregates": {
            "new_abaumannii_genomes": role_deltas.get("abaumannii_genome_count"),
            "new_ast_phenotype_records": role_deltas.get("ast_phenotype_count"),
            "new_pubmlst_profiles": role_deltas.get("pubmlst_profile_count"),
            "new_card_aro_or_gene_records": role_deltas.get("card_amr_gene_count"),
        },
    }
    return summary


def evaluate_triggers(summary: dict[str, Any], report: dict[str, Any], config: dict[str, Any], mode: str) -> dict[str, Any]:
    policy = config.get("update_policy", {})
    thresholds = policy.get("trigger_thresholds", {})
    aggregates = summary.get("aggregates", {})
    changed = {
        s["name"]: s
        for s in report.get("sources", [])
        if s.get("change_status") == "CHANGED" and s.get("status") == "OK"
    }
    reasons: list[str] = []
    def g(key: str) -> int:
        value = aggregates.get(key)
        return value if isinstance(value, int) else 0
    min_genomes = int(thresholds.get("new_abaumannii_genomes", 100))
    min_ast = int(thresholds.get("new_ast_phenotype_records", 30))
    if g("new_abaumannii_genomes") >= min_genomes:
        reasons.append(f"New A. baumannii genomes reached threshold: {g('new_abaumannii_genomes')} >= {min_genomes}.")
    if g("new_ast_phenotype_records") >= min_ast:
        reasons.append(f"New AST phenotype records reached threshold: {g('new_ast_phenotype_records')} >= {min_ast}.")
    if thresholds.get("trigger_on_card_change", True) and any(name.startswith("CARD") for name in changed):
        reasons.append("CARD latest data/signature changed; AMR ontology/gene-reference review is required.")
    if thresholds.get("trigger_on_amrfinderplus_change", True) and any(name.startswith("AMRFinderPlus") for name in changed):
        reasons.append("AMRFinderPlus version/database signature changed; standardized re-annotation review is required.")
    if mode == "monthly":
        reasons.append("Monthly scheduled model-update review was requested.")
    action = "monitor_only"
    if reasons:
        action = "stage_manual_model_update_review"
    return {
        "created_at_utc": utc_now(),
        "mode": mode,
        "triggered": bool(reasons),
        "action": action,
        "reasons": reasons,
        "thresholds": thresholds,
        "auto_retrain": False,
        "auto_replace_models": False,
        "manual_review_required": True,
    }


def build_update_queue(report: dict[str, Any], queue_dir: Path, summary: dict[str, Any], trigger_eval: dict[str, Any]) -> dict[str, Any]:
    changed = [s for s in report["sources"] if s.get("changed") and s.get("status") not in {"SKIPPED", "SKIPPED_NO_NETWORK"}]
    queue = {
        "created_at_utc": utc_now(),
        "monitor_version": VERSION,
        "mode": report.get("mode"),
        "organism": report.get("organism"),
        "policy": {
            "daily_monitoring": "Check configured public databases and local AMRFinderPlus signatures.",
            "weekly_summary": "Summarize new genome, AST phenotype, PubMLST profile, and AMR-gene reference changes.",
            "monthly_or_triggered_model_update": "Create a manual review queue only when thresholds or database-version changes are detected.",
            "auto_retrain": False,
            "auto_replace_models": False,
        },
        "changed_source_count": len(changed),
        "changed_sources": [
            {
                "name": s["name"],
                "kind": s.get("kind"),
                "status": s.get("status"),
                "change_status": s.get("change_status"),
                "description": s.get("description"),
            }
            for s in changed
        ],
        "weekly_or_monthly_summary": summary,
        "trigger_evaluation": trigger_eval,
        "recommended_next_steps": [
            "Review changed source signatures and warnings.",
            "Download only newly added A. baumannii records or changed database bundles.",
            "Apply species confirmation and genome-quality filters before merging.",
            "Standardize AST labels, MIC censoring, breakpoint source, and R/I/S handling before training.",
            "Run AMRFinderPlus, CARD/RGI parsing, PubMLST assignment, and BacWGSTdb/cgMLST lineage checks only on accepted new genomes where possible.",
            "Rebuild feature tables and compare against the locked previous model version.",
            "Run temporal, geographic, database-level, and lineage-aware external validation.",
            "Replace model binaries only after manual review of AUROC/AUPRC, calibration, Brier score, and per-antibiotic error profiles.",
        ],
        "auto_retrain": False,
        "auto_replace_models": False,
    }
    queue_dir.mkdir(parents=True, exist_ok=True)
    write_json(queue_dir / "latest_update_queue.json", queue)
    if trigger_eval.get("triggered"):
        write_json(queue_dir / "latest_model_update_review_queue.json", queue)
    return queue


def write_markdown_report(path: Path, report: dict[str, Any], queue: dict[str, Any], summary: dict[str, Any], trigger_eval: dict[str, Any]) -> None:
    lines = []
    lines.append("# Database Update Monitor Report\n")
    lines.append(f"- Run time UTC: `{report['run_started_at_utc']}`")
    lines.append(f"- Tool version: `{report['monitor_version']}`")
    lines.append(f"- Mode: `{report.get('mode')}`")
    lines.append(f"- Organism: `{report['organism']}`")
    lines.append(f"- Changed sources: `{queue['changed_source_count']}`")
    lines.append(f"- Overall status: `{report['overall_status']}`")
    lines.append(f"- Triggered model-update review: `{trigger_eval.get('triggered')}`\n")
    lines.append("## Source status\n")
    lines.append("| Source | Status | Change | Cadence | Required | Notes |")
    lines.append("|---|---:|---:|---:|---:|---|")
    for s in report["sources"]:
        note = s.get("error") or s.get("description", "")
        note = str(note).replace("|", "\\|")[:180]
        lines.append(f"| {s['name']} | {s.get('status')} | {s.get('change_status')} | {s.get('monitor_cadence')} | {s.get('required')} | {note} |")
    lines.append("\n## Weekly/monthly metrics\n")
    lines.append(f"- Baseline run: `{summary.get('baseline_run_at_utc') or 'not available'}`")
    agg = summary.get("aggregates", {})
    lines.append(f"- New A. baumannii genomes: `{agg.get('new_abaumannii_genomes')}`")
    lines.append(f"- New AST phenotype records: `{agg.get('new_ast_phenotype_records')}`")
    lines.append(f"- New PubMLST profiles/ST records: `{agg.get('new_pubmlst_profiles')}`")
    lines.append(f"- New CARD AMR gene/ARO records: `{agg.get('new_card_aro_or_gene_records')}`\n")
    lines.append("| Source | Metric | Current | Baseline | Delta |")
    lines.append("|---|---:|---:|---:|---:|")
    for row in summary.get("metrics", []):
        lines.append(f"| {row.get('source')} | {row.get('metric_key') or row.get('metric_role')} | {row.get('current_value')} | {row.get('baseline_value')} | {row.get('delta')} |")
    lines.append("\n## Trigger evaluation\n")
    lines.append(f"- Action: `{trigger_eval.get('action')}`")
    if trigger_eval.get("reasons"):
        for reason in trigger_eval["reasons"]:
            lines.append(f"- {reason}")
    else:
        lines.append("- No configured threshold was reached. Continue monitoring without model replacement.")
    lines.append("\n## Recommended next steps\n")
    for step in queue["recommended_next_steps"]:
        lines.append(f"- {step}")
    lines.append("\n## Safety policy\n")
    lines.append("This monitor does not automatically retrain or replace model binaries. Changes are staged in `update_queue/latest_update_queue.json`; triggered reviews are also staged in `update_queue/latest_model_update_review_queue.json`.")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def maybe_update_amrfinder(config: dict[str, Any], args: argparse.Namespace) -> dict[str, Any] | None:
    if not args.update_amrfinder:
        return None
    for source in config.get("sources", []):
        if source.get("name") == "AMRFinderPlus_Local" and source.get("update_command"):
            return run_command(source["update_command"], int(source.get("timeout_seconds", 300)))
    return {"ok": False, "status": "WARN", "error": "No AMRFinderPlus update_command configured."}


def resolve_auto_mode() -> str:
    now = utc_now_dt()
    if now.day == 1:
        return "monthly"
    if now.weekday() == 0:  # Monday UTC; approximately Monday morning/afternoon depending on local time.
        return "weekly"
    return "daily"


def parse_args(argv: list[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Monitor public AMR databases and stage cadence-aware update reports.")
    parser.add_argument("--config", default=str(DEFAULT_CONFIG), help="Path to database monitor JSON config.")
    parser.add_argument("--state", default=str(DEFAULT_STATE), help="Path to persistent state JSON.")
    parser.add_argument("--output-dir", default=str(DEFAULT_OUTPUT_DIR), help="Directory for reports.")
    parser.add_argument("--queue-dir", default=str(DEFAULT_QUEUE_DIR), help="Directory for update-queue manifests.")
    parser.add_argument("--mode", choices=["daily", "weekly", "monthly", "auto"], default="daily", help="Monitoring cadence mode. auto chooses monthly on day 1, weekly on Monday, otherwise daily.")
    parser.add_argument("--no-network", action="store_true", help="Dry-run without HTTP checks; useful for installation verification.")
    parser.add_argument("--update-amrfinder", action="store_true", help="Run configured AMRFinderPlus database update command after monitoring. Off by default.")
    return parser.parse_args(argv)


def update_state(previous_state: dict[str, Any], report: dict[str, Any], state_path: Path) -> None:
    history = previous_state.get("history_runs", [])
    keep_days = 120
    cutoff = utc_now_dt() - timedelta(days=keep_days)
    kept = []
    for run in history:
        dt = parse_utc(run.get("run_finished_at_utc") or run.get("run_started_at_utc"))
        if dt is None or dt >= cutoff:
            kept.append(run)
    compact_run = {
        "run_started_at_utc": report.get("run_started_at_utc"),
        "run_finished_at_utc": report.get("run_finished_at_utc"),
        "mode": report.get("mode"),
        "sources": [
            {
                "name": r.get("name"),
                "status": r.get("status"),
                "change_status": r.get("change_status"),
                "signature": r.get("signature"),
                "metric_role": r.get("metric_role"),
                "metric_key": r.get("metric_key"),
            }
            for r in report.get("sources", [])
        ],
    }
    kept.append(compact_run)
    new_state = {
        "last_run_at_utc": report["run_finished_at_utc"],
        "monitor_version": VERSION,
        "sources": {r["name"]: {"signature": r.get("signature"), "status": r.get("status"), "checked_at_utc": r.get("checked_at_utc")} for r in report.get("sources", [])},
        "history_runs": kept[-200:],
    }
    write_json(state_path, new_state)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv or sys.argv[1:])
    if args.mode == "auto":
        args.mode = resolve_auto_mode()
    config_path = Path(args.config)
    state_path = Path(args.state)
    output_dir = Path(args.output_dir)
    queue_dir = Path(args.queue_dir)
    config = load_json(config_path, None)
    if not config:
        print(f"Config not found or invalid: {config_path}", file=sys.stderr)
        return 2
    previous_state = load_json(state_path, {"sources": {}, "history_runs": []})
    started = utc_now()
    records = [monitor_source(src, config, args) for src in config.get("sources", [])]
    records = compare_with_state(records, previous_state)
    required_warnings = [r for r in records if r.get("required") and not r.get("ok")]
    warnings = [r for r in records if r.get("status") == "WARN"]
    changed = [r for r in records if r.get("changed")]
    report = {
        "run_started_at_utc": started,
        "run_finished_at_utc": utc_now(),
        "monitor_version": VERSION,
        "mode": args.mode,
        "organism": config.get("organism", "Acinetobacter baumannii"),
        "overall_status": "WARN" if required_warnings else "OK",
        "required_warning_count": len(required_warnings),
        "warning_count": len(warnings),
        "changed_source_count": len(changed),
        "sources": records,
    }
    amr_update = maybe_update_amrfinder(config, args)
    if amr_update is not None:
        report["amrfinder_update"] = amr_update
    summary = build_cadence_summary(report, previous_state, config, args.mode)
    trigger_eval = evaluate_triggers(summary, report, config, args.mode)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S")
    output_dir.mkdir(parents=True, exist_ok=True)
    write_json(output_dir / f"database_update_report_{stamp}.json", report)
    write_json(output_dir / "latest_database_update_report.json", report)
    write_json(output_dir / f"database_cadence_summary_{stamp}.json", summary)
    write_json(output_dir / "latest_database_cadence_summary.json", summary)
    if args.mode in {"weekly", "monthly"}:
        write_json(output_dir / f"{args.mode}_database_summary_{stamp}.json", summary)
        write_json(output_dir / f"latest_{args.mode}_database_summary.json", summary)
    queue = build_update_queue(report, queue_dir, summary, trigger_eval)
    write_markdown_report(output_dir / f"database_update_report_{stamp}.md", report, queue, summary, trigger_eval)
    write_markdown_report(output_dir / "latest_database_update_report.md", report, queue, summary, trigger_eval)
    if args.mode in {"weekly", "monthly"}:
        write_markdown_report(output_dir / f"latest_{args.mode}_database_summary.md", report, queue, summary, trigger_eval)
    update_state(previous_state, report, state_path)
    print(f"Database monitor complete: {report['overall_status']}")
    print(f"Mode: {args.mode}")
    print(f"Changed sources: {queue['changed_source_count']}")
    print(f"Triggered model-update review: {trigger_eval['triggered']}")
    print(f"Markdown report: {output_dir / 'latest_database_update_report.md'}")
    print(f"JSON report: {output_dir / 'latest_database_update_report.json'}")
    print(f"Update queue: {queue_dir / 'latest_update_queue.json'}")
    return 1 if required_warnings else 0


if __name__ == "__main__":
    raise SystemExit(main())
