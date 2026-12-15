#!/usr/bin/env python3
"""Read-only integrity check for the microeco amplicon homework project."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path


REQUIRED = [
    "README.md",
    "reports/microeco_amplicon_report.md",
    "reports/microeco_amplicon_report.html",
    "reports/reproduction_check.json",
    "scripts/19_verify_official_reproduction.py",
    "results/summary/installed_packages.csv",
    "results/summary/input_md5.csv",
    "results/summary/ml_classification_summary.csv",
    "results/summary/asv_method_overview.csv",
    "results/official_run/Output/1.Amplicon/Stage2_amplicon_microtable",
    "results/official_run/Output/1.Amplicon/Stage3_coremicrobiome",
    "results/official_run/Output/1.Amplicon/Stage4_AlphaDiversity",
    "results/official_run/Output/1.Amplicon/Stage5_BetaDiversity",
    "results/official_run/Output/1.Amplicon/Stage6_Diff_abund",
    "results/official_run/Output/1.Amplicon/Stage7_Machine_learning",
    "vendor/microeco_protocol_v1/Rcode/Step22_ML_Regress_Genus.R",
]


def infer_root(explicit: str | None) -> Path:
    if explicit:
        return Path(explicit).expanduser().resolve()
    if os.environ.get("MICROECO_PROJECT_ROOT"):
        return Path(os.environ["MICROECO_PROJECT_ROOT"]).expanduser().resolve()
    local = Path(__file__).resolve().parents[3]
    if (local / "reports" / "reproduction_check.json").is_file():
        return local
    raise SystemExit("Project root not found; pass --project-root or set MICROECO_PROJECT_ROOT.")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root")
    args = parser.parse_args()
    root = infer_root(args.project_root)
    errors = []
    for relative in REQUIRED:
        if not (root / relative).exists():
            errors.append(f"Missing required path: {relative}")

    check_path = root / "reports" / "reproduction_check.json"
    check = {}
    if check_path.is_file():
        check = json.loads(check_path.read_text(encoding="utf-8"))
        if check.get("static_present_count") != check.get("static_expected_count"):
            errors.append("Static expected and present counts differ")
        if check.get("static_missing"):
            errors.append("reproduction_check.json lists missing static outputs")
        if not check.get("step12", {}).get("recovery_completed"):
            errors.append("Step 12 recovery is not recorded as complete")
        if not all(check.get("direct_log_finished", {}).values()):
            errors.append("At least one directly executed official step lacks a completion log")

    outputs = root / "results" / "official_run" / "Output" / "1.Amplicon"
    output_files = sum(1 for p in outputs.rglob("*") if p.is_file()) if outputs.is_dir() else 0
    if check and output_files != check.get("total_output_files"):
        errors.append(f"Output file count changed: actual={output_files}, recorded={check.get('total_output_files')}")

    html_path = root / "reports" / "microeco_amplicon_report.html"
    html_ok = False
    if html_path.is_file():
        html = html_path.read_text(encoding="utf-8")
        html_ok = (
            "<!doctype html>" in html.lower()
            and html.count("data:image/") >= 4
            and 'class="table-wrap"' in html
            and 'class="toc"' in html
        )
        if not html_ok:
            errors.append("Rendered HTML report failed its embedded image/table/TOC checks")

    report = {
        "ok": not errors,
        "project_root": str(root),
        "required_paths_checked": len(REQUIRED),
        "output_files": output_files,
        "html_self_contained_ok": html_ok,
        "official_static_outputs": (
            f"{check.get('static_present_count')}/{check.get('static_expected_count')}" if check else None
        ),
        "microeco_version": check.get("package_versions", {}).get("microeco") if check else None,
        "errors": errors,
    }
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
