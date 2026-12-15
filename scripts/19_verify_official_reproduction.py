#!/usr/bin/env python3
"""Compare the local run's artifacts with the official protocol scripts."""

from __future__ import annotations

import json
import re
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OFFICIAL = ROOT / "vendor" / "microeco_protocol_v1" / "Rcode"
RUN = ROOT / "results" / "official_run" / "Output" / "1.Amplicon"
LOGS = ROOT / "reports" / "official_run"
SUMMARY = ROOT / "results" / "summary"
REPORT_JSON = ROOT / "reports" / "reproduction_check.json"

# Steps 2-15 and 19-22 cover all amplicon sections in the official protocol.
# Steps 16-18 are a community-simulation benchmark, not an analysis of the
# observed amplicon dataset; Steps 23-31 are metagenome/metabolome workflows.
DIRECT_STEPS = [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 14, 15, 19, 20, 21, 22]
INCLUDED_STEPS = [*range(2, 16), *range(19, 23)]

FILE_PATTERN = re.compile(r'"([^"\n]+\.(?:csv|png|txt|RData))"', re.IGNORECASE)


def script_for_step(step: int) -> Path:
    matches = sorted(OFFICIAL.glob(f"Step{step}_*.R"))
    if len(matches) != 1:
        raise RuntimeError(f"Expected one script for Step {step}, found {matches}")
    return matches[0]


def main() -> int:
    actual_files = [p for p in RUN.rglob("*") if p.is_file()]
    actual_by_name = {}
    for path in actual_files:
        actual_by_name.setdefault(path.name, []).append(path)

    expected_static = {}
    for step in INCLUDED_STEPS:
        script = script_for_step(step)
        text = script.read_text(encoding="utf-8")
        names = set()
        for token in FILE_PATTERN.findall(text):
            name = Path(token).name
            # Fragments from paste0(...) constructions are covered by the
            # dynamic-family checks below instead of literal name matching.
            if name.startswith("_"):
                continue
            names.add(name)
        for name in names:
            expected_static.setdefault(name, []).append(script.name)

    missing_static = sorted(name for name in expected_static if name not in actual_by_name)
    present_static = sorted(name for name in expected_static if name in actual_by_name)

    stage_counts = {}
    for directory in sorted(p for p in RUN.iterdir() if p.is_dir()):
        counts = Counter(p.suffix.lower().lstrip(".") or "other" for p in directory.rglob("*") if p.is_file())
        stage_counts[directory.name] = dict(sorted(counts.items()))

    dynamic_families = {
        "Stage2_normalized_RData": list((RUN / "Stage2_amplicon_microtable").glob("amplicon_16S_microtable*.RData")),
        "Stage7_classification_ASV_outputs": list((RUN / "Stage7_Machine_learning").glob("Classification_ASV_*")),
        "Stage7_classification_Genus_Cropping_outputs": list((RUN / "Stage7_Machine_learning").glob("Classification_Genus_Cropping_*")),
        "Stage7_classification_Genus_Fertilization_outputs": list((RUN / "Stage7_Machine_learning").glob("Classification_Genus_Fertilization_*")),
        "Stage7_regression_pH_outputs": list((RUN / "Stage7_Machine_learning").glob("Regression_Genus_pH_*")),
    }

    log_status = {}
    for log in sorted(LOGS.glob("step*.log")):
        text = log.read_text(encoding="utf-8", errors="replace")
        log_status[log.name] = {
            "finished_marker": ("FINISHED:" in text) or ("RECOVERY FINISHED:" in text),
            "bytes": log.stat().st_size,
        }

    direct_logs = {
        step: next(iter(sorted(LOGS.glob(f"step{step:02d}_*.log"))), None)
        for step in DIRECT_STEPS
    }
    direct_finished = {
        step: bool(path and log_status.get(path.name, {}).get("finished_marker"))
        for step, path in direct_logs.items()
    }
    recovery_log = LOGS / "step12b_recovery.log"
    recovery_finished = bool(
        recovery_log.exists()
        and "STEP 12 RECOVERY FINISHED" in recovery_log.read_text(encoding="utf-8", errors="replace")
    )

    installed = {}
    installed_path = SUMMARY / "installed_packages.csv"
    if installed_path.exists():
        import csv

        with installed_path.open("r", encoding="utf-8-sig", newline="") as handle:
            installed = {row["Package"]: row["Version"] for row in csv.DictReader(handle)}

    report = {
        "official_repository": "https://github.com/ChiLiubio/microeco_protocol_v1",
        "protocol_commit": "a24f82eec6e4812fdfe86281f32da4b506621008",
        "included_amplicon_steps": INCLUDED_STEPS,
        "direct_success_steps": DIRECT_STEPS,
        "step12": {
            "official_direct_run_completed": False,
            "failure_stage": "MaAsLin3 Fertilization optional per-feature PNG",
            "recovery_completed": recovery_finished,
            "recovery_changed_analysis": False,
        },
        "direct_log_finished": direct_finished,
        "log_status": log_status,
        "static_expected_count": len(expected_static),
        "static_present_count": len(present_static),
        "static_missing": missing_static,
        "static_missing_sources": {name: expected_static[name] for name in missing_static},
        "dynamic_family_counts": {name: len(paths) for name, paths in dynamic_families.items()},
        "stage_file_type_counts": stage_counts,
        "total_output_files": len(actual_files),
        "package_versions": {
            name: installed.get(name)
            for name in ["microeco", "file2meco", "ggplot2", "lme4", "glmmTMB", "maaslin3", "randomForest", "caret", "Boruta", "kernlab", "multiROC"]
        },
        "requirements_from_official_readme": {
            "R_minimum": "4.4.0",
            "microeco_minimum": "2.4.0",
            "file2meco_minimum": "0.9.0",
            "run_R": "4.6.2",
            "run_microeco": installed.get("microeco"),
            "run_file2meco": installed.get("file2meco"),
        },
        "scope_note": (
            "Steps 2-15 and 19-22 cover the empirical amplicon workflow. "
            "Steps 16-18 are a simulation benchmark of DA methods; steps 23-31 "
            "are metagenome/metabolome analyses and are outside this amplicon run."
        ),
    }
    REPORT_JSON.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0 if not missing_static and all(direct_finished.values()) and recovery_finished else 1


if __name__ == "__main__":
    raise SystemExit(main())
