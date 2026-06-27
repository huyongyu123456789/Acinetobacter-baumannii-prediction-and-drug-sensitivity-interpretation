#!/usr/bin/env python3
"""Verify the A. baumannii AMR prediction tool installation (v1.5.0)."""

from __future__ import annotations

import importlib.util
import py_compile
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REQUIRED_PACKAGES = ["pandas", "numpy", "joblib", "xgboost", "sklearn"]
REQUIRED_FILES = [
    "predict_amr.py",
    "monitor_databases.py",
    "interpret_microbiology_report.py",
    "verify_install.py",
    "sample_input.csv",
    "sample_with_genomics.csv",
    "sample_new_agents.csv",
    "sample_combination_therapy.csv",
    "sample_report_text.txt",
    "requirements.txt",
    "requirements-ocr.txt",
    # Required runtime reference tables
    "reference/bioab_gene_state_rs_rates.tsv",
    "reference/bioab_state_stratified_rs_rates.tsv",
    "reference/bioab_genotype_risk_summary.tsv",
    "reference/new_agent_rule_priors.tsv",
    "reference/combination_therapy_priors.tsv",
    # Documentation
    "docs/NEW_AGENT_EXTENSION.md",
    "docs/COMBINATION_THERAPY_EXTENSION.md",
    "docs/DATABASE_MONITORING.md",
    "docs/BIOAB_IMPROVEMENT.md",
    "docs/REPORT_INTERPRETATION.md",
    "docs/THERAPY_CANDIDATE_GUIDANCE.md",
    # Run scripts
    "run_example.sh",
    "run_example.ps1",
    "run_new_agents.sh",
    "run_new_agents.ps1",
    "run_combination_therapy.sh",
    "run_combination_therapy.ps1",
    "run_daily_monitor.sh",
    "run_daily_monitor.ps1",
    "run_weekly_summary.sh",
    "run_weekly_summary.ps1",
    "run_monthly_update_review.sh",
    "run_monthly_update_review.ps1",
    "run_report_interpretation.sh",
    "run_report_interpretation.ps1",
    # Configs and CI
    "configs/database_monitor_config.json",
    ".github/workflows/database-monitor.yml",
    ".github/workflows/ci.yml",
    # Models
    "models/v2_imputed/imputation_dicts.pkl",
    "models/v2_imputed/v2_imputed_ciprofloxacin.joblib",
    "models/v2_imputed/v2_imputed_ceftazidime.joblib",
    "models/v2_imputed/v2_imputed_amikacin.joblib",
    "models/v2_imputed/v2_imputed_imipenem.joblib",
    "models/v2_imputed/v2_imputed_tobramycin.joblib",
    "models/v2_imputed/v2_imputed_levofloxacin.joblib",
    "models/v2_imputed/v2_imputed_tetracycline.joblib",
    "models/v2_imputed/v2_imputed_meropenem.joblib",
    "models/v2_imputed/v2_imputed_gentamicin.joblib",
    "models/v2_imputed/v2_imputed_ampicillin_sulbactam.joblib",
    "models/v2_meta/v2_meta_ciprofloxacin.joblib",
    "models/v2_meta/v2_meta_ceftazidime.joblib",
    "models/v2_meta/v2_meta_amikacin.joblib",
    "models/v2_meta/v2_meta_imipenem.joblib",
    "models/v2_meta/v2_meta_tobramycin.joblib",
    "models/v2_meta/v2_meta_levofloxacin.joblib",
    "models/v2_meta/v2_meta_tetracycline.joblib",
    "models/v2_meta/v2_meta_meropenem.joblib",
    "models/v2_meta/v2_meta_gentamicin.joblib",
    "models/v2_meta/v2_meta_ampicillin_sulbactam.joblib",
]

# Optional research-context files (not required for prediction)
OPTIONAL_RESEARCH_CONTEXT_FILES = [
    "reference/research_context/bioab_state_conditioned_forecast_2030.tsv",
    "reference/research_context/bioab_phase5_classification_results.tsv",
    "reference/research_context/bioab_shap_top_features.tsv",
]

# Required directories
REQUIRED_DIRS = [
    "tests",
    "reference/research_context",
]


def check_python() -> bool:
    version = sys.version_info
    ok = version >= (3, 8)
    print(f"Python: {version.major}.{version.minor}.{version.micro} [{'OK' if ok else 'FAIL'}]")
    return ok


def check_packages() -> bool:
    ok = True
    for package in REQUIRED_PACKAGES:
        found = importlib.util.find_spec(package) is not None
        print(f"Package {package}: {'OK' if found else 'MISSING'}")
        ok = ok and found
    return ok


def check_files() -> bool:
    ok = True
    for rel_path in REQUIRED_FILES:
        exists = (ROOT / rel_path).exists()
        print(f"File {rel_path}: {'OK' if exists else 'MISSING'}")
        ok = ok and exists
    return ok


def check_dirs() -> bool:
    ok = True
    for rel_path in REQUIRED_DIRS:
        exists = (ROOT / rel_path).is_dir()
        print(f"Dir  {rel_path}: {'OK' if exists else 'MISSING'}")
        ok = ok and exists
    return ok


def check_optional_research_context() -> bool:
    """Check optional research-context files (warn but don't fail)."""
    ok = True
    for rel_path in OPTIONAL_RESEARCH_CONTEXT_FILES:
        exists = (ROOT / rel_path).exists()
        status = "OK" if exists else "OPTIONAL (not found)"
        print(f"File {rel_path}: {status}")
    return ok  # Always returns True — these are optional


def check_syntax() -> bool:
    ok = True
    for script in ["predict_amr.py", "monitor_databases.py", "interpret_microbiology_report.py", "verify_install.py"]:
        target = ROOT / script
        try:
            py_compile.compile(str(target), doraise=True)
        except Exception as exc:
            print(f"Syntax {script}: FAIL ({exc})")
            ok = False
        else:
            print(f"Syntax {script}: OK")
    return ok


def main() -> int:
    checks = [
        check_python(),
        check_files(),
        check_dirs(),
        check_syntax(),
        check_packages(),
    ]
    # Report optional research-context files (informational, does not affect pass/fail)
    check_optional_research_context()

    if all(checks):
        print("Verification result: PASS")
        print("You can run: python predict_amr.py --input sample_input.csv --output sample_predictions.csv")
        print("Bio-ab demo: python predict_amr.py --input sample_with_genomics.csv --output sample_predictions_bioab.csv --bioab-context")
        print("New-agent demo: python predict_amr.py --input sample_new_agents.csv --output sample_new_agent_predictions.csv --bioab-context --new-agents")
        print("Combination-therapy demo: python predict_amr.py --input sample_combination_therapy.csv --output sample_combo_predictions.csv --bioab-context --combination-therapy")
        print("Report interpretation demo: python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo")
        print("Database monitor demo: python monitor_databases.py --mode daily --no-network")
        print("Test suite: python -m pytest tests/ -v")
        return 0
    print("Verification result: INCOMPLETE")
    print("Install missing packages with: pip install -r requirements.txt")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
