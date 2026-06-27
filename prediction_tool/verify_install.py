#!/usr/bin/env python3
"""Verify the A. baumannii AMR prediction tool installation."""

from __future__ import annotations

import importlib.util
import py_compile
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent
REQUIRED_PACKAGES = ["pandas", "numpy", "joblib", "xgboost", "sklearn"]
REQUIRED_FILES = [
    "predict_amr.py",
    "sample_input.csv",
    "requirements.txt",
    "sample_with_genomics.csv",
    "sample_new_agents.csv",
    "reference/bioab_gene_state_rs_rates.tsv",
    "reference/bioab_state_stratified_rs_rates.tsv",
    "reference/bioab_genotype_risk_summary.tsv",
    "reference/bioab_phase5_classification_results.tsv",
    "reference/bioab_shap_top_features.tsv",
    "reference/new_agent_rule_priors.tsv",
    "docs/NEW_AGENT_EXTENSION.md",
    "run_new_agents.sh",
    "run_new_agents.ps1",
    ".github/workflows/database-monitor.yml",
    "run_daily_monitor.ps1",
    "run_daily_monitor.sh",
    "run_monthly_update_review.sh",
    "run_monthly_update_review.ps1",
    "run_weekly_summary.sh",
    "run_weekly_summary.ps1",
    "docs/DATABASE_MONITORING.md",
    "configs/database_monitor_config.json",
    "monitor_databases.py",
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


def check_syntax() -> bool:
    ok = True
    for script in ["predict_amr.py", "monitor_databases.py"]:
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
        check_syntax(),
        check_packages(),
    ]
    if all(checks):
        print("Verification result: PASS")
        print("You can run: python predict_amr.py --input sample_input.csv --output sample_predictions.csv")
        print("New-agent demo: python predict_amr.py --input sample_new_agents.csv --output sample_new_agent_predictions.csv --bioab-context --new-agents")
        print("Database monitor demo: python monitor_databases.py --mode daily --no-network")
        print("Weekly summary demo: python monitor_databases.py --mode weekly --no-network")
        print("Monthly review demo: python monitor_databases.py --mode monthly --no-network")
        return 0
    print("Verification result: INCOMPLETE")
    print("Install missing packages with: pip install -r requirements.txt")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
