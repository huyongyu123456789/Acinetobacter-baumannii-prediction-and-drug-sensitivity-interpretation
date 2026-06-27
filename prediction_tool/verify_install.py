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
    target = ROOT / "predict_amr.py"
    try:
        py_compile.compile(str(target), doraise=True)
    except Exception as exc:
        print(f"Syntax predict_amr.py: FAIL ({exc})")
        return False
    print("Syntax predict_amr.py: OK")
    return True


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
        return 0
    print("Verification result: INCOMPLETE")
    print("Install missing packages with: pip install -r requirements.txt")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
