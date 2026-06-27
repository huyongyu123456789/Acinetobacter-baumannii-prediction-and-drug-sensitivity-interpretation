"""Shared fixtures and imports for the A. baumannii AMR prediction tool test suite."""

from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

import pandas as pd
import pytest

# Ensure the prediction_tool root is on sys.path so we can import predict_amr
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
# Also ensure the tests directory itself is on the path for direct imports
sys.path.insert(0, str(ROOT / "tests"))


def _python_executable() -> str:
    """Return a real Python executable, including embedded Python layouts."""
    candidate = Path(sys.executable)
    if candidate.is_file():
        return str(candidate)

    for name in ("python.exe", "python"):
        nested = candidate / name
        if nested.is_file():
            return str(nested)

    for name in ("python", "python3"):
        resolved = shutil.which(name)
        if resolved:
            return resolved

    raise RuntimeError(f"Could not resolve Python executable from {sys.executable!r}")


PYTHON_EXE = _python_executable()

# Import predict_amr module for direct function testing
import predict_amr

# Re-export commonly used constants and functions for test imports
ANTIBIOTICS = predict_amr.ANTIBIOTICS
AB_DISPLAY = predict_amr.AB_DISPLAY
TOP_COUNTRIES = predict_amr.TOP_COUNTRIES
infer_gene_state = predict_amr.infer_gene_state
infer_genotype = predict_amr.infer_genotype
normalize_genotype = predict_amr.normalize_genotype
find_gene_present = predict_amr.find_gene_present
find_any_marker = predict_amr.find_any_marker
assess_new_agent = predict_amr.assess_new_agent
assess_combination_therapy = predict_amr.assess_combination_therapy
get_bioab_prior = predict_amr.get_bioab_prior
load_bioab_context = predict_amr.load_bioab_context
COMBINATION_THERAPY_ORDER = predict_amr.COMBINATION_THERAPY_ORDER
NEW_AGENT_ORDER = predict_amr.NEW_AGENT_ORDER
BIOAB_SUPPORTED_CONTEXT_AB = predict_amr.BIOAB_SUPPORTED_CONTEXT_AB


@pytest.fixture
def tool_root():
    """Path to the prediction tool root directory."""
    return ROOT


@pytest.fixture
def sample_input_df():
    """Load the metadata-only sample input."""
    return pd.read_csv(ROOT / "sample_input.csv")


@pytest.fixture
def sample_genomics_df():
    """Load the Bio-ab genomics sample input."""
    return pd.read_csv(ROOT / "sample_with_genomics.csv")


@pytest.fixture
def sample_new_agents_df():
    """Load the new-agents sample input."""
    return pd.read_csv(ROOT / "sample_new_agents.csv")


@pytest.fixture
def sample_combo_df():
    """Load the combination-therapy sample input."""
    return pd.read_csv(ROOT / "sample_combination_therapy.csv")


@pytest.fixture
def reference_dir():
    """Path to the reference directory."""
    return ROOT / "reference"


@pytest.fixture
def bioab_context(reference_dir):
    """Load Bio-ab context tables."""
    return load_bioab_context(reference_dir)


@pytest.fixture
def run_predict(tmp_path, monkeypatch):
    """Run predict_amr quickly in-process and return (exit_code, stdout, output_path).

    The first v1.2.0 test suite used subprocess for every prediction test. That
    repeatedly started Python and reloaded all XGBoost joblib files, making CI very
    slow. This fixture exercises the same prediction function in-process, captures
    stdout/stderr, and benefits from predict_amr's model cache.

    Set AMR_TEST_SUBPROCESS=1 to force subprocess-style CLI smoke testing.
    """
    import contextlib
    import io
    import subprocess

    def _parse_extra_args(extra_args):
        opts = {
            "model_version": "v2_imputed",
            "models_dir": str(ROOT / "models"),
            "threshold": 0.5,
            "add_mdr": True,
            "verbose": False,
            "bioab_context": False,
            "bioab_weight": 0.25,
            "reference_dir": str(ROOT / "reference"),
            "new_agents": False,
            "new_agent_threshold": None,
            "combination_therapy": False,
            "combination_therapy_threshold": None,
        }
        args = list(extra_args or [])
        i = 0
        while i < len(args):
            a = args[i]
            if a in {"--model", "-m"}:
                i += 1; opts["model_version"] = args[i]
            elif a == "--models-dir":
                i += 1; opts["models_dir"] = args[i]
            elif a in {"--threshold", "-t"}:
                i += 1; opts["threshold"] = float(args[i])
            elif a == "--no-mdr":
                opts["add_mdr"] = False
            elif a == "--bioab-context":
                opts["bioab_context"] = True
            elif a == "--bioab-weight":
                i += 1; opts["bioab_weight"] = float(args[i])
            elif a == "--reference-dir":
                i += 1; opts["reference_dir"] = args[i]
            elif a == "--new-agents":
                opts["new_agents"] = True
            elif a == "--new-agent-threshold":
                i += 1; opts["new_agent_threshold"] = float(args[i])
            elif a == "--combination-therapy":
                opts["combination_therapy"] = True
            elif a == "--combination-therapy-threshold":
                i += 1; opts["combination_therapy_threshold"] = float(args[i])
            elif a in {"--verbose", "-v"}:
                opts["verbose"] = True
            else:
                raise ValueError(f"Unsupported test argument: {a}")
            i += 1
        return opts

    def _validate_cli_ranges(opts):
        checks = [
            ("--threshold", opts["threshold"]),
            ("--bioab-weight", opts["bioab_weight"]),
            ("--new-agent-threshold", opts["new_agent_threshold"]),
            ("--combination-therapy-threshold", opts["combination_therapy_threshold"]),
        ]
        for name, value in checks:
            if value is not None and not 0 <= value <= 1:
                return f"[ERROR] {name} must be between 0 and 1, got {value}"
        return None

    def _run(input_path, extra_args=None, output_name="output.csv"):
        output_path = tmp_path / output_name

        if os.environ.get("AMR_TEST_SUBPROCESS") == "1":
            cmd = [PYTHON_EXE, str(ROOT / "predict_amr.py"),
                   "--input", str(input_path),
                   "--output", str(output_path)]
            if extra_args:
                cmd.extend(extra_args)
            result = subprocess.run(cmd, capture_output=True, text=True, cwd=str(ROOT))
            return result.returncode, result.stdout + result.stderr, output_path

        opts = _parse_extra_args(extra_args)
        range_error = _validate_cli_ranges(opts)
        if range_error:
            return 2, range_error, output_path

        stdout = io.StringIO()
        stderr = io.StringIO()
        exit_code = 0
        with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
            try:
                predict_amr.run_prediction(
                    input_path=str(input_path),
                    output_path=str(output_path),
                    **opts,
                )
            except SystemExit as exc:
                exit_code = int(exc.code or 0)
        return exit_code, stdout.getvalue() + stderr.getvalue(), output_path

    return _run


@pytest.fixture
def run_monitor(tmp_path):
    """Helper to run monitor_databases.py as a subprocess and return (exit_code, stdout)."""
    import subprocess

    def _run(extra_args=None):
        cmd = [PYTHON_EXE, str(ROOT / "monitor_databases.py")]
        if extra_args:
            cmd.extend(extra_args)
        result = subprocess.run(cmd, capture_output=True, text=True, cwd=str(ROOT))
        return result.returncode, result.stdout + result.stderr

    return _run


@pytest.fixture
def make_csv(tmp_path):
    """Helper to create a temporary CSV file from a DataFrame or dict."""
    def _make(data, name="test_input.csv"):
        path = tmp_path / name
        if isinstance(data, pd.DataFrame):
            data.to_csv(path, index=False)
        elif isinstance(data, dict):
            pd.DataFrame(data).to_csv(path, index=False)
        return path
    return _make
