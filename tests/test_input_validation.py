"""Tests for input validation in predict_amr.py."""

from __future__ import annotations

import pandas as pd
import pytest
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
ROOT = Path(__file__).resolve().parent.parent


class TestMissingColumns:
    """Tests for missing required columns."""

    def test_missing_host_column(self, run_predict, make_csv):
        """Missing required column (host) should error with exit 1."""
        df = pd.DataFrame({
            "country": ["USA"],
            "collection_year": [2020],
            "isolation_source": ["blood"],
        })
        path = make_csv(df, "missing_host.csv")
        exit_code, output, _ = run_predict(path)
        assert exit_code == 1
        assert "Missing required columns" in output
        assert "host" in output

    def test_missing_country_column(self, run_predict, make_csv):
        """Missing required column (country) should error with exit 1."""
        df = pd.DataFrame({
            "collection_year": [2020],
            "isolation_source": ["blood"],
            "host": ["human"],
        })
        path = make_csv(df, "missing_country.csv")
        exit_code, output, _ = run_predict(path)
        assert exit_code == 1
        assert "Missing required columns" in output
        assert "country" in output


class TestEmptyAndNonexistentFiles:
    """Tests for empty and nonexistent input files."""

    def test_empty_file(self, run_predict, tmp_path):
        """Empty file should error with exit 1."""
        path = tmp_path / "empty.csv"
        path.write_text("")
        exit_code, output, _ = run_predict(path)
        assert exit_code == 1
        assert "Cannot read input file" in output or "empty" in output.lower()

    def test_nonexistent_file(self, run_predict, tmp_path):
        """Nonexistent file should error with exit 1."""
        path = tmp_path / "nonexistent.csv"
        exit_code, output, _ = run_predict(path)
        assert exit_code == 1
        assert "Cannot read input file" in output


@pytest.mark.slow
@pytest.mark.integration
class TestNaNAndEmptyValues:
    """Tests for NaN and empty string handling."""

    def test_nan_country_warning(self, run_predict, make_csv):
        """NaN country should produce a warning but prediction should proceed."""
        df = pd.DataFrame({
            "country": [None, "USA"],
            "collection_year": [2020, 2021],
            "isolation_source": ["blood", "urine"],
            "host": ["human", "human"],
        })
        path = make_csv(df, "nan_country.csv")
        exit_code, output, _ = run_predict(path)
        assert exit_code == 0
        assert "missing/empty country" in output

    def test_empty_string_country_warning(self, run_predict, make_csv):
        """Empty string country should produce a warning but prediction should proceed."""
        df = pd.DataFrame({
            "country": ["", "USA"],
            "collection_year": [2020, 2021],
            "isolation_source": ["blood", "urine"],
            "host": ["human", "human"],
        })
        path = make_csv(df, "empty_country.csv")
        exit_code, output, _ = run_predict(path)
        assert exit_code == 0
        assert "missing/empty country" in output

    def test_unknown_country_warning(self, run_predict, make_csv):
        """Unknown country should produce a warning but prediction should proceed."""
        df = pd.DataFrame({
            "country": ["Atlantis"],
            "collection_year": [2020],
            "isolation_source": ["blood"],
            "host": ["human"],
        })
        path = make_csv(df, "unknown_country.csv")
        exit_code, output, _ = run_predict(path)
        assert exit_code == 0
        assert "Unknown countries" in output

    def test_nan_collection_year_warning(self, run_predict, make_csv):
        """NaN collection_year should produce a warning and use median."""
        df = pd.DataFrame({
            "country": ["USA"],
            "collection_year": [None],
            "isolation_source": ["blood"],
            "host": ["human"],
        })
        path = make_csv(df, "nan_year.csv")
        exit_code, output, _ = run_predict(path)
        assert exit_code == 0
        assert "missing/invalid collection_year" in output

    def test_year_out_of_range_warning(self, run_predict, make_csv):
        """Year outside 1990-2030 should produce a warning."""
        df = pd.DataFrame({
            "country": ["USA"],
            "collection_year": [1985],
            "isolation_source": ["blood"],
            "host": ["human"],
        })
        path = make_csv(df, "old_year.csv")
        exit_code, output, _ = run_predict(path)
        assert exit_code == 0
        assert "outside expected range" in output


@pytest.mark.slow
@pytest.mark.integration
class TestDuplicateAndAllNaN:
    """Tests for duplicate sample_id and all-NaN rows."""

    def test_duplicate_sample_id_warning(self, run_predict, make_csv):
        """Duplicate sample_id should produce a warning."""
        df = pd.DataFrame({
            "sample_id": ["DUP_001", "DUP_001", "UNIQUE_001"],
            "country": ["USA", "China", "India"],
            "collection_year": [2020, 2021, 2022],
            "isolation_source": ["blood", "urine", "wound"],
            "host": ["human", "human", "human"],
        })
        path = make_csv(df, "dup_id.csv")
        exit_code, output, _ = run_predict(path)
        assert exit_code == 0
        assert "duplicate sample_id" in output

    def test_all_nan_row_skipped(self, run_predict, make_csv):
        """All-NaN row (country, year, source, host all missing) should be skipped."""
        df = pd.DataFrame({
            "country": [None, "USA"],
            "collection_year": [None, 2020],
            "isolation_source": [None, "blood"],
            "host": [None, "human"],
        })
        path = make_csv(df, "all_nan.csv")
        exit_code, output, out_path = run_predict(path)
        assert exit_code == 0
        assert "all required fields missing" in output
        # Only 1 valid row should remain
        result = pd.read_csv(out_path)
        assert len(result) == 1


@pytest.mark.slow
@pytest.mark.integration
class TestThresholdValidation:
    """Tests for threshold range validation."""

    def test_threshold_too_high(self, run_predict, sample_input_df, make_csv):
        """Threshold > 1 should error with exit 2."""
        path = make_csv(sample_input_df, "input.csv")
        exit_code, output, _ = run_predict(path, ["--threshold", "1.5"])
        assert exit_code == 2
        assert "threshold" in output.lower()

    def test_threshold_negative(self, run_predict, sample_input_df, make_csv):
        """Threshold < 0 should error with exit 2."""
        path = make_csv(sample_input_df, "input.csv")
        exit_code, output, _ = run_predict(path, ["--threshold", "-0.1"])
        assert exit_code == 2
        assert "threshold" in output.lower()

    def test_valid_threshold(self, run_predict, sample_input_df, make_csv):
        """Valid threshold should succeed with exit 0."""
        path = make_csv(sample_input_df, "input.csv")
        exit_code, output, _ = run_predict(path, ["--threshold", "0.6"])
        assert exit_code == 0


@pytest.mark.slow
@pytest.mark.integration
class TestValidInput:
    """Tests for valid minimal input."""

    def test_valid_minimal_input(self, run_predict, sample_input_df, make_csv):
        """Valid minimal input should succeed with exit 0."""
        path = make_csv(sample_input_df, "input.csv")
        exit_code, output, _ = run_predict(path)
        assert exit_code == 0
        assert "PREDICTION SUMMARY" in output
