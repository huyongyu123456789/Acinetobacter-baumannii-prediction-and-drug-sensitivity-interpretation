"""Tests for output schema in predict_amr.py."""

from __future__ import annotations

import pandas as pd
import pytest
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import predict_amr
from predict_amr import ANTIBIOTICS
ROOT = Path(__file__).resolve().parent.parent

pytestmark = [pytest.mark.slow, pytest.mark.integration]


class TestMetadataOnlyOutput:
    """Tests for metadata-only output schema."""

    def test_metadata_only_column_count(self, run_predict, sample_input_df, make_csv):
        """Metadata-only output should have expected columns."""
        path = make_csv(sample_input_df, "input.csv")
        exit_code, _, out_path = run_predict(path)
        assert exit_code == 0
        df = pd.read_csv(out_path)
        # 5 metadata + 10 antibiotics * 3 (prob, pred, class) + 4 explanation + 2 MDR = 41
        # But with auto-generated sample_id, metadata = sample_id, country, year, source, host = 5
        # 10 * 3 = 30, + 4 explanation, + 2 MDR = 41
        assert len(df.columns) == 41

    def test_core_antibiotic_columns_present(self, run_predict, sample_input_df, make_csv):
        """All 10 antibiotics should have prob, pred, class columns."""
        path = make_csv(sample_input_df, "input.csv")
        exit_code, _, out_path = run_predict(path)
        assert exit_code == 0
        df = pd.read_csv(out_path)
        for ab in ANTIBIOTICS:
            assert f"{ab}_prob" in df.columns
            assert f"{ab}_pred" in df.columns
            assert f"{ab}_class" in df.columns

    def test_explanation_columns_present(self, run_predict, sample_input_df, make_csv):
        """Explanation fields should be present in every output."""
        path = make_csv(sample_input_df, "input.csv")
        exit_code, _, out_path = run_predict(path)
        assert exit_code == 0
        df = pd.read_csv(out_path)
        assert "confidence_level" in df.columns
        assert "top_driver" in df.columns
        assert "interpretation_note" in df.columns
        assert "bias_flag" in df.columns

    def test_mdr_columns_present(self, run_predict, sample_input_df, make_csv):
        """MDR classification columns should be present by default."""
        path = make_csv(sample_input_df, "input.csv")
        exit_code, _, out_path = run_predict(path)
        assert exit_code == 0
        df = pd.read_csv(out_path)
        assert "n_resistant" in df.columns
        assert "mdr_class" in df.columns

    def test_mdr_columns_absent_with_no_mdr(self, run_predict, sample_input_df, make_csv):
        """MDR classification columns should be absent with --no-mdr."""
        path = make_csv(sample_input_df, "input.csv")
        exit_code, _, out_path = run_predict(path, ["--no-mdr"])
        assert exit_code == 0
        df = pd.read_csv(out_path)
        assert "n_resistant" not in df.columns
        assert "mdr_class" not in df.columns


class TestBioabContextOutput:
    """Tests for Bio-ab context output schema."""

    def test_bioab_context_columns_present(self, run_predict, sample_genomics_df, make_csv):
        """Bio-ab context output should have bioab_* columns."""
        path = make_csv(sample_genomics_df, "input.csv")
        exit_code, _, out_path = run_predict(path, ["--bioab-context"])
        assert exit_code == 0
        df = pd.read_csv(out_path)
        assert "bioab_genotype" in df.columns
        assert "bioab_gene_state" in df.columns
        assert "bioab_state" in df.columns
        assert "bioab_mean_total_score" in df.columns
        assert "bioab_risk_category" in df.columns
        # Base prob and bioab prior for supported antibiotics
        for ab in ["ciprofloxacin", "ceftazidime", "amikacin", "imipenem", "meropenem"]:
            assert f"{ab}_base_prob" in df.columns
            assert f"{ab}_bioab_prior" in df.columns


class TestNewAgentsOutput:
    """Tests for new-agents output schema."""

    def test_new_agent_columns_present(self, run_predict, sample_new_agents_df, make_csv):
        """New-agent output should have rule_* columns for 8 agents."""
        path = make_csv(sample_new_agents_df, "input.csv")
        exit_code, _, out_path = run_predict(path, ["--new-agents"])
        assert exit_code == 0
        df = pd.read_csv(out_path)
        from predict_amr import NEW_AGENT_ORDER
        for agent in NEW_AGENT_ORDER:
            assert f"{agent}_rule_prob" in df.columns
            assert f"{agent}_rule_pred" in df.columns
            assert f"{agent}_rule_class" in df.columns
            assert f"{agent}_rule_evidence" in df.columns
            assert f"{agent}_rule_reason" in df.columns


class TestCombinationTherapyOutput:
    """Tests for combination-therapy output schema."""

    def test_combo_columns_present(self, run_predict, sample_combo_df, make_csv):
        """Combination-therapy output should have combo_* columns for 8 combos."""
        path = make_csv(sample_combo_df, "input.csv")
        exit_code, _, out_path = run_predict(path, ["--combination-therapy"])
        assert exit_code == 0
        df = pd.read_csv(out_path)
        from predict_amr import COMBINATION_THERAPY_ORDER
        for combo_id in COMBINATION_THERAPY_ORDER:
            assert f"{combo_id}_combo_prob" in df.columns
            assert f"{combo_id}_combo_pred" in df.columns
            assert f"{combo_id}_combo_class" in df.columns
            assert f"{combo_id}_combo_evidence" in df.columns
            assert f"{combo_id}_combo_reason" in df.columns

    def test_combo_column_count(self, run_predict, sample_combo_df, make_csv):
        """Combination-therapy should add 40 columns (8 combos * 5)."""
        path = make_csv(sample_combo_df, "input.csv")
        # Run without combo first
        exit_code, _, out_path_no_combo = run_predict(path, output_name="no_combo.csv")
        assert exit_code == 0
        df_no = pd.read_csv(out_path_no_combo)
        # Run with combo
        exit_code, _, out_path_combo = run_predict(path, ["--combination-therapy"], output_name="with_combo.csv")
        assert exit_code == 0
        df_combo = pd.read_csv(out_path_combo)
        combo_cols = [c for c in df_combo.columns if c.endswith("_combo_prob") or c.endswith("_combo_pred")
                      or c.endswith("_combo_class") or c.endswith("_combo_evidence") or c.endswith("_combo_reason")]
        assert len(combo_cols) == 40


class TestAllModesOutput:
    """Tests for all modes combined."""

    def test_all_modes_work_together(self, run_predict, sample_new_agents_df, make_csv):
        """All three layers should work together."""
        path = make_csv(sample_new_agents_df, "input.csv")
        exit_code, _, out_path = run_predict(path, ["--bioab-context", "--new-agents", "--combination-therapy"])
        assert exit_code == 0
        df = pd.read_csv(out_path)
        # Should have all column types
        assert "bioab_genotype" in df.columns
        assert "cefiderocol_rule_prob" in df.columns
        assert "sul_col_combo_prob" in df.columns
        assert "confidence_level" in df.columns

    def test_output_row_count_matches_input(self, run_predict, sample_input_df, make_csv):
        """Output row count should match input row count."""
        path = make_csv(sample_input_df, "input.csv")
        exit_code, _, out_path = run_predict(path)
        assert exit_code == 0
        df = pd.read_csv(out_path)
        assert len(df) == len(sample_input_df)
