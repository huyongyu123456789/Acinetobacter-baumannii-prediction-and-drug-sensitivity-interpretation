"""Tests for new-agent rule layer in predict_amr.py."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from predict_amr import assess_new_agent, NEW_AGENT_ORDER


class TestBaselinePriors:
    """Tests for baseline priors without markers."""

    def _make_row(self, **kwargs):
        return pd.Series(kwargs)

    def test_tigecycline_baseline(self):
        """Tigecycline baseline should be ~0.045."""
        row = self._make_row(carbapenemase_genotype="No_acquired_CP")
        prob, evidence, reason = assess_new_agent(row, "tigecycline")
        assert abs(prob - 0.045) < 0.01

    def test_minocycline_baseline(self):
        """Minocycline baseline should be ~0.592."""
        row = self._make_row(carbapenemase_genotype="No_acquired_CP")
        prob, _, _ = assess_new_agent(row, "minocycline")
        assert abs(prob - 0.592) < 0.01

    def test_colistin_baseline(self):
        """Colistin baseline should be ~0.15."""
        row = self._make_row(carbapenemase_genotype="No_acquired_CP")
        prob, _, _ = assess_new_agent(row, "colistin")
        assert abs(prob - 0.15) < 0.01

    def test_cefepime_baseline(self):
        """Cefepime baseline with No_acquired_CP should be ~0.72 (reduced from 0.846 by no-CP rule)."""
        row = self._make_row(carbapenemase_genotype="No_acquired_CP")
        prob, _, _ = assess_new_agent(row, "cefepime")
        # The code reduces cefepime from 0.846 to 0.72 when no acquired carbapenemase
        assert abs(prob - 0.72) < 0.01

    def test_no_markers_returns_baseline(self):
        """No markers should return baseline priors for all agents."""
        row = self._make_row(carbapenemase_genotype="No_acquired_CP")
        for agent in NEW_AGENT_ORDER:
            prob, evidence, reason = assess_new_agent(row, agent)
            assert 0.01 <= prob <= 0.99
            assert "rule" in evidence or "Bio-ab" in evidence


class TestMarkerOverrides:
    """Tests for marker-based overrides."""

    def test_mbl_overrides_sulbactam_durlobactam(self):
        """MBL marker should override sulbactam-durlobactam to ~0.92."""
        row = pd.Series({"carbapenemase_genotype": "NDM"})
        prob, evidence, reason = assess_new_agent(row, "sulbactam_durlobactam")
        assert prob >= 0.90
        assert "MBL" in reason

    def test_tetx_overrides_tigecycline(self):
        """tetX marker should override tigecycline to ~0.85."""
        row = pd.Series({"carbapenemase_genotype": "No_acquired_CP", "tetX": 1})
        prob, evidence, reason = assess_new_agent(row, "tigecycline")
        assert prob >= 0.80
        assert "tetX" in reason

    def test_colistin_marker_overrides_colistin(self):
        """Colistin resistance marker should override colistin to ~0.82."""
        row = pd.Series({"carbapenemase_genotype": "No_acquired_CP", "lpxC": 1})
        prob, evidence, reason = assess_new_agent(row, "colistin")
        assert prob >= 0.78
        assert "colistin" in reason.lower() or "lpx" in reason.lower() or "pmr" in reason.lower()

    def test_arma_overrides_plazomicin(self):
        """armA marker should override plazomicin to ~0.88."""
        row = pd.Series({"carbapenemase_genotype": "No_acquired_CP", "armA": 1})
        prob, evidence, reason = assess_new_agent(row, "plazomicin")
        assert prob >= 0.85
        assert "armA" in reason or "methyltransferase" in reason


@pytest.mark.slow
@pytest.mark.integration
class TestNewAgentOutput:
    """Tests for new-agent output structure."""

    def test_all_agents_produce_5_columns(self, run_predict, sample_new_agents_df, make_csv):
        """All 8 agents should produce 5 output columns each."""
        path = make_csv(sample_new_agents_df, "input.csv")
        exit_code, _, out_path = run_predict(path, ["--new-agents"])
        assert exit_code == 0
        df = pd.read_csv(out_path)
        for agent in NEW_AGENT_ORDER:
            assert f"{agent}_rule_prob" in df.columns
            assert f"{agent}_rule_pred" in df.columns
            assert f"{agent}_rule_class" in df.columns
            assert f"{agent}_rule_evidence" in df.columns
            assert f"{agent}_rule_reason" in df.columns

    def test_new_agent_threshold_respected(self, run_predict, make_csv):
        """New-agent threshold should be respected."""
        df = pd.DataFrame({
            "country": ["USA"],
            "collection_year": [2020],
            "isolation_source": ["blood"],
            "host": ["human"],
            "carbapenemase_genotype": ["No_acquired_CP"],
        })
        path = make_csv(df, "input.csv")
        # Low threshold — minocycline (0.592) should be elevated
        _, _, out_low = run_predict(path, ["--new-agents", "--new-agent-threshold", "0.5"], output_name="low.csv")
        df_low = pd.read_csv(out_low)
        assert df_low["minocycline_rule_pred"].iloc[0] == 1
        # High threshold — minocycline (0.592) should not be elevated
        _, _, out_high = run_predict(path, ["--new-agents", "--new-agent-threshold", "0.7"], output_name="high.csv")
        df_high = pd.read_csv(out_high)
        assert df_high["minocycline_rule_pred"].iloc[0] == 0
