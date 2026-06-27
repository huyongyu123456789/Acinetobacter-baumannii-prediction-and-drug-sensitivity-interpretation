"""Tests for combination-therapy exploratory layer in predict_amr.py."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from predict_amr import assess_combination_therapy, COMBINATION_THERAPY_ORDER


def _make_core_probs(amp_sul=0.5, meropenem=0.5):
    """Create a core_probs dict for a single row."""
    return {"ampicillin_sulbactam": amp_sul, "meropenem": meropenem}


def _make_new_agent_probs(**overrides):
    """Create a new_agent_probs dict with defaults."""
    defaults = {
        "cefiderocol": 0.22,
        "sulbactam_durlobactam": 0.05,
        "tigecycline": 0.045,
        "minocycline": 0.592,
        "colistin": 0.15,
        "cefepime": 0.846,
        "eravacycline": 0.15,
        "plazomicin": 0.30,
    }
    defaults.update(overrides)
    return defaults


@pytest.mark.slow
@pytest.mark.integration
class TestCombinationOutput:
    """Tests for combination-therapy output structure."""

    def test_all_combos_produce_5_columns(self, run_predict, sample_combo_df, make_csv):
        """All 8 combinations should produce 5 output columns each."""
        path = make_csv(sample_combo_df, "input.csv")
        exit_code, _, out_path = run_predict(path, ["--combination-therapy"])
        assert exit_code == 0
        df = pd.read_csv(out_path)
        for combo_id in COMBINATION_THERAPY_ORDER:
            assert f"{combo_id}_combo_prob" in df.columns
            assert f"{combo_id}_combo_pred" in df.columns
            assert f"{combo_id}_combo_class" in df.columns
            assert f"{combo_id}_combo_evidence" in df.columns
            assert f"{combo_id}_combo_reason" in df.columns

    def test_combo_works_without_new_agents(self, run_predict, sample_combo_df, make_csv):
        """Combination-therapy should work without --new-agents flag."""
        path = make_csv(sample_combo_df, "input.csv")
        exit_code, _, out_path = run_predict(path, ["--combination-therapy"])
        assert exit_code == 0
        df = pd.read_csv(out_path)
        # Combo columns should be present
        assert "sul_col_combo_prob" in df.columns
        # New-agent columns should NOT be present
        assert "cefiderocol_rule_prob" not in df.columns


class TestBlissBase:
    """Tests for Bliss-independence base calculation."""

    def test_bliss_base_no_markers(self):
        """Base combination resistance should equal r_A * r_B with no markers."""
        row = pd.Series({"carbapenemase_genotype": "No_acquired_CP"})
        core_probs = _make_core_probs(amp_sul=0.8, meropenem=0.7)
        new_agent_probs = _make_new_agent_probs(colistin=0.2)
        # sul_col: sulbactam (0.8) * colistin (0.2) = 0.16, then no_cp adjusts sulbactam x0.6
        prob, evidence, reason = assess_combination_therapy(row, "sul_col", core_probs, new_agent_probs, 0.5)
        # Base = 0.8 * 0.2 = 0.16, then no_cp x0.6 = 0.096
        assert abs(prob - 0.096) < 0.01
        assert "no acquired carbapenemase" in reason.lower()


class TestMarkerAdjustments:
    """Tests for marker-based adjustments."""

    def test_mbl_adjusts_cefiderocol_upward(self):
        """MBL marker should adjust cefiderocol-containing combos upward."""
        row_mbl = pd.Series({"carbapenemase_genotype": "NDM"})
        row_no_mbl = pd.Series({"carbapenemase_genotype": "No_acquired_CP"})
        core_probs = _make_core_probs()
        new_agent_probs = _make_new_agent_probs(cefiderocol=0.3, colistin=0.2)
        prob_mbl, _, _ = assess_combination_therapy(row_mbl, "fdc_col", core_probs, new_agent_probs, 0.5)
        prob_no_mbl, _, _ = assess_combination_therapy(row_no_mbl, "fdc_col", core_probs, new_agent_probs, 0.5)
        # MBL should increase the combo resistance (cefiderocol x1.15)
        # But no_cp also adjusts... let's use a neutral genotype instead
        row_neutral = pd.Series({})  # no genotype, no markers
        prob_neutral, _, _ = assess_combination_therapy(row_neutral, "fdc_col", core_probs, new_agent_probs, 0.5)
        assert prob_mbl > prob_neutral, f"MBL ({prob_mbl}) should be > neutral ({prob_neutral})"

    def test_mbl_adjusts_suldur_strongly_upward(self):
        """MBL marker should adjust sulbactam-durlobactam-containing combos strongly upward."""
        row_mbl = pd.Series({"carbapenemase_genotype": "NDM"})
        row_neutral = pd.Series({})
        core_probs = _make_core_probs()
        new_agent_probs = _make_new_agent_probs(sulbactam_durlobactam=0.1, colistin=0.2)
        prob_mbl, _, reason_mbl = assess_combination_therapy(row_mbl, "suldur_col", core_probs, new_agent_probs, 0.5)
        prob_neutral, _, _ = assess_combination_therapy(row_neutral, "suldur_col", core_probs, new_agent_probs, 0.5)
        assert prob_mbl > prob_neutral * 1.5, f"MBL ({prob_mbl}) should be >> neutral ({prob_neutral})"
        assert "MBL" in reason_mbl

    def test_oxa_adjusts_suldur_downward(self):
        """OXA marker should adjust sulbactam-durlobactam-containing combos downward (durlobactam restores)."""
        row_oxa = pd.Series({"carbapenemase_genotype": "OXA-23"})
        row_neutral = pd.Series({})
        core_probs = _make_core_probs()
        new_agent_probs = _make_new_agent_probs(sulbactam_durlobactam=0.5, colistin=0.2)
        prob_oxa, _, reason_oxa = assess_combination_therapy(row_oxa, "suldur_col", core_probs, new_agent_probs, 0.5)
        prob_neutral, _, _ = assess_combination_therapy(row_neutral, "suldur_col", core_probs, new_agent_probs, 0.5)
        assert prob_oxa < prob_neutral, f"OXA ({prob_oxa}) should be < neutral ({prob_neutral})"
        assert "durlobactam" in reason_oxa.lower() or "OXA" in reason_oxa

    def test_colistin_marker_adjusts_upward(self):
        """Colistin resistance marker should adjust colistin-containing combos strongly upward."""
        row_col = pd.Series({"carbapenemase_genotype": "No_acquired_CP", "lpxC": 1})
        row_no = pd.Series({"carbapenemase_genotype": "No_acquired_CP"})
        core_probs = _make_core_probs(amp_sul=0.5)
        new_agent_probs = _make_new_agent_probs(colistin=0.15)
        prob_col, _, reason_col = assess_combination_therapy(row_col, "sul_col", core_probs, new_agent_probs, 0.5)
        prob_no, _, _ = assess_combination_therapy(row_no, "sul_col", core_probs, new_agent_probs, 0.5)
        assert prob_col > prob_no * 2, f"Colistin marker ({prob_col}) should be >> no marker ({prob_no})"
        assert "colistin" in reason_col.lower()

    def test_tetx_adjusts_tigecycline_upward(self):
        """tetX marker should adjust tigecycline-containing combos upward."""
        row_tetx = pd.Series({"carbapenemase_genotype": "No_acquired_CP", "tetX": 1})
        row_no = pd.Series({"carbapenemase_genotype": "No_acquired_CP"})
        core_probs = _make_core_probs()
        new_agent_probs = _make_new_agent_probs(tigecycline=0.045, colistin=0.15)
        prob_tetx, _, reason_tetx = assess_combination_therapy(row_tetx, "tgc_col", core_probs, new_agent_probs, 0.5)
        prob_no, _, _ = assess_combination_therapy(row_no, "tgc_col", core_probs, new_agent_probs, 0.5)
        # tetX doubles the base, but clamp may limit the ratio
        assert prob_tetx > prob_no, f"tetX ({prob_tetx}) should be > no marker ({prob_no})"
        assert "tetX" in reason_tetx

    def test_no_cp_adjusts_sulbactam_downward(self):
        """No acquired carbapenemase should adjust sulbactam-containing combos downward vs OXA-positive."""
        row_no_cp = pd.Series({"carbapenemase_genotype": "No_acquired_CP"})
        row_oxa = pd.Series({"carbapenemase_genotype": "OXA-23"})
        core_probs = _make_core_probs(amp_sul=0.8)
        new_agent_probs = _make_new_agent_probs(colistin=0.2)
        prob_no_cp, _, reason_no_cp = assess_combination_therapy(row_no_cp, "sul_col", core_probs, new_agent_probs, 0.5)
        prob_oxa, _, _ = assess_combination_therapy(row_oxa, "sul_col", core_probs, new_agent_probs, 0.5)
        # No_cp adjusts sulbactam x0.6; OXA adjusts sulbactam x1.2
        assert prob_no_cp < prob_oxa, f"No_cp ({prob_no_cp}) should be < OXA ({prob_oxa})"
        assert "no acquired carbapenemase" in reason_no_cp.lower()
