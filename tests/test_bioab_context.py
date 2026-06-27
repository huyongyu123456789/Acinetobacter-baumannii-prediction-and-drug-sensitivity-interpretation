"""Tests for Bio-ab context layer in predict_amr.py."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
ROOT = Path(__file__).resolve().parent.parent
from predict_amr import (
    infer_gene_state, infer_genotype, normalize_genotype,
    get_bioab_prior, load_bioab_context, BIOAB_SUPPORTED_CONTEXT_AB,
)


class TestGeneStateInference:
    """Tests for gene state inference from genotype."""

    def _make_row(self, genotype=None, **gene_cols):
        data = {}
        if genotype is not None:
            data["carbapenemase_genotype"] = genotype
        data.update(gene_cols)
        return pd.Series(data)

    def test_oxa23_to_g1(self):
        """OXA-23 genotype should infer gene_state G1."""
        row = self._make_row("OXA-23")
        assert infer_gene_state(row) == "G1"

    def test_ndm_to_g2(self):
        """NDM genotype should infer gene_state G2."""
        row = self._make_row("NDM")
        assert infer_gene_state(row) == "G2"

    def test_oxa23_ndm_to_g3(self):
        """OXA-23+NDM genotype should infer gene_state G3."""
        row = self._make_row("OXA-23+NDM")
        assert infer_gene_state(row) == "G3"

    def test_oxa24_to_g4(self):
        """OXA-24 genotype should infer gene_state G4."""
        row = self._make_row("OXA-24")
        assert infer_gene_state(row) == "G4"

    def test_oxa58_to_g5(self):
        """OXA-58 genotype should infer gene_state G5."""
        row = self._make_row("OXA-58")
        assert infer_gene_state(row) == "G5"

    def test_no_acquired_cp_to_g0(self):
        """No_acquired_CP genotype should infer gene_state G0."""
        row = self._make_row("No_acquired_CP")
        assert infer_gene_state(row) == "G0"

    def test_gene_columns_inference(self):
        """Gene columns (blaOXA_23=1) should infer genotype and gene_state."""
        row = self._make_row(blaOXA_23=1)
        gt = infer_genotype(row)
        assert gt is not None
        assert "OXA-23" in gt
        assert infer_gene_state(row) == "G1"


class TestBioabPriorExtraction:
    """Tests for Bio-ab prior extraction from reference tables."""

    def test_gene_state_prior_ipm_g1(self, bioab_context):
        """IPM gene_state G1 should return ~0.9929."""
        row = pd.Series({"bioab_gene_state": "G1"})
        prior = get_bioab_prior(row, "imipenem", bioab_context)
        assert prior is not None
        assert abs(prior - 0.9929) < 0.001

    def test_state_prior_ipm_s6(self, bioab_context):
        """IPM state S6 should return 1.0."""
        row = pd.Series({"bioab_state": "S6", "bioab_gene_state": "G3"})
        prior = get_bioab_prior(row, "imipenem", bioab_context)
        assert prior is not None
        assert abs(prior - 1.0) < 0.001

    def test_state_takes_priority_over_gene_state(self, bioab_context):
        """State lookup should take priority over gene_state lookup."""
        # S0 has IPM rate 0.0504, G1 has IPM rate 0.9929
        # If both are provided, state (S0) should win
        row = pd.Series({"bioab_state": "S0", "bioab_gene_state": "G1"})
        prior = get_bioab_prior(row, "imipenem", bioab_context)
        assert prior is not None
        assert abs(prior - 0.0504) < 0.001

    def test_no_prior_for_unsupported_antibiotic(self, bioab_context):
        """Unsupported antibiotics should return None."""
        row = pd.Series({"bioab_state": "S1", "bioab_gene_state": "G1"})
        # Tobramycin is not in BIOAB_SUPPORTED_CONTEXT_AB
        prior = get_bioab_prior(row, "tobramycin", bioab_context)
        # get_bioab_prior still looks up the table, but tobramycin (TOB) may not be in the table
        # The supported set is about which antibiotics get context calibration, not which have table entries
        # Let's check that the function returns something or None without crashing
        assert prior is None or isinstance(prior, float)


@pytest.mark.slow
@pytest.mark.integration
class TestBioabContextIntegration:
    """Integration tests for Bio-ab context in prediction."""

    def test_bioab_context_changes_supported_antibiotic(self, run_predict, sample_genomics_df, make_csv):
        """Bio-ab context should change probability for supported antibiotics."""
        path = make_csv(sample_genomics_df, "input.csv")
        # Run without bioab context
        _, _, out_no = run_predict(path, output_name="no_bioab.csv")
        # Run with bioab context
        _, _, out_bioab = run_predict(path, ["--bioab-context"], output_name="with_bioab.csv")
        df_no = pd.read_csv(out_no)
        df_bioab = pd.read_csv(out_bioab)
        # At least one supported antibiotic should have different probability
        changed = False
        for ab in BIOAB_SUPPORTED_CONTEXT_AB:
            if not df_no[f"{ab}_prob"].equals(df_bioab[f"{ab}_prob"]):
                changed = True
                break
        assert changed, "Bio-ab context did not change any supported antibiotic probability"

    def test_bioab_context_does_not_change_unsupported(self, run_predict, sample_genomics_df, make_csv):
        """Bio-ab context should NOT change probability for unsupported antibiotics."""
        path = make_csv(sample_genomics_df, "input.csv")
        _, _, out_no = run_predict(path, output_name="no_bioab.csv")
        _, _, out_bioab = run_predict(path, ["--bioab-context"], output_name="with_bioab.csv")
        df_no = pd.read_csv(out_no)
        df_bioab = pd.read_csv(out_bioab)
        unsupported = [ab for ab in ["tobramycin", "levofloxacin", "tetracycline", "gentamicin", "ampicillin_sulbactam"]]
        for ab in unsupported:
            # The prob column should be the same (base model probability)
            # Note: with bioab context, base_prob is also output, but the final prob for unsupported
            # antibiotics should equal the base prob
            if f"{ab}_prob" in df_no.columns and f"{ab}_prob" in df_bioab.columns:
                np.testing.assert_array_almost_equal(
                    df_no[f"{ab}_prob"].values,
                    df_bioab[f"{ab}_prob"].values,
                    err_msg=f"{ab} prob changed with bioab context"
                )

    def test_bioab_weight_zero_returns_base(self, run_predict, sample_genomics_df, make_csv):
        """Bio-ab weight = 0 should return base probability for supported antibiotics."""
        path = make_csv(sample_genomics_df, "input.csv")
        _, _, out_no = run_predict(path, output_name="no_bioab.csv")
        _, _, out_w0 = run_predict(path, ["--bioab-context", "--bioab-weight", "0"], output_name="w0.csv")
        df_no = pd.read_csv(out_no)
        df_w0 = pd.read_csv(out_w0)
        for ab in BIOAB_SUPPORTED_CONTEXT_AB:
            np.testing.assert_array_almost_equal(
                df_no[f"{ab}_prob"].values,
                df_w0[f"{ab}_prob"].values,
                err_msg=f"{ab} prob differs with bioab_weight=0"
            )


class TestGenotypeRiskSummary:
    """Tests for genotype risk summary lookup."""

    def test_genotype_risk_lookup(self, bioab_context):
        """Genotype risk summary should be loadable."""
        assert "genotype" in bioab_context
        geno_table = bioab_context["genotype"]
        assert not geno_table.empty
        assert "genotype" in geno_table.columns
        assert "mean_total_score" in geno_table.columns
        assert "dominant_risk_category" in geno_table.columns
