"""Tests for model loading and prediction in predict_amr.py."""

from __future__ import annotations

import os
import pickle
import joblib
import numpy as np
import pandas as pd
import pytest
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import predict_amr
from predict_amr import ANTIBIOTICS, TOP_COUNTRIES
ROOT = Path(__file__).resolve().parent.parent

pytestmark = [pytest.mark.slow, pytest.mark.integration]


MODEL_DIRS = {
    "v2_imputed": ROOT / "models" / "v2_imputed",
    "v2_meta": ROOT / "models" / "v2_meta",
}


class TestModelLoading:
    """Tests that all model files load correctly."""

    @pytest.mark.parametrize("model_version", ["v2_imputed", "v2_meta"])
    def test_all_models_load(self, model_version):
        """All 10 models for each version should load without error."""
        model_dir = MODEL_DIRS[model_version]
        for ab in ANTIBIOTICS:
            path = model_dir / f"{model_version}_{ab}.joblib"
            assert path.exists(), f"Model file missing: {path}"
            model = joblib.load(path)
            assert model is not None

    def test_imputation_dicts_load(self):
        """imputation_dicts.pkl should load correctly."""
        path = ROOT / "models" / "v2_imputed" / "imputation_dicts.pkl"
        assert path.exists()
        with open(path, "rb") as f:
            imp = pickle.load(f)
        assert "cy" in imp
        assert "c" in imp
        assert "cont" in imp
        assert "global" in imp
        assert "continent_map" in imp


class TestFeatureCounts:
    """Tests for model feature counts."""

    def test_v2_imputed_feature_count(self):
        """v2_imputed models should have 39 features."""
        model = joblib.load(MODEL_DIRS["v2_imputed"] / "v2_imputed_imipenem.joblib")
        feature_names = model.get_booster().feature_names
        assert len(feature_names) == 39

    def test_v2_meta_feature_count(self):
        """v2_meta models should have 36 features."""
        model = joblib.load(MODEL_DIRS["v2_meta"] / "v2_meta_imipenem.joblib")
        feature_names = model.get_booster().feature_names
        assert len(feature_names) == 36

    def test_v2_imputed_has_oxa_ndm_features(self):
        """v2_imputed models should include OXA23_prob, OXA58_prob, NDM_prob."""
        model = joblib.load(MODEL_DIRS["v2_imputed"] / "v2_imputed_imipenem.joblib")
        feature_names = model.get_booster().feature_names
        assert "OXA23_prob" in feature_names
        assert "OXA58_prob" in feature_names
        assert "NDM_prob" in feature_names

    def test_v2_meta_no_oxa_ndm_features(self):
        """v2_meta models should NOT include OXA/NDM probability features."""
        model = joblib.load(MODEL_DIRS["v2_meta"] / "v2_meta_imipenem.joblib")
        feature_names = model.get_booster().feature_names
        assert "OXA23_prob" not in feature_names
        assert "NDM_prob" not in feature_names


class TestPredictionBehavior:
    """Tests for prediction behavior."""

    def test_predictions_in_valid_range(self, run_predict, sample_input_df, make_csv):
        """All predictions should be in [0, 1]."""
        path = make_csv(sample_input_df, "input.csv")
        exit_code, _, out_path = run_predict(path)
        assert exit_code == 0
        df = pd.read_csv(out_path)
        for ab in ANTIBIOTICS:
            probs = df[f"{ab}_prob"]
            assert probs.min() >= 0.0, f"{ab}_prob has values < 0"
            assert probs.max() <= 1.0, f"{ab}_prob has values > 1"

    def test_predictions_change_with_country(self, run_predict, make_csv):
        """Predictions should change when country changes (geography signal)."""
        df_china = pd.DataFrame({
            "country": ["China"] * 5,
            "collection_year": [2020] * 5,
            "isolation_source": ["blood"] * 5,
            "host": ["human"] * 5,
        })
        df_usa = pd.DataFrame({
            "country": ["USA"] * 5,
            "collection_year": [2020] * 5,
            "isolation_source": ["blood"] * 5,
            "host": ["human"] * 5,
        })
        path_china = make_csv(df_china, "china.csv")
        path_usa = make_csv(df_usa, "usa.csv")
        _, _, out_china = run_predict(path_china, output_name="china_out.csv")
        _, _, out_usa = run_predict(path_usa, output_name="usa_out.csv")
        china_df = pd.read_csv(out_china)
        usa_df = pd.read_csv(out_usa)
        # At least one antibiotic should have different mean probability
        diffs = [abs(china_df[f"{ab}_prob"].mean() - usa_df[f"{ab}_prob"].mean())
                 for ab in ANTIBIOTICS]
        assert max(diffs) > 0.01, "No prediction difference between China and USA"

    def test_predictions_change_with_year(self, run_predict, make_csv):
        """Predictions should change when year changes (temporal signal)."""
        df_old = pd.DataFrame({
            "country": ["USA"] * 5,
            "collection_year": [2000] * 5,
            "isolation_source": ["blood"] * 5,
            "host": ["human"] * 5,
        })
        df_new = pd.DataFrame({
            "country": ["USA"] * 5,
            "collection_year": [2024] * 5,
            "isolation_source": ["blood"] * 5,
            "host": ["human"] * 5,
        })
        path_old = make_csv(df_old, "old.csv")
        path_new = make_csv(df_new, "new.csv")
        _, _, out_old = run_predict(path_old, output_name="old_out.csv")
        _, _, out_new = run_predict(path_new, output_name="new_out.csv")
        old_df = pd.read_csv(out_old)
        new_df = pd.read_csv(out_new)
        diffs = [abs(old_df[f"{ab}_prob"].mean() - new_df[f"{ab}_prob"].mean())
                 for ab in ANTIBIOTICS]
        assert max(diffs) > 0.01, "No prediction difference between 2000 and 2024"

    def test_pred_class_consistency(self, run_predict, sample_input_df, make_csv):
        """pred should be 1 when prob > threshold and 0 otherwise."""
        path = make_csv(sample_input_df, "input.csv")
        exit_code, _, out_path = run_predict(path)
        assert exit_code == 0
        df = pd.read_csv(out_path)
        for ab in ANTIBIOTICS:
            for _, row in df.iterrows():
                prob = row[f"{ab}_prob"]
                pred = row[f"{ab}_pred"]
                cls = row[f"{ab}_class"]
                if prob > 0.5:
                    assert pred == 1, f"{ab}: prob={prob} but pred={pred}"
                    assert cls == "R"
                else:
                    assert pred == 0, f"{ab}: prob={prob} but pred={pred}"
                    assert cls == "S"
