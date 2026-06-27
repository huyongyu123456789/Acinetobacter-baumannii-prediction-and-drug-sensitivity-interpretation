# Bio-ab-Based Model Improvement Notes

## Purpose

The Bio-ab contextual calibration layer improves the original metadata-only prediction tool by adding an optional public-database contextual layer based on `F:\Bio-ab` analysis outputs. The goal is to make predictions more biologically interpretable when genotype, gene-state, or resistance-state information is available.

## Bio-ab Inputs Used

The following Bio-ab tables are incorporated as reference material:

**Required runtime tables** (in `reference/`):

- `bioab_gene_state_rs_rates.tsv`: antibiotic-specific R/S rates by gene state.
- `bioab_state_stratified_rs_rates.tsv`: antibiotic-specific R/S rates by Bio-ab state.
- `bioab_genotype_risk_summary.tsv`: summarized genotype risk scores.

**Optional research-context tables** (in `reference/research_context/`):

- `bioab_phase5_classification_results.tsv`: model comparison across antibiotics.
- `bioab_shap_top_features.tsv`: top SHAP features supporting biological interpretation.
- `bioab_state_conditioned_forecast_2030.tsv`: phenotype forecast reference.

These optional tables are not required for prediction and are included for research context only.

## What Changed

The pretrained XGBoost model files were not retrained or overwritten. Instead, `predict_amr.py` supports:

1. Optional `--bioab-context` mode.
2. Optional genotype/state input fields.
3. Bio-ab prior extraction from gene-state and state-stratified R/S rates.
4. Contextual probability calibration:

```text
final_probability = (1 - bioab_weight) × base_model_probability + bioab_weight × Bio-ab_contextual_prior
```

The default Bio-ab weight is `0.25`, which keeps the pretrained XGBoost prediction dominant while allowing high-confidence Bio-ab state evidence to influence the final estimate.

## Supported Bio-ab Context Antibiotics

The contextual layer is currently applied only to antibiotics with Bio-ab R/S state-rate tables:

- imipenem / IPM
- meropenem / MEM
- amikacin / AMK
- ceftazidime / CAZ
- ciprofloxacin / CIP

Other antibiotics are still predicted using the original pretrained model probabilities.

## Input Columns

Users may provide:

```text
carbapenemase_genotype
bioab_gene_state
bioab_state
blaOXA_23
blaNDM
blaOXA_24
blaOXA_58
```

If `bioab_gene_state` is missing, the tool attempts a conservative inference:

- no acquired carbapenemase: `G0`
- OXA-23 only: `G1`
- NDM only: `G2`
- OXA-23 + NDM: `G3`
- OXA-24: `G4`
- OXA-58: `G5`

## Interpretation

When `--bioab-context` is enabled, the output reports both the original model probability and the Bio-ab contextual prior. This allows users to distinguish the original metadata-based prediction from the public-database genotype/state adjustment.

## Limitations

This is a contextual enhancement, not a full retraining release. Public database evidence may be affected by sampling bias, uneven geographic representation, duplicated lineages, and heterogeneous AST methods. The tool remains for research use only.
