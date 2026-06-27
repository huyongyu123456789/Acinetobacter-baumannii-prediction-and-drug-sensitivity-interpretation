# Bio-ab-Based Model Improvement Notes

## Purpose

This v1.1.0 package improves the original metadata-only prediction tool by adding an optional public-database contextual layer based on `F:\Bio-ab` analysis outputs. The goal is to make the predictions more biologically interpretable when genotype, gene-state, or resistance-state information is available.

## Bio-ab Inputs Used

The following Bio-ab tables were incorporated as reference material:

- `phase5_classification_results.tsv`: model comparison across antibiotics.
- `phase5_shap_top_features.tsv`: top SHAP features supporting biological interpretation.
- `gene_state_rs_rates.tsv`: antibiotic-specific R/S rates by gene state.
- `state_stratified_rs_rates.tsv`: antibiotic-specific R/S rates by Bio-ab state.
- `genotype_risk_scores_full_v2.tsv`: summarized into `bioab_genotype_risk_summary.tsv`.
- `state_conditioned_phenotype_forecast_2030.tsv`: phenotype forecast reference.

## What Changed

The pretrained XGBoost model files were not retrained or overwritten. Instead, `predict_amr.py` now supports:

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

This version is a contextual enhancement, not a full retraining release. It should be described as `v1.1.0 Bio-ab contextual calibration` rather than a fully new model family. Public database evidence may be affected by sampling bias, uneven geographic representation, duplicated lineages, and heterogeneous AST methods. The tool remains for research use only.
