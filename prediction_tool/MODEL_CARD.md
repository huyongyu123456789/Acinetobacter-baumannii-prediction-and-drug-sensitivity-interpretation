# Model Card

## Model Summary

This package contains pretrained XGBoost classifiers for predicting antimicrobial resistance in Acinetobacter baumannii across 10 antibiotics.

## Included Model Families

- `v2_imputed`: metadata plus OXA-23, OXA-58, and NDM probability imputation. This is the default model.
- `v2_meta`: metadata-only model.

## Inputs

Required metadata:

- country
- collection_year
- isolation_source
- host

Optional assembly metadata:

- genome_quality
- gc_content
- genome_length
- contigs

## Outputs

For each antibiotic, the tool emits:

- resistance probability
- binary prediction using the configured threshold
- R/S class label

The tool can also emit MDR/XDR/PDR classification derived from the 10 binary antibiotic predictions.

## Reported Performance From Source Package

The supplied source package reports:

- `v2_imputed` mean AUC: 0.9034
- `v2_meta` mean AUC: 0.8884

These values are copied from the supplied `model_performance_summary.json`; no retraining was performed during this optimization.

## Limitations

The training data came from BV-BRC and PubMLST public datasets. These datasets may overrepresent surveillance, hospital, and research isolates. Predictions should be interpreted as decision support only and should not replace phenotypic susceptibility testing or local clinical guidance.

## Provenance

This optimized package reorganizes supplied artifacts from the user-provided zip dated 2026-06-08. Model files were copied without modification.
