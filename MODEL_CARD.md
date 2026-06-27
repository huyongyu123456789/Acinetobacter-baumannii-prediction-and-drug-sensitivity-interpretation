# Model Card

## Model Summary

This package contains pretrained XGBoost classifiers for predicting antimicrobial resistance in *Acinetobacter baumannii* across 10 antibiotics. **Version 1.5.1** is the current public release, adding standardized explanation fields, a combination-therapy exploratory layer, comprehensive tests with CI, and reference-table reorganization. Version 1.1.0 was the previous stable baseline.

## Included Model Families

- `v2_imputed`: metadata plus OXA-23, OXA-58, and NDM probability imputation. This is the default model.
- `v2_meta`: metadata-only model.
- `Bio-ab contextual layer`: optional post-model calibration using Bio-ab gene-state and state-stratified R/S rates. This is not a separately retrained model family.
- `new/secondary agent rule layer`: optional `--new-agents` outputs for agents without supplied pretrained model binaries. This layer is not a machine-learning model.
- `combination-therapy exploratory layer`: optional `--combination-therapy` outputs for 8 guideline-based CRAB combinations. This layer is not a machine-learning model and does not claim synergy, FICI, time-kill, or PK/PD efficacy.

## Core Antibiotics With Pretrained XGBoost Models

- ciprofloxacin, ceftazidime, amikacin, imipenem, tobramycin, levofloxacin, tetracycline, meropenem, gentamicin, ampicillin_sulbactam

## Optional New/Secondary Agents

The following agents can be appended with `--new-agents`:

- cefiderocol / FDC, sulbactam-durlobactam / SUL_DUR, tigecycline / TGC, minocycline / MIN, colistin / COL, cefepime / FEP, eravacycline / ERV, plazomicin / PLZ

These outputs are named `*_rule_prob`, `*_rule_pred`, `*_rule_class`, `*_rule_evidence`, and `*_rule_reason`. They are not calibrated AST probabilities and should be treated as exploratory resistance-risk flags.

## Optional Combination-Therapy Outputs

The following combinations can be appended with `--combination-therapy`:

- sulbactam + colistin, cefiderocol + colistin, tigecycline + colistin, sulbactam + tigecycline, cefiderocol + sulbactam, meropenem + sulbactam, cefiderocol + tigecycline, sulbactam-durlobactam + colistin

These outputs are named `*_combo_prob`, `*_combo_pred`, `*_combo_class`, `*_combo_evidence`, and `*_combo_reason`. They are exploratory combination resistance estimates using a Bliss-independence-inspired scoring model with marker adjustments. They are NOT synergy predictions, checkerboard/FICI results, time-kill results, PK/PD efficacy estimates, or clinical treatment recommendations.

## Standardized Explanation Fields

Every prediction output includes:

- `confidence_level`: high / medium / low (based on mean probability distance from threshold)
- `top_driver`: coarse category label (bioab_state / imputation / geography / metadata)
- `interpretation_note`: per-sample summary of the prediction pattern
- `bias_flag`: none / geography_dominant / temporal_dominant

These are informative heuristics, not SHAP values. The shipped models are metadata-only XGBoost without built-in SHAP.

## Inputs

Required metadata: `country`, `collection_year`, `isolation_source`, `host`

Optional assembly metadata: `genome_quality`, `gc_content`, `genome_length`, `contigs`

Optional Bio-ab contextual fields: `carbapenemase_genotype`, `bioab_gene_state`, `bioab_state`, `blaOXA_23`, `blaNDM`, `blaOXA_24`, `blaOXA_58`

Optional new-agent and combination-therapy marker fields: `tetB`, `tet39`, `tetX`, `adeB`, `adeJ`, `adeH`, `armA`, `rmtB`, `pmrA_mut`, `pmrB_mut`, `lpxA`, `lpxC`, `lpxD`, `blaPER`, `blaADC`

## Outputs

For each core antibiotic, the tool emits resistance probability, binary prediction, and R/S class label. When Bio-ab context is enabled, base probabilities and Bio-ab contextual priors are also reported. When `--new-agents` is enabled, rule-based new/secondary-agent risk columns are appended. When `--combination-therapy` is enabled, exploratory combination-therapy columns are appended. Standardized explanation fields are always included.

## Reported Performance From Source Package

- `v2_imputed` mean AUC: 0.9034
- `v2_meta` mean AUC: 0.8884

These are 5-fold stratified cross-validation AUC estimates from the original training data (BV-BRC, n=12,408). No external validation cohort was available. All results should be considered discovery-level findings pending prospective validation.

## Limitations

- The training and contextual reference data came from public datasets and Bio-ab analyses. These data may overrepresent surveillance, hospital, resistant, or research isolates.
- The new/secondary-agent layer is intentionally conservative and labelled as rule-based. It should not be presented as model validation, external AST prediction, or a treatment recommendation.
- The combination-therapy layer uses a Bliss-independence-inspired mathematical convenience, not a validated drug-interaction model. It should not be presented as synergy, FICI, time-kill, PK/PD, or clinical recommendation.
- Explanation fields are informative heuristics, not SHAP-based interpretability.
- No external validation (temporal, geographic, lineage-aware) has been performed. Reserved for v2.0.

## Provenance

- Original pretrained model files: retained unchanged from v1.1.
- Bio-ab reference tables: derived from `F:\Bio-ab\01_Data_Tables_Analysis\data`.
- Model binaries were not retrained in v1.5.1.
- `predict_amr.py` was updated to version 1.4.0 with standardized explanation fields, combination-therapy exploratory layer, hardened input validation, and reference-table reorganization.

## Public Database Monitoring

Version 1.5.1 includes a cadence-aware monitor for BV-BRC, NCBI Pathogen Detection / NDARO-related resources, PubMLST, CARD, AMRFinderPlus, and BacWGSTdb. Daily database checks and weekly summaries are allowed, but model binaries are not automatically retrained or replaced. Retraining is staged only through a manual update-review queue when configured thresholds are reached or key reference databases change.

## Database Update Governance

Public database updates are handled by a cadence-aware monitor. Model replacement remains a controlled process requiring data cleaning, phenotype harmonisation, AMR re-annotation, MLST assignment, feature-table rebuilding, external validation, calibration review, and manual approval.


## Report interpretation layer

Version 1.5.1 adds a research-use report interpretation layer that extracts AST entries from text/optional OCR, infers likely Bio-ab gene states from observed S/I/R phenotypes, generates model input, and writes a Chinese and English standalone interpretation reports. This layer is not a retrained model and does not provide molecular confirmation.
