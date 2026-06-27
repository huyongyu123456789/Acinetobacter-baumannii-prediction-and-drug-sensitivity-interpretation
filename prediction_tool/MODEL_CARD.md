# Model Card

## Model Summary

This package contains pretrained XGBoost classifiers for predicting antimicrobial resistance in *Acinetobacter baumannii* across 10 antibiotics. Version 1.1.0 added an optional Bio-ab contextual calibration layer derived from the user's `F:\Bio-ab` public-database analysis outputs. Version 1.2.0 adds optional rule-based exploratory outputs for newer or secondary agents.

## Included Model Families

- `v2_imputed`: metadata plus OXA-23, OXA-58, and NDM probability imputation. This remains the default model.
- `v2_meta`: metadata-only model.
- `Bio-ab contextual layer`: optional post-model calibration using Bio-ab gene-state and state-stratified R/S rates. This is not a separately retrained model family.
- `new/secondary agent rule layer`: optional `--new-agents` outputs for agents without supplied pretrained model binaries. This layer is not a machine-learning model.

## Core Antibiotics With Pretrained XGBoost Models

- ciprofloxacin
- ceftazidime
- amikacin
- imipenem
- tobramycin
- levofloxacin
- tetracycline
- meropenem
- gentamicin
- ampicillin_sulbactam

## Optional New/Secondary Agents

The following agents can be appended with `--new-agents`:

- cefiderocol / FDC
- sulbactam-durlobactam / SUL_DUR
- tigecycline / TGC
- minocycline / MIN
- colistin / COL
- cefepime / FEP
- eravacycline / ERV
- plazomicin / PLZ

These outputs are named `*_rule_prob`, `*_rule_pred`, `*_rule_class`, `*_rule_evidence`, and `*_rule_reason`. They are not calibrated AST probabilities and should be treated as exploratory resistance-risk flags.

Bio-ab secondary AST priors are included for tigecycline, minocycline, colistin, and cefepime. Cefiderocol, sulbactam-durlobactam, eravacycline, and plazomicin use rule-only marker-adjusted priors because the package does not contain sufficient labelled AST data for these agents.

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

Optional Bio-ab contextual fields:

- carbapenemase_genotype
- bioab_gene_state
- bioab_state
- blaOXA_23
- blaNDM
- blaOXA_24
- blaOXA_58

Optional new-agent marker fields include:

- tetB, tet39, tetX
- adeB, adeJ, adeH
- armA, rmtA, rmtB, rmtC, rmtD, rmtF
- pmrA_mut, pmrB_mut, lpxA, lpxC, lpxD
- blaPER, blaADC, blaTEM, blaCARB

## Outputs

For each core antibiotic, the tool emits:

- resistance probability
- binary prediction using the configured threshold
- R/S class label

When Bio-ab context is enabled, the tool additionally reports original base probabilities, Bio-ab contextual priors, inferred genotype/state columns, Bio-ab risk score, and Bio-ab risk category.

When `--new-agents` is enabled, the tool appends rule-based new/secondary-agent risk columns. These columns are not included in MDR/XDR/PDR classification.

## Reported Performance From Source Package

The supplied source package reports:

- `v2_imputed` mean AUC: 0.9034
- `v2_meta` mean AUC: 0.8884

The Bio-ab analysis tables also report high internal performance for several genotype-informed models, including XGBoost AUCs of 0.9938 for imipenem, 0.9884 for meropenem, 0.9804 for ciprofloxacin, 0.9457 for amikacin, and 0.9849 for ceftazidime in the Bio-ab phase 5 analysis. These values come from the local Bio-ab results and are included as reference evidence, not as proof of external clinical validity.

## Limitations

The training and contextual reference data came from public datasets and Bio-ab analyses. These data may overrepresent surveillance, hospital, resistant, or research isolates. Predictions should be interpreted as decision-support evidence only and should not replace phenotypic susceptibility testing or local clinical guidance.

The new/secondary-agent layer is intentionally conservative and labelled as rule-based. It should not be presented as model validation, external AST prediction, or a treatment recommendation.

## Provenance

- Original pretrained model files: copied from the user-provided optimized prediction-tool zip.
- Bio-ab reference tables: derived from `F:\Bio-ab\01_Data_Tables_Analysis\data`.
- Model binaries were copied without retraining.
- `predict_amr.py` was updated to version 1.2.0 with optional Bio-ab contextual calibration and new/secondary-agent rule outputs.

## Public database monitoring

Version 1.3 includes a monitoring framework for BV-BRC, NCBI Pathogen Detection / NDARO-related resources, PubMLST, CARD, AMRFinderPlus, and BacWGSTdb. This framework is intended to detect upstream database changes and prepare an update queue. It is not a clinical validation layer and does not automatically retrain or promote models.

Model replacement remains a controlled process requiring data cleaning, phenotype harmonisation, AMR re-annotation, MLST assignment, feature-table rebuilding, external validation, calibration review, and manual approval.

## Database Update Governance

Starting from v1.4, public database updates are handled by a cadence-aware monitor. Daily database checks and weekly summaries are allowed, but model binaries are not automatically retrained or replaced. Retraining is staged only through a manual update-review queue when configured thresholds are reached or key reference databases such as CARD or AMRFinderPlus change. This protects the model from uncontrolled drift caused by duplicated isolates, mixed AST standards, changing breakpoints, species recoding, or AMR ontology changes.

