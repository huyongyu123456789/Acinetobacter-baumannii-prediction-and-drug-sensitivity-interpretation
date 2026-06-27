# *Acinetobacter baumannii* AMR Prediction Tool

A command-line machine-learning tool for predicting antimicrobial resistance in *Acinetobacter baumannii* isolates using isolate metadata and pretrained XGBoost models.

## New in v1.1.0: Bio-ab Context Layer

This release adds an optional **Bio-ab contextual calibration layer** based on the user's `F:\Bio-ab` public-database analysis outputs. The original pretrained XGBoost models are retained; the new layer can use optional genotype/state columns to contextualize predictions for five antibiotics that had Bio-ab state-stratified R/S evidence:

- ciprofloxacin / CIP
- ceftazidime / CAZ
- amikacin / AMK
- imipenem / IPM
- meropenem / MEM

The contextual layer uses Bio-ab reference tables copied into `reference/`, including gene-state R/S rates, state-stratified R/S rates, genotype risk summaries, model-comparison results, 2030 phenotype forecasts, and SHAP top features.

**Important:** this is a contextual post-model calibration layer, not a newly retrained model. It is intended to improve biological interpretability and allow users to incorporate carbapenemase/genotype information when available.



## New in v1.2.0: New/Secondary Agent Rule Extension

This release adds an optional `--new-agents` layer for commonly discussed newer or secondary treatment options in carbapenem-resistant *A. baumannii* research:

- cefiderocol / FDC
- sulbactam-durlobactam / SUL_DUR
- tigecycline / TGC
- minocycline / MIN
- colistin / COL
- cefepime / FEP
- eravacycline / ERV
- plazomicin / PLZ

These outputs are **not newly trained XGBoost models** because the package does not include sufficient labelled AST data for these agents. Instead, the tool appends clearly labelled rule-based columns:

- `*_rule_prob`
- `*_rule_pred`
- `*_rule_class`
- `*_rule_evidence`
- `*_rule_reason`

Bio-ab secondary AST priors are used where available: tigecycline, minocycline, colistin, and cefepime. Cefiderocol, sulbactam-durlobactam, eravacycline, and plazomicin are included as exploratory marker-adjusted risk estimates only.


## New in v1.3.0: Daily Public Database Monitor

This release adds a staged public-database monitoring framework. The tool can now check upstream changes in BV-BRC, NCBI Pathogen Detection / NDARO-related resources, PubMLST, CARD, AMRFinderPlus, and BacWGSTdb, then write update reports and an update queue for controlled model improvement.

Run once:

```bash
python monitor_databases.py --config configs/database_monitor_config.json --output-dir reports --queue-dir update_queue
```

Dry-run without web access:

```bash
python monitor_databases.py --no-network
```

Daily scheduling helpers are included:

- `run_daily_monitor.sh`
- `run_daily_monitor.ps1`
- `.github/workflows/database-monitor.yml`

The monitor does **not** automatically replace model binaries. It detects changed sources, records signatures, prepares `update_queue/latest_update_queue.json`, and leaves retraining/model promotion for manual review.

## What Is Included

- `predict_amr.py`: command-line prediction entrypoint.
- `models/v2_imputed/`: recommended pretrained models using metadata plus OXA/NDM probability imputation.
- `models/v2_meta/`: metadata-only pretrained models.
- `reference/`: Bio-ab-derived public-database reference tables.
- `sample_input.csv`: metadata-only example input.
- `sample_with_genomics.csv`: example input with Bio-ab genotype/state columns.
- `sample_new_agents.csv`: example input for the optional `--new-agents` rule layer.
- `docs/BIOAB_IMPROVEMENT.md`: details of the Bio-ab integration.
- `docs/NEW_AGENT_EXTENSION.md`: details of the new/secondary-agent rule extension.
- `monitor_databases.py`: daily public-database monitor and update-queue generator.
- `configs/database_monitor_config.json`: configurable source list for BV-BRC, NCBI, PubMLST, CARD, AMRFinderPlus, and BacWGSTdb.
- `docs/DATABASE_MONITORING.md`: monitoring, scheduling, and staged self-update workflow.
- `verify_install.py`: installation and package-integrity check.
- `run_example.ps1` and `run_example.sh`: sample commands for Windows PowerShell and Unix shells.
- `run_new_agents.ps1` and `run_new_agents.sh`: sample commands for new/secondary-agent outputs.
- `run_daily_monitor.ps1` and `run_daily_monitor.sh`: sample commands for daily database monitoring.

## Install

Use Python 3.8 or newer.

```bash
pip install -r requirements.txt
```

## Verify

```bash
python verify_install.py
```

## Basic Metadata-Only Prediction

```bash
python predict_amr.py --input sample_input.csv --output sample_predictions.csv
```

## Bio-ab Contextual Prediction

Use this when your input includes carbapenemase genotype, Bio-ab state, Bio-ab gene state, or simple gene presence/absence columns.

```bash
python predict_amr.py \
  --input sample_with_genomics.csv \
  --output sample_predictions_bioab.csv \
  --bioab-context
```

You can change the contextual prior weight:

```bash
python predict_amr.py \
  --input sample_with_genomics.csv \
  --output sample_predictions_bioab_w035.csv \
  --bioab-context \
  --bioab-weight 0.35
```

## New/Secondary Agent Demo

```bash
python predict_amr.py \
  --input sample_new_agents.csv \
  --output sample_predictions_new_agents.csv \
  --bioab-context \
  --new-agents
```

The `--new-agents` flag can also be combined with metadata-only or Bio-ab contextual prediction.

## Required Input Columns

The input CSV must include:

- `country`
- `collection_year`
- `isolation_source`
- `host`

Optional metadata columns:

- `sample_id`
- `genome_quality`
- `gc_content`
- `genome_length`
- `contigs`

Optional Bio-ab contextual columns:

- `carbapenemase_genotype`, for example `OXA-23`, `OXA-23+NDM`, `OXA-24`, `OXA-58`, `No_acquired_CP`
- `bioab_gene_state`, for example `G0` to `G5`
- `bioab_state`, for example `S0`, `S1`, `S2`, `S4`, `S5`, `S6`, `S8`, `OXA24_only`, `OXA58_only`
- gene presence/absence columns such as `blaOXA_23`, `blaNDM`, `blaOXA_24`, `blaOXA_58`
- optional new-agent marker columns such as `tetB`, `tet39`, `tetX`, `adeB`, `adeJ`, `adeH`, `armA`, `rmtB`, `pmrA_mut`, `pmrB_mut`, `lpxA`, `lpxC`, `lpxD`, `blaPER`, `blaADC`

If `bioab_gene_state` is absent, the tool attempts to infer it from `carbapenemase_genotype` or gene columns.

## Output

The output CSV includes probability, binary prediction, and R/S class columns for 10 antibiotics:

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

When Bio-ab context is enabled, the output additionally includes:

- `bioab_genotype`
- `bioab_gene_state`
- `bioab_state`
- `bioab_mean_total_score`
- `bioab_risk_category`
- `*_base_prob`
- `*_bioab_prior`
- final `*_prob` after contextual calibration

When `--new-agents` is enabled, the output additionally includes rule-based exploratory columns for cefiderocol, sulbactam-durlobactam, tigecycline, minocycline, colistin, cefepime, eravacycline, and plazomicin. These columns are not included in MDR/XDR/PDR classification.

When MDR classification is enabled, the output also includes `n_resistant` and `mdr_class`.

## Model Choice

`v2_imputed` is the default and recommended model for metadata-only use. Use `v2_meta` when you want predictions without OXA/NDM imputation features.

## Clinical Caution

This is a research prediction tool trained and contextualized using public surveillance and research data. New-agent outputs are rule-based exploratory risk estimates, not clinical AST predictions. Database-monitor outputs are update triggers and do not automatically retrain or replace model binaries. The tool does not replace local susceptibility testing, clinician judgment, stewardship guidance, or hospital antibiograms.

## Version 1.1 Database Monitoring and Model Update Review

This version implements a safer public-database update strategy:

- **Daily monitoring:** NCBI, BV-BRC, CARD latest, PubMLST profiles, AMRFinderPlus version, and BacWGSTdb status are checked for count, version, signature, or endpoint changes.
- **Weekly summary:** the program summarizes newly observed *A. baumannii* genomes, AST phenotype proxy records, PubMLST profile/ST changes, CARD changes, and AMRFinderPlus changes.
- **Monthly or trigger-based model-update review:** a manual update-review queue is created only when configured thresholds are reached, such as ≥100 new *A. baumannii* genomes, ≥30 new AST phenotype proxy records, CARD change, or AMRFinderPlus change.

The tool does **not** automatically retrain or replace model binaries. Public AMR data must be manually checked for species identity, duplicate isolates, AST interpretation, breakpoint source, MLST scheme changes, and AMR ontology changes before model replacement.

Run examples:

```bash
python monitor_databases.py --mode daily
python monitor_databases.py --mode weekly
python monitor_databases.py --mode monthly
```
