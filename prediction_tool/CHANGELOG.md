# Changelog

## v1.1.0 - Database monitoring and model update review edition

- Added `monitor_databases.py` support for `--mode daily`, `--mode weekly`, `--mode monthly`, and `--mode auto`.
- Daily monitoring now checks NCBI, BV-BRC, CARD latest, PubMLST profiles, AMRFinderPlus version, and BacWGSTdb status/signatures.
- Weekly mode now creates cadence summaries for new *A. baumannii* genome counts, AST phenotype proxy counts, PubMLST profile/ST counts, CARD changes, and AMRFinderPlus changes.
- Monthly mode and trigger evaluation now stage a manual model-update review queue when thresholds are reached.
- Added trigger thresholds: ≥100 newly observed *A. baumannii* genomes, ≥30 newly observed AST phenotype proxy records, CARD latest-data change, or AMRFinderPlus version/database change.
- Added `run_weekly_summary.sh/.ps1` and `run_monthly_update_review.sh/.ps1`.
- Updated GitHub Actions workflow to use cadence-aware `--mode auto`.
- Model retraining and model-file replacement remain disabled by default and require manual review.


## v1.3.0 — Daily Public Database Monitor

- Added `monitor_databases.py` for daily monitoring of BV-BRC, NCBI Pathogen Detection / NDARO-related resources, PubMLST, CARD, AMRFinderPlus, and BacWGSTdb.
- Added `configs/database_monitor_config.json` with configurable source endpoints and update policy.
- Added JSON and Markdown report generation under `reports/`.
- Added `update_queue/latest_update_queue.json` generation for staged model-improvement workflows.
- Added optional AMRFinderPlus local version check and optional `--update-amrfinder` database update command.
- Added scheduling helpers: `run_daily_monitor.sh`, `run_daily_monitor.ps1`, and `.github/workflows/database-monitor.yml`.
- Added `docs/DATABASE_MONITORING.md` explaining database monitoring, daily scheduling, and safe staged self-update logic.

Important: this version detects and stages public-database changes. It does not automatically retrain models or replace model binaries because public repositories may contain duplicate isolates, metadata gaps, breakpoint inconsistencies, and ontology/API changes.


## v1.1.0-bioab-context — 2026-06-27

- Added optional Bio-ab contextual calibration with `--bioab-context`.
- Added `--bioab-weight` and `--reference-dir` options.
- Added support for optional genotype/state columns:
  - `carbapenemase_genotype`
  - `bioab_gene_state`
  - `bioab_state`
  - `blaOXA_23`, `blaNDM`, `blaOXA_24`, `blaOXA_58`
- Added Bio-ab-derived reference tables under `reference/`.
- Added `sample_with_genomics.csv`.
- Updated README, Quickstart, Model Card, run scripts, and verification checks.
- Preserved all original pretrained XGBoost model binaries without retraining.

## v1.2.0 — New/Secondary Agent Rule Extension

- Added optional `--new-agents` output layer for newer or commonly discussed CRAB reserve/secondary agents.
- Added rule-based risk outputs for cefiderocol, sulbactam-durlobactam, tigecycline, minocycline, colistin, cefepime, eravacycline, and plazomicin.
- Added `sample_new_agents.csv` with optional marker columns such as `tetB`, `adeB`, `armA`, `pmrB_mut`, `lpxC`, `blaPER`, and `blaADC`.
- Added `reference/new_agent_rule_priors.tsv` documenting baseline risks and evidence sources.
- Added `docs/NEW_AGENT_EXTENSION.md` explaining the distinction between trained XGBoost models and exploratory rule-based outputs.

Important: the new-agent columns are not retrained XGBoost models. They are labelled as rule-based exploratory risk estimates and should not be treated as clinical susceptibility calls.
