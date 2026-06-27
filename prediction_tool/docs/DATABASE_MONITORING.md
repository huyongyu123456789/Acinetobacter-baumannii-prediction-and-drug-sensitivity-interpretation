# Database Monitoring and Model-Update Policy

This repository uses a cadence-aware monitoring strategy for public *Acinetobacter baumannii* AMR resources.

## Policy implemented in Version 1.1

### Daily monitoring

The program checks the availability, version, count, or content signature of:

- NCBI Assembly / Pathogen Detection / NDARO-related resources
- BV-BRC genome and AMR phenotype endpoints
- CARD latest data and variants bundles
- PubMLST Pasteur and Oxford profile tables
- local AMRFinderPlus version/database signature
- BacWGSTdb page or interface status

Daily monitoring produces:

- `reports/latest_database_update_report.json`
- `reports/latest_database_update_report.md`
- `reports/latest_database_cadence_summary.json`
- `update_queue/latest_update_queue.json`

Run daily monitoring:

```bash
python monitor_databases.py --mode daily
```

### Weekly summary

Weekly mode compares the current run with the closest stored baseline run from the previous monitoring window. It summarizes:

- newly observed *A. baumannii* genome count;
- newly observed AST phenotype proxy count;
- newly observed PubMLST profile/ST records;
- CARD latest-data change status;
- AMRFinderPlus version/database change status;
- source warnings and endpoint failures.

Run weekly summary:

```bash
python monitor_databases.py --mode weekly
```

### Monthly or trigger-based model-update review

The model is not automatically retrained every day. A manual model-update review queue is created only when one of the following configured triggers is met:

- newly observed *A. baumannii* genomes ≥ 100;
- newly observed AST phenotype proxy records ≥ 30;
- CARD latest-data signature changes;
- AMRFinderPlus version/database signature changes;
- monthly review mode is explicitly run.

Run monthly review:

```bash
python monitor_databases.py --mode monthly
```

If a trigger is met, the program writes:

- `update_queue/latest_model_update_review_queue.json`

This is a review queue, not an automatic model replacement.

## Why the model is not updated every day

Public AMR databases can contain duplicated isolates, inconsistent species labels, incomplete metadata, mixed AST standards, changing breakpoints, and evolving AMR gene ontologies. Therefore, new data must pass manual review and quality control before retraining.

A safe update should include:

1. download only new or changed records;
2. confirm *A. baumannii* species identity;
3. apply genome-quality filters;
4. standardize AST labels, MIC censoring, and breakpoint source;
5. re-run AMRFinderPlus and MLST assignment where needed;
6. rebuild the feature table;
7. compare the new model with the locked previous version;
8. validate temporal, geographic, database-level, and lineage-aware performance;
9. replace model binaries only after manual approval.

## Automation scripts

Linux/macOS:

```bash
bash run_daily_monitor.sh
bash run_weekly_summary.sh
bash run_monthly_update_review.sh
```

Windows PowerShell:

```powershell
powershell.exe -ExecutionPolicy Bypass -File run_daily_monitor.ps1
powershell.exe -ExecutionPolicy Bypass -File run_weekly_summary.ps1
powershell.exe -ExecutionPolicy Bypass -File run_monthly_update_review.ps1
```

GitHub Actions uses `--mode auto`. In auto mode, the monitor runs monthly review on day 1 of the month, weekly summary on Monday UTC, and daily monitoring otherwise.
