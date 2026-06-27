# Package Manifest

Current release: **Version 1.1 Database Monitoring and Model Update Review Edition**

Top-level documentation:

- `README.md`
- `ABOUT.md`
- `VERSION_1_1_RELEASE_NOTES.md`
- `DEPLOYMENT_GUIDE.md`

## prediction_tool

Purpose: user-facing CSV prediction plus public database monitoring and model update review.

Main files:

- `predict_amr.py`
- `monitor_databases.py`
- `configs/database_monitor_config.json`
- `docs/DATABASE_MONITORING.md`
- `models/v2_imputed/`
- `models/v2_meta/`
- `reference/`
- `sample_input.csv`
- `sample_with_genomics.csv`
- `sample_new_agents.csv`
- `requirements.txt`
- `verify_install.py`
- `README.md`
- `QUICKSTART.md`
- `MODEL_CARD.md`
- `CHANGELOG.md`

## GitHub Actions

Purpose: scheduled public database monitoring.

Main files:

- `.github/workflows/database-monitor.yml`

## research_reproducibility

Purpose: preserve analysis and publication workflow materials.

Main folders:

- `code/`
- `models/`
- `results/`
- `reports/`

## provenance

Purpose: document source files, optimization actions, file tree, and verification checks.

## release_archives

Purpose: direct-download ZIP packages.

Main files:

- `abaumannii_amr_prediction_tool_bioab_v1_1_cadence_monitor.zip`
- `abaumannii_amr_prediction_tool_optimized.zip`
- `abaumannii_amr_research_reproducibility.zip`
