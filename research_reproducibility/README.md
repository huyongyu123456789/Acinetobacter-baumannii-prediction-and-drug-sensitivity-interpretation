# A. baumannii AMR Research Reproducibility Package

This package preserves the research-facing materials supplied with the A. baumannii AMR prediction system.

## Contents

- `code/`: analysis and prediction scripts.
- `models/`: pretrained model families and model performance metadata.
- `results/`: generated data tables, figures, and intermediate outputs.
- `reports/`: generated reports and manuscript materials.
- `requirements-research.txt`: dependencies for analysis workflows.
- `REPRODUCIBILITY_NOTES.md`: what can be rerun from included files and what requires external raw data.

## Install

```bash
pip install -r requirements-research.txt
```

## Important Raw Data Note

The full end-to-end pipeline requires the original SQLite database `abaumannii_comprehensive.db`. That database was not visible in the extracted source folders during optimization. Included generated outputs can be inspected without the raw database.

## Prediction Entrypoint

For day-to-day prediction, use the separate `prediction_tool` package. This research package keeps the analysis context and reproducibility trail.
