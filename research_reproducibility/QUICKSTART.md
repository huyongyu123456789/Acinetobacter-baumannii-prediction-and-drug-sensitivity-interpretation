# Research Quickstart

## Inspect Included Results

Generated figures, tables, and reports are available under `results/` and `reports/`.

## Install Analysis Dependencies

```bash
pip install -r requirements-research.txt
```

## Run Analysis Scripts

The `code/` folder contains numbered scripts for the original analysis workflow. The complete workflow expects `abaumannii_comprehensive.db` to be available in the working location expected by the scripts.

Run scripts from the `code/` folder in numeric order only after confirming the raw database is available.

## Use Pretrained Models

Pretrained model artifacts are in `models/`. For routine CSV prediction, use the optimized `prediction_tool` package because it has a smaller interface and dedicated verification script.
