# A. baumannii AMR Prediction Tool

This package predicts antimicrobial resistance for Acinetobacter baumannii isolates from CSV metadata using pretrained XGBoost models.

## What Is Included

- `predict_amr.py`: command-line prediction entrypoint.
- `models/v2_imputed/`: recommended pretrained models using metadata plus OXA/NDM probability imputation.
- `models/v2_meta/`: metadata-only pretrained models.
- `sample_input.csv`: example input file.
- `verify_install.py`: installation and package integrity check.
- `run_example.ps1` and `run_example.sh`: sample commands for Windows PowerShell and Unix shells.

## Install

Use Python 3.8 or newer.

```bash
pip install -r requirements.txt
```

## Verify

```bash
python verify_install.py
```

If dependencies are missing, install them with `pip install -r requirements.txt`.

## Run

```bash
python predict_amr.py --input sample_input.csv --output sample_predictions.csv
```

## Required Input Columns

The input CSV must include:

- `country`
- `collection_year`
- `isolation_source`
- `host`

Optional columns:

- `sample_id`
- `genome_quality`
- `gc_content`
- `genome_length`
- `contigs`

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

When MDR classification is enabled, the output also includes `n_resistant` and `mdr_class`.

## Model Choice

`v2_imputed` is the default and recommended model for metadata-only use. Use `v2_meta` when you want predictions without OXA/NDM imputation features.

## Clinical Caution

This is a research prediction tool trained on public surveillance and research data. It does not replace local susceptibility testing, clinician judgment, stewardship guidance, or hospital antibiograms.
