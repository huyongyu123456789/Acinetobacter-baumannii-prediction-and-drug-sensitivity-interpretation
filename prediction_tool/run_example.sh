#!/usr/bin/env bash
set -euo pipefail
python predict_amr.py --input sample_input.csv --output sample_predictions.csv
python predict_amr.py --input sample_with_genomics.csv --output sample_predictions_bioab.csv --bioab-context
