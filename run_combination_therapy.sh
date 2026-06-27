#!/usr/bin/env bash
set -euo pipefail
python predict_amr.py --input sample_combination_therapy.csv --output sample_predictions_combination_therapy.csv --bioab-context --combination-therapy
