#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 ./predict_amr.py --input ./sample_input.csv --output ./sample_predictions.csv
echo "Wrote sample_predictions.csv"
