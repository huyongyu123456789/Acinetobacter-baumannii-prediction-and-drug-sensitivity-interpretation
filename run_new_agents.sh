#!/usr/bin/env bash
set -euo pipefail
python predict_amr.py --input sample_new_agents.csv --output sample_predictions_new_agents.csv --bioab-context --new-agents
