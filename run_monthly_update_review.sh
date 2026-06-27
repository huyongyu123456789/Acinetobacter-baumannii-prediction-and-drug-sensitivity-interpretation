#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python monitor_databases.py --mode monthly --config configs/database_monitor_config.json --output-dir reports --queue-dir update_queue
