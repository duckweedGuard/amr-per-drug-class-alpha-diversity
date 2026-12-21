#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python -m src.download
python -m src.inspect_data
python -m pytest -q tests
python -m src.main --skip-inspect
echo 'Done. See results/summary.md'
