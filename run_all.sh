#!/usr/bin/env bash
# Reproduce all tables, figures and numerical results from the raw workbooks. Requires Python 3.11 and requirements.txt.
set -e
cd "$(dirname "$0")"
python3 scripts/01_prepare_data.py
python3 scripts/02_analysis.py > outputs/analysis_log.txt
python3 scripts/05_sensitivity.py > /dev/null
echo done
