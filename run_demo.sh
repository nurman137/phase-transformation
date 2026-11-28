#!/usr/bin/env bash
# One-command demo: venv, install, tests, three example runs.
set -euo pipefail
cd "$(dirname "$0")"
python3 -m venv .venv
.venv/bin/pip install -q -e '.[test]'
.venv/bin/python -m pytest -q
.venv/bin/python -m phasetrans --weld --efficiency 0.7 --joint fillet_t_joint --output results/en1011_fillet
.venv/bin/python -m phasetrans --curve examples/weldsim_upper_fillet.csv --output results/weldsim_upper_fillet
.venv/bin/python -m phasetrans --curve examples/weldsim_turn_end_centre.csv --output results/weldsim_turn_end_centre
