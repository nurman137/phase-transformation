#!/usr/bin/env bash
# One-command demo: venv, install, tests, example runs (kinetic + empirical).
set -euo pipefail
cd "$(dirname "$0")"
python3 -m venv .venv
.venv/bin/pip install -q -e '.[test]'
.venv/bin/python -m pytest -q
P=".venv/bin/python -m phasetrans"
$P --weld --efficiency 0.7 --joint fillet_t_joint --output results/en1011_fillet
$P --weld --efficiency 0.7 --joint fillet_t_joint --model empirical --output results/en1011_fillet_empirical
$P --curve examples/weldsim_upper_fillet.csv --output results/weldsim_upper_fillet
$P --curve examples/weldsim_turn_end_centre.csv --output results/weldsim_turn_end_centre
