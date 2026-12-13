#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 RAYON_NUM_THREADS=1
PY=${PY:-python3}
mkdir -p tmp out
"$PY" jobs.py
"${CXX:-c++}" -std=c++17 -O3 simulate.cpp -o tmp/sim
tmp/sim
"$PY" predict.py
"$PY" evaluate.py
"$PY" population.py
"$PY" uncertainty.py
"$PY" checks.py
"$PY" refined.py
"$PY" statecheck.py
"$PY" replicate.py
