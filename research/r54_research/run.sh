#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 RAYON_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
PY=${PY:-python3}
case "${1:---audit}" in
 --full)
   mkdir -p tmp
   "$PY" route.py
   "$PY" phase.py
   "${CXX:-c++}" -std=c++17 -O3 paired.cpp -o tmp/paired
   tmp/paired
   tmp/paired --fresh
   "$PY" analyze.py
   "$PY" explore.py
   "$PY" portfolio.py ;;
 --audit) ;;
 *) echo 'Use --full or --audit' >&2; exit 2 ;;
esac
"$PY" audit.py
