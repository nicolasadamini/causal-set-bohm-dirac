#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
CC="${CC:-cc}"
PYTHON="${PYTHON:-python3}"

mkdir -p "$ROOT/bin" "$ROOT/results"

echo "=== [1/7] Grade-2 Born Rule Uniqueness (No-Signaling + Bell + Sorkin) ==="
"$PYTHON" "$ROOT/src/grade2_uniqueness.py" | tee "$ROOT/results/01_grade2_uniqueness.txt"

echo "=== [2/7] Forward Quantum Sequential Growth (QSG) Bell/CHSH ==="
"$PYTHON" "$ROOT/src/quantum_sequential_growth_bell.py" | tee "$ROOT/results/02_quantum_sequential_growth_bell.txt"

echo "=== [3/7] 2+1D Causal-Set Continuous EPR Entanglement & Ghost Double-Slit ==="
"$CC" -O3 "$ROOT/src/causal_set_epr_hq.c" -lm -o "$ROOT/bin/causal_set_epr_hq"
"$ROOT/bin/causal_set_epr_hq" | tee "$ROOT/results/03_causal_set_epr_hq.txt"

echo "=== [4/7] Foliation-Free Dirac Bohmian Guiding on a Poisson Causal Set ==="
"$CC" -O3 "$ROOT/src/dirac_bohm_causal_slit.c" -lm -o "$ROOT/bin/dirac_bohm_causal_slit"
"$ROOT/bin/dirac_bohm_causal_slit" | tee "$ROOT/results/04_dirac_bohm_causal_slit.txt"

echo "=== [5/7] Valentini H-Theorem Dynamical Born Relaxation (Dirac) ==="
"$CC" -O3 "$ROOT/src/valentini_dirac_relaxation.c" -lm -o "$ROOT/bin/valentini_dirac_relaxation"
"$ROOT/bin/valentini_dirac_relaxation" | tee "$ROOT/results/05_valentini_dirac_relaxation.txt"

echo "=== [6/7] Absence of Nielsen-Ninomiya Fermion Doubling on Poisson Causal Sets ==="
"$CC" -O3 "$ROOT/src/fermion_doubling_test.c" -lm -o "$ROOT/bin/fermion_doubling_test"
"$ROOT/bin/fermion_doubling_test" | tee "$ROOT/results/06_fermion_doubling_test.txt"

echo "=== [7/7] Purely Combinatorial 3+1D Johnston Propagator (Binary Links Only) ==="
"$CC" -O3 "$ROOT/src/johnston_3p1d.c" -lm -o "$ROOT/bin/johnston_3p1d"
"$ROOT/bin/johnston_3p1d" | tee "$ROOT/results/07_johnston_3p1d.txt"

echo "=== ALL 7 BENCHMARKS COMPLETED SUCCESSFULLY ==="
