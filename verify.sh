#!/usr/bin/env bash
set -euo pipefail

# Refuse Python optimization flags with literal exit 2.
if [ "${PYTHONOPTIMIZE:-}" != "" ] && [ "${PYTHONOPTIMIZE:-0}" != "0" ]; then
  echo "ERROR: PYTHONOPTIMIZE is forbidden (exit 2)." >&2
  exit 2
fi

export PYTHONDONTWRITEBYTECODE=1
export PYTHONHASHSEED=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export FLINT_NUM_THREADS=1
export TZ=UTC

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

echo "=== [1/7] Verify python3 -O and PYTHONOPTIMIZE=1 refuse with exit 2 ==="
set +e
python3 -O scripts/prove_theorem_1.py >/dev/null 2>&1
rc_o=$?
PYTHONOPTIMIZE=1 python3 scripts/prove_theorem_1.py >/dev/null 2>&1
rc_env=$?
set -e
echo "  python3 -O rc=$rc_o, PYTHONOPTIMIZE=1 rc=$rc_env"
if [ "$rc_o" -ne 2 ] || [ "$rc_env" -ne 2 ]; then
  echo "ERROR: Optimization guard did not exit 2." >&2
  exit 1
fi

echo "=== [2/7] Run Theorems 1-5 (SymPy, Flint Arb 80-dps, mpmath 80-dps) ==="
python3 scripts/prove_theorem_1.py
python3 scripts/prove_theorem_2.py
python3 scripts/prove_theorem_3.py
python3 scripts/prove_theorem_4.py
python3 scripts/prove_theorem_5.py

echo "=== [3/7] Compile & run zero-warning ISO C++17 independent cross-check ==="
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o cpp/crosscheck cpp/crosscheck.cpp
./cpp/crosscheck
rm -f cpp/crosscheck

echo "=== [4/7] Run dynamic primary-source printed-PDF audit ==="
python3 scripts/audit_literature.py

echo "=== [5/7] Regenerate PNG figures ==="
python3 scripts/make_figures.py

echo "=== [6/7] Verify manifest.json & run 36 adversarial tamper tests ==="
if [ "${BUILD_MANIFEST:-0}" = "1" ]; then
  python3 scripts/build_manifest.py --write
fi
python3 scripts/build_manifest.py --verify
python3 scripts/check_tamper.py

echo "=== [7/7] Hygiene, leak, bytecode, and Markdown math validator ==="
python3 scripts/validate_docs.py

echo "VERIFY_SH=PASS"
