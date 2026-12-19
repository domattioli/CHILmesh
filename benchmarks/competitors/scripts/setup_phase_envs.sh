#!/usr/bin/env bash
# Build the two MODE=phase environments from one CPython 3.11 base.
#   chilmesh: this checkout + the C++ backend (src/chilmesh_cpp)
#   adcircpy: requirements-adcircpy-fair.lock with pandas pinned < 3
# The committed fair lock pins pandas==3.1.1, which adcircpy 1.2.7 cannot use
# (read_csv(delim_whitespace=...) was removed in pandas 3); requirements-adcircpy.txt
# already says pandas<3. The override is recorded in <root>/adcircpy.freeze.
# Usage: bash benchmarks/competitors/scripts/setup_phase_envs.sh [root=/opt/phase]
set -euo pipefail
repo=$(cd "$(dirname "$0")/../../.." && pwd)
root=${1:-/opt/phase}
base=${CHILMESH_BASE_PYTHON:-$(command -v python3.11)}
"$base" -c 'import sys; assert sys.version_info[:2] == (3, 11), sys.version'
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PIP_DISABLE_PIP_VERSION_CHECK=1
mkdir -p "$root"
"$base" -m venv "$root/chilmesh"
"$root/chilmesh/bin/pip" install -q "$repo" "$repo/src/chilmesh_cpp"
"$base" -m venv "$root/adcircpy"
sed -E 's/^pandas==.*/pandas==2.3.3/' "$repo/benchmarks/competitors/envs/requirements-adcircpy-fair.lock" >"$root/adcircpy.lock"
"$root/adcircpy/bin/pip" install -q -r "$root/adcircpy.lock"
"$root/chilmesh/bin/python" -c 'import chilmesh; info = chilmesh.backend_info(); assert "cpp" in info["available"], info; print("chilmesh", info)'
"$root/adcircpy/bin/python" -W ignore -c 'import adcircpy, pandas; print("adcircpy ok, pandas", pandas.__version__)'
for t in chilmesh adcircpy; do "$root/$t/bin/pip" list --format=freeze | LC_ALL=C sort >"$root/$t.freeze"; done
echo "CHILMESH_FAIR_PYTHON=$root/chilmesh/bin/python CHILMESH_BENCH_PY_ADCIRCPY=$root/adcircpy/bin/python"
