#!/usr/bin/env bash
# No installation, download or publication. Python owns frozen schedule checks.
set -euo pipefail
mode=preflight
manifest=
out=
while (($#)); do
    case "$1" in
        --preflight) mode=preflight; shift ;;
        --run) mode=run; shift ;;
        --manifest|--out)
            (($# >= 2)) || { echo "missing argument for $1" >&2; exit 2; }
            if [[ "$1" == --manifest ]]; then manifest=$2; else out=$2; fi
            shift 2 ;;
        *) echo "unknown argument: $1" >&2; exit 2 ;;
    esac
done
[[ -n "$manifest" && -n "$out" ]] || { echo '--manifest and --out required' >&2; exit 2; }
[[ "$mode" != run || "${CHILMESH_RUN_BENCH:-}" == 1 ]] || { echo 'CHILMESH_RUN_BENCH=1 required with --run' >&2; exit 2; }
# MODE=phase: equal-work phase-timestamped campaign (benchmarks/competitors/phase).
# The manifest must say "mode": "phase"; CHILMESH_FAIR_PYTHON is the chilmesh
# interpreter (parent + chilmesh children), CHILMESH_BENCH_PY_ADCIRCPY the adcircpy one.
if [[ "${MODE:-fair}" == phase ]]; then
    base_python=${CHILMESH_FAIR_PYTHON:-}
    [[ -n "$base_python" && -x "$base_python" ]] || { echo 'declare executable CHILMESH_FAIR_PYTHON (chilmesh env)' >&2; exit 2; }
    "$base_python" -c 'import json,sys; m=json.load(open(sys.argv[1])); sys.exit(0 if m.get("mode")=="phase" else 3)' "$manifest" \
        || { echo 'MODE=phase needs a manifest with "mode": "phase" (phase-prepare)' >&2; exit 2; }
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
    export CHILMESH_PHASE_PY_CHILMESH=${CHILMESH_PHASE_PY_CHILMESH:-$base_python}
    mkdir -p "$out"
    script_lock="$out/.controller-lock"
    mkdir "$script_lock" 2>/dev/null || { echo 'output controller already active' >&2; exit 1; }
    trap 'rmdir "$script_lock"' EXIT
    if [[ "$mode" != run ]]; then
        "$base_python" -c 'import json,sys; from benchmarks.competitors.phase import runner; ok,f=runner.preflight(json.load(open(sys.argv[1]))); print(json.dumps(f,indent=1)); sys.exit(0 if ok else 1)' "$manifest"
        exit $?
    fi
    status=0
    if [[ -n "${CHILMESH_BENCH_PY_ADCIRCPY:-}" && ! -e "$out/stage0/stage0.json" ]]; then
        staging=$("$base_python" -c 'import json,sys; print(json.load(open(sys.argv[1]))["staging"])' "$manifest")
        "$base_python" -m benchmarks.competitors phase-stage0 --fixtures "$staging" --out "$out/stage0" >"$out/stage0.log" 2>&1 || status=$?
    fi
    "$base_python" -m benchmarks.competitors phase-run --manifest "$manifest" --out "$out" || status=$?
    if [[ ! -e "$out/phase-archive.tar.gz" ]]; then
        tmp_archive=$(mktemp "${TMPDIR:-/tmp}/phase-archive.XXXXXX")
        tar -czf "$tmp_archive" -C "$out" --exclude=.controller-lock . && mv "$tmp_archive" "$out/phase-archive.tar.gz"
    fi
    exit "$status"
fi
base_python=${CHILMESH_FAIR_PYTHON:-}
[[ -n "$base_python" && -x "$base_python" ]] || { echo 'declare executable CHILMESH_FAIR_PYTHON from frozen Python 3.11 base' >&2; exit 2; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
# Host-wide execution lock lives in campaign.py; this lock prevents two scripts
# from writing one output directory, including during preflight/archiving.
mkdir -p "$out"
script_lock="$out/.controller-lock"
mkdir "$script_lock" 2>/dev/null || { echo 'output controller already active' >&2; exit 1; }
trap 'rmdir "$script_lock"' EXIT
preflight_status=0
"$base_python" -m benchmarks.competitors fair-preflight --manifest "$manifest" --out "$out" || preflight_status=$?
if [[ "$mode" == run ]]; then
    status=0
    "$base_python" -m benchmarks.competitors fair-run --manifest "$manifest" --out "$out" || status=$?
    if [[ -d "$out/attempts" && -d "$out/evidence" ]]; then
        [[ ! -e "$out/evidence-archive.tar.gz" ]] || { echo 'archive exists; use a replacement series/output' >&2; exit 1; }
        archive_paths=(evidence attempts)
        [[ ! -d "$out/raw" ]] || archive_paths+=(raw)
        tar -czf "$out/evidence-archive.tar.gz" -C "$out" "${archive_paths[@]}"
    fi
    exit "$status"
fi

exit "$preflight_status"
