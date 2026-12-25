#!/usr/bin/env bash
# No installation or publication. Python owns frozen schedule checks.
# Modes (cgroup layout setup always runs first; host_id hashes the cgroup path):
#   --preflight  setup, then fair-preflight (default)
#   --run        setup, preflight, fair-run, evidence archive (needs CHILMESH_RUN_BENCH=1)
#                --stop-early ends the campaign with exit 3 after a run that fair-gate would refuse
#                --no-archive skips the archive (nothing on a paid machine reads it)
#   --prepare    setup, then prepare_fair_campaign with every other argument passed through
#                (the only mode that downloads meshes; it reads VALENCE_TOKEN, see the README)
# Exit codes are appended to <out>/run.log.
set -euo pipefail
mode=preflight
manifest=
out=
extra=()
run_options=()
archive=1
while (($#)); do
    case "$1" in
        --preflight) mode=preflight; shift ;;
        --run) mode=run; shift ;;
        --prepare) mode=prepare; shift ;;
        --stop-early) run_options+=(--stop-early); shift ;;
        --no-archive) archive=; shift ;;
        --manifest|--out)
            (($# >= 2)) || { echo "missing argument for $1" >&2; exit 2; }
            if [[ "$1" == --manifest ]]; then manifest=$2; else out=$2; fi
            shift 2 ;;
        *) extra+=("$1"); shift ;;
    esac
done
if [[ "$mode" != prepare ]]; then
    ((${#extra[@]} == 0)) || { echo "unknown argument: ${extra[0]}" >&2; exit 2; }
    [[ -n "$manifest" && -n "$out" ]] || { echo '--manifest and --out required' >&2; exit 2; }
fi
[[ "$mode" != run || "${CHILMESH_RUN_BENCH:-}" == 1 ]] || { echo 'CHILMESH_RUN_BENCH=1 required with --run' >&2; exit 2; }
base_python=${CHILMESH_FAIR_PYTHON:-}
[[ -n "$base_python" && -x "$base_python" ]] || { echo 'declare executable CHILMESH_FAIR_PYTHON from frozen Python 3.11 base' >&2; exit 2; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

# Cgroup layout first. setup is idempotent (an existing layout is reused) and must precede
# prepare and preflight; a status check cannot gate it, because only setup moves a process into
# the harness cgroup. Its JSON goes to stdout; only its exit code is recorded.
setup_status=0
cgroup_setup() { "$base_python" -m benchmarks.competitors.cgroups setup || setup_status=$?; }

if [[ "$mode" == prepare ]]; then
    cgroup_setup
    ((setup_status == 0)) || { echo "cgroups setup failed (exit $setup_status); run as root with cgroup v2 write access, then prepare again" >&2; exit 1; }
    prepare_status=0
    "$base_python" -m benchmarks.competitors.scripts.prepare_fair_campaign ${extra[@]+"${extra[@]}"} || prepare_status=$?
    exit "$prepare_status"
fi

# Host-wide execution lock lives in campaign.py; this lock prevents two scripts
# from writing one output directory, including during preflight/archiving.
mkdir -p "$out"
script_lock="$out/.controller-lock"
mkdir "$script_lock" 2>/dev/null || { echo 'output controller already active' >&2; exit 1; }
trap 'rmdir "$script_lock"' EXIT
cgroup_setup  # after the output lock: a refused second controller must not touch the layout
run_log="$out/run.log"
note() { printf '%s %s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$*" >> "$run_log"; }
if ((setup_status != 0)); then
    echo "cgroups setup failed (exit $setup_status); preflight reports the layout reasons" >&2
fi
note "cgroups setup exit: $setup_status"
preflight_status=0
"$base_python" -m benchmarks.competitors fair-preflight --manifest "$manifest" --out "$out" || preflight_status=$?
note "preflight exit: $preflight_status"
if [[ "$mode" == run ]]; then
    status=0
    "$base_python" -m benchmarks.competitors fair-run --manifest "$manifest" --out "$out" ${run_options[@]+"${run_options[@]}"} || status=$?
    note "fair-run exit: $status"
    if [[ -n "$archive" && -d "$out/attempts" && -d "$out/evidence" ]]; then
        [[ ! -e "$out/evidence-archive.tar.gz" ]] || { echo 'archive exists; use a replacement series/output' >&2; exit 1; }
        archive_paths=(evidence attempts)
        [[ ! -d "$out/raw" ]] || archive_paths+=(raw)
        tar -czf "$out/evidence-archive.tar.gz" -C "$out" "${archive_paths[@]}"
    fi
    exit "$status"
fi

exit "$preflight_status"
