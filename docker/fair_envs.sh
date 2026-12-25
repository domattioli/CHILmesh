#!/usr/bin/env bash
# Build the fair-campaign environments (chilmesh, adcircpy, ocsmesh, thalassa,
# xarray) from ONE CPython 3.11 base and import-test each tool. Runs inside the
# container or Codespace only, never on the Mac.
#
# Every version comes from the reviewed lock benchmarks/competitors/envs/requirements-<tool>-fair.lock.
# The build stops when an import fails or when the installed set differs from that lock.
# chilmesh and chilmesh-cpp are built from <repo-root>, so both come from the same commit.
# FAIR_RESOLVE=1 makes new locks instead: it installs from requirements-<tool>.txt and compares nothing.
# prepare_fair_campaign refuses such a build.
#
# Usage: docker/fair_envs.sh <repo-root> <out-dir>
# Writes <out-dir>/requirements-<tool>-fair.lock, <out-dir>/<tool>.import.txt
# and <out-dir>/environments.json (base interpreter identity, lock SHA-256,
# importlib.metadata versions, compatibility result per tool).
# Copy new locks into benchmarks/competitors/envs/ only after review.
set -euo pipefail
repo=${1:?repo root}
out=${2:?output dir}
base=${CHILMESH_FAIR_PYTHON:-$(command -v python3.11)}
"$base" -c 'import sys; assert sys.version_info[:2] == (3, 11), sys.version' \
    || { echo "base interpreter must be CPython 3.11: $base" >&2; exit 2; }
# Record what gets installed before pip can write into the tree. git refuses a folder owned by another
# user unless safe.directory allows it; without this the revision was empty and the tree looked clean.
repo_git() { git -c safe.directory='*' -C "$repo" "$@"; }
revision=$(repo_git rev-parse --verify HEAD) \
    || { echo "cannot read the CHILmesh commit of $repo" >&2; exit 2; }
changes=$(repo_git status --porcelain) \
    || { echo "cannot read the git status of $repo" >&2; exit 2; }
[[ -z "$changes" ]] || printf 'uncommitted changes, prepare will refuse this build:\n%s\n' "$changes" >&2
root=${FAIR_VENV_ROOT:-/opt/fair}
envs="$repo/benchmarks/competitors/envs"
pinned=1; [[ "${FAIR_RESOLVE:-}" != 1 ]] || pinned=
mkdir -p "$out" "$root"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PIP_DISABLE_PIP_VERSION_CHECK=1

declare -A IMPORTS=(
    [chilmesh]="chilmesh chilmesh_cpp"
    [adcircpy]="adcircpy"
    [ocsmesh]="ocsmesh"
    [thalassa]="thalassa"
    [xarray]="xarray netCDF4"
)

for tool in chilmesh adcircpy ocsmesh thalassa xarray; do
    venv="$root/$tool"
    rm -rf "$venv"
    "$base" -m venv "$venv"
    py="$venv/bin/python"
    reviewed="$envs/requirements-$tool-fair.lock"
    if [[ "$tool" == chilmesh ]]; then
        "$py" -m pip install ${pinned:+-c "$reviewed"} "$repo" "$repo/src/chilmesh_cpp"
        # pip records where a package came from; an index copy has no such record.
        "$py" -c 'import json, sys
from importlib.metadata import distribution
for name, folder in (("chilmesh", sys.argv[1]), ("chilmesh-cpp", sys.argv[1] + "/src/chilmesh_cpp")):
    url = json.loads(distribution(name).read_text("direct_url.json") or "{}").get("url")
    if url != "file://" + folder: sys.exit(f"{name} was installed from {url}, not from {folder}")' "$repo"
    elif [[ -n "$pinned" ]]; then
        "$py" -m pip install --no-deps -r "$reviewed"
    else
        "$py" -m pip install -r "$envs/requirements-$tool.txt"
    fi
    status=ok
    for mod in ${IMPORTS[$tool]}; do
        "$py" -c "import $mod" >>"$out/$tool.import.txt" 2>&1 || status=failed
    done
    echo "$tool import: $status" >>"$out/$tool.import.txt"
    # The first matplotlib import on a machine builds a font list and runs fc-list. The RSS sampler
    # can catch that helper process, which makes the first measured run invalid. Build the list here.
    "$py" -c 'import importlib.util as u
if u.find_spec("matplotlib"): import matplotlib.font_manager'
    # "pip list" gives name==version for every distribution, including chilmesh installed from the
    # working tree; the campaign gate needs the lock to equal the installed set exactly.
    "$py" -m pip list --format=freeze \
        | grep -v -E '^(pip|setuptools|wheel)==' \
        | LC_ALL=C sort >"$out/requirements-$tool-fair.lock"
    echo "$tool $status" >>"$out/status.txt"
    if [[ -n "$pinned" ]]; then
        [[ "$status" == ok ]] || { cat "$out/$tool.import.txt" >&2; echo "$tool cannot be imported" >&2; exit 3; }
        diff "$reviewed" "$out/requirements-$tool-fair.lock" >&2 \
            || { echo "$tool: the installed packages differ from the reviewed lock $reviewed" >&2; exit 3; }
    fi
done

"$base" - "$out" "$root" "$revision" "${changes:+dirty}" "$pinned" <<'PY'
import hashlib, json, platform, sys
from pathlib import Path
out, root, rev, dirty, pinned = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], bool(sys.argv[4]), bool(sys.argv[5])
base = Path(sys.executable).resolve()
status = dict(line.split() for line in (out / "status.txt").read_text().splitlines())
envs = []
for tool, result in status.items():
    lock = out / f"requirements-{tool}-fair.lock"
    raw = lock.read_bytes()
    pins = dict(l.split("==", 1) for l in raw.decode().splitlines() if "==" in l)
    envs.append({"tool": tool, "lock_path": str(lock), "lock_sha256": hashlib.sha256(raw).hexdigest(),
                 "distributions": pins, "compatible": result == "ok",
                 "venv": str(root / tool)})
doc = {"base_python": str(base), "base_sha256": hashlib.sha256(base.read_bytes()).hexdigest(),
       "base_version": sys.version, "machine": platform.machine(), "platform": platform.platform(),
       "chilmesh_revision": rev, "chilmesh_tree_dirty": dirty, "locks_reviewed": pinned, "environments": envs}
(out / "environments.json").write_text(json.dumps(doc, indent=2))
print(json.dumps({e["tool"]: e["compatible"] for e in envs}))
PY
