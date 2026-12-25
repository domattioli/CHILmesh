"""Prepare a frozen fair campaign (campaign.json + evidence/prepared.json) on the Linux host.

Ordering: run ``python -m benchmarks.competitors.cgroups setup`` first. host_id hashes the
cgroup path, so a campaign prepared before the harness cgroup exists never matches the
host at preflight. This script refuses to run until the layout is ready. The wrapper's
``--prepare`` mode (run_fair_codespace.sh) does both steps in the right order.

Run with the base interpreter the campaign will use, thread env set to 1:
    CHILMESH_FAIR_PYTHON=... python -m benchmarks.competitors.scripts.prepare_fair_campaign --out-dir D

Meshes come only through ``valence.fetch_mesh_file`` (token in env VALENCE_TOKEN,
never written anywhere; in a Codespaces ssh shell, where secrets are not exported, only
that one key is read from the Codespaces secrets file). An optional local fort.14 is
registered internal-only. ``--skip-netcdf`` drops the parse-netcdf operation and the
NetCDF conversion; the default keeps all four operations. Values the host cannot supply
stay absent, so preflight reports them.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

from benchmarks.competitors import campaign, machine, valence
from benchmarks.competitors.w2 import tools

# (operation, backend): the schedule backend must equal the contract's selected backend for each cell.
OPERATIONS = ("parse", "parse-netcdf", ("adjacency-cpp", "cpp"), ("adjacency-python", "python"))
NETCDF_OPERATION = "parse-netcdf"
TOKEN_VAR = "VALENCE_TOKEN"
CODESPACES_SECRETS = Path("/workspaces/.codespaces/shared/user-secrets-envs.json")
TOOLS = ("chilmesh", "adcircpy", "ocsmesh", "thalassa", "xarray")
TOOL_DISTRIBUTION = {tool: tool for tool in TOOLS}
READERS = ("xarray", "thalassa")
DEFAULT_MESHES = ("ShinnecockInlet_coarse.14", "EasternPacific_ENPAC2003.14", "STOFS2DGlobal_v2.1.14")
RIGHTS_MARKER = "no ruling, internal only"
ADAPTERS = Path(__file__).resolve().parents[1] / "adapters"
CONVERTER = Path(__file__).resolve().parent / "convert_fair_netcdf.py"


def select_operations(skip_netcdf=False):
    """The frozen operation list; the NetCDF operation leaves it only when the operator opts out."""
    return [op for op in OPERATIONS if not (skip_netcdf and op == NETCDF_OPERATION)]


def _operation_name(op):
    return op if isinstance(op, str) else op[0]


def ensure_valence_token(environ=None, secrets_path=CODESPACES_SECRETS):
    """Make VALENCE_TOKEN available without printing or storing it.

    Codespaces secrets reach terminals but not ``gh codespace ssh`` shells. When the variable
    is unset, read only that one key from the Codespaces secrets file into ``environ``.
    Returns where it came from. A failure names the variable, never a value.
    """
    environ = os.environ if environ is None else environ
    if environ.get(TOKEN_VAR):
        return "environment"
    value = None
    try:
        data = json.loads(Path(secrets_path).read_text())
    except (OSError, ValueError):
        data = None
    if isinstance(data, list):
        data = {e.get("name"): e.get("value") for e in data if isinstance(e, dict)}
    if isinstance(data, dict):
        value = data.get(TOKEN_VAR)
        if isinstance(value, dict):
            value = value.get("value")
    if not isinstance(value, str) or not value:
        raise SystemExit(f"{TOKEN_VAR} is not set and was not found in {secrets_path}; "
                         f"export {TOKEN_VAR} (Codespaces user secret) and rerun")
    environ[TOKEN_VAR] = value
    return "codespaces-secrets-file"


def _enter_harness_or_exit(scope, *, enter=None, status=None):
    """Enter the harness cgroup, then require a ready layout: host_id hashes the cgroup path."""
    from benchmarks.competitors import cgroups
    if not scope:
        print("note: load scope cgroup unresolved; host_id is not bound to a harness cgroup", file=sys.stderr)
        return
    (enter or cgroups.enter_harness)(scope)
    layout = (status or cgroups.layout_status)(scope)
    if not layout["ready"]:
        raise SystemExit("cgroup layout not ready: " + "; ".join(layout["reasons"]) +
                         "\nrun `python -m benchmarks.competitors.cgroups setup` first (as root), then prepare again: "
                         "host_id hashes the cgroup path")


def _refuse_foreign_disk(paths, scope, *, reader=None):
    """Stop before any download when an input would be on a disk that the load check does not count."""
    reader = reader or machine.SnapshotReader()
    reader.resolve()
    reasons = machine.foreign_disk_reasons(paths, reader.io_device, scope=scope)
    if reasons:
        raise SystemExit("; ".join(reasons))


def require_image_revision(environments, head):
    """The measured CHILmesh is the one installed at image build; it must be this checkout's commit."""
    built, dirty = environments.get("chilmesh_revision"), environments.get("chilmesh_tree_dirty")
    if not re.fullmatch("[0-9a-f]{40,64}", head or ""):
        raise SystemExit(f"cannot read the commit of the repo folder (git says {head!r})")
    if environments.get("locks_reviewed") is not True:
        raise SystemExit("the environments were not installed from the reviewed locks; "
                         "rebuild them with docker/fair_envs.sh and without FAIR_RESOLVE")
    if not built or dirty is None:
        raise SystemExit("environments.json does not record the CHILmesh commit that was installed; "
                         "rebuild the environments with docker/fair_envs.sh")
    if built != head:
        raise SystemExit(f"installed CHILmesh was built from {built}, but the repo folder is at {head}; "
                         "rebuild the image from this commit")
    if dirty:
        raise SystemExit(f"installed CHILmesh was built from uncommitted changes on top of {built}; "
                         "rebuild the image from a clean checkout")


def replacement(replaces, rationale, campaign_id, n_meshes):
    """make_manifest fields for a rerun of one whole mesh; empty for a first run.

    The new series is named after its own campaign, so a rerun of a rerun also gets a new name.
    """
    if not replaces and not rationale:
        return {}
    old_campaign, _, old_series = (replaces or "").partition("/")
    if not old_campaign or not old_series or not (rationale or "").strip():
        raise SystemExit("a rerun needs both --replaces CAMPAIGN/SERIES and --rationale TEXT")
    if n_meshes != 1:
        raise SystemExit("a rerun replaces the series of one whole mesh; prepare each mesh on its own")
    if old_campaign == campaign_id:
        raise SystemExit("a rerun needs its own --campaign-id")
    return dict(series_id=campaign_id, previous_campaign_id=old_campaign, previous_series_id=old_series,
                replacement_rationale=rationale.strip())


def _sha(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def parse_lock(path):
    pins = {}
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            name, _, version = line.partition("==")
            pins[name] = version
    return pins


def native_pins(python, runner=subprocess.run):
    """Ask an environment's interpreter for libc/netCDF/HDF5 pins; absent when unknown."""
    code = ("import json,platform;d={'glibc':'.'.join(platform.libc_ver()[1].split('.')[:2]) or None}\n"
            "try:\n import netCDF4;d['netcdf']=netCDF4.__netcdf4libversion__;d['hdf5']=netCDF4.__hdf5libversion__\n"
            "except Exception: pass\nprint(json.dumps({k:v for k,v in d.items() if v}))")
    try:
        out = runner([python, "-I", "-c", code], capture_output=True, text=True, check=False)
        return json.loads(out.stdout) if out.returncode == 0 else {}
    except (OSError, ValueError):
        return {}


def environment_manifest(tool, locks_dir, environments, *, runner=subprocess.run, root="/opt/fair"):
    entry = next(e for e in environments["environments"] if e["tool"] == tool) if "environments" in environments \
        else environments[tool]
    lock = Path(entry["lock_path"]) if Path(entry["lock_path"]).is_absolute() else Path(locks_dir) / Path(entry["lock_path"]).name
    pins = parse_lock(lock)
    dist = TOOL_DISTRIBUTION[tool]
    direct = [dist] + (["netCDF4"] if tool in READERS and "netCDF4" in pins else [])
    executable = f"{root}/{tool}/bin/python"
    native = native_pins(executable, runner)
    source = f"{dist}=={pins.get(dist)}"
    if tool == "chilmesh" and environments.get("chilmesh_revision"):
        source += f"@{environments['chilmesh_revision']}"
    env = dict(tool_distribution=dist, environment_id=f"{tool}-{entry['lock_sha256'][:12]}", lock_path=str(lock),
               lock_sha256=_sha(lock), executable=executable, source_revision=source,
               version=pins.get(dist), distributions=pins, direct_dependencies=direct,
               transitive_dependencies=sorted(set(pins) - set(direct)), native=native,
               compatible=bool(entry.get("compatible")))
    if tool in READERS:
        env["converter"] = dict(required=True, revision="fair-netcdf-v1", sha256=_sha(CONVERTER), lock_sha256=env["lock_sha256"],
                                options={"reader": tool, "contract_revision": "fair-netcdf-v1"}, native=native)
    else:
        env["converter"] = dict(required=False, reason="reads fort.14 natively; no conversion")
    return env


def command_for(tool, operation, python, mesh_path, output_path):
    if tool == "chilmesh":
        return [python, "-m", "benchmarks.competitors.w2.measures", operation, "--mesh", mesh_path, "--fair", "--output", output_path]
    script = ADAPTERS / f"{tool}_read.py"
    return [python, str(script), "--mesh", mesh_path, "--fair"]


def build(args, *, host=None, runtime=None, fetch=None, environments=None, runner=subprocess.run, now=None, environ=None):
    environ = os.environ if environ is None else environ
    replaces, rationale = getattr(args, "replaces", None), getattr(args, "rationale", None)
    replacement(replaces, rationale, args.campaign_id, 1)  # wrong input stops here, before any download
    out = Path(args.out_dir)
    host = host or machine.host_identity()
    runtime = runtime or campaign.runtime_identity()
    environments = environments if environments is not None else json.loads((Path(args.locks_dir) / "environments.json").read_text())
    head = machine.chilmesh_git_sha()
    require_image_revision(environments, head)
    env_manifests = [environment_manifest(t, args.locks_dir, environments, runner=runner) for t in TOOLS]
    by_tool = {e["tool_distribution"]: e for e in env_manifests}
    meta = json.loads(Path(args.valence_meta).read_text()) if args.valence_meta else {}
    fetch = fetch or valence.fetch_mesh_file
    work = out / "meshes"
    references, paths, notes = {}, {}, {}
    for name in args.mesh:
        fetched = fetch(name, work)
        info = meta.get(name, {})
        # The registry API exposes no version field: default to the served SHA-256 as the
        # exact version and the API path as the asset, unless --valence-meta supplies both.
        version = info.get("version") or fetched.get("sha256")
        asset = info.get("asset") or f"meshes/{name}"
        ref = valence.reference_from_fetch(name, version, asset, fetched, out / "references")
        if ref.get("status") != "ok":
            notes[name] = ref.get("reason", "not run")
            continue
        references[name], paths[name] = ref, fetched["path"]
    if args.extra_mesh:
        name, _, path = args.extra_mesh.partition("=")
        if _sha(path) != args.extra_sha256:
            raise SystemExit("extra mesh SHA-256 mismatch")
        fetched = {"status": "ok", "path": path, "sha256": args.extra_sha256, "bytes": Path(path).stat().st_size}
        ref = valence.reference_from_fetch(name, "local", "local-file", fetched, out / "references")
        if ref.get("status") == "ok":
            references[name], paths[name] = ref, path
            notes[name] = f"{RIGHTS_MARKER}; {args.extra_note or ''}".strip("; ")
    meshes = [m for m in list(args.mesh) + ([args.extra_mesh.partition("=")[0]] if args.extra_mesh else []) if m in references]
    if not meshes:
        raise SystemExit("no mesh acquired: " + json.dumps(notes, sort_keys=True))
    created = (now or datetime.now(timezone.utc)).strftime("%Y-%m-%dT%H:%M:%SZ")
    skip_netcdf = bool(getattr(args, "skip_netcdf", False))
    operations = select_operations(skip_netcdf)
    manifest = campaign.make_manifest(
        args.campaign_id, meshes, operations, list(TOOLS), created_at=created,
        chilmesh_git_sha=head, host_id=host["host_id"],
        host_manifest=dict(host), runtime_manifest=runtime,  # full record: preflight compares it whole
        environment_manifests=env_manifests,
        **replacement(replaces, rationale, args.campaign_id, len(meshes)))
    conversions, converted = {}, {}
    for mesh in meshes:
        for reader in ([] if skip_netcdf else READERS):
            conv = campaign.prepare_conversion(references[mesh], reader, out / "converted" / mesh,
                                               converter_evidence=by_tool[reader], python=by_tool[reader]["executable"])
            conversions[f"{mesh}:{reader}"] = conv
            if conv.get("status") == "ok":
                converted[(mesh, reader)] = conv
    identities, commands, repeat_conversions = {}, {}, {}
    allocation = {k: host[k] for k in ("affinity", "cpu_quota", "cpuset", "memory_limits")}
    for entry in manifest["schedule"]:
        env = by_tool[entry["tool"]]
        contract = tools.operation_contract(entry["tool"], entry["operation"])
        ident = {k: entry[k] for k in ("cell_id", "series_id", "repeat_id", "repeat_index", "execution_order", "tool", "operation", "backend")}
        ident.update(campaign_id=manifest["campaign_id"], manifest_sha256=manifest["manifest_sha256"], mesh=entry["mesh"],
                     environment_id=env["environment_id"], tool_version=env["version"], chilmesh_git_sha=manifest["chilmesh_git_sha"],
                     thread_environment=dict(campaign.THREAD_ENV), host_id=host["host_id"], host_allocation=allocation,
                     contract_id=contract["contract_id"], options={}, created_at=created)
        identities[entry["repeat_id"]] = ident
        if contract["equivalence"] == "not-comparable" or entry["mesh"] not in paths:
            continue
        op = entry["operation"]
        if op == "parse-netcdf":
            conv = converted.get((entry["mesh"], entry["tool"]))
            if conv is None:
                continue
            repeat_conversions[entry["repeat_id"]] = conv
            target = conv["converted_path"]
        else:
            target = paths[entry["mesh"]]
        commands[entry["repeat_id"]] = command_for(entry["tool"], op, env["executable"], target,
                                                   str(out / "raw" / entry["repeat_id"] / "output.json"))
    skipped = {NETCDF_OPERATION: "--skip-netcdf: parse-netcdf cells and NetCDF conversion not scheduled"} if skip_netcdf else {}
    return manifest, dict(identities=identities, references=references, commands=commands,
                          conversions=repeat_conversions, notes=notes,
                          operations=dict(selected=[_operation_name(op) for op in operations], skipped=skipped))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--campaign-id", default="fair-" + datetime.now(timezone.utc).strftime("%Y%m%d"))
    ap.add_argument("--locks-dir", default="/opt/fair/locks")
    ap.add_argument("--mesh", action="append", default=None)
    ap.add_argument("--valence-meta", help="JSON {name: {version, asset}} for exact Valence versions")
    ap.add_argument("--extra-mesh", help="NAME=PATH local fort.14, internal-only")
    ap.add_argument("--extra-sha256")
    ap.add_argument("--extra-note", default="")
    ap.add_argument("--skip-netcdf", action="store_true",
                    help="drop the parse-netcdf operation and the NetCDF conversion (default: all four operations)")
    ap.add_argument("--replaces", metavar="CAMPAIGN/SERIES", help="rerun of one whole mesh: the series that this one replaces")
    ap.add_argument("--rationale", help="why the old series is replaced; needed with --replaces")
    args = ap.parse_args(argv)
    args.mesh = args.mesh or list(DEFAULT_MESHES)
    if args.extra_mesh and not (args.extra_sha256 and re.fullmatch("[0-9a-f]{64}", args.extra_sha256)):
        ap.error("--extra-mesh needs --extra-sha256 (64 hex)")
    # host_id hashes the cgroup path: the layout must exist and this process must be inside it
    # before build() calls host_identity.
    scope = machine.load_scope_path(machine.host_identity())
    _enter_harness_or_exit(scope)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)  # meshes and converted files go below it
    _refuse_foreign_disk([out] + ([args.extra_mesh.partition("=")[2]] if args.extra_mesh else []), scope)
    print(f"{TOKEN_VAR}: from {ensure_valence_token()}")
    manifest, prepared = build(args)
    (out / "evidence").mkdir(parents=True, exist_ok=True)
    (out / "campaign.json").write_text(json.dumps(manifest, sort_keys=True, allow_nan=False))
    (out / "evidence" / "prepared.json").write_text(json.dumps(prepared, sort_keys=True, allow_nan=False))
    missing = sorted(manifest["missing"])
    print(f"manifest: {out / 'campaign.json'}  missing evidence: {missing or 'none'}")
    print("operations: " + ", ".join(prepared["operations"]["selected"]) +
          (f"  (skipped: {', '.join(prepared['operations']['skipped'])})" if prepared["operations"]["skipped"] else ""))
    print(f"next: CHILMESH_FAIR_PYTHON={sys.executable} bash benchmarks/competitors/scripts/run_fair_codespace.sh "
          f"--preflight --manifest {out / 'campaign.json'} --out {out / 'run'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
