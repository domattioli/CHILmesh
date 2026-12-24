# Competitor benchmark harness

Measures CHILmesh against adcircpy, ocsmesh, thalassa, xarray, oceanmesh and OceanMesh2D.
ocsmesh runs only in the fair comparison (schema v2).
The harness is not part of the sdist (`prune benchmarks`) and needs Python 3.11 or newer.

Two workflows run:

- **W2**: mesh read, mesh construction with adjacencies and layers (C++ vs Python backend), point location and render.
  The metrics `adj_cpp_s` and `adj_python_s` time construction with adjacencies and layers. The C++
  backend builds all adjacency tables and the layer peel. CHILmesh falls back to Python when the installed `chilmesh-cpp` is
  older than 0.6.3, or when a vertex id is outside the mesh. A fair `adjacency-cpp` or `adjacency-python` record is
  therefore valid only if the worker reports that both parts ran on the requested backend.
- **W1**: pre-run mesh QA and repair. Track 1 freezes topology and pins the boundary. Track 2 allows a full clean.

## Setup

1. Install CHILmesh in the main environment: `pip install -e .`
2. Create one environment per competitor from `envs/requirements-<tool>.txt`. Competitors are never added to `pyproject.toml`.
   GPL tools (adcircpy, oceanmesh) run only as standalone subprocess scripts from `adapters/`. CHILmesh never imports them.
3. Point the harness at each environment's interpreter:
   `CHILMESH_BENCH_PY_ADCIRCPY`, `CHILMESH_BENCH_PY_THALASSA`, `CHILMESH_BENCH_PY_XARRAY`, `CHILMESH_BENCH_PY_OCEANMESH`.
   A tool with no variable set is recorded as `not-run`, with the reason.
   OceanMesh2D runs through GNU Octave and needs `octave` on `PATH`.
4. Set `VALENCE_TOKEN`. Meshes come only from Valence through `chilmesh.registry`.
   A mesh that Valence does not serve yet is recorded as `not-run`: "mesh not yet served by Valence". There is no local or NOAA fallback.
5. Create `rights.json` by hand. A mesh with no entry that allows publishing is excluded from the published tables.

## Run

Real runs are opt-in. Without `CHILMESH_RUN_BENCH=1` the commands exit with code 2.

```
CHILMESH_RUN_BENCH=1 python -m benchmarks.competitors w2 --mesh WNAT_Hagen --out results/w2 --cache cold
CHILMESH_RUN_BENCH=1 python -m benchmarks.competitors w1 --mesh Shinnecock --out results/w1
python -m benchmarks.competitors report --records results/w2 --workflow w2 --published --rights rights.json
```

## NOAA auxiliary inputs (`--aux-dir`)

Station sampling and the render metric read these files from the `--aux-dir` directory:

| File | Content |
|---|---|
| `coops_stations.json` | CO-OPS station list (`{"stations": [{"lat", "lng"}, ...]}`) |
| `points.cwl.nc` | Station time series. Variables `x`, `y`, `zeta`. The reference per station is the max over time of `zeta`. |
| `maxele.63.nc` | STOFS max-elevation field, one value per mesh node, variable `zeta_max` |

`station_max_abs_diff` is the max absolute difference between the `maxele.63.nc` field sampled at the stations
(inverse-distance over the containing element) and the peak `zeta` from `points.cwl.nc`. The render metric draws
the same field. Mesh nodal z (bathymetry) is never used for either.

- `coops_stations.json` or `points.cwl.nc` absent: station sampling is `not-run`, "NOAA inputs not fetched".
- `maxele.63.nc` absent: station sampling is `not-run`, "NOAA inputs not fetched (maxele)". The render cell is `not applicable` with the same reason.
- `maxele.63.nc` present but without `zeta_max`, or with a node count that differs from the mesh: the record is `failed`, with the reason.

## Cold cache

A published timing must be a cold-cache timing. Before each run, flush the file cache:

- Linux: `sync; echo 3 | sudo tee /proc/sys/vm/drop_caches`
- macOS: `sudo purge`

Pass `--cache cold` only after flushing. Warm and unknown runs are flagged and left out of the published table.

## Reproduction by a second person

A result counts as reproduced when a second person, on their own machine, follows this runbook and gets records
with the same status for each tool and mesh. Each record stores the machine description, tool versions, the mesh
SHA-256 and the CHILmesh git SHA, so differences can be traced.

## Records

Each run writes one JSON record (`schema_version` 1) with status `ok`, `failed`, `not-run` or `invalid`.
A cell that a tool cannot produce is `not applicable` with a stated reason. The report step fails if any
tool x metric cell has no value, no failure reason and no justified `not applicable`.

## Fair comparison (schema v2)

The legacy commands above preserve historical W1/W2 behavior. Their cache labels,
first-value tables and schema-v1 records cannot establish fair-comparison eligibility.
The commands below are the offline checks. Synthetic tests do not replace a real campaign.

```bash
python -m benchmarks.competitors fair-preflight --manifest campaign.json --out results/fair
# Later, with operator authorization and all prerequisites satisfied:
CHILMESH_RUN_BENCH=1 python -m benchmarks.competitors fair-run --manifest campaign.json --out results/fair
python -m benchmarks.competitors fair-report --campaign results/fair
python -m benchmarks.competitors fair-report --campaign results/fair --published --rights rights.json --claims claims.json
```

Preflight itself is read-only: no downloads, measured children or cache reset. (The Codespace wrapper
runs `cgroups setup` before it; see below.) It checks
the frozen manifest, physical locks, common Python 3.11 realpath/digest, host and
allocation, readable cgroup OOM counters, reset permission and load observability.
Real exact direct/transitive/native locks and successful install/import compatibility
must be supplied; placeholder locks block execution. Every environment and the
parent use the same declared base Python. Four thread variables (OMP, OPENBLAS,
MKL and NUMEXPR thread counts) must equal 1.

Preparation is explicit. Beside `campaign.json`, provide `evidence/prepared.json`
with `identities` and `commands` keyed by frozen repeat ID, `references` keyed by
manifest mesh alias, and optional `conversions` keyed by repeat ID. A tool-keyed
conversion remains supported for a single source; repeat keys bind distinct sources
in multi-mesh campaigns. These are the `run_fair_campaign` API inputs, with full
RepeatRecord identity and MeshReference/ConversionReference objects, not invented
pins or source-count defaults. Acquire inputs only through `valence.fetch_mesh_file`
and `reference_from_fetch`; use `campaign.prepare_conversion` for independent
reader-specific conversion. Prepare references, inputs, queries and conversions
before scheduling. The CLI does not download a replacement source or invent
preparation when this file is absent: it writes the full scheduled matrix as
reasoned not-run/not-comparable outcomes and exits 1.

For the Codespace wrapper, declare the same base interpreter and default to preflight:

```bash
CHILMESH_FAIR_PYTHON=/absolute/base/python3.11 bash benchmarks/competitors/scripts/run_fair_codespace.sh --manifest campaign.json --out results/fair
CHILMESH_RUN_BENCH=1 CHILMESH_FAIR_PYTHON=/absolute/base/python3.11 bash benchmarks/competitors/scripts/run_fair_codespace.sh --run --manifest campaign.json --out results/fair
```

### Codespace or ssh shell, unattended

Run the steps in this order from the repository root on the Linux host, as root, with the base
interpreter declared once:

```bash
export CHILMESH_FAIR_PYTHON=/usr/local/bin/python3.11
bash benchmarks/competitors/scripts/run_fair_codespace.sh --prepare --out-dir results/fair --skip-netcdf
bash benchmarks/competitors/scripts/run_fair_codespace.sh --preflight --manifest results/fair/campaign.json --out results/fair/run
CHILMESH_RUN_BENCH=1 bash benchmarks/competitors/scripts/run_fair_codespace.sh --run --manifest results/fair/campaign.json --out results/fair/run
```

- **Cgroup setup comes first, in every mode.** The wrapper runs `python -m benchmarks.competitors.cgroups setup`
  before prepare and before preflight. Setup is idempotent: an existing layout is reused. The order
  matters because `host_id` hashes the cgroup path. A campaign prepared before the harness cgroup exists
  never matches the host at preflight. `prepare_fair_campaign` therefore refuses to run until the layout is
  ready, and `--prepare` stops if setup fails. With `--preflight` and `--run` a failed setup is reported and
  preflight records the layout reasons. The wrapper takes the output lock before setup, so a refused second
  controller leaves the layout alone. No manual `cgroups setup` is needed on a fresh Codespace.
- **`VALENCE_TOKEN` in `gh codespace ssh` shells.** Codespaces user secrets are not exported in ssh shells.
  When `VALENCE_TOKEN` is unset, `prepare_fair_campaign` reads that one key (and no other) from
  `/workspaces/.codespaces/shared/user-secrets-envs.json` into its own process environment. It never prints
  the value, never writes it to disk and never passes it on a command line. If the variable is still missing,
  prepare stops with a message that names `VALENCE_TOKEN`. An exported `VALENCE_TOKEN` always wins.
- **Skipping NetCDF.** By default prepare schedules four operations: `parse`, `parse-netcdf`, `adjacency-cpp`
  and `adjacency-python`. `--skip-netcdf` is opt-in. It drops the `parse-netcdf` cells and skips the NetCDF
  conversion for both readers. The selection is recorded in the manifest (`operations`, which fixes the
  frozen schedule) and in `evidence/prepared.json` under `operations` (`selected` and `skipped` with the
  reason). Prepare also prints the selected operations. A campaign without NetCDF cannot support
  conversion / NetCDF statements.
- **One disk.** The load check counts I/O on one device: the disk of the repo folder. In a container, bind-mount the
  checkout (`-v "$PWD":/workspace`); a checkout inside the image has no countable disk. The output folder, the meshes
  and the converted files must be on that same disk. Several bind mounts of one host disk are fine. Prepare and
  preflight refuse any other layout.
- **Installed commit.** The measured CHILmesh is the one installed when the image was built. `docker/fair_envs.sh`
  records its commit in `environments.json`. Prepare refuses if that commit is not the HEAD of the repo folder, if it
  was not recorded, or if the tree had uncommitted changes. After a new commit, rebuild the image.
- **Fixed versions.** `docker/Dockerfile.fair` names the base image by digest. Every Python package comes from the reviewed
  locks `envs/requirements-<tool>-fair.lock`, and the build stops when an installed set differs from its lock. `chilmesh`
  and `chilmesh-cpp` are built from the same checkout. `FAIR_RESOLVE=1 docker/fair_envs.sh` makes new locks for review;
  prepare refuses an image built that way. The workflow `fair-image-build.yml` builds the image and imports every tool.
- **Exit codes.** The wrapper appends the exit code of cgroup setup, preflight and `fair-run` to
  `<out>/run.log`, one dated line each, so an unattended run leaves its result next to its evidence.
- **Stop early.** `--run --stop-early` ends the campaign with exit code 3 after the first run that the gate would refuse:
  an invalid run, a CHILmesh failure, a wrong output, or a competitor that failed for another reason than its own limit.
  The runs that are left are recorded as `not-run`. A competitor that hits its time or memory limit is a result.
  `--no-archive` skips `evidence-archive.tar.gz`.
- **Thread count.** `OMP_NUM_THREADS=1` makes plain `nproc` report 1. Use `nproc --all` to read the core
  count of the host.

### Accept or refuse a finished campaign

```bash
python -m benchmarks.competitors fair-gate --campaign results/fair/run --commit FULL_SHA [--mesh-sha256 HEX]
```

Exit code 0 means: the five cells (`parse` with chilmesh, adcircpy and ocsmesh; `adjacency-cpp` and `adjacency-python`) and
all their repeats are present; every run is `ok`, or a competitor was stopped by its own limit during the read; every output
matches the independent reference; both adjacency parts ran on the backend that the cell names; the sample, load and cache
checks pass when they are computed again from the saved samples; the measured commit is `--commit`. A spread above 10% is
a note, not a failure. The gate needs no mesh and no `result.json`, and records name their files relative to the campaign
folder, so it gives the same answer on a downloaded copy. `fair-report` describes a campaign; it does not accept one.

### Rerun

Run the whole mesh again as a new campaign, never single runs:
`--prepare ... --campaign-id NEW --replaces OLD_CAMPAIGN/OLD_SERIES --rationale "why"`. The first series of a campaign is
called `original`; the series of a rerun has the name of its campaign.

### One paid Google machine

`scripts/gce/make_vm.py` writes the machine request. The mesh list (`--mesh`, default STOFS2D alone), the time limit
(`--max-run-s`), the machine type and the disk size are inputs. The repeats are not an input: `campaign.REPEATS` sets them.
The project name is an argument, so keep the written request out of the repository.

The machine first tries an upload to the bucket, and deletes itself when that fails. `scripts/check_mesh.py mesh` then gets
every mesh and stops the machine when a file does not have the expected SHA-256, or when memory or disk is too small.
`check_mesh.py prepared` requires a verified reference and a command for every scheduled cell. It then does one untimed run
per tool, under the limits of the mesh class, and compares the output with the reference as the timed runs do. CHILmesh must
use the C++ backend in it. The other tools read STOFS2D only in the timed runs, because one read is slow.
Both checks write their reason to `vm.log` and `stop-reason.txt`. The machine deletes itself after a stop and after the last run.

The meshes run in the order ENPAC2003, STOFS2D, EC2015, without NetCDF. Each one runs with `--stop-early` and then goes through
`fair-gate`. When the first mesh of the job is not accepted, the job ends; a later mesh ends only itself. EC2015 needs
`--ec2015-sha256`, the hash from the record of an earlier run. All meshes come through Valence; `--ec2015-from bucket` is the
exception for a time when Valence does not serve EC2015. `--replaces` and `--rationale` are for a job with one mesh.
Mesh files, reference files and `raw/*/result.json` are never uploaded, and no archive is built.

What counts as the right output: the same IDs, coordinates and depths, and for each element the same corners in the same order
around it. The start corner and the direction are free, for every tool, because CHILmesh turns elements that a file lists
clockwise; a global mesh has such elements at the date line. The edges and layers of CHILmesh must fit the elements, and the
gate requires the same edges and layers from all C++ and Python runs of a mesh.

A finished attempt file does not repeat the whole mesh. `adapter_result.output.bulk_output` names the `result.json` that
holds the node and element lists, with its SHA-256.

The wrapper never installs packages or publishes. It serializes output controllers;
Python also holds a host-wide campaign lock across output directories. Run mode
retains `evidence/`, immutable `attempts/`, `raw/` sample/diagnostic files and a new
`evidence-archive.tar.gz`. Existing attempts and archives are never overwritten.
A replacement requires a new manifest/series/output, the superseded series ID and
a rationale; no success selection across series. Five repeats are required for
small meshes, three for STOFS. A failed or invalid attempt makes its series incomplete;
all three metrics must have range/median <=10% to support claims.

Each fresh child follows one protocol: a one-second load baseline; `sync` and write
`3` to drop_caches with ordered status/timestamp and lower `Cached:` evidence; launch;
imports; READY/GO; START/materialized operation/END; ACK; output verification.
A `--cache cold` label cannot satisfy this protocol. Load is observed every 100 ms;
unrelated CPU >5 percentage points of one core or I/O >1 MiB/s invalidates evidence.
Unknown load/cache/runtime evidence also invalidates comparison.

Child-only VmRSS samples use a 10 ms cadence; gaps >20 ms, descendants or missing
baseline/region samples invalidate memory. Whole-process sampled peak covers launch
through END, including imports. Growth is max(0, region peak minus pre-START baseline),
an upper bound affected by allocator retention and mapped pages, not total mesh
allocation. Shorter spikes can be missed. Verification is outside both windows;
wait4 lifetime peak is a separate diagnostic. Watchdogs cover startup through exit:
600 s / 8 GiB for small meshes, 1800 s / 48 GiB for STOFS. RSS-limit, timeout,
cgroup-evidenced kernel OOM and unknown signal stay distinct failures. Interruptions
retain active partial evidence and every unstarted cell.

Fair reports recompute saved hashes, full declared schedule coverage and exact
series summaries offline. Reference metadata and sample/stdout/stderr sidecars are
hash checked before rights filtering. Native fort.14, conversion / NetCDF,
CHILmesh-only and not-comparable sections remain distinct. Thalassa/xarray have no
native fort.14 comparison; oceanmesh/OceanMesh2D remain W1-only with explicit reasons.
NetCDF conversion cost, measured read cost and their end-to-end sum stay separate.

All public results default to denied rights, including WNAT_Hagen and the other
three meshes. An entry must transcribe an actual permitting Valence ruling; the
following illustrates its format and grants no permission:

```json
{
  "STOFS": {
    "mesh": "STOFS",
    "exact_version": "EXACT-SERVED-VERSION",
    "publish_results": true,
    "citation": "https://github.com/Valence/Valence/issues/123",
    "ruling_date": "2026-11-10",
    "scope": "publication of benchmark results",
    "evidence_sha256": "SHA256-OF-RETAINED-AUTHORITATIVE-RULING"
  }
}
```

Citations identify a GitHub Valence repository/owner issue or PR (`pull/N`); review
its authority and retain the ruling evidence hash. Missing, denied, ambiguous,
undated or version-mismatched rulings exclude all measurements, including failure
numbers and claim diagnostics. Public exclusions contain only mesh names/reasons.
Admitted meshes show the citation/date/scope/hash. Legacy `apply_rights` remains
unchanged for historical workflows.

Claims are a JSON list of proposals with `claim_id`, `template: "less"`, numerator
and denominator cell IDs, `mesh`, `exact_version`, `operation`, `metric`, `unit`,
`direction: "lower"`, `formula: "100*(B-A)/B"` and
`resource_condition_reference` equal to the manifest SHA-256. Supported metrics are
`operation_elapsed_s` (seconds), `rss_whole_process_peak_bytes` and `rss_growth_bytes`
(bytes). The denominator is B and must be positive. Both cells must be native,
like-for-like, verified, complete, stable across every metric, condition-valid and
rights-cleared. Accepted bounded sentences cite versions, medians, spreads, repeats,
series, resource scope and raw hashes. Free prose and historical memory claims
cannot be certified. Exit 0 means valid command artifacts; recorded tool failures
alone are not controller errors. Exit 2 means malformed arguments/missing opt-in;
exit 1 means preflight, coverage, integrity, publication or claim-gate failure.
