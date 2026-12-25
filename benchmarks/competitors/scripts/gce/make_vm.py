"""Write the Google Compute request for one fair bench run.

Usage: python make_vm.py PROJECT SERVICE_ACCOUNT SHA LABEL OUT.json [--mesh KEY ...] [--max-run-s N]
           [--ec2015-sha256 HEX] [--ec2015-from valence:NAME|bucket] [--replaces CAMPAIGN/SERIES --rationale TEXT]
This only writes a file. POST it to the zone's instances URL to start (and pay for) the machine.
OUT.json names the project, so keep it out of the repository.
The machine needs, in PROJECT: the bucket PROJECT-results and the secret valence-token. SHA must be on GitHub. The machine checks every mesh before any timed run, uploads after every
run and deletes itself; Google deletes it after --max-run-s.
The meshes always run in the order of MESHES: the first one finds faults cheaply, and a bad run on it ends the job.
Every mesh comes through Valence. "--ec2015-from bucket" reads input/ec2015.14 from the bucket instead.
ec2015 needs --ec2015-sha256, the hash in the record of an earlier run; the machine compares the file with it.
The repeats per mesh are the harness's own rule (campaign.REPEATS) and are not an input.
"""
import argparse
import json
import re
from pathlib import Path

ZONE = "us-central1-a"
MACHINE = "n2d-highmem-16"
DISK_GB = 500  # pd-balanced: a larger disk also reads faster
SETUP_S = 2400  # packages, image build, container
STOP_MARGIN_S = 480  # from the end of the last run to the forced delete: last upload and self-delete
# In run order. key: (source, Valence name or path in the bucket, seconds for its check, preparation and timed runs)
MESHES = {
    "enpac2003": ("valence", "EasternPacific_ENPAC2003.14", 3600),
    "stofs2d": ("valence", "STOFS2DGlobal_v2.1.14", 21600),
    "ec2015": ("valence", "EC2015", 5400),
}


EC2015_BUCKET = ("bucket", "input/ec2015.14")


def run_limit(meshes):
    return SETUP_S + sum(MESHES[key][2] for key in meshes) + STOP_MARGIN_S


def request(project, account, sha, label, *, meshes=("stofs2d",), max_run_s=None, machine=MACHINE, disk_gb=DISK_GB,
            ec2015_sha256=None, ec2015_from=None, replaces=None, rationale=None):
    if not re.fullmatch("[0-9a-f]{40}", sha):
        raise ValueError("give the full commit SHA")
    if not re.fullmatch("[a-z0-9]([a-z0-9-]{0,40}[a-z0-9])?", label):
        raise ValueError("label: lower case letters, digits and hyphens only")
    if not meshes or len(set(meshes)) != len(meshes) or set(meshes) - set(MESHES):
        raise ValueError(f"meshes: each at most once, from {', '.join(MESHES)}")
    meshes = [key for key in MESHES if key in meshes]
    source = {key: MESHES[key][:2] for key in meshes}
    if "ec2015" in meshes:
        if not re.fullmatch("[0-9a-f]{64}", ec2015_sha256 or ""):
            raise ValueError("ec2015 needs --ec2015-sha256 from the record of an earlier run (64 hex digits)")
        if ec2015_from == "bucket":
            source["ec2015"] = EC2015_BUCKET
        elif ec2015_from:
            if not re.fullmatch(r"valence:[A-Za-z0-9_.-]+", ec2015_from):
                raise ValueError("--ec2015-from: valence:NAME or bucket")
            source["ec2015"] = ("valence", ec2015_from.partition(":")[2])
    elif ec2015_sha256 or ec2015_from:
        raise ValueError("--ec2015-sha256 and --ec2015-from need the mesh ec2015")
    if replaces or rationale:
        if len(meshes) != 1:
            raise ValueError("a rerun replaces the series of one whole mesh: give exactly one --mesh")
        if not re.fullmatch(r"[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+", replaces or "") or replaces.partition("/")[0] == f"fair-{meshes[0]}-{label}":
            raise ValueError("--replaces: CAMPAIGN/SERIES of the old run")
        if not re.fullmatch(r"[A-Za-z0-9 .,:;()_/-]{10,300}", (rationale or "").strip()):
            raise ValueError("--rationale: 10 to 300 plain characters")
    max_run_s = run_limit(meshes) if max_run_s is None else max_run_s
    if max_run_s < SETUP_S + STOP_MARGIN_S:
        raise ValueError(f"time limit must be at least {SETUP_S + STOP_MARGIN_S} s")
    values = {"PROJECT": project, "SHA": sha, "LABEL": label, "MAX_RUN_S": str(max_run_s),
              "STOP_S": str(max_run_s - STOP_MARGIN_S),
              "MESHES": "\n".join(" ".join((key, *source[key], ec2015_sha256 if key == "ec2015" else "-")) for key in meshes),
              "REPLACES": replaces or "", "RATIONALE": (rationale or "").strip()}
    script = Path(__file__).with_name("startup.sh.in").read_text()
    for key, value in values.items():
        script = script.replace(f"@{key}@", value)
    return {
        "name": f"chilmesh-bench-{label}",
        "machineType": f"zones/{ZONE}/machineTypes/{machine}",
        "disks": [{"boot": True, "autoDelete": True, "initializeParams": {
            "sourceImage": "projects/debian-cloud/global/images/family/debian-12",
            "diskSizeGb": str(disk_gb), "diskType": f"zones/{ZONE}/diskTypes/pd-balanced"}}],
        "networkInterfaces": [{"network": "global/networks/default",
                               "accessConfigs": [{"type": "ONE_TO_ONE_NAT", "name": "nat"}]}],
        "scheduling": {"provisioningModel": "STANDARD", "automaticRestart": False,
                       "onHostMaintenance": "TERMINATE", "maxRunDuration": {"seconds": str(max_run_s)},
                       "instanceTerminationAction": "DELETE"},
        "serviceAccounts": [{"email": account, "scopes": ["https://www.googleapis.com/auth/cloud-platform"]}],
        "metadata": {"items": [{"key": "startup-script", "value": script},
                               {"key": "serial-port-logging-enable", "value": "false"},
                               {"key": "block-project-ssh-keys", "value": "false"}]},
        "labels": {"purpose": "chilmesh-bench"},
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("project", "account", "sha", "label", "out"):
        ap.add_argument(name)
    ap.add_argument("--mesh", action="append", choices=sorted(MESHES), help="repeat for more meshes; default: stofs2d alone")
    ap.add_argument("--max-run-s", type=int, help="Google deletes the machine after this; default: from the mesh list")
    ap.add_argument("--machine", default=MACHINE)
    ap.add_argument("--disk-gb", type=int, default=DISK_GB)
    ap.add_argument("--ec2015-sha256", help="hash of the EC2015 file in the record of an earlier run")
    ap.add_argument("--ec2015-from", help="valence:NAME (default valence:EC2015) or bucket")
    ap.add_argument("--replaces", metavar="CAMPAIGN/SERIES", help="rerun of one whole mesh: the series that it replaces")
    ap.add_argument("--rationale", help="why the old series is replaced")
    a = ap.parse_args(argv)
    chosen = a.mesh or ["stofs2d"]
    try:
        body = request(a.project, a.account, a.sha, a.label, meshes=chosen, max_run_s=a.max_run_s,
                       machine=a.machine, disk_gb=a.disk_gb, ec2015_sha256=a.ec2015_sha256, ec2015_from=a.ec2015_from,
                       replaces=a.replaces, rationale=a.rationale)
    except ValueError as exc:
        ap.error(str(exc))
    Path(a.out).write_text(json.dumps(body))
    print(f"{a.out}: {body['name']} on {a.machine}, meshes {', '.join(key for key in MESHES if key in chosen)}, "
          f"deleted by Google after {body['scheduling']['maxRunDuration']['seconds']} s")


if __name__ == "__main__":
    main()
