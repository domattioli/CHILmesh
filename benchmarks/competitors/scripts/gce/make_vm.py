"""Write the Google Compute request for one fair bench run.

Usage: python make_vm.py PROJECT SERVICE_ACCOUNT SHA LABEL OUT.json [--mesh KEY ...] [--max-run-s N]
This only writes a file. POST it to the zone's instances URL to start (and pay for) the machine.
OUT.json names the project, so keep it out of the repository.
The machine needs, in PROJECT: the bucket PROJECT-results (with input/ec2015.14 for ec2015), and the secret
valence-token. SHA must be on GitHub. The machine checks every mesh before any timed run, uploads after every
run and deletes itself; Google deletes it after --max-run-s.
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
# key: (source, Valence name or path in the bucket, seconds for its check, preparation and timed runs)
MESHES = {
    "stofs2d": ("valence", "STOFS2DGlobal_v2.1.14", 21600),
    "enpac2003": ("valence", "EasternPacific_ENPAC2003.14", 3600),
    "ec2015": ("bucket", "input/ec2015.14", 5400),
}


def run_limit(meshes):
    return SETUP_S + sum(MESHES[key][2] for key in meshes) + STOP_MARGIN_S


def request(project, account, sha, label, *, meshes=("stofs2d",), max_run_s=None, machine=MACHINE, disk_gb=DISK_GB):
    if not re.fullmatch("[0-9a-f]{40}", sha):
        raise ValueError("give the full commit SHA")
    if not re.fullmatch("[a-z0-9]([a-z0-9-]{0,40}[a-z0-9])?", label):
        raise ValueError("label: lower case letters, digits and hyphens only")
    if not meshes or len(set(meshes)) != len(meshes) or set(meshes) - set(MESHES):
        raise ValueError(f"meshes: each at most once, from {', '.join(MESHES)}")
    max_run_s = run_limit(meshes) if max_run_s is None else max_run_s
    if max_run_s < SETUP_S + STOP_MARGIN_S:
        raise ValueError(f"time limit must be at least {SETUP_S + STOP_MARGIN_S} s")
    values = {"PROJECT": project, "SHA": sha, "LABEL": label, "MAX_RUN_S": str(max_run_s),
              "STOP_S": str(max_run_s - STOP_MARGIN_S),
              "MESHES": "\n".join(f"{key} {MESHES[key][0]} {MESHES[key][1]}" for key in meshes)}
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
    a = ap.parse_args(argv)
    try:
        body = request(a.project, a.account, a.sha, a.label, meshes=a.mesh or ["stofs2d"], max_run_s=a.max_run_s,
                       machine=a.machine, disk_gb=a.disk_gb)
    except ValueError as exc:
        ap.error(str(exc))
    Path(a.out).write_text(json.dumps(body))
    print(f"{a.out}: {body['name']} on {a.machine}, meshes {', '.join(a.mesh or ['stofs2d'])}, "
          f"deleted by Google after {body['scheduling']['maxRunDuration']['seconds']} s")


if __name__ == "__main__":
    main()
