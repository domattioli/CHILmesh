"""Write the Google Compute request for one fair bench run (ENPAC2003 and EC2015).

Usage: python make_vm.py PROJECT SERVICE_ACCOUNT SHA LABEL OUT.json
This only writes a file. POST it to the zone's instances URL to start (and pay for) the machine.
The machine needs, in PROJECT: the bucket PROJECT-results with input/ec2015.14, and the secret
valence-token. It uploads after every run and deletes itself; Google deletes it after MAX_RUN_S.
"""
import json
import sys
from pathlib import Path

ZONE = "us-central1-a"
MACHINE = "n2d-highmem-16"
MAX_RUN_S = 8880  # keep above STOP in startup.sh.in


def request(project, account, sha, label):
    if len(sha) != 40:
        raise ValueError("give the full commit SHA")
    script = (Path(__file__).with_name("startup.sh.in").read_text()
              .replace("@PROJECT@", project).replace("@SHA@", sha).replace("@LABEL@", label))
    return {
        "name": f"chilmesh-bench-{label}",
        "machineType": f"zones/{ZONE}/machineTypes/{MACHINE}",
        "disks": [{"boot": True, "autoDelete": True, "initializeParams": {
            "sourceImage": "projects/debian-cloud/global/images/family/debian-12",
            "diskSizeGb": "100", "diskType": f"zones/{ZONE}/diskTypes/pd-balanced"}}],
        "networkInterfaces": [{"network": "global/networks/default",
                               "accessConfigs": [{"type": "ONE_TO_ONE_NAT", "name": "nat"}]}],
        "scheduling": {"provisioningModel": "STANDARD", "automaticRestart": False,
                       "onHostMaintenance": "TERMINATE", "maxRunDuration": {"seconds": str(MAX_RUN_S)},
                       "instanceTerminationAction": "DELETE"},
        "serviceAccounts": [{"email": account, "scopes": ["https://www.googleapis.com/auth/cloud-platform"]}],
        "metadata": {"items": [{"key": "startup-script", "value": script},
                               {"key": "serial-port-logging-enable", "value": "false"},
                               {"key": "block-project-ssh-keys", "value": "false"}]},
        "labels": {"purpose": "chilmesh-bench"},
    }


if __name__ == "__main__":
    *args, out = sys.argv[1:]
    Path(out).write_text(json.dumps(request(*args)))
