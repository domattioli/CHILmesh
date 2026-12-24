"""The publish workflow refuses a branch and a tag that is not the package version (never run here)."""
import os
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

TEXT = (Path(__file__).resolve().parents[2] / ".github/workflows/publish-pypi.yml").read_text(encoding="utf-8")


def _check(tmp_path, kind, ref, version="1.2.3"):
    (tmp_path / "pyproject.toml").write_text(f'[project]\nversion = "{version}"\n')
    code = textwrap.dedent(TEXT.split("<<'PY'\n", 1)[1].split("          PY\n", 1)[0])
    return subprocess.run([sys.executable, "-c", code], cwd=tmp_path, capture_output=True, text=True,
                          env={**os.environ, "GITHUB_REF_TYPE": kind, "GITHUB_REF_NAME": ref})


@pytest.mark.parametrize("kind, ref, ok", [("tag", "v1.2.3", True), ("tag", "v1.2.4", False), ("tag", "1.2.3", False),
                                           ("branch", "v1.2.3", False), ("branch", "main", False)])
def test_only_the_version_tag_publishes(tmp_path, kind, ref, ok):
    done = _check(tmp_path, kind, ref)
    assert (done.returncode == 0) is ok, done.stderr


def test_checks_come_before_the_upload():
    steps = [TEXT.index(s) for s in ("<<'PY'", "python -m build", "twine check --strict dist/*", "twine upload")]
    assert steps == sorted(steps)
