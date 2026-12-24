"""docker/fair_envs.sh records the installed commit; pip and Python 3.11 are stubs here."""
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "docker" / "fair_envs.sh"
pytestmark = pytest.mark.skipif(sys.platform != "linux", reason="the image is built on Linux")

STUB = """#!/bin/bash
if [ "$1" = - ]; then exec "$REAL_PYTHON" "$@"; fi
if [ "$1 $2" = "-m venv" ]; then mkdir -p "$3/bin"; cp "$0" "$3/bin/python"; fi
if [ "$1 $2 $3" = "-m pip install" ] && [ -n "$PIP_WRITES" ]; then echo x > "$PIP_WRITES"; fi
if [ "$1 $2 $3" = "-m pip list" ]; then echo tool==1; fi
"""


def _git(repo, *args):
    return subprocess.run(["git", "-c", "safe.directory=*", "-c", "user.name=t", "-c", "user.email=t@example.com",
                           "-C", str(repo), *args], check=True, capture_output=True, text=True).stdout.strip()


@pytest.fixture
def tree(tmp_path):
    repo = tmp_path / "repo"
    repo.mkdir()
    _git(repo, "init", "-q")
    (repo / "f").write_text("1")
    _git(repo, "add", "f")
    _git(repo, "commit", "-qm", "c")
    stub = tmp_path / "python3.11"
    stub.write_text(STUB)
    stub.chmod(0o755)
    return repo, stub


def _run(tree, tmp_path, **env):
    repo, stub = tree
    out = tmp_path / "locks"
    done = subprocess.run(["bash", str(SCRIPT), str(repo), str(out)], capture_output=True, text=True,
                          env={**os.environ, "CHILMESH_FAIR_PYTHON": str(stub), "FAIR_VENV_ROOT": str(tmp_path / "fair"),
                               "REAL_PYTHON": sys.executable, **env})
    return done, (json.loads((out / "environments.json").read_text()) if done.returncode == 0 else None)


def test_clean_tree_of_another_user_is_recorded(tree, tmp_path):
    head = _git(tree[0], "rev-parse", "HEAD")
    # git's own switch for "this folder belongs to somebody else"
    done, doc = _run(tree, tmp_path, GIT_TEST_ASSUME_DIFFERENT_OWNER="1")
    assert done.returncode == 0, done.stderr
    assert (doc["chilmesh_revision"], doc["chilmesh_tree_dirty"]) == (head, False)


def test_uncommitted_change_is_recorded(tree, tmp_path):
    (tree[0] / "f").write_text("2")
    done, doc = _run(tree, tmp_path, GIT_TEST_ASSUME_DIFFERENT_OWNER="1")
    assert doc["chilmesh_tree_dirty"] is True and "uncommitted changes" in done.stderr


def test_files_written_by_the_install_do_not_count(tree, tmp_path):
    done, doc = _run(tree, tmp_path, PIP_WRITES=str(tree[0] / "left-by-pip"))
    assert (tree[0] / "left-by-pip").exists() and doc["chilmesh_tree_dirty"] is False


def test_no_git_history_stops_the_build(tree, tmp_path):
    import shutil
    shutil.rmtree(tree[0] / ".git")
    done, _ = _run(tree, tmp_path, GIT_CEILING_DIRECTORIES=str(tmp_path))
    assert done.returncode == 2 and "cannot read the CHILmesh commit" in done.stderr


def test_repo_commit_is_read_from_a_tree_of_another_user(monkeypatch):
    from benchmarks.competitors import machine
    head = _git(machine.REPO_ROOT, "rev-parse", "HEAD")
    monkeypatch.setenv("GIT_TEST_ASSUME_DIFFERENT_OWNER", "1")
    assert machine.chilmesh_git_sha() == head
