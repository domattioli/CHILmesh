"""Release metadata consistency (#367): licence expression, authors, classifier.

Stdlib only (plus ``packaging`` when present). The repo files are read as text,
so no YAML dependency is needed. Skipped when the source tree is not beside
``tests/`` (for example when the tests run against an installed wheel).
"""
from __future__ import annotations

import json
import re
import tomllib
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
PYPROJECT = ROOT / "pyproject.toml"
CPP_DIR = ROOT / "src" / "chilmesh_cpp"
CPP_PYPROJECT = CPP_DIR / "pyproject.toml"

pytestmark = pytest.mark.skipif(
    not (PYPROJECT.is_file() and CPP_PYPROJECT.is_file()),
    reason="source tree not available beside tests/",
)

AUTHORS = ["Dominik O. Mattioli", "Ethan J. Kubatko"]
LICENCE_FILES = ["LICENSE", "LICENSE-AI.md", "NOTICE"]


def _toml(path: Path) -> dict:
    with path.open("rb") as fh:
        return tomllib.load(fh)


def _project() -> dict:
    return _toml(PYPROJECT)["project"]


def _cpp_project() -> dict:
    return _toml(CPP_PYPROJECT)["project"]


def _reuse_expression() -> str:
    text = (ROOT / "REUSE.toml").read_text(encoding="utf-8")
    first = _toml(ROOT / "REUSE.toml")["annotations"][0]
    assert first["path"] == "**", text[:200]
    return first["SPDX-License-Identifier"]


def _cff_text() -> str:
    return (ROOT / "CITATION.cff").read_text(encoding="utf-8")


def _cff_top_level(key: str) -> str | None:
    m = re.search(rf"^{re.escape(key)}:[ \t]*(.+?)[ \t]*$", _cff_text(), re.M)
    return m.group(1).strip().strip("\"'") if m else None


def _cff_authors() -> list[str]:
    """Return 'Given Family' for each software author (top-level authors block)."""
    block = re.search(r"^authors:\n((?:[ \t]+.*\n|\n)+)", _cff_text(), re.M)
    assert block, "CITATION.cff has no top-level authors block"
    text = block.group(1)
    families = re.findall(r"family-names:[ \t]*(.+)", text)
    givens = re.findall(r"given-names:[ \t]*(.+)", text)
    assert len(families) == len(givens)
    return [f"{g.strip()} {f.strip()}" for f, g in zip(families, givens)]


def test_t1_authors_and_licence_expression():
    expected_expr = _reuse_expression()
    for project in (_project(), _cpp_project()):
        names = [a["name"] for a in project["authors"]]
        assert names == AUTHORS
        assert project["license"] == expected_expr


def test_t2_development_status_is_beta():
    status = [c for c in _project()["classifiers"] if c.startswith("Development Status")]
    assert status == ["Development Status :: 4 - Beta"]


def test_t3_citation_and_zenodo_agree_with_pyproject():
    assert _cff_top_level("license") == "PolyForm-Noncommercial-1.0.0"
    url = _cff_top_level("license-url")
    assert url is not None and re.fullmatch(r"https://.+/LICENSE-AI\.md", url)

    assert _cff_authors() == AUTHORS

    zenodo = json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))
    creators = [c["name"] for c in zenodo["creators"]]
    flipped = [", ".join(reversed(n.rsplit(" ", 1))) for n in AUTHORS]
    assert creators == flipped

    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    bibtex = "author = {Mattioli, Dominik O. and Kubatko, Ethan J.}"
    assert bibtex in readme


def test_t4_conda_recipe_licence_matches():
    conda = ROOT / "conda" / "meta.yaml"
    if not conda.is_file():
        pytest.skip("conda/meta.yaml not present")
    text = conda.read_text(encoding="utf-8")
    m = re.search(r"^[ \t]+license:[ \t]*(.+?)[ \t]*$", text, re.M)
    assert m and m.group(1) == _project()["license"]
    files = re.search(r"^[ \t]+license_file:[ \t]*\n((?:[ \t]+-[ \t]+.+\n)+)", text, re.M)
    assert files, "license_file must be a YAML list"
    listed = re.findall(r"-[ \t]+(\S+)", files.group(1))
    assert listed == LICENCE_FILES


def test_t5_cpp_ships_licence_files():
    for name in LICENCE_FILES:
        copy = CPP_DIR / name
        assert copy.is_file(), f"missing {copy}"
        assert copy.read_bytes() == (ROOT / name).read_bytes(), f"{name} drifted from the root copy"
    assert _toml(CPP_PYPROJECT)["project"]["license-files"] == LICENCE_FILES

    manifest = (ROOT / "MANIFEST.in").read_text(encoding="utf-8")
    line = next(
        (ln for ln in manifest.splitlines() if ln.startswith("recursive-include src/chilmesh_cpp")),
        "",
    )
    for name in LICENCE_FILES:
        assert name in line.split(), f"MANIFEST.in cpp line does not include {name}"


def test_t6_cpp_version_satisfies_extra():
    packaging_specifiers = pytest.importorskip("packaging.specifiers")
    packaging_requirements = pytest.importorskip("packaging.requirements")
    extras = _project()["optional-dependencies"]["cpp"]
    reqs = [packaging_requirements.Requirement(r) for r in extras]
    cpp_reqs = [r for r in reqs if r.name == "chilmesh-cpp"]
    assert len(cpp_reqs) == 1
    spec: packaging_specifiers.SpecifierSet = cpp_reqs[0].specifier
    assert _cpp_project()["version"] in spec
