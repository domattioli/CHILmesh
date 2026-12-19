"""SC-005: no GPL competitor imports outside adapters/, no GPL text in the repo."""
from __future__ import annotations

import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ADAPTERS = REPO / "benchmarks" / "competitors" / "adapters"
SCAN_DIRS = ["src", "scripts", "tests", "benchmarks", "docs"]
SKIP_PARTS = {"__pycache__", ".git", "build", "target", ".venv", "venv", "node_modules"}
IMPORT_RE = re.compile(r"^\s*(?:import|from)\s+(oceanmesh|adcircpy)\b", re.M)
# Built by concatenation so this file does not match itself.
GPL_MARKERS = ["GNU GENERAL " + "PUBLIC LICENSE", "GNU AFFERO " + "GENERAL PUBLIC", "GNU LESSER " + "GENERAL PUBLIC"]
TEXT_SUFFIXES = {".py", ".md", ".txt", ".toml", ".cfg", ".m", ".rst", ".yml", ".yaml", ".in"}


def _files(suffixes):
    for d in SCAN_DIRS:
        root = REPO / d
        if not root.exists():
            continue
        for p in root.rglob("*"):
            if p.is_file() and p.suffix in suffixes and not (set(p.parts) & SKIP_PARTS):
                yield p


def test_no_gpl_imports_outside_adapters():
    bad = []
    for p in _files({".py"}):
        if ADAPTERS in p.parents or p == Path(__file__).resolve():
            continue
        if IMPORT_RE.search(p.read_text(encoding="utf-8", errors="ignore")):
            bad.append(str(p.relative_to(REPO)))
    assert not bad, f"GPL competitor imported outside adapters/: {bad}"


def test_no_gpl_license_text_in_repo():
    bad = []
    for p in _files(TEXT_SUFFIXES):
        text = p.read_text(encoding="utf-8", errors="ignore").upper()
        if any(m in text for m in GPL_MARKERS):
            bad.append(str(p.relative_to(REPO)))
    assert not bad, f"GPL text found: {bad}"


def test_adapters_are_standalone_scripts_not_package_imports():
    """Harness code must never import adapters; they run as subprocesses only."""
    bad = []
    for p in _files({".py"}):
        if ADAPTERS in p.parents or p == Path(__file__).resolve():
            continue
        if re.search(r"^\s*(?:import|from)\s+[\w.]*adapters\b", p.read_text(encoding="utf-8", errors="ignore"), re.M):
            bad.append(str(p.relative_to(REPO)))
    assert not bad, f"adapters imported in-process: {bad}"


def test_benchmarks_pruned_from_sdist():
    assert "prune benchmarks" in (REPO / "MANIFEST.in").read_text().splitlines()


# Harness modules a GPL adapter process may load: standard library + numpy only (checked below).
ADAPTER_HARNESS = {'benchmarks.competitors.protocol', 'benchmarks.competitors.phase.canonical',
                   'benchmarks.competitors.phase.child'}


def _imported(path):
    import ast
    for node in ast.walk(ast.parse(path.read_text())):
        if isinstance(node, ast.ImportFrom):
            if node.module == 'benchmarks.competitors.phase':
                yield from (f'{node.module}.{a.name}' for a in node.names)
            else:
                yield node.module or ''
        elif isinstance(node, ast.Import):
            yield from (a.name for a in node.names)


def test_fair_adapter_harness_imports_only_protocol():
    for path in list(ADAPTERS.glob('*_read.py')) + list(ADAPTERS.glob('adcircpy_*.py')):
        names = list(_imported(path))
        assert all(not name.startswith('benchmarks.') or name in ADAPTER_HARNESS for name in names), (path, names)


def test_adapter_harness_modules_import_only_stdlib_numpy_and_each_other():
    import sys
    for module in ADAPTER_HARNESS:
        path = REPO / (module.replace('.', '/') + '.py')
        for name in _imported(path):
            top = name.split('.')[0]
            assert name in ADAPTER_HARNESS or top in sys.stdlib_module_names or top in ('numpy', '__future__'), (module, name)
