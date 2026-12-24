# Security Policy

CHILmesh is a Python library for 2D triangular, quadrilateral, and mixed-element
mesh generation and manipulation. It includes a hybrid Python/C++ backend and is
available on PyPI as `chilmesh`. This security policy covers the published package
and source repository.

## Supported versions

| Version | Supported |
|---|---|
| Latest published release on [PyPI](https://pypi.org/project/chilmesh/) | ✅ receives fixes |
| Any older release | ⚠️ best-effort only |

Security fixes go to the latest release first. Patches for older releases are best-effort and not guaranteed.

## Reporting a vulnerability

**Please do not open a public issue for security problems.**

Report privately through GitHub's
[private vulnerability reporting](https://github.com/domattioli/CHILmesh/security/advisories/new)
for this repository. If that is unavailable to you, contact a maintainer via
their GitHub profile ([@domattioli](https://github.com/domattioli)) and request
a private channel.

When reporting, please include:

- A description of the issue and its impact.
- Steps to reproduce (a minimal proof of concept where practical).
- Affected components (library API, C++ extension, test utilities, CI).
- Any suggested remediation.

We acknowledge each report and agree a fix and disclosure timeline with you.

## Scope notes

- **C++ extension memory safety.** CHILmesh's hybrid Python/C++ backend is in scope
  for security review. Crashes, memory corruption, or undefined behavior triggered
  by malformed mesh input (e.g. invalid vertex coordinates, degenerate elements,
  topological violations) are treated as security concerns, as they could represent
  memory safety vulnerabilities.
- **Mesh file parsing.** CHILmesh parses untrusted mesh files (`fort.14`, `.2dm` and others).
  Parser robustness (size and record caps, dtype and index validation) is in scope.
- **Compiled backends.** To run only the pure-Python backend, set `CHILMESH_BACKEND=python`.
- **Secrets.** No tokens, API keys, or production credentials are committed to the
  repository. All write surfaces (CI, deployment, PyPI publishing) read secrets
  from the environment / GitHub Actions secrets only.
- **Attestation / signing keys.** No signing keys are committed. Releases use
  PyPI's trusted publishing (OpenID Connect) and do not require locally stored
  credentials.

## Out of scope

- Findings that require a compromised maintainer machine or stolen credentials.
- Denial of service against optional external services (e.g. connectivity to Valence for registry lookups).
- Dependency vulnerabilities in transitive (not direct) packages, unless we can
  confirm CHILmesh's usage amplifies the risk.
