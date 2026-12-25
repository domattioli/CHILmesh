# Security Policy

This policy covers the `chilmesh` package on PyPI and the source repository.

## Supported versions

| Version | Supported |
|---|---|
| Latest published release on [PyPI](https://pypi.org/project/chilmesh/) | Yes |
| Any older release | Best effort |

Security fixes go to the latest release first. Patches for older releases are not guaranteed.

## Reporting a vulnerability

**Please do not open a public issue for security problems.**

Report privately through GitHub's
[private vulnerability reporting](https://github.com/domattioli/CHILmesh/security/advisories/new)
for this repository. If that is unavailable to you, contact a maintainer via
their GitHub profile ([@domattioli](https://github.com/domattioli)) and request
a private channel.

Please include:

- A description of the issue and its impact.
- Steps to reproduce (a minimal proof of concept where practical).
- Affected components (library API, C++ extension, test utilities, CI).
- Any suggested remediation.

We acknowledge each report and agree a fix and disclosure timeline with you.

## Scope notes

- **C++ extension memory safety.** Crashes, memory corruption, or undefined behavior triggered
  by malformed mesh input (e.g. invalid vertex coordinates, degenerate elements,
  topological violations) are treated as security concerns.
- **Mesh file parsing.** CHILmesh parses untrusted mesh files (`fort.14`, `.2dm` and others).
  Parser robustness is in scope: a count that the file does not back up, a vertex id
  outside the mesh, and values that are not integers must raise, not crash or fill the memory.
  The readers set no limit on the file size; `.chil` archives have limits (`docs/CHIL_FORMAT.md`).
- **Compiled backends.** To run only the pure-Python backend, set `CHILMESH_BACKEND=python`.
- **Secrets.** No tokens, API keys, or production credentials are committed to the
  repository. All write surfaces (CI, deployment, PyPI publishing) read secrets
  from the environment / GitHub Actions secrets only.
- **Attestation / signing keys.** No signing keys are committed. GitHub Actions
  publishes both packages: `chilmesh-cpp` with PyPI's trusted publishing (OpenID
  Connect), `chilmesh` with a PyPI API token stored as a GitHub Actions secret.

## Out of scope

- Findings that require a compromised maintainer machine or stolen credentials.
- Denial of service against optional external services (e.g. connectivity to Valence for registry lookups).
- Dependency vulnerabilities in transitive (not direct) packages, unless we can
  confirm CHILmesh's usage amplifies the risk.
