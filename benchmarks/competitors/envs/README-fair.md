# Fair campaign environments

Execution requires one CPython 3.11 base executable shared by the parent and all
five isolated environments. Record its realpath, SHA-256, full build identity,
architecture and platform. Force OMP_NUM_THREADS, OPENBLAS_NUM_THREADS,
MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 before starting the parent.

`docker/fair_envs.sh` installs exactly the `requirements-*-fair.lock` files and stops when
the installed set differs. In the CHILmesh lock, `chilmesh` and `chilmesh-cpp` must name the
versions of the checkout; both are built from it.

To make new locks, run the script with `FAIR_RESOLVE=1`, review the result and copy it here.
Create each venv with the same base executable, install and import-test its tool, and exercise the adapter's
actual output contract. Freeze every direct and transitive distribution as exact
`distribution==version` lines. Record native runtime/library versions separately,
CHILmesh source revision, converter script/version/options, import compatibility
results and each physical lock's SHA-256 in the environment manifest. Metadata
versions come from importlib.metadata, never module __version__ attributes.

Do not change the base interpreter to work around a compatibility failure. Missing
locks, hashes, native inventories or compatibility proof block execution. Freeze
a new campaign manifest after any environment change; retain original attempts
and disclose replacement series rationale. Synthetic locks prove validation only.
