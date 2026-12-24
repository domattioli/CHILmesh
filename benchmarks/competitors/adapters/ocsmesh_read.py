"""Standalone adapter: read a fort.14 with ocsmesh. Run only in the ocsmesh environment (see envs/).

``Mesh.open`` takes no CRS here: the title line of a fort.14 is searched for one, as ocsmesh does by default.
"""
import argparse
import sys


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mesh", required=True)
    ap.add_argument("--fair", action="store_true", help="accepted for the shared command form; the output is the same")
    args = ap.parse_args()

    import ocsmesh
    from benchmarks.competitors.protocol import ocsmesh_output, run_adapter
    return run_adapter("ocsmesh", lambda: ocsmesh.Mesh.open(args.mesh), extract=ocsmesh_output)


if __name__ == "__main__":
    sys.exit(main())
