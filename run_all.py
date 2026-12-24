"""Verify the archive or rebuild both experimental stages."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

def run(script):
    path = ROOT / script
    print("Running", script, flush=True)
    subprocess.run([sys.executable, "-B", path.name], cwd=path.parent, check=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true", help="also run both studies in fresh output folders")
    args = parser.parse_args()
    os.environ.pop("PYTHONOPTIMIZE", None)
    os.environ["MPLBACKEND"] = "Agg"
    for name in ("MKL", "OPENBLAS", "OMP", "NUMEXPR"):
        os.environ[name + "_NUM_THREADS"] = "1"
    entries = (ROOT / "SHA256SUMS").read_text().splitlines()
    for line in entries:
        digest, name = line.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError("Archived file changed: " + name)
    print(len(entries), "files verified", flush=True)
    for script in ("V2/validate.py", "checks.py", "validate_v3.py", "validation/verify.py"):
        run(script)
    print("Archive validation passed.", flush=True)
    if args.rebuild:
        run("V2/reproduce.py")
        run("reproduce.py")

if __name__ == "__main__":
    main()
