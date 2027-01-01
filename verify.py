# SPDX-License-Identifier: Apache-2.0
"""Check the calculation files and reproduce the ten finite calculations.

Use Python 3.10 or later. No external packages or network access are required.
Use --hashes-only to skip execution of the calculation programs.
"""
import argparse
import difflib
import hashlib
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = (
    ("checks/main", "results.txt",
     ("check_mixed", "check_projections", "check_low_twists", "check_sharpness")),
    ("checks/main", "complements.txt", ("check_complements",)),
    ("checks/main", "coefficients.txt", ("check_coefficients",)),
    ("checks/main", "normalization-results.txt", ("check_normalization",)),
    ("checks/curves", "refined-checks.txt", ("check_refined_slopes",)),
    ("checks/curves", "slope-results.txt", ("check_slope_examples",)),
    ("checks/curves", "revision-results.txt", ("check_curve_revision",)),
)


def verify_files():
    paths = set()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        path = ROOT / name
        if (not path.resolve().is_relative_to(ROOT) or path.is_symlink()
                or not path.is_file() or name in paths):
            raise SystemExit(f"Invalid, duplicate or missing file: {name}")
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise SystemExit(f"SHA-256 mismatch: {name}")
        paths.add(name)
    required = {"verify.py"}
    for folder, record, programs in CHECKS:
        required.add(f"{folder}/{record}")
        required.update(f"{folder}/{program}.py" for program in programs)
    required.add("checks/main/README.md")
    if paths != required:
        raise SystemExit(f"Manifest differs from package list: {sorted(paths ^ required)}")
    print(f"Verified SHA-256 for {len(paths)} files.", flush=True)


def compute():
    count = 0
    for folder, record, programs in CHECKS:
        path = ROOT / folder
        log = b""
        for program in programs:
            print(f"Running {program}.py", flush=True)
            result = subprocess.run(
                [sys.executable, "-I", "-B", f"{program}.py"],
                cwd=path, stdout=subprocess.PIPE, check=True)
            log += result.stdout.replace(b"\r\n", b"\n")
            count += 1
        ref = (path / record).read_bytes()
        if ref != log:
            print("".join(difflib.unified_diff(
                ref.decode("utf-8").splitlines(True),
                log.decode("utf-8", errors="replace").splitlines(True),
                fromfile=record, tofile="computed")), file=sys.stderr)
            raise SystemExit("Output mismatch")
        print(f"Matched {folder}/{record}", flush=True)
    print(f"Reproduced all {count} calculations.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hashes-only", action="store_true")
    options = parser.parse_args()
    if sys.version_info < (3, 10) or not __debug__:
        sys.exit("Use Python 3.10 or later without -O.")
    verify_files()
    if not options.hashes_only:
        compute()
