#!/usr/bin/env python3
"""Verify the bundled files and replay the mathematics in a scratch copy."""
import argparse
import hashlib
from importlib.metadata import PackageNotFoundError, version
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
RECORD = "companion/record-selection"
HORIZON = "companion/five-dimensions"
STDLIB_CHECKS = {
    "rank-three": ("verify_rank_three.py",),
    "rank-four": ("replay.py",),
    RECORD: (
        "phase3/spectral_horizon.py", "phase3/notebook_spectrum_challenge.py",
        "phase3/overlap_counterexample.py", "phase3/fable_overlap_horizon.py",
        "phase3/consistency_delay.py", "check_selection.py", "check_selection_boundaries.py",
    ),
}
OTHER_CHECKS = {
    "growth": ("check.py",),
    "lift": ("replay.py",),
    RECORD: ("phase3/overlap_three.py", "phase3/complex_record_selection.py",
             "phase3/qubit_overlap_horizon.py"),
    HORIZON: tuple(f"phase3/{name}.py" for name in (
        "five_quartic_obstruction", "five_regular_cad", "neon_d5_exact_7_verify",
        "neon_d5_2plus3_exact_7_verify", "neon_d5_h_at_least_7_verify",
        "neon_exact_h4_and_equal_blocks_verify", "mixed_five_pair_check",
        "mixed_five_tree_quartic", "singleton_pair_certificate", "collision_four_mark_bound",
    )),
}
EXPECTED_OUTPUT = {
    "rank-four/replay.py": "rank-four/replay.txt",
    "growth/check.py": "growth/CHECK.txt",
    "lift/replay.py": "lift/RESULT.txt",
}
LEAN_NAMES = ("NotebookSpectrum", "OverlapEndpoint", "QubitOverlapHorizon",
              "FixedDimensionHorizon")


def verify_manifest():
    manifest = ROOT / "SHA256SUMS"
    files = {manifest.name}
    for line in manifest.read_text().splitlines():
        checksum, name = line.split("  ", 1)
        relative = PurePosixPath(name)
        if (relative.is_absolute() or ".." in relative.parts or name in files
                or "\\" in name or not re.fullmatch(r"[a-f0-9]{64}", checksum)):
            raise ValueError(f"Invalid digest entry: {name}")
        path = ROOT / relative
        if not path.is_file() or path.is_symlink() or not path.resolve().is_relative_to(ROOT):
            raise ValueError(f"Missing or nonportable file: {name}")
        if hashlib.sha256(path.read_bytes()).hexdigest() != checksum:
            raise ValueError(f"SHA-256 mismatch: {name}")
        files.add(name)
    if not {"verify.py", "record-selection.pdf", "five-dimensional-horizon.pdf"} <= files:
        raise ValueError("Missing linked edition files in SHA256SUMS")
    return files


def verify_dependencies():
    missing = []
    for req in (ROOT / HORIZON / "requirements.txt").read_text().splitlines():
        name, expected = req.split("==", 1)
        try:
            actual = version(name)
        except PackageNotFoundError:
            actual = "missing"
        if actual != expected:
            missing.append(f"{req} (found {actual})")
    if missing:
        raise ValueError("Use the pinned Python dependencies: " + ", ".join(missing))


def run_python(copy, checks):
    count = 0
    env = dict(os.environ, PYTHONOPTIMIZE="0")
    for folder, paths in checks.items():
        for path in paths:
            name = f"{folder}/{path}"
            print(f"Checking {name}", flush=True)
            expected = EXPECTED_OUTPUT.get(name)
            result = subprocess.run([sys.executable, "-B", path], cwd=copy / folder,
                                    check=True, env=env, text=True,
                                    stdout=subprocess.PIPE if expected else None)
            if expected:
                print(result.stdout, end="", flush=True)
                if result.stdout.strip() != (copy / expected).read_text().strip():
                    raise ValueError(f"{name} output differs from {expected}")
            count += 1
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--hash-only", action="store_true", help="verify file integrity only")
    modes.add_argument("--stdlib", action="store_true", help="run checks requiring only Python")
    parser.add_argument("--mathlib", type=Path, help="run optional Lean checks with this prepared Lake project")
    args = parser.parse_args()
    if args.hash_only and args.mathlib:
        parser.error("--hash-only and --mathlib cannot be combined")
    if not __debug__ and not args.hash_only:
        parser.error("run with Python assertions enabled")
    try:
        files = verify_manifest()
        print(f"SHA-256 verified for {len(files) - 1} files", flush=True)
        if args.hash_only:
            return

        if not args.stdlib:
            verify_dependencies()
        with tempfile.TemporaryDirectory(prefix="mathematics-replay-") as tmp:
            copy = Path(tmp)
            for name in sorted(files):
                destination = copy / name
                destination.parent.mkdir(exist_ok=True, parents=True)
                shutil.copyfile(ROOT / name, destination)
            count = run_python(copy, STDLIB_CHECKS)
            if not args.stdlib:
                count += run_python(copy, OTHER_CHECKS)
            if args.mathlib:
                for name in LEAN_NAMES:
                    source = copy / RECORD / "phase3" / f"{name}.lean"
                    print(f"Checking {source.name}", flush=True)
                    subprocess.run(["lake", "env", "lean", "--trust=0", "-DwarningAsError=true", str(source)],
                                   cwd=args.mathlib.resolve(), check=True)
        print(f"Passed {count} Python checks"
              + (f" and {len(LEAN_NAMES)} Lean checks" if args.mathlib else ""))
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"Verification failed: {error}\n")


if __name__ == "__main__":
    main()
