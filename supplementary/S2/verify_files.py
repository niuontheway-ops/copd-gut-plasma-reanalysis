"""Verify the source archive and, optionally, files rendered in a given directory."""
import argparse
import csv
import hashlib
from pathlib import Path


def check(path, expected):
    return path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == expected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path, help="Optional rendered figures")
    out = parser.parse_args().directory
    base = Path(__file__).resolve().parent
    files = (base / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    for line in files:
        digest, name = line.split("  ", 1)
        if not check(base / name, digest):
            raise SystemExit(f"Source file missing or changed: {name}")
    print(f"{len(files)} package files match the manifest.")
    if out is not None:
        with (base / "rendered_sha256.csv").open(encoding="utf-8", newline="") as f:
            checks = list(csv.DictReader(f))
        differences = [r["filename"] for r in checks if not check(out / r["filename"], r["sha256"])]
        if differences:
            raise SystemExit("Missing or different image bytes: " + ", ".join(differences))
        print(f"{len(checks)} rendered files match the reference images byte for byte.")


if __name__ == "__main__":
    main()
