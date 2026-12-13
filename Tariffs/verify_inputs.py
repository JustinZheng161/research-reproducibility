"""Check the SHA-256 of separately obtained competition workbooks."""
import argparse
import hashlib
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parent
CHUNK_SIZE = 1024 * 1024
NAMES = tuple(f"Attachment-{i}.xlsx" for i in range(1, 6))


def read_manifest(path):
    """Load the exact five expected filenames in canonical order."""
    entries = {}
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        parts = line.split("\t")
        if (len(parts) != 2 or parts[0] not in NAMES or parts[0] in entries
                or re.fullmatch(r"[0-9a-f]{64}", parts[1]) is None):
            raise ValueError(f"invalid checksum manifest entry on line {number}")
        entries[parts[0]] = parts[1]
    if len(entries) != len(NAMES):
        raise ValueError("checksum manifest must contain all five workbooks")
    return tuple((name, entries[name]) for name in NAMES)


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(CHUNK_SIZE), b""):
            digest.update(block)
    return digest.hexdigest()


def verify(entries, directory):
    """Return one result per expected file, without changing any input."""
    for name, expected in entries:
        path = directory / name
        try:
            if not path.is_file():
                status = "missing or not a regular file"
            elif sha256_file(path) != expected:
                status = "SHA-256 mismatch"
            else:
                status = "OK"
        except OSError:
            status = "unable to read file"
        yield name, status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=ROOT / "inputs",
                        help="directory containing the five workbooks (default: Tariffs/inputs)")
    args = parser.parse_args()
    try:
        entries = read_manifest(ROOT / "input-sha256.tsv")
    except (OSError, ValueError) as exc:
        parser.exit(2, f"Cannot use checksum manifest: {exc}\n")

    results = list(verify(entries, args.input_dir))
    for name, status in results:
        print(f"{name}: {status}")
    passed = sum(status == "OK" for _, status in results)
    print(f"{passed}/{len(results)} workbook hashes matched.")
    if passed != len(results):
        print("Obtain missing or differing workbooks through the organizer before running the benchmark.",
              file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
