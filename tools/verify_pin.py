# SPDX-License-Identifier: MIT
"""Compare the original numerics files with the public import at 7b0cbb0."""
import argparse
from hashlib import sha256
from pathlib import Path

MANIFEST = Path(__file__).with_name("numerics.sha256")


def verify(root):
    records = MANIFEST.read_text(encoding="ascii")
    if sha256(records.encode("ascii")).hexdigest() != (
            "8aa405b2a3372372dba4a1634d56f1a74889bde3ded5e7688d87f8c3d89cb773"):
        raise SystemExit("Unexpected manifest for the 7b0cbb0 import")
    for record in records.splitlines():
        expected, name = record.split("  ", 1)
        path = root / name
        if path.is_symlink() or not path.is_file() or not path.resolve().is_relative_to(root):
            raise SystemExit(f"Missing or invalid file: {name}")
        if sha256(path.read_bytes()).hexdigest() != expected:
            raise SystemExit(f"SHA-256 mismatch: {name}")
    print("All 16 numerics files match public import 7b0cbb0.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", type=Path, default=MANIFEST.parent.parent,
                        help="checkout containing numerics/ (default: this repository)")
    verify(parser.parse_args().root.resolve())
