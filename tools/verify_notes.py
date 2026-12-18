# SPDX-License-Identifier: MIT
"""Offline verification of RFC 3161 notes with embedded SHA-256 manifests."""
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
import os
import re
import ssl
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
# Published DFN-Verein Community Root CA 2022 fingerprint (see PROVENANCE.md).
TRUSTED = "3cdc2c9e9e5a36cb5888fd1796cb912f846253b682c1b32057532033510c7bb6"


def openssl(*args, data=None):
    return subprocess.check_output(["openssl", *args], input=data,
                                   env=dict(os.environ, LC_ALL="C"))


def verify_files(root, markdown):
    block, = re.findall(r"^```sha256\n(.*?)^```$", markdown, re.S | re.M)
    records = block.strip().splitlines()
    if not records:
        raise ValueError("Missing hashes")
    for record in records:
        digest, name = record.split("  ", 1)
        file = (root / name).resolve()
        if not file.is_relative_to(root) or sha256(file.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Digest or path mismatch for {name}")
    return len(records)


def verify(root, name):
    if not re.fullmatch(r"[a-z0-9-]+", name):
        raise ValueError("Use the note stem only")
    note = root / "notes" / (name + ".md")
    stamp = root / "notes/timestamps" / name
    reply, query = stamp.with_suffix(".tsr"), stamp.with_suffix(".tsq")
    info = openssl("ts", "-reply", "-in", reply, "-text").decode()
    date, = re.findall(r"^Time stamp: (.+) GMT$", info, re.M)
    issued = datetime.strptime(date, "%b %d %H:%M:%S %Y").replace(tzinfo=timezone.utc)
    der = openssl("ts", "-reply", "-in", reply, "-token_out")
    bundle = openssl("pkcs7", "-inform", "DER", "-print_certs", data=der)
    certs = re.findall(rb"-----BEGIN CERTIFICATE-----.*?-----END CERTIFICATE-----",
                       bundle, re.S)
    ca, = [c for c in certs if sha256(ssl.PEM_cert_to_DER_cert(
        c.decode("ascii"))).hexdigest() == TRUSTED]
    with tempfile.TemporaryDirectory() as tmp:
        pinned = Path(tmp) / "root.pem"
        pinned.write_bytes(ca + b"\n")
        # OpenSSL authenticates the timestamp, including the issuance time.
        args = ("ts", "-verify", "-in", reply, "-CAfile", pinned,
                "-attime", str(int(issued.timestamp())))
        openssl(*args, "-queryfile", query)
        openssl(*args, "-data", note)
    count = verify_files(root, note.read_text(encoding="utf-8"))
    print(f"{name} verified at {issued.isoformat()} with {count} file hashes")


if __name__ == "__main__":
    if not sys.argv[1:]:
        sys.exit("Pass one or more note stems from notes/ without .md")
    for stem in sys.argv[1:]:
        verify(ROOT, stem)
