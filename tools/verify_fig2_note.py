# SPDX-License-Identifier: MIT
"""Offline verification of the dated Fig. 2 note, run record and input hashes."""
from hashlib import sha256
import json
from pathlib import Path
import re
import ssl
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
NAME = "2026-12-18-fig2-archive"
# DFN-Verein Community Root CA 2022, DER fingerprint published by DFN.
DFN_ROOT = "3cdc2c9e9e5a36cb5888fd1796cb912f846253b682c1b32057532033510c7bb6"


def openssl(*args, data=None):
    return subprocess.check_output(["openssl", *args], input=data)


def verify(root):
    note = root / "notes" / (NAME + ".md")
    stamp = root / "notes/timestamps" / NAME
    reply = stamp.with_suffix(".tsr")
    query = stamp.with_suffix(".tsq")
    # Bind the fixed verification time below to this exact granted response.
    if sha256(reply.read_bytes()).hexdigest() != (
            "07cd91dbea0b604c4c359ad64def741832f369eb488fb37fb6ed4f848760769b"):
        raise ValueError("Unexpected timestamp response")
    token_der = openssl("ts", "-reply", "-in", reply, "-token_out")
    bundle = openssl("pkcs7", "-inform", "DER", "-print_certs", data=token_der)
    certs = re.findall(rb"-----BEGIN CERTIFICATE-----.*?-----END CERTIFICATE-----",
                       bundle, re.S)
    # Never trust a certificate just because it is embedded in the response.
    trusted = [c for c in certs if sha256(ssl.PEM_cert_to_DER_cert(
               c.decode("ascii"))).hexdigest() == DFN_ROOT]
    if len(trusted) != 1:
        raise ValueError("Missing or ambiguous DFN Community Root CA 2022")
    with tempfile.TemporaryDirectory() as tmp:
        ca = Path(tmp) / "root.pem"
        ca.write_bytes(trusted[0] + b"\n")
        # Validate the chain at the recorded issuance time, including on later replays.
        base = ("ts", "-verify", "-in", reply, "-CAfile", ca, "-attime", "1797592845")
        openssl(*base, "-queryfile", query)
        openssl(*base, "-data", note)

    result = root / "results/fig2_archive/2026-12-18.json"
    payload = result.read_bytes()
    if sha256(payload).hexdigest() not in note.read_text(encoding="utf-8"):
        raise ValueError("Result digest differs from the signed note")
    record = json.loads(payload)
    for name, expected in record["sha256_lf"].items():
        data = (root / name).read_bytes().replace(b"\r\n", b"\n")
        if sha256(data).hexdigest() != expected:
            raise ValueError(f"{name} differs from run {record['git_commit']}")
    print(openssl("ts", "-reply", "-in", reply, "-text").decode())
    print("Verified DFN signature, request, note, result and recorded input hashes.")


if __name__ == "__main__":
    verify(ROOT)
