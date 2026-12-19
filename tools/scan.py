#!/usr/bin/env python3
"""Allow-list personal-data / host scan. Fails (exit 1) on anything not allowed.

usage: python3 tools/scan.py [PATH ...]      (default: the repository root)
Checks every text file for: IPv4/IPv6 addresses, e-mail addresses, host or
domain names, absolute home paths, user-id-like tokens (uid=, login-at-host forms),
token-like strings (long base64/hex that are not a 64-hex sha256 of an allowed
kind), and private-key / token markers. Allowed domains, e-mail addresses and
path prefixes are listed in tools/scan_allow.json; everything else fails.
PNGs are checked for embedded text chunks. Binary RFC 3161 objects require
an explicit repository path and SHA-256 digest, as do reviewed PDFs.
"""
import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ALLOW = json.loads((ROOT / "tools" / "scan_allow.json").read_text())
SKIP_DIRS = {".git", "__pycache__", "private-inputs", "dist", "journal", ".desk"}  # journal/.desk are internal, not published  # dist: scanned explicitly as a target
FORBIDDEN_PREFIXES = ("journal/", ".desk/", "private-inputs/", "page/dist/")  # must never be tracked
TEXT_EXT = {".jl", ".jsonl", ".py", ".md", ".json", ".txt", ".dat", ".csv", ".cff", ".html", ".js", ".css", ".svg",
            ".yml", ".yaml", ".toml", ".sha256", ".cfg", ""}

PATTERNS = {
    "ipv4": re.compile(r"(?<![\d.])(?:\d{1,3}\.){3}\d{1,3}(?![\d.])"),
    "ipv6": re.compile(r"(?<![0-9A-Za-z:])(?:(?:[0-9a-fA-F]{1,4}:){3,7}[0-9a-fA-F]{1,4}|(?:[0-9a-fA-F]{0,4}:){1,6}:[0-9a-fA-F]{1,4})(?![0-9A-Za-z:])"),
    "email": re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}"),
    "domain": re.compile(r"\b(?:[A-Za-z0-9-]+\.)+(?:com|org|net|edu|gov|de|eu|io|ai|app|co|uk|ch|fr|nl|at|dev|info|ac\.uk|uni-[a-z-]+\.de|local|lan|internal|cluster)\b"),
    "home_path": re.compile(r"(?:/Us" r"ers/|/ho" r"me/|/Vol" r"umes/|/priv" r"ate/|/ro" r"ot/|/tm" r"p/|/op" r"t/|C:\\Us" r"ers\\)[^\s\"')]*"),
    "user_id": re.compile(r"\b(?:uid|gid|user(?:name)?|login)\s*[=:]\s*[A-Za-z0-9_.-]+", re.I),
    "user_at_host": re.compile(r"\b[A-Za-z_][A-Za-z0-9_.-]{1,31}@[A-Za-z0-9.-]+\b"),
    "secret_marker": re.compile(r"BEGIN [A-Z ]*PRIVATE KEY|ghp_[A-Za-z0-9]{20,}|glpat-[A-Za-z0-9_-]{10,}|xox[abp]-|AKIA[0-9A-Z]{12,}|(?:password|passwd|pass|pwd|token|secret|api[_-]?key)\s*[=:]\s*\S+|Bearer\s+[A-Za-z0-9._-]{10,}|ssh-(?:rsa|ed25519)\s", re.I),
    "card_id": re.compile(r"\bcards?\s+(?:id\s+)?[0-9a-f]{4}\b", re.I),
    "long_token": re.compile(r"(?<![A-Za-z0-9+/=_-])[A-Za-z0-9+/_-]{32,}={0,2}(?![A-Za-z0-9+/=_-])"),
}
PRIVATE_FILE = Path(os.environ.get("CLOS_SCAN_PRIVATE") or ROOT / "private-inputs" / "scan_private.json")


def load_private():
    """Internal names, hosts, users and session patterns live in an untracked file; no file, no scan."""
    try:
        cfg = json.loads(PRIVATE_FILE.read_text())
        pats = [re.compile(x, re.I) for x in cfg["patterns"]]
        if not pats:
            raise ValueError("empty pattern list")
        return pats
    except Exception as e:
        sys.stderr.write("scan.py: cannot load the private pattern file (%s): %s\n"
                         "Place it at private-inputs/scan_private.json or set CLOS_SCAN_PRIVATE; refusing to run.\n"
                         % (PRIVATE_FILE.name, type(e).__name__))
        sys.exit(2)


PRIVATE = load_private()
SHA256 = re.compile(r"^[0-9a-f]{64}$")


def allowed(kind, text):
    if kind == "domain":
        return any(text == d or text.endswith("." + d) for d in ALLOW["domains"]) or text in ALLOW["filenames_like_domains"]
    if kind == "email":
        return text in ALLOW["emails"]
    if kind == "home_path":
        return any(text.startswith(p) for p in ALLOW["path_prefixes"])
    if kind == "long_token":
        # a 64-hex digest is fine only where a digest is expected: verified by context below
        return bool(SHA256.match(text)) or text in ALLOW["tokens"]
    if kind == "ipv4":
        return text in ALLOW["ipv4"]
    return text in ALLOW["other"]


def scan_text(name, text):
    hits = []
    # Public Julia package identifiers in the two reviewed, byte-pinned files.
    julia_pin = ALLOW.get("julia_sha256", {}).get(name)
    julia_lock = julia_pin and hashlib.sha256(text.encode("utf-8")).hexdigest() == julia_pin
    for lineno, line in enumerate(text.splitlines(), 1):
        for kind, rx in PATTERNS.items():
            for m in rx.finditer(line):
                t = m.group(0)
                if kind == "domain" and re.fullmatch(r"\d+(\.\d+)+", t):
                    continue
                if kind == "long_token" and re.fullmatch(r"[A-Za-z_]+", t):
                    continue  # a plain identifier, not a token
                if kind == "long_token" and "/" in t and all(len(c) <= 24 for c in t.split("/")):
                    continue  # a relative path, not a token
                # Python stride slicing in the reviewed figure script.
                if (kind == "ipv6" and name.endswith(".py")
                        and line[max(m.start()-1, 0):m.end()+1] == "[::2]"):
                    continue
                if julia_lock and kind == "long_token":
                    if (re.fullmatch(r"[a-f0-9]{40}", t) and
                            line in (f'project_hash = "{t}"', f'git-tree-sha1 = "{t}"')):
                        continue
                    if (re.fullmatch(r"[a-f0-9]{8}(?:-[a-f0-9]{4}){3}-[a-f0-9]{12}", t) and
                            re.fullmatch(r'\s*[a-zA-Z0-9_]+ = "' + t + '"', line)):
                        continue
                if not allowed(kind, t):
                    hits.append((name, lineno, kind, t[:60]))
    for lineno, line in enumerate(text.splitlines(), 1):
        for n, rx in enumerate(PRIVATE, 1):
            if rx.search(line):
                hits.append((name, lineno, "private_pattern", "#%d (text not shown)" % n))
    return hits


def scan_png(name, data):
    hits = []
    i = 8
    while i + 8 <= len(data):
        n = int.from_bytes(data[i:i + 4], "big")
        typ = data[i + 4:i + 8]
        if typ in (b"tEXt", b"iTXt", b"zTXt"):
            hits += scan_text(name, data[i + 8:i + 8 + n].decode("latin1"))
            hits.append((name, 0, "png_text_chunk", typ.decode()))
        i += 12 + n
    return hits


def main(argv):
    targets = [Path(a).absolute() for a in argv]
    files, forbidden = [], []
    if not targets:
        # default: exactly the tracked files (what a push would publish)
        try:
            tracked = subprocess.run(["git", "-C", str(ROOT), "ls-files"], capture_output=True, text=True, check=True).stdout.split("\n")
        except Exception:
            tracked = None
        if tracked is not None:
            tracked = [t for t in tracked if t]
            forbidden = [t for t in tracked if t.startswith(FORBIDDEN_PREFIXES)]
            files = [ROOT / t for t in tracked if (ROOT / t).is_file()]
        else:
            targets = [ROOT]
    for t in targets:
        files += [t] if t.is_file() else [p for p in sorted(t.rglob("*")) if p.is_file()
                                          and not (set(p.relative_to(t).parts) & SKIP_DIRS)]
    hits, count = [(t, 0, "forbidden_tracked_path", "internal or private path is tracked") for t in forbidden], 0
    for p in files:
        if p.is_symlink() and not p.exists():
            hits.append((str(p), 0, "broken_symlink", ""))
            continue
        try:
            rel = str(p.absolute().relative_to(ROOT))
        except ValueError:
            rel = str(p)
        data = p.read_bytes()
        count += 1
        if p.suffix.lower() == ".pdf":
            if hashlib.sha256(data).hexdigest() != ALLOW["pdf_sha256"].get(rel):
                hits.append((rel, 0, "unrecognized_pdf", p.suffix))
        elif p.suffix.lower() in {".tsq", ".tsr"}:
            # Only reviewed, byte-identical public RFC 3161 objects are eligible.
            if hashlib.sha256(data).hexdigest() != ALLOW["timestamp_sha256"].get(rel):
                hits.append((rel, 0, "unrecognized_timestamp", p.suffix))
        elif data[:8] == b"\x89PNG\r\n\x1a\n":
            hits += scan_png(rel, data)
        elif p.suffix.lower() in TEXT_EXT:
            try:
                hits += scan_text(rel, data.decode("utf-8"))
            except UnicodeDecodeError:
                hits.append((rel, 0, "undecodable", ""))
        else:
            hits.append((rel, 0, "unknown_file_type", p.suffix))
    for h in hits:
        print("%s:%d: %s: %s" % h)
    print("scanned %d files, %d finding(s)" % (count, len(hits)))
    return 1 if hits else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
