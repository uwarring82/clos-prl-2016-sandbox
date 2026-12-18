#!/usr/bin/env python3
"""Remove tEXt/iTXt/zTXt chunks (e.g. matplotlib's Software tag) from PNG files in place. usage: strip_png_text.py FILE..."""
import struct, sys
for name in sys.argv[1:]:
    d = open(name, "rb").read(); out = d[:8]; i = 8
    while i < len(d):
        n, t = struct.unpack(">I4s", d[i:i+8])
        if t not in (b"tEXt", b"iTXt", b"zTXt"): out += d[i:i+12+n]
        i += 12 + n
    open(name, "wb").write(out)
