# SPDX-License-Identifier: MIT
"""Assemble the public review site: the offline explorer plus every lab note.

Usage: python -I tools/build_pages.py OUTDIR

The explorer is copied byte for byte. Each Markdown note is rendered to HTML
with its mathematics left for MathJax; links to other notes stay on the site,
links to code and data point at the exact commit on GitHub. The site records
the commit it was built from, and for every DFN-timestamped note the revision
and command needed for its original input manifest. Use a full clone with
Python-Markdown, NumPy and SciPy installed.
"""
from html import escape
from io import BytesIO
from pathlib import Path
from string import Template
import json
import os
import re
import shutil
import subprocess
import sys

import markdown
import numpy as np

PAGES = Path(__file__).with_name("pages")

ROOT = Path(__file__).resolve().parents[1]
REPO = os.environ.get("GITHUB_REPOSITORY", "uwarring82/clos-prl-2016-sandbox")
GH = f"https://github.com/{REPO}"


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, text=True).strip()


SHA = git("rev-parse", "HEAD")
SHORT = SHA[:12]
MATHJAX = ('<script>window.MathJax={tex:{inlineMath:[["$","$"]],displayMath:[["$$","$$"]]}};</script>'
           '<script defer src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-chtml.js"></script>')


def page(title, body, depth, *, has_math=False):
    up = "../" * depth
    kind = "note" if depth else "home"
    math = MATHJAX if has_math else ""
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{escape(title)} · Clos et al. (2016)</title>
<link rel="stylesheet" href="{up}site.css">{math}</head>
<body><nav aria-label="Main">
<a class="brand" href="{up}index.html"><span aria-hidden="true">σ<sub>z</sub></span> Clos et al. · 2016</a>
<a href="{up}notes/INDEX.html">Reading guide</a>
<a href="{up}index.html#archive">Lab notes</a>
<a href="{up}explorer/">Explorer</a><a href="{GH}">GitHub</a>
</nav><main class="{kind}">{body}</main>
<footer>
<a href="{GH}/blob/{SHA}/README.md#replay-locally">Replay locally</a>
<a href="{GH}/blob/{SHA}/PROVENANCE.md">Provenance</a>
<a href="{GH}/blob/{SHA}/explorer/README.md">Explorer guide</a>
<a href="{GH}/issues">Discuss on GitHub</a>
<p>Built from <a href="{GH}/tree/{SHA}">{SHORT}</a>. Cite
<a href="https://doi.org/10.1103/PhysRevLett.117.170401">Clos et al., Phys. Rev. Lett. 117, 170401 (2016)</a>
for the underlying study. <a href="{GH}/blob/{SHA}/README.md#source-and-reuse">Licences and data rights</a></p>
</footer></body></html>
"""


def trace_plot():
    """Recreate both curves on the archive grid using the signed replay functions."""
    sys.path.insert(0, str(ROOT / "experiments"))
    import fig2_archive as replay

    record = json.loads((ROOT / "results/fig2_archive/2026-12-18.json").read_text())
    x, ref = np.loadtxt(BytesIO(replay.checked_bytes(replay.TRACE, replay.TRACE_SHA))).T
    if len(x) != 201 or x[0] != 0 or x[-1] != 14.7:
        raise ValueError("Unexpected Fig. 2 archive grid")
    w = record["axial_MHz"]
    base, fit = (record["cases"][key] for key in ("baseline", "finite_10"))
    nominal, _ = replay.clos_ed.evolve(1, base["nc"], [w], base["eta"], base["rabi_MHz"],
                                       0., base["nbar"], x / base["rabi_MHz"])
    inferred = replay.finite_trace(x / fit["rabi_MHz"], w, fit["rabi_MHz"],
                                   fit["nbar"], fit["eta"], fit["nc"])
    np.testing.assert_allclose(inferred, ref, rtol=0, atol=replay.ATOL)
    np.testing.assert_allclose(np.sqrt(np.mean((nominal-ref)**2)), base["rms"], rtol=1e-9)

    def xy(t, z):
        return 45 + t * 465 / x[-1], 111 - z * 85

    svg = ['<svg viewBox="0 0 530 245" role="img" aria-labelledby="plot-title plot-desc">',
           '<title id="plot-title">Spin projection against time in bare Rabi periods</title>',
           '<desc id="plot-desc">Dots show all archived numerical samples. The pinned solver '
           'deviates visibly. The inferred replay overlaps the archive to roundoff.</desc>',
           '<text x="46" y="15">⟨σ<tspan baseline-shift="sub" font-size="70%">z</tspan>⟩</text>']
    for z in (-1, 0, 1):
        left, y = xy(0, z)
        svg.append(f'<path d="M{left} {y}h465" stroke="#527078"/>'
                   f'<text x="34" y="{y+5}" text-anchor="end">{z}</text>')
    for t in (0, 3, 6, 9, 12, 14.7):
        a, b = xy(t, -1)
        svg.append(f'<path d="M{a:.2f} {b}v5" stroke="#99b7be"/>'
                   f'<text x="{a:.2f}" y="{b+22}" text-anchor="middle">{t}</text>')
    svg.append('<text x="275" y="241" text-anchor="middle">Bare Rabi periods</text>')
    for name, curve in (("nominal", nominal), ("inferred", inferred)):
        coords = " ".join("%.2f,%.2f" % xy(t, z) for t, z in zip(x, curve, strict=True))
        svg.append(f'<polyline class="{name}" points="{coords}" '
                   'fill="none" stroke="#8ce2d3" stroke-width="2.1" stroke-linejoin="round"/>')
    for t, z in zip(x, ref, strict=True):
        a, b = xy(t, z)
        svg.append(f'<circle cx="{a:.2f}" cy="{b:.2f}" r="1.7" fill="#ffc37e"/>')
    return "".join(svg) + "</svg>"


def relaxation_plot():
    """Render the primary four-ion series and each setting's own late-time range."""
    folder = ROOT / "results/relax"
    primary = json.loads((folder / "score.json").read_text())["cases"]["primary"]
    scatter = json.loads((folder / "supplement.json").read_text())["null"]
    starts = range(1, 46, 4)
    detunings = ("57", "257", "457", "657", "857")
    rows = primary["rows"]["4"]
    series = {d: [rows[d]["local"][str(a)]["over_stationary"] for a in starts]
              for d in detunings}
    mean = [primary["summary"]["4"]["starts"][str(a)]["over_stationary"] for a in starts]
    np.testing.assert_allclose(mean, np.exp(np.mean(np.log(list(series.values())), axis=0)))
    # The first common window depends on both tails of each setting's distribution.
    outside = {a for d in detunings for tail in ("above_97p5", "below_2p5")
               for a in scatter[f"n4_{d}"][tail]}
    if [a for a in starts if a not in outside] != [33, 37, 41, 45]:
        raise ValueError("Check the late-time comparison on the home page")
    options = ['<option value="mean">Geometric mean</option>']
    figures = []

    def x(start):
        return 36 + 9 * (start - 1)

    def y(ratio):
        return 204 - 46 * ratio

    def line(values, style):
        points = " ".join(f"{x(a)},{y(v):.2f}" for a, v in zip(starts, values, strict=True))
        return f'<polyline class="{style}" points="{points}" fill="none" stroke-linejoin="round"/>'

    for key, values in {"mean": mean, **series}.items():
        name = "Geometric mean" if key == "mean" else f"+{key} kHz"
        description = ", ".join(f"{a}–{a+4}: {v:.3f}" for a, v in zip(starts, values, strict=True))
        svg = ['<svg viewBox="0 0 466 255" role="img" '
               f'aria-labelledby="relax-title-{key} relax-desc-{key}">',
               f'<title id="relax-title-{key}">Four ions · {name} · local SD over stationary scale</title>',
               f'<desc id="relax-desc-{key}">Window in drive periods and ratio. {description}.</desc>']
        if key == "mean":
            caption = 'Thin lines show the five detunings. The dark line is their geometric mean.'
            svg.extend(line(v, "individual") for v in series.values())
        else:
            options.append(f'<option value="{key}">{name}</option>')
            quantiles = scatter[f"n4_{key}"]["R_quantiles"]
            lo, hi = quantiles["0.025"], quantiles["0.975"]
            svg.append(f'<rect x="36" y="{y(hi):.2f}" width="396" height="{y(lo)-y(hi):.2f}" '
                       'fill="#d5eae4"/>')
            caption = (f'Shading shows the central 95% of 400 late windows at {name} '
                       f'({lo:.2f}–{hi:.2f}× the stationary scale).')
        for r in range(5):
            style = 'stroke="#844921" stroke-dasharray="6 4" stroke-width="1.5"' if r == 1 else 'stroke="#cdd9d7"'
            svg.append(f'<path d="M36 {y(r)}h396" {style}/>'
                       f'<text x="29" y="{y(r)+5}" text-anchor="end">{r}×</text>')
        svg.append(line(values, "selected-ratio"))
        for a, v in zip(starts, values, strict=True):
            svg.append(f'<text x="{x(a)}" y="225" text-anchor="middle">{a}</text>')
            svg.append(f'<circle cx="{x(a)}" cy="{y(v):.2f}" r="4">'
                       f'<title>Periods {a}–{a+4} · {v:.3f}×</title></circle>')
            if a in (9, 21, 45):
                svg.append(f'<text class="value" x="{x(a)}" y="{y(v)-12:.2f}" '
                           f'text-anchor="middle">{v:.2f}</text>')
        svg.append('<text x="234" y="250" text-anchor="middle">Window start (drive periods)</text></svg>')
        hidden = '' if key == 'mean' else ' hidden'
        figures.append(f'<figure data-series="{key}"{hidden}>' + ''.join(svg)
                       + f'<figcaption>{caption}</figcaption></figure>')
    return ('<label hidden>Detuning <select id="detuning">' + ''.join(options)
            + '</select></label>' + ''.join(figures))


def protect_math(text):
    """Keep $…$ and $$…$$ away from Markdown emphasis and escaping."""
    store = []

    def keep(m):
        store.append(m.group(0))
        return f"\x00MATH{len(store)-1}\x00"
    fenced = re.split(r"(^```.*?^```$)", text, flags=re.S | re.M)
    for i in range(0, len(fenced), 2):
        fenced[i] = re.sub(r"\$\$.+?\$\$", keep, fenced[i], flags=re.S)
        fenced[i] = re.sub(r"(?<![\\$])\$(?!\s)[^$\n]+?(?<!\s)\$", keep, fenced[i])
    return "".join(fenced), store


def restore_math(html, store):
    return re.sub(r"\x00MATH(\d+)\x00", lambda m: escape(store[int(m.group(1))], quote=False), html)


def rewrite(html, note, out, rev):
    """Notes stay on the site; images are copied; everything else points at GitHub at this commit."""
    def fix(m):
        attr, target = m.group(1), m.group(2)
        if re.match(r"^(https?:|mailto:|#)", target):
            return m.group(0)
        path, _, anchor = target.partition("#")
        resolved = (note.parent / path).resolve()
        try:
            rel = resolved.relative_to(ROOT).as_posix()
        except ValueError:
            return m.group(0)
        if not resolved.exists():
            raise ValueError(f"Missing target in {note.name}: {target}")
        hash_ = f"#{anchor}" if anchor else ""
        if rel.startswith("notes/") and rel.endswith(".md"):
            new = Path(rel).stem + ".html" + hash_
        elif rel in ("explorer/index.html", "explorer"):
            new = "../explorer/" + hash_
        elif attr == "src" and resolved.suffix.lower() in {".png", ".svg", ".jpg", ".jpeg"}:
            dest = out / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(resolved, dest)
            new = "../" + rel
        else:
            kind = "tree" if resolved.is_dir() else "blob"
            # Signed notes can name files subsequently moved or replaced.
            ref = rev if rev and rel.startswith("bench/") else SHA
            new = f"{GH}/{kind}/{ref}/{rel}{hash_}"
        return f'{attr}="{escape(new)}"'
    return re.sub(r'(href|src)="([^"]+)"', fix, html)


def stamped_revision(stem):
    if not (ROOT / "notes/timestamps" / f"{stem}.tsr").exists():
        return None
    rev = git("log", "--diff-filter=A", "-1", "--format=%H", "--", f"notes/timestamps/{stem}.tsr")
    if not rev:
        raise ValueError(f"No recorded revision for {stem}")
    return rev


def record(note, rev):
    source = f'<a href="{GH}/blob/{SHA}/notes/{note.name}">Markdown source</a>'
    if note.stem in {"2026-12-20-prep-plan", "2026-12-20-prep-results"}:
        # Keep the new interpretation outside the signed Markdown.
        source += (' · <a href="2026-12-20-prep-amend.html">Later amendment to the '
                   'five-ion SD forecast</a>')
    if note.stem == "2026-12-21-low-signal-results":
        source += (f' · <a href="{GH}/blob/{SHA}/PROVENANCE.md#low-signal-record-check">'
                   'Boundary counts and interpretation</a>')
    if note.stem in {"2026-12-20-relax-plan", "2026-12-20-relax-amend", "2026-12-21-relax-results"}:
        source += (' · <a href="../index.html#relaxation">Four-ion plot</a>'
                   f' · <a href="{GH}/blob/{SHA}/PROVENANCE.md#relaxation-record-check">'
                   'Timing and numerical clarifications</a>')
    if not rev:
        return f'<p class="meta">{source}</p>'
    command = ("python -I tools/verify_fig2_note.py" if note.stem == "2026-12-18-fig2-archive"
               else f"python -I tools/verify_notes.py {note.stem}")
    return (f'<p class="meta record">{source} · DFN receipt · Verify at '
            f'<a href="{GH}/tree/{rev}">{rev[:12]}</a> with <code>{command}</code></p>')


def main(outdir):
    if git("rev-parse", "--is-shallow-repository") == "true":
        raise ValueError("Build with full Git history for accurate DFN verification revisions")
    out = Path(outdir).resolve()
    if out.exists():
        raise SystemExit(f"{out} exists; give a new directory")
    (out / "notes").mkdir(parents=True)
    (out / "explorer").mkdir()
    shutil.copy2(ROOT / "explorer/index.html", out / "explorer/index.html")
    shutil.copy2(PAGES / "site.css", out / "site.css")
    (out / ".nojekyll").write_text("")
    md = markdown.Markdown(extensions=["tables", "fenced_code", "sane_lists", "toc"])
    rows = []
    for note in sorted((ROOT / "notes").glob("*.md")):
        text = note.read_text(encoding="utf-8")
        title = (re.search(r"^# (.+)$", text, re.M) or [None, note.stem])[1]
        protected, store = protect_math(text)
        body = restore_math(md.reset().convert(protected), store)
        rev = stamped_revision(note.stem)
        body = rewrite(body, note, out, rev)
        html = page(title, record(note, rev) + body, 1, has_math=bool(store))
        (out / "notes" / f"{note.stem}.html").write_text(html, encoding="utf-8")
        if note.name == "INDEX.md":
            continue
        date = note.stem[:10] if re.match(r"^\d{4}-\d{2}-\d{2}-", note.stem) else "Background"
        rows.append((date, note.stem, title, rev))
    rows.sort(key=lambda row: (row[0] != "Background", row[0]), reverse=True)
    listing = []
    for date, stem, title, rev in rows:
        tag = '<span class="tag">DFN</span>' if rev else ''
        stamp = f'<time>{date}</time>' if date != "Background" else '<span class="meta">Background</span>'
        listing.append(f'<li>{stamp} <a href="notes/{stem}.html">{escape(title)}</a> {tag}</li>')
    body = Template((PAGES / "home.html").read_text(encoding="utf-8")).substitute(
        count=len(rows), rows="\n".join(listing), stamped=sum(bool(r[3]) for r in rows),
        src=f"{GH}/tree/{SHA}", blob=f"{GH}/blob/{SHA}", trace=trace_plot(),
        relaxation=relaxation_plot())
    (out / "index.html").write_text(page("Spin dynamics in trapped ions", body, 0), encoding="utf-8")
    print(f"{out}: {len(rows)} notes, guide and explorer, built from {SHORT}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(sys.argv[1])
