# SPDX-License-Identifier: MIT
"""Assemble the public review site: the offline explorer plus every lab note.

Usage: python -I tools/build_pages.py OUTDIR

The explorer is copied byte for byte. Each Markdown note is rendered to HTML
with its mathematics left for MathJax; links to other notes stay on the site,
links to code and data point at the exact commit on GitHub. The site records
the commit it was built from, and for every DFN-timestamped note the revision
at which `tools/verify_notes.py` checks it.
"""
from html import escape
from pathlib import Path
import os
import re
import shutil
import subprocess
import sys

import markdown

ROOT = Path(__file__).resolve().parents[1]
REPO = os.environ.get("GITHUB_REPOSITORY", "uwarring82/clos-prl-2016-sandbox")
GH = f"https://github.com/{REPO}"


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, text=True).strip()


SHA = git("rev-parse", "HEAD")
SHORT = SHA[:12]
MATHJAX = ('<script>window.MathJax={tex:{inlineMath:[["$","$"]],displayMath:[["$$","$$"]]}};</script>'
           '<script defer src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-chtml.js"></script>')
CSS = """
:root{--ink:#16242b;--muted:#55666d;--line:#d8e0e2;--accent:#0b6e72;--bg:#fbfcfc}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);
font:16px/1.55 system-ui,-apple-system,"Segoe UI",sans-serif}
main{max-width:52rem;margin:0 auto;padding:1.5rem 1.1rem 4rem}
a{color:var(--accent)}h1{font-size:1.6rem;line-height:1.25}h2{font-size:1.2rem;margin-top:2rem}
.meta{color:var(--muted);font-size:.9rem}.banner{border-left:4px solid var(--accent);
padding:.6rem .9rem;background:#eef5f5;margin:1rem 0}table{border-collapse:collapse;
display:block;overflow-x:auto;font-size:.92rem}th,td{border-bottom:1px solid var(--line);
padding:.35rem .6rem;text-align:left;vertical-align:top}pre{overflow-x:auto;background:#f1f4f5;
padding:.7rem;font-size:.82rem}code{font-size:.9em}img{max-width:100%;height:auto}
nav{font-size:.92rem;margin-bottom:1rem}.tag{font-size:.75rem;border:1px solid var(--line);
border-radius:1rem;padding:.05rem .5rem;color:var(--muted);white-space:nowrap}
"""


def page(title, body, depth):
    up = "../" * depth
    return (f'<!doctype html><html lang="en"><head><meta charset="utf-8">'
            f'<meta name="viewport" content="width=device-width,initial-scale=1">'
            f'<title>{escape(title)}</title><style>{CSS}</style>{MATHJAX}</head><body><main>'
            f'<nav><a href="{up}index.html">Clos et al. (2016) sandbox</a> · '
            f'<a href="{up}explorer/">Explorer</a> · <a href="{GH}/issues">Comment on GitHub</a></nav>'
            f'{body}<p class="meta">Built from <a href="{GH}/tree/{SHA}">{SHORT}</a>. '
            f'Cite <a href="https://doi.org/10.1103/PhysRevLett.117.170401">Clos et al., '
            f'Phys. Rev. Lett. 117, 170401 (2016)</a> for the underlying work.</p></main></body></html>\n')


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


def rewrite(html, note, out):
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
        hash_ = f"#{anchor}" if anchor else ""
        if rel.startswith("notes/") and rel.endswith(".md"):
            new = Path(rel).stem + ".html" + hash_
        elif rel in ("explorer/index.html", "explorer"):
            new = "../explorer/"
        elif attr == "src" and resolved.suffix.lower() in {".png", ".svg", ".jpg", ".jpeg"}:
            dest = out / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(resolved, dest)
            new = "../" + rel
        else:
            kind = "tree" if resolved.is_dir() else "blob"
            new = f"{GH}/{kind}/{SHA}/{rel}{hash_}"
        return f'{attr}="{escape(new)}"'
    return re.sub(r'(href|src)="([^"]+)"', fix, html)


def stamped_revision(stem):
    # A note may have been committed before DFN issued the receipt.
    receipt = Path("notes/timestamps") / f"{stem}.tsr"
    if not (ROOT / receipt).exists():
        return None
    return git("log", "--diff-filter=A", "-1", "--format=%H", "--", receipt.as_posix()) or None


def main(outdir):
    out = Path(outdir).resolve()
    if out.exists():
        raise SystemExit(f"{out} exists; give a new directory")
    (out / "notes").mkdir(parents=True)
    (out / "explorer").mkdir()
    shutil.copy2(ROOT / "explorer/index.html", out / "explorer/index.html")
    (out / ".nojekyll").write_text("")
    md = markdown.Markdown(extensions=["tables", "fenced_code", "sane_lists", "toc"])
    rows = []
    for note in sorted((ROOT / "notes").glob("*.md")):
        text = note.read_text(encoding="utf-8")
        title = (re.search(r"^# (.+)$", text, re.M) or [None, note.stem])[1]
        protected, store = protect_math(text)
        body = restore_math(md.reset().convert(protected), store)
        body = rewrite(body, note, out)
        rev = stamped_revision(note.stem)
        head = (f'<p class="meta">Source: <a href="{GH}/blob/{SHA}/notes/{note.name}">notes/{note.name}</a>')
        if rev:
            head += (f' · DFN timestamp; verify with <code>python -I tools/verify_notes.py {note.stem}</code> '
                     f'at <a href="{GH}/tree/{rev}">{rev[:12]}</a>')
        head += "</p>"
        (out / "notes" / f"{note.stem}.html").write_text(page(title, head + body, 1), encoding="utf-8")
        date = note.stem[:10] if re.match(r"\d{4}-\d{2}-\d{2}", note.stem) else "undated"
        rows.append((date, note.stem, title, rev))
    rows.sort(key=lambda r: (r[0], r[1]), reverse=True)
    table = "".join(
        f'<tr><td>{d}</td><td><a href="notes/{s}.html">{escape(t)}</a></td>'
        f'<td>{"<span class=tag>timestamped</span>" if r else ""}</td></tr>' for d, s, t, r in rows)
    body = f"""<h1>Clos et al. (2016) sandbox · open for review</h1>
<p>Exploratory numerics around <a href="https://doi.org/10.1103/PhysRevLett.117.170401">Clos, Porras, Warring
and Schaetz, Phys. Rev. Lett. 117, 170401 (2016)</a>. Nothing here is peer reviewed. Comments and objections
are welcome as <a href="{GH}/issues">GitHub issues</a>.</p>
<div class="banner"><strong><a href="explorer/">Spin–mode explorer</a></strong> · a standalone instrument that runs
in the browser without network access. Every edge, current and entanglement bound comes from a simulation at
nominal parameters in the bare spin–Fock basis. The dashed reference curve is digitised from the numerical lines
of Fig. 2(a) in the authors' arXiv v2 manuscript; measured points are not shown. Three-ion live runs at cutoff 6
are qualitative. Start with the <a href="notes/2026-12-19-review.html">consolidated review</a>.</div>
<h2>Lab notes ({len(rows)})</h2>
<p class="meta">Newest first. Timestamped notes carry an RFC 3161 receipt from DFN that binds the note and its
listed files; it establishes existence at issuance, not correctness.</p>
<table><thead><tr><th>Date</th><th>Note</th><th></th></tr></thead><tbody>{table}</tbody></table>
<h2>Source and reproduction</h2>
<p><a href="{GH}">Repository</a> · <a href="{GH}/blob/{SHA}/README.md">README</a> ·
<a href="{GH}/blob/{SHA}/PROVENANCE.md">Provenance</a> · <a href="{GH}/blob/{SHA}/explorer/README.md">Explorer guide</a>.
Code MIT, text and figures CC BY 4.0; the published paper keeps its own copyright.</p>"""
    (out / "index.html").write_text(page("Clos et al. (2016) sandbox", body, 0), encoding="utf-8")
    print(f"{out}: {len(rows)} notes, explorer, built from {SHORT}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(sys.argv[1])
