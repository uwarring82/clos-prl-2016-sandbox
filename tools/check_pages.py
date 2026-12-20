# SPDX-License-Identifier: MIT
"""Check an assembled site offline. Run python -I tools/check_pages.py OUTDIR."""
from html.parser import HTMLParser
from pathlib import Path
import sys
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]


class Links(HTMLParser):
    def __init__(self, path):
        super().__init__()
        self.links, self.ids = set(), set()
        self.feed(path.read_text(encoding="utf-8"))
        self.close()

    def handle_starttag(self, tag, attrs):
        for name, value in attrs:
            if name in {"href", "src"} and value:
                self.links.add(value)
            if name == "id":
                self.ids.add(value)


def check(site):
    home = site / "index.html"
    explorer = site / "explorer/index.html"
    pages = {file: Links(file) for file in [home, *sorted((site / "notes").glob("*.html"))]}
    if explorer.read_bytes() != (ROOT / "explorer/index.html").read_bytes():
        raise ValueError("Site explorer differs from the standalone file")
    for note in (ROOT / "notes").glob("*.md"):
        route = f"notes/{note.stem}.html"
        if route not in pages[home].links:
            raise ValueError(f"Missing home page link to {route}")
    for source, page in pages.items():
        for link in sorted(page.links):
            uri = urlsplit(link)
            if uri.netloc or uri.scheme:
                continue
            target = (source.parent / unquote(uri.path)).resolve() if uri.path else source
            if target.is_dir():
                target /= "index.html"
            if not target.is_relative_to(site) or not target.is_file():
                raise ValueError(f"Broken link in {source.name}: {link}")
            # The standalone explorer interprets its own view fragments.
            if target in pages and uri.fragment and unquote(uri.fragment) not in pages[target].ids:
                raise ValueError(f"Missing anchor in {source.name}: {link}")
    print(f"Checked {len(pages)} pages, their internal links and the standalone explorer.")


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve())
