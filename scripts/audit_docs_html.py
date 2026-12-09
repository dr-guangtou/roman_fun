"""Audit built Sphinx HTML pages for math hygiene and broken local assets.

Checks every HTML file under ``_build/html`` (excluding Sphinx search/genindex pages)
for:
1. Stray literal ``$`` signs in rendered article prose outside MathJax spans and code.
2. Unrendered LaTeX commands (e.g., ``\\frac``, ``\\mathrm``, ``\\alpha``) leaking into prose.
3. Missing local bundled font or MathJax asset files referenced by ``_static``.

Usage: ``uv run --locked python scripts/audit_docs_html.py [_build/html]``
"""

import argparse
import re
import sys
from html.parser import HTMLParser
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_BUILD_DIR = REPOSITORY_ROOT / "_build" / "html"
SKIP_HTML = {"search.html", "genindex.html"}
RAW_LATEX_RE = re.compile(
    r"\\(?:frac|mathrm|mathbf|mathit|text|sqrt|sum|int|alpha|beta|gamma|delta|sigma|lambda|mu|nu|pm|times|approx|sim|leq|geq|le|ge)\b"
)


class ArticleTextExtractor(HTMLParser):
    """Extract visible prose text inside <article>, skipping code/pre/script/style/math."""

    SKIP_TAGS = {"script", "style", "code", "pre", "kbd", "samp", "svg", "noscript"}

    def __init__(self) -> None:
        super().__init__()
        self.in_article = False
        self.skip_depth = 0
        self.math_depth = 0
        self.chunks: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        attr_map = dict(attrs)
        classes = set((attr_map.get("class") or "").split())
        if tag == "article":
            self.in_article = True
            return
        if not self.in_article:
            return
        if tag in self.SKIP_TAGS or self.skip_depth > 0:
            self.skip_depth += 1
            return
        if "math" in classes or "arithmatex" in classes or self.math_depth > 0:
            self.math_depth += 1

    def handle_endtag(self, tag: str) -> None:
        if tag == "article" and self.in_article and self.skip_depth == 0 and self.math_depth == 0:
            self.in_article = False
            return
        if not self.in_article:
            return
        if self.skip_depth > 0:
            self.skip_depth -= 1
        elif self.math_depth > 0:
            self.math_depth -= 1

    def handle_data(self, data: str) -> None:
        if self.in_article and self.skip_depth == 0 and self.math_depth == 0:
            self.chunks.append(data)


def audit_html_file(path: Path) -> list[str]:
    issues: list[str] = []
    extractor = ArticleTextExtractor()
    extractor.feed(path.read_text(encoding="utf-8"))
    prose = " ".join(extractor.chunks)
    for match in re.finditer(r"\$+", prose):
        snippet = prose[max(0, match.start() - 25) : min(len(prose), match.end() + 25)]
        issues.append(f"Stray literal '$' in prose: ...{snippet.strip()}...")
    for match in RAW_LATEX_RE.finditer(prose):
        snippet = prose[max(0, match.start() - 25) : min(len(prose), match.end() + 25)]
        issues.append(f"Unrendered LaTeX command in prose: ...{snippet.strip()}...")
    return issues


def check_bundled_assets(build_dir: Path) -> list[str]:
    required = [
        build_dir / "_static" / "vendor" / "mathjax" / "tex-mml-chtml.js",
        build_dir / "_static" / "note_style.css",
        build_dir / "_static" / "note_style_theme.js",
    ]
    issues = [
        f"Missing required asset: {p.relative_to(build_dir)}" for p in required if not p.exists()
    ]
    fonts_dir = build_dir / "_static" / "fonts"
    if not fonts_dir.exists() or not list(fonts_dir.glob("*.woff2")):
        issues.append("Missing bundled WOFF2 font files under _static/fonts/")
    return issues


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "build_dir",
        nargs="?",
        default=str(DEFAULT_BUILD_DIR),
        help="Path to built HTML directory (default: _build/html)",
    )
    args = parser.parse_args()
    build_dir = Path(args.build_dir).resolve()
    if not build_dir.exists():
        print(f"ERROR: build directory does not exist: {build_dir}", file=sys.stderr)
        sys.exit(1)

    failures: list[str] = []
    failures.extend(check_bundled_assets(build_dir))

    html_files = sorted(p for p in build_dir.rglob("*.html") if p.name not in SKIP_HTML)
    for html_path in html_files:
        for issue in audit_html_file(html_path):
            rel = html_path.relative_to(build_dir)
            failures.append(f"{rel}: {issue}")

    if failures:
        print("HTML audit FAILED:")
        for line in failures:
            print(f"  - {line}")
        sys.exit(1)

    print(f"HTML audit PASSED ({len(html_files)} pages checked, bundled assets verified).")


if __name__ == "__main__":
    main()
