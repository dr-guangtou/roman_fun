"""Build a local SQLite FTS5 full-text search index over archived Roman documentation.

Reads archived HTML files listed in ``/Users/shuang/data/roman/manifests/sources_manifest.csv``
(plus any PDFs placed under ``/Users/shuang/data/roman/sources/rdox_pdf/``), strips navigation
boilerplate, and writes an FTS5 index to ``/Users/shuang/data/roman/index/roman_sources.sqlite``.

Usage:
    uv run --locked python scripts/build_source_index.py
"""

import csv
import re
import sqlite3
import subprocess
from pathlib import Path

from bs4 import BeautifulSoup

DATA_ROOT = Path("/Users/shuang/data/roman")
MANIFEST_PATH = DATA_ROOT / "manifests" / "sources_manifest.csv"
INDEX_PATH = DATA_ROOT / "index" / "roman_sources.sqlite"
SKIP_FILENAMES = {"chunhaoto_footprint_L1.html"}


def extract_html_document(path: Path, source_group: str) -> tuple[str, str]:
    html = path.read_text(encoding="utf-8", errors="ignore")
    soup = BeautifulSoup(html, "html.parser")
    title = soup.title.get_text(" ", strip=True) if soup.title else path.stem

    container = None
    if source_group == "rdox":
        container = soup.find("article") or soup.find("main")
    elif source_group == "mast_manual":
        container = soup.find(id="main-content") or soup.find("main")
    else:
        container = soup.find("main") or soup.body

    root = container if container is not None else soup
    for tag in root.find_all(["script", "style", "nav", "aside", "noscript"]):
        tag.decompose()

    lines = [line.strip() for line in root.get_text("\n").splitlines()]
    cleaned = "\n".join(line for line in lines if line)
    cleaned = re.sub(r"\n{3,}", "\n\n", cleaned)
    return title, cleaned


def extract_pdf_document(path: Path) -> tuple[str, str]:
    result = subprocess.run(
        ["pdftotext", str(path), "-"],
        capture_output=True,
        text=True,
        check=True,
    )
    return path.stem, result.stdout


def main() -> None:
    if not MANIFEST_PATH.exists():
        raise FileNotFoundError(f"Manifest not found: {MANIFEST_PATH}")

    INDEX_PATH.parent.mkdir(parents=True, exist_ok=True)
    if INDEX_PATH.exists():
        INDEX_PATH.unlink()

    connection = sqlite3.connect(INDEX_PATH)
    connection.execute(
        """
        CREATE VIRTUAL TABLE documents USING fts5(
            source_group,
            title,
            url,
            local_path,
            retrieved_utc,
            body
        )
        """
    )

    indexed = 0
    with MANIFEST_PATH.open("r", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row["http_status"] != "200":
                continue
            local_path = Path(row["local_path"])
            if not local_path.exists() or local_path.name in SKIP_FILENAMES:
                continue
            title, body = extract_html_document(local_path, row["source_group"])
            if not body.strip():
                continue
            connection.execute(
                "INSERT INTO documents VALUES (?, ?, ?, ?, ?, ?)",
                (
                    row["source_group"],
                    title,
                    row["url"],
                    str(local_path),
                    row["retrieved_utc"],
                    body,
                ),
            )
            indexed += 1

    pdf_dir = DATA_ROOT / "sources" / "rdox_pdf"
    if pdf_dir.exists():
        for pdf_path in sorted(pdf_dir.glob("*.pdf")):
            title, body = extract_pdf_document(pdf_path)
            connection.execute(
                "INSERT INTO documents VALUES (?, ?, ?, ?, ?, ?)",
                ("rdox_pdf", title, str(pdf_path), str(pdf_path), "", body),
            )
            indexed += 1

    connection.commit()
    connection.close()
    print(f"Indexed {indexed} documents into {INDEX_PATH}")


if __name__ == "__main__":
    main()
