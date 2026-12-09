"""Query the local SQLite FTS5 index of archived Roman documentation.

Usage:
    uv run --locked python scripts/search_sources.py "persistence" [--limit 10] [--group rdox]
"""

import argparse
import sqlite3
from pathlib import Path

INDEX_PATH = Path("/Users/shuang/data/roman/index/roman_sources.sqlite")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("query", help="FTS5 search query")
    parser.add_argument("--limit", type=int, default=10, help="Maximum matches to print")
    parser.add_argument("--group", default="", help="Optional source_group filter")
    args = parser.parse_args()

    if not INDEX_PATH.exists():
        raise FileNotFoundError(f"Index not found: {INDEX_PATH}. Run build_source_index.py first.")

    connection = sqlite3.connect(INDEX_PATH)
    sql = (
        "SELECT source_group, title, url, "
        "snippet(documents, 5, '[', ']', ' ... ', 28) "
        "FROM documents WHERE documents MATCH ? "
    )
    params: list[object] = [args.query]
    if args.group:
        sql += "AND source_group = ? "
        params.append(args.group)
    sql += "ORDER BY bm25(documents) LIMIT ?"
    params.append(args.limit)

    rows = connection.execute(sql, params).fetchall()
    connection.close()
    print(f"Found {len(rows)} matches for {args.query!r}:")
    for idx, (group, title, url, snippet) in enumerate(rows, start=1):
        clean_snippet = " ".join(snippet.split())
        print(f"\n{idx}. [{group}] {title}\n   {url}\n   {clean_snippet}")


if __name__ == "__main__":
    main()
