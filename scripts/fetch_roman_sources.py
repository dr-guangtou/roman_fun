"""Fetch and archive authoritative Roman WFI documentation pages outside Git.

Mirrors WFI-relevant live HTML pages from:
1. Roman User Documentation (RDox, https://roman-docs.stsci.edu/)
2. MAST Roman Archive Manual (https://outerspace.stsci.edu/spaces/Roman/...)
3. Chun-Hao To Roman Commissioning Tools (https://chunhaoto.com/Roman_commissioning/)

Saves HTML files under ``/Users/shuang/data/roman/sources/`` and writes a provenance
manifest with retrieval timestamps and SHA-256 checksums to
``/Users/shuang/data/roman/manifests/sources_manifest.csv``.

Usage:
    uv run --locked python scripts/fetch_roman_sources.py [--limit N] [--force]
"""

import argparse
import csv
import hashlib
import re
import time
from datetime import UTC, datetime
from pathlib import Path
from urllib.parse import urljoin

import requests
from bs4 import BeautifulSoup

DATA_ROOT = Path("/Users/shuang/data/roman")
SOURCES_DIR = DATA_ROOT / "sources"
MANIFEST_PATH = DATA_ROOT / "manifests" / "sources_manifest.csv"

RDOX_BASE = "https://roman-docs.stsci.edu"
MAST_BASE = "https://outerspace.stsci.edu"

RDOX_INCLUDE_PREFIXES = (
    "/roman-news-hub",
    "/roman-acknowledgements-and-citation-guidelines",
    "/roman-community-defined-surveys",
    "/roman-instruments/the-wide-field-instrument",
    "/data-handbook",
    "/simulation-tools",
    "/glossary-and-acronyms",
)
RDOX_EXCLUDE_SUBSTRINGS = (
    "coronagraph",
    "roman-proposals",
    "/raug",
)

MAST_SEED_PATHS = [
    "/spaces/Roman/pages/428055996/Roman+Archive+Manual",
    "/spaces/Roman/pages/473858394/Quick+Start+Guide",
    "/spaces/Roman/pages/473858396/Data+Access",
    "/spaces/Roman/pages/428055999/Web+Search+Forms",
    "/spaces/Roman/pages/473858402/APIs",
    "/spaces/Roman/pages/473858403/Roman+Research+Nexus",
    "/spaces/Roman/pages/443875503/Subscriptions",
    "/spaces/Roman/pages/473858405/Data+Products+in+MAST",
    "/spaces/Roman/pages/473858406/WFI+Science+Data+Products+in+MAST",
    "/spaces/Roman/pages/473858413/Engineering+and+Supplemental+Data+in+MAST",
    "/spaces/Roman/pages/473858415/File+Formats+ASDF+and+Parquet",
]

REQUEST_TIMEOUT_SECONDS = 30
MAX_RETRIES = 3
POLITE_DELAY_SECONDS = 0.25


def sanitize_slug(path: str) -> str:
    slug = path.strip("/").replace("/", "__")
    slug = re.sub(r"[^A-Za-z0-9._-]+", "_", slug)
    return slug or "index"


def sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def fetch_with_retry(session: requests.Session, url: str) -> tuple[int, bytes]:
    last_error: Exception | None = None
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            response = session.get(url, timeout=REQUEST_TIMEOUT_SECONDS)
            if response.status_code == 200:
                return response.status_code, response.content
            if response.status_code in (429, 500, 502, 503, 504) and attempt < MAX_RETRIES:
                time.sleep(1.5 * attempt)
                continue
            return response.status_code, response.content
        except requests.RequestException as exc:
            last_error = exc
            if attempt < MAX_RETRIES:
                time.sleep(1.5 * attempt)
    raise RuntimeError(f"Failed to fetch {url}: {last_error}")


def collect_rdox_targets(home_html_path: Path) -> list[tuple[str, str, Path]]:
    soup = BeautifulSoup(home_html_path.read_text(errors="ignore"), "html.parser")
    targets: list[tuple[str, str, Path]] = []
    seen: set[str] = set()
    rdox_dir = SOURCES_DIR / "rdox_html"
    rdox_dir.mkdir(parents=True, exist_ok=True)

    for anchor in soup.find_all("a", href=True):
        href = anchor["href"].split("#")[0].rstrip("/")
        if not href.startswith("/"):
            continue
        if href in seen:
            continue
        if any(bad in href.lower() for bad in RDOX_EXCLUDE_SUBSTRINGS):
            continue
        if any(href == p or href.startswith(p + "/") for p in RDOX_INCLUDE_PREFIXES):
            seen.add(href)
            url = urljoin(RDOX_BASE, href)
            local = rdox_dir / f"{sanitize_slug(href)}.html"
            targets.append(("rdox", url, local))

    glossary_href = "/glossary-and-acronyms"
    if glossary_href not in seen:
        targets.append(
            (
                "rdox",
                urljoin(RDOX_BASE, glossary_href),
                rdox_dir / f"{sanitize_slug(glossary_href)}.html",
            )
        )
    return targets


def collect_mast_targets() -> list[tuple[str, str, Path]]:
    mast_dir = SOURCES_DIR / "mast_html"
    mast_dir.mkdir(parents=True, exist_ok=True)
    targets: list[tuple[str, str, Path]] = []
    for path in MAST_SEED_PATHS:
        url = urljoin(MAST_BASE, path)
        local = mast_dir / f"{sanitize_slug(path)}.html"
        targets.append(("mast_manual", url, local))
    return targets


def discover_extra_mast_links(html_bytes: bytes, existing_urls: set[str]) -> list[tuple[str, Path]]:
    soup = BeautifulSoup(html_bytes.decode("utf-8", errors="ignore"), "html.parser")
    mast_dir = SOURCES_DIR / "mast_html"
    extras: list[tuple[str, Path]] = []
    for anchor in soup.find_all("a", href=True):
        href = anchor["href"].split("#")[0].split("?")[0]
        if "/spaces/Roman/pages/" not in href:
            continue
        if "CGI" in href or "Coronagraph" in href:
            continue
        url = urljoin(MAST_BASE, href)
        if url not in existing_urls:
            existing_urls.add(url)
            extras.append((url, mast_dir / f"{sanitize_slug(href)}.html"))
    return extras


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--limit", type=int, default=0, help="Limit fetched pages (0 = all)")
    parser.add_argument("--force", action="store_true", help="Re-download cached files")
    args = parser.parse_args()

    SOURCES_DIR.mkdir(parents=True, exist_ok=True)
    MANIFEST_PATH.parent.mkdir(parents=True, exist_ok=True)

    session = requests.Session()
    session.headers.update({"User-Agent": "roman_fun-knowledge-base/0.1 (research documentation)"})

    home_html = SOURCES_DIR / "rdox_home.html"
    if not home_html.exists() or args.force:
        status, payload = fetch_with_retry(session, RDOX_BASE + "/")
        if status != 200:
            raise RuntimeError(f"RDox home returned HTTP {status}")
        home_html.write_bytes(payload)

    targets = collect_rdox_targets(home_html) + collect_mast_targets()
    if args.limit > 0:
        targets = targets[: args.limit]

    manifest_rows: list[dict[str, str | int]] = []
    seen_mast_urls = {url for grp, url, _ in targets if grp == "mast_manual"}
    extra_mast_queue: list[tuple[str, str, Path]] = []

    fetched_count = 0
    cached_count = 0
    failed_count = 0

    all_targets = list(targets)
    idx = 0
    while idx < len(all_targets):
        group, url, local_path = all_targets[idx]
        idx += 1
        retrieved_utc = datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
        if local_path.exists() and not args.force and local_path.stat().st_size > 0:
            payload = local_path.read_bytes()
            status = 200
            cached_count += 1
        else:
            try:
                status, payload = fetch_with_retry(session, url)
            except RuntimeError as exc:
                print(f"[FAIL] {url}: {exc}")
                failed_count += 1
                manifest_rows.append(
                    {
                        "source_group": group,
                        "url": url,
                        "local_path": str(local_path),
                        "retrieved_utc": retrieved_utc,
                        "http_status": 0,
                        "bytes": 0,
                        "sha256": "",
                    }
                )
                continue
            if status == 200:
                local_path.write_bytes(payload)
                fetched_count += 1
            else:
                print(f"[HTTP {status}] {url}")
                failed_count += 1
            time.sleep(POLITE_DELAY_SECONDS)

        if group == "mast_manual" and status == 200 and args.limit == 0:
            for extra_url, extra_path in discover_extra_mast_links(payload, seen_mast_urls):
                extra_mast_queue.append(("mast_manual", extra_url, extra_path))
                all_targets.append(("mast_manual", extra_url, extra_path))

        manifest_rows.append(
            {
                "source_group": group,
                "url": url,
                "local_path": str(local_path),
                "retrieved_utc": retrieved_utc,
                "http_status": status,
                "bytes": len(payload),
                "sha256": sha256_bytes(payload) if status == 200 else "",
            }
        )

    for label, url, filename in [
        ("rdox", RDOX_BASE + "/download-an-rdox-pdf", "rdox_download_page.html"),
        ("commissioning", "https://chunhaoto.com/Roman_commissioning/", "chunhaoto_index.html"),
        (
            "commissioning",
            "https://chunhaoto.com/Roman_commissioning/roman_comm_footprint_L1.html",
            "chunhaoto_footprint_L1.html",
        ),
    ]:
        local_path = SOURCES_DIR / filename
        if local_path.exists():
            payload = local_path.read_bytes()
            manifest_rows.append(
                {
                    "source_group": label,
                    "url": url,
                    "local_path": str(local_path),
                    "retrieved_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
                    "http_status": 200,
                    "bytes": len(payload),
                    "sha256": sha256_bytes(payload),
                }
            )

    with MANIFEST_PATH.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "source_group",
                "url",
                "local_path",
                "retrieved_utc",
                "http_status",
                "bytes",
                "sha256",
            ],
        )
        writer.writeheader()
        writer.writerows(manifest_rows)

    print(
        f"Done: fetched={fetched_count}, cached={cached_count}, failed={failed_count}, "
        f"extra_mast={len(extra_mast_queue)}, manifest={MANIFEST_PATH}"
    )


if __name__ == "__main__":
    main()
