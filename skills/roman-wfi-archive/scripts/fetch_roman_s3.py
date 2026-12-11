#!/usr/bin/env python3
"""Fetch Roman WFI L2/L3/L4 products anonymously from AWS S3 (s3://stpubdata/roman/public/).

Usage:
    python fetch_roman_s3.py --pid 1060 --level L3 --target ngc1316 \
        r01060_p_v01001001003001_052m38x64y60_f158_coadd.asdf
"""

from __future__ import annotations

import argparse
import hashlib
import os
import time
from pathlib import Path

import s3fs


def default_data_root() -> Path:
    return Path(os.environ.get("ROMAN_DATA_DIR", Path.home() / "data" / "roman"))


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--pid", type=int, required=True, help="Roman Program ID (e.g., 1060)")
    parser.add_argument(
        "--level", choices=("L1", "L2", "L3", "L4"), required=True, help="Data product level"
    )
    parser.add_argument("--target", default="misc", help="Subfolder under downloads/")
    parser.add_argument("--out-dir", type=Path, help="Override full output directory")
    parser.add_argument(
        "--dry-run", action="store_true", help="Verify S3 existence without download"
    )
    parser.add_argument("filenames", nargs="+", help="Exact Roman filenames to fetch")
    args = parser.parse_args()

    out_dir = args.out_dir or (default_data_root() / "downloads" / args.target / args.level)
    out_dir.mkdir(parents=True, exist_ok=True)
    fs = s3fs.S3FileSystem(anon=True)

    for fn in args.filenames:
        s3_key = f"stpubdata/roman/public/{args.pid}/{args.level}/{fn}"
        dst = out_dir / fn
        if args.dry_run:
            exists = fs.exists(s3_key)
            size_mb = fs.info(s3_key)["size"] / 1e6 if exists else 0.0
            print(f"[{'OK' if exists else 'MISSING'}] s3://{s3_key} ({size_mb:.1f} MB)")
            continue
        if dst.exists() and dst.stat().st_size > 0:
            print(f"[CACHED] {dst} ({dst.stat().st_size / 1e6:.1f} MB)")
            continue
        t0 = time.monotonic()
        print(f"[FETCH] s3://{s3_key} -> {dst}", flush=True)
        fs.get(s3_key, str(dst))
        dt = time.monotonic() - t0
        size_mb = dst.stat().st_size / 1e6
        digest = sha256_file(dst)[:16]
        print(
            f"  Done: {size_mb:.1f} MB in {dt:.1f} s ({size_mb / max(dt, 0.1):.1f} MB/s, {digest})"
        )


if __name__ == "__main__":
    main()
