"""Download Stage 2 Roman WFI benchmark datasets directly from public AWS S3 (stpubdata).

Fetches curated multi-band L2 (_cal.asdf), L3 (_coadd.asdf), and L4 (_cat.parquet, _segm.asdf)
products for:
- NGC 1316 (PID 1060, Dataset F: F062, F146, F158, F213 + WFI10 L2 dither pair + WFI18 check)
- NGC 300 (PID 1089, Dataset I: F062, F158, F184 + WFI01 L2)
- Abell 3128 (PID 1061, Dataset F: WFI10 G150 grism + matched F158 direct L2)

Saves all files under ``/Users/shuang/data/roman/downloads/<target>/`` and writes a
SHA-256 provenance manifest to ``/Users/shuang/data/roman/manifests/stage2_downloads_manifest.csv``.

Usage:
    uv run --locked python scripts/fetch_stage2_targets.py [--dry-run] [--target ngc1316]
"""

import argparse
import csv
import hashlib
import time
from datetime import UTC, datetime
from pathlib import Path

import s3fs

DATA_ROOT = Path("/Users/shuang/data/roman")
DOWNLOADS_DIR = DATA_ROOT / "downloads"
MANIFEST_PATH = DATA_ROOT / "manifests" / "stage2_downloads_manifest.csv"

STAGE2_MANIFEST_SPECS: list[tuple[str, int, str, str]] = [
    # (target_dir, program_id, level_dir, filename)
    # --- NGC 1316 (PID 1060, central Skycell 052m38x64y60 + WFI10 L2 + WFI18 L2) ---
    ("ngc1316", 1060, "L3", "r01060_p_v01001001002001_052m38x64y60_f062_coadd.asdf"),
    ("ngc1316", 1060, "L3", "r01060_p_v01001001004001_052m38x64y60_f146_coadd.asdf"),
    ("ngc1316", 1060, "L3", "r01060_p_v01001001003001_052m38x64y60_f158_coadd.asdf"),
    ("ngc1316", 1060, "L3", "r01060_p_v01001001001001_052m38x64y60_f213_coadd.asdf"),
    # Adjacent 2x2 corner skycells centering NGC 1316 on the 052m38 tangent plane
    ("ngc1316", 1060, "L3", "r01060_p_v01001001002001_052m38x63y60_f062_coadd.asdf"),
    ("ngc1316", 1060, "L3", "r01060_p_v01001001004001_052m38x63y60_f146_coadd.asdf"),
    ("ngc1316", 1060, "L3", "r01060_p_v01001001003001_052m38x63y60_f158_coadd.asdf"),
    ("ngc1316", 1060, "L3", "r01060_p_v01001001001001_052m38x63y60_f213_coadd.asdf"),
    ("ngc1316", 1060, "L3", "r01060_p_v01001001002001_052m38x64y61_f062_coadd.asdf"),
    ("ngc1316", 1060, "L3", "r01060_p_v01001001004001_052m38x64y61_f146_coadd.asdf"),
    ("ngc1316", 1060, "L3", "r01060_p_v01001001003001_052m38x64y61_f158_coadd.asdf"),
    ("ngc1316", 1060, "L3", "r01060_p_v01001001001001_052m38x64y61_f213_coadd.asdf"),
    ("ngc1316", 1060, "L3", "r01060_p_v01001001002001_052m38x63y61_f062_coadd.asdf"),
    ("ngc1316", 1060, "L3", "r01060_p_v01001001004001_052m38x63y61_f146_coadd.asdf"),
    ("ngc1316", 1060, "L3", "r01060_p_v01001001003001_052m38x63y61_f158_coadd.asdf"),
    ("ngc1316", 1060, "L3", "r01060_p_v01001001001001_052m38x63y61_f213_coadd.asdf"),
    ("ngc1316", 1060, "L4", "r01060_p_v01001001002001_052m38x64y60_f062_cat.parquet"),
    ("ngc1316", 1060, "L4", "r01060_p_v01001001004001_052m38x64y60_f146_cat.parquet"),
    ("ngc1316", 1060, "L4", "r01060_p_v01001001003001_052m38x64y60_f158_cat.parquet"),
    ("ngc1316", 1060, "L4", "r01060_p_v01001001001001_052m38x64y60_f213_cat.parquet"),
    ("ngc1316", 1060, "L4", "r01060_p_v01001001003001_052m38x64y60_f158_segm.asdf"),
    ("ngc1316", 1060, "L2", "r0106001001001002001_0001_wfi10_f062_cal.asdf"),
    ("ngc1316", 1060, "L2", "r0106001001001004001_0001_wfi10_f146_cal.asdf"),
    ("ngc1316", 1060, "L2", "r0106001001001003001_0001_wfi10_f158_cal.asdf"),
    ("ngc1316", 1060, "L2", "r0106001001001003001_0002_wfi10_f158_cal.asdf"),
    ("ngc1316", 1060, "L2", "r0106001001001001001_0001_wfi10_f213_cal.asdf"),
    ("ngc1316", 1060, "L2", "r0106001001001003001_0001_wfi18_f158_cal.asdf"),
    # Centered NGC 1316 WFI02 L2 F158 dither pair for Test 1 SBF auto & cross-power analysis
    ("ngc1316", 1060, "L2", "r0106001001001003001_0017_wfi02_f158_cal.asdf"),
    ("ngc1316", 1060, "L2", "r0106001001001003001_0018_wfi02_f158_cal.asdf"),
    # --- NGC 300 (PID 1089, central Skycell 014m38x51y54 + WFI01 L2) ---
    ("ngc300", 1089, "L3", "r01089_p_v03038001003001_014m38x51y54_f062_coadd.asdf"),
    ("ngc300", 1089, "L3", "r01089_p_v03038001001001_014m38x51y54_f158_coadd.asdf"),
    ("ngc300", 1089, "L3", "r01089_p_v03038001002001_014m38x51y54_f184_coadd.asdf"),
    ("ngc300", 1089, "L4", "r01089_p_v03038001003001_014m38x51y54_f062_cat.parquet"),
    ("ngc300", 1089, "L4", "r01089_p_v03038001001001_014m38x51y54_f158_cat.parquet"),
    ("ngc300", 1089, "L4", "r01089_p_v03038001002001_014m38x51y54_f184_cat.parquet"),
    ("ngc300", 1089, "L2", "r0108903038001003001_0003_wfi01_f062_cal.asdf"),
    ("ngc300", 1089, "L2", "r0108903038001001001_0003_wfi01_f158_cal.asdf"),
    ("ngc300", 1089, "L2", "r0108903038001002001_0003_wfi01_f184_cal.asdf"),
    # --- Abell 3128 (PID 1061, Dataset F G150 grism + matched direct F158 on WFI10) ---
    ("abell3128", 1061, "L2", "r0106101001001001001_0001_wfi10_grism_cal.asdf"),
    ("abell3128", 1061, "L2", "r0106101001001006001_0001_wfi10_f158_cal.asdf"),
]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--dry-run", action="store_true", help="Check S3 existence & sizes only")
    parser.add_argument("--target", default="", help="Optional filter: ngc1316, ngc300, abell3128")
    args = parser.parse_args()

    fs = s3fs.S3FileSystem(anon=True)
    specs = [s for s in STAGE2_MANIFEST_SPECS if not args.target or s[0] == args.target]

    total_bytes = 0
    rows: list[dict[str, str | int]] = []

    for target, pid, level, filename in specs:
        s3_key = f"stpubdata/roman/public/{pid}/{level}/{filename}"
        info = fs.info(s3_key)
        size = int(info["size"])
        total_bytes += size
        local_path = DOWNLOADS_DIR / target / level / filename
        status = "dry_run"

        if not args.dry_run:
            local_path.parent.mkdir(parents=True, exist_ok=True)
            if local_path.exists() and local_path.stat().st_size == size:
                status = "cached"
                print(f"[CACHED] {target}/{level}/{filename} ({size / 1e6:.1f} MB)")
            else:
                t0 = time.monotonic()
                tmp_path = local_path.with_suffix(local_path.suffix + ".part")
                fs.get(s3_key, str(tmp_path))
                tmp_path.replace(local_path)
                dt = time.monotonic() - t0
                rate = (size / 1e6) / max(dt, 1e-3)
                status = "downloaded"
                print(
                    f"[OK] {target}/{level}/{filename} "
                    f"({size / 1e6:.1f} MB in {dt:.1f}s, {rate:.1f} MB/s)"
                )
        else:
            print(f"[S3] {s3_key} -> {size / 1e6:.1f} MB")

        rows.append(
            {
                "target": target,
                "program_id": pid,
                "level": level,
                "filename": filename,
                "s3_uri": f"s3://{s3_key}",
                "local_path": str(local_path),
                "size_bytes": size,
                "status": status,
                "retrieved_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "sha256": sha256_file(local_path)
                if (not args.dry_run and local_path.exists())
                else "",
            }
        )

    print(f"\nTotal across {len(specs)} files: {total_bytes / 1e9:.2f} GB")
    if not args.dry_run:
        MANIFEST_PATH.parent.mkdir(parents=True, exist_ok=True)
        with MANIFEST_PATH.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
        print(f"Wrote SHA-256 manifest to {MANIFEST_PATH}")


if __name__ == "__main__":
    main()
