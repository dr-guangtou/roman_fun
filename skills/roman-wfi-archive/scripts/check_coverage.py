#!/usr/bin/env python3
"""Check Roman WFI coverage for (RA, Dec) via offline L1 grid and/or live MAST roman_wfi.

Usage:
    python check_coverage.py --ra 50.6738 --dec -37.2082 --radius-arcmin 5.0 --label ngc1316
    python check_coverage.py --ra 13.7535 --dec -37.6865 --offline-only
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import time
from collections import defaultdict
from pathlib import Path


def default_l1_html() -> Path:
    data_root = Path(os.environ.get("ROMAN_DATA_DIR", Path.home() / "data" / "roman"))
    return data_root / "sources" / "chunhaoto_footprint_L1.html"


def extract_js_const(html: str, name: str):
    match = re.search(rf"const\s+{name}\s*=\s*(.+?);", html)
    if not match:
        raise ValueError(f"Could not find JS const {name}")
    return json.loads(match.group(1))


def angular_sep_arcmin(ra1_deg: float, dec1_deg: float, ra2_deg: float, dec2_deg: float) -> float:
    ra1, dec1 = math.radians(ra1_deg), math.radians(dec1_deg)
    ra2, dec2 = math.radians(ra2_deg), math.radians(dec2_deg)
    cos_d = math.sin(dec1) * math.sin(dec2) + math.cos(dec1) * math.cos(dec2) * math.cos(ra1 - ra2)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos_d)))) * 60.0


def check_offline_l1_footprint(
    ra_deg: float, dec_deg: float, radius_arcmin: float, l1_html: Path
) -> dict:
    """Check coordinate coverage against Chun-Hao To's cached L1 commissioning sky grid."""
    if not l1_html.exists():
        return {"available": False, "reason": f"Missing {l1_html}"}

    html = l1_html.read_text(encoding="utf-8", errors="ignore")
    meta = extract_js_const(html, "META")
    combos = extract_js_const(html, "COMBOS")
    tbins = extract_js_const(html, "TBINS")
    prog_titles = extract_js_const(html, "PROG_TITLES")
    cells = extract_js_const(html, "CELLS")
    surveys = extract_js_const(html, "SURVEYS")

    dec_tol = (radius_arcmin + 5.0) / 60.0
    matched_cells = []
    for cell in cells:
        ra0, ra1, dec0, dec1 = cell[0], cell[1], cell[2], cell[3]
        c_dec = 0.5 * (dec0 + dec1)
        if abs(c_dec - dec_deg) > dec_tol:
            continue
        sep = angular_sep_arcmin(ra_deg, dec_deg, 0.5 * (ra0 + ra1), c_dec)
        if sep <= radius_arcmin + 2.2:
            matched_cells.append((sep, cell))

    by_elem: dict[tuple[str, str], dict] = defaultdict(
        lambda: {"max_n": 0, "max_t": 0.0, "programs": set(), "dates": set()}
    )
    survey_hits: set[str] = set()
    for _sep, cell in matched_cells:
        mask = cell[6]
        for s_idx, s_info in enumerate(surveys):
            if mask & (1 << s_idx):
                survey_hits.add(s_info["name"])
        per_n: dict[tuple[str, str], int] = defaultdict(int)
        per_t: dict[tuple[str, str], float] = defaultdict(float)
        for combo_idx, n_exp, exptime_s in cell[5]:
            prog_id, exp_type, opt_elem, _obs, _ma, tbin_idx = combos[combo_idx]
            key = (exp_type, opt_elem)
            per_n[key] += int(n_exp)
            per_t[key] += float(exptime_s)
            by_elem[key]["programs"].add(int(prog_id))
            by_elem[key]["dates"].add(tbins[tbin_idx][:10])
        for key in per_n:
            by_elem[key]["max_n"] = max(by_elem[key]["max_n"], per_n[key])
            by_elem[key]["max_t"] = max(by_elem[key]["max_t"], per_t[key])

    elements = []
    for (exp_type, opt_elem), info in sorted(by_elem.items()):
        progs = sorted(info["programs"])
        dates = sorted(info["dates"])
        elements.append(
            {
                "exposure_type": exp_type,
                "optical_element": opt_elem,
                "max_cell_exposures": info["max_n"],
                "max_cell_exptime_s": round(info["max_t"], 1),
                "programs": progs,
                "program_titles": [prog_titles.get(str(p), "") for p in progs],
                "first_date": dates[0],
                "last_date": dates[-1],
            }
        )
    return {
        "available": True,
        "queried_utc": meta["queried_utc"],
        "n_matched_cells": len(matched_cells),
        "survey_overlaps": sorted(survey_hits),
        "elements": elements,
    }


def query_mast_wfi_resilient(
    ra_deg: float,
    dec_deg: float,
    radius_arcmin: float,
    program_ids: list[int] | None = None,
    max_retries: int = 3,
    timeout_s: int = 45,
):
    """Query MAST roman_wfi with program_category='COM' and bounded retries."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astroquery.mast import MastMissions

    coord = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs")
    missions = MastMissions(mission="roman_wfi")
    missions.TIMEOUT = timeout_s

    kwargs: dict = {"coordinates": coord, "radius": radius_arcmin * u.arcmin}
    if program_ids:
        kwargs["program"] = program_ids
    else:
        kwargs["program_category"] = "COM"

    last_exc: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            t0 = time.monotonic()
            table = missions.query_region(**kwargs)
            return table, time.monotonic() - t0
        except Exception as exc:
            last_exc = exc
            if attempt < max_retries:
                wait_s = 2.0 * attempt
                print(f"  [MAST retry {attempt}/{max_retries}] {exc} (sleeping {wait_s:.0f}s)")
                time.sleep(wait_s)
    raise RuntimeError(f"MAST roman_wfi query failed after {max_retries} retries: {last_exc}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--ra", type=float, required=True, help="Target RA in degrees (ICRS)")
    parser.add_argument("--dec", type=float, required=True, help="Target Dec in degrees (ICRS)")
    parser.add_argument("--radius-arcmin", type=float, default=5.0, help="Search radius (arcmin)")
    parser.add_argument("--label", default="target", help="Target label for display")
    parser.add_argument("--l1-grid-html", type=Path, default=default_l1_html())
    parser.add_argument("--offline-only", action="store_true", help="Skip live MAST query")
    parser.add_argument("--program", type=int, nargs="*", help="Optional explicit Program IDs")
    parser.add_argument("--save-csv", type=Path, help="Optional CSV output for MAST datasets")
    args = parser.parse_args()

    print(
        f"=== Roman WFI Coverage Check: {args.label} "
        f"(RA={args.ra:.5f}, Dec={args.dec:.5f}, r={args.radius_arcmin:.1f}') ==="
    )

    off = check_offline_l1_footprint(args.ra, args.dec, args.radius_arcmin, args.l1_grid_html)
    if off["available"]:
        print(
            f"[Offline L1 grid | snapshot {off['queried_utc']}] "
            f"matched_cells={off['n_matched_cells']}, "
            f"surveys={', '.join(off['survey_overlaps']) or 'none'}"
        )
        for el in off["elements"]:
            print(
                f"  {el['exposure_type']:10s} {el['optical_element']:6s} | "
                f"max_exp={el['max_cell_exposures']:3d} ({el['max_cell_exptime_s']:7.1f} s) | "
                f"PIDs={el['programs']} | {el['first_date']}..{el['last_date']}"
            )
    else:
        print(f"[Offline L1 grid] skipped ({off['reason']})")

    if args.offline_only:
        return

    table, dt = query_mast_wfi_resilient(args.ra, args.dec, args.radius_arcmin, args.program)
    print(f"[Live MAST roman_wfi] {len(table)} datasets in {dt:.2f} s")
    by_cat_filt: dict[tuple[str, str], int] = defaultdict(int)
    for row in table:
        by_cat_filt[(str(row["dataset_category"]), str(row["optical_element"]))] += 1
    for (cat, filt), cnt in sorted(by_cat_filt.items()):
        print(f"  {cat:10s} {filt:6s}: {cnt:4d} datasets")

    if args.save_csv:
        args.save_csv.parent.mkdir(parents=True, exist_ok=True)
        with args.save_csv.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(table.colnames)
            for row in table:
                writer.writerow([row[c] for c in table.colnames])
        print(f"  Saved MAST inventory -> {args.save_csv}")


if __name__ == "__main__":
    main()
