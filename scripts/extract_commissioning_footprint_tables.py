"""Extract commissioning L1 footprint summary tables from Chun-Hao To's archived HTML tool.

Reads ``/Users/shuang/data/roman/sources/chunhaoto_footprint_L1.html`` (downloaded from
https://chunhaoto.com/Roman_commissioning/roman_comm_footprint_L1.html) and writes:
- ``records/commissioning_l1_summary.csv`` (per optical-element & exposure-type totals)
- ``records/commissioning_l1_programs.csv`` (per program ID totals and date spans)

Usage:
    uv run --locked python scripts/extract_commissioning_footprint_tables.py
"""

import csv
import json
import re
from collections import defaultdict
from pathlib import Path

SOURCE_HTML = Path("/Users/shuang/data/roman/sources/chunhaoto_footprint_L1.html")
SOURCE_URL = "https://chunhaoto.com/Roman_commissioning/roman_comm_footprint_L1.html"
RECORDS_DIR = Path(__file__).resolve().parents[1] / "records"


def extract_js_const(html: str, name: str):
    match = re.search(rf"const\s+{name}\s*=\s*(.+?);", html)
    if not match:
        raise ValueError(f"Could not locate JS constant {name}")
    return json.loads(match.group(1))


def main() -> None:
    html = SOURCE_HTML.read_text(encoding="utf-8", errors="ignore")
    meta = extract_js_const(html, "META")
    combos = extract_js_const(html, "COMBOS")
    tbins = extract_js_const(html, "TBINS")
    prog_titles = extract_js_const(html, "PROG_TITLES")
    cells = extract_js_const(html, "CELLS")
    surveys = extract_js_const(html, "SURVEYS")

    # COMBOS[i] = [program, exposure_type, optical_element, obs_count, ma_table, tbin_idx]
    # CELLS[j] = [ra0, ra1, dec0, dec1, area_arcmin2, [[combo_idx, n_exp, exptime_s], ...], mask]
    elem_area_cells: dict[tuple[str, str], set[int]] = defaultdict(set)
    elem_exptime_max: dict[tuple[str, str], float] = defaultdict(float)
    elem_nexp_max: dict[tuple[str, str], int] = defaultdict(int)
    elem_programs: dict[tuple[str, str], set[int]] = defaultdict(set)
    elem_survey_cells: dict[tuple[str, str, int], set[int]] = defaultdict(set)

    prog_cells: dict[int, set[int]] = defaultdict(set)
    prog_elems: dict[int, set[str]] = defaultdict(set)
    prog_exptypes: dict[int, set[str]] = defaultdict(set)
    prog_tbins: dict[int, set[int]] = defaultdict(set)
    prog_max_t: dict[int, float] = defaultdict(float)

    for cell_idx, cell in enumerate(cells):
        entries = cell[5]
        survey_mask = cell[6]
        per_elem_t: dict[tuple[str, str], float] = defaultdict(float)
        per_elem_n: dict[tuple[str, str], int] = defaultdict(int)
        per_prog_t: dict[int, float] = defaultdict(float)

        for combo_idx, n_exp, exptime_s in entries:
            prog_id, exp_type, opt_elem, _unk, _ma, tbin_idx = combos[combo_idx]
            key = (exp_type, opt_elem)
            elem_area_cells[key].add(cell_idx)
            elem_programs[key].add(prog_id)
            per_elem_t[key] += float(exptime_s)
            per_elem_n[key] += int(n_exp)
            for s_idx in range(len(surveys)):
                if survey_mask & (1 << s_idx):
                    elem_survey_cells[(exp_type, opt_elem, s_idx)].add(cell_idx)

            prog_cells[prog_id].add(cell_idx)
            prog_elems[prog_id].add(opt_elem)
            prog_exptypes[prog_id].add(exp_type)
            prog_tbins[prog_id].add(tbin_idx)
            per_prog_t[prog_id] += float(exptime_s)

        for key, tot_t in per_elem_t.items():
            if tot_t > elem_exptime_max[key]:
                elem_exptime_max[key] = tot_t
        for key, tot_n in per_elem_n.items():
            if tot_n > elem_nexp_max[key]:
                elem_nexp_max[key] = tot_n
        for prog_id, tot_t in per_prog_t.items():
            if tot_t > prog_max_t[prog_id]:
                prog_max_t[prog_id] = tot_t

    RECORDS_DIR.mkdir(parents=True, exist_ok=True)
    cell_areas_deg2 = [c[4] / 3600.0 for c in cells]

    summary_path = RECORDS_DIR / "commissioning_l1_summary.csv"
    with summary_path.open("w", newline="", encoding="utf-8") as handle:
        handle.write(
            f"# source_url={SOURCE_URL} queried_utc={meta['queried_utc']} "
            f"cell_arcmin={meta['cell_arcmin']} date_range={tbins[0]}..{tbins[-1]}\n"
        )
        writer = csv.writer(handle)
        survey_cols = [f"overlap_{s['name'].lower().replace(' ', '_')}_deg2" for s in surveys]
        writer.writerow(
            [
                "exposure_type",
                "optical_element",
                "n_cells",
                "area_deg2",
                "n_programs",
                "max_cell_exposures",
                "max_cell_exptime_s",
                *survey_cols,
            ]
        )
        for key in sorted(elem_area_cells):
            exp_type, opt_elem = key
            cids = elem_area_cells[key]
            area_deg2 = sum(cell_areas_deg2[i] for i in cids)
            overlaps = [
                round(
                    sum(cell_areas_deg2[i] for i in elem_survey_cells[(exp_type, opt_elem, s_idx)]),
                    3,
                )
                for s_idx in range(len(surveys))
            ]
            writer.writerow(
                [
                    exp_type,
                    opt_elem,
                    len(cids),
                    round(area_deg2, 3),
                    len(elem_programs[key]),
                    elem_nexp_max[key],
                    round(elem_exptime_max[key], 1),
                    *overlaps,
                ]
            )

    # Also compute overall union footprint & survey overlaps
    total_area_deg2 = sum(cell_areas_deg2)
    total_overlaps = [
        round(
            sum(cell_areas_deg2[i] for i, c in enumerate(cells) if c[6] & (1 << s_idx)),
            3,
        )
        for s_idx in range(len(surveys))
    ]
    print(
        f"Total union L1 area: {total_area_deg2:.3f} deg2 across {len(cells)} cells; "
        f"overlaps={list(zip([s['name'] for s in surveys], total_overlaps, strict=True))}"
    )

    programs_path = RECORDS_DIR / "commissioning_l1_programs.csv"
    with programs_path.open("w", newline="", encoding="utf-8") as handle:
        handle.write(
            f"# source_url={SOURCE_URL} queried_utc={meta['queried_utc']} "
            f"date_range={tbins[0]}..{tbins[-1]}\n"
        )
        writer = csv.writer(handle)
        writer.writerow(
            [
                "program_id",
                "title",
                "exposure_types",
                "optical_elements",
                "n_cells",
                "area_deg2",
                "max_cell_exptime_s",
                "first_date",
                "last_date",
            ]
        )
        for prog_id in sorted(prog_cells):
            cids = prog_cells[prog_id]
            t_indices = sorted(prog_tbins[prog_id])
            title = prog_titles.get(str(prog_id), "").replace("â\x80\x94", "--")
            writer.writerow(
                [
                    prog_id,
                    title,
                    ";".join(sorted(prog_exptypes[prog_id])),
                    ";".join(sorted(prog_elems[prog_id])),
                    len(cids),
                    round(sum(cell_areas_deg2[i] for i in cids), 3),
                    round(prog_max_t[prog_id], 1),
                    tbins[t_indices[0]][:10],
                    tbins[t_indices[-1]][:10],
                ]
            )

    print(f"Wrote {summary_path} and {programs_path}")


if __name__ == "__main__":
    main()
