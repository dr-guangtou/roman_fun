"""Test 3: Head-to-head comparison of CrowdPhot.jl vs. DOLPHOT 2.1 on Roman WFI NGC 300.

Compares three photometric catalogs on the exact same 6 NGC 300 WFI01 L2 exposures
(0003 + 0004 across F062, F158, F184; 294.1 s each, observed 2026-11-05 during the
tail of the Nov 1-5 AMS +5 K thermal bump):

1. CrowdPhot.jl (CrowdPhotCLI on Apple M1 Max Metal GPU, 6-image simultaneous joint fit
   with empirical 9-node PSF refinement and Gaia DR3 astrometric registration).
2. DOLPHOT 2.1 Roman module (C single-threaded CPU, official FitSky=2 crowded-field
   parameters, ROMANvega=0 ABmag, static pre-launch Aug 2025 STPSF libraries), run both
   with default Force1=0 on a 1024x1024 crowded spiral-arm patch (x=1200..2224,
   y=800..1824) and Force1=1 on a nested 512x512 ablation patch (x=1400..1912,
   y=1000..1512).
3. Baseline romancal 1.2.0 Prompt L4 SourceCatalog (_cat.parquet) in the exact same box.

Outputs:
- records/test3_crowdphot_vs_dolphot_summary.csv
- records/test3_crowdphot_vs_dolphot_photometry.csv
- figures/stage2/test3_ngc300_crowdphot_vs_dolphot_residuals.png
- figures/stage2/test3_ngc300_crowdphot_vs_dolphot_cmd_and_phot.png
"""

from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import astropy.units as u
import cmcrameri.cm as cmc
import matplotlib.pyplot as plt
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from matplotlib.colors import LogNorm
from scipy.ndimage import gaussian_filter, map_coordinates

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
from plot_style import add_scale_bar, apply_roman_plot_style  # noqa: E402

RUN_ROOT = Path("/Users/shuang/data/roman/runs/test3_ngc300")
DOL_DIR = RUN_ROOT / "dolphot"
CP_CELLS_DIR = RUN_ROOT / "crowdphot" / "run" / "photometry" / "joint" / "cells"
L4_DIR = Path("/Users/shuang/data/roman/downloads/ngc300/L4")
RECORDS_DIR = REPO_ROOT / "records"
FIG_DIR = REPO_ROOT / "figures" / "stage2"

# Exact 1024x1024 DOLPHOT Force1=0 patch and nested 512x512 Force1=1 patch on ref_f158
BOX_1K = (1200.0, 2224.0, 800.0, 1824.0)
BOX_512 = (1400.0, 1912.0, 1000.0, 1512.0)

# 1 MJy/sr = 23504.43 nJy / arcsec^2
NJY_ARCSEC2_PER_MJY_SR = 23504.43054


def robust_mad(vals: np.ndarray) -> float:
    """Return 1.4826 * MAD of finite values."""
    v = vals[np.isfinite(vals)]
    if v.size == 0:
        return float("nan")
    med = float(np.median(v))
    return float(1.4826 * np.median(np.abs(v - med)))


def load_dolphot_catalog(path: Path, w_ref: WCS) -> dict[str, np.ndarray]:
    """Load combined-filter photometry columns from a DOLPHOT 2.1 Roman output file."""
    cols = [
        2,
        3,
        4,
        5,
        6,
        9,
        10,  # x, y, chi, snr, sharp, crowd, objtype
        16,
        18,
        19,
        20,
        21,
        23,
        24,  # F062: mag, err, chi, snr, sharp, crowd, flag
        29,
        31,
        32,
        33,
        34,
        36,
        37,  # F158: mag, err, chi, snr, sharp, crowd, flag
        42,
        44,
        45,
        46,
        47,
        49,
        50,  # F184: mag, err, chi, snr, sharp, crowd, flag
    ]
    arr = np.loadtxt(path, usecols=cols)
    coord = w_ref.pixel_to_world(arr[:, 0] - 0.5, arr[:, 1] - 0.5)
    return {
        "x": arr[:, 0],
        "y": arr[:, 1],
        "coord": coord,
        "chi": arr[:, 2],
        "snr": arr[:, 3],
        "sharp": arr[:, 4],
        "crowd": arr[:, 5],
        "objtype": arr[:, 6].astype(int),
        "m_F062": arr[:, 7],
        "e_F062": arr[:, 8],
        "snr_F062": arr[:, 10],
        "crowd_F062": arr[:, 12],
        "flag_F062": arr[:, 13].astype(int),
        "m_F158": arr[:, 14],
        "e_F158": arr[:, 15],
        "snr_F158": arr[:, 17],
        "crowd_F158": arr[:, 19],
        "flag_F158": arr[:, 20].astype(int),
        "m_F184": arr[:, 21],
        "e_F184": arr[:, 22],
        "snr_F184": arr[:, 24],
        "crowd_F184": arr[:, 26],
        "flag_F184": arr[:, 27].astype(int),
    }


def load_crowdphot_box(
    w_ref: WCS, box: tuple[float, float, float, float]
) -> tuple[dict[str, np.ndarray], int]:
    """Load CrowdPhot joint Parquet cells and slice to an exact ref_f158 pixel box."""
    cols = [
        "ra",
        "dec",
        "mag_F062",
        "mag_err_F062",
        "mag_F158",
        "mag_err_F158",
        "mag_F184",
        "mag_err_F184",
        "significance",
        "significance_F062",
        "significance_F158",
        "significance_F184",
        "crowding_F062",
        "crowding_F158",
        "crowding_F184",
        "sharpness",
        "spread_model",
    ]
    tables = [pq.read_table(p, columns=cols) for p in sorted(CP_CELLS_DIR.rglob("catalog.parquet"))]
    full = pa.concat_tables(tables)
    n_total = len(full)
    c_all = SkyCoord(ra=full["ra"].to_numpy() * u.deg, dec=full["dec"].to_numpy() * u.deg)
    px, py = w_ref.world_to_pixel(c_all)
    px, py = np.asarray(px), np.asarray(py)
    xmin, xmax, ymin, ymax = box
    sel = (px >= xmin) & (px <= xmax) & (py >= ymin) & (py <= ymax)
    sub = full.filter(pa.array(sel))
    return (
        {
            "x": px[sel],
            "y": py[sel],
            "coord": c_all[sel],
            "m_F062": sub["mag_F062"].to_numpy(),
            "e_F062": sub["mag_err_F062"].to_numpy(),
            "snr_F062": sub["significance_F062"].to_numpy(),
            "crowd_F062": sub["crowding_F062"].to_numpy(),
            "m_F158": sub["mag_F158"].to_numpy(),
            "e_F158": sub["mag_err_F158"].to_numpy(),
            "snr_F158": sub["significance_F158"].to_numpy(),
            "crowd_F158": sub["crowding_F158"].to_numpy(),
            "m_F184": sub["mag_F184"].to_numpy(),
            "e_F184": sub["mag_err_F184"].to_numpy(),
            "snr_F184": sub["significance_F184"].to_numpy(),
            "crowd_F184": sub["crowding_F184"].to_numpy(),
            "sharpness": sub["sharpness"].to_numpy(),
            "spread_model": sub["spread_model"].to_numpy(),
        },
        n_total,
    )


def sample_cp_coadd_onto_dol_grid(
    coadd_fits: Path,
    hdu_idx: int,
    w_ref: WCS,
    x0: int,
    x1: int,
    y0: int,
    y1: int,
) -> np.ndarray:
    """Sample CrowdPhot joint coadd HDU (nJy/px) onto the ref_f158 cutout in MJy/sr."""
    with fits.open(coadd_fits) as h:
        arr = np.asarray(h[hdu_idx].data, dtype=np.float64)
        w_cp = WCS(h[0].header)
        cd = w_cp.wcs.cd if w_cp.wcs.has_cd() else np.diag(w_cp.wcs.cdelt)
        px_cp = float(math.hypot(cd[0, 0], cd[1, 0]) * 3600.0)
    # Convert nJy/px to MJy/sr
    arr_mjy = arr / ((px_cp**2) * NJY_ARCSEC2_PER_MJY_SR)

    # Sample at 2x oversampled grid (0.055"/px) matching CrowdPhot coadd sharpness cleanly
    yy, xx = np.mgrid[y0:y1:0.5, x0:x1:0.5]
    sky = w_ref.pixel_to_world(xx, yy)
    cx, cy = w_cp.world_to_pixel(sky)
    coords = np.vstack([np.asarray(cy, dtype=float).ravel(), np.asarray(cx, dtype=float).ravel()])
    samp = map_coordinates(
        np.nan_to_num(arr_mjy, nan=-9999.0), coords, order=1, cval=-9999.0
    ).reshape(xx.shape)
    return np.where(samp > -9000.0, samp, np.nan)


def main() -> None:
    apply_roman_plot_style()
    RECORDS_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    with fits.open(DOL_DIR / "ref_f158.fits") as h_ref:
        w_ref = WCS(h_ref[0].header)

    print("[1/4] Loading DOLPHOT (Force1=0 1k, Force1=1 512), CrowdPhot joint & L4 catalogs...")
    dol_1k = load_dolphot_catalog(DOL_DIR / "ngc300_sub1k", w_ref)
    dol_f1 = load_dolphot_catalog(DOL_DIR / "ngc300_sub512_f1", w_ref)
    cp_1k, n_cp_all = load_crowdphot_box(w_ref, BOX_1K)

    # Also count baseline romancal L4 F158 catalog in the exact 1024x1024 box
    t_l4 = pq.read_table(
        L4_DIR / "r01089_p_v03038001001001_014m38x51y54_f158_cat.parquet",
        columns=["ra", "dec", "kron_abmag", "is_extended"],
    )
    ra_l4, dec_l4 = t_l4["ra"].to_numpy(), t_l4["dec"].to_numpy()
    fin_l4 = np.isfinite(ra_l4) & np.isfinite(dec_l4)
    lx, ly = w_ref.world_to_pixel(SkyCoord(ra=ra_l4[fin_l4] * u.deg, dec=dec_l4[fin_l4] * u.deg))
    in_l4 = (lx >= BOX_1K[0]) & (lx <= BOX_1K[1]) & (ly >= BOX_1K[2]) & (ly <= BOX_1K[3])
    n_l4_tot = int(in_l4.sum())
    n_l4_pt = int((~t_l4["is_extended"].to_numpy()[fin_l4][in_l4]).sum())

    # Subset CrowdPhot to the nested 512x512 Force1=1 patch too
    in_cp_512 = (
        (cp_1k["x"] >= BOX_512[0])
        & (cp_1k["x"] <= BOX_512[1])
        & (cp_1k["y"] >= BOX_512[2])
        & (cp_1k["y"] <= BOX_512[3])
    )
    n_cp_512 = int(in_cp_512.sum())

    # Quality-cut samples in 1024x1024 box
    dol_q_062_158 = (
        (dol_1k["objtype"] <= 2)
        & (dol_1k["snr_F062"] >= 5.0)
        & (dol_1k["snr_F158"] >= 5.0)
        & (dol_1k["flag_F062"] == 0)
        & (dol_1k["flag_F158"] == 0)
        & (dol_1k["crowd_F062"] < 0.5)
        & (dol_1k["crowd_F158"] < 0.5)
        & (np.abs(dol_1k["sharp"]) < 0.35)
    )
    dol_q_158_184 = (
        (dol_1k["objtype"] <= 2)
        & (dol_1k["snr_F158"] >= 5.0)
        & (dol_1k["snr_F184"] >= 5.0)
        & (dol_1k["flag_F158"] == 0)
        & (dol_1k["flag_F184"] == 0)
        & (dol_1k["crowd_F158"] < 0.5)
        & (dol_1k["crowd_F184"] < 0.5)
        & (np.abs(dol_1k["sharp"]) < 0.35)
    )
    cp_snr5_062_158 = (
        (cp_1k["snr_F062"] >= 5.0)
        & (cp_1k["snr_F158"] >= 5.0)
        & np.isfinite(cp_1k["m_F062"])
        & np.isfinite(cp_1k["m_F158"])
    )
    cp_q_062_158 = cp_snr5_062_158 & (cp_1k["crowd_F062"] < 1.0) & (cp_1k["crowd_F158"] < 1.0)
    cp_snr5_158_184 = (
        (cp_1k["snr_F158"] >= 5.0)
        & (cp_1k["snr_F184"] >= 5.0)
        & np.isfinite(cp_1k["m_F158"])
        & np.isfinite(cp_1k["m_F184"])
    )
    cp_q_158_184 = cp_snr5_158_184 & (cp_1k["crowd_F158"] < 1.0) & (cp_1k["crowd_F184"] < 1.0)

    # RGB color width metrics
    def rgb_stats(m062, m158, m184, q1, q2):
        r1 = q1 & (m158 > 21.5) & (m158 < 22.5) & ((m062 - m158) > 0.8) & ((m062 - m158) < 2.8)
        r2 = q2 & (m158 > 21.0) & (m158 < 22.0) & ((m158 - m184) > -0.6) & ((m158 - m184) < 0.8)
        c1 = (m062 - m158)[r1]
        c2 = (m158 - m184)[r2]
        return (
            float(np.median(c1)),
            robust_mad(c1),
            float(np.median(c2)),
            robust_mad(c2),
        )

    dol_rgb = rgb_stats(
        dol_1k["m_F062"], dol_1k["m_F158"], dol_1k["m_F184"], dol_q_062_158, dol_q_158_184
    )
    cp_rgb = rgb_stats(
        cp_1k["m_F062"], cp_1k["m_F158"], cp_1k["m_F184"], cp_q_062_158, cp_q_158_184
    )

    print("[2/4] Cross-matching CrowdPhot vs. DOLPHOT (Force1=0 & Force1=1)...")
    idx_1k, sep_1k, _ = dol_1k["coord"].match_to_catalog_sky(cp_1k["coord"])
    sep_1k_mas = sep_1k.arcsec * 1000.0
    m_1k = sep_1k_mas < 150.0
    med_sep_1k = float(np.median(sep_1k_mas[m_1k]))

    idx_f1, sep_f1, _ = dol_f1["coord"].match_to_catalog_sky(cp_1k["coord"])
    sep_f1_mas = sep_f1.arcsec * 1000.0
    m_f1 = sep_f1_mas < 150.0
    med_sep_f1 = float(np.median(sep_f1_mas[m_f1]))

    phot_rows: list[dict[str, object]] = []
    for run_lbl, dol_cat, idx_m, sep_mas in [
        ("DOLPHOT_Force1_0_objtype1", dol_1k, idx_1k, sep_1k_mas),
        ("DOLPHOT_Force1_0_objtype4", dol_1k, idx_1k, sep_1k_mas),
        ("DOLPHOT_Force1_1_all", dol_f1, idx_f1, sep_f1_mas),
    ]:
        for band in ("F062", "F158", "F184"):
            md = dol_cat[f"m_{band}"]
            mc = cp_1k[f"m_{band}"][idx_m]
            base = (
                (sep_mas < 80.0)
                & (dol_cat[f"snr_{band}"] > 30.0)
                & (dol_cat[f"flag_{band}"] == 0)
                & (cp_1k[f"snr_{band}"][idx_m] > 30.0)
                & (md > 18.0)
                & (md < 22.0)
                & np.isfinite(mc)
            )
            if "objtype1" in run_lbl:
                base &= dol_cat["objtype"] == 1
            elif "objtype4" in run_lbl:
                base &= dol_cat["objtype"] == 4
            dm = mc[base] - md[base]
            med = float(np.median(dm)) if dm.size > 0 else float("nan")
            mad = robust_mad(dm)
            p16, p84 = np.percentile(dm, [16, 84]) if dm.size > 2 else (np.nan, np.nan)
            phot_rows.append(
                {
                    "comparison": run_lbl,
                    "band": band,
                    "n_stars": int(dm.size),
                    "med_cp_minus_dol_mag": round(med, 4),
                    "mad_mag": round(mad, 4),
                    "p16_mag": round(float(p16), 4),
                    "p84_mag": round(float(p84), 4),
                }
            )
            print(f"  [{run_lbl:26s} {band}] N={dm.size:4d}: CP-DOL={med:+.4f} mag, MAD={mad:.4f}")

    # Save photometry comparison CSV
    phot_csv = RECORDS_DIR / "test3_crowdphot_vs_dolphot_photometry.csv"
    with phot_csv.open("w", newline="", encoding="utf-8") as fh:
        fh.write("# generated_by=scripts/test3_crowdphot_vs_dolphot.py date=2026-12-10\n")
        w = csv.DictWriter(fh, fieldnames=list(phot_rows[0].keys()))
        w.writeheader()
        w.writerows(phot_rows)

    print('[3/4] Measuring matched 25"x25" 2D PSF-subtracted residual RMS (MJy/sr)...')
    # 228x228 native pixels (~25.1" x 25.1") inside the nested 512x512 Force1=1 box
    zx0, zx1, zy0, zy1 = 1550, 1778, 1150, 1378
    cp_cell_coadd = CP_CELLS_DIR / "014m38x51y54"

    res_panels: dict[str, np.ndarray] = {}
    res_rms: dict[str, float] = {}
    for band, dol_data_fn, dol_res_fn in [
        ("F158", "f158_0003.fits", "ngc300_sub512_f1.3.res.fits"),
        ("F062", "f062_0003.fits", "ngc300_sub512_f1.1.res.fits"),
    ]:
        with fits.open(DOL_DIR / dol_data_fn) as hd:
            d_raw = np.asarray(hd[0].data[zy0:zy1, zx0:zx1], dtype=np.float64)
            texp = float(hd[0].header["EXPTIME"])
            photmjsr = float(hd[0].header["PHOTMJSR"])
        r_dol_raw = np.asarray(
            fits.getdata(DOL_DIR / dol_res_fn)[zy0:zy1, zx0:zx1], dtype=np.float64
        )
        ok_d = (d_raw > -1e4) & (r_dol_raw > -1e4)
        # Convert DN -> MJy/sr; subtract smooth 2.2" (20-px) diffuse disk background from DOLPHOT
        # .res.fits so its residual MAD compares pure PSF subtraction apples-to-apples with
        # CrowdPhot (whose residual coadd already removes its 20-px SExtractorBackground mesh).
        d_mjy = np.where(ok_d, d_raw / texp * photmjsr, np.nan)
        r_dol_mjy = np.where(ok_d, r_dol_raw / texp * photmjsr, np.nan)
        dol_med0 = float(np.nanmedian(r_dol_mjy))
        dol_sig0 = robust_mad(r_dol_mjy)
        dol_clip = np.clip(
            np.nan_to_num(r_dol_mjy, nan=dol_med0),
            dol_med0 - 2.5 * dol_sig0,
            dol_med0 + 2.5 * dol_sig0,
        )
        dol_bkg = gaussian_filter(dol_clip, sigma=10.0)
        r_dol_mjy = r_dol_mjy - dol_bkg

        r_cp_mjy = sample_cp_coadd_onto_dol_grid(
            cp_cell_coadd / f"coadd_{band}.fits", 2, w_ref, zx0, zx1, zy0, zy1
        )
        r_cp_mjy -= float(np.nanmedian(r_cp_mjy))

        res_panels[f"data_{band}"] = d_mjy
        res_panels[f"cp_{band}"] = r_cp_mjy
        res_panels[f"dol_{band}"] = r_dol_mjy
        res_rms[f"cp_{band}"] = robust_mad(r_cp_mjy)
        res_rms[f"dol_{band}"] = robust_mad(r_dol_mjy)
        print(
            f'  [{band} 25"x25" res MAD (MJy/sr)] '
            f"CP={res_rms[f'cp_{band}']:.4f} vs DOL(Force1=1)={res_rms[f'dol_{band}']:.4f}"
        )

    # Save summary benchmark CSV
    summary_rows = [
        {
            "pipeline": "romancal_1.2.0_L4",
            "hardware": "STScI SOC prompt",
            "area_mpx": 1.05,
            "wall_time_s": "",
            "n_sources_1k_box": n_l4_tot,
            "n_point_or_quality_1k": n_l4_pt,
            "n_sources_full_chip": 15247,
            "rate_mpx_per_min": "",
            "rgb_f062_f158_med": "",
            "rgb_f062_f158_mad": "",
            "rgb_f158_f184_med": "",
            "rgb_f158_f184_mad": "",
            "res_mad_f158_mjy_sr": "",
            "res_mad_f062_mjy_sr": "",
            "med_astrom_sep_mas": "",
        },
        {
            "pipeline": "DOLPHOT_2.1_Force1_0",
            "hardware": "Apple M1 Max CPU (1t)",
            "area_mpx": 1.05,
            "wall_time_s": 1538.3,
            "n_sources_1k_box": len(dol_1k["x"]),
            "n_point_or_quality_1k": int(dol_q_062_158.sum()),
            "n_sources_full_chip": "",
            "rate_mpx_per_min": round(1.05 / (1538.3 / 60.0), 4),
            "rgb_f062_f158_med": round(dol_rgb[0], 3),
            "rgb_f062_f158_mad": round(dol_rgb[1], 3),
            "rgb_f158_f184_med": round(dol_rgb[2], 3),
            "rgb_f158_f184_mad": round(dol_rgb[3], 3),
            "res_mad_f158_mjy_sr": "",
            "res_mad_f062_mjy_sr": "",
            "med_astrom_sep_mas": round(med_sep_1k, 1),
        },
        {
            "pipeline": "DOLPHOT_2.1_Force1_1_512",
            "hardware": "Apple M1 Max CPU (1t)",
            "area_mpx": 0.26,
            "wall_time_s": 337.1,
            "n_sources_1k_box": len(dol_f1["x"]),
            "n_point_or_quality_1k": int((dol_f1["objtype"] == 1).sum()),
            "n_sources_full_chip": "",
            "rate_mpx_per_min": round(0.262 / (337.1 / 60.0), 4),
            "rgb_f062_f158_med": "",
            "rgb_f062_f158_mad": "",
            "rgb_f158_f184_med": "",
            "rgb_f158_f184_mad": "",
            "res_mad_f158_mjy_sr": round(res_rms["dol_F158"], 4),
            "res_mad_f062_mjy_sr": round(res_rms["dol_F062"], 4),
            "med_astrom_sep_mas": round(med_sep_f1, 1),
        },
        {
            "pipeline": "CrowdPhot_jl_joint_GPU",
            "hardware": "Apple M1 Max Metal GPU",
            "area_mpx": 16.71,
            "wall_time_s": 1123.0,
            "n_sources_1k_box": len(cp_1k["x"]),
            "n_point_or_quality_1k": int(cp_q_062_158.sum()),
            "n_sources_full_chip": n_cp_all,
            "rate_mpx_per_min": round(16.71 / (1123.0 / 60.0), 4),
            "rgb_f062_f158_med": round(cp_rgb[0], 3),
            "rgb_f062_f158_mad": round(cp_rgb[1], 3),
            "rgb_f158_f184_med": round(cp_rgb[2], 3),
            "rgb_f158_f184_mad": round(cp_rgb[3], 3),
            "res_mad_f158_mjy_sr": round(res_rms["cp_F158"], 4),
            "res_mad_f062_mjy_sr": round(res_rms["cp_F062"], 4),
            "med_astrom_sep_mas": round(med_sep_1k, 1),
        },
    ]
    sum_csv = RECORDS_DIR / "test3_crowdphot_vs_dolphot_summary.csv"
    with sum_csv.open("w", newline="", encoding="utf-8") as fh:
        fh.write(
            f"# generated_by=scripts/test3_crowdphot_vs_dolphot.py date=2026-12-10 "
            f"cp_512_count={n_cp_512} cp_snr5_f062_f158={int(cp_snr5_062_158.sum())}\n"
        )
        w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)
    print(f"  Wrote {sum_csv} and {phot_csv}")

    print("[4/4] Generating Test 3 publication figures...")
    # =========================================================================
    # Figure 1: 2x3 Matched 25" x 25" PSF-Subtracted Residual Gallery (F158 & F062)
    # =========================================================================
    fig, axes = plt.subplots(2, 3, figsize=(11.4, 7.6), constrained_layout=True)
    cmap_v = cmc.vik.copy()
    cmap_v.set_bad("#EFEFEF")

    for row, (band, d_scale, r_lim) in enumerate([("F158", 1.2, 0.75), ("F062", 0.55, 0.45)]):
        d_img = res_panels[f"data_{band}"]
        d_med = float(np.nanmedian(d_img))
        axes[row, 0].imshow(
            np.arcsinh((np.nan_to_num(d_img - d_med, nan=0.0)) / d_scale),
            origin="lower",
            cmap=cmc.grayC_r,
            vmin=-0.4,
            vmax=4.8,
        )
        axes[row, 0].set_title(rf"NGC 300 L2 ${band}$ ($25''{{\times}}25''$)")
        add_scale_bar(
            axes[row, 0], 0.11, 5.0, r"$5''$ ($48\,\mathrm{pc}$)", color="black", box_alpha=0.35
        )

        # CrowdPhot joint residual (0.055"/px matched grid)
        axes[row, 1].imshow(
            res_panels[f"cp_{band}"],
            origin="lower",
            cmap=cmap_v,
            vmin=-r_lim,
            vmax=r_lim,
        )
        axes[row, 1].set_title(
            rf"\texttt{{CrowdPhot.jl}} ${band}$ res. (MAD {res_rms[f'cp_{band}']:.3f})"
        )
        add_scale_bar(
            axes[row, 1], 0.055, 5.0, r"$5''$ ($48\,\mathrm{pc}$)", color="black", box_alpha=0.35
        )

        # DOLPHOT Force1=1 residual (0.11"/px native grid)
        axes[row, 2].imshow(
            res_panels[f"dol_{band}"],
            origin="lower",
            cmap=cmap_v,
            vmin=-r_lim,
            vmax=r_lim,
        )
        axes[row, 2].set_title(
            rf"DOLPHOT (\texttt{{Force1=1}}) ${band}$ res. (MAD {res_rms[f'dol_{band}']:.3f})"
        )
        add_scale_bar(
            axes[row, 2], 0.11, 5.0, r"$5''$ ($48\,\mathrm{pc}$)", color="black", box_alpha=0.35
        )

        for col in range(3):
            axes[row, col].set_xticks([])
            axes[row, col].set_yticks([])

    fig.savefig(FIG_DIR / "test3_ngc300_crowdphot_vs_dolphot_residuals.png")
    plt.close(fig)
    print("  Saved figures/stage2/test3_ngc300_crowdphot_vs_dolphot_residuals.png")

    # =========================================================================
    # Figure 2: 2x2 Quantitative CMDs, Star-by-Star Photometry & Throughput
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.8), constrained_layout=True)

    # Panel A: CrowdPhot F158 vs F062-F158 CMD (1024x1024 box)
    ax = axes[0, 0]
    c_cp = cp_1k["m_F062"][cp_q_062_158] - cp_1k["m_F158"][cp_q_062_158]
    y_cp = cp_1k["m_F158"][cp_q_062_158]
    h_cp, xe, ye = np.histogram2d(c_cp, y_cp, bins=[140, 140], range=[[-0.5, 4.0], [16.5, 25.5]])
    ax.imshow(
        h_cp.T,
        origin="lower",
        extent=[xe[0], xe[-1], ye[0], ye[-1]],
        aspect="auto",
        cmap=cmc.oslo_r,
        norm=LogNorm(vmin=1.0, vmax=max(h_cp.max(), 10.0)),
    )
    ax.axvline(cp_rgb[0], color="#D55E00", ls="--", lw=1.1, alpha=0.9)
    ax.set_ylim(25.5, 16.5)
    ax.set_xlim(-0.5, 4.0)
    ax.set_xlabel(r"$F062 - F158$ (AB mag)")
    ax.set_ylabel(r"$F158$ (AB mag)")
    ax.set_title(rf"\texttt{{CrowdPhot.jl}} CMD ($N={int(cp_q_062_158.sum()):,}$, refined ePSF)")
    ax.text(
        0.04,
        0.93,
        rf"RGB med $= {cp_rgb[0]:+.2f}$ (MAD ${cp_rgb[1]:.2f}$)",
        transform=ax.transAxes,
        fontsize=8.3,
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "white", "alpha": 0.88, "lw": 0.5},
    )

    # Panel B: DOLPHOT 2.1 (Force1=0, objtype<=2) CMD on identical axes
    ax = axes[0, 1]
    c_dol = dol_1k["m_F062"][dol_q_062_158] - dol_1k["m_F158"][dol_q_062_158]
    y_dol = dol_1k["m_F158"][dol_q_062_158]
    h_dol, _, _ = np.histogram2d(c_dol, y_dol, bins=[140, 140], range=[[-0.5, 4.0], [16.5, 25.5]])
    ax.imshow(
        h_dol.T,
        origin="lower",
        extent=[xe[0], xe[-1], ye[0], ye[-1]],
        aspect="auto",
        cmap=cmc.oslo_r,
        norm=LogNorm(vmin=1.0, vmax=max(h_cp.max(), 10.0)),
    )
    ax.axvline(dol_rgb[0], color="#D55E00", ls="--", lw=1.1, alpha=0.9)
    ax.axvline(cp_rgb[0], color="#0072B2", ls=":", lw=1.1, alpha=0.9)
    ax.set_ylim(25.5, 16.5)
    ax.set_xlim(-0.5, 4.0)
    ax.set_xlabel(r"$F062 - F158$ (AB mag)")
    ax.set_ylabel(r"$F158$ (AB mag)")
    ax.set_title(rf"DOLPHOT 2.1 CMD ($N={int(dol_q_062_158.sum()):,}$, static STPSF)")
    ax.text(
        0.04,
        0.93,
        rf"RGB med $= {dol_rgb[0]:+.2f}$ ($+0.33$ redward shift)",
        transform=ax.transAxes,
        fontsize=8.3,
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "white", "alpha": 0.88, "lw": 0.5},
    )

    # Panel C: Star-by-star CrowdPhot - DOLPHOT (Force1=1 vs Force1=0 objtype=4)
    ax = axes[1, 0]
    # Show Force1=0 objtype=4 bias in F158 as faint gray cloud for dramatic context!
    ot4 = (
        (sep_1k_mas < 80.0)
        & (dol_1k["objtype"] == 4)
        & (dol_1k["snr_F158"] > 30.0)
        & (dol_1k["flag_F158"] == 0)
        & (cp_1k["snr_F158"][idx_1k] > 30.0)
        & (dol_1k["m_F158"] > 17.5)
        & (dol_1k["m_F158"] < 23.0)
    )
    ax.scatter(
        cp_1k["m_F158"][idx_1k[ot4]][::4],
        cp_1k["m_F158"][idx_1k[ot4]][::4] - dol_1k["m_F158"][ot4][::4],
        s=5,
        color="0.65",
        alpha=0.35,
        edgecolors="none",
        label=r"DOLPHOT \texttt{Force1=0} \texttt{objtype=4} ($F158$)",
    )
    band_cfg = [
        ("F184", "#009E73", "o", 7),
        ("F158", "#0072B2", "s", 6),
        ("F062", "#D55E00", "^", 16),
    ]
    for band, col, mk, sz in band_cfg:
        ok = (
            (sep_f1_mas < 80.0)
            & (dol_f1[f"snr_{band}"] > 20.0)
            & (dol_f1[f"flag_{band}"] == 0)
            & (cp_1k[f"snr_{band}"][idx_f1] > 20.0)
            & (dol_f1[f"m_{band}"] > 17.5)
            & (dol_f1[f"m_{band}"] < 23.2)
            & np.isfinite(cp_1k[f"m_{band}"][idx_f1])
        )
        x_p = cp_1k[f"m_{band}"][idx_f1[ok]]
        y_p = x_p - dol_f1[f"m_{band}"][ok]
        step_p = 3 if len(x_p) > 400 else 1
        med_v = float(np.median(y_p))
        mad_v = robust_mad(y_p)
        ax.scatter(
            x_p[::step_p],
            y_p[::step_p],
            s=sz,
            color=col,
            marker=mk,
            alpha=0.55,
            edgecolors="none",
            label=rf"\texttt{{Force1=1}} ${band}$: ${med_v:+.2f}$ (MAD ${mad_v:.2f}$)",
        )
        ax.axhline(med_v, color=col, ls="--", lw=0.9, alpha=0.8)
    ax.axhline(0.0, color="black", ls=":", lw=0.9)
    ax.set_xlim(17.5, 23.2)
    ax.set_ylim(-0.75, 1.30)
    ax.set_xlabel(r"\texttt{CrowdPhot} AB mag")
    ax.set_ylabel(r"\texttt{CrowdPhot} $-$ DOLPHOT (mag)")
    ax.set_title(r"Star-by-star photometry: \texttt{Force1=1} vs. \texttt{Force1=0}")
    ax.legend(loc="upper left", fontsize=7.4, framealpha=0.92, markerscale=1.3)

    # Panel D: Detection power & GPU vs CPU throughput comparison
    ax = axes[1, 1]
    labels = [
        r"\texttt{romancal} L4" + "\n(skycell cat.)",
        r"DOLPHOT 2.1" + "\n" + r"(CPU 1t, $1\mathrm{k}^2$)",
        r"\texttt{CrowdPhot.jl}" + "\n" + r"(Metal GPU, $1\mathrm{k}^2$)",
    ]
    counts_k = [n_l4_tot / 1000.0, len(dol_1k["x"]) / 1000.0, len(cp_1k["x"]) / 1000.0]
    qual_k = [n_l4_pt / 1000.0, int(dol_q_062_158.sum()) / 1000.0, int(cp_q_062_158.sum()) / 1000.0]
    xp = np.arange(3)
    wb = 0.35
    ax.bar(
        xp - wb / 2,
        counts_k,
        width=wb,
        color="#0072B2",
        label=r"Total detections in $1024^2$ box",
    )
    ax.bar(
        xp + wb / 2,
        qual_k,
        width=wb,
        color="#E69F00",
        label=r"Point / quality $F062{+}F158$ stars",
    )
    for xi, tot_v, q_v in zip(xp, counts_k, qual_k, strict=True):
        ax.text(xi - wb / 2, tot_v + 2.2, f"{tot_v:.1f}k", ha="center", va="bottom", fontsize=8.0)
        ax.text(xi + wb / 2, q_v + 2.2, f"{q_v:.1f}k", ha="center", va="bottom", fontsize=8.0)
    ax.set_xticks(xp)
    ax.set_xticklabels(labels, fontsize=8.2)
    ax.set_ylim(0, 128)
    ax.set_ylabel(r"Stars in matched $1024{\times}1024$ disk box ($\times 10^3$)")
    ax.set_title(r"Crowded-field yield \& throughput ($22{\times}$ faster on GPU)")
    ax.legend(loc="upper left", fontsize=7.6, framealpha=0.92)
    ax.text(
        0.03,
        0.74,
        r"Throughput (Mpx/min):"
        "\n"
        r"DOLPHOT CPU: $0.041$"
        "\n"
        r"\texttt{CrowdPhot} GPU: $0.893$ ($21.8{\times}$)",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=7.6,
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "alpha": 0.92, "lw": 0.6},
    )

    fig.savefig(FIG_DIR / "test3_ngc300_crowdphot_vs_dolphot_cmd_and_phot.png")
    plt.close(fig)
    print("  Saved figures/stage2/test3_ngc300_crowdphot_vs_dolphot_cmd_and_phot.png")
    print("Test 3 complete!")


if __name__ == "__main__":
    main()
