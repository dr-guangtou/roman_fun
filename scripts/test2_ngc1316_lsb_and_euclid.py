"""Test 2: Wide-field (>16') NGC 1316 LSB sky-anchoring, L2 multi-SCA audit & Euclid DR1 check.

Evaluates commissioning Roman WFI LSB performance down to mu ~ 27-29 mag/arcsec^2:
1. Stitches a 4x4 grid of adjacent 052m38 Roman L3 F158 skycells (x62..x65, y59..y62;
   17.7' x 17.7', exact 4800-px stride, block-averaged 10x10 to 0.5498"/px), measuring
   skycell-to-skycell seam steps and running isoster 1.7.0 out to R ~ 8'.
2. Audits 5 simultaneous unresampled L2 SCAs from exposure 0017 (WFI02, WFI03, WFI06,
   WFI11, WFI04) plus outer-field WFI18 converted to MJy/sr (NO SkyMatch!) to quantify
   L3 SkyMatch halo offset and SCA-to-SCA single-zone L-flat background scatter.
3. Stitches Euclid DR1 WIDE MER tiles (102032639, 102033215, 102033216; NIR_H & VIS,
   both BGSUB and BGSUB + BGMOD) onto a matched 16' x 16' NGC 1316 grid to compare
   wide-field surface-brightness profiles, giant tidal loops, and 10" x 10" 3-sigma
   empirical LSB surface-brightness limits head-to-head.

Outputs:
- ``records/test2_ngc1316_lsb_sky_audit.csv``
- ``records/test2_ngc1316_wide_profiles.csv``
- ``figures/stage2/test2_ngc1316_wide_lsb_roman_vs_euclid.png``
- ``figures/stage2/test2_ngc1316_lsb_profiles_and_sky_audit.png``

Usage:
    uv run --locked python scripts/test2_ngc1316_lsb_and_euclid.py
"""

import csv
import math
import time
import warnings
from pathlib import Path

import astropy.units as u
import cmcrameri.cm as cmc
import isoster
import matplotlib.pyplot as plt
import numpy as np
import roman_datamodels as rdm
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.wcs import WCS
from isoster.config import IsosterConfig
from photutils.segmentation import detect_sources
from plot_style import add_scale_bar, apply_roman_plot_style
from scipy.ndimage import binary_dilation, gaussian_filter, map_coordinates

REPO_ROOT = Path(__file__).resolve().parents[1]
DL_ROOT = Path("/Users/shuang/data/roman/downloads/ngc1316")
EUCLID_DIR = DL_ROOT / "euclid_dr1"
RECORDS_DIR = REPO_ROOT / "records"
FIG_DIR = REPO_ROOT / "figures" / "stage2"

NGC1316_RA = 50.6738
NGC1316_DEC = -37.2082
MJY_SR_TO_JY_ARCSEC2 = 1e6 * (math.pi / (180.0 * 3600.0)) ** 2

BIN_ROMAN = 10  # 0.05498"/px * 10 = 0.5498"/px (~1920x1920 for 17.6'x17.6')
EUCLID_TILES = [102032639, 102033215, 102033216]
EUCLID_ZP = {"NIR_H": 30.00, "VIS": 24.50}


def mjy_sr_to_mu_ab(intensity_mjy_sr: np.ndarray) -> np.ndarray:
    """Convert surface brightness in MJy/sr to AB mag/arcsec^2."""
    arr = np.asarray(intensity_mjy_sr, dtype=np.float64)
    f_jy = arr * MJY_SR_TO_JY_ARCSEC2
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(f_jy > 0.0, -2.5 * np.log10(f_jy / 3631.0), np.nan)


def euclid_val_to_mjy_sr(val: np.ndarray, zp_ab: float, px_arcsec: float = 0.1) -> np.ndarray:
    """Convert Euclid MER pixel flux (ADU/s or scaled flux at 0.1\"/px) to MJy/sr."""
    # m_AB(1 px) = zp_ab - 2.5*log10(val) => F_Jy(1 px) = 3631 * val * 10^(-0.4 * zp_ab)
    # I [MJy/sr] = F_Jy / (px_arcsec^2 * MJY_SR_TO_JY_ARCSEC2)
    scale = 3631.0 * (10.0 ** (-0.4 * zp_ab)) / ((px_arcsec**2) * MJY_SR_TO_JY_ARCSEC2)
    return np.asarray(val, dtype=np.float64) * scale


def build_roman_4x4_wide_mosaic() -> dict[str, object]:
    """Stream 16 adjacent 052m38 F158 skycells into a 0.5498\"/px wide mosaic & measure seams."""
    tmpl = "r01060_p_v01001001003001_052m38x{x}y{y}_f158_coadd.asdf"
    c0 = SkyCoord(ra=NGC1316_RA * u.deg, dec=NGC1316_DEC * u.deg, frame="icrs")

    # Reference skycell x64y60 defines exact tangent-plane coordinates
    ref_p = DL_ROOT / "L3" / tmpl.format(x=64, y=60)
    with rdm.open(ref_p) as dm_ref:
        ref_wcs = dm_ref.meta.wcs
        ref_wcs.bounding_box = None
        px_native = float(dm_ref.meta.wcsinfo.pixel_scale) * 3600.0
        cx_ref, cy_ref = ref_wcs.world_to_pixel(c0)
        cx_ref, cy_ref = float(cx_ref), float(cy_ref)

    # 16' x 16' centered grid in binned pixels (1760 x 1760 at 0.5498"/px = 16.13' x 16.13')
    # Centered on NGC 1316, fits cleanly inside the 4x4 skycell span (~17.8' x 17.8')!
    b_size = 1760
    full_span = b_size * BIN_ROMAN
    x0_ref = int(round(cx_ref)) - full_span // 2
    y0_ref = int(round(cy_ref)) - full_span // 2
    # Snap origin to multiple of BIN_ROMAN for exact block alignment
    x0_ref = (x0_ref // BIN_ROMAN) * BIN_ROMAN
    y0_ref = (y0_ref // BIN_ROMAN) * BIN_ROMAN

    num = np.zeros((b_size, b_size), dtype=np.float64)
    den = np.zeros((b_size, b_size), dtype=np.float64)
    # Keep per-skycell binned footprints to measure overlap seam offsets cleanly
    tile_maps: dict[tuple[int, int], tuple[np.ndarray, np.ndarray]] = {}

    for ix in (62, 63, 64, 65):
        for iy in (59, 60, 61, 62):
            p = DL_ROOT / "L3" / tmpl.format(x=ix, y=iy)
            with rdm.open(p) as dm:
                dm.meta.wcs.bounding_box = None
                sky00 = dm.meta.wcs.pixel_to_world(0.0, 0.0)
                ox_f, oy_f = ref_wcs.world_to_pixel(sky00)
                ox, oy = int(round(float(ox_f))), int(round(float(oy_f)))
                data = np.asarray(dm.data, dtype=np.float32)
                weight = np.asarray(dm.weight, dtype=np.float32)

            ny, nx = data.shape
            # Block-average 10x10 inside the skycell (5000x5000 -> 500x500)
            bn = BIN_ROMAN
            d_blk = data.reshape(ny // bn, bn, nx // bn, bn)
            w_blk = weight.reshape(ny // bn, bn, nx // bn, bn)
            good = np.isfinite(d_blk) & np.isfinite(w_blk) & (w_blk > 0)
            w_use = np.where(good, w_blk, 0.0)
            w_sum = np.sum(w_use, axis=(1, 3), dtype=np.float64)
            d_sum = np.sum(np.where(good, d_blk * w_use, 0.0), axis=(1, 3), dtype=np.float64)

            bx0_src = (ox - x0_ref) // bn
            by0_src = (oy - y0_ref) // bn
            bny, bnx = w_sum.shape
            dst_x0 = max(0, bx0_src)
            dst_x1 = min(b_size, bx0_src + bnx)
            dst_y0 = max(0, by0_src)
            dst_y1 = min(b_size, by0_src + bny)
            if dst_x1 <= dst_x0 or dst_y1 <= dst_y0:
                continue
            sx0, sx1 = dst_x0 - bx0_src, dst_x1 - bx0_src
            sy0, sy1 = dst_y0 - by0_src, dst_y1 - by0_src

            num[dst_y0:dst_y1, dst_x0:dst_x1] += d_sum[sy0:sy1, sx0:sx1]
            den[dst_y0:dst_y1, dst_x0:dst_x1] += w_sum[sy0:sy1, sx0:sx1]

            t_img = np.where(w_sum > 0, d_sum / np.maximum(w_sum, 1e-30), np.nan)
            tile_maps[(ix, iy)] = (t_img, np.array([bx0_src, by0_src]))

    # Measure pairwise skycell seam steps across all adjacent 20-binned-px (200-native-px) overlaps
    seam_diffs = []
    for (ix, iy), (img_a, off_a) in tile_maps.items():
        for dx_i, dy_i in [(1, 0), (0, 1)]:
            nb = (ix + dx_i, iy + dy_i)
            if nb not in tile_maps:
                continue
            img_b, off_b = tile_maps[nb]
            # Overlap in mosaic binned coordinates
            ox0 = max(int(off_a[0]), int(off_b[0]))
            ox1 = min(int(off_a[0]) + img_a.shape[1], int(off_b[0]) + img_b.shape[1])
            oy0 = max(int(off_a[1]), int(off_b[1]))
            oy1 = min(int(off_a[1]) + img_a.shape[0], int(off_b[1]) + img_b.shape[0])
            if ox1 <= ox0 or oy1 <= oy0:
                continue
            va = img_a[oy0 - off_a[1] : oy1 - off_a[1], ox0 - off_a[0] : ox1 - off_a[0]]
            vb = img_b[oy0 - off_b[1] : oy1 - off_b[1], ox0 - off_b[0] : ox1 - off_b[0]]
            ok = np.isfinite(va) & np.isfinite(vb)
            if ok.sum() > 200:
                diff = va[ok] - vb[ok]
                seam_diffs.append(float(np.median(diff)))
    max_seam = float(np.max(np.abs(seam_diffs))) if seam_diffs else float("nan")
    med_abs_seam = float(np.median(np.abs(seam_diffs))) if seam_diffs else float("nan")

    bad = den <= 0.0
    mosaic = np.where(bad, np.nan, num / np.maximum(den, 1e-30))
    px_binned = px_native * BIN_ROMAN
    cx_b = (cx_ref - x0_ref) / BIN_ROMAN
    cy_b = (cy_ref - y0_ref) / BIN_ROMAN
    print(
        f'  Built 4x4 Roman F158 mosaic ({b_size}x{b_size} at {px_binned:.4f}"/px = '
        f"{b_size * px_binned / 60:.2f}'): valid={(~bad).mean() * 100:.2f}%, "
        f"{len(seam_diffs)} seams med|step|={med_abs_seam:.5f} max|step|={max_seam:.5f} MJy/sr"
    )
    return {
        "mosaic": mosaic,
        "bad": bad,
        "px_scale": px_binned,
        "ref_wcs": ref_wcs,
        "x0_ref": x0_ref,
        "y0_ref": y0_ref,
        "cx": cx_b,
        "cy": cy_b,
        "seam_med_abs": med_abs_seam,
        "seam_max_abs": max_seam,
        "n_seams": len(seam_diffs),
    }


def audit_multi_sca_l2(roman_mos: dict[str, object]) -> dict[str, object]:
    """Measure raw un-SkyMatched L2 MJy/sr sky levels & radial profile across 6 SCAs."""
    c0 = SkyCoord(ra=NGC1316_RA * u.deg, dec=NGC1316_DEC * u.deg, frame="icrs")
    l2_files = [
        ("WFI02_0017", DL_ROOT / "L2" / "r0106001001001003001_0017_wfi02_f158_cal.asdf"),
        ("WFI03_0017", DL_ROOT / "L2" / "r0106001001001003001_0017_wfi03_f158_cal.asdf"),
        ("WFI06_0017", DL_ROOT / "L2" / "r0106001001001003001_0017_wfi06_f158_cal.asdf"),
        ("WFI11_0017", DL_ROOT / "L2" / "r0106001001001003001_0017_wfi11_f158_cal.asdf"),
        ("WFI04_0017", DL_ROOT / "L2" / "r0106001001001003001_0017_wfi04_f158_cal.asdf"),
        ("WFI18_0001", DL_ROOT / "L2" / "r0106001001001003001_0001_wfi18_f158_cal.asdf"),
    ]
    ref_wcs = roman_mos["ref_wcs"]
    x0_ref = int(roman_mos["x0_ref"])  # type: ignore[arg-type]
    y0_ref = int(roman_mos["y0_ref"])  # type: ignore[arg-type]
    mos_img: np.ndarray = roman_mos["mosaic"]  # type: ignore[assignment]

    # Sample each L2 SCA in 128x128 blocks (~14"x14") for robust sky-only median (immune to stars!)
    sca_summary: list[dict[str, object]] = []
    all_r_arcsec: list[np.ndarray] = []
    all_mjy_l2: list[np.ndarray] = []
    all_mjy_l3: list[np.ndarray] = []
    all_sca_lbl: list[str] = []

    for lbl, path in l2_files:
        with rdm.open(path) as dm:
            data = np.asarray(dm.data, dtype=np.float32)
            dq = np.asarray(dm.dq, dtype=np.uint32)
            conv = float(dm.meta.photometry.conversion_megajanskys)
            wcs = dm.meta.wcs
            wcs.bounding_box = None
            ny, nx = data.shape

            # 32x32 grid of 128x128 boxes across the 4088x4088 SCA
            step = 128
            bx_centers = np.arange(step // 2, nx - step // 2, step, dtype=float)
            by_centers = np.arange(step // 2, ny - step // 2, step, dtype=float)
            gx, gy = np.meshgrid(bx_centers, by_centers)
            sky_pts = wcs.pixel_to_world(gx.ravel(), gy.ravel())
            r_arc = sky_pts.separation(c0).arcsec

            med_mjy = np.full(gx.size, np.nan)
            k = 0
            for y0 in range(0, ny - step + 1, step):
                for x0 in range(0, nx - step + 1, step):
                    sub = data[y0 : y0 + step, x0 : x0 + step]
                    ok = np.isfinite(sub) & ((dq[y0 : y0 + step, x0 : x0 + step] & 1) == 0)
                    if ok.sum() > 2000:
                        _, m_val, _ = sigma_clipped_stats(sub[ok][::4], sigma=2.5, maxiters=3)
                        med_mjy[k] = float(m_val) * conv
                    k += 1

            # Sample matching L3 mosaic at exact same sky coordinates
            lx, ly = ref_wcs.world_to_pixel(sky_pts)
            bx_m = np.round((np.asarray(lx, dtype=float) - x0_ref) / BIN_ROMAN).astype(int)
            by_m = np.round((np.asarray(ly, dtype=float) - y0_ref) / BIN_ROMAN).astype(int)
            l3_val = np.full(gx.size, np.nan)
            in_m = (bx_m >= 0) & (bx_m < mos_img.shape[1]) & (by_m >= 0) & (by_m < mos_img.shape[0])
            l3_val[in_m] = mos_img[by_m[in_m], bx_m[in_m]]

            good = np.isfinite(med_mjy)
            far = good & (r_arc >= 450.0)  # > 7.5' away from NGC 1316
            far_med = float(np.median(med_mjy[far])) if far.sum() >= 10 else float("nan")
            far_p90_p10 = (
                float(np.percentile(med_mjy[far], 90) - np.percentile(med_mjy[far], 10))
                if far.sum() >= 10
                else float("nan")
            )
            ov = good & np.isfinite(l3_val) & (r_arc >= 120.0)
            l3_minus_l2 = (
                float(np.median(l3_val[ov] - med_mjy[ov])) if ov.sum() >= 10 else float("nan")
            )
            r_lo, r_hi = r_arc.min() / 60.0, r_arc.max() / 60.0
            print(
                f"  [L2 {lbl:10s}] conv={conv:.4f}, R=[{r_lo:.1f}'..{r_hi:.1f}'], "
                f"far(>7.5') sky={far_med:.4f} (p90-p10={far_p90_p10:.4f}) MJy/sr, "
                f"med(L3-L2)={l3_minus_l2:+.4f} MJy/sr"
            )
            sca_summary.append(
                {
                    "sca": lbl,
                    "conv_mjy_sr": round(conv, 5),
                    "r_min_arcmin": round(float(r_arc.min() / 60.0), 2),
                    "r_max_arcmin": round(float(r_arc.max() / 60.0), 2),
                    "far_sky_med_mjy_sr": round(far_med, 5) if np.isfinite(far_med) else "",
                    "far_sky_p90_p10_mjy_sr": round(far_p90_p10, 5)
                    if np.isfinite(far_p90_p10)
                    else "",
                    "l3_minus_l2_mjy_sr": round(l3_minus_l2, 5) if np.isfinite(l3_minus_l2) else "",
                }
            )
            all_r_arcsec.append(r_arc[good])
            all_mjy_l2.append(med_mjy[good])
            all_mjy_l3.append(l3_val[good])
            all_sca_lbl.append(lbl)

    return {
        "sca_summary": sca_summary,
        "r_list": all_r_arcsec,
        "l2_list": all_mjy_l2,
        "l3_list": all_mjy_l3,
        "labels": all_sca_lbl,
    }


def build_euclid_16arcmin_mosaic(roman_mos: dict[str, object], band: str) -> dict[str, np.ndarray]:
    """Reproject the 3 Euclid DR1 tiles onto the exact Roman binned 16'x16' tangent plane."""
    ref_wcs = roman_mos["ref_wcs"]
    x0_ref = int(roman_mos["x0_ref"])  # type: ignore[arg-type]
    y0_ref = int(roman_mos["y0_ref"])  # type: ignore[arg-type]
    ny_r, nx_r = roman_mos["mosaic"].shape  # type: ignore[union-attr]
    # Reproject onto 2x coarser (1.10"/px, 880x880) grid matching Roman 16.1'x16.1' exactly
    step_e = 2
    ny_e, nx_e = ny_r // step_e, nx_r // step_e
    gx = (np.arange(nx_e) * step_e + 0.5 * step_e) * BIN_ROMAN + x0_ref
    gy = (np.arange(ny_e) * step_e + 0.5 * step_e) * BIN_ROMAN + y0_ref
    xx, yy = np.meshgrid(gx, gy)
    sky_grid = ref_wcs.pixel_to_world(xx, yy)

    out_bgsub = np.zeros((ny_e, nx_e), dtype=np.float64)
    out_rest = np.zeros((ny_e, nx_e), dtype=np.float64)
    cnt = np.zeros((ny_e, nx_e), dtype=np.float64)
    zp = EUCLID_ZP[band]

    for tile in EUCLID_TILES:
        p_sub = EUCLID_DIR / f"euclid_{tile}_{band}_bgsub.fits"
        p_mod = EUCLID_DIR / f"euclid_{tile}_{band}_bgmod.fits"
        if not p_sub.exists() or not p_mod.exists():
            continue
        with fits.open(p_sub) as hs, fits.open(p_mod) as hm:
            d_sub = np.asarray(hs[0].data, dtype=np.float64)
            d_mod = np.asarray(hm[0].data, dtype=np.float64)
            wcs_e = WCS(hs[0].header)

        # Outside Euclid MER tile coverage pixels are NaN; inside coverage BGMOD can be negative!
        valid_e = np.isfinite(d_sub) & np.isfinite(d_mod) & (d_sub != 0.0)
        d_sub_mjy = np.where(valid_e, euclid_val_to_mjy_sr(d_sub, zp, 0.1), np.nan)
        d_rest_mjy = np.where(valid_e, euclid_val_to_mjy_sr(d_sub + d_mod, zp, 0.1), np.nan)

        # Mildly smooth to 1.1" resolution before bilinear sampling so noise matches block average
        sig_sm = 4.5  # 0.45" Gaussian (~1.1" FWHM) on 0.1"/px Euclid grid
        v_f = valid_e.astype(np.float64)
        sm_w = gaussian_filter(v_f, sig_sm)
        sm_sub = np.where(
            sm_w > 0.5,
            gaussian_filter(np.nan_to_num(d_sub_mjy), sig_sm) / np.maximum(sm_w, 1e-6),
            np.nan,
        )
        sm_rest = np.where(
            sm_w > 0.5,
            gaussian_filter(np.nan_to_num(d_rest_mjy), sig_sm) / np.maximum(sm_w, 1e-6),
            np.nan,
        )

        ex, ey = wcs_e.world_to_pixel(sky_grid)
        ex = np.asarray(ex, dtype=np.float64)
        ey = np.asarray(ey, dtype=np.float64)
        in_b = (ex >= 5) & (ex < d_sub.shape[1] - 6) & (ey >= 5) & (ey < d_sub.shape[0] - 6)
        if not np.any(in_b):
            continue
        coords = np.vstack([ey[in_b], ex[in_b]])
        samp_sub = map_coordinates(
            np.nan_to_num(sm_sub, nan=-9999.0), coords, order=1, cval=-9999.0
        )
        samp_rest = map_coordinates(
            np.nan_to_num(sm_rest, nan=-9999.0), coords, order=1, cval=-9999.0
        )
        ok_s = (samp_sub > -9000.0) & (samp_rest > -9000.0)
        idx_y, idx_x = np.where(in_b)
        iy_ok, ix_ok = idx_y[ok_s], idx_x[ok_s]
        out_bgsub[iy_ok, ix_ok] += samp_sub[ok_s]
        out_rest[iy_ok, ix_ok] += samp_rest[ok_s]
        cnt[iy_ok, ix_ok] += 1.0

    good = cnt > 0
    img_bgsub = np.where(good, out_bgsub / np.maximum(cnt, 1.0), np.nan)
    img_rest = np.where(good, out_rest / np.maximum(cnt, 1.0), np.nan)
    print(
        f"  Built Euclid DR1 {band} 16'x16' mosaic ({nx_e}x{ny_e}): "
        f"coverage={good.mean() * 100:.1f}%"
    )
    return {"bgsub": img_bgsub, "restored": img_rest, "good": good}


def build_lsb_source_mask(img: np.ndarray, cx: float, cy: float, px_scale: float) -> np.ndarray:
    """Mask foreground stars and neighbor galaxies while preserving NGC 1316's entire halo."""
    yy, xx = np.mgrid[0 : img.shape[0], 0 : img.shape[1]]
    rr = np.hypot(xx - cx, yy - cy) * px_scale
    bad = ~np.isfinite(img)
    outer = (~bad) & (rr > 360.0)
    _, sky_m, sky_s = sigma_clipped_stats(img[outer], sigma=3.0, maxiters=3)
    # High-pass filter on 20" scale to detect compact stars & neighboring galaxies (e.g. NGC 1317!)
    sig_hp = 12.0 / px_scale
    clean = np.where(bad, sky_m, img)
    hp = clean - gaussian_filter(clean, sig_hp)
    # Local robust scatter
    _, _, hp_s = sigma_clipped_stats(hp[outer], sigma=3.0, maxiters=3)
    seg = detect_sources(gaussian_filter(hp, 1.5 / px_scale), threshold=3.0 * hp_s, n_pixels=12)
    mask = bad.copy()
    if seg is not None:
        labels = seg.data
        gal_lbl = int(labels[int(round(cy)), int(round(cx))])
        src_m = (labels > 0) & (labels != gal_lbl)
        mask |= binary_dilation(src_m, iterations=max(3, int(round(3.5 / px_scale))))
    return mask


def measure_10arcsec_3sigma_lsb_limit(
    img: np.ndarray, mask: np.ndarray, rr_arcsec: np.ndarray, px_scale: float
) -> tuple[float, float, float]:
    """Measure empirical 3-sigma 10\"x10\" LSB depth (AB) vs naive white-noise extrapolation."""
    box_px = max(3, int(round(10.0 / px_scale)))
    rng = np.random.default_rng(20261210)
    ny, nx = img.shape
    means = []
    # Restrict random sky boxes to outer halo / blank sky (R > 420" = 7.0')
    valid_sky = (~mask) & np.isfinite(img) & (rr_arcsec >= 420.0)
    _, _, sig_1px = sigma_clipped_stats(img[valid_sky], sigma=3.0, maxiters=3)

    for _ in range(4000):
        y0 = int(rng.integers(0, ny - box_px))
        x0 = int(rng.integers(0, nx - box_px))
        sub_ok = valid_sky[y0 : y0 + box_px, x0 : x0 + box_px]
        if sub_ok.mean() < 0.85:
            continue
        sub = img[y0 : y0 + box_px, x0 : x0 + box_px]
        means.append(float(np.median(sub[sub_ok])))
        if len(means) >= 400:
            break
    means_arr = np.asarray(means, dtype=float)
    _, _, sig_box = sigma_clipped_stats(means_arr, sigma=3.0, maxiters=3)
    mu_3sig_emp = float(mjy_sr_to_mu_ab(np.array([3.0 * sig_box]))[0])
    sig_naive = sig_1px / float(box_px)
    mu_3sig_naive = float(mjy_sr_to_mu_ab(np.array([3.0 * sig_naive]))[0])
    return mu_3sig_emp, mu_3sig_naive, float(sig_box)


def measure_clean_sky_10arcsec_lsb(
    path: Path, is_l2: bool = False
) -> tuple[float, float, float, float]:
    """Measure blank-sky median and 3-sigma 10\"x10\" LSB depth on a native ASDF file."""
    with rdm.open(path) as dm:
        data = np.asarray(dm.data, dtype=np.float32)
        if is_l2:
            dq = np.asarray(dm.dq, dtype=np.uint32)
            conv = float(dm.meta.photometry.conversion_megajanskys)
            data = data * conv
            bad = (~np.isfinite(data)) | ((dq & 1) != 0)
            px_scale = 0.11
        else:
            weight = np.asarray(dm.weight, dtype=np.float32)
            bad = (~np.isfinite(data)) | (weight <= 0)
            px_scale = 0.055

    # Exclude 120-px border margin and mask stars/galaxies cleanly via 2.5-sigma clipping + dilation
    margin = 120
    sub_d = data[margin:-margin, margin:-margin]
    sub_b = bad[margin:-margin, margin:-margin]
    _, med0, sig0 = sigma_clipped_stats(sub_d[~sub_b][::7], sigma=3.0, maxiters=3)
    sm = gaussian_filter(np.where(sub_b, med0, sub_d), sigma=max(1.5, 0.25 / px_scale))
    _, med_s, sig_s = sigma_clipped_stats(sm[~sub_b][::7], sigma=3.0, maxiters=3)
    src = (sm - med_s) > (2.5 * sig_s)
    mask = sub_b | binary_dilation(src, iterations=max(4, int(round(1.0 / px_scale))))

    valid_sky = (~mask) & np.isfinite(sub_d)
    _, sky_med, sig_1px = sigma_clipped_stats(sub_d[valid_sky][::5], sigma=3.0, maxiters=3)

    box_px = max(5, int(round(10.0 / px_scale)))
    rng = np.random.default_rng(20261210)
    ny, nx = sub_d.shape
    means = []
    for _ in range(5000):
        y0 = int(rng.integers(0, ny - box_px))
        x0 = int(rng.integers(0, nx - box_px))
        ok = valid_sky[y0 : y0 + box_px, x0 : x0 + box_px]
        if ok.mean() < 0.70:
            continue
        box = sub_d[y0 : y0 + box_px, x0 : x0 + box_px]
        means.append(float(np.median(box[ok])))
        if len(means) >= 400:
            break
    _, _, sig_box = sigma_clipped_stats(np.asarray(means, dtype=float), sigma=3.0, maxiters=3)
    mu_emp = float(mjy_sr_to_mu_ab(np.array([3.0 * sig_box]))[0])
    mu_naive = float(mjy_sr_to_mu_ab(np.array([3.0 * sig_1px / float(box_px)]))[0])
    return float(sky_med), mu_emp, mu_naive, float(sig_box)


def extract_elliptical_profile(
    img: np.ndarray,
    mask: np.ndarray,
    cx: float,
    cy: float,
    px_scale: float,
    r_edges: np.ndarray,
    eps: float = 0.28,
    pa_rad: float = 0.85,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Extract sigma-clipped median profile in fixed elliptical annuli (matching outer NGC 1316)."""
    yy, xx = np.mgrid[0 : img.shape[0], 0 : img.shape[1]]
    dx = (xx - cx) * px_scale
    dy = (yy - cy) * px_scale
    # isoster PA convention: counterclockwise from +x axis
    u_maj = dx * math.cos(pa_rad) + dy * math.sin(pa_rad)
    v_min = -dx * math.sin(pa_rad) + dy * math.cos(pa_rad)
    r_ell = np.hypot(u_maj, v_min / (1.0 - eps))

    r_mid = np.sqrt(r_edges[:-1] * r_edges[1:])
    val = np.full_like(r_mid, np.nan)
    err = np.full_like(r_mid, np.nan)
    for i in range(len(r_mid)):
        sel = (~mask) & np.isfinite(img) & (r_ell >= r_edges[i]) & (r_ell < r_edges[i + 1])
        if sel.sum() < 15:
            continue
        _, med, sig = sigma_clipped_stats(img[sel], sigma=3.0, maxiters=3)
        val[i] = float(med)
        err[i] = float(sig / math.sqrt(sel.sum()))
    return r_mid, val, err


def main() -> None:
    apply_roman_plot_style()
    RECORDS_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    print("[1/4] Building 4x4 Roman F158 wide mosaic (16.1'x16.1', 0.55\"/px) & seam audit...")
    rmos = build_roman_4x4_wide_mosaic()
    r_img: np.ndarray = rmos["mosaic"]  # type: ignore[assignment]
    r_px: float = rmos["px_scale"]  # type: ignore[assignment]
    r_cx: float = rmos["cx"]  # type: ignore[assignment]
    r_cy: float = rmos["cy"]  # type: ignore[assignment]

    print("[2/4] Auditing 6 raw un-SkyMatched L2 SCAs (MJy/sr) vs. L3 mosaic...")
    l2_aud = audit_multi_sca_l2(rmos)

    print("[3/4] Reprojecting Euclid DR1 NIR_H & VIS (BGSUB & BGSUB+BGMOD) onto Roman 16' grid...")
    euc_h = build_euclid_16arcmin_mosaic(rmos, "NIR_H")
    euc_v = build_euclid_16arcmin_mosaic(rmos, "VIS")

    # Build clean LSB source mask + explicitly mask companion NGC 1317 (RA=50.6845, Dec=-37.1038)
    print('[4/4] Running wide-field isoster 1.7.0, 10"x10" LSB depth & Euclid comparison...')
    r_mask = build_lsb_source_mask(r_img, r_cx, r_cy, r_px)
    c_1317 = SkyCoord(ra=50.6845 * u.deg, dec=-37.1038 * u.deg, frame="icrs")
    x1317_ref, y1317_ref = rmos["ref_wcs"].world_to_pixel(c_1317)
    x1317_r = (float(x1317_ref) - int(rmos["x0_ref"])) / BIN_ROMAN
    y1317_r = (float(y1317_ref) - int(rmos["y0_ref"])) / BIN_ROMAN
    yy_r, xx_r = np.mgrid[0 : r_img.shape[0], 0 : r_img.shape[1]]
    r_mask |= (np.hypot(xx_r - x1317_r, yy_r - y1317_r) * r_px) < 105.0

    # Downsample Roman mask 2x for exact matched masking on Euclid 880x880 grid (1.10"/px)
    e_px = r_px * 2.0
    e_cx, e_cy = r_cx / 2.0, r_cy / 2.0
    e_mask_base = r_mask.reshape(r_img.shape[0] // 2, 2, r_img.shape[1] // 2, 2).any(axis=(1, 3))
    yy_e, xx_e = np.mgrid[0 : e_mask_base.shape[0], 0 : e_mask_base.shape[1]]
    rr_e = np.hypot(xx_e - e_cx, yy_e - e_cy) * e_px

    # Measure true blank-sky level & 10"x10" 3-sigma LSB depths on clean off-galaxy Roman frames
    # (SE corner L3 skycell 052m38x62y59 at R~8'-11' and raw L2 WFI18_0001 at R~16'-25')
    se_l3_path = DL_ROOT / "L3" / "r01060_p_v01001001003001_052m38x62y59_f158_coadd.asdf"
    wfi18_l2_path = DL_ROOT / "L2" / "r0106001001001003001_0001_wfi18_f158_cal.asdf"
    sky_roman_l3, mu_r_l3_emp, mu_r_l3_naive, sig_r_l3_10 = measure_clean_sky_10arcsec_lsb(
        se_l3_path, is_l2=False
    )
    sky_r_l2_18, mu_r_l2_emp, mu_r_l2_naive, sig_r_l2_10 = measure_clean_sky_10arcsec_lsb(
        wfi18_l2_path, is_l2=True
    )

    sky_sel_eh = (~e_mask_base) & np.isfinite(euc_h["restored"]) & (rr_e >= 430.0) & (rr_e <= 540.0)
    sky_euc_h = float(sigma_clipped_stats(euc_h["restored"][sky_sel_eh], sigma=3.0, maxiters=3)[1])

    sky_sel_ev = (~e_mask_base) & np.isfinite(euc_v["restored"]) & (rr_e >= 430.0) & (rr_e <= 540.0)
    sky_euc_v = float(sigma_clipped_stats(euc_v["restored"][sky_sel_ev], sigma=3.0, maxiters=3)[1])

    # Run wide-field single-band isoster 1.7.0 on Roman F158 1760x1760 mosaic (out to R ~ 460"!)
    t0 = time.perf_counter()
    cfg_wide = IsosterConfig(
        x0=r_cx,
        y0=r_cy,
        eps=0.28,
        pa=0.85,
        sma0=10.0,
        minsma=2.0,
        maxsma=830.0,  # ~456" = 7.6' at 0.5498"/px!
        astep=0.08,
        use_eccentric_anomaly=True,
        harmonic_orders=[3, 4],
        integrator="mean",
        sclip=3.0,
        nclip=2,
        lsb_auto_lock=True,
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res_wide = isoster.fit_image(np.nan_to_num(r_img, nan=sky_roman_l3), r_mask, cfg_wide)
    t_fit_w = time.perf_counter() - t0
    t0 = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mod_wide = isoster.build_isoster_model(
            r_img.shape,
            res_wide["isophotes"],
            fill=np.nan,
            interp_kind="cubic",
            use_harmonics=True,
            harmonic_orders=[3, 4],
            harmonic_min_snr=1.5,
        )
    t_mod_w = time.perf_counter() - t0
    print(
        f'  Wide-field Roman isoster (1760x1760, 0.55"/px): fit={t_fit_w:.3f}s, '
        f"model={t_mod_w:.3f}s, n_iso={len(res_wide['isophotes'])}"
    )

    # Measure empirical 3-sigma 10"x10" LSB depths on Euclid NIR_H and VIS outer sky
    mu_eh_emp, mu_eh_naive, sig_eh_10 = measure_10arcsec_3sigma_lsb_limit(
        euc_h["restored"], e_mask_base | (~euc_h["good"]), rr_e, e_px
    )
    mu_ev_emp, mu_ev_naive, sig_ev_10 = measure_10arcsec_3sigma_lsb_limit(
        euc_v["restored"], e_mask_base | (~euc_v["good"]), rr_e, e_px
    )
    print('  10"x10" 3-sigma LSB depth (empirical vs naive white-noise):')
    print(
        f"    Roman L3 SE (5001s): {mu_r_l3_emp:.2f} AB "
        f"(naive {mu_r_l3_naive:.2f}, sky={sky_roman_l3:.4f}, sig={sig_r_l3_10:.5f})"
    )
    print(
        f"    Roman L2 WFI18(360s): {mu_r_l2_emp:.2f} AB "
        f"(naive {mu_r_l2_naive:.2f}, sky={sky_r_l2_18:.4f}, sig={sig_r_l2_10:.5f})"
    )
    print(
        f"    Euclid H_E:           {mu_eh_emp:.2f} AB "
        f"(naive {mu_eh_naive:.2f}, sig={sig_eh_10:.5f})"
    )
    print(
        f"    Euclid VIS:           {mu_ev_emp:.2f} AB "
        f"(naive {mu_ev_naive:.2f}, sig={sig_ev_10:.5f})"
    )

    # Extract matched elliptical SB profiles from R = 4" to 460" (7.7')
    r_edges = np.geomspace(4.0, 460.0, 32)
    r_mid, prof_r_l3, err_r_l3 = extract_elliptical_profile(
        r_img - sky_roman_l3, r_mask, r_cx, r_cy, r_px, r_edges
    )
    # Note: Euclid MER mosaics are already background-zeroed upstream (blank sky = 0); do not
    # subtract a galaxy-contaminated R=430"-540" halo pedestal from BGSUB+BGMOD!
    _, prof_eh_sub, _ = extract_elliptical_profile(
        euc_h["bgsub"], e_mask_base | (~euc_h["good"]), e_cx, e_cy, e_px, r_edges
    )
    _, prof_eh_rest, err_eh_rest = extract_elliptical_profile(
        euc_h["restored"], e_mask_base | (~euc_h["good"]), e_cx, e_cy, e_px, r_edges
    )
    _, prof_ev_sub, _ = extract_elliptical_profile(
        euc_v["bgsub"], e_mask_base | (~euc_v["good"]), e_cx, e_cy, e_px, r_edges
    )
    _, prof_ev_rest, err_ev_rest = extract_elliptical_profile(
        euc_v["restored"], e_mask_base | (~euc_v["good"]), e_cx, e_cy, e_px, r_edges
    )

    # Also compute binned raw multi-SCA L2 radial profile (subtracting WFI04/WFI18 far sky)
    far_l2_vals = [
        float(r["far_sky_med_mjy_sr"])
        for r in l2_aud["sca_summary"]
        if r["far_sky_med_mjy_sr"] != "" and r["sca"] != "WFI18_0001"
    ]
    sky_l2_raw = float(np.median(far_l2_vals))
    sca_sky_spread = float(np.ptp(far_l2_vals))
    mu_sca_spread = float(mjy_sr_to_mu_ab(np.array([sca_sky_spread]))[0])
    print(
        f"  Raw L2 far-sky (>7.5', 0017 SCAs): median={sky_l2_raw:.4f} MJy/sr, "
        f"SCA ptv={sca_sky_spread:.4f} MJy/sr (equiv {mu_sca_spread:.2f} AB); "
        f"L3 sky={sky_roman_l3:.4f} (L3-L2={sky_roman_l3 - sky_l2_raw:+.4f} MJy/sr)"
    )

    r_l2_all = np.concatenate(l2_aud["r_list"][:5])  # all 5 simultaneous 0017 SCAs
    v_l2_all = np.concatenate(l2_aud["l2_list"][:5])
    prof_r_l2 = np.full_like(r_mid, np.nan)
    for i in range(len(r_mid)):
        sel = (r_l2_all >= r_edges[i]) & (r_l2_all < r_edges[i + 1])
        if sel.sum() >= 3:
            prof_r_l2[i] = float(np.median(v_l2_all[sel])) - sky_l2_raw

    # Direct Roman F158 vs Euclid NIR_H photometric agreement in intermediate halo (30"-150")
    mid_sel = (r_mid >= 30.0) & (r_mid <= 150.0) & (prof_r_l3 > 0) & (prof_eh_rest > 0)
    mu_diff_re = float(
        np.nanmedian(mjy_sr_to_mu_ab(prof_r_l3[mid_sel]) - mjy_sr_to_mu_ab(prof_eh_rest[mid_sel]))
    )
    print(f'  Roman F158 - Euclid NIR_H (30"-150" halo): median = {mu_diff_re:+.3f} AB mag')

    # Save CSV 1: Sky & LSB Depth Audit
    audit_csv = RECORDS_DIR / "test2_ngc1316_lsb_sky_audit.csv"
    audit_rows = list(l2_aud["sca_summary"])
    audit_rows.extend(
        [
            {
                "sca": "ROMAN_L3_4x4_F158",
                "conv_mjy_sr": 1.0,
                "r_min_arcmin": 0.0,
                "r_max_arcmin": 8.07,
                "far_sky_med_mjy_sr": round(sky_roman_l3, 5),
                "far_sky_p90_p10_mjy_sr": round(float(rmos["seam_max_abs"]), 5),
                "l3_minus_l2_mjy_sr": round(sky_roman_l3 - sky_l2_raw, 5),
            },
            {
                "sca": "LSB_3SIG_10ARCSEC_ROMAN_L3_SE",
                "conv_mjy_sr": round(mu_r_l3_emp, 3),
                "r_min_arcmin": round(mu_r_l3_naive, 3),
                "r_max_arcmin": round(sig_r_l3_10, 6),
                "far_sky_med_mjy_sr": round(mu_diff_re, 4),
                "far_sky_p90_p10_mjy_sr": round(sca_sky_spread, 5),
                "l3_minus_l2_mjy_sr": round(float(rmos["seam_med_abs"]), 5),
            },
            {
                "sca": "LSB_3SIG_10ARCSEC_ROMAN_L2_WFI18",
                "conv_mjy_sr": round(mu_r_l2_emp, 3),
                "r_min_arcmin": round(mu_r_l2_naive, 3),
                "r_max_arcmin": round(sig_r_l2_10, 6),
                "far_sky_med_mjy_sr": round(sky_r_l2_18, 5),
                "far_sky_p90_p10_mjy_sr": "",
                "l3_minus_l2_mjy_sr": "",
            },
            {
                "sca": "LSB_3SIG_10ARCSEC_EUCLID_H",
                "conv_mjy_sr": round(mu_eh_emp, 3),
                "r_min_arcmin": round(mu_eh_naive, 3),
                "r_max_arcmin": round(sig_eh_10, 6),
                "far_sky_med_mjy_sr": round(sky_euc_h, 5),
                "far_sky_p90_p10_mjy_sr": "",
                "l3_minus_l2_mjy_sr": "",
            },
            {
                "sca": "LSB_3SIG_10ARCSEC_EUCLID_VIS",
                "conv_mjy_sr": round(mu_ev_emp, 3),
                "r_min_arcmin": round(mu_ev_naive, 3),
                "r_max_arcmin": round(sig_ev_10, 6),
                "far_sky_med_mjy_sr": round(sky_euc_v, 5),
                "far_sky_p90_p10_mjy_sr": "",
                "l3_minus_l2_mjy_sr": "",
            },
        ]
    )
    with audit_csv.open("w", newline="", encoding="utf-8") as fh:
        fh.write(
            "# generated_by=scripts/test2_ngc1316_lsb_and_euclid.py date=2026-12-10 "
            "note=For LSB_3SIG rows: conv=emp_3sig_AB r_min=naive_3sig_AB r_max=box_sig_MJy_sr\n"
        )
        writer = csv.DictWriter(fh, fieldnames=list(audit_rows[0].keys()))
        writer.writeheader()
        writer.writerows(audit_rows)
    print(f"  Wrote {audit_csv}")

    # Save CSV 2: Wide Radial Profiles
    prof_csv = RECORDS_DIR / "test2_ngc1316_wide_profiles.csv"
    with prof_csv.open("w", newline="", encoding="utf-8") as fh:
        fh.write("# generated_by=scripts/test2_ngc1316_lsb_and_euclid.py date=2026-12-10\n")
        fieldnames = [
            "r_arcsec",
            "mu_roman_l3_f158",
            "mu_roman_l2_f158",
            "mu_euclid_h_bgsub",
            "mu_euclid_h_restored",
            "mu_euclid_vis_bgsub",
            "mu_euclid_vis_restored",
        ]
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        mu_rl3 = mjy_sr_to_mu_ab(prof_r_l3)
        mu_rl2 = mjy_sr_to_mu_ab(prof_r_l2)
        mu_ehs = mjy_sr_to_mu_ab(prof_eh_sub)
        mu_ehr = mjy_sr_to_mu_ab(prof_eh_rest)
        mu_evs = mjy_sr_to_mu_ab(prof_ev_sub)
        mu_evr = mjy_sr_to_mu_ab(prof_ev_rest)
        for i in range(len(r_mid)):
            writer.writerow(
                {
                    "r_arcsec": round(float(r_mid[i]), 2),
                    "mu_roman_l3_f158": f"{mu_rl3[i]:.3f}" if np.isfinite(mu_rl3[i]) else "",
                    "mu_roman_l2_f158": f"{mu_rl2[i]:.3f}" if np.isfinite(mu_rl2[i]) else "",
                    "mu_euclid_h_bgsub": f"{mu_ehs[i]:.3f}" if np.isfinite(mu_ehs[i]) else "",
                    "mu_euclid_h_restored": f"{mu_ehr[i]:.3f}" if np.isfinite(mu_ehr[i]) else "",
                    "mu_euclid_vis_bgsub": f"{mu_evs[i]:.3f}" if np.isfinite(mu_evs[i]) else "",
                    "mu_euclid_vis_restored": f"{mu_evr[i]:.3f}" if np.isfinite(mu_evr[i]) else "",
                }
            )
    print(f"  Wrote {prof_csv}")

    # =========================================================================
    # Figure 1: 4-Panel 16' x 16' Wide LSB Gallery (Roman F158 vs. Euclid DR1)
    # =========================================================================
    fig, axes = plt.subplots(1, 4, figsize=(13.6, 3.6), constrained_layout=True)

    # Panel 1: Roman 4x4 F158 wide mosaic (deep LSB stretch)
    r_sub = r_img - sky_roman_l3
    axes[0].imshow(
        np.arcsinh(np.nan_to_num(r_sub, nan=0.0) / 0.045),
        origin="lower",
        cmap=cmc.grayC_r,
        vmin=-0.4,
        vmax=5.2,
    )
    axes[0].set_title(r"Roman $F158$ $4{\times}4$ ($16'{\times}16'$)")
    add_scale_bar(
        axes[0], r_px, 180.0, r"$3'$ ($17.5\,\mathrm{kpc}$)", color="black", box_alpha=0.25
    )

    # Panel 2: Roman F158 isoster-subtracted wide residual (revealing loops L1, L2, L3!)
    cmap_v = cmc.vik.copy()
    cmap_v.set_bad("#EFEFEF")
    r_res = gaussian_filter(np.nan_to_num(r_img - mod_wide, nan=0.0), 1.5)
    r_res = np.where(np.isfinite(mod_wide), r_res, np.nan)
    axes[1].imshow(np.arcsinh(r_res / 0.04), origin="lower", cmap=cmap_v, vmin=-2.8, vmax=2.8)
    axes[1].set_title(r"Roman \texttt{isoster} residual (shells)")
    add_scale_bar(
        axes[1], r_px, 180.0, r"$3'$ ($17.5\,\mathrm{kpc}$)", color="black", box_alpha=0.25
    )

    # Panel 3: Euclid DR1 NIR_H BGSUB+BGMOD (shows NISP detector-gap steps & truncated outer halo)
    axes[2].imshow(
        np.arcsinh(np.nan_to_num(euc_h["restored"], nan=0.0) / 0.045),
        origin="lower",
        cmap=cmc.grayC_r,
        vmin=-0.4,
        vmax=5.2,
    )
    axes[2].set_title(r"Euclid DR1 $H_E$ (\texttt{BGSUB+BGMOD})")
    add_scale_bar(
        axes[2], e_px, 180.0, r"$3'$ ($17.5\,\mathrm{kpc}$)", color="black", box_alpha=0.25
    )

    # Panel 4: Euclid DR1 VIS I_E BGSUB+BGMOD (optical LSB shells restored by +BGMOD)
    axes[3].imshow(
        np.arcsinh(np.nan_to_num(euc_v["restored"], nan=0.0) / 0.015),
        origin="lower",
        cmap=cmc.grayC_r,
        vmin=-0.4,
        vmax=5.2,
    )
    axes[3].set_title(r"Euclid DR1 $I_E$ (\texttt{BGSUB+BGMOD})")
    add_scale_bar(
        axes[3], e_px, 180.0, r"$3'$ ($17.5\,\mathrm{kpc}$)", color="black", box_alpha=0.25
    )

    for ax in axes:
        ax.set_xticks([])
        ax.set_yticks([])

    fig.savefig(FIG_DIR / "test2_ngc1316_wide_lsb_roman_vs_euclid.png")
    plt.close(fig)
    print("  Saved figures/stage2/test2_ngc1316_wide_lsb_roman_vs_euclid.png")

    # =========================================================================
    # Figure 2: Quantitative LSB Profiles, Multi-SCA L2 vs L3 Audit & 10" Depths
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(12.8, 4.1), constrained_layout=True)

    # Panel 1: Wide radial SB profiles (R = 4" to 460", mu = 15.5 to 28.5 AB)
    ax = axes[0]
    ax.plot(
        r_mid,
        mjy_sr_to_mu_ab(prof_r_l3),
        color="#0072B2",
        lw=2.0,
        label=r"Roman L3 $F158$ (4$\times$4)",
    )
    ax.plot(
        r_mid,
        mjy_sr_to_mu_ab(prof_r_l2),
        color="#0072B2",
        ls=":",
        marker="o",
        ms=3.2,
        lw=1.3,
        label=r"Roman raw L2 $F158$ (5 SCAs)",
    )
    ax.plot(
        r_mid,
        mjy_sr_to_mu_ab(prof_eh_rest),
        color="#D55E00",
        lw=1.7,
        label=r"Euclid $H_E$ (\texttt{BGSUB+BGMOD})",
    )
    ax.plot(
        r_mid,
        mjy_sr_to_mu_ab(prof_eh_sub),
        color="#D55E00",
        ls="--",
        lw=1.3,
        label=r"Euclid $H_E$ (\texttt{BGSUB} raw)",
    )
    ax.plot(
        r_mid,
        mjy_sr_to_mu_ab(prof_ev_rest),
        color="#009E73",
        lw=1.6,
        label=r"Euclid $I_E$ (\texttt{BGSUB+BGMOD})",
    )
    ax.plot(
        r_mid,
        mjy_sr_to_mu_ab(prof_ev_sub),
        color="#009E73",
        ls="--",
        lw=1.3,
        label=r"Euclid $I_E$ (\texttt{BGSUB} raw)",
    )
    ax.axhline(mu_r_l3_emp, color="#0072B2", ls="-.", lw=0.9, alpha=0.7)
    ax.axhline(mu_eh_emp, color="#D55E00", ls="-.", lw=0.9, alpha=0.7)
    ax.set_xscale("log")
    ax.set_xlim(4.0, 480.0)
    ax.set_ylim(28.8, 15.2)
    ax.set_xlabel(r"Elliptical radius $R$ (arcsec)")
    ax.set_ylabel(r"$\mu_{\mathrm{AB}}$ ($\mathrm{mag\,arcsec^{-2}}$)")
    ax.set_title(r"NGC 1316 LSB halo: Roman vs. Euclid")
    ax.legend(loc="lower left", fontsize=7.0, framealpha=0.92)

    # Panel 2: Multi-SCA raw L2 sky vs L3 SkyMatch (MJy/sr out to 17')
    ax = axes[1]
    sca_cols = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "0.35"]
    for lbl, r_arr, v_l2, col in zip(
        l2_aud["labels"], l2_aud["r_list"], l2_aud["l2_list"], sca_cols, strict=True
    ):
        r_am = r_arr / 60.0
        sel = r_am >= 3.0
        ax.scatter(
            r_am[sel][::3],
            v_l2[sel][::3],
            s=8,
            alpha=0.55,
            color=col,
            edgecolors="none",
            label=lbl.replace("_", r"\_"),
        )
    # Overlay binned L3 mosaic radial median on top in solid black
    r_am_l3 = r_mid / 60.0
    sel_l3p = r_am_l3 >= 3.0
    ax.plot(
        r_am_l3[sel_l3p],
        prof_r_l3[sel_l3p] + sky_roman_l3,
        color="black",
        lw=2.0,
        label=r"Roman L3 $4{\times}4$ (\texttt{SkyMatch})",
    )
    ax.axhline(sky_roman_l3, color="black", ls="--", lw=0.9, alpha=0.7)
    ax.set_xlim(3.0, 17.5)
    ax.set_ylim(0.15, 0.72)
    ax.set_xlabel(r"Distance from NGC 1316 $R$ (arcmin)")
    ax.set_ylabel(r"Sky + outer halo intensity ($\mathrm{MJy\,sr^{-1}}$)")
    ax.set_title(r"Raw multi-SCA L2 vs. L3 \texttt{SkyMatch}")
    ax.legend(loc="upper right", ncol=2, fontsize=6.6, framealpha=0.92)

    # Panel 3: 10"x10" 3-sigma LSB surface-brightness depth comparison (empirical vs naive)
    ax = axes[2]
    b_lbls = [
        r"Roman L3" + "\n(5001 s)",
        r"Roman L2" + "\n(360 s)",
        r"Euclid $H_E$" + "\n(DR1 Wide)",
        r"Euclid $I_E$" + "\n(DR1 Wide)",
    ]
    emps = [mu_r_l3_emp, mu_r_l2_emp, mu_eh_emp, mu_ev_emp]
    naives = [mu_r_l3_naive, mu_r_l2_naive, mu_eh_naive, mu_ev_naive]
    x_p = np.arange(4)
    w_b = 0.36
    ax.bar(
        x_p - w_b / 2,
        emps,
        width=w_b,
        color="#0072B2",
        label=r"Empirical $10''{\times}10''$ ($3\sigma$)",
    )
    ax.bar(
        x_p + w_b / 2,
        naives,
        width=w_b,
        color="#E69F00",
        alpha=0.85,
        label=r"Naive white-noise extrap.",
    )
    for xp, ev, nv in zip(x_p, emps, naives, strict=True):
        ax.text(xp - w_b / 2, ev + 0.14, f"{ev:.2f}", ha="center", va="bottom", fontsize=7.0)
        ax.text(xp + w_b / 2, nv + 0.14, f"{nv:.2f}", ha="center", va="bottom", fontsize=7.0)
    ax.set_xticks(x_p)
    ax.set_xticklabels(b_lbls, fontsize=7.6)
    ax.set_ylim(23.8, max(naives) + 1.5)
    ax.set_ylabel(r"$3\sigma$ LSB depth ($10''{\times}10''$, AB $\mathrm{mag\,arcsec^{-2}}$)")
    ax.set_title(r"Empirical vs. naive $10''$ LSB depth")
    ax.legend(loc="upper right", fontsize=6.9, framealpha=0.92)

    fig.savefig(FIG_DIR / "test2_ngc1316_lsb_profiles_and_sky_audit.png")
    plt.close(fig)
    print("  Saved figures/stage2/test2_ngc1316_lsb_profiles_and_sky_audit.png")
    print("Test 2 complete!")


if __name__ == "__main__":
    main()
