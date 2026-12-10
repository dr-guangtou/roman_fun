"""NGC 1316 isoster 1.7.0 single/multi-band fitting, residual QA, and VizieR GC cross-match.

Builds a zero-resampling 2x2 tangent-plane mosaic (3600 x 3600 px = 3.30' x 3.30' at
0.05498"/px) centered on NGC 1316 across all four Dataset F L3 skycell bands (F062, F146,
F158, F213) with NO sky subtraction, then:

1. Benchmarks ``isoster 1.7.0`` single-band (``fit_image``) and simultaneous 4-band joint
   (``fit_image_multiband``) fitting runtimes (separating Numba JIT warm-up from steady-state)
   plus 2-D harmonic model reconstruction (``build_isoster_model``) and residual-map QA.
2. Runs source detection (``DAOStarFinder``) + empirical ePSF & aperture photometry on the
   best galaxy-subtracted residual maps (after 2-D residual ripple subtraction).
3. Cross-matches residual-map compact detections against four published VizieR GC catalogs
   (ACSFCS Jordán et al. 2015, Goudfrooij 2012, Sesto et al. 2016, Richtler et al. 2012)
   and compares inner-galaxy GC recovery against ``romancal`` L4 ``SourceCatalog``.

Outputs:
- ``records/stage2_ngc1316_isoster_benchmark.csv``
- ``records/stage2_ngc1316_residual_gc_xmatch.csv``
- ``/Users/shuang/data/roman/manifests/ngc1316_residual_gc_catalog.csv``
- ``figures/stage2/demo_ngc1316_isoster_multiband.png``
- ``figures/stage2/demo_ngc1316_residual_gcs_vs_hst.png``

Usage:
    uv run --locked python scripts/demo_ngc1316_isoster_and_gcs.py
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
import matplotlib.ticker as mticker
import numpy as np
import pyarrow.parquet as pq
import roman_datamodels as rdm
from astropy.coordinates import SkyCoord, match_coordinates_sky
from astropy.nddata import NDData
from astropy.stats import SigmaClip, sigma_clipped_stats
from astropy.table import Table
from isoster.config import IsosterConfig
from isoster.multiband import IsosterConfigMB, fit_image_multiband
from isoster.multiband.plotting_mb import _isophotes_to_per_band_singleband_lists
from photutils.aperture import ApertureStats, CircularAnnulus, CircularAperture, aperture_photometry
from photutils.background import Background2D, MedianBackground
from photutils.detection import DAOStarFinder
from photutils.psf import EPSFBuilder, extract_stars
from plot_style import add_scale_bar, apply_roman_plot_style
from scipy.ndimage import binary_dilation, gaussian_filter

REPO_ROOT = Path(__file__).resolve().parents[1]
DL_ROOT = Path("/Users/shuang/data/roman/downloads/ngc1316")
MANIFEST_DIR = Path("/Users/shuang/data/roman/manifests")
RECORDS_DIR = REPO_ROOT / "records"
FIG_DIR = REPO_ROOT / "figures" / "stage2"

NGC1316_RA = 50.6738
NGC1316_DEC = -37.2082
MOSAIC_SIZE = 3600  # 3600 x 3600 px = 3.30' x 3.30' at 0.05498"/px (matches HST/ACS FoV)
MJY_SR_TO_JY_ARCSEC2 = 1e6 * (math.pi / (180.0 * 3600.0)) ** 2

BAND_SPECS: list[tuple[str, str, str]] = [
    ("F062", "r01060_p_v01001001002001_{sc}_f062", "#0072B2"),
    ("F146", "r01060_p_v01001001004001_{sc}_f146", "#009E73"),
    ("F158", "r01060_p_v01001001003001_{sc}_f158", "#E69F00"),
    ("F213", "r01060_p_v01001001001001_{sc}_f213", "#D55E00"),
]
CORNER_SKYCELLS = ["052m38x64y60", "052m38x63y60", "052m38x64y61", "052m38x63y61"]


def mjy_sr_to_mu_ab(intensity_mjy_sr: np.ndarray) -> np.ndarray:
    """Convert surface brightness (MJy/sr) to AB mag/arcsec^2."""
    f_jy = np.asarray(intensity_mjy_sr, dtype=np.float64) * MJY_SR_TO_JY_ARCSEC2
    return -2.5 * np.log10(np.maximum(f_jy, 1e-30) / 3631.0)


def flux_mjy_sr_px_to_abmag(flux_sum: np.ndarray, pixel_scale_arcsec: float) -> np.ndarray:
    """Convert summed pixel intensity (MJy/sr * pixels) to AB magnitude."""
    f_jy = np.asarray(flux_sum, dtype=np.float64) * MJY_SR_TO_JY_ARCSEC2 * (pixel_scale_arcsec**2)
    out = np.full_like(f_jy, np.nan)
    pos = np.isfinite(f_jy) & (f_jy > 0.0)
    out[pos] = -2.5 * np.log10(f_jy[pos] / 3631.0)
    return out


def build_centered_2x2_mosaic() -> dict[str, object]:
    """Stitch the 4 adjacent 052m38 skycells into a zero-resampling 3600x3600 NGC 1316 cutout."""
    ref_path = DL_ROOT / "L3" / f"{BAND_SPECS[2][1].format(sc='052m38x64y60')}_coadd.asdf"
    coord_1316 = SkyCoord(ra=NGC1316_RA * u.deg, dec=NGC1316_DEC * u.deg, frame="icrs")

    with rdm.open(ref_path) as dm_ref:
        ref_wcs = dm_ref.meta.wcs
        ref_wcs.bounding_box = None
        px_scale = float(dm_ref.meta.wcsinfo.pixel_scale) * 3600.0
        cx_ref, cy_ref = ref_wcs.world_to_pixel(coord_1316)
        cx_ref, cy_ref = float(cx_ref), float(cy_ref)

    # Cutout origin in reference-skycell (x64y60) pixel coordinates
    half = MOSAIC_SIZE // 2
    x0_ref = int(round(cx_ref)) - half
    y0_ref = int(round(cy_ref)) - half

    # Determine exact integer pixel offsets for each skycell relative to x64y60
    offsets: dict[str, tuple[int, int]] = {}
    max_subpx = 0.0
    for sc in CORNER_SKYCELLS:
        p = DL_ROOT / "L3" / f"{BAND_SPECS[2][1].format(sc=sc)}_coadd.asdf"
        with rdm.open(p) as dm:
            sky00 = dm.meta.wcs.pixel_to_world(0.0, 0.0)
            ox, oy = ref_wcs.world_to_pixel(sky00)
            ix, iy = int(round(float(ox))), int(round(float(oy)))
            max_subpx = max(max_subpx, abs(float(ox) - ix), abs(float(oy) - iy))
            offsets[sc] = (ix, iy)
    print(f"  2x2 skycell integer offsets (max sub-px err = {max_subpx:.5f} px): {offsets}")
    if max_subpx > 0.02:
        raise RuntimeError(f"Non-integer skycell offset detected: {max_subpx:.4f} px")

    # Verify inter-band WCS alignment across all 4 bands on x64y60
    max_band_diff_mas = 0.0
    test_x = np.array([500.0, 2500.0, 4500.0])
    test_y = np.array([500.0, 2500.0, 4500.0])
    ref_sky = ref_wcs.pixel_to_world(test_x, test_y)

    images: dict[str, np.ndarray] = {}
    weights: dict[str, np.ndarray] = {}
    errors: dict[str, np.ndarray] = {}
    bad_masks: dict[str, np.ndarray] = {}

    for band, tmpl, _col in BAND_SPECS:
        num = np.zeros((MOSAIC_SIZE, MOSAIC_SIZE), dtype=np.float64)
        den = np.zeros((MOSAIC_SIZE, MOSAIC_SIZE), dtype=np.float64)
        err_num = np.zeros((MOSAIC_SIZE, MOSAIC_SIZE), dtype=np.float64)
        for sc in CORNER_SKYCELLS:
            p = DL_ROOT / "L3" / f"{tmpl.format(sc=sc)}_coadd.asdf"
            ox, oy = offsets[sc]
            with rdm.open(p) as dm:
                if sc == "052m38x64y60":
                    sky_b = dm.meta.wcs.pixel_to_world(test_x, test_y)
                    max_band_diff_mas = max(
                        max_band_diff_mas, float(np.max(sky_b.separation(ref_sky).mas))
                    )
                ny, nx = dm.data.shape
                # Compute overlapping region in cutout coordinates
                dst_x0 = max(0, ox - x0_ref)
                dst_x1 = min(MOSAIC_SIZE, ox + nx - x0_ref)
                dst_y0 = max(0, oy - y0_ref)
                dst_y1 = min(MOSAIC_SIZE, oy + ny - y0_ref)
                if dst_x1 <= dst_x0 or dst_y1 <= dst_y0:
                    continue
                src_x0 = dst_x0 + x0_ref - ox
                src_x1 = dst_x1 + x0_ref - ox
                src_y0 = dst_y0 + y0_ref - oy
                src_y1 = dst_y1 + y0_ref - oy

                sub_d = np.asarray(dm.data[src_y0:src_y1, src_x0:src_x1], dtype=np.float64)
                sub_w = np.asarray(dm.weight[src_y0:src_y1, src_x0:src_x1], dtype=np.float64)
                sub_e = np.asarray(dm.err[src_y0:src_y1, src_x0:src_x1], dtype=np.float64)
                good = np.isfinite(sub_d) & np.isfinite(sub_w) & (sub_w > 0.0)
                w_use = np.where(good, sub_w, 0.0)
                num[dst_y0:dst_y1, dst_x0:dst_x1] += np.where(good, sub_d * w_use, 0.0)
                den[dst_y0:dst_y1, dst_x0:dst_x1] += w_use
                e_good = good & np.isfinite(sub_e) & (sub_e > 0.0)
                err_num[dst_y0:dst_y1, dst_x0:dst_x1] += np.where(e_good, (sub_e * w_use) ** 2, 0.0)

        bad = den <= 0.0
        img = np.where(bad, 0.0, num / np.maximum(den, 1e-30))
        err = np.where(bad, np.nan, np.sqrt(err_num) / np.maximum(den, 1e-30))
        images[band] = img
        weights[band] = den
        errors[band] = err
        bad_masks[band] = bad
        print(
            f"  Built {band} 3600x3600 mosaic: bad_px={int(bad.sum())} "
            f"({100.0 * bad.mean():.3f}%), median={float(np.median(img[~bad])):.3f} MJy/sr"
        )

    # Locate exact F158 brightness peak near center (within +-40 px)
    c_win = 40
    sub_c = images["F146"][half - c_win : half + c_win, half - c_win : half + c_win]
    py, px = np.unravel_index(np.nanargmax(sub_c), sub_c.shape)
    x_nuc = float(half - c_win + px)
    y_nuc = float(half - c_win + py)
    print(
        f"  Max inter-band WCS diff = {max_band_diff_mas:.4f} mas; "
        f"F146 nucleus = ({x_nuc}, {y_nuc})"
    )

    return {
        "images": images,
        "weights": weights,
        "errors": errors,
        "bad_masks": bad_masks,
        "ref_wcs": ref_wcs,
        "x0_ref": x0_ref,
        "y0_ref": y0_ref,
        "pixel_scale": px_scale,
        "x_nuc": x_nuc,
        "y_nuc": y_nuc,
        "max_band_diff_mas": max_band_diff_mas,
    }


def make_compact_source_mask(
    img_f158: np.ndarray, bad_f158: np.ndarray, x_nuc: float, y_nuc: float
) -> np.ndarray:
    """Create a mask of bright foreground stars & compact sources sparing the central nucleus."""
    # Unsharp mask via large Gaussian smoothing (sigma=12 px = 0.66")
    smooth = gaussian_filter(img_f158, sigma=12.0)
    high = img_f158 - smooth
    # Local robust noise scale via downsampled median absolute deviation
    abs_high = np.abs(high)
    local_mad = 1.4826 * gaussian_filter(abs_high, sigma=25.0)
    local_mad = np.maximum(local_mad, float(np.percentile(local_mad[~bad_f158], 10)))

    # Mask compact > 6 sigma positive excursions (stars, GCs, background galaxies)
    det = (~bad_f158) & (high > 6.0 * local_mad)
    bright = (~bad_f158) & (high > 30.0 * local_mad)
    mask = binary_dilation(det, iterations=4) | binary_dilation(bright, iterations=12)

    # Never mask the central galaxy core (R < 35 px = 1.9")
    yy, xx = np.mgrid[0 : img_f158.shape[0], 0 : img_f158.shape[1]]
    rr = np.hypot(xx - x_nuc, yy - y_nuc)
    mask[rr < 35.0] = False
    return mask


def warmup_isoster_jit() -> tuple[float, float]:
    """Run tiny synthetic single- and multi-band fits to separate Numba JIT time from benchmarks."""
    yy, xx = np.mgrid[0:120, 0:120]
    r = np.hypot((xx - 60.0) / 1.0, (yy - 60.0) / 0.8) + 1.0
    syn = 100.0 * np.exp(-((r / 15.0) ** 0.5)) + 0.05 * np.random.default_rng(42).normal(
        size=(120, 120)
    )
    cfg1 = IsosterConfig(
        x0=60.0,
        y0=60.0,
        eps=0.2,
        pa=0.0,
        sma0=10.0,
        minsma=4.0,
        maxsma=40.0,
        astep=0.25,
        use_eccentric_anomaly=True,
        harmonic_orders=[3, 4],
        integrator="mean",
        sclip=3.0,
        nclip=1,
        lsb_auto_lock=True,
        lsb_auto_lock_integrator="mean",
    )
    t0 = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _ = isoster.fit_image(syn, None, cfg1)
    t_jit1 = time.perf_counter() - t0

    cfg_mb = IsosterConfigMB(
        bands=["A", "B"],
        reference_band="A",
        x0=60.0,
        y0=60.0,
        eps=0.2,
        pa=0.0,
        sma0=10.0,
        minsma=4.0,
        maxsma=40.0,
        astep=0.25,
        use_eccentric_anomaly=True,
        harmonic_orders=[3, 4],
        integrator="mean",
        sclip=3.0,
        nclip=1,
        lsb_auto_lock=True,
        lsb_auto_lock_integrator="mean",
        loose_validity=True,
    )
    t0 = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _ = fit_image_multiband([syn, syn * 0.8], config=cfg_mb)
    t_jit_mb = time.perf_counter() - t0
    return t_jit1, t_jit_mb


def evaluate_residual_zones(
    img: np.ndarray,
    model: np.ndarray,
    mask: np.ndarray,
    x_nuc: float,
    y_nuc: float,
    px_scale: float,
) -> dict[str, float]:
    """Compute fractional residual MAD and median bias across inner, mid, and outer radial zones."""
    resid = img - model
    yy, xx = np.mgrid[0 : img.shape[0], 0 : img.shape[1]]
    rr_arcsec = np.hypot(xx - x_nuc, yy - y_nuc) * px_scale
    valid = (~mask) & np.isfinite(resid) & np.isfinite(model) & (model > 0.0)

    out: dict[str, float] = {}
    for label, r_lo, r_hi in [("inner", 2.0, 15.0), ("mid", 15.0, 45.0), ("outer", 45.0, 90.0)]:
        sel = valid & (rr_arcsec >= r_lo) & (rr_arcsec < r_hi)
        if sel.sum() < 100:
            out[f"frac_mad_{label}"] = float("nan")
            out[f"frac_bias_{label}"] = float("nan")
            out[f"abs_mad_{label}"] = float("nan")
            continue
        rv = resid[sel][::2]
        mv = model[sel][::2]
        med_r = float(np.median(rv))
        mad_r = float(1.4826 * np.median(np.abs(rv - med_r)))
        med_m = float(np.median(mv))
        out[f"frac_mad_{label}"] = mad_r / max(med_m, 1e-12)
        out[f"frac_bias_{label}"] = med_r / max(med_m, 1e-12)
        out[f"abs_mad_{label}"] = mad_r
    return out


def build_empirical_epsf_from_residual(
    resid_bgsub: np.ndarray, bad: np.ndarray, x_nuc: float, y_nuc: float, half_box: int = 10
) -> tuple[np.ndarray, float, float]:
    """Build an empirical ePSF and aperture correction from bright isolated stars in residual."""
    ny, nx = resid_bgsub.shape
    _, med, std = sigma_clipped_stats(resid_bgsub[~bad][::8], sigma=3.0, maxiters=3)
    # Use non-deprecated photutils 3.1.1 sharpness_range
    finder = DAOStarFinder(fwhm=3.6, threshold=25.0 * std, sharpness_range=(0.35, 0.95))
    tbl = finder(resid_bgsub - med, mask=bad)
    if tbl is None or len(tbl) < 5:
        raise RuntimeError("Too few stars found in residual map for empirical ePSF.")

    # Select clean, unsaturated, isolated stars away from the bright inner core
    yy_s = np.asarray(tbl["y_centroid"], dtype=float)
    xx_s = np.asarray(tbl["x_centroid"], dtype=float)
    pk = np.asarray(tbl["peak"], dtype=float)
    r_gal = np.hypot(xx_s - x_nuc, yy_s - y_nuc)
    in_bounds = (
        (xx_s > 60)
        & (xx_s < nx - 60)
        & (yy_s > 60)
        & (yy_s < ny - 60)
        & (r_gal > 300.0)
        & (pk > 20.0 * std)
        & (pk < np.percentile(pk, 96))
    )
    cand_idx = np.where(in_bounds)[0]
    # Keep isolated stars (> 20 px from any other candidate)
    isolated = []
    for i in cand_idx:
        d = np.hypot(xx_s[cand_idx] - xx_s[i], yy_s[cand_idx] - yy_s[i])
        d_other = d[d > 0.1]
        if len(d_other) == 0 or np.min(d_other) > 22.0:
            isolated.append(i)
    isolated = sorted(isolated, key=lambda i: pk[i], reverse=True)[:40]

    stars_tbl = Table({"x": xx_s[isolated], "y": yy_s[isolated]})
    nddata = NDData(data=resid_bgsub - med)
    stars = extract_stars(nddata, stars_tbl, size=2 * half_box + 1)
    epsf_builder = EPSFBuilder(oversampling=1, maxiters=5, progress_bar=False)
    epsf_obj, _ = epsf_builder(stars)
    epsf = np.asarray(epsf_obj.data, dtype=np.float64)
    epsf = np.maximum(epsf, 0.0)
    epsf /= np.sum(epsf)

    # Measure empirical aperture correction from r=3.0 px to r=10.0 px on the ePSF
    cy, cx = epsf.shape[0] / 2.0 - 0.5, epsf.shape[1] / 2.0 - 0.5
    ap3 = CircularAperture((cx, cy), r=3.0)
    ap5 = CircularAperture((cx, cy), r=5.0)
    ap10 = CircularAperture((cx, cy), r=10.0)
    f3 = float(aperture_photometry(epsf, ap3)["aperture_sum"][0])
    f5 = float(aperture_photometry(epsf, ap5)["aperture_sum"][0])
    f10 = float(aperture_photometry(epsf, ap10)["aperture_sum"][0])
    apcor_r3_mag = -2.5 * math.log10(f10 / max(f3, 1e-6))
    apcor_r5_mag = -2.5 * math.log10(f10 / max(f5, 1e-6))
    print(
        f"  Empirical residual ePSF built from {len(isolated)} stars: "
        f"apcor(r=3->10px)={apcor_r3_mag:+.3f} mag, apcor(r=5->10px)={apcor_r5_mag:+.3f} mag"
    )
    return epsf, apcor_r3_mag, apcor_r5_mag


def load_vizier_catalog_coords(
    filename: str, ra_col: str, dec_col: str, sexagesimal: bool = False
) -> tuple[Table, SkyCoord]:
    """Load a cached VizieR CSV catalog and return (Table, SkyCoord)."""
    tbl = Table.read(MANIFEST_DIR / filename, format="ascii.csv")
    if sexagesimal:
        coords = SkyCoord(tbl[ra_col], tbl[dec_col], unit=(u.hourangle, u.deg), frame="icrs")
    else:
        coords = SkyCoord(
            np.asarray(tbl[ra_col], dtype=float) * u.deg,
            np.asarray(tbl[dec_col], dtype=float) * u.deg,
            frame="icrs",
        )
    return tbl, coords


def main() -> None:
    apply_roman_plot_style()
    RECORDS_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    print("[1/4] Building zero-resampling 2x2 skycell mosaic (3600x3600) for NGC 1316...")
    mos = build_centered_2x2_mosaic()
    images: dict[str, np.ndarray] = mos["images"]  # type: ignore[assignment]
    bad_masks: dict[str, np.ndarray] = mos["bad_masks"]  # type: ignore[assignment]
    px_scale: float = mos["pixel_scale"]  # type: ignore[assignment]
    x_nuc: float = mos["x_nuc"]  # type: ignore[assignment]
    y_nuc: float = mos["y_nuc"]  # type: ignore[assignment]
    ref_wcs = mos["ref_wcs"]
    x0_ref: int = mos["x0_ref"]  # type: ignore[assignment]
    y0_ref: int = mos["y0_ref"]  # type: ignore[assignment]

    compact_mask = make_compact_source_mask(images["F158"], bad_masks["F158"], x_nuc, y_nuc)
    print(f"  Compact source mask covers {100.0 * compact_mask.mean():.2f}% of mosaic pixels")

    # =========================================================================
    # Part 1: Timed isoster 1.7.0 Single-Band & Simultaneous 4-Band Joint Fits
    # =========================================================================
    print("[2/4] Running isoster 1.7.0 Numba warm-up, single-band, and 4-band joint fits...")
    t_jit1, t_jit_mb = warmup_isoster_jit()
    print(f"  Numba JIT warm-up: single-band={t_jit1:.2f}s, multi-band={t_jit_mb:.2f}s")

    common_kw = {
        "x0": x_nuc,
        "y0": y_nuc,
        "eps": 0.28,
        "pa": 0.85,
        "sma0": 30.0,
        "minsma": 4.0,
        "maxsma": 1720.0,  # 94.6" at 0.05498"/px
        "astep": 0.10,
        "use_eccentric_anomaly": True,
        "harmonic_orders": [3, 4],
        "integrator": "mean",
        "sclip": 3.0,
        "nclip": 2,
        "lsb_auto_lock": True,
        "lsb_auto_lock_integrator": "mean",
    }

    bench_rows: list[dict[str, object]] = []
    sb_results: dict[str, dict] = {}
    sb_models: dict[str, np.ndarray] = {}
    sb_resids: dict[str, np.ndarray] = {}

    bands = [b for b, _, _ in BAND_SPECS]
    per_band_masks = {b: bad_masks[b] | compact_mask for b in bands}

    for band in bands:
        cfg1 = IsosterConfig(**common_kw)
        t0 = time.perf_counter()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res1 = isoster.fit_image(images[band], per_band_masks[band], cfg1)
        t_fit = time.perf_counter() - t0

        t0 = time.perf_counter()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            mod1 = isoster.build_isoster_model(
                images[band].shape,
                res1["isophotes"],
                fill=np.nan,
                use_harmonics=True,
                harmonic_orders=[3, 4],
            )
        t_mod = time.perf_counter() - t0
        sb_results[band] = res1
        sb_models[band] = mod1
        sb_resids[band] = images[band] - mod1

        qa = evaluate_residual_zones(
            images[band], mod1, per_band_masks[band], x_nuc, y_nuc, px_scale
        )
        smas = [r["sma"] for r in res1["isophotes"]]
        print(
            f"  [Single-band {band}] fit={t_fit:.3f}s, model={t_mod:.3f}s, "
            f"n_iso={len(smas)}, sma=[{min(smas):.1f}..{max(smas):.1f}], "
            f"frac_MAD(in/mid/out)={100 * qa['frac_mad_inner']:.2f}%/"
            f"{100 * qa['frac_mad_mid']:.2f}%/{100 * qa['frac_mad_outer']:.2f}%"
        )
        bench_rows.append(
            {
                "mode": "single_band",
                "band": band,
                "image_size_px": MOSAIC_SIZE,
                "pixel_scale_arcsec": round(px_scale, 6),
                "fit_time_s": round(t_fit, 4),
                "model_time_s": round(t_mod, 4),
                "n_isophotes": len(smas),
                "sma_min_arcsec": round(min(smas) * px_scale, 3),
                "sma_max_arcsec": round(max(smas) * px_scale, 2),
                "frac_mad_inner_pct": round(100.0 * qa["frac_mad_inner"], 3),
                "frac_mad_mid_pct": round(100.0 * qa["frac_mad_mid"], 3),
                "frac_mad_outer_pct": round(100.0 * qa["frac_mad_outer"], 3),
                "frac_bias_mid_pct": round(100.0 * qa["frac_bias_mid"], 3),
                "abs_mad_mid_mjy_sr": round(qa["abs_mad_mid"], 4),
            }
        )

    # Simultaneous 4-band joint fit (F062 + F146 + F158 + F213)
    cfg_mb = IsosterConfigMB(
        bands=bands,
        reference_band="F158",
        band_noise_normalization=True,
        multiband_higher_harmonics="independent",
        loose_validity=True,
        **common_kw,
    )
    t0 = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res_mb = fit_image_multiband(
            [images[b] for b in bands],
            masks=[per_band_masks[b] for b in bands],
            config=cfg_mb,
        )
    t_fit_mb = time.perf_counter() - t0
    print(
        f"  [4-band Joint MB] fit={t_fit_mb:.3f}s, n_iso={len(res_mb['isophotes'])}, "
        f"noise_sources={res_mb.get('band_noise_sources')}"
    )

    per_band_mb = _isophotes_to_per_band_singleband_lists(res_mb["isophotes"], bands, [3, 4])
    mb_models: dict[str, np.ndarray] = {}
    mb_resids: dict[str, np.ndarray] = {}
    t_mod_mb_total = 0.0
    for band in bands:
        t0 = time.perf_counter()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            mod_b = isoster.build_isoster_model(
                images[band].shape,
                per_band_mb[band],
                fill=np.nan,
                use_harmonics=True,
                harmonic_orders=[3, 4],
            )
        t_mod_b = time.perf_counter() - t0
        t_mod_mb_total += t_mod_b
        mb_models[band] = mod_b
        mb_resids[band] = images[band] - mod_b
        qa = evaluate_residual_zones(
            images[band], mod_b, per_band_masks[band], x_nuc, y_nuc, px_scale
        )
        smas = [r["sma"] for r in per_band_mb[band]]
        print(
            f"    -> MB model {band}: {t_mod_b:.3f}s, "
            f"frac_MAD(in/mid/out)={100 * qa['frac_mad_inner']:.2f}%/"
            f"{100 * qa['frac_mad_mid']:.2f}%/{100 * qa['frac_mad_outer']:.2f}%"
        )
        bench_rows.append(
            {
                "mode": "multiband_4band_joint",
                "band": band,
                "image_size_px": MOSAIC_SIZE,
                "pixel_scale_arcsec": round(px_scale, 6),
                "fit_time_s": round(t_fit_mb, 4),
                "model_time_s": round(t_mod_b, 4),
                "n_isophotes": len(smas),
                "sma_min_arcsec": round(min(smas) * px_scale, 3),
                "sma_max_arcsec": round(max(smas) * px_scale, 2),
                "frac_mad_inner_pct": round(100.0 * qa["frac_mad_inner"], 3),
                "frac_mad_mid_pct": round(100.0 * qa["frac_mad_mid"], 3),
                "frac_mad_outer_pct": round(100.0 * qa["frac_mad_outer"], 3),
                "frac_bias_mid_pct": round(100.0 * qa["frac_bias_mid"], 3),
                "abs_mad_mid_mjy_sr": round(qa["abs_mad_mid"], 4),
            }
        )

    # Also benchmark 3-band dust-free NIR joint fit (F146 + F158 + F213) + forced F062
    nir_bands = ["F146", "F158", "F213"]
    cfg_nir = IsosterConfigMB(
        bands=nir_bands,
        reference_band="F158",
        band_noise_normalization=True,
        multiband_higher_harmonics="independent",
        loose_validity=True,
        **common_kw,
    )
    t0 = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res_nir = fit_image_multiband(
            [images[b] for b in nir_bands],
            masks=[per_band_masks[b] for b in nir_bands],
            config=cfg_nir,
        )
    t_fit_nir = time.perf_counter() - t0
    per_band_nir = _isophotes_to_per_band_singleband_lists(res_nir["isophotes"], nir_bands, [3, 4])
    cfg_f062_forced = IsosterConfig(**common_kw)
    t0 = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res_f062_forced = isoster.fit_image(
            images["F062"],
            per_band_masks["F062"],
            cfg_f062_forced,
            template=per_band_nir["F158"],
        )
    t_f062_forced = time.perf_counter() - t0
    print(
        f"  [3-band NIR Joint MB] fit={t_fit_nir:.3f}s, n_iso={len(res_nir['isophotes'])}; "
        f"forced F062={t_f062_forced:.3f}s"
    )
    best_models: dict[str, np.ndarray] = {}
    best_resids: dict[str, np.ndarray] = {}
    for band in bands:
        iso_list = res_f062_forced["isophotes"] if band == "F062" else per_band_nir[band]
        t0 = time.perf_counter()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            mod_b = isoster.build_isoster_model(
                images[band].shape,
                iso_list,
                fill=np.nan,
                use_harmonics=True,
                harmonic_orders=[3, 4],
            )
        t_mod_b = time.perf_counter() - t0
        best_models[band] = mod_b
        best_resids[band] = images[band] - mod_b
        qa = evaluate_residual_zones(
            images[band], mod_b, per_band_masks[band], x_nuc, y_nuc, px_scale
        )
        smas = [r["sma"] for r in iso_list]
        print(
            f"    -> NIR-MB{'+forced' if band == 'F062' else ''} model {band}: {t_mod_b:.3f}s, "
            f"frac_MAD(in/mid/out)={100 * qa['frac_mad_inner']:.2f}%/"
            f"{100 * qa['frac_mad_mid']:.2f}%/{100 * qa['frac_mad_outer']:.2f}%"
        )
        bench_rows.append(
            {
                "mode": "multiband_3band_nir_plus_forced_f062",
                "band": band,
                "image_size_px": MOSAIC_SIZE,
                "pixel_scale_arcsec": round(px_scale, 6),
                "fit_time_s": round(t_f062_forced if band == "F062" else t_fit_nir, 4),
                "model_time_s": round(t_mod_b, 4),
                "n_isophotes": len(smas),
                "sma_min_arcsec": round(min(smas) * px_scale, 3),
                "sma_max_arcsec": round(max(smas) * px_scale, 2),
                "frac_mad_inner_pct": round(100.0 * qa["frac_mad_inner"], 3),
                "frac_mad_mid_pct": round(100.0 * qa["frac_mad_mid"], 3),
                "frac_mad_outer_pct": round(100.0 * qa["frac_mad_outer"], 3),
                "frac_bias_mid_pct": round(100.0 * qa["frac_bias_mid"], 3),
                "abs_mad_mid_mjy_sr": round(qa["abs_mad_mid"], 4),
            }
        )

    # Save benchmark CSV
    bench_csv = RECORDS_DIR / "stage2_ngc1316_isoster_benchmark.csv"
    with bench_csv.open("w", newline="", encoding="utf-8") as fh:
        fh.write(
            f"# generated_by=scripts/demo_ngc1316_isoster_and_gcs.py date=2026-12-09 "
            f"isoster={isoster.__version__} jit_sb_s={t_jit1:.2f} jit_mb_s={t_jit_mb:.2f}\n"
        )
        writer = csv.DictWriter(fh, fieldnames=list(bench_rows[0].keys()))
        writer.writeheader()
        writer.writerows(bench_rows)
    print(f"  Wrote {bench_csv} ({len(bench_rows)} rows)")

    # Plot Figure A: isoster 2-D residuals + 1-D multi-band profiles & geometry comparison
    def downsample4(arr: np.ndarray) -> np.ndarray:
        h4 = (arr.shape[0] // 4) * 4
        w4 = (arr.shape[1] // 4) * 4
        return np.nanmedian(arr[:h4, :w4].reshape(h4 // 4, 4, w4 // 4, 4), axis=(1, 3))

    fig = plt.figure(figsize=(11.6, 7.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.05, 1.0])

    # Top row: F062, F158, F213 best (NIR-MB + forced F062) 2-D residuals (3.30' x 3.30')
    cmap_res = cmc.vik.copy()
    cmap_res.set_bad("#F0F0F0")
    for idx, (b, b_lbl, vlim) in enumerate(
        [
            ("F062", r"$F062$ ($R$)", 2.2),
            ("F158", r"$F158$ ($H$)", 4.5),
            ("F213", r"$F213$ ($K_s$)", 4.5),
        ]
    ):
        ax = fig.add_subplot(gs[0, idx])
        res_ds = downsample4(best_resids[b])
        ax.imshow(
            np.arcsinh(res_ds / (0.18 * vlim)),
            origin="lower",
            cmap=cmap_res,
            vmin=-2.6,
            vmax=2.6,
        )
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(rf"NIR-MB residual — {b_lbl} ($3.3' \times 3.3'$)")
        add_scale_bar(
            ax,
            pixel_scale_arcsec=px_scale * 4.0,
            length_arcsec=30.0,
            label=r"$30''$ ($2.9\,\mathrm{kpc}$)",
            color="black",
            box_alpha=0.25,
        )

    # Bottom-left: 1-D multi-band SB profiles (NIR-MB + forced F062, no sky subtraction)
    ax_sb = fig.add_subplot(gs[1, 0])
    for band, _tmpl, col in BAND_SPECS:
        rows_b = res_f062_forced["isophotes"] if band == "F062" else per_band_nir[band]
        sma_a = np.array([r["sma"] * px_scale for r in rows_b])
        intens = np.array([r["intens"] for r in rows_b])
        ok = np.isfinite(intens) & (intens > 0.0)
        ax_sb.plot(
            sma_a[ok] ** 0.25,
            mjy_sr_to_mu_ab(intens[ok]),
            color=col,
            lw=1.7,
            label=rf"\texttt{{{band}}}",
        )
    ax_sb.invert_yaxis()
    ax_sb.set_xlabel(r"$R^{1/4}$ ($\mathrm{arcsec}^{1/4}$)")
    ax_sb.set_ylabel(r"$\mu_{\mathrm{AB}}$ ($\mathrm{mag\,arcsec^{-2}}$, raw sky)")
    ax_sb.set_title(r"Multi-band \texttt{isoster} profiles")
    ax_sb.legend(loc="upper right", ncol=2, fontsize=8.5)

    # Bottom-middle: Geometry comparison (Single F062 vs 4-band MB vs 3-band NIR MB)
    ax_geo = fig.add_subplot(gs[1, 1])
    for lbl, rows_g, col, ls, lw in [
        (r"Single $F062$ (dusty)", sb_results["F062"]["isophotes"], "#0072B2", "--", 1.3),
        (r"4-band Joint MB", res_mb["isophotes"], "#009E73", "-.", 1.4),
        (r"3-band NIR MB", res_nir["isophotes"], "black", "-", 1.8),
    ]:
        sma_g = np.array([r["sma"] * px_scale for r in rows_g])
        eps_g = np.array([r["eps"] for r in rows_g])
        ax_geo.plot(sma_g, eps_g, color=col, ls=ls, lw=lw, label=lbl)
    ax_geo.set_xscale("log")
    ax_geo.set_xlim(0.3, 105.0)
    ax_geo.set_ylim(0.05, 0.45)
    ax_geo.set_xlabel(r"Semi-major axis $R$ (arcsec)")
    ax_geo.set_ylabel(r"Ellipticity $\varepsilon = 1 - b/a$")
    ax_geo.set_title(r"Geometry stability: single vs. joint MB")
    ax_geo.legend(loc="lower right", fontsize=8.0)

    # Bottom-right: Radial fractional residual RMS (Single vs 4-band MB vs 3-band NIR MB)
    ax_rms = fig.add_subplot(gs[1, 2])
    r_bins = np.geomspace(2.0, 92.0, 18)
    r_mid = np.sqrt(r_bins[:-1] * r_bins[1:])
    yy, xx = np.mgrid[0:MOSAIC_SIZE, 0:MOSAIC_SIZE]
    rr_arcsec = np.hypot(xx - x_nuc, yy - y_nuc) * px_scale
    for lbl, img_b, mod_b, m_b, col, ls in [
        (
            r"$F062$ single-band",
            images["F062"],
            sb_models["F062"],
            per_band_masks["F062"],
            "#0072B2",
            "--",
        ),
        (
            r"$F062$ forced (NIR-MB)",
            images["F062"],
            best_models["F062"],
            per_band_masks["F062"],
            "#0072B2",
            "-",
        ),
        (
            r"$F158$ 4-band MB",
            images["F158"],
            mb_models["F158"],
            per_band_masks["F158"],
            "#009E73",
            "-.",
        ),
        (
            r"$F158$ 3-band NIR MB",
            images["F158"],
            best_models["F158"],
            per_band_masks["F158"],
            "#D55E00",
            "-",
        ),
    ]:
        res_b = img_b - mod_b
        frac_curve = np.full_like(r_mid, np.nan)
        for k in range(len(r_mid)):
            sel = (
                (~m_b)
                & (rr_arcsec >= r_bins[k])
                & (rr_arcsec < r_bins[k + 1])
                & np.isfinite(mod_b)
                & (mod_b > 0)
            )
            if sel.sum() > 80:
                rv = res_b[sel][::2]
                med_r = float(np.median(rv))
                mad_r = float(1.4826 * np.median(np.abs(rv - med_r)))
                frac_curve[k] = 100.0 * mad_r / float(np.median(mod_b[sel][::2]))
        ax_rms.plot(r_mid, frac_curve, color=col, ls=ls, lw=1.5, label=lbl)
    ax_rms.set_xscale("log")
    ax_rms.set_xlim(2.0, 95.0)
    ax_rms.set_xticks([2, 5, 10, 20, 50, 90])
    ax_rms.xaxis.set_major_formatter(mticker.ScalarFormatter())
    ax_rms.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax_rms.set_ylim(0.0, 12.0)
    ax_rms.set_xlabel(r"Radius $R$ (arcsec)")
    ax_rms.set_ylabel(r"Fractional residual $\mathrm{MAD}/\mathrm{model}$ (\%)")
    ax_rms.set_title(r"2-D residual accuracy across radius")
    ax_rms.legend(loc="upper right", fontsize=7.8)

    fig.savefig(FIG_DIR / "demo_ngc1316_isoster_multiband.png")
    plt.close(fig)
    print("  Saved figures/stage2/demo_ngc1316_isoster_multiband.png")

    # =========================================================================
    # Part 2: Residual-Map Detection + ePSF/Aperture Photometry + VizieR GCs
    # =========================================================================
    print("[3/4] Detecting compact sources on best (NIR-MB) residual maps + ePSF photometry...")
    # Remove smooth residual shells/ripples via 64-px (3.5") 2-D median background mesh
    sigma_clip = SigmaClip(sigma=3.0, maxiters=3)
    bkg_est = MedianBackground()
    res_clean: dict[str, np.ndarray] = {}
    res_rms: dict[str, np.ndarray] = {}
    res_bad: dict[str, np.ndarray] = {}
    for band in bands:
        b_mask = bad_masks[band] | (~np.isfinite(best_resids[band]))
        res_fill = np.where(b_mask, 0.0, best_resids[band])
        bkg = Background2D(
            res_fill,
            box_size=(64, 64),
            filter_size=(5, 5),
            mask=b_mask,
            sigma_clip=sigma_clip,
            bkg_estimator=bkg_est,
        )
        res_clean[band] = np.where(b_mask, np.nan, best_resids[band] - bkg.background)
        res_rms[band] = bkg.background_rms
        res_bad[band] = b_mask

    # Build empirical ePSFs for F158 and F062 directly from isolated stars in residual maps
    epsf_158, apcor3_158, _ = build_empirical_epsf_from_residual(
        np.nan_to_num(res_clean["F158"], nan=0.0), res_bad["F158"], x_nuc, y_nuc, half_box=10
    )
    epsf_062, apcor3_062, _ = build_empirical_epsf_from_residual(
        np.nan_to_num(res_clean["F062"], nan=0.0), res_bad["F062"], x_nuc, y_nuc, half_box=10
    )
    _, apcor3_146, _ = build_empirical_epsf_from_residual(
        np.nan_to_num(res_clean["F146"], nan=0.0), res_bad["F146"], x_nuc, y_nuc, half_box=10
    )
    _, apcor3_213, _ = build_empirical_epsf_from_residual(
        np.nan_to_num(res_clean["F213"], nan=0.0), res_bad["F213"], x_nuc, y_nuc, half_box=10
    )
    apcor3 = {"F062": apcor3_062, "F146": apcor3_146, "F158": apcor3_158, "F213": apcor3_213}

    # Detect on F158 SNR map (normalized by local background RMS so inner core & outer halo
    # share an exact S/N threshold!)
    snr_f158 = np.nan_to_num(res_clean["F158"], nan=0.0) / np.maximum(res_rms["F158"], 1e-6)
    det_mask = binary_dilation(res_bad["F158"], iterations=14)
    det_mask[rr_arcsec < 1.5] = True  # exclude saturated nucleus
    det_mask[:20, :] = True
    det_mask[-20:, :] = True
    det_mask[:, :20] = True
    det_mask[:, -20:] = True

    finder = DAOStarFinder(
        fwhm=3.6,
        threshold=4.0,
        sharpness_range=(0.2, 1.2),
        roundness_range=(-0.8, 0.8),
    )
    det_tbl = finder(snr_f158, mask=det_mask)
    if det_tbl is None:
        raise RuntimeError("No sources detected on F158 residual map!")
    det_x = np.asarray(det_tbl["x_centroid"], dtype=float)
    det_y = np.asarray(det_tbl["y_centroid"], dtype=float)
    det_sharp = np.asarray(det_tbl["sharpness"], dtype=float)
    n_det = len(det_x)
    print(f"  DAOStarFinder on F158 residual map: {n_det} sources (S/N_peak >= 4.0)")

    # Convert mosaic pixel coordinates -> exact ICRS (RA, Dec) via ref_wcs
    det_sky = ref_wcs.pixel_to_world(det_x + x0_ref, det_y + y0_ref)
    det_ra = det_sky.ra.deg
    det_dec = det_sky.dec.deg
    det_r_gal = np.hypot(det_x - x_nuc, det_y - y_nuc) * px_scale

    # Matched multi-band aperture photometry (r=2.5, 3.0, 5.5 px + local annulus 8..12 px)
    positions = np.column_stack([det_x, det_y])
    ap25 = CircularAperture(positions, r=2.5)
    ap30 = CircularAperture(positions, r=3.0)
    ap55 = CircularAperture(positions, r=5.5)
    ann = CircularAnnulus(positions, r_in=8.0, r_out=12.0)

    mag_ap3: dict[str, np.ndarray] = {}
    snr_ap3: dict[str, np.ndarray] = {}
    conc_158 = np.full(n_det, np.nan)
    for band in bands:
        ann_stats = ApertureStats(res_clean[band], ann, sigma_clip=sigma_clip)
        local_bkg = np.nan_to_num(ann_stats.median, nan=0.0)
        ph3 = aperture_photometry(res_clean[band], ap30)
        f3 = np.asarray(ph3["aperture_sum"], dtype=float) - local_bkg * ap30.area
        # Empirical local noise per aperture (using background RMS map)
        ph_rms = aperture_photometry(res_rms[band] ** 2, ap30)
        # Note: multiply formal sqrt(sum rms^2) by ~2.3 for L3 0.055" Drizzle correlation at r=3px
        f3_err = 2.3 * np.sqrt(np.maximum(np.asarray(ph_rms["aperture_sum"], dtype=float), 1e-18))
        mag_ap3[band] = flux_mjy_sr_px_to_abmag(f3, px_scale) + apcor3[band]
        snr_ap3[band] = f3 / np.maximum(f3_err, 1e-12)
        if band == "F158":
            ph25 = aperture_photometry(res_clean[band], ap25)
            ph55 = aperture_photometry(res_clean[band], ap55)
            f25 = np.asarray(ph25["aperture_sum"], dtype=float) - local_bkg * ap25.area
            f55 = np.asarray(ph55["aperture_sum"], dtype=float) - local_bkg * ap55.area
            conc_158 = flux_mjy_sr_px_to_abmag(f25, px_scale) - flux_mjy_sr_px_to_abmag(
                f55, px_scale
            )

    # Fast exact optimal linear empirical-ePSF flux fit on F158 & F062 (13x13 core of 21x21 ePSF)
    def fit_linear_epsf_mag(
        img_sub: np.ndarray,
        rms_map: np.ndarray,
        epsf_full: np.ndarray,
        xs: np.ndarray,
        ys: np.ndarray,
    ) -> np.ndarray:
        half_k = 6
        c0 = epsf_full.shape[0] // 2
        kern = epsf_full[c0 - half_k : c0 + half_k + 1, c0 - half_k : c0 + half_k + 1]
        flux_out = np.full(len(xs), np.nan)
        for i, (xv, yv) in enumerate(zip(xs, ys, strict=True)):
            ix, iy = int(round(xv)), int(round(yv))
            stamp = img_sub[iy - half_k : iy + half_k + 1, ix - half_k : ix + half_k + 1]
            sig = rms_map[iy - half_k : iy + half_k + 1, ix - half_k : ix + half_k + 1]
            if stamp.shape != kern.shape:
                continue
            w = 1.0 / np.maximum(sig**2, 1e-12)
            border = np.concatenate([stamp[0, :], stamp[-1, :], stamp[1:-1, 0], stamp[1:-1, -1]])
            st = stamp - float(np.nanmedian(border))
            num_f = float(np.nansum(st * kern * w))
            den_f = float(np.nansum((kern**2) * w))
            if den_f > 0:
                flux_out[i] = num_f / den_f
        return flux_mjy_sr_px_to_abmag(flux_out, px_scale)

    mag_psf_158 = fit_linear_epsf_mag(res_clean["F158"], res_rms["F158"], epsf_158, det_x, det_y)
    mag_psf_062 = fit_linear_epsf_mag(res_clean["F062"], res_rms["F062"], epsf_062, det_x, det_y)

    # Check consistency between ePSF mag and aperture-corrected r=3px mag on bright stars
    bright_ok = np.isfinite(mag_psf_158) & np.isfinite(mag_ap3["F158"]) & (mag_ap3["F158"] < 22.0)
    psf_ap_diff = float(np.nanmedian(mag_psf_158[bright_ok] - mag_ap3["F158"][bright_ok]))
    psf_ap_mad = float(
        1.4826
        * np.nanmedian(np.abs((mag_psf_158[bright_ok] - mag_ap3["F158"][bright_ok]) - psf_ap_diff))
    )
    print(
        f"  F158 ePSF vs. apcor(r=3px) bright offset = {psf_ap_diff:+.3f} +- {psf_ap_mad:.3f} mag"
    )

    # =========================================================================
    # Part 3: Cross-Match Against 4 VizieR Published GC Catalogs + L4 Catalog
    # =========================================================================
    print(
        "[4/4] Cross-matching residual detections against 4 VizieR catalogs & Roman L4 catalog..."
    )
    viz_specs = [
        ("ACSFCS_Jordan2015", "vizier_ngc1316_acsfcs_jordan2015.csv", "RAJ2000", "DEJ2000", False),
        ("Goudfrooij2012", "vizier_ngc1316_goudfrooij2012.csv", "RAJ2000", "DEJ2000", False),
        ("Sesto2016_GMOS", "vizier_ngc1316_sesto2016.csv", "RAJ2000", "DEJ2000", True),
        ("Richtler2012", "vizier_ngc1316_richtler2012.csv", "RAJ2000", "DEJ2000", True),
    ]

    xmatch_rows: list[dict[str, object]] = []
    matched_flags: dict[str, np.ndarray] = {}
    acsfcs_match_info: dict[str, np.ndarray] = {}

    # Also load Roman L4 SourceCatalog on x64y60 for apples-to-apples quadrant comparison
    cat_l4 = pq.read_table(
        DL_ROOT / "L4" / "r01060_p_v01001001003001_052m38x64y60_f158_cat.parquet"
    )
    l4_ra = cat_l4["ra_centroid"].to_numpy()
    l4_dec = cat_l4["dec_centroid"].to_numpy()
    l4_ok = np.isfinite(l4_ra) & np.isfinite(l4_dec)
    l4_sky = SkyCoord(ra=l4_ra[l4_ok] * u.deg, dec=l4_dec[l4_ok] * u.deg)

    for cat_name, fname, ra_c, dec_c, is_sex in viz_specs:
        vtbl, vsky = load_vizier_catalog_coords(fname, ra_c, dec_c, sexagesimal=is_sex)

        # Solve pre-Gaia catalog -> Gaia-aligned Roman bulk astrometric tie (2D histogram peak)
        idx_pre, sep_pre, _ = match_coordinates_sky(vsky, det_sky)
        near = sep_pre < 2.5 * u.arcsec
        dra_all = ((det_sky[idx_pre[near]].ra - vsky[near].ra) * np.cos(vsky[near].dec)).arcsec
        ddec_all = (det_sky[idx_pre[near]].dec - vsky[near].dec).arcsec
        h2d, xe, ye = np.histogram2d(dra_all, ddec_all, bins=np.linspace(-2.0, 2.0, 81))
        ix_p, iy_p = np.unravel_index(np.argmax(h2d), h2d.shape)
        ox0, oy0 = 0.5 * (xe[ix_p] + xe[ix_p + 1]), 0.5 * (ye[iy_p] + ye[iy_p + 1])
        tight = np.hypot(dra_all - ox0, ddec_all - oy0) < 0.25
        dra_shift = float(np.median(dra_all[tight])) if tight.sum() >= 5 else 0.0
        ddec_shift = float(np.median(ddec_all[tight])) if tight.sum() >= 5 else 0.0

        # Apply bulk Gaia astrometric tie to catalog coordinates
        vsky_tied = SkyCoord(
            ra=vsky.ra + (dra_shift / np.cos(vsky.dec.rad)) * u.arcsec,
            dec=vsky.dec + ddec_shift * u.arcsec,
            frame="icrs",
        )

        # Restrict published catalog to cleanly fitted isoster ellipse inside mosaic (R >= 1.5")
        vx, vy = ref_wcs.world_to_pixel(vsky_tied)
        vx = np.asarray(vx, dtype=float) - x0_ref
        vy = np.asarray(vy, dtype=float) - y0_ref
        vr = np.hypot(vx - x_nuc, vy - y_nuc) * px_scale
        in_box = (vx >= 20) & (vx < MOSAIC_SIZE - 20) & (vy >= 20) & (vy < MOSAIC_SIZE - 20)
        in_fit = np.zeros(len(vx), dtype=bool)
        ib_idx = np.where(in_box)[0]
        in_fit[ib_idx] = ~det_mask[
            np.round(vy[ib_idx]).astype(int), np.round(vx[ib_idx]).astype(int)
        ]
        in_mos = in_box & in_fit & (vr >= 1.5)

        vsky_in = vsky_tied[in_mos]
        vr_in = vr[in_mos]
        idx_d, sep_v, _ = match_coordinates_sky(vsky_in, det_sky)
        hit = sep_v < 0.35 * u.arcsec
        med_sep_mas = float(np.median(sep_v[hit].mas)) if hit.any() else float("nan")

        # Also check inner R < 45" recovery rate & quadrant overlap vs romancal L4 (same Gaia tie!)
        inner_sel = vr_in < 45.0
        inner_rec = float(hit[inner_sel].mean()) if inner_sel.any() else float("nan")

        vx_orig = vx[in_mos] + x0_ref
        vy_orig = vy[in_mos] + y0_ref
        in_x64y60 = (vx_orig >= 20) & (vx_orig < 4980) & (vy_orig >= 20) & (vy_orig < 4980)
        if in_x64y60.any():
            _, sep_l4, _ = match_coordinates_sky(vsky_in[in_x64y60], l4_sky)
            l4_hit = sep_l4 < 0.35 * u.arcsec
            rec_res_q = float(hit[in_x64y60].mean())
            rec_l4_q = float(l4_hit.mean())
            n_q = int(in_x64y60.sum())
        else:
            rec_res_q, rec_l4_q, n_q = float("nan"), float("nan"), 0

        print(
            f'  [{cat_name}] shift=({dra_shift:+.3f}", {ddec_shift:+.3f}"), '
            f"in_fit={int(in_mos.sum())}, matched={int(hit.sum())} "
            f"({100 * hit.mean():.1f}%, med_sep={med_sep_mas:.1f} mas), "
            f'R<45" rec={100 * inner_rec:.1f}%; x64y60 quad (N={n_q}): '
            f"residual={100 * rec_res_q:.1f}% vs L4_cat={100 * rec_l4_q:.1f}%"
        )

        xmatch_rows.append(
            {
                "catalog": cat_name,
                "dra_cosd_shift_arcsec": round(dra_shift, 3),
                "ddec_shift_arcsec": round(ddec_shift, 3),
                "n_in_fitted_ellipse": int(in_mos.sum()),
                "n_matched_residual": int(hit.sum()),
                "recovery_pct": round(100.0 * float(hit.mean()), 1),
                "median_sep_mas": round(med_sep_mas, 1),
                "inner_45arcsec_recovery_pct": round(100.0 * inner_rec, 1),
                "n_in_x64y60_quad": n_q,
                "quad_residual_recovery_pct": round(100.0 * rec_res_q, 1),
                "quad_l4_catalog_recovery_pct": round(100.0 * rec_l4_q, 1),
            }
        )

        # Reverse match: flag each Roman residual detection that matches this Gaia-tied catalog
        idx_r, sep_r, _ = match_coordinates_sky(det_sky, vsky_in)
        m_flag = sep_r < 0.35 * u.arcsec
        matched_flags[cat_name] = m_flag
        if cat_name == "ACSFCS_Jordan2015":
            vtbl_in = vtbl[in_mos]
            pgc_all = np.asarray(vtbl_in["pGC"], dtype=float)
            hi_p = pgc_all >= 0.5
            print(
                f"    -> ACSFCS high-prob GCs (pGC>=0.5): {int(hi_p.sum())} in fit, "
                f"matched={int(hit[hi_p].sum())} ({100 * hit[hi_p].mean():.1f}%), "
                f"quad residual={100 * hit[in_x64y60 & hi_p].mean():.1f}% vs "
                f"L4_cat={100 * (sep_l4[hi_p[in_x64y60]] < 0.35 * u.arcsec).mean():.1f}%"
            )
            acsfcs_match_info["zmag"] = np.where(
                m_flag, np.asarray(vtbl_in["zmag"], dtype=float)[idx_r], np.nan
            )
            acsfcs_match_info["gmag"] = np.where(
                m_flag, np.asarray(vtbl_in["gmag"], dtype=float)[idx_r], np.nan
            )
            acsfcs_match_info["pGC"] = np.where(m_flag, pgc_all[idx_r], np.nan)
            acsfcs_match_info["rhz"] = np.where(
                m_flag, np.asarray(vtbl_in["rhz"], dtype=float)[idx_r], np.nan
            )

    # Candidate dust-obscured / newly detected NIR compact sources inside HST ACSFCS FoV:
    # compact concentration, high S/N in F158 & F213, red (F062-F158 > 1.8 or F062 drop),
    # NOT matched in ACSFCS or Goudfrooij 2012, within R <= 85"
    in_any_hst = matched_flags["ACSFCS_Jordan2015"] | matched_flags["Goudfrooij2012"]
    in_any_pub = in_any_hst | matched_flags["Sesto2016_GMOS"] | matched_flags["Richtler2012"]
    # Characterize GC concentration locus from high-prob ACSFCS matches
    is_hst_gc = matched_flags["ACSFCS_Jordan2015"] & (acsfcs_match_info["pGC"] >= 0.5)
    c_gc_med = float(np.nanmedian(conc_158[is_hst_gc]))
    c_gc_mad = float(1.4826 * np.nanmedian(np.abs(conc_158[is_hst_gc] - c_gc_med)))
    print(f"  HST GC F158 concentration C(2.5-5.5px) = {c_gc_med:.3f} +- {c_gc_mad:.3f} mag")

    col_062_158 = mag_ap3["F062"] - mag_ap3["F158"]
    compact_like = (
        np.isfinite(conc_158)
        & (conc_158 > c_gc_med - 0.25)
        & (conc_158 < c_gc_med + 0.35)
        & (det_sharp > 0.35)
        & (det_sharp < 0.95)
    )
    dust_obscured_cand = (
        (~in_any_hst)
        & compact_like
        & (snr_ap3["F158"] >= 10.0)
        & (snr_ap3["F213"] >= 6.0)
        & (mag_ap3["F158"] <= 23.0)
        & (det_r_gal <= 85.0)
        & ((col_062_158 >= 1.8) | (~np.isfinite(mag_ap3["F062"])) | (snr_ap3["F062"] < 3.0))
    )
    print(
        f"  Candidate dust-obscured / red NIR compact objects (not in HST ACSFCS/G12, "
        f'F158<=23, S/N>=10, R<=85"): {int(dust_obscured_cand.sum())}'
    )

    # Save cross-match summary CSV
    xmatch_csv = RECORDS_DIR / "stage2_ngc1316_residual_gc_xmatch.csv"
    with xmatch_csv.open("w", newline="", encoding="utf-8") as fh:
        fh.write(
            f"# generated_by=scripts/demo_ngc1316_isoster_and_gcs.py date=2026-12-09 "
            f"n_residual_f158_det={n_det} "
            f"n_dust_obscured_nir_cand={int(dust_obscured_cand.sum())}\n"
        )
        writer = csv.DictWriter(fh, fieldnames=list(xmatch_rows[0].keys()))
        writer.writeheader()
        writer.writerows(xmatch_rows)
    print(f"  Wrote {xmatch_csv}")

    # Save full residual detection + cross-match catalog to /Users/shuang/data/roman/manifests/
    cat_out = MANIFEST_DIR / "ngc1316_residual_gc_catalog.csv"
    with cat_out.open("w", newline="", encoding="utf-8") as fh:
        fieldnames = [
            "ra_deg",
            "dec_deg",
            "r_gal_arcsec",
            "f062_ap3_ab",
            "f146_ap3_ab",
            "f158_ap3_ab",
            "f213_ap3_ab",
            "f158_epsf_ab",
            "f062_epsf_ab",
            "snr_f158_ap3",
            "conc_f158",
            "sharpness",
            "in_acsfcs",
            "acsfcs_pgc",
            "acsfcs_zmag",
            "in_goudfrooij12",
            "in_sesto16",
            "in_richtler12",
            "dust_obscured_cand",
        ]
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for i in range(n_det):
            writer.writerow(
                {
                    "ra_deg": f"{det_ra[i]:.7f}",
                    "dec_deg": f"{det_dec[i]:.7f}",
                    "r_gal_arcsec": f"{det_r_gal[i]:.2f}",
                    "f062_ap3_ab": f"{mag_ap3['F062'][i]:.3f}"
                    if np.isfinite(mag_ap3["F062"][i])
                    else "",
                    "f146_ap3_ab": f"{mag_ap3['F146'][i]:.3f}"
                    if np.isfinite(mag_ap3["F146"][i])
                    else "",
                    "f158_ap3_ab": f"{mag_ap3['F158'][i]:.3f}"
                    if np.isfinite(mag_ap3["F158"][i])
                    else "",
                    "f213_ap3_ab": f"{mag_ap3['F213'][i]:.3f}"
                    if np.isfinite(mag_ap3["F213"][i])
                    else "",
                    "f158_epsf_ab": f"{mag_psf_158[i]:.3f}" if np.isfinite(mag_psf_158[i]) else "",
                    "f062_epsf_ab": f"{mag_psf_062[i]:.3f}" if np.isfinite(mag_psf_062[i]) else "",
                    "snr_f158_ap3": f"{snr_ap3['F158'][i]:.2f}",
                    "conc_f158": f"{conc_158[i]:.3f}" if np.isfinite(conc_158[i]) else "",
                    "sharpness": f"{det_sharp[i]:.3f}",
                    "in_acsfcs": int(matched_flags["ACSFCS_Jordan2015"][i]),
                    "acsfcs_pgc": f"{acsfcs_match_info['pGC'][i]:.3f}"
                    if np.isfinite(acsfcs_match_info["pGC"][i])
                    else "",
                    "acsfcs_zmag": f"{acsfcs_match_info['zmag'][i]:.3f}"
                    if np.isfinite(acsfcs_match_info["zmag"][i])
                    else "",
                    "in_goudfrooij12": int(matched_flags["Goudfrooij2012"][i]),
                    "in_sesto16": int(matched_flags["Sesto2016_GMOS"][i]),
                    "in_richtler12": int(matched_flags["Richtler2012"][i]),
                    "dust_obscured_cand": int(dust_obscured_cand[i]),
                }
            )
    print(f"  Wrote {cat_out} ({n_det} rows)")

    # Plot Figure B: 3-panel Residual GC Discovery & HST ACSFCS Cross-Match
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 4.0), constrained_layout=True)

    # Panel 1: Central 1.8' x 1.8' F062 residual (dust lanes) with HST GCs & NIR-only cands
    crop_h = 1000  # 2000 x 2000 px = 1.83' x 1.83'
    cx_i, cy_i = int(round(x_nuc)), int(round(y_nuc))
    sub_f062_res = best_resids["F062"][cy_i - crop_h : cy_i + crop_h, cx_i - crop_h : cx_i + crop_h]
    sub_ds = downsample4(sub_f062_res)
    cmap_g = cmc.grayC.copy()
    cmap_g.set_bad("#DCDCDC")
    axes[0].imshow(
        np.arcsinh(sub_ds / 0.45),
        origin="lower",
        cmap=cmap_g,
        vmin=-2.5,
        vmax=2.5,
    )
    # Overlay HST ACSFCS GCs (blue) and red NIR-only candidates (orange/red)
    in_c = (np.abs(det_x - cx_i) < crop_h - 20) & (np.abs(det_y - cy_i) < crop_h - 20)
    gx = (det_x - (cx_i - crop_h)) / 4.0
    gy = (det_y - (cy_i - crop_h)) / 4.0
    sel_hst_c = in_c & is_hst_gc
    sel_nir_c = in_c & dust_obscured_cand
    axes[0].scatter(
        gx[sel_hst_c],
        gy[sel_hst_c],
        s=14,
        facecolors="none",
        edgecolors="#0072B2",
        lw=0.8,
        label=rf"HST ACSFCS GCs ($N={int(sel_hst_c.sum())}$)",
    )
    axes[0].scatter(
        gx[sel_nir_c],
        gy[sel_nir_c],
        s=26,
        marker="D",
        facecolors="none",
        edgecolors="#D55E00",
        lw=1.1,
        label=rf"Red NIR-only cands ($N={int(sel_nir_c.sum())}$)",
    )
    axes[0].set_xticks([])
    axes[0].set_yticks([])
    axes[0].set_title(r"$F062$ residual + GC overlay ($1.8' \times 1.8'$)")
    add_scale_bar(
        axes[0],
        pixel_scale_arcsec=px_scale * 4.0,
        length_arcsec=20.0,
        label=r"$20''$ ($1.9\,\mathrm{kpc}$)",
        color="black",
        box_alpha=0.25,
    )
    axes[0].legend(loc="upper right", fontsize=7.6, framealpha=0.9)

    # Panel 2: Residual-map F158 vs (F062 - F158) CMD highlighting HST GCs vs red NIR cands
    sel_all = (
        compact_like
        & np.isfinite(col_062_158)
        & (mag_ap3["F158"] < 24.8)
        & (mag_ap3["F158"] > 17.0)
    )
    axes[1].scatter(
        col_062_158[sel_all & (~in_any_pub)],
        mag_ap3["F158"][sel_all & (~in_any_pub)],
        s=6,
        color="0.72",
        alpha=0.5,
        edgecolors="none",
        label=r"Other compact detections",
    )
    axes[1].scatter(
        col_062_158[sel_all & is_hst_gc],
        mag_ap3["F158"][sel_all & is_hst_gc],
        s=12,
        color="#0072B2",
        alpha=0.75,
        edgecolors="none",
        label=rf"HST ACSFCS ($p_{{\mathrm{{GC}}}}\ge 0.5$, $N={int((sel_all & is_hst_gc).sum())}$)",
    )
    sel_cand_cmd = dust_obscured_cand & np.isfinite(col_062_158)
    axes[1].scatter(
        col_062_158[sel_cand_cmd],
        mag_ap3["F158"][sel_cand_cmd],
        s=24,
        marker="D",
        color="#D55E00",
        edgecolors="black",
        lw=0.4,
        label=rf"Red NIR-only cands ($N={int(sel_cand_cmd.sum())}$)",
    )
    axes[1].invert_yaxis()
    axes[1].set_xlim(-0.2, 3.6)
    axes[1].set_ylim(24.8, 17.5)
    axes[1].set_xlabel(r"$F062 - F158$ (AB mag, residual apcor)")
    axes[1].set_ylabel(r"$F158$ (AB mag)")
    axes[1].set_title(r"NGC 1316 residual-map GC CMD")
    axes[1].legend(loc="lower left", fontsize=7.5, framealpha=0.9)

    # Panel 3: Roman F158 ePSF mag vs HST ACSFCS z850 mag (tight photometric validation!)
    sel_val = is_hst_gc & np.isfinite(acsfcs_match_info["zmag"]) & np.isfinite(mag_psf_158)
    z_hst = acsfcs_match_info["zmag"][sel_val]
    f158_r = mag_psf_158[sel_val]
    g_z = acsfcs_match_info["gmag"][sel_val] - z_hst
    sc = axes[2].scatter(
        z_hst,
        f158_r,
        c=np.clip(g_z, 0.7, 1.8),
        s=13,
        cmap=cmc.roma_r,
        vmin=0.7,
        vmax=1.8,
        alpha=0.8,
        edgecolors="none",
    )
    med_zh = float(np.nanmedian(z_hst - f158_r))
    mad_zh = float(1.4826 * np.nanmedian(np.abs((z_hst - f158_r) - med_zh)))
    z_grid = np.linspace(18.5, 24.8, 50)
    axes[2].plot(
        z_grid,
        z_grid - med_zh,
        color="black",
        ls="--",
        lw=1.1,
        label=rf"$\langle z_{{850}} - F158 \rangle = {med_zh:+.2f} \pm {mad_zh:.2f}$",
    )
    axes[2].set_xlim(18.5, 24.8)
    axes[2].set_ylim(18.0, 24.3)
    axes[2].set_xlabel(r"HST ACSFCS $z_{850}$ (AB mag)")
    axes[2].set_ylabel(r"Roman residual $F158$ ePSF (AB mag)")
    axes[2].set_title(rf"HST vs. Roman GC photometry ($N={int(sel_val.sum())}$)")
    cbar = fig.colorbar(sc, ax=axes[2], pad=0.02)
    cbar.set_label(r"HST $(g_{475} - z_{850})$")
    axes[2].legend(loc="upper left", fontsize=7.8, framealpha=0.9)

    fig.savefig(FIG_DIR / "demo_ngc1316_residual_gcs_vs_hst.png")
    plt.close(fig)
    print("  Saved figures/stage2/demo_ngc1316_residual_gcs_vs_hst.png")
    print("NGC 1316 isoster + residual GC cross-match complete!")


if __name__ == "__main__":
    main()
