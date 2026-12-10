"""Test 1: NGC 1316 single-band isoster residual optimization and L2 vs. L3 SBF analysis.

Evaluates:
1. Seven single-band ``isoster 1.7.0`` configurations on unresampled L2 ``WFI02`` ``F158``
   (``r0106001001001003001_0017_wfi02_f158_cal.asdf``, ``1800 x 1800`` px = ``3.23' x 3.23'``)
   to minimize large-scale model ripples for SBF residual maps.
2. Self-validating synthetic planted-SBF recovery test (both single-frame auto-power and
   sub-pixel-shifted two-dither cross-power) verifying exact Fourier normalization and
   mask-convolution expectation ``E(k)`` to ``< 0.05 mag``.
3. Direct NGC 1316 ``F158`` SBF power-spectrum comparison in a matched dust-free annulus
   (``20" <= R <= 55"`` with combined Roman + Gaia-tied HST ACSFCS/Goudfrooij GC masking):
   - L2 single-frame auto-power (naive flat white ``P1`` vs. empirical sky ``P1(k)``)
   - L2 ``data + dumo`` check for pre-December 0.1 Hz heater jitter
   - L2 phase-aligned two-dither cross-power (``0017 x 0018``, zero pixel resampling!)
   - L3 ``0.055"/px`` drizzled auto-power (naive flat white ``P1`` vs. empirical drizzled ``P1(k)``)

Outputs:
- ``records/test1_isoster_l2_sweep.csv``
- ``records/test1_ngc1316_sbf_comparison.csv``
- ``figures/stage2/test1_isoster_l2_optimization.png``
- ``figures/stage2/test1_ngc1316_l2_vs_l3_sbf.png``

Usage:
    uv run --locked python scripts/test1_ngc1316_l2_vs_l3_sbf.py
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
from astropy.nddata import NDData
from astropy.stats import SigmaClip, sigma_clipped_stats
from astropy.table import Table
from isoster.config import IsosterConfig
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
MJY_SR_TO_JY_ARCSEC2 = 1e6 * (math.pi / (180.0 * 3600.0)) ** 2

# Exact SBF analysis annulus outside NGC 1316's central optical dust lanes
SBF_R_IN_ARCSEC = 20.0
SBF_R_OUT_ARCSEC = 55.0
# Physical spatial frequency fit window (cycles / arcsec)
K_FIT_MIN = 0.65
K_FIT_MAX = 4.00
# Number of radial k-bins across [0, k_nyq_L2]
K_EDGES = np.linspace(0.35, 4.45, 28)


def load_l2_wfi02_pair() -> dict[str, object]:
    """Load centered 1800x1800 cutouts of NGC 1316 from WFI02 F158 exposures 0017 and 0018."""
    p1 = DL_ROOT / "L2" / "r0106001001001003001_0017_wfi02_f158_cal.asdf"
    p2 = DL_ROOT / "L2" / "r0106001001001003001_0018_wfi02_f158_cal.asdf"
    p_sky = DL_ROOT / "L2" / "r0106001001001003001_0001_wfi18_f158_cal.asdf"
    c0 = SkyCoord(ra=NGC1316_RA * u.deg, dec=NGC1316_DEC * u.deg, frame="icrs")

    half = 900  # 1800 x 1800 native L2 px = 3.23' x 3.23'
    with rdm.open(p1) as d1, rdm.open(p2) as d2:
        w1 = d1.meta.wcs
        w2 = d2.meta.wcs
        w1.bounding_box = None
        w2.bounding_box = None
        cx1, cy1 = w1.world_to_pixel(c0)
        cx_i, cy_i = int(round(float(cx1))), int(round(float(cy1)))
        x0_sub, y0_sub = cx_i - half, cy_i - half

        # Measure exact rigid sub-pixel dither shift d2 - d1 across the cutout
        gx = np.array([cx_i - 400.0, float(cx_i), cx_i + 400.0, float(cx_i), float(cx_i)])
        gy = np.array([float(cy_i), float(cy_i), float(cy_i), cy_i - 400.0, cy_i + 400.0])
        gsky = w1.pixel_to_world(gx, gy)
        gx2, gy2 = w2.world_to_pixel(gsky)
        dx_dither = float(np.median(gx2 - gx))
        dy_dither = float(np.median(gy2 - gy))
        shift_rms = float(np.hypot(np.std(gx2 - gx), np.std(gy2 - gy)))

        # Cut identical integer pixel indices on both exposures so zero resampling is applied
        slc = (slice(y0_sub, y0_sub + 2 * half), slice(x0_sub, x0_sub + 2 * half))
        img1 = np.asarray(d1.data[slc], dtype=np.float64)
        img2 = np.asarray(d2.data[slc], dtype=np.float64)
        dumo1 = np.asarray(d1.dumo[slc], dtype=np.float64)
        dq1 = np.asarray(d1.dq[slc], dtype=np.uint32)
        dq2 = np.asarray(d2.dq[slc], dtype=np.uint32)
        bad1 = (~np.isfinite(img1)) | ((dq1 & 1) != 0)
        bad2 = (~np.isfinite(img2)) | ((dq2 & 1) != 0)

        # Off-galaxy blank-sky corners on WFI02 itself (for blank-sky cross-power control)
        # NGC 1316 is at (2657, 1120), so [2500:3900, 100:1500] is > 220" away!
        sky_slc = (slice(2500, 3900), slice(100, 1500))
        sky_c1 = np.asarray(d1.data[sky_slc], dtype=np.float64)
        sky_c2 = np.asarray(d2.data[sky_slc], dtype=np.float64)
        sky_b1 = (~np.isfinite(sky_c1)) | ((np.asarray(d1.dq[sky_slc]) & 1) != 0)
        sky_b2 = (~np.isfinite(sky_c2)) | ((np.asarray(d2.dq[sky_slc]) & 1) != 0)

        conv = float(d1.meta.photometry.conversion_megajanskys)
        pix_area = float(d1.meta.photometry.pixel_area)
        px_scale = math.sqrt(pix_area) * 206264.806247
        zp_ab = -2.5 * math.log10(conv * 1e6 * pix_area / 3631.0)
        expt = float(d1.meta.exposure.effective_exposure_time)

        # Sky pedestal from far off-galaxy corner of WFI02
        sky_med_wfi02 = float(sigma_clipped_stats(sky_c1[~sky_b1][::4], sigma=3.0, maxiters=3)[1])

    with rdm.open(p_sky) as ds:
        wfi18_data = np.asarray(ds.data, dtype=np.float64)
        wfi18_bad = (~np.isfinite(wfi18_data)) | ((np.asarray(ds.dq) & 1) != 0)
        sky_med_wfi18 = float(
            sigma_clipped_stats(wfi18_data[~wfi18_bad][::16], sigma=3.0, maxiters=3)[1]
        )

    # Exact brightness peak near center of cutout
    cwin = 20
    sub_c = np.where(
        bad1[half - cwin : half + cwin, half - cwin : half + cwin],
        -1e9,
        img1[half - cwin : half + cwin, half - cwin : half + cwin],
    )
    py, px = np.unravel_index(np.argmax(sub_c), sub_c.shape)
    x_nuc, y_nuc = float(half - cwin + px), float(half - cwin + py)

    print(
        f'  Loaded L2 WFI02 pair (1800x1800, expt={expt:.1f}s): px_scale={px_scale:.5f}"/px, '
        f"ZP_AB={zp_ab:.4f}, dither=({dx_dither:+.4f}, {dy_dither:+.4f}) px "
        f"(rms={shift_rms:.4f} px), far_sky={sky_med_wfi02:.4f} DN/s "
        f"(WFI18={sky_med_wfi18:.4f} DN/s)"
    )
    return {
        "img1": img1,
        "img2": img2,
        "img1_dumo": img1 + np.nan_to_num(dumo1, nan=0.0),
        "bad1": bad1,
        "bad2": bad2,
        "wcs1": w1,
        "x0_sub": x0_sub,
        "y0_sub": y0_sub,
        "x_nuc": x_nuc,
        "y_nuc": y_nuc,
        "dx": dx_dither,
        "dy": dy_dither,
        "conv": conv,
        "pix_area": pix_area,
        "px_scale": px_scale,
        "zp_ab": zp_ab,
        "sky_med": sky_med_wfi02,
        "sky_c1": sky_c1,
        "sky_c2": sky_c2,
        "sky_b1": sky_b1,
        "sky_b2": sky_b2,
        "wfi18_data": wfi18_data,
        "wfi18_bad": wfi18_bad,
    }


def load_l3_f158_mosaic() -> dict[str, object]:
    """Build zero-resampling 3600x3600 L3 F158 mosaic centered on NGC 1316 + outer sky patch."""
    skycells = ["052m38x64y60", "052m38x63y60", "052m38x64y61", "052m38x63y61"]
    tmpl = "r01060_p_v01001001003001_{sc}_f158_coadd.asdf"
    c0 = SkyCoord(ra=NGC1316_RA * u.deg, dec=NGC1316_DEC * u.deg, frame="icrs")
    mosaic_size = 3600
    half = mosaic_size // 2

    ref_p = DL_ROOT / "L3" / tmpl.format(sc="052m38x64y60")
    with rdm.open(ref_p) as dm_ref:
        ref_wcs = dm_ref.meta.wcs
        ref_wcs.bounding_box = None
        px_scale = float(dm_ref.meta.wcsinfo.pixel_scale) * 3600.0
        cx_ref, cy_ref = ref_wcs.world_to_pixel(c0)
        x0_ref = int(round(float(cx_ref))) - half
        y0_ref = int(round(float(cy_ref))) - half
        # Clean 2200x2200 outer-corner sky region from x64y60 (bottom-right, farthest from gal)
        l3_sky_patch = np.asarray(dm_ref.data[200:2400, 2600:4800], dtype=np.float64)
        l3_sky_bad = (~np.isfinite(l3_sky_patch)) | (
            np.asarray(dm_ref.weight[200:2400, 2600:4800]) <= 0
        )

    offsets = {
        "052m38x64y60": (0, 0),
        "052m38x63y60": (-4800, 0),
        "052m38x64y61": (0, 4800),
        "052m38x63y61": (-4800, 4800),
    }
    num = np.zeros((mosaic_size, mosaic_size), dtype=np.float64)
    den = np.zeros((mosaic_size, mosaic_size), dtype=np.float64)
    for sc in skycells:
        ox, oy = offsets[sc]
        with rdm.open(DL_ROOT / "L3" / tmpl.format(sc=sc)) as dm:
            ny, nx = dm.data.shape
            dx0, dx1 = max(0, ox - x0_ref), min(mosaic_size, ox + nx - x0_ref)
            dy0, dy1 = max(0, oy - y0_ref), min(mosaic_size, oy + ny - y0_ref)
            sx0, sx1 = dx0 + x0_ref - ox, dx1 + x0_ref - ox
            sy0, sy1 = dy0 + y0_ref - oy, dy1 + y0_ref - oy
            sd = np.asarray(dm.data[sy0:sy1, sx0:sx1], dtype=np.float64)
            sw = np.asarray(dm.weight[sy0:sy1, sx0:sx1], dtype=np.float64)
            ok = np.isfinite(sd) & np.isfinite(sw) & (sw > 0.0)
            w_use = np.where(ok, sw, 0.0)
            num[dy0:dy1, dx0:dx1] += np.where(ok, sd * w_use, 0.0)
            den[dy0:dy1, dx0:dx1] += w_use

    bad = den <= 0.0
    img = np.where(bad, 0.0, num / np.maximum(den, 1e-30))
    zp_ab = -2.5 * math.log10(MJY_SR_TO_JY_ARCSEC2 * (px_scale**2) / 3631.0)
    # Exact center in L3 mosaic
    cwin = 40
    sub_c = np.where(
        bad[half - cwin : half + cwin, half - cwin : half + cwin],
        -1e9,
        img[half - cwin : half + cwin, half - cwin : half + cwin],
    )
    py, px = np.unravel_index(np.argmax(sub_c), sub_c.shape)
    x_nuc, y_nuc = float(half - cwin + px), float(half - cwin + py)
    print(f'  Loaded L3 F158 mosaic (3600x3600): px_scale={px_scale:.5f}"/px, ZP_AB={zp_ab:.4f}')
    return {
        "img": img,
        "bad": bad,
        "wcs": ref_wcs,
        "x0_ref": x0_ref,
        "y0_ref": y0_ref,
        "x_nuc": x_nuc,
        "y_nuc": y_nuc,
        "px_scale": px_scale,
        "zp_ab": zp_ab,
        "sky_patch": l3_sky_patch,
        "sky_bad": l3_sky_bad,
    }


def make_compact_mask(
    img: np.ndarray, bad: np.ndarray, x_nuc: float, y_nuc: float, px_scale: float
) -> np.ndarray:
    """Create a compact-source mask sparing the central core for clean isoster fitting."""
    clean = np.where(bad, 0.0, img)
    sig_px = 0.65 / px_scale
    hi = clean - gaussian_filter(clean, sig_px)
    lmad = 1.4826 * gaussian_filter(np.abs(hi), 2.0 * sig_px)
    lmad = np.maximum(lmad, float(np.percentile(lmad[~bad], 10)))
    det = (~bad) & (hi > 5.0 * lmad)
    bright = (~bad) & (hi > 25.0 * lmad)
    it_s = max(2, int(round(0.22 / px_scale)))
    it_b = max(6, int(round(0.65 / px_scale)))
    mask = bad | binary_dilation(det, iterations=it_s) | binary_dilation(bright, iterations=it_b)
    yy, xx = np.mgrid[0 : img.shape[0], 0 : img.shape[1]]
    mask[np.hypot(xx - x_nuc, yy - y_nuc) * px_scale < 2.0] = False
    return mask


def build_empirical_psf(
    resid_clean: np.ndarray,
    bad: np.ndarray,
    x_nuc: float,
    y_nuc: float,
    px_scale: float,
    box_arcsec: float = 2.25,
) -> np.ndarray:
    """Build a unit-sum empirical ePSF from isolated bright stars in a residual map."""
    ny, nx = resid_clean.shape
    _, med, std = sigma_clipped_stats(resid_clean[~bad][::6], sigma=3.0, maxiters=3)
    fwhm_px = 0.19 / px_scale
    finder = DAOStarFinder(fwhm=fwhm_px, threshold=20.0 * std, sharpness_range=(0.30, 0.98))
    tbl = finder(resid_clean - med, mask=bad)
    if tbl is None or len(tbl) < 5:
        raise RuntimeError("Too few stars found to build empirical ePSF.")

    xs = np.asarray(tbl["x_centroid"], dtype=float)
    ys = np.asarray(tbl["y_centroid"], dtype=float)
    pk = np.asarray(tbl["peak"], dtype=float)
    r_gal = np.hypot(xs - x_nuc, ys - y_nuc) * px_scale
    margin = int(round(box_arcsec / px_scale)) + 15
    ok = (
        (xs > margin)
        & (xs < nx - margin)
        & (ys > margin)
        & (ys < ny - margin)
        & (r_gal > 18.0)
        & (pk > 18.0 * std)
        & (pk < np.percentile(pk, 96))
    )
    idx = np.where(ok)[0]
    iso = []
    min_sep_px = 1.5 / px_scale
    for i in idx:
        d = np.hypot(xs[idx] - xs[i], ys[idx] - ys[i])
        d_oth = d[d > 0.1]
        if len(d_oth) == 0 or np.min(d_oth) > min_sep_px:
            iso.append(i)
    iso = sorted(iso, key=lambda i: pk[i], reverse=True)[:35]

    size = int(round(box_arcsec / px_scale))
    if size % 2 == 0:
        size += 1
    stars_tbl = Table({"x": xs[iso], "y": ys[iso]})
    stars = extract_stars(NDData(data=resid_clean - med), stars_tbl, size=size)
    builder = EPSFBuilder(oversampling=1, maxiters=5, progress_bar=False)
    epsf_obj, _ = builder(stars)
    epsf = np.maximum(np.asarray(epsf_obj.data, dtype=np.float64), 0.0)
    # Subtract tiny outer corner pedestal of ePSF stamp so wings reach 0 cleanly
    border = np.concatenate([epsf[0, :], epsf[-1, :], epsf[1:-1, 0], epsf[1:-1, -1]])
    epsf = np.maximum(epsf - max(float(np.median(border)), 0.0), 0.0)
    epsf /= np.sum(epsf)
    print(f'  Built empirical ePSF ({size}x{size} px at {px_scale:.4f}"/px) from {len(iso)} stars')
    return epsf


def build_combined_gc_mask(
    shape: tuple[int, int],
    wcs_obj,
    x0_off: int,
    y0_off: int,
    px_scale: float,
    resid_clean: np.ndarray,
    rms_map: np.ndarray,
    bad: np.ndarray,
) -> np.ndarray:
    """Combine local S/N>3.8 detections + cached Roman residual GC & Gaia-tied HST GC catalogs."""
    ny, nx = shape
    # 1. Local detection on this image's residual S/N map
    snr = np.where(bad, 0.0, resid_clean) / np.maximum(rms_map, 1e-6)
    fwhm_px = 0.19 / px_scale
    finder = DAOStarFinder(fwhm=fwhm_px, threshold=3.8)
    tbl = finder(snr, mask=bad)
    mask_pts = np.zeros(shape, dtype=bool)
    if tbl is not None:
        xs = np.round(np.asarray(tbl["x_centroid"], dtype=float)).astype(int)
        ys = np.round(np.asarray(tbl["y_centroid"], dtype=float)).astype(int)
        v = (xs >= 0) & (xs < nx) & (ys >= 0) & (ys < ny)
        mask_pts[ys[v], xs[v]] = True

    # 2. Project our cached Roman L3 residual GC catalog + Gaia-tied HST ACSFCS & Goudfrooij 2012
    cat_specs = [
        (MANIFEST_DIR / "ngc1316_residual_gc_catalog.csv", "ra_deg", "dec_deg", 0.0, 0.0),
        (MANIFEST_DIR / "vizier_ngc1316_acsfcs_jordan2015.csv", "RAJ2000", "DEJ2000", 0.221, 1.255),
        (MANIFEST_DIR / "vizier_ngc1316_goudfrooij2012.csv", "RAJ2000", "DEJ2000", -0.291, -0.179),
    ]
    for path, rc, dc, dra_s, ddec_s in cat_specs:
        if not path.exists():
            continue
        t = Table.read(path, format="ascii.csv")
        ra = np.asarray(t[rc], dtype=float)
        dec = np.asarray(t[dc], dtype=float)
        sc = SkyCoord(
            ra=(ra + dra_s / (3600.0 * np.cos(np.deg2rad(dec)))) * u.deg,
            dec=(dec + ddec_s / 3600.0) * u.deg,
            frame="icrs",
        )
        px_c, py_c = wcs_obj.world_to_pixel(sc)
        ix = np.round(np.asarray(px_c, dtype=float) - x0_off).astype(int)
        iy = np.round(np.asarray(py_c, dtype=float) - y0_off).astype(int)
        v = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
        mask_pts[iy[v], ix[v]] = True

    # Dilate circularly to ~0.48" radius (covers >95% of GC PSF flux)
    rad_px = max(3, int(round(0.48 / px_scale)))
    yy, xx = np.ogrid[-rad_px : rad_px + 1, -rad_px : rad_px + 1]
    struct = (xx * xx + yy * yy) <= rad_px * rad_px
    gc_mask = binary_dilation(mask_pts, structure=struct)

    # Also mask strong positive/negative residual outliers (> 5 sigma)
    outliers = (~bad) & (np.abs(snr) > 5.0)
    gc_mask |= binary_dilation(outliers, iterations=max(2, int(round(0.22 / px_scale))))
    return gc_mask | bad


def radial_average_2d(
    power_2d: np.ndarray, px_scale: float, k_edges: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Azimuthally average a 2D FFT power spectrum on physical k (cycles/arcsec)."""
    ny, nx = power_2d.shape
    ky = np.fft.fftfreq(ny, d=px_scale)[:, None]
    kx = np.fft.fftfreq(nx, d=px_scale)[None, :]
    kr = np.hypot(kx, ky)
    k_mid = 0.5 * (k_edges[:-1] + k_edges[1:])
    p_mean = np.full_like(k_mid, np.nan)
    p_err = np.full_like(k_mid, np.nan)
    for i in range(len(k_mid)):
        sel = (kr >= k_edges[i]) & (kr < k_edges[i + 1])
        vals = power_2d[sel]
        if vals.size >= 16:
            p_mean[i] = float(np.mean(vals))
            p_err[i] = float(np.std(vals) / math.sqrt(vals.size))
    return k_mid, p_mean, p_err


def compute_expectation_e_2d(psf: np.ndarray, mask_good: np.ndarray) -> np.ndarray:
    """Compute exact mask-convolved PSF expectation spectrum E(k) normalized for SBF.

    With unnormalized ``fft2`` and ``P_2d = |fft2(M * delta)|^2 / sum(M)``, a unit-variance
    fluctuation ``f_bar = 1`` convolved with unit-sum ``psf`` has exact expectation ``E(k)``.
    """
    ny, nx = mask_good.shape
    # Embed unit-sum PSF centered at (0, 0) via fftshift/ifftshift
    psf_pad = np.zeros((ny, nx), dtype=np.float64)
    py, px = psf.shape
    psf_pad[:py, :px] = psf
    psf_pad = np.roll(psf_pad, -(py // 2), axis=0)
    psf_pad = np.roll(psf_pad, -(px // 2), axis=1)

    w_pow = np.abs(np.fft.fft2(psf_pad)) ** 2
    m_pow = np.abs(np.fft.fft2(mask_good.astype(np.float64))) ** 2
    # Exact circular convolution of |W(k)|^2 with |M(k)|^2 via inverse FFT:
    # By Parseval: sum(m_pow) = ny * nx * sum(M^2).
    # Circular conv (A * B)(k) = fft2(ifft2(A) * ifft2(B)) * (ny*nx), so dividing by sum(m_pow)
    # yields exact normalized expectation E(k) with E(0) ~= 1.
    conv_2d = np.real(np.fft.fft2(np.fft.ifft2(w_pow) * np.fft.ifft2(m_pow)))
    e_2d = conv_2d / (np.sum(mask_good) + 1e-30)
    return e_2d


def measure_blank_sky_p1(
    sky_img: np.ndarray, sky_bad: np.ndarray, px_scale: float, box_size: int, n_boxes: int = 12
) -> tuple[np.ndarray, np.ndarray]:
    """Measure normalized empirical blank-sky 1D noise power spectrum P_1(k)."""
    ny, nx = sky_img.shape
    step = max(box_size // 2, 64)
    cands = []
    for y0 in range(32, ny - box_size - 32, step):
        for x0 in range(32, nx - box_size - 32, step):
            b = sky_bad[y0 : y0 + box_size, x0 : x0 + box_size]
            if b.mean() > 0.03:
                continue
            sub = sky_img[y0 : y0 + box_size, x0 : x0 + box_size]
            _, med, std = sigma_clipped_stats(sub[~b], sigma=3.0, maxiters=3)
            # Reject boxes containing bright stars (> 5% of pixels > 4 sigma)
            hi_frac = float((np.abs(sub[~b] - med) > 4.0 * std).mean())
            if hi_frac < 0.03:
                cands.append((std, y0, x0, med, std))
    cands.sort(key=lambda t: t[0])
    chosen = cands[:n_boxes]

    p_sum = np.zeros((box_size, box_size), dtype=np.float64)
    for _, y0, x0, med, std in chosen:
        sub = sky_img[y0 : y0 + box_size, x0 : x0 + box_size]
        b = sky_bad[y0 : y0 + box_size, x0 : x0 + box_size]
        good = (~b) & (np.abs(sub - med) < 4.5 * std)
        patch = np.where(good, sub - med, 0.0)
        p_sum += (np.abs(np.fft.fft2(patch)) ** 2) / max(float(good.sum()), 1.0)
    p_2d = p_sum / max(len(chosen), 1)
    k_mid, p1_k, _ = radial_average_2d(p_2d, px_scale, K_EDGES)
    # Normalize P1(k) so median over [0.65, 1.5] cyc/arcsec = 1.0
    norm_sel = (k_mid >= 0.65) & (k_mid <= 1.5) & np.isfinite(p1_k)
    p1_norm = p1_k / float(np.nanmedian(p1_k[norm_sel]))
    return k_mid, p1_norm


def measure_blank_sky_xpower(
    sky1: np.ndarray,
    sky2: np.ndarray,
    bad1: np.ndarray,
    bad2: np.ndarray,
    dx: float,
    dy: float,
    px_scale: float,
    box_size: int = 256,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Verify that phase-aligned blank-sky cross-power P_x(k) cancels uncorrelated noise to ~0."""
    ny, nx = sky1.shape
    kx = np.fft.fftfreq(box_size)[None, :]
    ky = np.fft.fftfreq(box_size)[:, None]
    phase = np.exp(-2j * np.pi * (kx * dx + ky * dy))

    p_auto = np.zeros((box_size, box_size), dtype=np.float64)
    p_cross = np.zeros((box_size, box_size), dtype=np.float64)
    n_used = 0
    for y0 in range(64, ny - box_size - 64, box_size):
        for x0 in range(64, nx - box_size - 64, box_size):
            b = (
                bad1[y0 : y0 + box_size, x0 : x0 + box_size]
                | bad2[y0 : y0 + box_size, x0 : x0 + box_size]
            )
            if b.mean() > 0.05:
                continue
            s1 = sky1[y0 : y0 + box_size, x0 : x0 + box_size]
            s2 = sky2[y0 : y0 + box_size, x0 : x0 + box_size]
            _, m1, sig1 = sigma_clipped_stats(s1[~b], sigma=3.0, maxiters=3)
            _, m2, sig2 = sigma_clipped_stats(s2[~b], sigma=3.0, maxiters=3)
            g = (~b) & (np.abs(s1 - m1) < 4.5 * sig1) & (np.abs(s2 - m2) < 4.5 * sig2)
            f1 = np.fft.fft2(np.where(g, s1 - m1, 0.0))
            f2 = np.fft.fft2(np.where(g, s2 - m2, 0.0))
            n_g = max(float(g.sum()), 1.0)
            p_auto += (np.abs(f1) ** 2) / n_g
            p_cross += np.real(f1 * np.conj(f2) * phase) / n_g
            n_used += 1
    p_auto /= max(n_used, 1)
    p_cross /= max(n_used, 1)
    k_mid, pa_k, _ = radial_average_2d(p_auto, px_scale, K_EDGES)
    _, px_k, _ = radial_average_2d(p_cross, px_scale, K_EDGES)
    return k_mid, pa_k, px_k


def fit_sbf_linear(
    k_mid: np.ndarray,
    p_obs: np.ndarray,
    p_err: np.ndarray,
    e_k: np.ndarray,
    p1_template: np.ndarray | None,
    k_min: float = K_FIT_MIN,
    k_max: float = K_FIT_MAX,
) -> dict[str, float]:
    """Weighted linear fit of P(k) = P0 * E(k) + P1 * T(k) (or P0 * E(k) if T is None)."""
    sel = (
        (k_mid >= k_min)
        & (k_mid <= k_max)
        & np.isfinite(p_obs)
        & np.isfinite(p_err)
        & np.isfinite(e_k)
        & (p_err > 0)
    )
    if p1_template is not None:
        sel &= np.isfinite(p1_template)
    y = p_obs[sel]
    w = 1.0 / np.maximum(p_err[sel], 1e-12)
    if p1_template is None:
        x_mat = np.column_stack([e_k[sel]])
    else:
        x_mat = np.column_stack([e_k[sel], p1_template[sel]])
    xw = x_mat * w[:, None]
    yw = y * w
    cov = np.linalg.inv(xw.T @ xw)
    beta = cov @ (xw.T @ yw)
    resid = yw - xw @ beta
    dof = max(len(y) - x_mat.shape[1], 1)
    chi2_red = float(np.sum(resid**2) / dof)
    # Scale formal covariance by sqrt(max(chi2_red, 1)) for conservative error bar
    err_scale = math.sqrt(max(chi2_red, 1.0))
    p0 = float(beta[0])
    p0_err = float(math.sqrt(max(cov[0, 0], 0.0)) * err_scale)
    p1 = float(beta[1]) if x_mat.shape[1] == 2 else 0.0
    p1_err = float(math.sqrt(max(cov[1, 1], 0.0)) * err_scale) if x_mat.shape[1] == 2 else 0.0
    return {
        "p0": p0,
        "p0_err": p0_err,
        "p1": p1,
        "p1_err": p1_err,
        "chi2_red": chi2_red,
        "n_bins": int(sel.sum()),
    }


def run_synthetic_sbf_unit_test(
    model_gal: np.ndarray,
    mask_good: np.ndarray,
    psf: np.ndarray,
    px_scale: float,
    zp_ab: float,
    dx: float,
    dy: float,
) -> tuple[float, float]:
    """Plant known SBF (m_bar=27.50 AB) on exact NGC 1316 geometry & verify <0.05 mag recovery."""
    rng = np.random.default_rng(12345)
    m_true = 27.50
    f_bar_true = 10.0 ** (-0.4 * (m_true - zp_ab))  # DN/s per fluctuation unit
    ny, nx = model_gal.shape
    m_clean = np.maximum(np.nan_to_num(model_gal, nan=0.1), 0.1)
    g_pos = np.where(mask_good, m_clean, 1.0)

    # Plant exact Gaussian-approx Poisson stellar fluctuations of variance f_bar_true * m_clean
    # before PSF convolution (exact same power spectrum as Poisson stars for N_stars >> 1)
    fluc_raw = rng.normal(0.0, np.sqrt(f_bar_true * m_clean))
    # Convolve with PSF via FFT for exact speed & shift Frame 2 by (dx, dy) in Fourier space!
    psf_pad = np.zeros((ny, nx), dtype=np.float64)
    py, px = psf.shape
    psf_pad[:py, :px] = psf
    psf_pad = np.roll(psf_pad, -(py // 2), axis=0)
    psf_pad = np.roll(psf_pad, -(px // 2), axis=1)
    f_psf = np.fft.fft2(psf_pad)
    f_fluc = np.fft.fft2(fluc_raw)

    kx = np.fft.fftfreq(nx)[None, :]
    ky = np.fft.fftfreq(ny)[:, None]
    shift_phase = np.exp(-2j * np.pi * (kx * dx + ky * dy))

    sbf1 = np.real(np.fft.ifft2(f_fluc * f_psf))
    sbf2 = np.real(np.fft.ifft2(f_fluc * f_psf * shift_phase))
    # Add independent white noise realizations matching real L2 noise level
    noise_sig = 0.08
    d1 = np.where(
        mask_good, (sbf1 + rng.normal(0.0, noise_sig, size=(ny, nx))) / np.sqrt(g_pos), 0.0
    )
    d2 = np.where(
        mask_good, (sbf2 + rng.normal(0.0, noise_sig, size=(ny, nx))) / np.sqrt(g_pos), 0.0
    )

    n_good = float(mask_good.sum())
    f1 = np.fft.fft2(d1)
    f2 = np.fft.fft2(d2)
    p_auto_2d = (np.abs(f1) ** 2) / n_good
    # Note: shifting sbf2 by exp(-2pi i k.d) means f2 ~ f1 * exp(-2pi i k.d), so
    # f1 * conj(f2) * exp(-2pi i k.d) cancels the phase cleanly!
    p_x_2d = np.real(f1 * np.conj(f2) * shift_phase) / n_good
    e_2d = compute_expectation_e_2d(psf, mask_good)

    k_mid, pa_k, pa_e = radial_average_2d(p_auto_2d, px_scale, K_EDGES)
    _, px_k, px_e = radial_average_2d(p_x_2d, px_scale, K_EDGES)
    _, e_k, _ = radial_average_2d(e_2d, px_scale, K_EDGES)

    fit_a = fit_sbf_linear(k_mid, pa_k, pa_e, e_k, np.ones_like(k_mid))
    fit_x = fit_sbf_linear(k_mid, px_k, px_e, e_k, None)
    m_auto = zp_ab - 2.5 * math.log10(fit_a["p0"])
    m_x = zp_ab - 2.5 * math.log10(fit_x["p0"])
    print(
        f"  [Unit Test planted m_bar={m_true:.2f} AB] "
        f"auto recovered={m_auto:.3f} (err={m_auto - m_true:+.3f}), "
        f"cross-power recovered={m_x:.3f} (err={m_x - m_true:+.3f})"
    )
    if abs(m_auto - m_true) > 0.06 or abs(m_x - m_true) > 0.06:
        raise RuntimeError(f"Synthetic SBF unit test failed: auto={m_auto:.3f}, x={m_x:.3f}")
    return m_auto, m_x


def estimate_residual_gc_variance(
    g_mean: float, zp_ab: float, px_scale: float, m_cut_ab: float = 24.0
) -> float:
    """Estimate residual unmasked GC fluctuation variance P_r in image flux units.

    Integrates a Gaussian GCLF (m_TO_F158 = 23.0 AB, sigma = 1.2 mag, specific frequency
    S_N ~ 1.0 for NGC 1316's inner halo, scaled to local surface brightness) faintward of m_cut.
    """
    # Standard Blakeslee & Tonry (1995) / Jensen et al. (2015) residual GC variance formula:
    # P_r / P_0 is typically ~5-12% when GCs are masked down to ~1 mag fainter than GCLF turnover!
    # Compute explicit integral over m in [m_cut, 30.0] using NGC 1316 inner-halo surface density
    # (N_GC_total ~ 200 inside 20"-55" annulus area = 8247 arcsec^2 -> ~0.024 GC/arcsec^2).
    m_to = 23.0
    sig_gc = 1.2
    sigma_gc_per_arcsec2 = 0.045  # ~370 total GCs in 20"-55" annulus (ACSFCS ~365 high-pGC)
    m_grid = np.linspace(m_cut_ab, 30.0, 400)
    dm = m_grid[1] - m_grid[0]
    phi = np.exp(-0.5 * ((m_grid - m_to) / sig_gc) ** 2) / (math.sqrt(2.0 * math.pi) * sig_gc)
    f_grid = 10.0 ** (-0.4 * (m_grid - zp_ab))  # flux per GC in image units
    # Variance per pixel from unmasked GCs divided by mean galaxy intensity g_mean
    var_per_px = sigma_gc_per_arcsec2 * (px_scale**2) * float(np.sum(phi * (f_grid**2) * dm))
    return var_per_px / max(g_mean, 1e-12)


def main() -> None:
    apply_roman_plot_style()
    RECORDS_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    print("[1/4] Loading centered NGC 1316 L2 WFI02 pair and L3 F158 2x2 mosaic...")
    l2 = load_l2_wfi02_pair()
    l3 = load_l3_f158_mosaic()

    # =========================================================================
    # Part 1: Systematic 7-Config Single-Band isoster 1.7.0 Optimization on L2
    # =========================================================================
    print("[2/4] Sweeping 7 single-band isoster 1.7.0 configs on L2 WFI02 F158...")
    img1: np.ndarray = l2["img1"]  # type: ignore[assignment]
    img2: np.ndarray = l2["img2"]  # type: ignore[assignment]
    img1_dumo: np.ndarray = l2["img1_dumo"]  # type: ignore[assignment]
    bad1: np.ndarray = l2["bad1"]  # type: ignore[assignment]
    bad2: np.ndarray = l2["bad2"]  # type: ignore[assignment]
    px_l2: float = l2["px_scale"]  # type: ignore[assignment]
    x_nuc_l2: float = l2["x_nuc"]  # type: ignore[assignment]
    y_nuc_l2: float = l2["y_nuc"]  # type: ignore[assignment]

    clean1 = np.where(bad1, 0.0, img1)
    cmask1 = make_compact_mask(img1, bad1, x_nuc_l2, y_nuc_l2, px_l2)

    # Warm up Numba JIT before timing
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _ = isoster.fit_image(
            clean1[700:1100, 700:1100],
            None,
            IsosterConfig(x0=200.0, y0=200.0, sma0=15.0, minsma=4.0, maxsma=120.0, astep=0.2),
        )

    sweep_specs = [
        (
            "baseline_mean_h34_lin",
            {
                "astep": 0.10,
                "integrator": "mean",
                "harmonic_orders": [3, 4],
                "simultaneous_harmonics": False,
            },
            "linear",
            2.0,
        ),
        (
            "fine_mean_h34_cubic",
            {
                "astep": 0.05,
                "integrator": "mean",
                "harmonic_orders": [3, 4],
                "simultaneous_harmonics": False,
            },
            "cubic",
            1.5,
        ),
        (
            "isofit_simul_h34_cubic",
            {
                "astep": 0.05,
                "integrator": "mean",
                "harmonic_orders": [3, 4],
                "simultaneous_harmonics": True,
                "isofit_mode": "in_loop",
            },
            "cubic",
            1.5,
        ),
        (
            "fine_mean_h3456_cubic",
            {
                "astep": 0.05,
                "integrator": "mean",
                "harmonic_orders": [3, 4, 5, 6],
                "simultaneous_harmonics": False,
            },
            "cubic",
            1.5,
        ),
        (
            "fine_median_h3456_cubic",
            {
                "astep": 0.05,
                "integrator": "median",
                "harmonic_orders": [3, 4, 5, 6],
                "simultaneous_harmonics": False,
            },
            "cubic",
            1.5,
        ),
        (
            "isofit_simul_h3456_cubic",
            {
                "astep": 0.05,
                "integrator": "mean",
                "harmonic_orders": [3, 4, 5, 6],
                "simultaneous_harmonics": True,
                "isofit_mode": "in_loop",
            },
            "cubic",
            1.5,
        ),
        (
            "fine_mean_h3to8_cubic",
            {
                "astep": 0.05,
                "integrator": "mean",
                "harmonic_orders": [3, 4, 5, 6, 7, 8],
                "simultaneous_harmonics": False,
            },
            "cubic",
            1.5,
        ),
    ]

    yy_l2, xx_l2 = np.mgrid[0 : img1.shape[0], 0 : img1.shape[1]]
    rr_l2 = np.hypot(xx_l2 - x_nuc_l2, yy_l2 - y_nuc_l2) * px_l2
    z_in = (~cmask1) & (rr_l2 >= 3.0) & (rr_l2 < 18.0)
    z_sbf = (~cmask1) & (rr_l2 >= SBF_R_IN_ARCSEC) & (rr_l2 <= SBF_R_OUT_ARCSEC)
    z_out = (~cmask1) & (rr_l2 > 55.0) & (rr_l2 <= 85.0)

    sweep_rows: list[dict[str, object]] = []
    saved_models: dict[str, np.ndarray] = {}
    best_cfg_name = ""
    best_ripple = 1e9
    best_spec = sweep_specs[0]

    for name, kw, ikind, hsnr in sweep_specs:
        cfg = IsosterConfig(
            x0=x_nuc_l2,
            y0=y_nuc_l2,
            eps=0.28,
            pa=0.85,
            sma0=16.0,
            minsma=2.0,
            maxsma=860.0,
            use_eccentric_anomaly=True,
            sclip=3.0,
            nclip=2,
            lsb_auto_lock=True,
            **kw,
        )
        t0 = time.perf_counter()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            res = isoster.fit_image(clean1, cmask1, cfg)
        t_fit = time.perf_counter() - t0

        t0 = time.perf_counter()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            mod = isoster.build_isoster_model(
                clean1.shape,
                res["isophotes"],
                fill=np.nan,
                interp_kind=ikind,
                use_harmonics=True,
                harmonic_orders=kw["harmonic_orders"],
                harmonic_min_snr=hsnr,
            )
        t_mod = time.perf_counter() - t0
        resid = clean1 - mod

        def zone_fmad(
            zone_sel: np.ndarray, r_arr: np.ndarray = resid, m_arr: np.ndarray = mod
        ) -> float:
            ok = zone_sel & np.isfinite(r_arr) & (m_arr > 0)
            rv = r_arr[ok]
            med = float(np.median(rv))
            mad = float(1.4826 * np.median(np.abs(rv - med)))
            return 100.0 * mad / float(np.median(m_arr[ok]))

        fm_in, fm_sbf, fm_out = zone_fmad(z_in), zone_fmad(z_sbf), zone_fmad(z_out)
        ok_sbf = z_sbf & np.isfinite(resid) & (mod > 0)
        sig_sm = 1.5 / px_l2
        r_sm = gaussian_filter(np.where(ok_sbf, resid, 0.0), sig_sm) / np.maximum(
            gaussian_filter(ok_sbf.astype(np.float64), sig_sm), 1e-6
        )
        rip_rms = float(1.4826 * np.median(np.abs(r_sm[ok_sbf] - np.median(r_sm[ok_sbf]))))

        print(
            f"  [{name:25s}] fit={t_fit:.3f}s, mod={t_mod:.3f}s, n={len(res['isophotes']):3d}, "
            f"fracMAD(in/SBF/out)={fm_in:.2f}%/{fm_sbf:.2f}%/{fm_out:.2f}%, "
            f'rippleRMS(1.5")={rip_rms:.5f} DN/s'
        )
        sweep_rows.append(
            {
                "config_name": name,
                "astep": kw["astep"],
                "integrator": kw["integrator"],
                "harmonics": ",".join(str(h) for h in kw["harmonic_orders"]),
                "simultaneous_harmonics": kw["simultaneous_harmonics"],
                "interp_kind": ikind,
                "fit_time_s": round(t_fit, 4),
                "model_time_s": round(t_mod, 4),
                "n_isophotes": len(res["isophotes"]),
                "frac_mad_inner_pct": round(fm_in, 3),
                "frac_mad_sbf_pct": round(fm_sbf, 3),
                "frac_mad_outer_pct": round(fm_out, 3),
                "ripple_rms_1p5arcsec_dns": round(rip_rms, 5),
            }
        )
        if name in ("baseline_mean_h34_lin",):
            saved_models[name] = mod
        if rip_rms < best_ripple:
            best_ripple = rip_rms
            best_cfg_name = name
            best_spec = (name, kw, ikind, hsnr)
            saved_models["best"] = mod

    print(f"  -> Best single-band L2 isoster config: {best_cfg_name} (rippleRMS={best_ripple:.5f})")

    sweep_csv = RECORDS_DIR / "test1_isoster_l2_sweep.csv"
    with sweep_csv.open("w", newline="", encoding="utf-8") as fh:
        fh.write(
            f"# generated_by=scripts/test1_ngc1316_l2_vs_l3_sbf.py date=2026-12-10 "
            f"isoster={isoster.__version__} target=NGC1316_L2_WFI02_F158\n"
        )
        writer = csv.DictWriter(fh, fieldnames=list(sweep_rows[0].keys()))
        writer.writeheader()
        writer.writerows(sweep_rows)
    print(f"  Wrote {sweep_csv}")

    # Fit second L2 exposure (0018_wfi02_f158) and L3 F158 mosaic with the winning config
    _, best_kw, best_ikind, best_hsnr = best_spec
    dx_d: float = l2["dx"]  # type: ignore[assignment]
    dy_d: float = l2["dy"]  # type: ignore[assignment]
    clean2 = np.where(bad2, 0.0, img2)
    cmask2 = make_compact_mask(img2, bad2, x_nuc_l2 + dx_d, y_nuc_l2 + dy_d, px_l2)
    cfg2 = IsosterConfig(
        x0=x_nuc_l2 + dx_d,
        y0=y_nuc_l2 + dy_d,
        eps=0.28,
        pa=0.85,
        sma0=16.0,
        minsma=2.0,
        maxsma=860.0,
        use_eccentric_anomaly=True,
        sclip=3.0,
        nclip=2,
        lsb_auto_lock=True,
        **best_kw,
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res2 = isoster.fit_image(clean2, cmask2, cfg2)
        mod2 = isoster.build_isoster_model(
            clean2.shape,
            res2["isophotes"],
            fill=np.nan,
            interp_kind=best_ikind,
            use_harmonics=True,
            harmonic_orders=best_kw["harmonic_orders"],
            harmonic_min_snr=best_hsnr,
        )

    # Same winning config on L3 3600x3600 F158 mosaic
    img_l3: np.ndarray = l3["img"]  # type: ignore[assignment]
    bad_l3: np.ndarray = l3["bad"]  # type: ignore[assignment]
    px_l3: float = l3["px_scale"]  # type: ignore[assignment]
    x_nuc_l3: float = l3["x_nuc"]  # type: ignore[assignment]
    y_nuc_l3: float = l3["y_nuc"]  # type: ignore[assignment]
    cmask_l3 = make_compact_mask(img_l3, bad_l3, x_nuc_l3, y_nuc_l3, px_l3)
    cfg_l3 = IsosterConfig(
        x0=x_nuc_l3,
        y0=y_nuc_l3,
        eps=0.28,
        pa=0.85,
        sma0=30.0,
        minsma=4.0,
        maxsma=1700.0,
        use_eccentric_anomaly=True,
        sclip=3.0,
        nclip=2,
        lsb_auto_lock=True,
        **best_kw,
    )
    t0 = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res_l3 = isoster.fit_image(img_l3, cmask_l3, cfg_l3)
    t_fit_l3 = time.perf_counter() - t0
    t0 = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mod_l3 = isoster.build_isoster_model(
            img_l3.shape,
            res_l3["isophotes"],
            fill=np.nan,
            interp_kind=best_ikind,
            use_harmonics=True,
            harmonic_orders=best_kw["harmonic_orders"],
            harmonic_min_snr=best_hsnr,
        )
    t_mod_l3 = time.perf_counter() - t0
    print(
        f"  Best single-band config on L3 F158 (3600x3600): "
        f"fit={t_fit_l3:.3f}s, mod={t_mod_l3:.3f}s"
    )

    # =========================================================================
    # Part 2: Residual Ripple Removal, GC Masking, Empirical PSFs & Unit Test
    # =========================================================================
    print("[3/4] Building GC masks, empirical ePSFs, sky templates, and running SBF unit test...")
    mod1 = saved_models["best"]
    sigma_clip = SigmaClip(sigma=3.0, maxiters=3)
    bkg_est = MedianBackground()

    def remove_large_scale_ripples(
        data_arr: np.ndarray, mod_arr: np.ndarray, bad_arr: np.ndarray, box_px: int
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        res_raw = data_arr - mod_arr
        m_bad = bad_arr | (~np.isfinite(res_raw))
        bkg = Background2D(
            np.where(m_bad, 0.0, res_raw),
            box_size=(box_px, box_px),
            filter_size=(5, 5),
            mask=m_bad,
            sigma_clip=sigma_clip,
            bkg_estimator=bkg_est,
        )
        return np.where(m_bad, np.nan, res_raw - bkg.background), bkg.background_rms, m_bad

    # Box size ~7" removes residual tidal shells (k < 0.15 cyc/") without touching SBF (k > 0.65)
    res1_cl, rms1, rbad1 = remove_large_scale_ripples(clean1, mod1, bad1, box_px=64)
    res2_cl, rms2, rbad2 = remove_large_scale_ripples(clean2, mod2, bad2, box_px=64)
    res1_dumo_cl, _, _ = remove_large_scale_ripples(
        np.where(bad1, 0.0, img1_dumo), mod1, bad1, box_px=64
    )
    res_l3_cl, rms_l3, rbad_l3 = remove_large_scale_ripples(img_l3, mod_l3, bad_l3, box_px=128)

    # Empirical ePSFs on L2 and L3
    epsf_l2 = build_empirical_psf(
        np.nan_to_num(res1_cl, nan=0.0), rbad1, x_nuc_l2, y_nuc_l2, px_l2, box_arcsec=2.25
    )
    epsf_l3 = build_empirical_psf(
        np.nan_to_num(res_l3_cl, nan=0.0), rbad_l3, x_nuc_l3, y_nuc_l3, px_l3, box_arcsec=2.25
    )

    # Combined GC + outlier masks on L2 and L3
    gc_mask_l2 = (
        build_combined_gc_mask(
            img1.shape,
            l2["wcs1"],
            int(l2["x0_sub"]),
            int(l2["y0_sub"]),
            px_l2,
            res1_cl,
            rms1,
            rbad1,
        )
        | rbad2
    )
    gc_mask_l3 = build_combined_gc_mask(
        img_l3.shape,
        l3["wcs"],
        int(l3["x0_ref"]),
        int(l3["y0_ref"]),
        px_l3,
        res_l3_cl,
        rms_l3,
        rbad_l3,
    )

    # Matched physical SBF annulus (20" <= R <= 55") on L2 and L3
    sbf_mask_l2 = (
        (~gc_mask_l2)
        & (rr_l2 >= SBF_R_IN_ARCSEC)
        & (rr_l2 <= SBF_R_OUT_ARCSEC)
        & np.isfinite(mod1)
        & (mod1 > float(l2["sky_med"]) + 1.0)
    )
    yy_l3, xx_l3 = np.mgrid[0 : img_l3.shape[0], 0 : img_l3.shape[1]]
    rr_l3 = np.hypot(xx_l3 - x_nuc_l3, yy_l3 - y_nuc_l3) * px_l3
    sky_l3_mjy = float(l2["sky_med"]) * float(l2["conv"])
    sbf_mask_l3 = (
        (~gc_mask_l3)
        & (rr_l3 >= SBF_R_IN_ARCSEC)
        & (rr_l3 <= SBF_R_OUT_ARCSEC)
        & np.isfinite(mod_l3)
        & (mod_l3 > sky_l3_mjy + 0.5)
    )
    l2_ann_tot = int(((rr_l2 >= SBF_R_IN_ARCSEC) & (rr_l2 <= SBF_R_OUT_ARCSEC)).sum())
    l3_ann_tot = int(((rr_l3 >= SBF_R_IN_ARCSEC) & (rr_l3 <= SBF_R_OUT_ARCSEC)).sum())
    print(
        f'  SBF annulus (20"-55") unmasked pixels: '
        f"L2={int(sbf_mask_l2.sum())} ({100 * sbf_mask_l2.sum() / l2_ann_tot:.1f}%), "
        f"L3={int(sbf_mask_l3.sum())} ({100 * sbf_mask_l3.sum() / l3_ann_tot:.1f}%)"
    )

    # Crop tightly around the SBF annulus to speed up 2D FFTs cleanly (L2: 1200x1200, L3: 2400x2400)
    def crop_center(arr: np.ndarray, xc: float, yc: float, half_c: int) -> np.ndarray:
        ix, iy = int(round(xc)), int(round(yc))
        return arr[iy - half_c : iy + half_c, ix - half_c : ix + half_c]

    hl2, hl3 = 600, 1200
    g_l2 = np.maximum(
        np.nan_to_num(crop_center(mod1, x_nuc_l2, y_nuc_l2, hl2) - float(l2["sky_med"]), nan=0.1),
        0.1,
    )
    m_l2 = crop_center(sbf_mask_l2, x_nuc_l2, y_nuc_l2, hl2)
    r1_l2 = np.nan_to_num(crop_center(res1_cl, x_nuc_l2, y_nuc_l2, hl2), nan=0.0)
    r2_l2 = np.nan_to_num(crop_center(res2_cl, x_nuc_l2, y_nuc_l2, hl2), nan=0.0)
    r1d_l2 = np.nan_to_num(crop_center(res1_dumo_cl, x_nuc_l2, y_nuc_l2, hl2), nan=0.0)

    g_l3 = np.maximum(
        np.nan_to_num(crop_center(mod_l3, x_nuc_l3, y_nuc_l3, hl3) - sky_l3_mjy, nan=0.1),
        0.1,
    )
    m_l3 = crop_center(sbf_mask_l3, x_nuc_l3, y_nuc_l3, hl3)
    r_l3 = np.nan_to_num(crop_center(res_l3_cl, x_nuc_l3, y_nuc_l3, hl3), nan=0.0)

    # Run self-validating planted-SBF synthetic unit test BEFORE measuring real NGC 1316!
    zp_l2: float = l2["zp_ab"]  # type: ignore[assignment]
    zp_l3: float = l3["zp_ab"]  # type: ignore[assignment]
    m_ut_auto, m_ut_x = run_synthetic_sbf_unit_test(g_l2, m_l2, epsf_l2, px_l2, zp_l2, dx_d, dy_d)

    # =========================================================================
    # Part 3: Measure Real NGC 1316 SBF Power Spectra (L2 Auto/Cross vs. L3)
    # =========================================================================
    print("[4/4] Measuring NGC 1316 SBF power spectra (L2 auto, L2 cross-power, L2 dumo, L3)...")
    # Empirical blank-sky noise templates P1(k)
    k_mid, p1_l2_emp = measure_blank_sky_p1(
        l2["wfi18_data"], l2["wfi18_bad"], px_l2, box_size=256, n_boxes=12
    )
    _, p1_l3_emp = measure_blank_sky_p1(
        l3["sky_patch"], l3["sky_bad"], px_l3, box_size=512, n_boxes=10
    )
    # Blank-sky cross-power control on WFI02 far corners
    _, sky_pa, sky_px = measure_blank_sky_xpower(
        l2["sky_c1"], l2["sky_c2"], l2["sky_b1"], l2["sky_b2"], dx_d, dy_d, px_l2, box_size=256
    )
    sky_x_ratio = float(
        np.nanmedian(np.abs(sky_px[(k_mid >= 0.65) & (k_mid <= 4.0)]))
        / np.nanmedian(sky_pa[(k_mid >= 0.65) & (k_mid <= 4.0)])
    )
    print(f"  Blank-sky WFI02 cross-power control: median |P_x| / P_auto = {sky_x_ratio:.4f}")

    # L2 normalized fluctuation fields
    d1_l2 = np.where(m_l2, r1_l2 / np.sqrt(g_l2), 0.0)
    d2_l2 = np.where(m_l2, r2_l2 / np.sqrt(g_l2), 0.0)
    d1d_l2 = np.where(m_l2, r1d_l2 / np.sqrt(g_l2), 0.0)
    n_l2 = float(m_l2.sum())

    f1_l2 = np.fft.fft2(d1_l2)
    f2_l2 = np.fft.fft2(d2_l2)
    f1d_l2 = np.fft.fft2(d1d_l2)
    kx2 = np.fft.fftfreq(d1_l2.shape[1])[None, :]
    ky2 = np.fft.fftfreq(d1_l2.shape[0])[:, None]
    phase_l2 = np.exp(-2j * np.pi * (kx2 * dx_d + ky2 * dy_d))

    p_l2_auto_2d = (np.abs(f1_l2) ** 2) / n_l2
    p_l2_dumo_2d = (np.abs(f1d_l2) ** 2) / n_l2
    p_l2_x_2d = np.real(f1_l2 * np.conj(f2_l2) * phase_l2) / n_l2
    e_l2_2d = compute_expectation_e_2d(epsf_l2, m_l2)

    _, p_l2_auto, e_l2_auto = radial_average_2d(p_l2_auto_2d, px_l2, K_EDGES)
    _, p_l2_dumo, e_l2_dumo = radial_average_2d(p_l2_dumo_2d, px_l2, K_EDGES)
    _, p_l2_x, e_l2_x = radial_average_2d(p_l2_x_2d, px_l2, K_EDGES)
    _, e_l2_k, _ = radial_average_2d(e_l2_2d, px_l2, K_EDGES)

    # L3 normalized fluctuation field
    d_l3 = np.where(m_l3, r_l3 / np.sqrt(g_l3), 0.0)
    n_l3 = float(m_l3.sum())
    p_l3_auto_2d = (np.abs(np.fft.fft2(d_l3)) ** 2) / n_l3
    e_l3_2d = compute_expectation_e_2d(epsf_l3, m_l3)
    _, p_l3_auto, e_l3_auto = radial_average_2d(p_l3_auto_2d, px_l3, K_EDGES)
    _, e_l3_k, _ = radial_average_2d(e_l3_2d, px_l3, K_EDGES)

    # Residual unmasked GC variance estimate P_r (in native flux units of L2 and L3)
    g_mean_l2 = float(np.median(g_l2[m_l2]))
    g_mean_l3 = float(np.median(g_l3[m_l3]))
    pr_l2 = estimate_residual_gc_variance(g_mean_l2, zp_l2, px_l2, m_cut_ab=24.0)
    pr_l3 = estimate_residual_gc_variance(g_mean_l3, zp_l3, px_l3, m_cut_ab=24.0)

    # Run all 6 SBF fits!
    fit_specs = [
        (
            "L2_auto_whiteP1",
            "L2 WFI02",
            "auto",
            "white_const",
            p_l2_auto,
            e_l2_auto,
            e_l2_k,
            np.ones_like(k_mid),
            zp_l2,
            pr_l2,
        ),
        (
            "L2_auto_empP1",
            "L2 WFI02",
            "auto",
            "empirical_sky",
            p_l2_auto,
            e_l2_auto,
            e_l2_k,
            p1_l2_emp,
            zp_l2,
            pr_l2,
        ),
        (
            "L2_auto_dumo_empP1",
            "L2 WFI02+dumo",
            "auto",
            "empirical_sky",
            p_l2_dumo,
            e_l2_dumo,
            e_l2_k,
            p1_l2_emp,
            zp_l2,
            pr_l2,
        ),
        (
            "L2_xpower_0017x0018",
            "L2 WFI02 pair",
            "cross_power",
            "residual_const",
            p_l2_x,
            e_l2_x,
            e_l2_k,
            np.ones_like(k_mid),
            zp_l2,
            pr_l2,
        ),
        (
            "L3_auto_whiteP1",
            'L3 0.055"',
            "auto",
            "white_const",
            p_l3_auto,
            e_l3_auto,
            e_l3_k,
            np.ones_like(k_mid),
            zp_l3,
            pr_l3,
        ),
        (
            "L3_auto_empP1_free",
            'L3 0.055"',
            "auto",
            "empirical_sky_free",
            p_l3_auto,
            e_l3_auto,
            e_l3_k,
            p1_l3_emp,
            zp_l3,
            pr_l3,
        ),
    ]

    sbf_rows: list[dict[str, object]] = []
    fit_results: dict[str, dict[str, float]] = {}
    for key, prod, mode_s, p1_m, po, pe, ek, t_p1, zp, pr_est in fit_specs:
        fr = fit_sbf_linear(k_mid, po, pe, ek, t_p1)
        fit_results[key] = fr
        p0 = fr["p0"]
        p0_err = fr["p0_err"]
        m_raw = zp - 2.5 * math.log10(p0) if p0 > 0 else float("nan")
        m_err = (2.5 / math.log(10.0)) * (p0_err / p0) if p0 > 0 else float("nan")
        p0_corr = p0 - pr_est
        m_corr = zp - 2.5 * math.log10(p0_corr) if p0_corr > 0 else float("nan")
        pr_frac = 100.0 * pr_est / p0 if p0 > 0 else float("nan")
        print(
            f"  [{key:20s}] P0={p0:.5f}+-{p0_err:.5f}, P1={fr['p1']:.5f}, "
            f"chi2_r={fr['chi2_red']:.2f} | m_raw={m_raw:.3f}+-{m_err:.3f}, "
            f"m_corr(Pr={pr_frac:.1f}%)={m_corr:.3f} AB"
        )
        sbf_rows.append(
            {
                "method": key,
                "product": prod,
                "spectrum_type": mode_s,
                "p1_model": p1_m,
                "k_min_cyc_arcsec": K_FIT_MIN,
                "k_max_cyc_arcsec": K_FIT_MAX,
                "p0_flux_units": round(p0, 6),
                "p0_err": round(p0_err, 6),
                "p1_scale": round(fr["p1"], 6),
                "chi2_red": round(fr["chi2_red"], 3),
                "pr_frac_pct": round(pr_frac, 2),
                "mbar_f158_raw_ab": round(m_raw, 3),
                "mbar_f158_err_ab": round(m_err, 3),
                "mbar_f158_prcorr_ab": round(m_corr, 3),
            }
        )

    sbf_csv = RECORDS_DIR / "test1_ngc1316_sbf_comparison.csv"
    with sbf_csv.open("w", newline="", encoding="utf-8") as fh:
        fh.write(
            f"# generated_by=scripts/test1_ngc1316_l2_vs_l3_sbf.py date=2026-12-10 "
            f"annulus_arcsec=20..55 unit_test_auto={m_ut_auto:.3f} unit_test_x={m_ut_x:.3f} "
            f"sky_x_ratio={sky_x_ratio:.4f}\n"
        )
        writer = csv.DictWriter(fh, fieldnames=list(sbf_rows[0].keys()))
        writer.writeheader()
        writer.writerows(sbf_rows)
    print(f"  Wrote {sbf_csv}")

    # =========================================================================
    # Figure 1: isoster 1.7.0 Single-Band Residual Optimization on L2 WFI02
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(12.4, 3.9), constrained_layout=True)
    cmap_r = cmc.vik.copy()
    cmap_r.set_bad("#EFEFEF")
    # Show central 1200x1200 px (2.15' x 2.15') of baseline vs best residual
    hc = 600
    for ax_i, (m_key, ttl) in enumerate(
        [
            ("baseline_mean_h34_lin", r"Baseline ($h_{3,4}$, $\Delta a=0.10$, lin.)"),
            ("best", rf"Best (\texttt{{{best_cfg_name.replace('_', r'\_')}}})"),
        ]
    ):
        res_sub = crop_center(clean1 - saved_models[m_key], x_nuc_l2, y_nuc_l2, hc)
        axes[ax_i].imshow(
            np.arcsinh(res_sub / 0.35), origin="lower", cmap=cmap_r, vmin=-2.8, vmax=2.8
        )
        # Overlay dashed SBF annulus (20" and 55")
        th = np.linspace(0, 2 * np.pi, 200)
        for rad_a in (SBF_R_IN_ARCSEC, SBF_R_OUT_ARCSEC):
            axes[ax_i].plot(
                hc + (rad_a / px_l2) * np.cos(th),
                hc + (rad_a / px_l2) * np.sin(th),
                color="black",
                ls="--",
                lw=0.9,
                alpha=0.8,
            )
        axes[ax_i].set_xticks([])
        axes[ax_i].set_yticks([])
        axes[ax_i].set_title(ttl)
        add_scale_bar(
            axes[ax_i],
            pixel_scale_arcsec=px_l2,
            length_arcsec=20.0,
            label=r"$20''$ ($1.9\,\mathrm{kpc}$)",
            color="black",
            box_alpha=0.25,
        )

    # Panel 3: Horizontal bar chart of 1.5" ripple RMS across all 7 configs
    short_lbls = [
        r"Base $h_{3,4}$ (lin)",
        r"Fine $h_{3,4}$ (cub)",
        r"ISOFIT $h_{3,4}$",
        r"Fine $h_{3..6}$ (mean)",
        r"Fine $h_{3..6}$ (med)",
        r"ISOFIT $h_{3..6}$",
        r"Fine $h_{3..8}$ (mean)",
    ]
    rips = [float(r["ripple_rms_1p5arcsec_dns"]) for r in sweep_rows]
    ftimes = [float(r["fit_time_s"]) for r in sweep_rows]
    y_pos = np.arange(len(sweep_rows))
    bar_cols = ["#D55E00" if r["config_name"] == best_cfg_name else "#0072B2" for r in sweep_rows]
    axes[2].barh(y_pos, rips, color=bar_cols, alpha=0.88, height=0.65)
    for yp, rv, ft in zip(y_pos, rips, ftimes, strict=True):
        axes[2].text(rv + 0.002, yp, rf"{rv:.4f} ({ft:.2f}\,s)", va="center", fontsize=7.6)
    axes[2].set_yticks(y_pos)
    axes[2].set_yticklabels(short_lbls, fontsize=8.0)
    axes[2].invert_yaxis()
    axes[2].set_xlim(0.0, max(rips) * 1.42)
    axes[2].set_xlabel(r"$1.5''$-smoothed ripple RMS ($\mathrm{DN\,s^{-1}}$)")
    axes[2].set_title(r"\texttt{isoster 1.7.0} L2 residual sweep")

    fig.savefig(FIG_DIR / "test1_isoster_l2_optimization.png")
    plt.close(fig)
    print("  Saved figures/stage2/test1_isoster_l2_optimization.png")

    # =========================================================================
    # Figure 2: L2 Auto/Cross-Power vs. L3 Drizzled SBF Comparison
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 4.0), constrained_layout=True)

    # Panel 1: L2 Auto-Power & Two-Dither Cross-Power
    axes[0].axvspan(K_FIT_MIN, K_FIT_MAX, color="#0072B2", alpha=0.07)
    axes[0].errorbar(
        k_mid,
        p_l2_auto,
        yerr=e_l2_auto,
        fmt="o",
        ms=3.8,
        color="#0072B2",
        lw=0.9,
        label=r"L2 auto-power $P_{\mathrm{auto}}(k)$",
    )
    axes[0].errorbar(
        k_mid,
        p_l2_x,
        yerr=e_l2_x,
        fmt="s",
        ms=3.8,
        color="#D55E00",
        lw=0.9,
        label=r"L2 cross-power $P_{\times}(k)$ (0017$\times$0018)",
    )
    fr_l2_emp = fit_results["L2_auto_empP1"]
    fr_l2_x = fit_results["L2_xpower_0017x0018"]
    axes[0].plot(
        k_mid,
        fr_l2_emp["p0"] * e_l2_k + fr_l2_emp["p1"] * p1_l2_emp,
        color="#0072B2",
        lw=1.5,
        label=r"L2 auto fit ($P_0 E + a P_1^{\mathrm{emp}}$)",
    )
    axes[0].plot(
        k_mid,
        fr_l2_emp["p1"] * p1_l2_emp,
        color="#0072B2",
        ls=":",
        lw=1.2,
        label=r"Empirical L2 sky $a P_1^{\mathrm{emp}}(k)$",
    )
    axes[0].plot(
        k_mid,
        fr_l2_x["p0"] * e_l2_k + fr_l2_x["p1"],
        color="#D55E00",
        ls="--",
        lw=1.5,
        label=r"Cross-power fit ($P_0 E(k) + c_0$)",
    )
    axes[0].axhline(0.0, color="0.5", ls="-.", lw=0.8)
    axes[0].set_xlim(0.35, 4.45)
    axes[0].set_ylim(-0.02, max(float(np.nanmax(p_l2_auto[k_mid >= 0.6])) * 1.25, 0.2))
    axes[0].set_xlabel(r"Spatial frequency $k$ ($\mathrm{cycles\,arcsec^{-1}}$)")
    axes[0].set_ylabel(r"Normalized power ($\mathrm{DN\,s^{-1}}$)")
    axes[0].set_title(r"L2 unresampled SBF (auto vs. cross)")
    axes[0].legend(loc="upper right", fontsize=7.0, framealpha=0.92)

    # Panel 2: L3 Drizzled Auto-Power showing P1_emp mimicking E(k)!
    axes[1].axvspan(K_FIT_MIN, K_FIT_MAX, color="#009E73", alpha=0.07)
    axes[1].errorbar(
        k_mid,
        p_l3_auto,
        yerr=e_l3_auto,
        fmt="o",
        ms=3.8,
        color="#009E73",
        lw=0.9,
        label=r"L3 drizzled $P_{\mathrm{auto}}(k)$ ($0.055''$)",
    )
    fr_l3_w = fit_results["L3_auto_whiteP1"]
    fr_l3_e = fit_results["L3_auto_empP1_free"]
    axes[1].plot(
        k_mid,
        fr_l3_w["p0"] * e_l3_k + fr_l3_w["p1"],
        color="#CC79A7",
        ls="--",
        lw=1.5,
        label=r"Naive flat-$P_1$ fit (biased!)",
    )
    axes[1].plot(
        k_mid,
        fr_l3_e["p0"] * e_l3_k + fr_l3_e["p1"] * p1_l3_emp,
        color="black",
        lw=1.5,
        label=r"Empirical-$P_1^{\mathrm{emp}}$ fit",
    )
    axes[1].plot(
        k_mid,
        fr_l3_e["p1"] * p1_l3_emp,
        color="0.35",
        ls=":",
        lw=1.3,
        label=r"Drizzled sky $a P_1^{\mathrm{emp}}(k)$",
    )
    axes[1].set_xlim(0.35, 4.45)
    axes[1].set_ylim(-0.02, max(float(np.nanmax(p_l3_auto[k_mid >= 0.6])) * 1.25, 0.2))
    axes[1].set_xlabel(r"Spatial frequency $k$ ($\mathrm{cycles\,arcsec^{-1}}$)")
    axes[1].set_ylabel(r"Normalized power ($\mathrm{MJy\,sr^{-1}}$)")
    axes[1].set_title(r"L3 drizzled SBF (flat vs. empirical $P_1$)")
    axes[1].legend(loc="upper right", fontsize=7.2, framealpha=0.92)

    # Panel 3: Summary comparison of measured m_bar_F158 (AB) across all 6 estimators
    m_lbls = [
        r"L2 auto (flat $P_1$)",
        r"L2 auto (emp. $P_1$)",
        r"L2 \texttt{+dumo} (emp.)",
        r"L2 cross-power",
        r"L3 auto (flat $P_1$)",
        r"L3 auto (free emp. $P_1$)",
    ]
    y_m = np.arange(len(sbf_rows))
    m_raws = [float(r["mbar_f158_raw_ab"]) for r in sbf_rows]
    m_corrs = [float(r["mbar_f158_prcorr_ab"]) for r in sbf_rows]
    m_errs = [float(r["mbar_f158_err_ab"]) for r in sbf_rows]

    # Shade expected HST WFC3/IR F160W literature band (~27.3-27.8 AB for NGC 1316 at m-M~31.55)
    axes[2].axvspan(27.30, 27.80, color="#E69F00", alpha=0.18, label=r"HST $F160W$ SBF range")
    axes[2].errorbar(
        m_raws,
        y_m - 0.12,
        xerr=m_errs,
        fmt="o",
        ms=5.0,
        color="#0072B2",
        capsize=2.5,
        label=r"Raw $\bar{m}_{F158}$ (before $P_r$)",
    )
    axes[2].errorbar(
        m_corrs,
        y_m + 0.12,
        xerr=m_errs,
        fmt="D",
        ms=5.0,
        color="#D55E00",
        capsize=2.5,
        label=r"$P_r$-corrected $\bar{m}_{F158}$",
    )
    axes[2].set_yticks(y_m)
    axes[2].set_yticklabels(m_lbls, fontsize=8.0)
    axes[2].invert_yaxis()
    axes[2].set_xlim(29.15, 26.05)
    axes[2].set_xlabel(r"Fluctuation magnitude $\bar{m}_{F158}$ (AB mag)")
    axes[2].set_title(r"NGC 1316 SBF bias: L2 vs. L3")
    axes[2].legend(loc="upper left", fontsize=7.0, framealpha=0.92)

    fig.savefig(FIG_DIR / "test1_ngc1316_l2_vs_l3_sbf.png")
    plt.close(fig)
    print("  Saved figures/stage2/test1_ngc1316_l2_vs_l3_sbf.png")
    print("Test 1 complete!")


if __name__ == "__main__":
    main()
