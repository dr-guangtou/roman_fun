"""Run Stage 2 commissioning systematics QA on cached NGC 1316, NGC 300, and Abell 3128 data.

Quantitatively measures and plots:
1. Full-SCA detector & background QA: L2 ``dumo`` distribution, ``ref_pix`` horizontal banding,
   coarse L-flat gradient, and ``WFI18`` first-read transient bottom residual.
2. Empirical PSF FWHM across all bands on NGC 1316 (Nov 10) vs. NGC 300 (Nov 5 AMS thermal
   bump check) compared against RDox nominal specs and STPSF v2.3.1, plus BFE FWHM-vs-flux.
3. 2D empty-sky noise power spectrum P_1(k) comparing unresampled L2 _cal.asdf (H4RG-10 IPC
   roll-off) vs. drizzled L3 _coadd.asdf (resampling correlation), plus box-binning covariance.

Outputs:
- ``records/stage2_systematics_qa.csv``
- ``records/stage2_psf_qa.csv``
- ``records/stage2_noise_power_spectrum.csv``
- ``figures/stage2/qa_detector_dumo_banding_lflat.png``
- ``figures/stage2/qa_psf_nov5_and_bfe.png``
- ``figures/stage2/qa_sbf_noise_power_spectrum.png``

Usage:
    uv run --locked python scripts/run_stage2_systematics_qa.py
"""

import csv
from pathlib import Path

import cmcrameri.cm as cmc
import matplotlib.pyplot as plt
import numpy as np
import roman_datamodels as rdm
from astropy.stats import sigma_clipped_stats
from make_roman_cutout_bundle import (
    build_empirical_psf,
    compute_stpsf_model,
    fit_circular_moffat_or_gauss_fwhm,
)
from plot_style import apply_roman_plot_style

REPO_ROOT = Path(__file__).resolve().parents[1]
DL_ROOT = Path("/Users/shuang/data/roman/downloads")
RECORDS_DIR = REPO_ROOT / "records"
FIG_DIR = REPO_ROOT / "figures" / "stage2"

NOMINAL_PSF_MAS = {
    "F062": 58.0,
    "F087": 73.0,
    "F106": 87.0,
    "F129": 106.0,
    "F146": 105.0,
    "F158": 128.0,
    "F184": 146.0,
    "F213": 169.0,
}
FILTER_PIVOT_UM = {
    "F062": 0.6291,
    "F087": 0.8696,
    "F106": 1.0567,
    "F129": 1.2901,
    "F146": 1.4378,
    "F158": 1.5749,
    "F184": 1.8394,
    "F213": 2.1230,
}


def load_roman_image(path: Path) -> dict:
    """Load science data, float32-cast error/dumo, good mask, and key metadata."""
    with rdm.open(path) as dm:
        data = np.asarray(dm.data, dtype=np.float32)
        err = (
            np.asarray(dm.err, dtype=np.float32)
            if hasattr(dm, "err") and dm.err is not None
            else None
        )
        dumo = (
            np.asarray(dm.dumo, dtype=np.float32)
            if hasattr(dm, "dumo") and dm.dumo is not None
            else None
        )
        chisq = (
            np.asarray(dm.chisq, dtype=np.float32)
            if hasattr(dm, "chisq") and dm.chisq is not None
            else None
        )
        if hasattr(dm, "dq") and dm.dq is not None:
            good = (np.asarray(dm.dq) & 1) == 0
        elif hasattr(dm, "weight") and dm.weight is not None:
            good = np.asarray(dm.weight) > 0
        else:
            good = np.isfinite(data)
        good = good & np.isfinite(data)
        meta = dm.meta
        px_scale = (
            float(meta.wcsinfo.pixel_scale) * 3600.0
            if "wcsinfo" in meta and getattr(meta.wcsinfo, "pixel_scale", None)
            else 0.11
        )
        return {
            "path": path,
            "data": data,
            "err": err,
            "dumo": dumo,
            "chisq": chisq,
            "good": good,
            "pixel_scale_arcsec": px_scale,
            "model": type(dm).__name__,
            "element": str(meta.instrument.optical_element),
            "detector": str(getattr(meta.instrument, "detector", "SKYCELL")),
            "cal_ver": str(meta.get("calibration_software_version", "")),
            "crds_ctx": str(meta.get("ref_file", {}).get("crds", {}).get("context", "")),
            "obs_start": str(getattr(meta.exposure, "start_time", ""))[:19]
            if "exposure" in meta
            else "",
        }


def select_clean_sky_boxes(
    data: np.ndarray,
    good: np.ndarray,
    box_size: int = 256,
    n_boxes: int = 12,
) -> list[np.ndarray]:
    """Select the quietest source-free interior boxes for 2D sky noise power spectrum."""
    ny, nx = data.shape
    candidates: list[tuple[float, np.ndarray]] = []
    step = box_size
    for y0 in range(256, ny - box_size - 256, step):
        for x0 in range(256, nx - box_size - 256, step):
            patch = data[y0 : y0 + box_size, x0 : x0 + box_size]
            pmask = good[y0 : y0 + box_size, x0 : x0 + box_size]
            if pmask.mean() < 0.985:
                continue
            vals = patch[pmask]
            med = float(np.median(vals))
            mad = float(1.4826 * np.median(np.abs(vals - med)))
            if mad <= 0:
                continue
            # Reject boxes containing bright stars/galaxies (high positive tail)
            p99 = float(np.percentile(vals, 99.0))
            if (p99 - med) > 5.0 * mad:
                continue
            # Clip residual >3.5 sigma outliers to median for clean FFT noise floor
            clean = patch.copy()
            bad = (~pmask) | (np.abs(clean - med) > 3.5 * mad)
            clean[bad] = med
            clean -= np.mean(clean)
            score = mad * (1.0 + 3.0 * bad.mean())
            candidates.append((score, clean))
    candidates.sort(key=lambda item: item[0])
    return [c[1] for c in candidates[:n_boxes]]


def azimuthal_power_spectrum_2d(boxes: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    """Compute mean azimuthally averaged 2D power spectrum P(k) over sky boxes."""
    size = boxes[0].shape[0]
    window_1d = np.hanning(size)
    window_2d = np.outer(window_1d, window_1d)
    w_norm = float(np.sum(window_2d**2))

    psd_accum = np.zeros((size, size), dtype=np.float64)
    for box in boxes:
        fft2 = np.fft.fftshift(np.fft.fft2(box * window_2d))
        psd_accum += (np.abs(fft2) ** 2) / w_norm
    psd_mean = psd_accum / len(boxes)

    ky = np.fft.fftshift(np.fft.fftfreq(size))
    kx = np.fft.fftshift(np.fft.fftfreq(size))
    kxx, kyy = np.meshgrid(kx, ky)
    kr = np.hypot(kxx, kyy)

    k_edges = np.linspace(0.03, 0.50, 32)
    k_centers = 0.5 * (k_edges[:-1] + k_edges[1:])
    p_radial = np.zeros_like(k_centers)
    for idx in range(len(k_centers)):
        ring = (kr >= k_edges[idx]) & (kr < k_edges[idx + 1])
        p_radial[idx] = float(np.median(psd_mean[ring])) if np.any(ring) else float("nan")
    return k_centers, p_radial


def box_covariance_curve(boxes: list[np.ndarray], scales: tuple[int, ...] = (1, 2, 4, 8, 16)):
    """Measure ratio of empirical binned std to white-noise expectation sigma_1 / N."""
    ratios = []
    for scale in scales:
        r_vals = []
        for box in boxes:
            s1 = float(np.std(box))
            if s1 <= 0:
                continue
            n_sub = box.shape[0] // scale
            trimmed = box[: n_sub * scale, : n_sub * scale]
            binned = trimmed.reshape(n_sub, scale, n_sub, scale).mean(axis=(1, 3))
            s_bin = float(np.std(binned))
            white_expect = s1 / scale
            r_vals.append(s_bin / white_expect)
        ratios.append(float(np.median(r_vals)) if r_vals else float("nan"))
    return np.array(scales, dtype=float), np.array(ratios, dtype=float)


def main() -> None:
    apply_roman_plot_style()
    RECORDS_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    # =========================================================================
    # 1. Detector, DUMO, Banding & WFI18 Transient QA
    # =========================================================================
    print("[1/3] Running detector, DUMO, banding, and WFI18 QA...")
    ngc1316_wfi10_f158 = load_roman_image(
        DL_ROOT / "ngc1316" / "L2" / "r0106001001001003001_0001_wfi10_f158_cal.asdf"
    )
    ngc1316_wfi18_f158 = load_roman_image(
        DL_ROOT / "ngc1316" / "L2" / "r0106001001001003001_0001_wfi18_f158_cal.asdf"
    )
    ngc300_wfi01_f158 = load_roman_image(
        DL_ROOT / "ngc300" / "L2" / "r0108903038001001001_0003_wfi01_f158_cal.asdf"
    )
    ngc1316_l3_f158 = load_roman_image(
        DL_ROOT / "ngc1316" / "L3" / "r01060_p_v01001001003001_052m38x64y60_f158_coadd.asdf"
    )
    ngc1316_l3_f062 = load_roman_image(
        DL_ROOT / "ngc1316" / "L3" / "r01060_p_v01001001002001_052m38x64y60_f062_coadd.asdf"
    )
    ngc1316_wfi10_f062 = load_roman_image(
        DL_ROOT / "ngc1316" / "L2" / "r0106001001001002001_0001_wfi10_f062_cal.asdf"
    )

    qa_rows: list[dict[str, object]] = []
    for label, img in [
        ("NGC1316_L2_WFI10_F158", ngc1316_wfi10_f158),
        ("NGC1316_L2_WFI18_F158", ngc1316_wfi18_f158),
        ("NGC1316_L2_WFI10_F062", ngc1316_wfi10_f062),
        ("NGC300_L2_WFI01_F158", ngc300_wfi01_f158),
        ("NGC1316_L3_SKYCELL_F158", ngc1316_l3_f158),
        ("NGC1316_L3_SKYCELL_F062", ngc1316_l3_f062),
    ]:
        vals = img["data"][img["good"]]
        _mean, med, std = sigma_clipped_stats(vals[::8], sigma=3.0, maxiters=3)
        row_meds = np.nanmedian(np.where(img["good"], img["data"], np.nan), axis=1)
        col_meds = np.nanmedian(np.where(img["good"], img["data"], np.nan), axis=0)
        row_ptv = float(np.nanpercentile(row_meds, 95) - np.nanpercentile(row_meds, 5))
        col_ptv = float(np.nanpercentile(col_meds, 95) - np.nanpercentile(col_meds, 5))

        dumo_med = float("nan")
        dumo_p99 = float("nan")
        dumo_frac_gt5sig = float("nan")
        if img["dumo"] is not None:
            dvals = img["dumo"][img["good"] & np.isfinite(img["dumo"])]
            dumo_med = float(np.median(dvals))
            dumo_p99 = float(np.percentile(np.abs(dvals), 99.0))
            if img["err"] is not None:
                evals = img["err"][img["good"] & np.isfinite(img["dumo"]) & np.isfinite(img["err"])]
                dsub = img["dumo"][img["good"] & np.isfinite(img["dumo"]) & np.isfinite(img["err"])]
                dumo_frac_gt5sig = float(np.mean(np.abs(dsub) > 5.0 * np.maximum(evals, 1e-6)))

        wfi18_bot_offset = float("nan")
        if "WFI18" in label:
            bot_med = float(np.nanmedian(row_meds[:120]))
            mid_med = float(np.nanmedian(row_meds[1000:3000]))
            wfi18_bot_offset = bot_med - mid_med

        qa_rows.append(
            {
                "dataset": label,
                "element": img["element"],
                "detector": img["detector"],
                "romancal": img["cal_ver"],
                "crds_context": img["crds_ctx"],
                "obs_start_utc": img["obs_start"],
                "sky_median": round(float(med), 5),
                "sky_sigma_clip": round(float(std), 5),
                "row_med_p95_p05": round(row_ptv, 5),
                "col_med_p95_p05": round(col_ptv, 5),
                "row_ptv_over_sigma": round(row_ptv / max(float(std), 1e-9), 3),
                "dumo_median": round(dumo_med, 6) if np.isfinite(dumo_med) else "",
                "dumo_abs_p99": round(dumo_p99, 5) if np.isfinite(dumo_p99) else "",
                "dumo_frac_gt_5err": round(dumo_frac_gt5sig, 5)
                if np.isfinite(dumo_frac_gt5sig)
                else "",
                "wfi18_bottom120_offset": round(wfi18_bot_offset, 5)
                if np.isfinite(wfi18_bot_offset)
                else "",
            }
        )

    # Plot Figure 1: Detector & Background QA
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.6), constrained_layout=True)

    # Panel A: Row-median background profile (WFI18 bottom transient + WFI10 horizontal banding)
    ax = axes[0]
    for img, lbl, col in [
        (ngc1316_wfi18_f158, r"WFI18 (outer field, $F158$)", "#0072B2"),
        (ngc1316_wfi10_f158, r"WFI10 (NGC 1316, $F158$)", "#D55E00"),
    ]:
        rmed = np.nanmedian(np.where(img["good"], img["data"], np.nan), axis=1)
        base = float(np.nanmedian(rmed[1200:2800]))
        y_px = np.arange(rmed.size)
        # Bin by 8 rows for visual clarity
        yb = y_px.reshape(-1, 8).mean(axis=1)
        rb = np.nanmedian(rmed.reshape(-1, 8), axis=1) - base
        ax.plot(yb, rb, lw=1.1, color=col, label=lbl, alpha=0.9)
    ax.axhline(0.0, color="0.4", ls="--", lw=0.8)
    ax.set_xlabel(r"Detector row $y$ (pixels)")
    ax.set_ylabel(r"Row median $-$ mid-chip sky ($\mathrm{DN\,s^{-1}}$)")
    ax.set_title(r"Row-median sky \& WFI18 transient")
    ax.set_ylim(-0.04, 0.14)
    ax.legend(loc="upper right", fontsize=8.8)

    # Panel B: Visual zoom of WFI18 bottom 240 rows (clean sky region x=450..1450)
    ax = axes[1]
    w18_bot = ngc1316_wfi18_f158["data"][:240, 450:1450]
    base18 = float(np.nanmedian(ngc1316_wfi18_f158["data"][1200:2800, 1000:3000]))
    im = ax.imshow(
        w18_bot - base18,
        origin="lower",
        aspect="auto",
        extent=[450, 1450, 0, 240],
        cmap=cmc.vik,
        vmin=-0.06,
        vmax=0.06,
    )
    ax.set_xlabel(r"Detector column $x$ (pixels)")
    ax.set_ylabel(r"Detector row $y$ (pixels)")
    ax.set_title(r"WFI18 bottom rows ($F158$, sky-sub.)")
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cbar.set_label(r"$\Delta\,\mathrm{DN\,s^{-1}}$")

    # Panel C: L2 DUMO histogram comparing NGC 1316 (Nov 10) vs NGC 300 (Nov 5)
    ax = axes[2]
    for img, lbl, col in [
        (ngc1316_wfi10_f158, r"NGC 1316 (Nov 10, $F158$)", "#0072B2"),
        (ngc300_wfi01_f158, r"NGC 300 (Nov 5, $F158$)", "#009E73"),
    ]:
        mask = img["good"] & np.isfinite(img["dumo"]) & np.isfinite(img["err"])
        ratio = (img["dumo"][mask] / np.maximum(img["err"][mask], 1e-6))[::10]
        ratio = ratio[np.abs(ratio) <= 10.0]
        ax.hist(
            ratio,
            bins=80,
            density=True,
            histtype="step",
            lw=1.4,
            color=col,
            label=lbl,
        )
    ax.set_yscale("log")
    ax.set_xlabel(r"$\mathrm{DUMO} / \sigma_{\mathrm{err}}$")
    ax.set_ylabel(r"Probability density")
    ax.set_title(r"L2 ramp-fit \texttt{dumo} residual tails")
    ax.set_xlim(-10, 10)
    ax.legend(loc="upper right", fontsize=8.8)

    fig.savefig(FIG_DIR / "qa_detector_dumo_banding_lflat.png")
    plt.close(fig)

    # =========================================================================
    # 2. Empirical PSF FWHM (NGC 1316 Nov 10 vs. NGC 300 Nov 5) + STPSF + BFE
    # =========================================================================
    print("[2/3] Measuring empirical PSFs, Nov 5 AMS check, STPSF baselines, and BFE...")
    psf_targets = [
        (
            "NGC1316_L2",
            "2026-11-10",
            "F062",
            DL_ROOT / "ngc1316/L2/r0106001001001002001_0001_wfi10_f062_cal.asdf",
        ),
        (
            "NGC1316_L2",
            "2026-11-10",
            "F146",
            DL_ROOT / "ngc1316/L2/r0106001001001004001_0001_wfi10_f146_cal.asdf",
        ),
        (
            "NGC1316_L2",
            "2026-11-10",
            "F158",
            DL_ROOT / "ngc1316/L2/r0106001001001003001_0001_wfi10_f158_cal.asdf",
        ),
        (
            "NGC1316_L2",
            "2026-11-10",
            "F213",
            DL_ROOT / "ngc1316/L2/r0106001001001001001_0001_wfi10_f213_cal.asdf",
        ),
        (
            "NGC1316_L3",
            "2026-11-10",
            "F062",
            DL_ROOT / "ngc1316/L3/r01060_p_v01001001002001_052m38x64y60_f062_coadd.asdf",
        ),
        (
            "NGC1316_L3",
            "2026-11-10",
            "F146",
            DL_ROOT / "ngc1316/L3/r01060_p_v01001001004001_052m38x64y60_f146_coadd.asdf",
        ),
        (
            "NGC1316_L3",
            "2026-11-10",
            "F158",
            DL_ROOT / "ngc1316/L3/r01060_p_v01001001003001_052m38x64y60_f158_coadd.asdf",
        ),
        (
            "NGC1316_L3",
            "2026-11-10",
            "F213",
            DL_ROOT / "ngc1316/L3/r01060_p_v01001001001001_052m38x64y60_f213_coadd.asdf",
        ),
        (
            "NGC300_L2",
            "2026-11-05",
            "F062",
            DL_ROOT / "ngc300/L2/r0108903038001003001_0003_wfi01_f062_cal.asdf",
        ),
        (
            "NGC300_L2",
            "2026-11-05",
            "F158",
            DL_ROOT / "ngc300/L2/r0108903038001001001_0003_wfi01_f158_cal.asdf",
        ),
        (
            "NGC300_L2",
            "2026-11-05",
            "F184",
            DL_ROOT / "ngc300/L2/r0108903038001002001_0003_wfi01_f184_cal.asdf",
        ),
        (
            "NGC300_L3",
            "2026-11-05",
            "F062",
            DL_ROOT / "ngc300/L3/r01089_p_v03038001003001_014m38x51y54_f062_coadd.asdf",
        ),
        (
            "NGC300_L3",
            "2026-11-05",
            "F158",
            DL_ROOT / "ngc300/L3/r01089_p_v03038001001001_014m38x51y54_f158_coadd.asdf",
        ),
        (
            "NGC300_L3",
            "2026-11-05",
            "F184",
            DL_ROOT / "ngc300/L3/r01089_p_v03038001002001_014m38x51y54_f184_coadd.asdf",
        ),
    ]

    stpsf_cache: dict[str, tuple[np.ndarray, float]] = {}
    for band in ["F062", "F146", "F158", "F184", "F213"]:
        stpsf_cache[band] = compute_stpsf_model(band, detector="WFI10", fov_pixels=25)

    psf_rows: list[dict[str, object]] = []
    bfe_stars_store: dict[str, list[dict[str, float]]] = {}
    epsf_store: dict[str, np.ndarray] = {}

    for group, obs_date, band, fpath in psf_targets:
        img = load_roman_image(fpath)
        px_scale = img["pixel_scale_arcsec"]
        epsf, stars = build_empirical_psf(
            img["data"],
            img["good"],
            stamp_half=12,
            max_stars=60,
            pixel_scale_arcsec=px_scale,
        )
        stack_fwhm_px, _, _ = fit_circular_moffat_or_gauss_fwhm(epsf)
        star_fwhms = np.array([s["fwhm_px"] for s in stars]) if stars else np.array([float("nan")])
        med_fwhm_px = float(np.nanmedian(star_fwhms)) if stars else float("nan")
        mad_fwhm_px = (
            float(1.4826 * np.nanmedian(np.abs(star_fwhms - med_fwhm_px)))
            if stars
            else float("nan")
        )
        stpsf_px = stpsf_cache[band][1]
        psf_rows.append(
            {
                "group": group,
                "obs_date": obs_date,
                "filter": band,
                "pivot_um": FILTER_PIVOT_UM[band],
                "detector": img["detector"],
                "pixel_scale_arcsec": round(px_scale, 5),
                "n_stars": len(stars),
                "emp_stack_fwhm_px": round(stack_fwhm_px, 3) if np.isfinite(stack_fwhm_px) else "",
                "emp_stack_fwhm_mas": round(stack_fwhm_px * px_scale * 1000.0, 1)
                if np.isfinite(stack_fwhm_px)
                else "",
                "emp_star_med_fwhm_mas": round(med_fwhm_px * px_scale * 1000.0, 1)
                if np.isfinite(med_fwhm_px)
                else "",
                "emp_star_mad_mas": round(mad_fwhm_px * px_scale * 1000.0, 1)
                if np.isfinite(mad_fwhm_px)
                else "",
                "stpsf_fwhm_mas": round(stpsf_px * 110.0, 1) if np.isfinite(stpsf_px) else "",
                "rdox_nominal_fwhm_mas": NOMINAL_PSF_MAS[band],
            }
        )
        if group in ("NGC1316_L2", "NGC300_L2") and band == "F158":
            bfe_stars_store[group] = stars
            epsf_store[group] = epsf

    # Plot Figure 2: PSF FWHM vs Wavelength (Nov 10 vs Nov 5) + BFE + ePSF stamp
    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.7), constrained_layout=True)

    ax = axes[0]
    # Plot RDox nominal and STPSF detector-sampled baselines
    bands_ord = ["F062", "F146", "F158", "F184", "F213"]
    wls = [FILTER_PIVOT_UM[b] for b in bands_ord]
    ax.plot(
        wls,
        [NOMINAL_PSF_MAS[b] for b in bands_ord],
        "k--",
        lw=1.1,
        label=r"RDox optical FWHM",
    )
    ax.plot(
        wls,
        [stpsf_cache[b][1] * 110.0 for b in bands_ord],
        color="0.45",
        ls=":",
        marker="s",
        ms=4.5,
        lw=1.2,
        label=r"STPSF 2.3.1 (\texttt{DET\_SAMP})",
    )
    styles = {
        "NGC1316_L2": ("#0072B2", "o", r"NGC 1316 L2 (Nov 10)"),
        "NGC1316_L3": ("#56B4E9", "^", r"NGC 1316 L3 (Nov 10)"),
        "NGC300_L2": ("#D55E00", "D", r"NGC 300 L2 (Nov 5)"),
        "NGC300_L3": ("#E69F00", "v", r"NGC 300 L3 (Nov 5)"),
    }
    for grp, (col, mk, lbl) in styles.items():
        sub = [r for r in psf_rows if r["group"] == grp and r["emp_star_med_fwhm_mas"] != ""]
        xs = [float(r["pivot_um"]) for r in sub]
        ys = [float(r["emp_star_med_fwhm_mas"]) for r in sub]
        ye = [float(r["emp_star_mad_mas"]) for r in sub]
        ax.errorbar(xs, ys, yerr=ye, fmt=mk, color=col, ms=5.5, capsize=2.5, lw=1.1, label=lbl)
    ax.set_xlabel(r"Filter pivot wavelength $\lambda_{\mathrm{pivot}}$ ($\mu\mathrm{m}$)")
    ax.set_ylabel(r"Measured Gaussian FWHM ($\mathrm{mas}$)")
    ax.set_title(r"On-sky PSF: Nov 10 vs. Nov 5 AMS")
    ax.set_xlim(0.50, 2.28)
    ax.set_ylim(45, 310)
    ax.legend(loc="upper left", fontsize=8.0, ncol=1)

    # Panel B: BFE trend (star FWHM vs peak count rate in L2 F158)
    ax = axes[1]
    for grp, col, lbl in [
        ("NGC1316_L2", "#0072B2", r"NGC 1316 L2 $F158$ (WFI10)"),
        ("NGC300_L2", "#D55E00", r"NGC 300 L2 $F158$ (WFI01)"),
    ]:
        stars = bfe_stars_store.get(grp, [])
        if stars:
            peaks = np.array([s["peak"] for s in stars])
            fwhms_mas = np.array([s["fwhm_px"] * 110.0 for s in stars])
            ax.scatter(
                peaks,
                fwhms_mas,
                s=22,
                alpha=0.8,
                facecolors="none",
                edgecolors=col,
                lw=1.1,
                label=lbl,
            )
    ax.set_xscale("log")
    ax.set_xlabel(r"Star peak count rate ($\mathrm{DN\,s^{-1}}$)")
    ax.set_ylabel(r"Individual star FWHM ($\mathrm{mas}$)")
    ax.set_title(r"PSF FWHM vs. flux (BFE / Nov 5 check)")
    ax.legend(loc="upper left", fontsize=8.5)

    # Panel C: Empirical L2 ePSF vs STPSF radial comparison in F158
    ax = axes[2]
    yy, xx = np.mgrid[0:25, 0:25]
    rr = np.hypot(xx - 12.0, yy - 12.0) * 0.11
    rbins = np.linspace(0.0, 1.2, 20)
    rc = 0.5 * (rbins[:-1] + rbins[1:])
    for arr, col, ls, lbl in [
        (stpsf_cache["F158"][0], "0.35", "--", r"STPSF 2.3.1 ($F158$)"),
        (epsf_store.get("NGC1316_L2"), "#0072B2", "-", r"NGC 1316 L2 ePSF (Nov 10)"),
        (epsf_store.get("NGC300_L2"), "#D55E00", "-", r"NGC 300 L2 ePSF (Nov 5)"),
    ]:
        if arr is None:
            continue
        prof = np.array(
            [
                float(np.median(arr[(rr >= rbins[i]) & (rr < rbins[i + 1])]))
                if np.any((rr >= rbins[i]) & (rr < rbins[i + 1]))
                else np.nan
                for i in range(len(rc))
            ]
        )
        prof /= max(float(np.nanmax(arr)), 1e-9)
        ax.plot(rc, np.maximum(prof, 1e-4), color=col, ls=ls, lw=1.4, label=lbl)
    ax.set_yscale("log")
    ax.set_xlabel(r"Radius $r$ (arcsec)")
    ax.set_ylabel(r"Normalized PSF surface brightness")
    ax.set_title(r"$F158$ radial PSF profiles")
    ax.set_ylim(2e-4, 1.3)
    ax.legend(loc="upper right", fontsize=8.3)

    fig.savefig(FIG_DIR / "qa_psf_nov5_and_bfe.png")
    plt.close(fig)

    # =========================================================================
    # 3. 2D Sky Noise Power Spectrum P_1(k): L2 IPC vs L3 Drizzle + Box Covariance
    # =========================================================================
    print("[3/3] Computing 2D empty-sky noise power spectra P_1(k) and box covariance...")
    psd_datasets = [
        (
            "L2_WFI18_F158",
            r"L2 \texttt{\_cal.asdf} (WFI18, $F158$)",
            "#0072B2",
            "-",
            ngc1316_wfi18_f158,
        ),
        (
            "L2_WFI10_F062",
            r"L2 \texttt{\_cal.asdf} (WFI10, $F062$)",
            "#009E73",
            "--",
            ngc1316_wfi10_f062,
        ),
        (
            "L3_SKYCELL_F158",
            r"L3 \texttt{\_coadd.asdf} (Drizzle, $F158$)",
            "#D55E00",
            "-",
            ngc1316_l3_f158,
        ),
        (
            "L3_SKYCELL_F062",
            r"L3 \texttt{\_coadd.asdf} (Drizzle, $F062$)",
            "#CC79A7",
            "--",
            ngc1316_l3_f062,
        ),
    ]

    psd_rows: list[dict[str, object]] = []
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.8), constrained_layout=True)

    # Theoretical 1D slice of nearest-neighbor IPC transfer |W_IPC(k)|^2 for alpha=0.02 (0.11"/px)
    k_theory_px = np.linspace(0.03, 0.50, 100)
    k_theory_sky = k_theory_px / 0.11
    alpha_ipc = 0.02
    w_ipc_sq = (
        1.0 - 4.0 * alpha_ipc + 2.0 * alpha_ipc * (np.cos(2.0 * np.pi * k_theory_px) + 1.0)
    ) ** 2
    axes[0].plot(
        k_theory_sky,
        w_ipc_sq,
        color="0.3",
        ls=":",
        lw=1.3,
        label=r"Analytic IPC $|\tilde{W}_{\mathrm{IPC}}(k)|^2$ ($\alpha=0.02$)",
    )
    axes[0].axhline(1.0, color="0.6", ls="-.", lw=0.9, label=r"White noise (ideal CCD)")

    for key, lbl, col, ls, img in psd_datasets:
        px_scale = img["pixel_scale_arcsec"]
        boxes = select_clean_sky_boxes(img["data"], img["good"], box_size=256, n_boxes=12)
        if len(boxes) < 3:
            boxes = select_clean_sky_boxes(img["data"], img["good"], box_size=128, n_boxes=12)
        k_c, p_r = azimuthal_power_spectrum_2d(boxes)
        k_sky = k_c / px_scale
        # Normalize at common physical low-k anchor (~0.4-0.8 cycles/arcsec)
        low_sel = (k_sky >= 0.4) & (k_sky <= 1.0)
        norm = (
            float(np.nanmedian(p_r[low_sel])) if np.any(low_sel) else float(np.nanmedian(p_r[:4]))
        )
        p_norm = p_r / max(norm, 1e-18)
        in_range = k_sky <= 4.6
        axes[0].plot(
            k_sky[in_range],
            p_norm[in_range],
            color=col,
            ls=ls,
            lw=1.6,
            label=f"{lbl} ($N={len(boxes)}$)",
        )

        scales, cov_ratios = box_covariance_curve(boxes)
        axes[1].plot(
            scales * px_scale, cov_ratios, color=col, ls=ls, marker="o", ms=4.5, lw=1.5, label=lbl
        )

        for kc_val, ks_val, pn_val in zip(k_c, k_sky, p_norm, strict=True):
            psd_rows.append(
                {
                    "dataset": key,
                    "pixel_scale_arcsec": round(px_scale, 5),
                    "n_boxes": len(boxes),
                    "k_cycles_per_px": round(float(kc_val), 4),
                    "k_cycles_per_arcsec": round(float(ks_val), 4),
                    "p_norm_lowk": round(float(pn_val), 4),
                    "cov_ratio_4px": round(float(cov_ratios[2]), 3),
                    "cov_ratio_8px": round(float(cov_ratios[3]), 3),
                    "cov_ratio_16px": round(float(cov_ratios[4]), 3),
                }
            )

    axes[0].set_xlabel(r"Physical spatial frequency $k$ ($\mathrm{cycles\,arcsec^{-1}}$)")
    axes[0].set_ylabel(r"Normalized sky power $P_1(k) / P_1(k_{\mathrm{low}})$")
    axes[0].set_title(r"2D sky noise power spectrum (matched sky $k$)")
    axes[0].set_xlim(0.25, 4.55)
    axes[0].set_ylim(0.0, 1.50)
    axes[0].legend(loc="upper right", fontsize=7.6, framealpha=0.92)

    axes[1].axhline(1.0, color="0.6", ls="-.", lw=0.9, label=r"Uncorrelated white noise")
    axes[1].set_xscale("log")
    axes[1].set_xlabel(r"Physical box binning scale (arcsec)")
    axes[1].set_ylabel(r"Covariance inflation $\sigma_{\mathrm{emp}}(N) / (\sigma_1 / N)$")
    axes[1].set_title(r"Correlated noise inflation (L2 $0.11''$ vs. L3 $0.055''$)")
    axes[1].set_ylim(0.85, 8.2)
    axes[1].legend(loc="upper left", fontsize=8.0, framealpha=0.92)

    fig.savefig(FIG_DIR / "qa_sbf_noise_power_spectrum.png")
    plt.close(fig)

    # Save CSV records
    for path, rows in [
        (RECORDS_DIR / "stage2_systematics_qa.csv", qa_rows),
        (RECORDS_DIR / "stage2_psf_qa.csv", psf_rows),
        (RECORDS_DIR / "stage2_noise_power_spectrum.csv", psd_rows),
    ]:
        with path.open("w", newline="", encoding="utf-8") as handle:
            handle.write("# generated_by=scripts/run_stage2_systematics_qa.py date=2026-12-09\n")
            writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
        print(f"Wrote {path} ({len(rows)} rows)")

    print("Stage 2 Systematics QA complete!")


if __name__ == "__main__":
    main()
