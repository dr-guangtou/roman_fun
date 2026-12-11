#!/usr/bin/env python3
"""Unresampled Roman WFI Level-2 SBF estimator (auto & phase-aligned cross-power + planted test).

Demonstrates and executes the verified L2 SBF FFT pipeline:
  P(k) = P0 * E(k) + P1(k)
where E(k) is the mask-convolved PSF power spectrum. Includes --validate-planted to self-test
FFT normalization on a synthetic m_bar = 27.50 AB signal before trusting real galaxy photometry.

Usage:
    python measure_l2_sbf.py --validate-planted
    python measure_l2_sbf.py --psf empirical_psf.fits --resid1 resid1.fits \
        --model1 model1.fits --mask mask.fits --zp-ab 25.9314 --px-scale 0.10759 \
        [--resid2 resid2.fits --dx 0.2357 --dy 0.7528]
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.signal import fftconvolve


def azimuthal_profile(p2d: np.ndarray, k_rad: np.ndarray, k_edges: np.ndarray) -> np.ndarray:
    """Compute azimuthally averaged 1D power spectrum on radial frequency bins."""
    out = np.full(len(k_edges) - 1, np.nan, dtype=np.float64)
    for i in range(len(out)):
        sel = (k_rad >= k_edges[i]) & (k_rad < k_edges[i + 1])
        if sel.sum() > 0:
            out[i] = float(np.mean(p2d[sel]))
    return out


def compute_expectation_power(psf: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """Compute mask-convolved PSF expectation power spectrum E(k) = |F(PSF)|^2 * |F(W)|^2."""
    ny, nx = mask.shape
    psf_norm = np.asarray(psf, dtype=np.float64)
    psf_norm = psf_norm / np.sum(psf_norm)
    pad = np.zeros((ny, nx), dtype=np.float64)
    py, px = psf_norm.shape
    pad[:py, :px] = psf_norm
    pad = np.roll(pad, (-(py // 2), -(px // 2)), axis=(0, 1))
    psf_p2 = np.abs(np.fft.fft2(pad)) ** 2
    w_f = np.fft.fft2(mask.astype(np.float64))
    w_p2 = np.abs(w_f) ** 2 / max(float(mask.sum()), 1.0)
    # Circular convolution in Fourier space = elementwise product in real space
    e_k = np.real(np.fft.fft2(np.fft.ifft2(psf_p2) * np.fft.ifft2(w_p2)))
    return np.maximum(e_k, 0.0)


def fit_sbf_power(
    p_obs: np.ndarray,
    e_obs: np.ndarray,
    k_mid: np.ndarray,
    k_min: float,
    k_max: float,
    p1_shape: np.ndarray | None = None,
) -> tuple[float, float, float]:
    """Fit P_obs(k) = P0 * E(k) + a1 * P1_shape(k) over [k_min, k_max]. Return (P0, P0_err, a1)."""
    sel = (k_mid >= k_min) & (k_mid <= k_max) & np.isfinite(p_obs) & np.isfinite(e_obs)
    y = p_obs[sel]
    x0 = e_obs[sel]
    x1 = np.ones_like(x0) if p1_shape is None else p1_shape[sel]
    design = np.column_stack([x0, x1])
    coef, _, _, _ = np.linalg.lstsq(design, y, rcond=None)
    resid = y - design @ coef
    dof = max(len(y) - 2, 1)
    s2 = float(np.sum(resid**2) / dof)
    cov = s2 * np.linalg.pinv(design.T @ design)
    return float(coef[0]), float(math.sqrt(max(cov[0, 0], 0.0))), float(coef[1])


def run_planted_sbf_unit_test(
    m_bar_true: float = 27.50, zp_ab: float = 25.9314, px_scale: float = 0.10759
) -> dict[str, float]:
    """Self-validate SBF FFT normalization on synthetic auto + shifted cross-power frames."""
    rng = np.random.default_rng(20261211)
    n = 512
    yy, xx = np.mgrid[0:n, 0:n]
    rr = np.hypot(xx - n / 2, yy - n / 2)
    mask = (rr >= 50.0) & (rr <= 200.0)
    gal = 5.0 * (rr / 100.0 + 0.5) ** (-2.0)

    # Gaussian PSF (FWHM = 1.6 px)
    py, px = np.mgrid[-12:13, -12:13]
    sig = 1.6 / (2.0 * math.sqrt(2.0 * math.log(2.0)))
    psf = np.exp(-0.5 * (px**2 + py**2) / sig**2)
    psf /= psf.sum()

    f_bar_true = 10.0 ** (-0.4 * (m_bar_true - zp_ab))
    sbf_field = rng.normal(0.0, np.sqrt(f_bar_true * gal))
    sbf_conv = fftconvolve(sbf_field, psf, mode="same")
    noise1 = rng.normal(0.0, 0.05, size=(n, n))
    noise2 = rng.normal(0.0, 0.05, size=(n, n))

    # Normalized residuals r = (data - model) / sqrt(model) * mask
    inv_sq = np.where(mask, 1.0 / np.sqrt(np.maximum(gal, 1e-6)), 0.0)
    r1 = (sbf_conv + noise1) * inv_sq
    r2 = (sbf_conv + noise2) * inv_sq

    n_pix = float(mask.sum())
    f1, f2 = np.fft.fft2(r1), np.fft.fft2(r2)
    p_auto_2d = (np.abs(f1) ** 2) / n_pix
    p_cross_2d = np.real(f1 * np.conj(f2)) / n_pix
    e_2d = compute_expectation_power(psf, mask)

    ky = np.fft.fftfreq(n, d=px_scale)
    kx = np.fft.fftfreq(n, d=px_scale)
    k_rad = np.hypot(*np.meshgrid(kx, ky))
    k_edges = np.linspace(0.3, 4.5, 43)
    k_mid = 0.5 * (k_edges[:-1] + k_edges[1:])

    e_1d = azimuthal_profile(e_2d, k_rad, k_edges)
    pa_1d = azimuthal_profile(p_auto_2d, k_rad, k_edges)
    pc_1d = azimuthal_profile(p_cross_2d, k_rad, k_edges)

    p0_a, _, _ = fit_sbf_power(pa_1d, e_1d, k_mid, 0.65, 4.0)
    p0_c, _, _ = fit_sbf_power(pc_1d, e_1d, k_mid, 0.65, 4.0)
    m_auto = zp_ab - 2.5 * math.log10(max(p0_a, 1e-30))
    m_cross = zp_ab - 2.5 * math.log10(max(p0_c, 1e-30))
    return {
        "m_bar_true": m_bar_true,
        "m_bar_auto": round(m_auto, 4),
        "delta_auto_mag": round(m_auto - m_bar_true, 4),
        "m_bar_cross": round(m_cross, 4),
        "delta_cross_mag": round(m_cross - m_bar_true, 4),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--validate-planted", action="store_true", help="Run 27.50 AB planted-SBF self-test"
    )
    parser.add_argument("--psf", type=Path, help="Empirical L2 PSF FITS path")
    parser.add_argument("--resid1", type=Path, help="Exposure 1 galaxy-subtracted residual FITS")
    parser.add_argument("--model1", type=Path, help="Exposure 1 smooth galaxy model FITS")
    parser.add_argument("--mask", type=Path, help="Boolean/int annulus + source mask FITS (1=keep)")
    parser.add_argument("--zp-ab", type=float, default=25.9314, help="AB zero point for 1 DN/s")
    parser.add_argument("--px-scale", type=float, default=0.10759, help='Native L2 scale ("/px)')
    parser.add_argument("--k-min", type=float, default=0.65, help='Min fit frequency (cyc/")')
    parser.add_argument("--k-max", type=float, default=4.00, help='Max fit frequency (cyc/")')
    parser.add_argument("--resid2", type=Path, help="Optional exposure 2 residual for cross-power")
    parser.add_argument("--dx", type=float, default=0.0, help="Dither shift x2 - x1 (px)")
    parser.add_argument("--dy", type=float, default=0.0, help="Dither shift y2 - y1 (px)")
    args = parser.parse_args()

    if args.validate_planted:
        print(json.dumps(run_planted_sbf_unit_test(), indent=2))
        return

    for req in (args.psf, args.resid1, args.model1, args.mask):
        if req is None:
            parser.error("Provide --psf, --resid1, --model1, --mask (or run --validate-planted)")

    psf = np.asarray(fits.getdata(args.psf), dtype=np.float64)
    res1 = np.nan_to_num(np.asarray(fits.getdata(args.resid1), dtype=np.float64), nan=0.0)
    mod1 = np.nan_to_num(np.asarray(fits.getdata(args.model1), dtype=np.float64), nan=0.0)
    mask = np.asarray(fits.getdata(args.mask)) > 0

    inv_sq = np.where(mask & (mod1 > 0), 1.0 / np.sqrt(np.maximum(mod1, 1e-6)), 0.0)
    r1 = res1 * inv_sq
    n_pix = float(np.sum(inv_sq > 0))
    f1 = np.fft.fft2(r1)
    e_2d = compute_expectation_power(psf, inv_sq > 0)

    ny, nx = r1.shape
    ky = np.fft.fftfreq(ny, d=args.px_scale)
    kx = np.fft.fftfreq(nx, d=args.px_scale)
    kx_g, ky_g = np.meshgrid(kx, ky)
    k_rad = np.hypot(kx_g, ky_g)
    k_edges = np.linspace(0.3, 4.5, 43)
    k_mid = 0.5 * (k_edges[:-1] + k_edges[1:])
    e_1d = azimuthal_profile(e_2d, k_rad, k_edges)

    p_auto = azimuthal_profile((np.abs(f1) ** 2) / n_pix, k_rad, k_edges)
    p0_a, e0_a, p1_a = fit_sbf_power(p_auto, e_1d, k_mid, args.k_min, args.k_max)
    out: dict[str, float] = {
        "m_bar_auto_ab": round(args.zp_ab - 2.5 * math.log10(max(p0_a, 1e-30)), 4),
        "p0_auto": round(p0_a, 6),
        "p0_auto_err": round(e0_a, 6),
        "p1_auto": round(p1_a, 6),
    }

    if args.resid2 is not None:
        res2 = np.nan_to_num(np.asarray(fits.getdata(args.resid2), dtype=np.float64), nan=0.0)
        f2 = np.fft.fft2(res2 * inv_sq)
        # Exact rigid-dither Fourier phase shift (zero pixel resampling!)
        kx_px, ky_px = np.meshgrid(np.fft.fftfreq(nx), np.fft.fftfreq(ny))
        phase = np.exp(-2j * np.pi * (kx_px * args.dx + ky_px * args.dy))
        p_cross = azimuthal_profile(np.real(f1 * np.conj(f2 * phase)) / n_pix, k_rad, k_edges)
        p0_c, e0_c, p1_c = fit_sbf_power(p_cross, e_1d, k_mid, args.k_min, args.k_max)
        out["m_bar_cross_ab"] = round(args.zp_ab - 2.5 * math.log10(max(p0_c, 1e-30)), 4)
        out["p0_cross"] = round(p0_c, 6)
        out["p0_cross_err"] = round(e0_c, 6)
        out["p1_cross"] = round(p1_c, 6)

    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
