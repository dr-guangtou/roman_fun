#!/usr/bin/env python3
"""Create a science-ready Roman WFI cutout bundle from a local L2 or L3 ASDF file.

Produces:
- cutout.asdf (native ASDFCutout lite=False)
- cutout_science.fits (float32-cast SCI/ERR/VAR/DQ/WEIGHT/DUMO extensions + FITS WCS)
- empirical_psf.fits + empirical_psf_stars.csv
- stpsf_model.fits (optional --with-stpsf)
- catalog_cutout.csv (optional --parquet)
- bundle_manifest.json

Usage:
    python make_cutout_bundle.py --asdf PATH --ra 50.6738 --dec -37.2082 \
        --size-px 600 --out-dir ./bundle_out [--parquet PATH] [--with-stpsf]
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import time
from pathlib import Path

import asdf
import astropy.units as u
import numpy as np
import pyarrow.parquet as pq
import roman_datamodels as rdm
from astrocut import ASDFCutout
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from photutils.detection import DAOStarFinder
from scipy.optimize import curve_fit


def fit_circular_gauss_fwhm(stamp: np.ndarray) -> tuple[float, float, float]:
    """Fit a 2D circular Gaussian to a centered stamp; return (fwhm_px, peak, bg)."""
    ny, nx = stamp.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    x0, y0 = (nx - 1) / 2.0, (ny - 1) / 2.0
    bg0 = float(
        np.nanmedian(np.concatenate([stamp[0, :], stamp[-1, :], stamp[:, 0], stamp[:, -1]]))
    )
    amp0 = float(np.nanmax(stamp) - bg0)
    mask = np.isfinite(stamp)
    if amp0 <= 0 or mask.sum() < 16:
        return float("nan"), float("nan"), bg0

    def model(coords, amp, cx, cy, sigma, bg):
        x, y = coords
        return bg + amp * np.exp(-0.5 * ((x - cx) ** 2 + (y - cy) ** 2) / max(sigma, 0.1) ** 2)

    try:
        popt, _ = curve_fit(
            model,
            (xx[mask].ravel(), yy[mask].ravel()),
            stamp[mask].ravel(),
            p0=[amp0, x0, y0, 1.0, bg0],
            bounds=([0, x0 - 3, y0 - 3, 0.25, -np.inf], [np.inf, x0 + 3, y0 + 3, 8.0, np.inf]),
            maxfev=2000,
        )
        return 2.0 * math.sqrt(2.0 * math.log(2.0)) * float(popt[3]), float(popt[0]), float(popt[4])
    except Exception:
        return float("nan"), amp0, bg0


def build_empirical_psf(
    data: np.ndarray,
    good_mask: np.ndarray,
    pixel_scale_arcsec: float,
    stamp_half: int = 12,
    max_stars: int = 40,
) -> tuple[np.ndarray, list[dict[str, float]]]:
    """Select isolated unsaturated point sources and median-stack a normalized empirical PSF."""
    ny, nx = data.shape
    scale_fac = max(0.11 / max(pixel_scale_arcsec, 0.01), 0.5)
    eff_half = int(round(stamp_half * scale_fac))
    margin = eff_half + 12
    sub = data[margin : ny - margin, margin : nx - margin]
    sub_good = good_mask[margin : ny - margin, margin : nx - margin]
    vals = sub[sub_good & np.isfinite(sub)]
    size = 2 * eff_half + 1
    if vals.size < 1000:
        return np.zeros((size, size), dtype=np.float32), []

    _, med, std = sigma_clipped_stats(vals[::4], sigma=3.0, maxiters=3)
    finder = DAOStarFinder(
        fwhm=1.8 * scale_fac, threshold=25.0 * max(std, 1e-6), exclude_border=True
    )
    sources = finder(sub - med)
    if sources is None or len(sources) == 0:
        return np.zeros((size, size), dtype=np.float32), []

    sources = sources[np.argsort(sources["flux"])[::-1]]
    stamps, records = [], []
    yy, xx = np.mgrid[0:size, 0:size]
    rr = np.hypot(xx - eff_half, yy - eff_half)
    annulus = (rr >= eff_half - max(3.0, 2.5 * scale_fac)) & (rr <= eff_half)

    for row in sources:
        if len(stamps) >= max_stars:
            break
        if abs(float(row["roundness1"])) > 0.35 or abs(float(row["roundness2"])) > 0.35:
            continue
        if float(row["sharpness"]) < 0.40 or float(row["sharpness"]) > 1.15:
            continue
        xc = int(round(float(row["x_centroid"]))) + margin
        yc = int(round(float(row["y_centroid"]))) + margin
        patch = data[yc - eff_half : yc + eff_half + 1, xc - eff_half : xc + eff_half + 1]
        pmask = good_mask[yc - eff_half : yc + eff_half + 1, xc - eff_half : xc + eff_half + 1]
        if patch.shape != (size, size) or not np.all(np.isfinite(patch)) or pmask.mean() < 0.98:
            continue
        clean = patch - float(np.median(patch[annulus]))
        peak = float(clean[eff_half, eff_half])
        if peak <= 0 or peak < 0.9 * float(np.max(clean)):
            continue
        if float(np.max(clean[rr >= 4.0 * scale_fac])) > 0.15 * peak:
            continue
        f_r2 = float(np.sum(clean[rr <= 2.0 * scale_fac]))
        f_r6 = float(np.sum(clean[rr <= 6.0 * scale_fac]))
        if f_r6 <= 0 or (f_r2 / f_r6) < 0.45:
            continue
        fwhm_px, _, _ = fit_circular_gauss_fwhm(clean)
        if not np.isfinite(fwhm_px) or fwhm_px < 0.6 * scale_fac or fwhm_px > 3.0 * scale_fac:
            continue
        stamps.append(clean / f_r6)
        records.append(
            {
                "x": float(xc),
                "y": float(yc),
                "peak": peak,
                "fwhm_px": fwhm_px,
                "fwhm_mas": fwhm_px * pixel_scale_arcsec * 1000.0,
            }
        )

    if not stamps:
        return np.zeros((size, size), dtype=np.float32), []

    fwhms = np.array([r["fwhm_px"] for r in records])
    f_anc = float(np.percentile(fwhms, 35))
    f_mad = float(1.4826 * np.median(np.abs(fwhms - f_anc)))
    keep = (fwhms >= f_anc - max(2.5 * f_mad, 0.20 * scale_fac)) & (
        fwhms <= f_anc + max(2.0 * f_mad, 0.25 * scale_fac)
    )
    epsf = np.median(np.stack([s for s, k in zip(stamps, keep, strict=True) if k]), axis=0).astype(
        np.float32
    )
    tot = float(np.sum(epsf[rr <= 8.0 * scale_fac]))
    if tot > 0:
        epsf /= tot
    return epsf, [r for r, k in zip(records, keep, strict=True) if k]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--asdf", type=Path, required=True, help="Local L2 or L3 ASDF file")
    parser.add_argument("--ra", type=float, required=True, help="Center RA (deg)")
    parser.add_argument("--dec", type=float, required=True, help="Center Dec (deg)")
    parser.add_argument("--size-px", type=int, default=400, help="Square cutout size (pixels)")
    parser.add_argument("--out-dir", type=Path, required=True, help="Output bundle directory")
    parser.add_argument("--parquet", type=Path, help="Optional L4 _cat.parquet to cross-match")
    parser.add_argument("--with-stpsf", action="store_true", help="Include STPSF theoretical PSF")
    args = parser.parse_args()

    t0 = time.monotonic()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    coord = SkyCoord(ra=args.ra * u.deg, dec=args.dec * u.deg, frame="icrs")

    cut_engine = ASDFCutout(
        str(args.asdf), coordinates=coord, cutout_size=args.size_px, fill_value=np.nan, lite=False
    )
    cut_paths = cut_engine.write_as_asdf(output_dir=str(args.out_dir))
    cut_asdf = Path(cut_paths[0])
    target_asdf = args.out_dir / "cutout.asdf"
    if cut_asdf != target_asdf:
        cut_asdf.rename(target_asdf)

    with asdf.open(target_asdf) as af:
        rom = af["roman"]
        meta = rom["meta"]
        is_l3 = "weight" in rom
        wcsinfo = meta.get("wcsinfo", {})
        px_scale = (
            float(wcsinfo["pixel_scale"]) * 3600.0
            if isinstance(wcsinfo, dict) and wcsinfo.get("pixel_scale") is not None
            else 0.11
        )
        inst = meta["instrument"]
        filt = str(inst["optical_element"])
        det = str(inst.get("detector", "MOSAIC"))
        data = np.asarray(rom["data"], dtype=np.float32)
        ny, nx = data.shape
        fits_wcs = meta["wcs"].to_fits_sip(bounding_box=((-0.5, nx - 0.5), (-0.5, ny - 0.5)))

        hdus: list[fits.HDUBase] = [fits.PrimaryHDU()]
        hdus[0].header["FILTER"] = filt
        hdus[0].header["DETECTOR"] = det
        hdus[0].header["PIXSCALE"] = (round(px_scale, 6), "arcsec/px")
        hdus[0].header["LEVEL"] = "L3" if is_l3 else "L2"

        sci_hdu = fits.ImageHDU(data=data, header=fits_wcs, name="SCI")
        hdus.append(sci_hdu)
        for attr, ext in [
            ("err", "ERR"),
            ("var_poisson", "VAR_POISSON"),
            ("var_rnoise", "VAR_RNOISE"),
            ("weight", "WEIGHT"),
            ("dq", "DQ"),
            ("dumo", "DUMO"),
        ]:
            if attr in rom and rom[attr] is not None:
                arr = np.asarray(rom[attr])
                if arr.dtype == np.float16:
                    arr = arr.astype(np.float32)
                hdus.append(fits.ImageHDU(data=arr, name=ext))
        fits.HDUList(hdus).writeto(args.out_dir / "cutout_science.fits", overwrite=True)

    with rdm.open(args.asdf) as dm_full:
        full_data = np.asarray(dm_full.data, dtype=np.float32)
        full_good = (
            (np.asarray(dm_full.weight) > 0)
            if hasattr(dm_full, "weight")
            else ((np.asarray(dm_full.dq) & 1) == 0)
        )
        epsf, stars = build_empirical_psf(full_data, full_good, px_scale)
    fits.PrimaryHDU(data=epsf).writeto(args.out_dir / "empirical_psf.fits", overwrite=True)
    if stars:
        with (args.out_dir / "empirical_psf_stars.csv").open(
            "w", newline="", encoding="utf-8"
        ) as f:
            w = csv.DictWriter(f, fieldnames=list(stars[0].keys()))
            w.writeheader()
            w.writerows(stars)
    emp_fwhm_mas = float(np.median([s["fwhm_mas"] for s in stars])) if stars else float("nan")

    stpsf_fwhm_mas = float("nan")
    if args.with_stpsf:
        import stpsf

        wfi = stpsf.WFI()
        wfi.filter = filt
        wfi.detector = det if det.startswith("WFI") else "WFI01"
        psf_hdu = wfi.calc_psf(oversample=2, fov_pixels=25)
        psf_arr = np.asarray(psf_hdu["DET_SAMP"].data, dtype=np.float32)
        fits.PrimaryHDU(data=psf_arr).writeto(args.out_dir / "stpsf_model.fits", overwrite=True)
        fpx, _, _ = fit_circular_gauss_fwhm(psf_arr)
        stpsf_fwhm_mas = fpx * 110.0

    n_cat = 0
    if args.parquet and args.parquet.exists():
        tbl = pq.read_table(args.parquet)
        ra_c = tbl["ra"].to_numpy()
        dec_c = tbl["dec"].to_numpy()
        half_deg = 0.5 * args.size_px * px_scale / 3600.0
        cos_d = math.cos(math.radians(args.dec))
        in_b = (
            np.isfinite(ra_c)
            & np.isfinite(dec_c)
            & (np.abs(dec_c - args.dec) <= half_deg)
            & (np.abs(ra_c - args.ra) * cos_d <= half_deg)
        )
        sub_t = tbl.filter(in_b.tolist())
        n_cat = len(sub_t)
        cols = [
            c
            for c in ("ra", "dec", "kron_abmag", "psf_flux", "fwhm", "is_extended", "image_flags")
            if c in sub_t.column_names
        ]
        with (args.out_dir / "catalog_cutout.csv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(cols)
            for i in range(n_cat):
                w.writerow([sub_t[c][i].as_py() for c in cols])

    manifest = {
        "source_asdf": args.asdf.name,
        "level": "L3" if is_l3 else "L2",
        "filter": filt,
        "detector": det,
        "pixel_scale_arcsec": round(px_scale, 6),
        "cutout_shape": [ny, nx],
        "n_epsf_stars": len(stars),
        "empirical_fwhm_mas": round(emp_fwhm_mas, 2) if np.isfinite(emp_fwhm_mas) else None,
        "stpsf_fwhm_mas": round(stpsf_fwhm_mas, 2) if np.isfinite(stpsf_fwhm_mas) else None,
        "n_catalog_sources": n_cat,
        "elapsed_s": round(time.monotonic() - t0, 2),
    }
    (args.out_dir / "bundle_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
