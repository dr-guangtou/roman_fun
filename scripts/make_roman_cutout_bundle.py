"""Create a science-ready Roman WFI cutout bundle from local L2 (_cal.asdf) or L3 (_coadd.asdf).

Produces a self-contained directory containing:
- ``cutout.asdf``: native full-array ASDF cutout via ``astrocut.ASDFCutout(..., lite=False)``
- ``cutout_science.fits``: multi-extension FITS with ``float32``-cast science, error, variance,
  DQ/weight/context/dumo extensions, and celestial WCS header
- ``empirical_psf.fits``: empirical ePSF stacked from isolated high-S/N point sources in the
  same image (plus ``empirical_psf_stars.csv``)
- ``stpsf_model.fits`` (optional): theoretical ``stpsf.WFI`` PSF matched to filter & detector
- ``catalog_cutout.csv`` (optional): L4 ``_cat.parquet`` sources inside the cutout box (read via
  ``pyarrow`` to preserve full metadata)
- ``bundle_manifest.json``: provenance, units, dtypes, and empirical vs. STPSF FWHM summary

Usage:
    uv run --locked python scripts/make_roman_cutout_bundle.py \
        --asdf PATH --ra 50.6738 --dec -37.2082 --size-px 600 \
        --out-dir /Users/shuang/data/roman/downloads/bundles/ngc1316_f158 \
        [--parquet PATH] [--with-stpsf]
"""

import argparse
import json
import math
import time
from pathlib import Path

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


def fit_circular_moffat_or_gauss_fwhm(stamp: np.ndarray) -> tuple[float, float, float]:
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
        r2 = (x - cx) ** 2 + (y - cy) ** 2
        return bg + amp * np.exp(-0.5 * r2 / max(sigma, 0.1) ** 2)

    try:
        popt, _ = curve_fit(
            model,
            (xx[mask].ravel(), yy[mask].ravel()),
            stamp[mask].ravel(),
            p0=[amp0, x0, y0, 1.0, bg0],
            bounds=([0, x0 - 3, y0 - 3, 0.25, -np.inf], [np.inf, x0 + 3, y0 + 3, 8.0, np.inf]),
            maxfev=2000,
        )
        fwhm_px = 2.0 * math.sqrt(2.0 * math.log(2.0)) * float(popt[3])
        return fwhm_px, float(popt[0]), float(popt[4])
    except Exception:
        return float("nan"), amp0, bg0


def build_empirical_psf(
    data: np.ndarray,
    good_mask: np.ndarray,
    stamp_half: int = 12,
    max_stars: int = 40,
    pixel_scale_arcsec: float = 0.11,
) -> tuple[np.ndarray, list[dict[str, float]]]:
    """Select isolated unsaturated point sources and median-stack a normalized empirical PSF."""
    ny, nx = data.shape
    scale_fac = max(0.11 / max(pixel_scale_arcsec, 0.01), 0.5)
    eff_half = int(round(stamp_half * scale_fac))
    margin = eff_half + 12
    sub = data[margin : ny - margin, margin : nx - margin]
    sub_good = good_mask[margin : ny - margin, margin : nx - margin]
    vals = sub[sub_good & np.isfinite(sub)]
    if vals.size < 1000:
        return np.zeros((2 * eff_half + 1, 2 * eff_half + 1), dtype=np.float32), []

    mean, med, std = sigma_clipped_stats(vals[::4], sigma=3.0, maxiters=3)
    finder = DAOStarFinder(
        fwhm=1.8 * scale_fac,
        threshold=25.0 * max(std, 1e-6),
        exclude_border=True,
    )
    sources = finder(sub - med)
    if sources is None or len(sources) == 0:
        return np.zeros((2 * eff_half + 1, 2 * eff_half + 1), dtype=np.float32), []

    # Sort by flux; scan cleanly to collect genuine compact point sources (skipping galaxies/GCs)
    order = np.argsort(sources["flux"])[::-1]
    sources = sources[order]

    stamps = []
    star_records: list[dict[str, float]] = []
    size = 2 * eff_half + 1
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
        bg = float(np.median(patch[annulus]))
        clean = patch - bg
        peak = float(clean[eff_half, eff_half])
        if peak <= 0 or peak < 0.9 * float(np.max(clean)):
            continue
        outer = clean[rr >= 4.0 * scale_fac]
        if float(np.max(outer)) > 0.15 * peak:
            continue
        f_r2 = float(np.sum(clean[rr <= 2.0 * scale_fac]))
        f_r6 = float(np.sum(clean[rr <= 6.0 * scale_fac]))
        if f_r6 <= 0 or (f_r2 / f_r6) < 0.45:
            continue
        fwhm_px, fit_peak, _ = fit_circular_moffat_or_gauss_fwhm(clean)
        if not np.isfinite(fwhm_px) or fwhm_px < 0.6 * scale_fac or fwhm_px > 3.0 * scale_fac:
            continue
        stamps.append(clean / f_r6)
        star_records.append(
            {
                "x": float(xc),
                "y": float(yc),
                "peak": peak,
                "flux_r6": f_r6,
                "fwhm_px": fwhm_px,
                "fwhm_mas": fwhm_px * pixel_scale_arcsec * 1000.0,
                "sharpness": float(row["sharpness"]),
            }
        )

    if not stamps:
        return np.zeros((size, size), dtype=np.float32), []

    # Reject extended outliers above the compact stellar locus (use 35th percentile anchor)
    fwhms = np.array([r["fwhm_px"] for r in star_records])
    f_anchor = float(np.percentile(fwhms, 35))
    f_mad = float(1.4826 * np.median(np.abs(fwhms - f_anchor)))
    keep = (fwhms >= f_anchor - max(2.5 * f_mad, 0.20 * scale_fac)) & (
        fwhms <= f_anchor + max(2.0 * f_mad, 0.25 * scale_fac)
    )
    kept_stamps = [s for s, k in zip(stamps, keep, strict=True) if k]
    kept_records = [r for r, k in zip(star_records, keep, strict=True) if k]

    epsf = np.median(np.stack(kept_stamps, axis=0), axis=0).astype(np.float32)
    total = float(np.sum(epsf[rr <= 8.0 * scale_fac]))
    if total > 0:
        epsf /= total
    return epsf, kept_records


def compute_stpsf_model(
    optical_element: str,
    detector: str = "WFI10",
    detector_pos: tuple[float, float] = (2044.0, 2044.0),
    fov_pixels: int = 25,
) -> tuple[np.ndarray, float]:
    """Compute a matched theoretical Roman WFI PSF using STPSF 2.3.1."""
    import stpsf

    wfi = stpsf.WFI()
    wfi.filter = optical_element.upper()
    wfi.detector = detector.upper() if detector and detector.upper().startswith("WFI") else "WFI10"
    wfi.detector_position = detector_pos
    hdul = wfi.calc_psf(fov_pixels=fov_pixels, oversample=2)
    det_psf = hdul["DET_SAMP"].data.astype(np.float32)
    fwhm_px, _, _ = fit_circular_moffat_or_gauss_fwhm(det_psf)
    return det_psf, fwhm_px


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "--asdf", required=True, help="Path to local L2 _cal.asdf or L3 _coadd.asdf"
    )
    parser.add_argument("--ra", type=float, required=True, help="Target RA (deg)")
    parser.add_argument("--dec", type=float, required=True, help="Target Dec (deg)")
    parser.add_argument("--size-px", type=int, default=400, help="Cutout size in pixels")
    parser.add_argument("--out-dir", required=True, help="Output bundle directory")
    parser.add_argument("--parquet", default="", help="Optional local L4 _cat.parquet path")
    parser.add_argument("--with-stpsf", action="store_true", help="Also generate STPSF model")
    args = parser.parse_args()

    t0 = time.monotonic()
    asdf_path = Path(args.asdf)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    coord = SkyCoord(ra=args.ra * u.deg, dec=args.dec * u.deg, frame="icrs")

    # 1. Full-array ASDF cutout via astrocut
    cut = ASDFCutout(str(asdf_path), coord, cutout_size=args.size_px, lite=False)
    af = cut.asdf_cutouts["cutout"][0]
    af.write_to(out_dir / "cutout.asdf")

    # 2. Build float32-safe multi-extension FITS from the full cutout
    roman_node = af.tree["roman"]
    hdul = fits.HDUList([fits.PrimaryHDU()])
    array_info: dict[str, dict[str, object]] = {}
    for key, val in roman_node.items():
        if key == "meta" or not hasattr(val, "shape") or not hasattr(val, "dtype"):
            continue
        arr = np.asarray(val)
        orig_dtype = str(arr.dtype)
        if arr.dtype == np.float16:
            arr = arr.astype(np.float32)
        hdu = fits.ImageHDU(data=arr, name=key.upper()[:16])
        hdu.header["ORIGDTYP"] = orig_dtype
        hdul.append(hdu)
        array_info[key] = {"shape": list(arr.shape), "orig_dtype": orig_dtype}
    hdul.writeto(out_dir / "cutout_science.fits", overwrite=True)

    # 3. Inspect full image for metadata + empirical PSF
    with rdm.open(asdf_path) as dm:
        data = np.asarray(dm.data, dtype=np.float32)
        if hasattr(dm, "dq") and dm.dq is not None:
            good_mask = (np.asarray(dm.dq) & 1) == 0
        elif hasattr(dm, "weight") and dm.weight is not None:
            good_mask = np.asarray(dm.weight) > 0
        else:
            good_mask = np.isfinite(data)
        meta = dm.meta
        opt_elem = str(meta.instrument.optical_element)
        detector = str(getattr(meta.instrument, "detector", "MOSAIC"))
        cal_ver = str(meta.get("calibration_software_version", ""))
        model_type = type(dm).__name__
        px_scale = (
            float(meta.wcsinfo.pixel_scale) * 3600.0
            if "wcsinfo" in meta and getattr(meta.wcsinfo, "pixel_scale", None)
            else 0.11
        )

    epsf, star_records = build_empirical_psf(data, good_mask, pixel_scale_arcsec=px_scale)
    fits.PrimaryHDU(data=epsf).writeto(out_dir / "empirical_psf.fits", overwrite=True)
    epsf_fwhm_px, _, _ = fit_circular_moffat_or_gauss_fwhm(epsf)
    if star_records:
        import csv

        with (out_dir / "empirical_psf_stars.csv").open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(star_records[0].keys()))
            writer.writeheader()
            writer.writerows(star_records)

    # 4. Optional STPSF model
    stpsf_fwhm_px = float("nan")
    if args.with_stpsf and opt_elem.upper().startswith("F"):
        det_psf, stpsf_fwhm_px = compute_stpsf_model(
            opt_elem,
            detector=detector if detector.startswith("WFI") else "WFI10",
            fov_pixels=epsf.shape[0],
        )
        fits.PrimaryHDU(data=det_psf).writeto(out_dir / "stpsf_model.fits", overwrite=True)

    # 5. Optional PyArrow Parquet catalog cross-match inside cutout box
    n_cat_matches = 0
    if args.parquet:
        table = pq.read_table(args.parquet)
        df_cols = {c: table[c].to_numpy() for c in table.column_names}
        ra_col = "ra_centroid" if "ra_centroid" in df_cols else "ra"
        dec_col = "dec_centroid" if "dec_centroid" in df_cols else "dec"
        if ra_col in df_cols and dec_col in df_cols:
            cat_ra = np.asarray(df_cols[ra_col], dtype=float)
            cat_dec = np.asarray(df_cols[dec_col], dtype=float)
            half_deg = (args.size_px * 0.11 / 3600.0) * 0.6
            cosd = math.cos(math.radians(args.dec))
            sel = (
                np.isfinite(cat_ra)
                & np.isfinite(cat_dec)
                & (np.abs(cat_dec - args.dec) <= half_deg)
                & (np.abs(cat_ra - args.ra) * cosd <= half_deg)
            )
            idx = np.where(sel)[0]
            n_cat_matches = int(idx.size)
            sub_tab = table.take(idx)
            import pyarrow.csv as pa_csv

            pa_csv.write_csv(sub_tab, out_dir / "catalog_cutout.csv")

    manifest = {
        "source_asdf": str(asdf_path),
        "model_type": model_type,
        "optical_element": opt_elem,
        "detector": detector,
        "romancal_version": cal_ver,
        "target_ra_deg": args.ra,
        "target_dec_deg": args.dec,
        "cutout_size_px": args.size_px,
        "arrays": array_info,
        "pixel_scale_arcsec": round(px_scale, 5),
        "n_empirical_psf_stars": len(star_records),
        "empirical_psf_fwhm_px": round(epsf_fwhm_px, 3) if np.isfinite(epsf_fwhm_px) else None,
        "empirical_psf_fwhm_mas": round(epsf_fwhm_px * px_scale * 1000.0, 1)
        if np.isfinite(epsf_fwhm_px)
        else None,
        "stpsf_fwhm_px": round(stpsf_fwhm_px, 3) if np.isfinite(stpsf_fwhm_px) else None,
        "stpsf_fwhm_mas": round(stpsf_fwhm_px * 110.0, 1) if np.isfinite(stpsf_fwhm_px) else None,
        "catalog_matches_in_cutout": n_cat_matches,
        "runtime_s": round(time.monotonic() - t0, 2),
    }
    (out_dir / "bundle_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
