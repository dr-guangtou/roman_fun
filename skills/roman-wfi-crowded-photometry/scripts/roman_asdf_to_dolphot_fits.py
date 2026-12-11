#!/usr/bin/env python3
"""Convert live Roman L2 _cal.asdf files to DOLPHOT 2.1 FITS (with mid_time fallback).

Fixes the AttributeError in DOLPHOT 2.1's shipped romanASDF_to_fits.py (which assumes
model.meta.exposure.mid_time, absent in live romancal 1.2.0 commissioning L2 files) by
falling back to 0.5 * (start_time + end_time). Optionally runs romanmaskfits and calcsky.

Usage:
    python roman_asdf_to_dolphot_fits.py --out-dir ./dolphot_run \
        [--run-preprocess --dolphot-bin "$DOLPHOT_HOME/bin"] \
        /path/to/r*_cal.asdf
"""

from __future__ import annotations

import argparse
import os
import subprocess
from pathlib import Path

import roman_datamodels as rdm
from astropy.io import fits
from astropy.time import Time


def convert_one_asdf(input_asdf: Path, output_fits: Path) -> None:
    """Convert one Roman L2 _cal.asdf into a multi-extension FITS ready for romanmaskfits."""
    with rdm.open(input_asdf) as model:
        instrument = str(model.meta.instrument.name)
        detector = str(model.meta.instrument.detector)
        filter_name = str(model.meta.instrument.optical_element)
        efftime = float(model.meta.exposure.effective_exposure_time)
        has_phot = hasattr(model.meta, "photometry")
        photmjsr = (
            float(getattr(model.meta.photometry, "conversion_megajanskys", 0.0))
            if has_phot
            else None
        )
        pixarea = float(getattr(model.meta.photometry, "pixel_area", 0.0)) if has_phot else None

        # Live romancal 1.2.0 omits meta.exposure.mid_time; compute exact midpoint from start/end
        if hasattr(model.meta.exposure, "mid_time"):
            mid_time = float(
                Time(str(model.meta.exposure.mid_time), format="isot", scale="utc").mjd
            )
        else:
            t0 = float(Time(str(model.meta.exposure.start_time), format="isot", scale="utc").mjd)
            t1 = float(Time(str(model.meta.exposure.end_time), format="isot", scale="utc").mjd)
            mid_time = 0.5 * (t0 + t1)

        cal_step = getattr(model.meta, "cal_step", None)
        cal_flux = str(getattr(cal_step, "flux", "INCOMPLETE")) if cal_step is not None else "NONE"

        ny, nx = model.data.shape
        fits_wcs = model.meta.wcs.to_fits_sip(bounding_box=((-0.5, nx - 0.5), (-0.5, ny - 0.5)))

        primary = fits.PrimaryHDU()
        primary.header["INSTRUME"] = (instrument, "Instrument")
        primary.header["DETECTOR"] = (detector, "Detector")
        primary.header["FILTER"] = (filter_name, "Filter")
        primary.header["EXPTIME"] = (efftime, "Effective exposure time [s]")
        primary.header["PHOTMJSR"] = (photmjsr, "Flux density producing 1 DN/s [MJy/sr]")
        primary.header["PIXAREA"] = (pixarea, "Nominal pixel area [sr]")
        primary.header["MID_TIME"] = (mid_time, "Mid-exposure time [MJD]")
        primary.header["CAL_FLUX"] = (cal_flux, "Flux calibration step status")

        data_hdu = fits.ImageHDU(data=model.data, header=fits_wcs, name="DATA")
        dq_hdu = fits.ImageHDU(data=model.dq, name="DQ")
        err_hdu = fits.ImageHDU(data=model.err.astype("float32"), name="ERR")
        var_hdu = fits.ImageHDU(data=model.var_poisson.astype("float32"), name="VAR_POISSON")
        fits.HDUList([primary, data_hdu, dq_hdu, err_hdu, var_hdu]).writeto(
            output_fits, overwrite=True
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out-dir", type=Path, required=True, help="Output directory for FITS")
    parser.add_argument(
        "--run-preprocess",
        action="store_true",
        help="Also run romanmaskfits and calcsky in --out-dir",
    )
    parser.add_argument(
        "--dolphot-bin",
        type=Path,
        default=Path(os.environ.get("DOLPHOT_HOME", "dolphot2.1")) / "bin",
        help="Path to DOLPHOT bin/ directory (contains romanmaskfits and calcsky)",
    )
    parser.add_argument("inputs", type=Path, nargs="+", help="Roman L2 _cal.asdf paths")
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    for src in args.inputs:
        stem = src.name.replace("_cal.asdf", "").replace(".asdf", "")
        dst = args.out_dir / f"{stem}.fits"
        print(f"[ASDF->FITS] {src.name} -> {dst.name}")
        convert_one_asdf(src, dst)
        if args.run_preprocess:
            subprocess.run([str(args.dolphot_bin / "romanmaskfits"), str(dst)], check=True)
            subprocess.run(
                [
                    str(args.dolphot_bin / "calcsky"),
                    str(args.out_dir / stem),
                    "10",
                    "25",
                    "-64",
                    "2.25",
                    "2.00",
                ],
                check=True,
            )


if __name__ == "__main__":
    main()
