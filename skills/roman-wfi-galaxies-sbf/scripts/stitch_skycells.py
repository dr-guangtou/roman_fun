#!/usr/bin/env python3
"""Stitch adjacent Roman L3 skycells with zero resampling (exact 4800-px stride) + seam audit.

Usage:
    python stitch_skycells.py --ra 50.6738 --dec -37.2082 --size-arcmin 16.0 \
        --bin-factor 10 --out-fits mosaic_f158.fits tile1_coadd.asdf tile2_coadd.asdf ...
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import astropy.units as u
import numpy as np
import roman_datamodels as rdm
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--ra", type=float, required=True, help="Mosaic center RA (deg)")
    parser.add_argument("--dec", type=float, required=True, help="Mosaic center Dec (deg)")
    parser.add_argument("--size-arcmin", type=float, default=9.0, help="Square mosaic width (')")
    parser.add_argument("--bin-factor", type=int, default=1, help="Integer block-average factor")
    parser.add_argument("--out-fits", type=Path, required=True, help="Output stitched FITS path")
    parser.add_argument("skycells", type=Path, nargs="+", help="Adjacent L3 _coadd.asdf paths")
    args = parser.parse_args()

    bn = max(1, int(args.bin_factor))
    c0 = SkyCoord(ra=args.ra * u.deg, dec=args.dec * u.deg, frame="icrs")

    with rdm.open(args.skycells[0]) as dm_ref:
        ref_wcs = dm_ref.meta.wcs
        ref_wcs.bounding_box = None
        px_native = float(dm_ref.meta.wcsinfo.pixel_scale) * 3600.0
        filt = str(dm_ref.meta.instrument.optical_element)
        cx_ref, cy_ref = ref_wcs.world_to_pixel(c0)
        cx_ref, cy_ref = float(cx_ref), float(cy_ref)

    b_size = int(round(args.size_arcmin * 60.0 / (px_native * bn)))
    full_span = b_size * bn
    x0_ref = ((int(round(cx_ref)) - full_span // 2) // bn) * bn
    y0_ref = ((int(round(cy_ref)) - full_span // 2) // bn) * bn

    num = np.zeros((b_size, b_size), dtype=np.float64)
    den = np.zeros((b_size, b_size), dtype=np.float64)
    tile_maps: list[tuple[str, np.ndarray, np.ndarray]] = []

    for path in args.skycells:
        with rdm.open(path) as dm:
            dm.meta.wcs.bounding_box = None
            sky00 = dm.meta.wcs.pixel_to_world(0.0, 0.0)
            ox_f, oy_f = ref_wcs.world_to_pixel(sky00)
            ox, oy = int(round(float(ox_f))), int(round(float(oy_f)))
            data = np.asarray(dm.data, dtype=np.float32)
            weight = np.asarray(dm.weight, dtype=np.float32)

        ny, nx = data.shape
        ny_b, nx_b = ny // bn, nx // bn
        d_blk = data[: ny_b * bn, : nx_b * bn].reshape(ny_b, bn, nx_b, bn)
        w_blk = weight[: ny_b * bn, : nx_b * bn].reshape(ny_b, bn, nx_b, bn)
        good = np.isfinite(d_blk) & (w_blk > 0)
        w_sum = np.where(good, w_blk, 0.0).sum(axis=(1, 3))
        dw_sum = np.where(good, d_blk * w_blk, 0.0).sum(axis=(1, 3))

        bx0 = (ox - x0_ref) // bn
        by0 = (oy - y0_ref) // bn
        sx0, sx1 = max(0, -bx0), min(nx_b, b_size - bx0)
        sy0, sy1 = max(0, -by0), min(ny_b, b_size - by0)
        if sx1 <= sx0 or sy1 <= sy0:
            continue
        tx0, tx1 = bx0 + sx0, bx0 + sx1
        ty0, ty1 = by0 + sy0, by0 + sy1
        num[ty0:ty1, tx0:tx1] += dw_sum[sy0:sy1, sx0:sx1]
        den[ty0:ty1, tx0:tx1] += w_sum[sy0:sy1, sx0:sx1]

        t_val = np.full((b_size, b_size), np.nan, dtype=np.float32)
        t_ok = np.zeros((b_size, b_size), dtype=bool)
        ok_s = w_sum[sy0:sy1, sx0:sx1] > 0
        t_val[ty0:ty1, tx0:tx1] = np.where(
            ok_s, dw_sum[sy0:sy1, sx0:sx1] / np.maximum(w_sum[sy0:sy1, sx0:sx1], 1e-30), np.nan
        )
        t_ok[ty0:ty1, tx0:tx1] = ok_s
        tile_maps.append((path.name, t_val, t_ok))

    seam_diffs = []
    for i in range(len(tile_maps)):
        for j in range(i + 1, len(tile_maps)):
            ov = tile_maps[i][2] & tile_maps[j][2]
            if ov.sum() >= 20:
                diff = tile_maps[i][1][ov] - tile_maps[j][1][ov]
                diff = diff[np.isfinite(diff)]
                if diff.size >= 20:
                    seam_diffs.append(float(np.median(diff)))

    mosaic = np.where(den > 0, num / np.maximum(den, 1e-30), np.nan).astype(np.float32)
    px_out = px_native * bn
    w_out = WCS(naxis=2)
    w_out.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w_out.wcs.crpix = [(cx_ref - x0_ref) / bn + 1.0, (cy_ref - y0_ref) / bn + 1.0]
    w_out.wcs.crval = [args.ra, args.dec]
    w_out.wcs.cdelt = [-px_out / 3600.0, px_out / 3600.0]

    args.out_fits.parent.mkdir(parents=True, exist_ok=True)
    hdr = w_out.to_header()
    hdr["FILTER"] = filt
    hdr["BUNIT"] = "MJy/sr"
    hdr["PIXSCALE"] = (round(px_out, 6), "arcsec/px")
    hdr["NTILES"] = len(tile_maps)
    fits.PrimaryHDU(data=mosaic, header=hdr).writeto(args.out_fits, overwrite=True)

    summary = {
        "out_fits": str(args.out_fits),
        "filter": filt,
        "shape": [b_size, b_size],
        "pixel_scale_arcsec": round(px_out, 6),
        "valid_fraction": round(float(np.isfinite(mosaic).mean()), 5),
        "n_seams": len(seam_diffs),
        "seam_med_abs_mjy_sr": round(float(np.median(np.abs(seam_diffs))), 5)
        if seam_diffs
        else None,
        "seam_max_abs_mjy_sr": round(float(np.max(np.abs(seam_diffs))), 5) if seam_diffs else None,
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
