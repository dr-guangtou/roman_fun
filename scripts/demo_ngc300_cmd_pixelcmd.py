"""Stage 2 exploratory science demo for NGC 300: resolved CMD and PSF-matched pixel-CMD.

Uses cached L3 _coadd.asdf + L4 _cat.parquet for NGC 300 (PID 1089, Skycell 014m38x51y54,
F062, F158, F184, observed 2026-11-05).

Outputs:
- ``records/stage2_ngc300_demo.csv``
- ``figures/stage2/demo_ngc300_cmd_and_pixelcmd.png``

Usage:
    uv run --locked python scripts/demo_ngc300_cmd_pixelcmd.py
"""

import csv
import math
from pathlib import Path

import astropy.units as u
import cmcrameri.cm as cmc
import matplotlib.pyplot as plt
import numpy as np
import pyarrow.parquet as pq
import roman_datamodels as rdm
from astropy.coordinates import SkyCoord, match_coordinates_sky
from astropy.stats import sigma_clipped_stats
from plot_style import add_scale_bar, apply_roman_plot_style, asinh_stretch
from scipy.ndimage import gaussian_filter

REPO_ROOT = Path(__file__).resolve().parents[1]
DL_ROOT = Path("/Users/shuang/data/roman/downloads")
RECORDS_DIR = REPO_ROOT / "records"
FIG_DIR = REPO_ROOT / "figures" / "stage2"

NGC300_RA = 13.7228
NGC300_DEC = -37.6844
MJY_SR_TO_JY_ARCSEC2 = 1e6 * (math.pi / (180.0 * 3600.0)) ** 2


def mjy_sr_to_mu_ab(intensity_mjy_sr: np.ndarray) -> np.ndarray:
    f_jy = intensity_mjy_sr * MJY_SR_TO_JY_ARCSEC2
    return -2.5 * np.log10(np.maximum(f_jy, 1e-30) / 3631.0)


def find_col(names: list[str], candidates: list[str]) -> str | None:
    for cand in candidates:
        if cand in names:
            return cand
    return None


def extract_abmag(tab, mag_candidates: list[str], flux_candidates: list[str]) -> np.ndarray:
    mcol = find_col(tab.column_names, mag_candidates)
    if mcol is not None:
        return np.asarray(tab[mcol].to_numpy(), dtype=float)
    fcol = find_col(tab.column_names, flux_candidates)
    if fcol is not None:
        flx = np.asarray(tab[fcol].to_numpy(), dtype=float)
        out = np.full_like(flx, np.nan)
        pos = np.isfinite(flx) & (flx > 0)
        out[pos] = 31.4 - 2.5 * np.log10(flx[pos])
        return out
    return np.full(tab.num_rows, np.nan)


def main() -> None:
    apply_roman_plot_style()
    RECORDS_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    print("[1/2] Loading NGC 300 L3 skycells (F062, F158, F184) and L4 Parquet catalogs...")
    f062_path = DL_ROOT / "ngc300/L3/r01089_p_v03038001003001_014m38x51y54_f062_coadd.asdf"
    f158_path = DL_ROOT / "ngc300/L3/r01089_p_v03038001001001_014m38x51y54_f158_coadd.asdf"
    f184_path = DL_ROOT / "ngc300/L3/r01089_p_v03038001002001_014m38x51y54_f184_coadd.asdf"

    coord_300 = SkyCoord(ra=NGC300_RA * u.deg, dec=NGC300_DEC * u.deg, frame="icrs")
    with rdm.open(f062_path) as d062, rdm.open(f158_path) as d158, rdm.open(f184_path) as d184:
        img062 = np.asarray(d062.data, dtype=np.float32)
        img158 = np.asarray(d158.data, dtype=np.float32)
        img184 = np.asarray(d184.data, dtype=np.float32)
        px_scale = float(d158.meta.wcsinfo.pixel_scale) * 3600.0
        good = (
            (np.asarray(d062.weight) > 0)
            & (np.asarray(d158.weight) > 0)
            & (np.asarray(d184.weight) > 0)
            & np.isfinite(img062)
            & np.isfinite(img158)
            & np.isfinite(img184)
        )
        cx, cy = d158.meta.wcs.world_to_pixel(coord_300)
        cx, cy = int(round(float(cx))), int(round(float(cy)))

    # 1. Resolved-star CMD from L4 Parquet catalogs (F062 vs F158)
    cat062 = pq.read_table(
        DL_ROOT / "ngc300/L4/r01089_p_v03038001003001_014m38x51y54_f062_cat.parquet"
    )
    cat158 = pq.read_table(
        DL_ROOT / "ngc300/L4/r01089_p_v03038001001001_014m38x51y54_f158_cat.parquet"
    )
    ra158 = cat158[find_col(cat158.column_names, ["ra_centroid", "ra"])].to_numpy()
    dec158 = cat158[find_col(cat158.column_names, ["dec_centroid", "dec"])].to_numpy()
    ra062 = cat062[find_col(cat062.column_names, ["ra_centroid", "ra"])].to_numpy()
    dec062 = cat062[find_col(cat062.column_names, ["dec_centroid", "dec"])].to_numpy()

    m158 = extract_abmag(
        cat158,
        ["psf_abmag", "kron_abmag"],
        ["psf_flux", "aper02_flux", "kron_flux"],
    )
    m062 = extract_abmag(
        cat062,
        ["psf_abmag", "kron_abmag"],
        ["psf_flux", "aper02_flux", "kron_flux"],
    )
    fcol158 = find_col(cat158.column_names, ["image_flags", "flags_f158"])
    ok158 = np.isfinite(ra158) & np.isfinite(dec158) & np.isfinite(m158)
    if fcol158:
        ok158 &= np.asarray(cat158[fcol158].to_numpy()) == 0
    ok062 = np.isfinite(ra062) & np.isfinite(dec062) & np.isfinite(m062)

    sc158 = SkyCoord(ra=ra158[ok158] * u.deg, dec=dec158[ok158] * u.deg)
    sc062 = SkyCoord(ra=ra062[ok062] * u.deg, dec=dec062[ok062] * u.deg)
    idx_m, sep2d, _ = match_coordinates_sky(sc158, sc062)
    matched = sep2d < 0.25 * u.arcsec
    m158_cmd = m158[ok158][matched]
    col_cmd = m062[ok062][idx_m[matched]] - m158_cmd

    # 2. PSF-matched Pixel-CMD (Gaussian-match F062 to F158 on identical L3 skycell grid!)
    # Sky estimation from outer corners of the skycell
    sky062 = float(sigma_clipped_stats(img062[good][::20], sigma=3.0, maxiters=3)[1])
    sky158 = float(sigma_clipped_stats(img158[good][::20], sigma=3.0, maxiters=3)[1])
    # Mild Gaussian kernel matching F062 (~1.6 px) -> F158 (~1.8 px) on L3 grid
    img062_m = gaussian_filter(np.where(good, img062 - sky062, 0.0), sigma=0.45)
    img158_s = np.where(good, img158 - sky158, 0.0)

    # Pick two 400x400 px patches inside valid weight>0 footprint: inner disk vs outer disk/halo
    def patch_slice(px: int, py: int, half: int = 200):
        py_c = int(np.clip(py, half + 20, img158.shape[0] - half - 20))
        px_c = int(np.clip(px, half + 20, img158.shape[1] - half - 20))
        return slice(py_c - half, py_c + half), slice(px_c - half, px_c + half)

    s_disk = patch_slice(cx + 350, cy + 250, half=200)
    # Choose outer patch farthest from (cx, cy) among valid high-coverage interior corners
    corner_candidates = [
        (600, 600),
        (4400, 600),
        (600, 4400),
        (4400, 4400),
    ]
    best_corner = max(
        (c for c in corner_candidates if good[patch_slice(c[0], c[1], 200)].mean() > 0.9),
        key=lambda c: math.hypot(c[0] - cx, c[1] - cy),
        default=(800, 800),
    )
    s_halo = patch_slice(best_corner[0], best_corner[1], half=200)

    def extract_pixel_cmd(slc):
        a062 = img062_m[slc]
        a158 = img158_s[slc]
        gm = good[slc] & (a062 > 0.05) & (a158 > 0.05)
        mu158 = mjy_sr_to_mu_ab(a158[gm])
        col_px = mjy_sr_to_mu_ab(a062[gm]) - mu158
        return col_px, mu158

    px_col_disk, px_mu_disk = extract_pixel_cmd(s_disk)
    px_col_halo, px_mu_halo = extract_pixel_cmd(s_halo)

    print(
        f"  NGC 300 catalogs: F158={cat158.num_rows}, F062={cat062.num_rows}, "
        f"matched={int(matched.sum())}; pixel-CMD disk={px_mu_disk.size}, halo={px_mu_halo.size}"
    )

    # -------------------------------------------------------------------------
    # Figure 6: 3-panel NGC 300 Resolved Zoom + Resolved CMD + Pixel-CMD
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.9), constrained_layout=True)

    # Panel A: Resolved stellar field zoom (400x400 px at 0.055"/px = 22" x 22" = 213 pc at 2 Mpc)
    z_slc = patch_slice(cx + 350, cy + 250, half=200)
    axes[0].imshow(
        asinh_stretch(img158[z_slc] - sky158, 10.0, 99.7, 0.03),
        origin="lower",
        cmap=cmc.lipari,
    )
    axes[0].set_xticks([])
    axes[0].set_yticks([])
    axes[0].set_title(r"NGC 300 disk zoom ($F158$, $22'' \times 22''$)")
    add_scale_bar(axes[0], px_scale, 5.0, r"$5''$ ($48\,\mathrm{pc}$)")

    # Panel B: Resolved-Star CMD (Hess 2D histogram)
    sel_cmd = (
        np.isfinite(col_cmd)
        & np.isfinite(m158_cmd)
        & (col_cmd >= -1.0)
        & (col_cmd <= 3.5)
        & (m158_cmd >= 16.5)
        & (m158_cmd <= 26.5)
    )
    h2d, xedges, yedges = np.histogram2d(
        col_cmd[sel_cmd], m158_cmd[sel_cmd], bins=[75, 75], range=[[-0.8, 3.2], [17.0, 26.0]]
    )
    axes[1].imshow(
        np.log10(h2d.T + 1.0),
        origin="lower",
        aspect="auto",
        extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]],
        cmap=cmc.batlow,
    )
    axes[1].invert_yaxis()
    axes[1].set_xlabel(r"$F062 - F158$ (AB mag)")
    axes[1].set_ylabel(r"$F158$ (AB mag)")
    axes[1].set_title(rf"Resolved-star CMD ($N={int(sel_cmd.sum()):,}$)")

    # Panel C: PSF-matched Pixel-CMD (Disk Hess + Outer Halo contour)
    sel_pd = (
        (px_col_disk >= -0.8) & (px_col_disk <= 3.2) & (px_mu_disk >= 17.5) & (px_mu_disk <= 25.0)
    )
    hp, xe, ye = np.histogram2d(
        px_col_disk[sel_pd], px_mu_disk[sel_pd], bins=[65, 65], range=[[-0.6, 3.0], [18.0, 24.5]]
    )
    axes[2].imshow(
        np.log10(hp.T + 1.0),
        origin="lower",
        aspect="auto",
        extent=[xe[0], xe[-1], ye[0], ye[-1]],
        cmap=cmc.oslo_r,
    )
    if px_mu_halo.size > 200:
        sel_ph = (
            (px_col_halo >= -0.6)
            & (px_col_halo <= 3.0)
            & (px_mu_halo >= 18.0)
            & (px_mu_halo <= 24.5)
        )
        hh, _, _ = np.histogram2d(
            px_col_halo[sel_ph],
            px_mu_halo[sel_ph],
            bins=[30, 30],
            range=[[-0.6, 3.0], [18.0, 24.5]],
        )
        hh_x = np.linspace(-0.6, 3.0, 30)
        hh_y = np.linspace(18.0, 24.5, 30)
        if np.max(hh) > 5:
            axes[2].contour(
                hh_x,
                hh_y,
                hh.T,
                levels=[np.percentile(hh[hh > 0], 60), np.percentile(hh[hh > 0], 88)],
                colors=["#D55E00"],
                linewidths=1.2,
            )
            axes[2].plot([], [], color="#D55E00", lw=1.2, label=r"Outer disk/halo")
            axes[2].legend(loc="upper left", fontsize=8.5)
    axes[2].invert_yaxis()
    axes[2].set_xlabel(r"Pixel color $(F062 - F158)_{\mathrm{px}}$ (AB)")
    axes[2].set_ylabel(r"Pixel $\mu_{F158}$ ($\mathrm{mag\,arcsec^{-2}}$)")
    axes[2].set_title(r"PSF-matched pixel-CMD (disk vs. halo)")

    fig.savefig(FIG_DIR / "demo_ngc300_cmd_and_pixelcmd.png")
    plt.close(fig)

    out_csv = RECORDS_DIR / "stage2_ngc300_demo.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        fh.write("# generated_by=scripts/demo_ngc300_cmd_pixelcmd.py date=2026-12-09\n")
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "n_cat_f062",
                "n_cat_f158",
                "n_matched_cmd",
                "cmd_median_f158_ab",
                "cmd_median_f062_minus_f158",
                "pixel_cmd_n_disk",
                "pixel_cmd_med_col_disk",
                "pixel_cmd_n_halo",
                "pixel_cmd_med_col_halo",
            ],
        )
        writer.writeheader()
        writer.writerow(
            {
                "n_cat_f062": cat062.num_rows,
                "n_cat_f158": cat158.num_rows,
                "n_matched_cmd": int(sel_cmd.sum()),
                "cmd_median_f158_ab": round(float(np.median(m158_cmd[sel_cmd])), 3),
                "cmd_median_f062_minus_f158": round(float(np.median(col_cmd[sel_cmd])), 3),
                "pixel_cmd_n_disk": int(sel_pd.sum()),
                "pixel_cmd_med_col_disk": round(float(np.median(px_col_disk[sel_pd])), 3),
                "pixel_cmd_n_halo": int(px_mu_halo.size),
                "pixel_cmd_med_col_halo": round(float(np.median(px_col_halo)), 3)
                if px_mu_halo.size > 0
                else "",
            }
        )
    print(f"Wrote {out_csv}; NGC 300 demo complete!")


if __name__ == "__main__":
    main()
