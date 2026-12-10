"""Stage 2 exploratory science demo for NGC 1316 (LSB shells, GCs) and Abell 3128 (G150 grism).

Uses cached L3 _coadd.asdf + L4 _cat.parquet for NGC 1316 (PID 1060, Skycell 052m38x64y60)
and matched L2 direct F158 + slitless G150 grism on WFI10 for Abell 3128 (PID 1061).

Outputs:
- ``records/stage2_ngc1316_demo.csv``
- ``figures/stage2/demo_ngc1316_lsb_and_gc.png``
- ``figures/stage2/demo_abell3128_g150_grism.png``

Usage:
    uv run --locked python scripts/demo_ngc1316_lsb_gc_grism.py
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

REPO_ROOT = Path(__file__).resolve().parents[1]
DL_ROOT = Path("/Users/shuang/data/roman/downloads")
RECORDS_DIR = REPO_ROOT / "records"
FIG_DIR = REPO_ROOT / "figures" / "stage2"

NGC1316_RA = 50.6738
NGC1316_DEC = -37.2082
# Exact conversion from MJy/sr to AB mag/arcsec^2:
# 1 arcsec^2 = (pi / (180*3600))^2 sr = 2.35044305e-11 sr
# F_nu [Jy/arcsec^2] = I [MJy/sr] * 1e6 * 2.35044305e-11 = I * 2.35044305e-5
MJY_SR_TO_JY_ARCSEC2 = 1e6 * (math.pi / (180.0 * 3600.0)) ** 2


def mjy_sr_to_mu_ab(intensity_mjy_sr: np.ndarray) -> np.ndarray:
    """Convert positive surface brightness in MJy/sr to AB mag/arcsec^2."""
    f_jy = intensity_mjy_sr * MJY_SR_TO_JY_ARCSEC2
    return -2.5 * np.log10(np.maximum(f_jy, 1e-30) / 3631.0)


def extract_radial_sb_profile(
    data: np.ndarray,
    good: np.ndarray,
    cx: float,
    cy: float,
    pixel_scale: float = 0.11,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Compute sigma-clipped circular azimuthal SB profile (MJy/sr) and outer sky sigma."""
    ny, nx = data.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr_arcsec = np.hypot(xx - cx, yy - cy) * pixel_scale

    # Estimate local sky from outer corners of the 4.58' skycell (r > 130")
    sky_sel = good & (rr_arcsec >= 130.0) & (rr_arcsec <= 220.0)
    if sky_sel.sum() < 5000:
        sky_sel = good & (rr_arcsec >= 100.0)
    _, sky_med, sky_std = sigma_clipped_stats(data[sky_sel][::4], sigma=3.0, maxiters=3)

    r_edges = np.geomspace(0.3, 125.0, 30)
    r_mid = np.sqrt(r_edges[:-1] * r_edges[1:])
    sb_med = np.full_like(r_mid, np.nan)
    sb_err = np.full_like(r_mid, np.nan)
    for idx in range(len(r_mid)):
        ring = good & (rr_arcsec >= r_edges[idx]) & (rr_arcsec < r_edges[idx + 1])
        n_pix = int(ring.sum())
        if n_pix < 20:
            continue
        vals = data[ring] - sky_med
        med = float(np.median(vals))
        mad = float(1.4826 * np.median(np.abs(vals - med)))
        sb_med[idx] = med
        # Include a conservative ~1.5x correlated-noise factor plus sky pedestal floor
        sb_err[idx] = math.hypot(1.5 * mad / math.sqrt(n_pix), 0.15 * sky_std)
    return r_mid, sb_med, sb_err, float(sky_std)


def find_col(names: list[str], candidates: list[str]) -> str | None:
    for cand in candidates:
        if cand in names:
            return cand
    return None


def main() -> None:
    apply_roman_plot_style()
    RECORDS_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    # -------------------------------------------------------------------------
    # Part 1: NGC 1316 Multi-Band LSB Gallery + Radial Profiles + GC Catalog
    # -------------------------------------------------------------------------
    print("[1/2] Processing NGC 1316 multi-band L3 skycells and L4 Parquet catalogs...")
    bands = [
        ("F062", "r01060_p_v01001001002001_052m38x64y60_f062", "#0072B2"),
        ("F146", "r01060_p_v01001001004001_052m38x64y60_f146", "#009E73"),
        ("F158", "r01060_p_v01001001003001_052m38x64y60_f158", "#E69F00"),
        ("F213", "r01060_p_v01001001001001_052m38x64y60_f213", "#D55E00"),
    ]

    coord_1316 = SkyCoord(ra=NGC1316_RA * u.deg, dec=NGC1316_DEC * u.deg, frame="icrs")
    stamps: dict[str, np.ndarray] = {}
    profiles: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, float]] = {}
    summary_rows: list[dict[str, object]] = []

    half_px = 1400  # 2800 x 2800 px at 0.055"/px = 2.57' x 2.57'
    px_scale_l3 = 0.055
    for band, stem, _col in bands:
        coadd_path = DL_ROOT / "ngc1316" / "L3" / f"{stem}_coadd.asdf"
        with rdm.open(coadd_path) as dm:
            data = np.asarray(dm.data, dtype=np.float32)
            good = (np.asarray(dm.weight) > 0) & np.isfinite(data)
            px_scale_l3 = float(dm.meta.wcsinfo.pixel_scale) * 3600.0
            cx, cy = dm.meta.wcs.world_to_pixel(coord_1316)
            cx, cy = float(cx), float(cy)
        r_mid, sb_med, sb_err, sky_std = extract_radial_sb_profile(
            data, good, cx, cy, pixel_scale=px_scale_l3
        )
        profiles[band] = (r_mid, sb_med, sb_err, sky_std)

        x0, x1 = max(0, int(cx) - half_px), min(data.shape[1], int(cx) + half_px)
        y0, y1 = max(0, int(cy) - half_px), min(data.shape[0], int(cy) + half_px)
        # Downsample 4x for crisp PNG display of 2800x2800 region -> 700x700
        sub = data[y0:y1, x0:x1]
        h4, w4 = (sub.shape[0] // 4) * 4, (sub.shape[1] // 4) * 4
        stamps[band] = np.nanmedian(
            sub[:h4, :w4].reshape(h4 // 4, 4, w4 // 4, 4), axis=(1, 3)
        ).astype(np.float32)

        # Record surface brightness at 10", 60", and 150"
        def sb_at(target_r: float, r_arr: np.ndarray = r_mid, s_arr: np.ndarray = sb_med) -> float:
            i = int(np.argmin(np.abs(r_arr - target_r)))
            return float(mjy_sr_to_mu_ab(s_arr[i])) if s_arr[i] > 0 else float("nan")

        summary_rows.append(
            {
                "band": band,
                "pixel_scale_arcsec": round(px_scale_l3, 5),
                "sky_sigma_mjy_sr": round(sky_std, 5),
                "mu_1sig_px_ab": round(float(mjy_sr_to_mu_ab(sky_std)), 2),
                "mu_10arcsec_ab": round(sb_at(10.0), 2),
                "mu_60arcsec_ab": round(sb_at(60.0), 2),
                "mu_100arcsec_ab": round(sb_at(100.0), 2),
            }
        )

    # Cross-match L4 Parquet catalogs (F062 vs F158) for compact GC/UCD candidates
    cat_f158 = pq.read_table(
        DL_ROOT / "ngc1316" / "L4" / "r01060_p_v01001001003001_052m38x64y60_f158_cat.parquet"
    )
    cat_f062 = pq.read_table(
        DL_ROOT / "ngc1316" / "L4" / "r01060_p_v01001001002001_052m38x64y60_f062_cat.parquet"
    )
    c158_names = cat_f158.column_names
    c062_names = cat_f062.column_names
    ra158 = cat_f158[find_col(c158_names, ["ra_centroid", "ra"])].to_numpy()
    dec158 = cat_f158[find_col(c158_names, ["dec_centroid", "dec"])].to_numpy()
    mag158_col = find_col(c158_names, ["kron_abmag", "kron_f158_abmag"])
    fwhm158_col = find_col(c158_names, ["fwhm", "fluxfrac_radius_50", "fluxfrac_radius_50_f158"])
    flags158_col = find_col(c158_names, ["image_flags", "flags_f158"])

    ra062 = cat_f062[find_col(c062_names, ["ra_centroid", "ra"])].to_numpy()
    dec062 = cat_f062[find_col(c062_names, ["dec_centroid", "dec"])].to_numpy()
    mag062_col = find_col(c062_names, ["kron_abmag", "kron_f062_abmag"])

    # Fallback if abmag column has flux instead
    def extract_abmag(tab, col_name, flux_candidates):
        if col_name is not None:
            return np.asarray(tab[col_name].to_numpy(), dtype=float)
        fcol = find_col(tab.column_names, flux_candidates)
        if fcol is not None:
            flx = np.asarray(tab[fcol].to_numpy(), dtype=float)
            # nJy to AB mag: 31.4 - 2.5*log10(nJy)
            out = np.full_like(flx, np.nan)
            pos = np.isfinite(flx) & (flx > 0)
            out[pos] = 31.4 - 2.5 * np.log10(flx[pos])
            return out
        return np.full(tab.num_rows, np.nan)

    m158 = extract_abmag(cat_f158, mag158_col, ["kron_flux", "aper02_flux", "psf_flux"])
    m062 = extract_abmag(cat_f062, mag062_col, ["kron_flux", "aper02_flux", "psf_flux"])
    fwhm158 = (
        np.asarray(cat_f158[fwhm158_col].to_numpy(), dtype=float)
        if fwhm158_col
        else np.full(cat_f158.num_rows, np.nan)
    )
    ok158 = np.isfinite(ra158) & np.isfinite(dec158) & np.isfinite(m158) & np.isfinite(fwhm158)
    if flags158_col:
        ok158 &= np.asarray(cat_f158[flags158_col].to_numpy()) == 0
    ok062 = np.isfinite(ra062) & np.isfinite(dec062) & np.isfinite(m062)

    sc158 = SkyCoord(ra=ra158[ok158] * u.deg, dec=dec158[ok158] * u.deg)
    sc062 = SkyCoord(ra=ra062[ok062] * u.deg, dec=dec062[ok062] * u.deg)
    idx_m, sep2d, _ = match_coordinates_sky(sc158, sc062)
    matched = sep2d < 0.3 * u.arcsec
    gal_sep = sc158.separation(coord_1316).arcmin
    m158_m = m158[ok158][matched]
    col_062_158 = m062[ok062][idx_m[matched]] - m158_m
    fwhm_m = fwhm158[ok158][matched]
    in_halo = gal_sep[matched] <= 3.5

    print(
        f"  L4 Parquet: F158={cat_f158.num_rows} rows, F062={cat_f062.num_rows} rows, "
        f"matched={int(matched.sum())}, within 3.5'={int(in_halo.sum())}"
    )

    # Figure 4: 2x3 holistic layout (LSB cutouts + R^{1/4} SB profiles + GC diag)
    fig = plt.figure(figsize=(11.4, 7.2), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.05, 1.0])

    for i, (band, title_b) in enumerate(
        [("F062", r"$F062$ ($R$)"), ("F158", r"$F158$ ($H$)"), ("F213", r"$F213$ ($K_s$)")]
    ):
        ax = fig.add_subplot(gs[0, i])
        ax.imshow(asinh_stretch(stamps[band], 12.0, 99.7, 0.03), origin="lower", cmap=cmc.grayC_r)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(rf"NGC 1316 — {title_b} ($2.6' \times 2.6'$)")
        add_scale_bar(
            ax,
            pixel_scale_arcsec=px_scale_l3 * 4.0,
            length_arcsec=30.0,
            label=r"$30''$ ($2.9\,\mathrm{kpc}$)",
            color="black",
            box_alpha=0.12,
        )

    # Bottom-left (spanning 2 cols? No, 1.5 cols via subgridspec for crisp balance!)
    gs_bot = gs[1, :].subgridspec(1, 2, wspace=0.22)
    ax_sb = fig.add_subplot(gs_bot[0, 0])
    for band, _stem, col in bands:
        r_mid, sb_med, sb_err, _sky_std = profiles[band]
        pos = np.isfinite(sb_med) & (sb_med > 2.0 * sb_err)
        r4 = r_mid[pos] ** 0.25
        mu = mjy_sr_to_mu_ab(sb_med[pos])
        mu_err = 1.0857 * sb_err[pos] / sb_med[pos]
        ax_sb.errorbar(
            r4,
            mu,
            yerr=mu_err,
            fmt="o",
            ms=4.0,
            color=col,
            capsize=2.0,
            lw=1.0,
            label=rf"\texttt{{{band}}}",
        )
    ax_sb.invert_yaxis()
    ax_sb.set_xlabel(r"$R^{1/4}$ ($\mathrm{arcsec}^{1/4}$)")
    ax_sb.set_ylabel(r"Surface brightness $\mu_{\mathrm{AB}}$ ($\mathrm{mag\,arcsec^{-2}}$)")
    ax_sb.set_title(r"NGC 1316 azimuthal SB profiles (L3 skycell)")
    ax_sb.legend(loc="upper right", ncol=2, fontsize=8.8)

    # Bottom-right: Compact source (GC/UCD candidate) FWHM vs F158 colored by F062-F158
    ax_gc = fig.add_subplot(gs_bot[0, 1])
    sel_plot = in_halo & (m158_m >= 17.5) & (m158_m <= 25.5) & (fwhm_m > 0.05) & (fwhm_m < 1.2)
    sc = ax_gc.scatter(
        m158_m[sel_plot],
        fwhm_m[sel_plot],
        c=np.clip(col_062_158[sel_plot], -0.2, 2.5),
        s=14,
        alpha=0.75,
        cmap=cmc.roma_r,
        vmin=0.0,
        vmax=2.2,
        edgecolors="none",
    )
    ax_gc.axhline(0.18, color="0.3", ls="--", lw=0.9, label=r"Stellar locus ($\sim 0.18''$)")
    ax_gc.set_xlabel(r"$F158$ Kron AB mag (L4 Parquet)")
    ax_gc.set_ylabel(r"Catalog FWHM (arcsec)")
    ax_gc.set_title(rf"NGC 1316 ($R \le 3.5'$, $N={int(sel_plot.sum())}$ matched)")
    ax_gc.set_xlim(17.5, 25.5)
    ax_gc.set_ylim(0.05, 1.05)
    cbar = fig.colorbar(sc, ax=ax_gc, pad=0.02)
    cbar.set_label(r"$F062 - F158$ (AB mag)")
    ax_gc.legend(loc="upper left", fontsize=8.5)

    fig.savefig(FIG_DIR / "demo_ngc1316_lsb_and_gc.png")
    plt.close(fig)

    # Save NGC 1316 summary CSV
    out_csv = RECORDS_DIR / "stage2_ngc1316_demo.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        fh.write("# generated_by=scripts/demo_ngc1316_lsb_gc_grism.py date=2026-12-09\n")
        writer = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()))
        writer.writeheader()
        writer.writerows(summary_rows)
    print(f"  Wrote {out_csv}")

    # -------------------------------------------------------------------------
    # Part 2: Abell 3128 Matched Direct F158 vs Slitless G150 Grism L2 Demo
    # -------------------------------------------------------------------------
    print("[2/2] Plotting Abell 3128 matched WFI10 L2 F158 direct vs. G150 grism...")
    f158_path = DL_ROOT / "abell3128" / "L2" / "r0106101001001006001_0001_wfi10_f158_cal.asdf"
    grism_path = DL_ROOT / "abell3128" / "L2" / "r0106101001001001001_0001_wfi10_grism_cal.asdf"
    with rdm.open(f158_path) as dm_d, rdm.open(grism_path) as dm_g:
        img_d = np.asarray(dm_d.data, dtype=np.float32)
        img_g = np.asarray(dm_g.data, dtype=np.float32)

    # Crop central 500x500 px region (55" x 55") on WFI10
    y0, y1, x0, x1 = 1800, 2300, 1800, 2300
    crop_d = img_d[y0:y1, x0:x1]
    crop_g = img_g[y0:y1, x0:x1]
    sky_d = float(np.nanmedian(crop_d))
    sky_g = float(np.nanmedian(crop_g))

    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.6), constrained_layout=True)
    axes[0].imshow(asinh_stretch(crop_d - sky_d, 10.0, 99.6, 0.04), origin="lower", cmap=cmc.lipari)
    axes[0].set_title(rf"Abell 3128 WFI10 $F158$ (sky={sky_d:.2f} DN/s)")
    axes[0].set_xticks([])
    axes[0].set_yticks([])
    add_scale_bar(axes[0], 0.11, 10.0, r"$10''$")

    ratio_sky = sky_g / max(sky_d, 1e-6)
    axes[1].imshow(asinh_stretch(crop_g - sky_g, 10.0, 99.6, 0.05), origin="lower", cmap=cmc.lipari)
    axes[1].set_title(rf"Matched $G150$ grism (sky={sky_g:.2f} DN/s, ${ratio_sky:.1f}\times$)")
    axes[1].set_xticks([])
    axes[1].set_yticks([])
    add_scale_bar(axes[1], 0.11, 10.0, r"$10''$")

    # Panel 3: 1D dispersed trace along vertical dispersion axis y through brightest galaxy column
    g_sub = crop_g - sky_g
    col_flux = np.nanmedian(g_sub, axis=0)
    trace_x = int(np.nanargmax(col_flux))
    trace_y = np.nanmedian(g_sub[:, max(0, trace_x - 3) : min(500, trace_x + 4)], axis=1)
    axes[2].step(np.arange(trace_y.size), trace_y, where="mid", color="#0072B2", lw=1.1)
    axes[2].axhline(0.0, color="0.4", ls="--", lw=0.8)
    axes[2].set_xlabel(r"Dispersion axis $\Delta y$ along crop (pixels)")
    axes[2].set_ylabel(r"Sky-subtracted count rate ($\mathrm{DN\,s^{-1}}$)")
    axes[2].set_title(rf"1D $G150$ dispersed trace ($x={trace_x}\,\mathrm{{px}}$)")
    fig.savefig(FIG_DIR / "demo_abell3128_g150_grism.png")
    plt.close(fig)
    print("NGC 1316 & Abell 3128 demos complete!")


if __name__ == "__main__":
    main()
