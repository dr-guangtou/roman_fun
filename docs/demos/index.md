# Stage 2 hands-on demos

Live, end-to-end validation of Roman WFI archive access, native ASDF/Parquet data models,
commissioning systematics QA, and exploratory science workflows on real `romancal` 1.2.0
commissioning observations cached directly from AWS S3 (`s3://stpubdata/roman/public/`).

:::{note}
**Live verification snapshot (`2026-12-10`)**: All results in this section were measured directly
on **40 cached files (`12.59 GB`, SHA-256 verified)** across three Dataset F / Dataset I fields
under `$ROMAN_DATA_DIR/downloads/` (SHA-256 provenance manifest:
`$ROMAN_DATA_DIR/manifests/stage2_downloads_manifest.csv`):

- **NGC 1316 (Fornax A, Dataset F, PID `1060`)**: `2026-11-10..11` (post-focus, post-AMS bump,
  overlaps Euclid DR1); `2 × 2` zero-resampling skycell mosaic (`052m38x63/64 y60/61` across
  `F062, F146, F158, F213`) + centered `WFI02` L2 dither pair (`0017/0018`) + `WFI10` & `WFI18` L2.
- **NGC 300 (Dataset I, PID `1089`)**: `2026-11-05` evening (tail of Nov 1–5 AMS `+5 K` thermal
  bump); Skycell `014m38x51y54` (`F062, F158, F184`) + `WFI01` L2.
- **Abell 3128 (Dataset F, PID `1061`)**: `2026-10-26..27` (`WFI10` matched L2 direct `F158` +
  slitless `G150` grism).
:::

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} Commissioning systematics & PSF QA
:link: systematics_qa
:link-type: doc

Live discovery of `0.055"/px` L3 Skycells, Nov 5 AMS thermal PSF broadening, `WFI18`/`dumo` audit,
and L2 IPC vs. L3 Drizzle sky noise power spectra $P_1(k)$.
:::

:::{grid-item-card} NGC 1316 (LSB, GCs) & Abell 3128 (G150 grism)
:link: ngc1316_demo
:link-type: doc

Multi-band `isoster 1.7.0` modeling & 2-D residuals, residual-map GC extraction vs. HST ACSFCS /
VizieR (`12.4 mas` tie, `+22%` recovery over L4), cutout bundles, and `Abell 3128` `G150` grism.
:::

:::{grid-item-card} Test 1: NGC 1316 L2 vs. L3 SBF & `isoster` sweep
:link: ngc1316_sbf_test1
:link-type: doc

7-config single-band `isoster 1.7.0` optimization (`-37.8%` ripple RMS), planted-SBF validation
(`0.005 mag`), and L2 auto/cross-power (`27.52–27.56 AB`) vs. L3 Drizzle SBF failure modes.
:::

:::{grid-item-card} Test 2: Wide-field (`16'`) LSB sky-anchoring & Euclid DR1
:link: ngc1316_lsb_test2
:link-type: doc

`4 × 4` Roman `F158` skycell mosaic (`24` seams), 6 raw L2 SCAs to `24.7'` (`SkyMatch` preserves
halo; `~25.7 AB` commissioning L-flat floor), and matched Euclid DR1 `H_E`/`I_E` comparison.
:::

:::{grid-item-card} NGC 300 (Resolved CMD & Pixel-CMD)
:link: ngc300_demo
:link-type: doc

Resolved stellar disk zoom (`48 pc` scale bar), `15,247`-star resolved CMD, and PSF-matched
disk-vs.-halo pixel-CMD color shift (`+0.96 mag`).
:::

:::{grid-item-card} Test 3: `CrowdPhot.jl` vs. DOLPHOT 2.1 on NGC 300
:link: ngc300_crowdphot_vs_dolphot_test3
:link-type: doc

Head-to-head 6-exposure, 3-band benchmark (`1.24M` stars, `21.8×` GPU speedup, `0.056 mag`
agreement under `Force1=1`, `Force1=0` `objtype=4` pitfall, and empirical PSF refinement).
:::
::::

## Key Live Discoveries Updating Stage 1 Documentation

1. **L3 Prompt Skycells are drizzled at `0.055"/px` (`pixel_scale_ratio = 0.5036`)**: Although
   RDox `Mosaic Pipeline` Table 3 lists `pixel_scale_ratio = 1.0` (`0.11"/px`) as the software
   default, live `romancal 1.2.0` prompt Skycells (`5000 × 5000` px) are sampled at
   **`0.05498–0.05500 arcsec/px`**, spanning **`4.58' × 4.58'`** per skycell. Always read
   `dm.meta.wcsinfo.pixel_scale * 3600.0` dynamically!
2. **Direct public AWS S3 bypasses MAST timeouts cleanly**: Public bucket paths follow the
   deterministic pattern `s3://stpubdata/roman/public/{pid}/{L2|L3|L4}/{filename}`, sustaining
   `12–29 MB/s` (`6.05 GB` in `5m 18s`). Local `ASDFCutout(..., lite=False)` runs in `0.33 s` on
   L2 (`215 MB`), whereas remote HTTPS `lite=False` cutouts on `507 MB` L3 files stall off-cloud.
3. **Exact `romancal 1.2.0` live array & Parquet schemas**:
   - L2 `_cal.asdf` (`ImageModel`, CRDS `roman_0104.pmap`) contains `data` (`float32`), `dq` and
     `dq2` (`uint32`), and `float16` `err`, `var_poisson`, `chisq`, `dumo` (`var_rnoise` and
     `var_flat` are omitted as separate L2 arrays).
   - L3 `_coadd.asdf` (`MosaicModel`) contains `float32` `data`, `err`, `weight`, `var_poisson`,
     `var_rnoise` (`var_sky` is omitted) and `uint32` `context` (`2` planes for 44 input frames).
   - Single-band Prompt L4 `_cat.parquet` files contain `80` un-suffixed columns (`kron_abmag`,
     `psf_flux`, `fwhm`, `is_extended`, `image_flags`, `dust_ebv`) plus `120+` rich
     `roman.meta.*` metadata keys when read directly with `pyarrow`.

```{toctree}
:hidden:

systematics_qa
ngc1316_demo
ngc1316_sbf_test1
ngc1316_lsb_test2
ngc300_demo
ngc300_crowdphot_vs_dolphot_test3
```
