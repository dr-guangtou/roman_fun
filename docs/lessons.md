# Lessons Learned

This log records repository mistakes, archive pitfalls, tooling quirks, and architectural
decisions together with their rationale. Review this file at the start of every session.

## 2026-12-09 — Stage 0 Initialization & Inherited Guardrails

- **Separate nominal Phase-E specs from commissioning reality**: During early Roman commissioning
  and initial science releases, RDox documents often describe nominal Phase-E performance and
  survey architectures alongside evolving commissioning calibrations. Every numerical specification,
  footprint summary, and calibration status must carry an explicit tag (*Nominal Phase-E* vs.
  *Commissioning state as of YYYY-MM-DD*) and source URL/PDF page.
- **Expect heavy MAST traffic and timeouts**: Early Roman archive traffic frequently causes
  `astroquery.mast` and HTTP requests to time out or return transient errors. All Stage 1–2 fetch
  and query utilities must use explicit timeouts, bounded retries with exponential backoff, polite
  request pacing, and local caching under `/Users/shuang/data/roman/`.
- **Keep Dropbox and Git free of large data and virtual environments**: Roman ASDF files and
  complete RDox PDF archives are large. Store all downloaded PDFs, mirrored docs, SQLite search
  indexes, and ASDF/FITS products under `/Users/shuang/data/roman/`, enforce a 100 MB pre-commit
  hook, and apply `xattr -w com.dropbox.ignored 1 .venv` whenever `.venv` is recreated.
- **Guard MyST math rendering explicitly**: Missing blank lines around `$$ ... $$` blocks inside
  lists or callouts, or raw `|` pipes inside Markdown table math, silently break MyST `dollarmath`
  with zero Sphinx warnings. Always run `scripts/audit_docs_html.py _build/html` alongside the
  `-E -W --keep-going` Sphinx build gate.
- **Avoid shell `cp`/`rm` aliases**: Local shells may alias `cp` or `rm` to interactive or trash
  wrappers; use `/bin/cp` in scripts and setup commands.

## 2026-12-09 — Stage 1 Documentation & Commissioning Research Lessons

- **Live RDox HTML beats archived Box PDFs during commissioning**: The latest downloadable SOC
  RDox PDF (`2026F`) is dated `2026-08-24` (pre-launch), whereas live HTML pages on
  `roman-docs.stsci.edu` include critical `2026-12-08` Commissioning Datasets, Commissioning Data
  Considerations, and Known Issues pages. Mirroring live RDox HTML into
  `/Users/shuang/data/roman/sources/rdox_html/` and indexing it in SQLite FTS5 captures current
  reality cleanly.
- **Chun-Hao To's `roman_comm_footprint_L1.html` embeds the full machine-readable L1 sky grid**:
  Parsing its embedded `META`, `COMBOS`, `TBINS`, `PROG_TITLES`, `CELLS`, and `SURVEYS` arrays
  directly yields exact commissioning sky areas (`258.195 deg²`), per-filter exposure depths, and
  Rubin DP2 / Euclid DR1 / DESI DR1 overlap areas without hammering MAST.
- **Never trust default MAST queries for commissioning data**: MAST omits commissioning programs
  unless `program_category="COM"` or explicit Program IDs are supplied. Always use
  `MastMissions(mission='roman_wfi')` (`astroquery >= 0.4.12`) and resolve AWS S3 URIs
  (`s3://stpubdata/roman/`) for resilient streaming and `ASDFCutout(..., lite=False)`.
- **Always visually inspect compiled TikZ PNGs and use relative `positioning` anchors**: Hardcoded
  `y`-coordinates in the first draft of `wfi_data_reduction_pipeline.tex` caused subtle bus/box
  overlaps caught immediately on PNG inspection; switching to relative `below=... of ...` anchors
  eliminated overlaps across all three flowcharts.

## 2026-12-09 — Stage 2 Live Archive, ASDF & Commissioning QA Lessons

- **Never assume RDox's `0.11"/px` L3 pixel scale — read `meta.wcsinfo.pixel_scale` dynamically**:
  Live `romancal 1.2.0` prompt L3 skycells (`5000 × 5000`) are drizzled at **`0.05498–0.05500"/px`**
  (`pixel_scale_ratio = 0.5036`, spanning `4.58' × 4.58'`), not `0.11"/px` as listed in RDox
  `Mosaic Pipeline` Table 3. Hardcoding `0.11"/px` initially produced `2×`-inflated L3 PSF FWHMs
  (`330–404 mas`), rejected NIR L3 stars, doubled angular scale bars, and misaligned L2 vs. L3
  Fourier $k$ axes — caught immediately via Integrity Mode 5 sanity checks and fixed across all four
  Stage 2 analysis scripts.
- **Public AWS S3 path is deterministic and beats MAST HTTP & off-cloud remote `ASDFCutout`**:
  Public commissioning data live at `s3://stpubdata/roman/public/{pid}/{L2|L3|L4}/{filename}`
  (anonymous `s3fs`, `12–29 MB/s`). Running `ASDFCutout(https_url, ..., lite=False)` off-cloud on a
  `507 MB` L3 file stalled >60 s, whereas downloading once via `s3fs` and running `ASDFCutout`
  locally completed in `0.33 s` (L2) to `~1 s` (L3). Also note `MastMissions.get_cloud_uri_map`
  raises `InvalidQueryError` if both `full_url=True` and `include_bucket=True` are passed.
- **Inspect live ASDF & Parquet schemas before coding column/array names**: Live `romancal 1.2.0`
  L2 `_cal.asdf` adds `dq2` and omits separate `var_rnoise`/`var_flat`; L3 `_coadd.asdf` omits
  `var_sky`; and single-band Prompt L4 `_cat.parquet` uses un-suffixed columns (`kron_abmag`,
  `psf_flux`, `image_flags`) rather than multi-band `_<band>_` Data Release column names.
- **Watch `photutils 3.1.1` API changes and visual QA of every plot**: `DAOStarFinder` in
  `photutils 3.1.1` renamed `xcentroid`/`ycentroid` to `x_centroid`/`y_centroid`. Visually
  inspecting every generated PNG caught white scale-bar contrast on `grayC_r`, horizontal vs.
  vertical `G150` dispersion-axis slicing, an unpopulated `NGC 300` corner patch (`halo=0`), and a
  clipped L3 covariance y-axis (`ylim=3.6` vs. actual `7.49×`).
- **Adjacent Roman skycells stitch with `0.00000`-pixel precision (`4800`-px stride) once `gwcs.bounding_box = None`**:
  Within the same projection region (`052m38`), neighboring `5000 × 5000` L3 skycells overlap by
  exactly `200` pixels (`4800.00000`-px integer stride, `0.0000 mas` inter-band WCS difference),
  allowing seamless multi-band mosaics with zero resampling. Clear `ref_wcs.bounding_box = None`
  before mapping sky coordinates across stitched skycells so `gwcs` does not return `NaN` outside
  the reference tile.
- **Dusty optical bands pull joint multi-band isophote fits — fit dust-free NIR jointly and force optical**:
  On NGC 1316 (`isoster 1.7.0`, `3600 × 3600`), simultaneous 4-band joint fitting (`2.79 s`) is
  `3.1×` faster than 4 single-band fits (`8.73 s`), but `F062`'s inner dust lanes slightly degrade
  inner NIR residuals (`F158` `2.01% → 2.82%`). Running a **3-band NIR joint fit (`F146+F158+F213`)**
  with `loose_validity=True` (handling saturated `F213` core pixels) + forced `F062` (`0.65 s`)
  recovers full `2.01%` inner NIR precision on a single shared dust-free stellar geometry.
- **Always check for bulk pre-Gaia astrometric offsets before cross-matching HST catalogs with Roman**:
  Pre-Gaia HST/ACS catalogs (e.g., ACSFCS `J/ApJS/221/13`) carry `~0.3"–1.3"` bulk WCS shifts
  relative to Gaia-aligned Roman WFI (`+0.221", +1.255"` on NGC 1316!). A naive `0.4"` match
  radius missed `99%` of ACSFCS GCs until we solved the 2-D offset peak, snapping `323` matches
  to **`12.4 mas`** median separation (`0.22` L3 pixels). Also note `vizier.cds.unistra.fr`
  timed out / returned 404 in `astroquery`, whereas `vizier.cfa.harvard.edu` responded cleanly.

## 2026-12-10 — Test 1: Single-Band `isoster` Smoothing & L2 vs. L3 SBF Lessons

- **Adding higher-order harmonics (`3..8`) in single-band `isoster 1.7.0` slashes shell ripples by `37.8%`**:
  On NGC 1316 unresampled L2 `WFI02` `F158` (`1800 × 1800`), stepping from baseline (`h = 3, 4`,
  `astep = 0.10`, linear) to `fine_mean_h3to8_cubic` (`h = 3..8`, `astep = 0.05`, cubic) cut
  `1.5"`-smoothed ripple RMS from `0.11800` to `0.07334 DN/s` in `1.02 s` fit + `2.30 s` model.
- **Self-validate SBF FFT pipelines with a planted-$\bar{m}$ unit test and `NaN`-safe inputs**:
  Passing `NaN`-filled `build_isoster_model(..., fill=np.nan)` directly into `np.maximum(model, 0.1)`
  propagated `NaN` into `fft2` (`Singular matrix` in the linear solver); wrapping with
  `np.nan_to_num` fixed it cleanly, and planting $\bar{m}_{\mathrm{true}} = 27.50$ AB on the exact
  NGC 1316 mask verified recovery to `+0.005 mag` (auto) and `+0.014 mag` (cross-power).
- **Never blindly apply `data + dumo` to SBF images**: On `NGC 1316` L2 `WFI02`, adding `dumo`
  re-injected cosmic-ray ramp-jump spikes, inflating SBF power by `3.3×` (`26.25 AB`, `+1.31 mag`
  bias).
- **L3 `0.055"/px` Drizzle breaks SBF via `E(k)`–`P_1(k)` collinearity**: Because the drizzled sky
  noise spectrum $P_1^{\mathrm{emp}}(k)$ closely mimics $E_{\mathrm{L3}}(k)$, fitting a free
  empirical $P_1$ on L3 steals `~70%` of real SBF power (`28.79 AB`, `-1.23 mag` error). Always
  run Roman SBF on **unresampled L2 `_cal.asdf`** (single-frame auto with empirical sky $P_1(k)$
  or rigid-dither Fourier cross-power `e^{-2pi i k·d}`), which converged cleanly at
  `27.52–27.56 AB`.

## 2026-12-10 — Test 2: Wide-Field LSB Sky-Anchoring & Euclid DR1 Cross-Check Lessons

- **Never mask Euclid DR1 MER tiles with `BGMOD > 0`**: Euclid DR1 MER `BGMOD` is a residual
  background model centered around zero (e.g., `-0.215` to `+0.198 ADU` across NGC 1316's three
  `NIR_H` tiles). Masking on `BGMOD > 0` silently threw away `72%` of `NIR_H` and `31%` of `VIS`,
  mimicking a false survey edge. Outside tile coverage, pixels are `NaN` (`isfinite(d_sub) &
  isfinite(d_mod) & (d_sub != 0.0)` gives `99.9%–100.0%` full coverage).
- **Do not estimate blank sky or `10" × 10"` LSB depth inside a giant galaxy's `7'–8.5'` halo**:
  NGC 1316's outer merger loops stay measurably above sky until $R \approx 10'\text{–}11'$
  (`~60 kpc`). Measuring sky/depth in a `430"–520"` annulus on the `4 × 4` mosaic biased Roman's
  sky high by `+0.019 MJy/sr` and depressed empirical depth to `23.37 AB`; anchoring on off-galaxy
  sky (`L3` SE corner `x62y59` `0.2170 MJy/sr` and `L2 WFI18` `0.2208–0.2223 MJy/sr`) recovered
  true blank-sky `10" × 10"` $3\sigma$ depths of **`25.66 AB` (L3 `5001 s`)** and **`25.29 AB` (L2
  `360 s`)**.
- **`romancal 1.2.0` `SkyMatch` preserves giant halos, while commissioning single-zone L-flats cap
  Roman LSB depth at `~25.3–25.7 AB`**: Prompt L3 matches raw un-SkyMatched multi-SCA L2 within
  `0.05 mag` (`-0.0006` to `-0.0058 MJy/sr`) all the way to $R = 7.1'$, dramatically outperforming
  Euclid DR1 `H_E` (`-1.44` to `-1.73 mag` upstream NISP halo loss at `7.1'`) and `VIS` (`-2.04 mag`
  MER `BGSUB` loss at `3.9'`, plus rectangular per-CCD seams when `BGMOD` is added back). However,
  because `14×` deeper Roman L3 (`5001 s`, naive `30.34 AB`) gains only `+0.37 mag` over a single
  `360 s` L2 frame (`25.29 AB`), commissioning single-zone L-flats currently set a `~0.003–0.004
  MJy/sr` systematic floor until multi-zone / `SUPERBACK` sky flats arrive in Science Operations.

## 2026-12-10 — Test 3: `CrowdPhot.jl` vs. DOLPHOT 2.1 on NGC 300 Lessons

- **DOLPHOT 2.1's `romanASDF_to_fits.py` fails on live `romancal 1.2.0` ASDF (`mid_time` missing)**:
  Live commissioning `_cal.asdf` files provide `start_time` and `end_time` rather than `mid_time`;
  a 3-line midpoint fallback fixes `romanASDF_to_fits.py` cleanly. Also note `photsec = 0 1 xmin
  ymin xmax ymax` (group `0`, not `1`) is required for single-HDU Primary FITS written by
  `romanmaskfits`.
- **Never run DOLPHOT 2.1 with `Force1 = 0` on broadened commissioning Roman PSFs**: Because real
  commissioning PSFs (especially during Nov 1–5 AMS thermal bump) are broader than DOLPHOT's
  Aug 2025 pre-launch STPSF library (`med(sharp) = -0.186` in `F062`, `-0.134` in `F158`),
  `Force1 = 0` misclassified `22.7%` of all NGC 300 stars (`92%` of bright `F062`, `49%` of bright
  `F158`) as `objtype = 4`, biasing magnitudes `0.65–0.90 mag` too bright. Switching to
  `Force1 = 1` rescues every star and tightens NIR agreement with `CrowdPhot.jl` to `0.056–0.060
  mag` MAD, though static STPSF libraries + failed crowded-field `F062` `ApCor` still leave a
  `-0.34 / -0.20 / -0.07 mag` wavelength-dependent deficit.
- **`CrowdPhot.jl` (`CrowdPhotCLI`) is production-ready on Apple Silicon Metal GPU and ideal for
  Roman commissioning**: Empirical 9-node PSF refinement cut `F062` held-out $\chi^2/\mathrm{dof}$
  from `10.4 → 4.30` while running `21.8×` faster per megapixel than single-threaded DOLPHOT 2.1
  (`1.24M` 3-band stars on the full `4088 × 4088` chip in `18m 43s`). Note column conventions differ
  between codes (`CrowdPhot` `sharpness` centers at `1.0` and `crowding` median is `~0.6–1.1`, vs.
  DOLPHOT `sharp` at `0.0` and `crowd` in magnitudes) — always inspect distributions before applying
  quality cuts.
- **Normalize diffuse galaxy backgrounds before comparing 2D PSF-subtraction residuals**: DOLPHOT's
  `.res.fits` preserves the unresolved diffuse disk gradient whereas `CrowdPhot`'s residual coadd
  removes its `20`-px `SExtractorBackground` mesh; subtracting a clipped smooth background from
  DOLPHOT's `.res.fits` prevents diffuse disk light or saturated pixels from biasing residual MAD.
