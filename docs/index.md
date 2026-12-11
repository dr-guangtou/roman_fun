# Roman WFI knowledge base

How do we navigate, understand, and rigorously analyze imaging and slitless grism data from the
**Nancy Grace Roman Space Telescope (Roman) Wide Field Instrument (WFI)**? This knowledge base
synthesizes live STScI Roman User Documentation (RDox), the MAST Roman Archive Manual, Chun-Hao
To's commissioning tools, and active public repositories — with every quantitative claim traced
to its archived source (`2026-12-09`) and explicitly separated into *Nominal Phase-E* vs.
*Current Commissioning Reality*.

Roman launched on **August 30, 2026**, released its first public commissioning WFI datasets in
MAST on **December 8, 2026** (covering **`258.195 deg²`** of Level-1 sky area across `50`
programs, including `30.60 deg²` overlapping Rubin DP2 and `22.51 deg²` overlapping Euclid DR1),
and is scheduled to begin nominal science operations on **January 1, 2027**
({doc}`surveys/index`).

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} Start here
:link: start_here
:link-type: doc

Purpose, science emphasis (LSB, compact sources, CMD, SBF/pixel-CMD), and epistemic tagging.
:::

:::{grid-item-card} WFI instrument
:link: instrument/index
:link-type: doc

2.4 m optics, 18 H4RG-10 SCAs, 0.11"/px filters (`F062`–`F213`, `F146`), `G150` grism, and MA tables.
:::

:::{grid-item-card} Surveys & commissioning
:link: surveys/index
:link-type: doc

HLWAS/HLTDS/GBTDS/GPS plans vs. live 2026 commissioning footprint, Datasets A–R, and 5 caveats.
:::

:::{grid-item-card} Data & reduction
:link: reduction/index
:link-type: doc

Native ASDF & Parquet schemas (L1–L4), `romancal` v1.2.0 pipelines, Skycells, and Flowchart 1.
:::

:::{grid-item-card} Systematics & caveats
:link: systematics/index
:link-type: doc

9 live Dec 2026 known issues, persistence, IPC, BFE, CRNL, ice drift, STPSF caveats, and grism limits.
:::

:::{grid-item-card} Archive & access
:link: archive/index
:link-type: doc

`MastMissions`, `program_category="COM"`, AWS S3 `stpubdata`, `ASDFCutout`, and Flowchart 3.
:::

:::{grid-item-card} Science workflows
:link: science/index
:link-type: doc

Playbooks and Flowchart 2 for LSB/2D modeling, GCs/UCDs, resolved CMDs, and SBF / pixel-CMDs.
:::

:::{grid-item-card} Stage 2 hands-on demos
:link: demos/index
:link-type: doc

Live `romancal 1.2.0` QA (`0.055"/px` L3, Nov 5 PSF, $P_1(k)$), NGC 1316 LSB/GC + Abell 3128 G150 grism, and NGC 300 CMD/pixel-CMD.
:::

:::{grid-item-card} Stage 3 reusable skills
:link: skills/index
:link-type: doc

Three self-contained public Roman WFI agent skills (`roman-wfi-archive`, `roman-wfi-galaxies-sbf`, `roman-wfi-crowded-photometry`).
:::

:::{grid-item-card} Euclid comparison
:link: comparison/index
:link-type: doc

Quantitative Roman WFI vs. Euclid DR1-Foundation (VIS/NISP) and Rubin/HSC/HST/JWST synergy.
:::

:::{grid-item-card} References & tools
:link: references/index
:link-type: doc

140 archived docs, local SQLite FTS5 search, Chun-Hao To tools, and active GitHub ecosystem.
:::

:::{grid-item-card} Glossary
:link: glossary
:link-type: doc

Roman WFI, ASDF, `romancal`, commissioning, and MAST acronyms and definitions.
:::
::::

## Seven facts to check before any Roman commissioning analysis

1. **Commissioning data are hidden by default in MAST**: Always pass `program_category="COM"` (or
   explicit Program IDs from Datasets A–R) in `MastMissions(mission='roman_wfi')` (`astroquery >=
   0.4.12`), and use AWS S3 (`s3://stpubdata/roman/public/{pid}/{L2|L3|L4}/`) to bypass HTTP
   timeouts ({doc}`archive/index`).
2. **Cast Level-2 `float16` arrays before math**: In `_cal.asdf` (`DN/s`), `err`, `var_poisson`,
   `chisq`, and `dumo` are `float16` (and live `romancal 1.2.0` L2 files include `dq2` while
   omitting separate `var_rnoise`/`var_flat` arrays). For pre-December exposures affected by 0.1 Hz
   heater jitter, check `data + dumo` ({doc}`reduction/index`, {doc}`demos/systematics_qa`).
3. **Live L3 Prompt Skycells are drizzled at `0.055"/px` (`4.58' × 4.58'`)**: Despite RDox's
   nominal `pixel_scale_ratio = 1.0` default (`0.11"/px`), live `romancal 1.2.0` L3 skycells are
   sampled at **`0.05498–0.05500"/px`** (`pixel_scale_ratio = 0.5036`), spanning half the width of
   a `0.11"/px` tile and inflating box-binned correlated sky noise by **`4.7–7.5×`**
   ({doc}`demos/systematics_qa`). Always read `dm.meta.wcsinfo.pixel_scale * 3600.0` dynamically!
4. **Every imaging band is Nyquist-undersampled (`0.53–1.54` px/FWHM)**: Use unresampled L2
   `_cal.asdf` exposures or **IMCOM** (`pyimcom`) — not default L3 Drizzle (`pixfrac=1.0`) — for
   compact radii, crowded CMDs, and SBF / pixel-CMDs ({doc}`instrument/index`, {doc}`science/index`).
5. **Watch the commissioning ice, Nov 5 AMS bump, coarse L-flat, and jitterless CRDS ePSFs**:
   Detector water ice shifted `F062`/`F087` throughput up to `10–15%` before the Nov 20 dryout;
   Nov 5 `NGC 300` exposures show `+23%` wider `F062` PSFs from the AMS `+5 K` test; L-flats are
   single-zone per SCA; and CRDS ePSFs omit jitter ({doc}`systematics/index`,
   {doc}`demos/systematics_qa`).
6. **Download locally via S3 before `ASDFCutout(..., lite=False)`**: Default `lite=True` drops
   `err`, `dq`, `var_*`, `weight`, and `context`; running `lite=False` locally on S3-cached files
   finishes in `~0.3–1 s` vs. stalling off-cloud over HTTPS; stream `_cat.parquet` with `pyarrow`
   to keep `120+` `roman.meta.*` keys ({doc}`archive/index`).
7. **Grism/prism L3/L4 products are not yet in MAST (`2026-12-09`)**: Verified live on Abell 3128
   (`148` L1/L2 `GRISM` datasets, `flat_field=SKIPPED`, `2.6–2.9×` higher slitless sky background
   than direct `F158`); L4 GDPS extractions require direct imaging in $\ge 2$ bands
   ({doc}`reduction/index`, {doc}`demos/ngc1316_demo`).

```{toctree}
:hidden:
:caption: Guide

start_here
instrument/index
surveys/index
reduction/index
systematics/index
archive/index
science/index
demos/index
skills/index
comparison/index
```

```{toctree}
:hidden:
:caption: Reference

references/index
glossary
```

```{toctree}
:hidden:
:caption: Project

SPEC
todo
lessons
integrity_checklist
evidence/index
```
