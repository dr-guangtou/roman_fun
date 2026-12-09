# Archive & data access

How do we discover what Roman has observed, check whether a coordinate `(RA, Dec)` is covered,
cross-match with Roman catalogs, and retrieve science-ready cutout bundles despite heavy early
commissioning traffic?

:::{note}
**Epistemic & verification tag**: Interfaces, APIs, and known access issues below are verified
verbatim from the **MAST Roman Archive Manual**, RDox (`Roman Data Access FAQ`, `Known Issues in
Accessing Roman Data`, `Cloud Access`), and official STScI `roman_notebooks`, **and verified live
in Stage 2 (`2026-12-09`)** via `astroquery 0.4.12`, `s3fs`, `pyarrow`, `roman-datamodels 1.2.0`,
and `astrocut 1.5.1` on `26` real commissioning files (`6.05 GB`; see {doc}`../demos/index`).
:::

```{figure} ../../figures/flowcharts/roman_archive_access_workflow.png
:name: fig_roman_archive_access_workflow
:alt: Flowchart of the resilient Roman WFI archive discovery and science cutout workflow from target coordinates through footprint lookup, MastMissions and AWS S3 access, to a complete ASDF cutout, PSF, and catalog bundle.

Timeout-resilient workflow from target `(RA, Dec)` to coverage verification, AWS S3 cloud URI
resolution, and a complete science-ready cutout bundle (image, variance, DQ mask, weight/context,
PSF, and Parquet catalog). TikZ source: `scripts/flowcharts/roman_archive_access_workflow.tex`.
```

---

## 1. Public Availability & Critical Commissioning Search Rule

- **Public commissioning release date**: Roman WFI commissioning data became public in MAST on
  **December 8, 2026** (following First Images on December 7, 2026). All newly collected data
  become public upon processing; formal Science Operations start **January 1, 2027**.
- **Mandatory search flag for commissioning data**: **By default, commissioning programs are
  excluded from MAST search results!** To find commissioning observations, you MUST either:
  1. Specify explicit **Program IDs** (see `records/commissioning_datasets.csv` for Datasets A–R),
     **or**
  2. Set **Program Category** to include **Commissioning** in WFI Search — or pass
     `program_category="COM"` in `astroquery.mast`.

---

## 2. Recommended MAST Interfaces & AWS S3 Cloud Access

STScI hosts Roman WFI data in **Amazon Web Services (AWS) S3** (`s3://stpubdata/roman/`) and
provides four access layers (MAST Archive Manual `Web Search Forms` & `APIs`):

| Access path | Recommended for | Key requirement / limit |
| --- | --- | --- |
| **`astroquery.mast.MastMissions`** (`mission='roman_wfi'`) | **Primary programmatic API** for L1–L4 WFI discovery, S3 URI lookup, and streaming | Requires **`astroquery >= 0.4.12`** (or `mast-beta-release`); faster and richer WFI metadata than multi-mission `Observations` |
| **AWS S3 direct access** (`s3://stpubdata/roman/`) + **Roman Research Nexus (RRN)** | **Primary fallback under MAST HTTP timeouts** and any large-volume analysis | Stream ASDF / Parquet directly into memory without local download; ideal for `ASDFCutout` and `pyarrow` |
| **Roman WFI Search** (`mast.stsci.edu/search/ui/#/roman_wfi`) | Interactive browser exploration & generating API snippets ("Show API Query") | Browser download cap: **1 TB**; dataset categories: `Detector`, `Skycell`, `Microlensing`, `Spectra` |
| **MAST VO-TAP / `Catalogs`** (`mast.stsci.edu/vo-tap/api/v0.1/mast_catalogs/`) | Cross-matching against MAST catalog databases (L4/L5 database tables as ingested, plus Gaia/PS1) | Standard ADQL via `pyvo` or `astroquery.mast.Catalogs`; individual L4 `_cat.parquet` files come via `MastMissions` |
| **Multi-mission MAST Portal & `Observations`** | Cross-mission searches or future L5 PIT CCSPs only | Slower and exposes fewer Roman-specific metadata fields — **avoid for routine WFI queries** |

### Lightweight Read-Only Endpoint Probe (`2026-12-09`)

Tested with `12 s` HTTP timeout and zero large file downloads (`2026-12-09`):

| Endpoint | HTTP status | Latency (s) | Observation |
| --- | --- | --- | --- |
| `https://stpubdata.s3.amazonaws.com/?list-type=2&prefix=roman/&max-keys=5` | `200` | `1.74` | Public AWS S3 bucket `stpubdata` prefix `roman/` is live and fast |
| `https://mast.stsci.edu/vo-tap/api/v0.1/mast_catalogs/capabilities` | `200` | `1.43` | MAST VO-TAP catalog service responding cleanly |
| `https://mast.stsci.edu/search/ui/#/roman_wfi` | `200` | `1.44` | Roman WFI Search web UI reachable |

### Known MAST Data Access Issues (`2026-12-08`)

From RDox `Known Issues in Accessing Roman Data`:

1. **Misleading PNG preview images**: MAST PNG previews stretch low-level background noise and
   make healthy background-dominated frames appear defective — **never judge data quality from
   MAST previews**.
2. **`image_median` metadata unit bug**: Metadata description says `MJy/sr`, but values are
   currently populated from L2 images in **`DN/s`**.
3. **Truncated Parquet metadata via `astroquery`**: `missions.get_product()` omits parent L2/L3
   provenance metadata from `_cat.parquet` files — **workaround**: stream the Parquet file
   directly from its MAST S3 URI using `pyarrow`.

---

## 3. Practical Recipes (*Verified Live in Stage 2, `2026-12-09`*)

:::{tip}
**Stage 2 live archive lessons (`scripts/check_roman_coverage.py`, `scripts/fetch_stage2_targets.py`,
`scripts/make_roman_cutout_bundle.py`)**:

- **Deterministic public AWS S3 URI**: Every public commissioning product lives at
  `s3://stpubdata/roman/public/{pid}/{L2|L3|L4}/{filename}` (anonymous `s3fs`), sustaining
  **`12–29 MB/s`** (`6.05 GB` downloaded and SHA-256 verified in `5m 18s`) with zero MAST HTTP
  timeouts.
- **`get_cloud_uri_map` flag constraint**: Pass `full_url=False, include_bucket=True` for `s3://`
  URIs, or `full_url=True, include_bucket=False` for HTTPS URLs (setting both `True` raises
  `InvalidQueryError` in `astroquery 0.4.12`).
- **Local vs. off-cloud `ASDFCutout(..., lite=False)`**: Off-cloud remote HTTPS `lite=False`
  cutouts on `507 MB` L3 `_coadd.asdf` files stall (>60 s); download once via `s3fs` and run
  `ASDFCutout(local_path, coords, cutout_size=..., lite=False)` locally (`0.33 s` on L2, `~1 s` on
  L3; complete science bundle + empirical PSF + STPSF + Parquet match in `17.1 s`).
- **Single-band Prompt L4 Parquet schema**: Live commissioning `_cat.parquet` files use un-suffixed
  column names (`kron_abmag`, `psf_flux`, `is_extended`, `image_flags`) rather than `_<band>_`
  suffixes.
:::

### A. Check Whether `(RA, Dec)` Is Covered & Inspect Depth / Footprint

1. **Instant offline/visual commissioning check (zero MAST timeout risk)**:
   - Open Chun-Hao To's interactive L1 footprint map
     (`https://chunhaoto.com/Roman_commissioning/roman_comm_footprint_L1.html`), which indexes
     every L1 WFI exposure (`103,278` 3-arcmin cells, `258.195 deg²` as of `2026-12-09`) with
     exposure count, total exposure time, optical element, program ID, and Rubin DP2 / Euclid DR1 /
     DESI DR1 overlays.
2. **Programmatic MAST cone search (`astroquery >= 0.4.12`)**:

```python
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.mast import MastMissions

missions = MastMissions(mission="roman_wfi")
coord = SkyCoord(ra=50.6738 * u.deg, dec=-37.2082 * u.deg, frame="icrs")  # e.g., NGC 1316

# Include program_category="COM" to return commissioning datasets!
results = missions.query_region(
    coord,
    radius=5.0 * u.arcmin,
    program_category="COM",
)
```

:::{tip}
**Handling heavy MAST traffic and timeouts**: Wrap every `MastMissions` call in bounded retries
with exponential backoff (`timeout=30–60 s`), filter to narrow sky regions or explicit Program IDs
first, cache query result tables locally under `$ROMAN_DATA_DIR/`, and resolve S3 URIs
via `get_cloud_uri_map` so bulk pixel/catalog access runs directly against `s3://stpubdata/roman/`
rather than MAST HTTP downloads.
:::

### B. Basic Cross-Matching with Roman Photometric Catalogs

Two complementary paths exist depending on whether you need single-field L4 files or database
tables:

1. **Per-exposure / per-skycell L4 `_cat.parquet` files** (available immediately for commissioning
   imaging): retrieve the S3 URI via `MastMissions`, stream with `pyarrow.parquet` (preserving full
   parent metadata), and cross-match in Python (`astropy.coordinates.match_coordinates_sky`) using
   `ra`, `dec`, `kron_<band>_abmag`, `psf_<band>_flux`, `is_extended_<band>`, and `image_flags == 0`.
2. **MAST VO-TAP ADQL cone / cross-match queries** (for MAST catalog databases and cross-mission
   Gaia/PS1 anchors; `postgresql` highlighting used for brace placeholders):

```postgresql
SELECT objid, ramean, decmean, gmeanpsfmag, imeanpsfmag
FROM mean_object
WHERE CONTAINS(
    POINT('ICRS', ramean, decmean),
    CIRCLE('ICRS', {target_ra_deg}, {target_dec_deg}, {radius_deg})
) = 1
```

### C. Generating a Science-Ready Cutout / Postage-Stamp Bundle

Yes — **server/cloud-backed cutouts of Roman ASDF images are supported via
`astrocut.ASDFCutout`**, which accepts direct AWS S3 URIs returned by `MastMissions`:

```python
from astrocut import ASDFCutout
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.mast import MastMissions

missions = MastMissions(mission="roman_wfi")
dataset = missions.query_criteria(fileSetName="r0100601001001003001_0001_wfi02_f106")
products = missions.get_unique_product_list(dataset)
cal_prods = missions.filter_products(products, file_suffix="_cal")
s3_uri = list(missions.get_cloud_uri_map(cal_prods, full_url=True, include_bucket=False).values())[
    0
]

coords = [SkyCoord(ra=79.98 * u.deg, dec=-69.39 * u.deg, frame="icrs")]

# CRITICAL: lite=False ("full" mode) cuts out data + err + dq + var_* (or weight/context on L3)
# and preserves full ASDF metadata (~2x memory/time vs lite=True).
cut = ASDFCutout(s3_uri, coords, cutout_size=250, lite=False)
asdf_stamp = cut.asdf_cutouts["cutout"][0]  # Native ASDF with gwcs + err/dq/var_*
fits_stamp = cut.fits_cutouts["cutout"][0]  # Optional FITS HDUList export
```

To assemble a **complete science-ready postage-stamp bundle** for LSB, compact-source, CMD, or
SBF analysis, combine four matched components:

| Bundle component | Where it comes from | Notes & caveats |
| --- | --- | --- |
| **Science image + `gwcs`** | `ASDFCutout(..., lite=False)` on L2 `_cal.asdf` (`DN/s`) or L3 `_coadd.asdf` (`MJy/sr`) | Keep pixel budget $N_{\mathrm{rows}} \times N_{\mathrm{px}}^2 \le 10^8$; pass all coordinates in one call so each ASDF is opened once (`~4–5 s`/file) |
| **Error / variance + DQ mask + weight / exposure depth** | Included automatically in `lite=False` mode (`err`, `dq`, `var_poisson`, `var_rnoise`, `var_flat`/`var_sky`, `dumo`, `weight`, `context`) | Cast L2 `float16` arrays to `float32`; count set bits in L3 `context` for exact per-pixel exposure count |
| **PSF model** | **Empirical ePSF** from isolated stars in the same SCA/skycell (preferred for commissioning), plus **`stpsf` v2.3.1** theoretical baseline | Remember `stpsf` omits IPC/BFE/distortion and uses HST OPD; commissioning CRDS ePSFs omit jitter |
| **Photometric catalog & segmentation** | Matching L4 `_cat.parquet` (streamed from S3 via `pyarrow`) + `_segm.asdf` cutout | Filter `image_flags == 0`; beware commissioning `psf_*` columns while CRDS ePSF lacks jitter |

## Sources

- MAST Roman Archive Manual: `Roman Archive Manual`, `Data Access`, `Web Search Forms`, `APIs`, `Roman Research Nexus`, `WFI Science Data Products in MAST`, `File Formats: ASDF and Parquet` (retrieved `2026-12-09`)
- RDox: `Roman Data Access FAQ`, `Known Issues in Accessing Roman Data` (published `2026-12-08`), `Cloud Access` (retrieved `2026-12-09`)
- STScI `spacetelescope/roman_notebooks` (`data_discovery_and_access.ipynb`, `catalog_database_access.ipynb`, `roman_cutouts.ipynb`, `working_with_asdf.ipynb`, retrieved `2026-12-09`)
