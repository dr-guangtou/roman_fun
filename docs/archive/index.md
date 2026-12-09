# Archive & data access

How do we navigate the Roman MAST archive, check whether a coordinate is covered, cross-match
catalogs, and download science-ready cutouts despite heavy commissioning traffic?

:::{note}
**Stage 0 placeholder** — Planned for **Stage 1, Phase 1E** (see {doc}`../todo`), including TikZ
Flowchart 3 (`roman_archive_access_workflow`) and a lightweight read-only endpoint probe.
Hands-on ASDF downloads and cutout demos will be executed and verified in **Stage 2**.
:::

## Planned Coverage

- Primary access paths: MAST Portal, `astroquery.mast`, TAP/VO services, **AWS S3 cloud direct
  access**, and STScI Roman Science Platform / notebooks.
- Resilience patterns for heavy commissioning traffic (timeouts, retries, S3 fallbacks).
- Checking coverage, footprint, and depth at a given `(RA, Dec)` using Chun-Hao To's footprint
  tools and MAST queries.
- Basic catalog cross-matching with Roman photometric/source catalogs.
- Science-ready cutout / postage-stamp bundles: image, variance/error, DQ mask, exposure/weight
  map, PSF model, and photometric catalog — comparing server-side cutouts vs. Level-2/Level-3
  sub-region extraction.
