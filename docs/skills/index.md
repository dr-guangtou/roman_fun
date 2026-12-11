# Stage 3 reusable agent skills

Stage 3 packages every verified Stage 1–2 and Tests 1–3 Roman WFI workflow into **three modular,
fully self-contained, public-ready agent skills** under `skills/`. Each skill follows a portable
`SKILL.md` + `references/` + standalone `scripts/` / `templates/` structure with **zero hardcoded
local paths** (configured via `$ROMAN_DATA_DIR`, `$STPSF_PATH`, and `$DOLPHOT_HOME`).

## Skill Suite Overview

| Skill (`skills/<name>/`) | Primary scope | Bundled CLI scripts & templates |
| --- | --- | --- |
| **`roman-wfi-archive`** | Coverage/footprint screening (offline L1 + live `MastMissions` `COM`), deterministic anonymous AWS S3 retrieval (`s3://stpubdata/roman/public/`), `romancal 1.2.0` live L2/L3/L4 schemas, `ASDFCutout(lite=False)` cutout + PSF + catalog bundles, and live commissioning caveats | `check_coverage.py`, `fetch_roman_s3.py`, `make_cutout_bundle.py` |
| **`roman-wfi-galaxies-sbf`** | Zero-resampling `4800`-px multi-skycell stitching (`gwcs.bounding_box = None`), wide-field `SkyMatch` vs. raw L2 sky anchoring (`~25.5 AB` commissioning L-flat floor), `isoster 1.7.0` single-band (`h = 3..8`) and 3-band NIR joint + forced optical recipes, residual GC extraction with pre-Gaia offset solving, unresampled L2 auto/cross-power SBF + pixel-CMD noise rules, and Euclid DR1 cross-checks | `stitch_skycells.py`, `measure_l2_sbf.py`, `isoster_config_templates.py` |
| **`roman-wfi-crowded-photometry`** | Crowded-field PSF photometry via **`CrowdPhot.jl` (`CrowdPhotCLI` GPU/CPU)** with empirical 9-node ePSF refinement and Gaia DR3 registration (`21.8×` faster/Mpx on Apple Silicon Metal GPU), plus **DOLPHOT 2.1 Roman** with patched `mid_time` ASDF converter, mandatory `Force1 = 1` commissioning setting, and quality-cut mapping | `roman_asdf_to_dolphot_fits.py`, `crowdphot_config.toml`, `dolphot_roman_crowded.param` |

## Installing Globally for Cross-Repo Agent Use

Symlink all three skill directories into `~/.agents/skills/` from the repository root:

```bash
for s in roman-wfi-archive roman-wfi-galaxies-sbf roman-wfi-crowded-photometry; do
  ln -sfn "$(pwd)/skills/$s" "$HOME/.agents/skills/$s"
done
```

## Live Smoke-Test Verification (`2026-12-11`)

Every bundled script and template was validated live against cached NGC 1316 and NGC 300 Roman WFI
commissioning files before commit (`R033`):

1. **Zero private paths audit**: `grep -rn "/Users/shuang" skills/` returned zero matches.
2. **`roman-wfi-archive`**:
   - `check_coverage.py --offline-only`: matched `19` NGC 1316 L1 cells (`Euclid DR1` overlap, PID `1060`).
   - `fetch_roman_s3.py --dry-run`: confirmed `s3://stpubdata/roman/public/1060/L3/..._f158_coadd.asdf` (`507.3 MB`).
   - `make_cutout_bundle.py`: built a live `200 × 200` NGC 1316 L2 `WFI02` cutout + `31`-star empirical PSF (`183.27 mas`) in `2.61 s` (using `asdf.open` on `ASDFCutout` output).
3. **`roman-wfi-galaxies-sbf`**:
   - `stitch_skycells.py`: stitched two adjacent `052m38` `F158` L3 skycells (`0.549818"/px`, seam `0.00026 MJy/sr`).
   - `measure_l2_sbf.py --validate-planted`: recovered `m_bar_true = 27.50 AB` to **`27.4997 AB` (`-0.0003 mag`)** auto-power and **`27.4996 AB` (`-0.0004 mag`)** cross-power.
   - `isoster_config_templates.py`: instantiated and Pydantic-validated all three `IsosterConfig` / `IsosterConfigMB` templates (`lsb_auto_lock_integrator="mean"`).
4. **`roman-wfi-crowded-photometry`**:
   - `roman_asdf_to_dolphot_fits.py`: converted live NGC 300 `WFI01` `F158` L2 `_cal.asdf` (computing `MID_TIME` from `start_time`/`end_time`) cleanly into a `255 MB` multi-extension DOLPHOT input FITS.
