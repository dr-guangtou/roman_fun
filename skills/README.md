# Reusable Roman WFI Agent Skills

Portable, self-contained agent skills authored in Stage 3 from verified Stage 1–2 documentation,
live commissioning archive checks, and Tests 1–3 benchmarks (`romancal 1.2.0`, `roman_0104.pmap`).
Every skill contains a `SKILL.md` entry point, focused `references/`, and standalone CLI `scripts/`
or `templates/` with zero hardcoded local paths (configured via `$ROMAN_DATA_DIR`, `$STPSF_PATH`,
and `$DOLPHOT_HOME`).

| Skill | Focus | Key bundled tools & templates |
| --- | --- | --- |
| [`roman-wfi-archive`](roman-wfi-archive/SKILL.md) | Coverage checks, `MastMissions(mission="roman_wfi")` (`COM`), anonymous AWS S3 retrieval, live L2/L3/L4 schemas, cutout + PSF + catalog bundles, commissioning caveats | `check_coverage.py`, `fetch_roman_s3.py`, `make_cutout_bundle.py` |
| [`roman-wfi-galaxies-sbf`](roman-wfi-galaxies-sbf/SKILL.md) | Zero-resampling `4800`-px skycell stitching, LSB sky anchoring (`~25.5 AB` commissioning L-flat floor), `isoster 1.7.0` recipes, GC residual extraction, unresampled L2 SBF & pixel-CMDs, Euclid DR1 cross-checks | `stitch_skycells.py`, `measure_l2_sbf.py`, `isoster_config_templates.py` |
| [`roman-wfi-crowded-photometry`](roman-wfi-crowded-photometry/SKILL.md) | Crowded-field PSF photometry via `CrowdPhot.jl` (`CrowdPhotCLI` GPU/CPU with empirical PSF refinement) and DOLPHOT 2.1 Roman (`mid_time` patch, mandatory `Force1 = 1`) | `roman_asdf_to_dolphot_fits.py`, `crowdphot_config.toml`, `dolphot_roman_crowded.param` |

## Installing Globally for Agent Use

Symlink each skill directory into `~/.agents/skills/`:

```bash
for s in roman-wfi-archive roman-wfi-galaxies-sbf roman-wfi-crowded-photometry; do
  ln -sfn "$(pwd)/skills/$s" "$HOME/.agents/skills/$s"
done
```
