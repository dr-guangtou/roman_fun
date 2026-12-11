# `CrowdPhot.jl` vs. DOLPHOT 2.1: NGC 300 Benchmark & Column Mapping

Measured on six NGC 300 `WFI01` L2 exposures (`0003` + `0004` across `F062`, `F158`, `F184`;
`294.1 s` each, `2026-11-05`) on Apple M1 Max (`2026-12-10`).

## 1. Performance & Yield Comparison (`1024 × 1024` Matched Crowded Disk Box)

| Metric | `romancal 1.2.0` L4 | DOLPHOT 2.1 (`Force1=0`) | DOLPHOT 2.1 (`Force1=1`, `512²`) | `CrowdPhot.jl` (joint) |
| --- | --- | --- | --- | --- |
| Hardware | STScI SOC prompt | M1 Max CPU (1t) | M1 Max CPU (1t) | M1 Max Metal GPU |
| Processed area | `1.05 Mpx` | `1.05 Mpx` | `0.26 Mpx` | `16.71 Mpx` (full chip) |
| Wall time | — | `1,538 s` (`25.6 min`) | `337 s` (`5.6 min`) | `1,123 s` (`18.7 min`) |
| Throughput | — | `0.041 Mpx/min` | `0.047 Mpx/min` | **`0.893 Mpx/min` (`21.8×`)** |
| Total sources (`1024²`) | `5,401` (`1,094` pt) | `75,164` | `18,641` (`512²`) | `108,216` (`1.24M` chip) |
| Quality `F062+F158` stars | `1,094` | `38,936` | `18,641` (`objtype=1`) | `49,497` (`96.1k` `SNR≥5`) |
| `25"` res. MAD `F158`/`F062` (`MJy/sr`) | — | — | `0.124` / `0.076` | **`0.042` / `0.034`** |

## 2. Quality-Metric Conventions (Do Not Mix Thresholds!)

| Concept | `CrowdPhot.jl` Parquet column | Typical clean stellar range | DOLPHOT 2.1 column (`.columns`) | Typical clean stellar range |
| --- | --- | --- | --- | --- |
| Position | `ra`, `dec` (Gaia DR3 ICRS) | `~16–21 mas` vs. DOLPHOT SIP | Cols `3, 4` (`X, Y`, 0.5-px FITS offset) | Match via `w_ref.pixel_to_world(X-0.5, Y-0.5)` |
| Magnitude (AB) | `mag_F062`, `mag_F158`, `mag_F184` | `31.4 - 2.5*log10(flux_nJy)` | Combined filter blocks (e.g. cols `17, 30, 43` 1-idx) | Set `ROMANvega = 0` |
| S/N | `significance_<band>` | `>= 5.0` | Combined `Signal-to-noise` (`21, 34, 47` 1-idx) | `>= 5.0` |
| Sharpness | `sharpness` (centered at **`1.0`**!) | `0.75–1.20` (`p50 = 0.984`) | Global `sharp` (col `7` 1-idx, centered at **`0.0`**) | `abs(sharp) < 0.35` |
| Extendedness | `spread_model` (centered at **`0.0`**) | `abs(spread_model) < 0.02` | `objtype` (col `11` 1-idx) | `<= 2` (set `Force1 = 1`!) |
| Crowding | `crowding_<band>` (`p50 ≈ 0.6–1.1` in disk) | `< 1.0` (dense disk) or `< 0.5` | `Crowding` (in mag, cols `24, 37, 50` 1-idx) | `< 0.5` |

## 3. Residual QA Apples-to-Apples Note

- `CrowdPhot.jl` `coadd_<band>.fits` HDU 2 (`residual`, `nJy/px`) has already subtracted its
  `20`-pixel (`2.2"`) `SExtractorBackground` mesh.
- DOLPHOT `.res.fits` (`DN` counts) preserves the smooth unresolved galaxy diffuse light gradient
  and writes bad pixels at large negative values (`< -1e4 DN`). Convert `(res / EXPTIME) * PHOTMJSR`
  to `MJy/sr`, mask `data < -1e4`, clip at `±2.5 MAD`, and subtract a smooth `σ = 10 px` Gaussian
  background before comparing residual MADs.
