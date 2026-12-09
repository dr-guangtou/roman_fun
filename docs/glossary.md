# Glossary

Key Roman WFI, `romancal`, ASDF, commissioning, and MAST terms and acronyms used across
`roman_fun`.

| Term | Expansion / meaning | Where explained |
| --- | --- | --- |
| `ACM` | Alignment Compensation Mechanism; adjusts the WFI optical bench for focus and alignment | {doc}`instrument/index`, {doc}`surveys/index` |
| `AMS` | Aft Metering Structure; underwent a `+5 K` thermal test Nov 1–5, 2026 during commissioning | {doc}`surveys/index` |
| `ASDF` | Advanced Scientific Data Format; native hierarchical file format for Roman WFI pixel products | {doc}`reduction/index` |
| `BFE` | Brighter–Fatter Effect; charge redistribution from bright pixel cores to neighbors up the ramp | {doc}`systematics/index` |
| `CAR` | Commissioning Activity Request; numbered commissioning observing program (`CAR-050`–`CAR-927`) | {doc}`surveys/index` |
| `CaSSI` | Calibration and Supplemental Search Interface in MAST (for engineering/restricted products) | {doc}`archive/index` |
| `CMD` | Color–Magnitude Diagram of spatially resolved individual stars | {doc}`science/index` |
| `CRDS` | Calibration Reference Data System supplying reference files (`MASK`, `FLAT`, `DARK`, etc.) to `romancal` | {doc}`reduction/index` |
| `CRNL` | Count-Rate Nonlinearity (flux-dependent nonlinearity); $\lesssim 0.5\%$ over 4 dex in WFI H4RG-10s | {doc}`systematics/index` |
| `DQ` | Data Quality `uint32` bitmask array in Level-2 `_cal.asdf` (`DO_NOT_USE` marks unrecoverable pixels) | {doc}`reduction/index` |
| `DUMO` | Difference Uniform Minus Optimal (`dumo` `float16` array in `_cal.asdf`); `data + dumo` mitigates excess jump flags from 0.1 Hz commissioning jitter | {doc}`reduction/index`, {doc}`systematics/index` |
| `EWA` | Element Wheel Assembly; 11-slot wheel holding 8 filters, `G150` grism, `P127` prism, and `DARK` | {doc}`instrument/index` |
| `FACE` | Fine Attitude Correction Estimate (`_face.asdf`); ACS fine-guiding correction telemetry | {doc}`reduction/index` |
| `GBTDS` | Galactic Bulge Time-Domain Survey (`APT 1420`) | {doc}`surveys/index` |
| `GDPS` | Grism/Prism Data Processing System at SSC/IPAC (`G2DP` + `G1DP` slitless spectroscopy pipelines) | {doc}`reduction/index` |
| `GPS` | Galactic Plane Survey (`APT 1430`) | {doc}`surveys/index` |
| `gwcs` | Generalized World Coordinate System stored natively inside Roman ASDF files | {doc}`reduction/index` |
| `H4RG-10` | Teledyne HAWAII-4RG-10 HgCdTe infrared detector array (`4096²` total, `4088²` active; 18 SCAs in WFI) | {doc}`instrument/index` |
| `HLTDS` | High-Latitude Time-Domain Survey (`APT 1410`; ELAIS-N1 and EDFS) | {doc}`surveys/index` |
| `HLWAS` | High-Latitude Wide-Area Survey (`APT 1400`; `~4,500 deg²` across 4 tiers) | {doc}`surveys/index` |
| `IMCOM` | Optimal Linear Image Combination (`pyimcom`), HLIS-PIT coaddition producing uniform PSF & controlled covariance | {doc}`reduction/index`, {doc}`science/index` |
| `IPC` | Interpixel Capacitance; electrostatic coupling (`~2%` per 4 nearest neighbors) correlating photon noise | {doc}`systematics/index`, {doc}`science/index` |
| `IRRC` | Improved Roman Reference Correction (`ref_pix` step using border reference pixels and `amp33`) | {doc}`systematics/index` |
| `MA Table` | MultiAccum readout table defining onboard grouping of detector reads into resultants | {doc}`instrument/index` |
| `MAST` | Barbara A. Mikulski Archive for Space Telescopes (primary Roman archive, backed by AWS S3 `stpubdata`) | {doc}`archive/index` |
| `PFAC` | Payload Focus and Alignment Campaign (`2026-10-01` to `2026-10-23`, plus PFAC Deep Field) | {doc}`surveys/index` |
| `PIT` | Project Infrastructure Team (HLIS, Supernova, RGES, GRS, RAPID) delivering L5 products and tools | {doc}`references/index` |
| `RCS` | Relative Calibration System; internal WFI LED illumination subsystem for flat/CRNL/hysteresis tests | {doc}`instrument/index`, {doc}`systematics/index` |
| `RDox` | Roman User Documentation portal hosted by STScI (`roman-docs.stsci.edu`) | {doc}`references/index` |
| `romancal` | Official STScI calibration pipeline (`v1.2.0`) for Roman WFI Exposure and Mosaic processing | {doc}`reduction/index` |
| `RRN` | Roman Research Nexus; STScI cloud science platform co-located with AWS S3 Roman data | {doc}`archive/index` |
| `SBF` | Surface Brightness Fluctuations; semi-resolved stellar population variance probe sensitive to IPC and resampling | {doc}`science/index` |
| `SCA` | Sensor Chip Assembly (`WFI01`–`WFI18`); one of the 18 WFI H4RG-10 detectors | {doc}`instrument/index` |
| `Skycell` | `5000 × 5000`-pixel Level-3 tangential mosaic tile inside Roman's `4,058`-region double-pixelized HEALPix tessellation | {doc}`reduction/index` |
| `STPSF` | Space Telescope Point Spread Function simulator (`v2.3.1`, successor to WebbPSF) | {doc}`systematics/index` |
| `WFI` | Wide Field Instrument on the Nancy Grace Roman Space Telescope | {doc}`instrument/index` |
