# MH370 MODIS/VIIRS Split-Window Contrail & Schmidt-Appleman Thermodynamic Audit (2014-03-07)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25165221.svg)](https://doi.org/10.5281/zenodo.25165221)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

> **Verdict: PHYSICALLY UNINFORMATIVE NULL (`BF_eff = 1.000`).**  
> Paired real NASA LAADS `2014-03-07 18:48–19:15 UTC` Suomi NPP VIIRS (`750 m M15–M16`) and Aqua MODIS (`1 km B31–B32`) split-window L1B granules show clear skies (`CF260 <= 0.035`) and **zero contrails** across the confirmed military radar track (Penang → MEKAR), the Southern FMT corridor, the Northern Andaman corridor, and commercial airway `N571/P628`. Exact Schmidt-Appleman thermodynamics on NCEP-DOE Reanalysis 2 (cross-checked against NCEP-R1) prove that **FL300–FL350 was `6.0–18.4 K` too warm to form a contrail (`forms = 0%`)** and **FL390–FL400 had `0%` ice supersaturation (`p_persist = 0%`)**. Consequently, non-detection in the `18:48–19:15 UTC` MODIS/VIIRS overpasses **cannot rule out either the Southern or Northern corridor**.

---

## Executive Summary

| Check / Metric | Verified Result | Source |
|---|---|---|
| **Independent Blind Referee** | **R1 `VERDICT: ACCEPT`** (byte-for-byte / bit-for-bit fresh-clone reproduction) | [`REFEREE_R1.md`](REFEREE_R1.md) |
| **Pre-Unblinding Calibration (`4,800` trials)** | `FPR = 0.167%` (`4/2,400`), clear-sky `TPR = 91.3%–96.5%` (`ΔBTD = 0.8–1.8 K`) | [`results/calibration_nulls_and_injections.json`](results/calibration_nulls_and_injections.json) |
| **Sky Clarity (`2014-03-07 18:48–19:15 UTC`)** | Clear skies (`CF260 = 0.000–0.035`, `valid = 1.00`) across Corridors R, S, N, and N571 | [`results/unblind_20140307.json`](results/unblind_20140307.json) |
| **Contrail Detections (`2014-03-07`)** | **`0/6`** target corridor passes (R: `0/2`, S: `0/2`, N: `0/2`); **`0/2`** on commercial airway `N571`; **`0/4`** off-corridor nulls | [`results/unblind_20140307.json`](results/unblind_20140307.json) |
| **Schmidt-Appleman (FL300–FL350)** | **`6.0–18.4 K` too warm** (`T = 228.4–242.9 K` vs `T_LC = 222.3–224.5 K`), **`forms = 0.0%`**, `RH_i = 4.6%–32.6%` | [`results/model_b_schmidt_appleman.json`](results/model_b_schmidt_appleman.json) |
| **Schmidt-Appleman (FL390–FL400)** | Short-lived formation possible (`forms = 59.1%–100.0%`), **`p_persist(RHi >= 100%) = 0.0%`** (`mean RHi = 17.0%–35.6%`) | [`results/model_b_schmidt_appleman.json`](results/model_b_schmidt_appleman.json) |
| **Thermodynamics-Weighted Bayes Factor** | Naive `BF_10 = 0.085–0.111` (falsely excludes confirmed radar track) → Exact **`BF_eff = 1.000`** | [`STATUS.md`](STATUS.md) |

---

## Unblinded `2014-03-07` Results

| Corridor | Sensor | Advected Center | Age | CF260 | Center `z_A1 / z_A2` (`ΔBTD`) | Scan Max `z_A1 / z_A2` (`ΔBTD`) | TPR (0.8 K) | `p_pers` (FL350) | `BF_10` | `BF_eff` | Det |
|---|---|---|---:|---:|---|---|---:|---:|---:|---:|---|
| **R (Radar)** | VIIRS | `+5.90, 98.00` | 46.0m | 0.000 | `-0.01 / +0.61` (`+0.04K`) | `+1.72 / +1.61` (`+0.04K`) | 0.889 | 0.00 | 0.111 | **1.000** | False |
| **R (Radar)** | MODIS | `+5.89, 97.95` | 60.0m | 0.000 | `+0.47 / +0.62` (`+0.03K`) | `+0.90 / +1.32` (`+0.03K`) | 0.889 | 0.00 | 0.111 | **1.000** | False |
| **S (South)** | VIIRS | `+6.00, 94.68` | 16.9m | 0.000 | `-1.59 / -0.55` (`-0.01K`) | `+0.93 / +0.84` (`+0.02K`) | 0.889 | 0.00 | 0.111 | **1.000** | False |
| **S (South)** | MODIS | `+5.02, 94.44` | 23.3m | 0.035 | `-0.31 / -0.19` (`-0.00K`) | `+1.46 / +0.67` (`+0.01K`) | 0.915 | 0.00 | 0.085 | **1.000** | False |
| **N (North)** | VIIRS | `+7.53, 94.85` | 16.9m | 0.000 | `-0.89 / +0.14` (`+0.00K`) | `+1.96 / +1.50` (`+0.03K`) | 0.889 | 0.00 | 0.111 | **1.000** | False |
| **N (North)** | MODIS | `+8.03, 94.13` | 23.3m | 0.000 | `+0.05 / -0.01` (`+0.00K`) | `+1.42 / +1.80` (`+0.04K`) | 0.915 | 0.00 | 0.085 | **1.000** | False |
| **N571 Ctrl** | VIIRS | `+6.54, 97.78` | 11.4m | 0.000 | `+0.52 / +2.47` (`+0.07K`) | `+2.21 / +3.34` (`+0.07K`) | 0.889 | 0.00 | 0.111 | **1.000** | False |
| **N571 Ctrl** | MODIS | `+7.06, 96.94` | 19.1m | 0.000 | `+1.31 / +2.22` (`+0.04K`) | `+3.06 / +9.00` (`+0.18K`) | 0.889 | 0.00 | 0.111 | **1.000** | False |

---

## Repository Structure

- [`FREEZE.md`](FREEZE.md) — Pre-unblinding protocol, frozen thresholds, corridor definitions, and NASA LAADS granule manifest.
- [`STATUS.md`](STATUS.md) — Complete summary of verified results and calibration tables.
- [`ASSUMPTIONS.md`](ASSUMPTIONS.md) — Explicit physical, radiative, and statistical assumptions with checks.
- [`GRIEF.md`](GRIEF.md) — Adversarial self-critique and transparent methodological caveats.
- [`REFEREE_R1.md`](REFEREE_R1.md) — Independent blind `CLEAN_ROOM` referee audit (`VERDICT: ACCEPT`).
- [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md) — Provenance, verified R1 numbers, and social-embargo notice.
- `src/` — Exact LAADS L1B reader (`laads_io.py`), dual contrail detectors (`contrail_detectors.py`), exact Schmidt-Appleman thermodynamics (`schmidt_appleman.py`), Model B runner (`run_model_b.py`), 4,800-trial calibration (`calibrate_nulls.py`), and unblinding script (`unblind_target.py`).
- `tests/test_contrails.py` — Permanent `pytest` regression suite (`5/5` tests).
- `data/` — Compact NOAA PSL NCEP-R2 and NCEP-R1 `.npz` subsets (`158 KB` total; raw NASA LAADS HDF4/NetCDF4 L1B granules are excluded from Git due to size and can be fetched from NASA LAADS DAAC using the granule IDs in [`FREEZE.md`](FREEZE.md)).
- `results/` — Committed JSON outputs for Model B, 4,800-trial Model C calibration, and `2014-03-07` unblinding.

---

## Reproduction

```bash
# Run unit & physics regression suite (5/5 tests)
pytest -v

# Reproduce Model B (exact Schmidt-Appleman thermodynamics) byte-for-byte
python3 src/run_model_b.py

# Reproduce Model C (4,800 calibration trials) and 2014-03-07 unblinding
# (requires NASA LAADS L1B granules listed in FREEZE.md placed under $LAADS_ROOT)
python3 src/calibrate_nulls.py "$LAADS_ROOT" results/calibration_nulls_and_injections.json
python3 src/unblind_target.py "$LAADS_ROOT" results/model_b_schmidt_appleman.json results/calibration_nulls_and_injections.json results/unblind_20140307.json
```

---

## Citation

If you use this code, data, or analysis, please cite:

> Pinho, R. (2026). *Blind Clean-Room MODIS/VIIRS Split-Window Contrail & Schmidt-Appleman Thermodynamic Audit for MH370 (2014-03-07 18:48–19:15 UTC)* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25165221 (Concept DOI: `10.5281/zenodo.25165220`)

---

## Authorship, AI-Assistance Disclosure & License

- **Author:** Ricardo Pinho ([ORCID 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis, code implementation, and independent blind `CLEAN_ROOM` refereeing (R1 `VERDICT: ACCEPT`) were performed by AI agents; all reported numbers were reproduced byte-for-byte / bit-for-bit from a fresh clone. This work has not undergone external journal peer review.
- **License:** Creative Commons Attribution 4.0 International ([CC-BY-4.0](LICENSE)).
