# STATUS.md — `mh370_modis_viirs_contrails`

**Last Updated (UTC):** 2026-12-13T19:36:00Z  
**Pre-Unblinding Freeze Commit:** `0a86bf3` (`FREEZE.md`, `src/`, `tests/`, `data/`)  
**Blinding Compliance:** 100% blind to all other parallel lanes and handoffs; `2014-03-07` BTD pixels touched ONLY after `0a86bf3` commit, 5/5 `pytest` pass, and 4,800 control-day calibration trials.  
**Social Embargo:** Strictly private (MH370).

---

## 1. Executive Verdict

**VERDICT: PHYSICALLY UNINFORMATIVE NULL (THERMODYNAMICALLY EXPLAINED & CONFIRMED BY RADAR ANCHOR + COMMERCIAL AIRWAY CONTROL).**

- Across **100% clear-to-nearly-clear skies** (`CF260 = 0.000–0.035`, `valid = 1.00`) in both **Suomi NPP VIIRS (`18:48–19:00 UTC`, 750 m)** and **Aqua MODIS (`19:05–19:15 UTC`, 1 km)** on `2014-03-07`, **zero contrails (`0/6` target corridor passes)** are detected on:
  - **Corridor R** (Confirmed military radar track Penang → MEKAR, `17:52–18:22 UTC`),
  - **Corridor S** (Southern FMT corridor, `18:22–19:15 UTC`), or
  - **Corridor N** (Northern Andaman corridor, `18:22–19:15 UTC`),
  despite **88.9%–91.5% calibrated injection-recovery power** (`ΔBTD >= 0.8 K`, `FPR = 0.167%`).
- **Why (Model B Exact Schmidt-Appleman Thermodynamics on 2014-03-07 NCEP-DOE Reanalysis 2):**
  - Inside the entire `18:48–19:15 UTC` equatorial swath (`0°N–10°N`), **FL300–FL350 (`300–238 hPa`) is 6.0–18.4 K TOO WARM to even form a Schmidt-Appleman contrail** (`T = 228.4–242.9 K` vs `T_LC = 222.3–224.5 K`, **`forms = 0.0%`**), and upper-tropospheric `RH_i` is bone-dry (`4.6%–32.6%`).
  - Even at **FL390–FL400 (`200–188 hPa`)**, where `T < T_LC` allows short-lived formation (`forms = 59%–100%`), **0.0% of the swath reaches ice supersaturation** (`p_persist(RHi>=100%) = 0.0%`, `mean RHi = 17.0%–35.6%`).
  - **Confirmation by two independent real-world anchors:** (1) MH370's own **confirmed military radar track** (Corridor R) shows zero contrail (`center z1 = -0.01/+0.47`, `z2 = +0.61/+0.62`, `ΔBTD <= +0.05 K`), and (2) the busy commercial Europe–SE Asia airway **N571/P628** shows **`0/11`** detections on 4 control days and **`0/2`** on `2014-03-07`.
- **Thermodynamics-weighted Bayes Factor (`Model C`):**
  - Naive (`p_persist = 1.0`): `BF_10 = 0.085–0.111` (falsely excludes even the confirmed radar track!).
  - Exact thermodynamics-weighted (`p_persist = 0.00` at FL300–FL400 in swath): **`BF_eff = 1.000`** for Corridors R, S, and N.
  - Persistent contrail zones on `2014-03-07/08` only existed **later (`20:30–00:19 UTC`)** outside the Aqua/VIIRS overpass window: `corridor_S_full` south of `15°S` at FL390–FL400 (`p_persist = 13.3%–15.0%`, `max RHi = 141.9%`) and `corridor_N_full` north of `25°N` at FL300–FL390 (`p_persist = 5.0%–6.7%`, `max RHi = 153.0%`).

---

## 2. Exact Raw Data Coverage

- **Target Date `2014-03-07` (`DOY 2014066`, 607 MB, 6 paired granules):**
  - `VNP02MOD/VNP03MOD.A2014066.1848` (`lat [7.83°, 32.92°]`, `lon [86.35°, 120.93°]`)
  - `VNP02MOD/VNP03MOD.A2014066.1854` (`lat [-12.70°, 12.24°]`, `lon [81.68°, 113.98°]`)
  - `VNP02MOD/VNP03MOD.A2014066.1900` (`lat [-33.45°, -8.26°]`, `lon [74.48°, 109.48°]`)
  - `MYD021KM/MYD03.A2014066.1905` (`lat [3.39°, 24.40°]`, `lon [86.86°, 112.37°]`)
  - `MYD021KM/MYD03.A2014066.1910` (`lat [-14.47°, 6.49°]`, `lon [82.78°, 107.61°]`)
  - `MYD021KM/MYD03.A2014066.1915` (`lat [-32.38°, -11.29°]`, `lon [77.11°, 104.11°]`)
- **Control Days Staged & Calibrated (4 days, 31 valid MODIS+VIIRS patches):** `2014-03-01`, `2014-03-06`, `2014-03-10`, `2014-03-14`.
- **Meteorology (NOAA PSL OPeNDAP):** NCEP-DOE Reanalysis 2 (`air`, `rhum`, `uwnd`, `vwnd` at `400, 300, 250, 200, 150 hPa`, `2014-03-07T12Z–08T06Z`) + NCEP1 cross-check at `400, 300 hPa` (`|ΔT| <= 0.6 K`).

---

## 3. Model C Calibration Summary (`4,800` Trials on Control Days, Pre-Unblinding)

- **Null trials (`n = 2,400`):**
  - Estimator A1 (Mannstein): `median = -0.052`, `std = 1.494`, `p95 = 2.066`, `p995 = 5.155`.
  - Estimator A2 (Radon 10 km block SE): `median = -0.007`, `std = 1.036`, `p95 = 1.675`, `p995 = 3.196`.
  - Frozen joint threshold (`z_A1 >= 2.5` & `z_A2 >= 2.5` & `ΔBTD >= 0.20 K`): **Empirical FPR = `0.167%`** (`4 / 2,400`).
- **Planted-contrail injection trials (`n = 2,400`):**
  - Low cloud (`CF260 < 0.25`): `TPR_joint = 1.3%` (`0.3 K`), `47.3%` (`0.5 K`), **`91.3%`** (`0.8 K`), **`94.5%`** (`1.2 K`), **`96.5%`** (`1.8 K`).
  - Mid/High cloud (`CF260 >= 0.25`): `TPR_joint` drops to `23.1%–25.0%` (`0.8 K`) and `0.0%–46.7%` (`1.2 K`).
- **Control-day commercial airway N571/P628:** `0/11` detected above `0.20 K` despite `CF260 = 0.00`.

---

## 4. Unblinded `2014-03-07` Results Table

| Corridor | Sensor | Advected Center | Age | CF260 | Center `z_A1 / z_A2` (`ΔBTD`) | Scan Max `z_A1 / z_A2` (`ΔBTD`) | TPR(0.8K) | `p_pers` (FL350) | `BF_10` | `BF_eff` | Det |
|---|---|---|---:|---:|---|---|---:|---:|---:|---:|---|
| **R (Radar)** | VIIRS | `+5.90, 98.00` | 46.0m | 0.000 | `-0.01 / +0.61` (`+0.04K`) | `+1.72 / +1.61` (`+0.04K`) | 0.889 | 0.00 | 0.111 | **1.000** | False |
| **R (Radar)** | MODIS | `+5.89, 97.95` | 60.0m | 0.000 | `+0.47 / +0.62` (`+0.03K`) | `+0.90 / +1.32` (`+0.03K`) | 0.889 | 0.00 | 0.111 | **1.000** | False |
| **S (South)** | VIIRS | `+6.00, 94.68` | 16.9m | 0.000 | `-1.59 / -0.55` (`-0.01K`) | `+0.93 / +0.84` (`+0.02K`) | 0.889 | 0.00 | 0.111 | **1.000** | False |
| **S (South)** | MODIS | `+5.02, 94.44` | 23.3m | 0.035 | `-0.31 / -0.19` (`-0.00K`) | `+1.46 / +0.67` (`+0.01K`) | 0.915 | 0.00 | 0.085 | **1.000** | False |
| **N (North)** | VIIRS | `+7.53, 94.85` | 16.9m | 0.000 | `-0.89 / +0.14` (`+0.00K`) | `+1.96 / +1.50` (`+0.03K`) | 0.889 | 0.00 | 0.111 | **1.000** | False |
| **N (North)** | MODIS | `+8.03, 94.13` | 23.3m | 0.000 | `+0.05 / -0.01` (`+0.00K`) | `+1.42 / +1.80` (`+0.04K`) | 0.915 | 0.00 | 0.085 | **1.000** | False |
| **N571 Ctrl** | VIIRS | `+6.54, 97.78` | 11.4m | 0.000 | `+0.52 / +2.47` (`+0.07K`) | `+2.21 / +3.34` (`+0.07K`) | 0.889 | 0.00 | 0.111 | **1.000** | False |
| **N571 Ctrl** | MODIS | `+7.06, 96.94` | 19.1m | 0.000 | `+1.31 / +2.22` (`+0.04K`) | `+3.06 / +9.00` (`+0.18K`) | 0.889 | 0.00 | 0.111 | **1.000** | False |
| **Off-Nulls (4)** | V+M | `-16S/-22S` | — | 0.00–0.03 | — | `0/4` detected | — | — | — | — | False |

---

## 5. Verification Checklist
- [x] Pre-unblinding `FREEZE.md` committed (`0a86bf3`)
- [x] 3 independent models (A1 Mannstein + A2 Radon, B Schmidt-Appleman, C Injection/Null Bayes Factor)
- [x] `>= 4,000` calibration trials (`4,800` completed on real control days)
- [x] `ASSUMPTIONS.md` and `GRIEF.md` written
- [x] `pytest` permanent regression tests (`5/5` passed)
- [x] Fresh-clone reproducibility test (`5/5` pytest in `1.40s`; `MODEL_B_EXACT_MATCH=1`, `UNBLIND_EXACT_MATCH=1` byte-for-byte `diff -u` match on clean clone)
