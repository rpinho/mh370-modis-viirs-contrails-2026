# FREEZE.md — Pre-Unblinding Analysis Protocol (`mh370_modis_viirs_contrails`)

**Status:** FROZEN BEFORE UNBLINDING (zero `2014-03-07` brightness-temperature pixels, BTD statistics, or contrail scores inspected prior to this commit).  
**UTC Freeze Timestamp:** 2026-12-13T19:22:00Z  
**Blinding Status:** Strictly blind to all other parallel lanes and prior handoffs. Only raw NASA LAADS L1B granules (geolocation footprints only) and raw NOAA PSL NCEP-DOE Reanalysis 2 / NCEP1 meteorological fields have been staged.

---

## 1. Scientific Question & Hypotheses

Did MH370 (Boeing 777-200ER, Rolls-Royce Trent 892) produce a satellite-detectable split-window infrared (`T_11 - T_12`) contrail in the **2014-03-07 18:48–19:20 UTC** Suomi NPP VIIRS (`VNP02MOD/VNP03MOD`) and Aqua MODIS (`MYD021KM/MYD03`) overpasses—and if no contrail is detected, is that null result **physically informative** (rules out a corridor) or **physically uninformative** (ruled out by Schmidt-Appleman thermodynamics, dry upper troposphere `RH_i < 100%`, or opaque high-cloud masking)?

We pre-specify three candidate flight corridors inside the 18:48–19:20 UTC satellite swath, plus full-flight (`17:52–00:19 UTC`) thermodynamic evaluation:

1. **Corridor R (Confirmed Military Radar Track, Positive-Target Anchor, 17:52–18:22 UTC):**
   - Waypoints: Penang `(5.30°N, 100.20°E)` at `17:52 UTC` → Pulau Perak `(5.69°N, 98.94°E)` at `18:02 UTC` → MEKAR `(6.56°N, 96.35°E)` at `18:22 UTC`.
   - Age at VIIRS (`18:54 UTC`): `32–62 min`; age at MODIS (`19:05–19:10 UTC`): `43–78 min`.
2. **Corridor S (Southern FMT Corridor, DSTG/ATSB Nominal, 18:22–19:15 UTC in swath; 18:22–00:19 UTC full track):**
   - Post-MEKAR turn south near Northern Sumatra: `(6.56°N, 96.35°E)` at `18:22 UTC` → `(6.40°N, 94.80°E)` at `18:34 UTC` → turning SSW (`~190°` true, `~470 kt` GS) along `94.5°E → 93.0°E` reaching `~2.2°N, 94.0°E` at `18:54 UTC` (VIIRS) and `~0.1°N, 93.6°E` at `19:10 UTC` (MODIS), continuing south toward the 7th arc (`~34°S, 90°E` by `00:19 UTC`).
   - Age inside swath: `0–35 min` (VIIRS `18:54`, MODIS `19:10`).
3. **Corridor N (Northern Andaman / Bay of Bengal Corridor, 18:22–19:15 UTC in swath; 18:22–00:19 UTC full track):**
   - Post-MEKAR continuation WNW/NW across Andaman Sea: `(6.56°N, 96.35°E)` at `18:22 UTC` → `(8.60°N, 93.20°E)` at `18:54 UTC` (VIIRS `18:48/18:54`) → `(9.60°N, 91.60°E)` at `19:10 UTC` (MODIS `19:05`), continuing NW across Bay of Bengal / India / Tibet / Kazakhstan (`~42°N, 76°E` by `00:19 UTC`).
   - Age inside swath: `0–35 min`.

### Controls (Pre-Specified)
- **Positive Controls (Known Commercial Airliner Corridors):**
  - **Airway N571 / P628** (Singapore/KL → Europe/Middle East nocturnal trunk): `(5.5°N, 99.5°E)` → `(10.5°N, 91.5°E)` (Malacca Strait → Andaman Sea → Bay of Bengal).
  - **Airway L510 / M770** (SE Asia → India/Middle East): `(12.0°N, 98.0°E)` → `(16.0°N, 90.0°E)`.
  - Evaluated on **both** control days (`2014-03-01`, `2014-03-06`, `2014-03-10`, `2014-03-14`) and `2014-03-07`.
- **Negative / Empirical Null Controls:**
  - Off-corridor tropical & subtropical Indian Ocean patches (`lat ∈ [-25°, -5°], lon ∈ [80°, 92°]`) on control days (`2014-03-06`, `2014-03-10`, `2014-03-01`, `2014-03-14`) and rotated/shifted non-flight azimuths on `2014-03-07`.

---

## 2. Raw Data Footprint (Verified Before Unblinding; Geolocation Only)

Target date **`2014-03-07`** (DOY `2014066`, NASA LAADS DAAC L1B archive):
- **Suomi NPP VIIRS (750 m, `M15` 10.76 µm & `M16` 12.01 µm):**
  - `VNP02MOD/VNP03MOD.A2014066.1848`: `lat [7.83°, 32.92°]`, `lon [86.35°, 120.93°]`
  - `VNP02MOD/VNP03MOD.A2014066.1854`: `lat [-12.70°, 12.24°]`, `lon [81.68°, 113.98°]`
  - `VNP02MOD/VNP03MOD.A2014066.1900`: `lat [-33.45°, -8.26°]`, `lon [74.48°, 109.48°]`
- **Aqua MODIS (1 km, `B31` 11.03 µm & `B32` 12.02 µm):**
  - `MYD021KM/MYD03.A2014066.1905`: `lat [3.39°, 24.40°]`, `lon [86.86°, 112.37°]`
  - `MYD021KM/MYD03.A2014066.1910`: `lat [-14.47°, 6.49°]`, `lon [82.78°, 107.61°]`
  - `MYD021KM/MYD03.A2014066.1915`: `lat [-32.38°, -11.29°]`, `lon [77.11°, 104.11°]`
- **Meteorological Reanalysis (NOAA PSL OPeNDAP):**
  - `data/ncep2_20140307_08_contrail_met.npz`: NCEP-DOE Reanalysis 2 (`air`, `rhum`, `uwnd`, `vwnd`) at `[400, 300, 250, 200, 150] hPa`, `lat [-50°, +50°]`, `lon [60°, 125°]`, `2014-03-07T12Z` to `2014-03-08T06Z`.
  - `data/ncep1_20140307_08_rhum300.npz`: NCEP/NCAR Reanalysis 1 (`air`, `rhum`) at `[400, 300] hPa` for cross-reanalysis validation.

---

## 3. Three Independent Models (Frozen Formulas & Parameters)

### Model A: Split-Window BTD (`T_11 - T_12`) Linear-Ridge Detectors (A1 + A2)
- **Calibration:**
  - MODIS: `R_b = scale_b * (SI_b - offset_b)` for `EV_1KM_Emissive` bands 31 (idx 10, `λ_eff = 11.017 µm`) and 32 (idx 11, `λ_eff = 12.032 µm`), inverted via exact Planck function `T = c2 / (λ * ln(1 + c1 / (λ^5 * R)))` (`c1 = 1.191042e8 W µm^4 m^-2 sr^-1`, `c2 = 1.4387752e4 K µm`).
  - VIIRS: Raw unscaled uint16 (`set_auto_maskandscale(False)`) indexed directly into `M15_brightness_temperature_lut` and `M16_brightness_temperature_lut`; pixels with raw value `>= 65528` (bowtie-deleted, missing, cal-fail, fill) masked as `NaN`.
  - Pixels with `SensorZenith > 60°` masked to exclude extreme scan-edge pixel stretching.
- **Reprojection:** Local tangent-plane (Azimuthal Equidistant) 1.0 km/pixel Cartesian grid per corridor patch (`300 km × 300 km`), nearest-neighbor / bilinear resampling with valid-pixel mask.
- **Estimator A1 (Mannstein 1999 Oriented Gaussian-Derivative Line Filter):**
  - `BTD_clip = clip(T_11 - T_12, -2.0, 6.0)` K.
  - Local background removal: `BTD_hp = BTD_clip - G(BTD_clip, sigma=6.0 km)`.
  - Oriented kernel at `36` angles (`0°..175°` step `5°`): cross-track Mexican-hat / DoG (`sigma_core = 1.5 km`, `sigma_flank = 4.0 km`), along-track smoothing (`sigma_par = 12.0 km`).
  - Robust normalization per patch: `z_M(x, y, theta) = (R - median(R)) / (1.4826 * MAD(R))`.
  - Corridor statistic `Z_A1`: maximum `z_M` within `±25 km` cross-track wind-advection uncertainty and `±10°` heading tolerance of the advected track, requiring raw core-minus-flank `ΔBTD > 0.15 K`.
- **Estimator A2 (Finite-Length Directional Radon Top-Hat Matched Filter):**
  - Independent integral estimator along `L = 60 km` segments: core strip `|d_perp| <= 2.0 km` minus flanking sidebands `4.0 <= |d_perp| <= 10.0 km`, normalized by spatially block-averaged (`10 km` blocks) sideband standard error to avoid autocorrelation inflation.
  - Yields `z_R` and `ΔBTD_R` directly along the advected corridor and across `36` control azimuths.

### Model B: Exact Schmidt-Appleman Thermodynamic Formation & Persistence Map
- Sonntag (1994) saturation vapor pressures `e_w(T)` (liquid water) and `e_i(T)` (ice):
  - `RH_i = RH_w * (e_w(T) / e_i(T))`.
- Schumann (1996) mixing-line slope `G = (EI_H2O * c_p * p) / (epsilon * Q * (1 - eta))`:
  - Nominal B777-200ER / Trent 892: `EI_H2O = 1.25 kg/kg`, `Q = 43.2e6 J/kg`, `eta = 0.34` (sensitivity sweep `eta ∈ [0.30, 0.38]`).
  - Exact Newton-Raphson solution for `T_LM` (`de_w/dT = G`) and `T_LC(p, RH_w, G)`.
- Outputs along every point of Corridors R, S, and N at FL300 (`300 hPa`), FL340 (`250 hPa`), FL350 (`238 hPa`), FL390 (`200 hPa`), FL400 (`188 hPa`):
  - Formation flag (`T_amb < T_LC`) and margin `ΔT_SA = T_LC - T_amb`.
  - Persistence probability under coarse-grid ISSR thresholds (`RH_i >= 100%` strict, `>= 90%` moderate, `>= 80%` subgrid-ISSR upper bound).
  - Exact wind-advected ground track `(lat_adv, lon_adv)` at VIIRS (`18:54 UTC`) and MODIS (`19:05–19:10 UTC`) overpass times.

### Model C: Injection-Calibrated Joint Detection-vs-Null Likelihood
- **Pre-Unblinding Calibration (`>= 4,000` trials on real control-day MODIS & VIIRS backgrounds `2014-03-06` and `2014-03-10`):**
  - **2,000+ Off-Corridor Null Trials:** Random positions & orientations on real March 6 & 10 ocean/cloud scenes → exact empirical null distribution `P(Z | H_0, CF)` and false-positive rate `FPR(Z_thresh)` as a function of cold-cloud fraction `CF = frac(T_12 < 260 K)`.
  - **2,000+ Planted-Contrail Injection Trials:** Synthetic linear contrails with realistic aged profiles:
    - Peak `ΔBTD_0 ∈ {0.3, 0.5, 0.8, 1.2, 1.8} K`
    - Time lag `dt ∈ {15, 30, 60, 90} min` with shear broadening `FWHM(dt) = sqrt(2.0^2 + (0.04 * dt)^2) km` and optical-depth decay `ΔBTD(dt) = ΔBTD_0 * (2.0 / FWHM(dt))^0.5`
    - Cloud attenuation: contrail BTD attenuated by `(1 - tau_cloud)` where underlying `T_12 < 235 K` (deep cold cirrus/convection masks thin contrails).
  - Produces exact empirical `TPR(ΔBTD_0, dt, CF)` lookup surface and chooses fixed detection threshold `Z_thresh` targeting `FPR <= 0.005` (`0.5%` per corridor).
- **Joint Bayes Factor:**
  - `BF_10 = P(Z_obs | H_1: persistent contrail, CF, dt) / P(Z_obs | H_0)`
  - Effective contrail-evidence Bayes factor factoring thermodynamic persistence probability `p_persist`:
    `BF_eff = p_persist * BF_10 + (1 - p_persist) * 1.0`.

---

## 4. Pre-Registered Decision Thresholds

- **Positive Detection:** `Z_obs >= Z_thresh` (calibrated at `FPR <= 0.005` on control days) **AND** raw `ΔBTD >= 0.20 K` **AND** consistent across **both** Estimator A1 (Mannstein) and Estimator A2 (Radon) **AND** `BF_10 >= 10` (or cross-sensor VIIRS+MODIS wind-advected match within `±20 km`).
- **Informative Null (Excludes Persistent Contrail on Corridor):** `Z_obs < Z_thresh` **AND** Model B predicts persistent contrail (`T < T_LC` and `RH_i >= 100%`) **AND** Model C calibrated `TPR >= 0.70` at the corridor's actual `(CF, dt)` → `BF_eff <= 0.35`.
- **Uninformative Null (Cannot Rule Out Corridor):** `Z_obs < Z_thresh` **AND** (`p_persist < 0.2` OR `TPR(CF, dt) < 0.30` due to dry air / warm altitude / opaque high cloud deck) → `0.5 <= BF_eff <= 1.2`.
