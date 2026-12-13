# ASSUMPTIONS.md — Explicit Audit of Every Implicit Assumption

Every implicit physical, radiative, and statistical assumption in `mh370_modis_viirs_contrails` is listed below with either a mathematical/numerical verification or a concrete counterexample/failure mode.

---

## A1. Planck Radiance Inversion & Effective Central Wavelengths (MODIS B31/B32)
- **Assumption:** Aqua MODIS `EV_1KM_Emissive` Bands 31 and 32 brightness temperatures can be inverted from spectral radiance using constant effective wavelengths `λ_31 = 11.017 µm` and `λ_32 = 12.032 µm` with standard Planck constants `c1 = 1.191042e8`, `c2 = 1.4387752e4`.
- **Verification:** `tests/test_contrails.py::test_modis_planck_roundtrip_accuracy` verifies round-trip error `< 1e-3 K` across `200–310 K`. Spectral response function (SRF) band-pass integration vs effective-wavelength approximation introduces a smooth `< 0.15 K` absolute offset that cancels almost completely in spatially high-pass-filtered / flank-subtracted `ΔBTD` (`< 0.01 K` differential error).
- **Counterexample / Edge Case:** Pixels with `SI > 32767` (fill/saturated/uncalibrated) or `SensorZenith > 60°` (where MODIS 1 km nadir footprint stretches to `> 2 km × 4.8 km` bow-tie) would corrupt `BTD` and smear linear ridges. Both are explicitly masked in `src/laads_io.py`.

## A2. VIIRS M15/M16 Brightness Temperature LUT Indexing
- **Assumption:** NASA `VNP02MOD` Collection 2 stores raw uint16 indices (`0..65527`) that map 1-to-1 into the embedded 65536-entry `M15_brightness_temperature_lut` and `M16_brightness_temperature_lut`, while values `65532..65535` are quality flags (`Missing_EV`, `Bowtie_Deleted`, `Cal_Fail`, `_FillValue`).
- **Concrete Counterexample (Bug Guard):** If `netCDF4.Dataset` is opened with default `auto_maskandscale=True`, `M15` is automatically multiplied by `scale_factor` (`~0.000366`) into float32 radiances; indexing the LUT with scaled floats either crashes or silently indexes `[0..15]` producing bogus `~180 K` temperatures!
- **Enforcement:** `src/laads_io.py::read_viirs_granule` explicitly calls `ds2.set_auto_maskandscale(False)` and `apply_viirs_bt_lut` raises `TypeError` on any non-integer input (permanently tested in `tests/test_contrails.py::test_viirs_lut_requires_raw_integer_counts_regression`).

## A3. Split-Window BTD (`T_11 - T_12 > 0`) Signature of Optically Thin Ice Contrails
- **Assumption:** Optically thin ice contrails (effective radius `r_eff ≈ 5–20 µm`, optical depth `τ ≈ 0.05–0.5`) over a warmer underlying surface/cloud layer exhibit positive `BTD = T_11 - T_12 > 0` (typically `+0.3` to `+2.5 K`) because the imaginary refractive index of ice is larger at `12 µm` than at `11 µm`.
- **Concrete Counterexample (When It Fails):**
  1. **Optically thick cold cirrus or deep convection (`T_12 < 235 K`, `τ >> 1`):** Both 11 µm and 12 µm saturate near the cloud-top temperature (`BTD → 0 K`), and a contrail embedded above/within a cold anvil has near-zero thermal contrast against the cold background (`ΔBTD → 0`). Modeled explicitly in `inject_aged_contrail` via cloud-top attenuation `atten(T_12)` and calibrated via `TPR(CF)` in Model C.
  2. **Very old contrail cirrus (`age > 2–3 h`, `FWHM > 10–15 km`):** Loses linear ridge geometry and blends into natural cirrus; here our `2014-03-07` overpasses occur at `age = 0–78 min`, well within the linear-ridge regime if a persistent contrail existed.

## A4. Spatial Autocorrelation in Linear-Ridge Detection Statistics
- **Assumption:** Naive pixel-wise `t`-statistics along a `60 km` strip assume independent pixels and massively inflate `z`-scores on smooth natural cloud edges (yielding `FPR >> 5%` at nominal `z = 3`).
- **Verification / Fix:**
  - Estimator A1 (Mannstein) normalizes each line response by the empirical `1.4826 * MAD` of parallel shifted line responses in the same patch (directly capturing natural cloud-edge ridge variance).
  - Estimator A2 (Radon) computes standard error across `10 km` along-track blocks (`n_blocks = 6`) rather than individual 1 km pixels, AND cancels linear background gradients via symmetric left+right flanking strips.
  - Both are calibrated empirically on **2,400 off-corridor null trials on real March 2014 MODIS & VIIRS cloud/ocean backgrounds** (`src/calibrate_nulls.py`), rather than trusting Gaussian analytical `p`-values.

## A5. Schmidt-Appleman Thermodynamics & Reanalysis Resolution (Model B)
- **Assumption:** Exact Sonntag (1994) vapor pressures and Schumann (1996) mixing-line slope `G` with Boeing 777-200ER / Trent 892 propulsion efficiency `η = 0.34` (`EI_H2O = 1.25`, `Q = 43.2 MJ/kg`) accurately determine contrail formation (`T < T_LC`) and persistence (`RH_i >= 100%`) when applied to 6-hourly `2.5° × 2.5°` NCEP-DOE Reanalysis 2 fields.
- **Verification:** `tests/test_contrails.py::test_schmidt_appleman_schumann1996_benchmark` verifies exact agreement with Schumann (1996) benchmarks (`G ≈ 1.7 Pa/K` at 250 hPa, `T_LC` monotonic in `RH_w` and `η`). Sensitivity sweep over `η ∈ [0.30, 0.38]` and cross-check against NCEP1 at 300 hPa confirm `T` agrees within `0.5 K`.
- **Concrete Counterexample (Subgrid Humidity & Dry Bias in Reanalysis):** Coarse `2.5°` NCEP2 grid boxes smooth out narrow mesoscale ice-supersaturated regions (ISSRs) and typically underestimate peak upper-tropospheric `RH_i` by `10%–20%` (and NCEP2 caps `RH_w <= 100%`).
  - **Crucial Distinction:** While subgrid humidity fluctuations can turn a `RH_i = 85%` grid box into a localized `105%` ISSR, they **cannot** overcome a **`+6.0 to +8.3 K` temperature barrier** (`T_amb = 228.5–231.5 K` vs `T_LC = 222.5 K` at FL340–FL350 in the tropics)! Even at `RH_w = 100%` (saturated with respect to liquid water), `T_LM(238 hPa) = 232.6 K` is only barely above `228.5 K`, and at actual tropical `RH_w ≈ 10–25%`, `T_LC ≈ 222.5 K` is **6 K colder** than ambient air. Furthermore, we explicitly report `p_persist` at `RH_i >= 100%`, `>= 90%`, and `>= 80%` to bracket subgrid ISSR uncertainty.

## A6. Wind Advection & Corridor Uncertainty
- **Assumption:** Contrails advect passively with the 6-hourly NCEP2 horizontal wind `(u, v)` at cruise pressure level over `dt = 0–78 min`, with cross-track position uncertainty `<= ±20 km` and heading uncertainty `<= ±10°`.
- **Verification:** At tropical FL350 (`238 hPa`), mean wind speeds in `2014-03-07 18Z` are modest (`~5–15 m/s`), so total advection over `45 min` is `~15–40 km`, and a `30%` wind error shifts the contrail by `< 12 km`—well inside our `±20 km` cross-track and `±10°` bearing scan window (`scan_corridor`).
- **Counterexample:** If MH370 executed an unmodeled sharp turn or flew at an altitude with strong vertical wind shear (`> 10 m/s` per km), the contrail could shear into a wider, curved plume outside a straight `60 km` segment.
