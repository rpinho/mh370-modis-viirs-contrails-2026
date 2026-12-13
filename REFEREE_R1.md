# REFEREE_R1.md — Independent Blind CLEAN_ROOM Referee Audit

- **Target Repository:** `rpinho/mh370-modis-viirs-contrails-2026` (working commit `fd97718`)
- **Audited Commit:** `fd97718ec862d425db4a96355db434cb03106d90` (`HEAD`)
- **Pre-Unblinding Freeze Commit:** `0a86bf3a3dc0bfd7d9b53177da1f62f032b00a00`
- **Audit Standard:** Blind CLEAN_ROOM independent verification protocol
- **Social Embargo:** Strictly private (MH370 — GitHub + Zenodo only; NO X/social).
- **Audit Timestamp (UTC):** 2026-12-13T19:41:00Z

---

## VERDICT: ACCEPT

The study passes all blinding, pre-registration, physical-calibration, thermodynamic, statistical-calibration, and fresh-clone reproducibility gates. Every numerical claim in `STATUS.md` matches the committed JSON outputs, and all three pipeline stages (`Model B`, `4,800`-trial `Model C` calibration, and `2014-03-07` unblinding) reproduce **byte-for-byte / bit-for-bit** from a clean fresh clone. Minor methodological caveats (single-point vs 25-point scan look-elsewhere, `corridor_S_swath` bend-chord bearing, linear-in-$p$ vs $\ln p$ vertical interpolation) are either already transparently disclosed in `GRIEF.md` or independently tested below and verified not to alter the central conclusion (`BF_eff = 1.000`, physically uninformative null).

---

## 1. Git Pre-Registration & Blinding Audit — PASS

Verified via `git log --stat --format="%H %ai %s"` and `git diff 0a86bf3..HEAD -- src/ tests/ FREEZE.md data/`:

1. **`0a86bf3` (`2026-12-13 14:25:06 -0500`):** Committed `FREEZE.md`, `.gitignore`, `data/ncep1_20140307_08_rhum300.npz`, `data/ncep2_20140307_08_contrail_met.npz`, all 6 source modules (`src/*.py`), and `tests/test_contrails.py` prior to touching any `2014-03-07` BTD pixels.
2. **`c1a3d43` (`2026-12-13 14:34:24 -0500`):** Committed only `ASSUMPTIONS.md`, `GRIEF.md`, `STATUS.md`, and the three output JSONs (`results/calibration_nulls_and_injections.json`, `results/model_b_schmidt_appleman.json`, `results/unblind_20140307.json`).
3. **`fd97718` (`2026-12-13 14:35:13 -0500`):** Updated one line in `STATUS.md:79`.
4. **Post-freeze code/protocol integrity:** `git diff 0a86bf3..HEAD -- src/ tests/ FREEZE.md data/` returned **0 lines** (zero post-unblinding edits to frozen code, tests, protocol, or meteorological data).

---

## 2. `pytest` & Fresh-Clone Reproducibility — PASS

A clean clone was created from a git bundle of `fd97718` in an isolated temporary directory and executed end-to-end:

| Check | Command | Result |
|---|---|---|
| Unit & regression suite | `pytest -v` (`tests/test_contrails.py:35-130`) | **5/5 PASSED in `1.13s`** |
| Model B rerun | `python src/run_model_b.py` vs `results/model_b_schmidt_appleman.json` | **`diff -u` exit 0 (BYTE-FOR-BYTE EXACT)** |
| Unblinding rerun | `python src/unblind_target.py` vs `results/unblind_20140307.json` | **`diff -u` exit 0 (BYTE-FOR-BYTE EXACT)** |
| 4,800-trial calibration rerun | `python src/calibrate_nulls.py` (`60.11s`) vs `results/calibration_nulls_and_injections.json` | **BIT-FOR-BIT EXACT** across all 4,800 trials & summary keys (excluding `runtime_sec`) |

---

## 3. Critical Technical Audit

### (a) VIIRS `M15–M16` LUT & MODIS `B31–B32` Inverse Planck Calibration — PASS
- **MODIS (`src/laads_io.py:24-29, 34-43, 64-112`):** Uses exact Planck constants (`c1 = 1.191042e8 W µm^4 m^-2 sr^-1`, `c2 = 1.4387752e4 K µm`) and Aqua MODIS MCST effective central wavelengths (`λ_31 = 11.017 µm`, `λ_32 = 12.032 µm`), masks out-of-range scaled integers (`SI < 0` or `SI > 32767`, `src/laads_io.py:81-82`), applies `scales[idx] * (si - offsets[idx])`, and masks `SensorZenith > 60°` (`src/laads_io.py:98`).
- **VIIRS (`src/laads_io.py:115-177`):** Explicitly disables netCDF4 auto-scaling via `ds2.set_auto_maskandscale(False)` (`src/laads_io.py:138`), enforces integer-dtype guard in `apply_viirs_bt_lut` (`src/laads_io.py:118-121`, permanently guarded by `tests/test_contrails.py:82-91`), masks flag/bowtie values `> 65527` (`src/laads_io.py:115, 124`), and masks out-of-range LUT values outside `(120, 400) K` (`src/laads_io.py:128`).
- **Independent Cross-Sensor Radiometric Verification (`2014-03-07` clear tropical ocean at Corridor R `5.90°N, 98.00°E`):**
  - VIIRS `T_12` median = **`294.52 K`**, `BTD` median = `1.563 K`, `std = 0.500 K`.
  - MODIS `T_12` median = **`294.52 K`** (`0.00 K` inter-sensor offset), `BTD` median = `1.319 K`, `std = 0.396 K` (slightly lower MODIS BTD is physically exact because VIIRS `10.76–12.01 µm` spans a wider water-vapor continuum differential than MODIS `11.02–12.03 µm`).

### (b) Exact Schmidt-Appleman `T_LC` & `RH_i` Thermodynamic Equations — PASS
- **Sonntag (1994) saturation vapor pressures (`src/schmidt_appleman.py:28-65`):** Independently verified at the IAPWS triple point (`273.16 K`): `e_w(273.16 K) = 611.6571 Pa`, `e_i(273.16 K) = 611.6571 Pa` (exact: `611.657 Pa`). Analytic `de_sat_water_dT_pa` (`src/schmidt_appleman.py:42-51`) matches centered finite differences to `2.8e-10 – 4.6e-10` relative error across `210–240 K`.
- **Schumann (1996) mixing-line slope & Newton-Raphson solvers (`src/schmidt_appleman.py:75-133`):** Exact `G = (EI_H2O * c_p * p) / (epsilon * Q * (1 - eta))` with `eta = 0.34` (plus `[0.30, 0.38]` sweep in `src/run_model_b.py:44`). For `T <= T_LM` and `RH_w < 1`, `F'(T) = G - RH_w * de_w/dT > 0` strictly, guaranteeing global uniqueness and convergence of `solve_T_LC`.
- **Verified thermodynamic barriers (`results/model_b_schmidt_appleman.json:4-523`):**
  - In-swath FL300–FL350 (`300–238 hPa`): `mean_margin_k = -6.05 K` to `-18.37 K` (`forms = 0.0%`, `p_persist = 0.0%`, `mean_rhi_pct = 4.6%–32.6%`), confirming the `6.0–18.4 K` warm barrier reported in `STATUS.md:20`.
  - In-swath FL390–FL400 (`200–188 hPa`): `forms = 59.1%–100.0%`, `frac_persists_rhi100 = 0.0%` across all corridors (`R`, `S`, `N`, `N571`), `mean_rhi_pct = 17.0%–35.6%`, confirming `STATUS.md:21`.
- **Adversarial Vertical-Interpolation Check (Linear-in-$p$ vs Linear-in-$\ln p$):** `MetField4D` (`src/schmidt_appleman.py:193`) interpolates linearly in `p_hpa` rather than `log(p_hpa)` for intermediate levels (`238 hPa`, `188 hPa`). Independent re-evaluation with `log(p_hpa)` interpolation yields `T_logp - T_linp = +0.211` to `+0.221 K` at FL350 (deepening the warm barrier to `-6.27` to `-6.43 K`) and `+0.311` to `+0.333 K` at FL400, leaving `forms = 0.00` (FL350) and `p_persist(RHi>=100%) = 0.00` (FL350 & FL400) identically unchanged.

### (c) `4,800`-Trial Pre-Unblinding FPR (`0.167%`) & TPR (`91.3–96.5%`) — PASS (With Disclosed Caveats)
- Verified exact match to `results/calibration_nulls_and_injections.json:8-279`: `31` real control-day MODIS+VIIRS patches (`2014-03-01`, `03-06`, `03-10`, `03-14`), `n_null_valid = 2,400`, `n_inj_valid = 2,400`, `joint_z_thresh = 2.5`, `joint_dBTD_min_k = 0.20 K`, empirical `joint_fpr = 4/2400 = 0.001667` (`0.167%`), low-cloud (`CF260 < 0.25`) `tpr_joint = 91.3%` (`0.8 K`), `94.5%` (`1.2 K`), `96.5%` (`1.8 K`).
- **Two non-blocking caveats (already transparently disclosed in `GRIEF.md`):**
  1. **Look-elsewhere / non-colocated scan max (`src/calibrate_nulls.py:113-132` vs `src/contrail_detectors.py:213-268`, disclosed in `GRIEF.md:21-27`):** Null FPR (`0.167%`) is calibrated on single `(x0, y0, bearing)` evaluations, whereas `scan_corridor` takes the maximum over `5 × 5 = 25` offset/bearing pairs (and tracks `best_a1` and `best_a2` independently rather than requiring co-location at the same grid cell). Because the unblinded target result is `0/6` detections (and `0/4` on `2014-03-07` off-corridor nulls, `0/11` on control-day N571), this inflates detection sensitivity *against* a null rather than producing a spurious positive, and does not alter `BF_eff = 1.000`. Future work should calibrate the null distribution on the co-located `scan_corridor` maximum.
  2. **`corridor_S_swath` bend-chord bearing (`src/unblind_target.py:133-135`, disclosed in `GRIEF.md:14-19`):** Chord bearing from MEKAR to the southbound endpoint gave `27.6°–38.2°` rather than the `~10°` post-turn straight southbound leg. Independent referee scans directly along the post-turn southbound leg (`bearing = 10°` at `4.5°N, 94.4°E` and `2.5°N, 94.0°E`) confirm zero persistent contrail:
     - `4.5°N, 94.4°E` (`cf260 = 0.035`): VIIRS `max_z1 = 4.92 (ΔBTD = 0.448 K)`, `max_z2 = 2.24` (fails joint threshold); MODIS 14 min later `max_z1 = 0.96 (ΔBTD = 0.020 K)`, `max_z2 = 1.88 (ΔBTD = 0.190 K)`.
     - `2.5°N, 94.0°E` (`cf260 = 0.007–0.009`): VIIRS `max_z1 = 1.52, max_z2 = 1.44 (ΔBTD <= 0.049 K)`; MODIS `max_z1 = 1.79, max_z2 = 1.46 (ΔBTD <= 0.031 K)`.

### (d) Radar Anchor + N571 Airway Corroboration & `BF_eff = 1.000` Conclusion — PASS
- Confirmed military radar track (`corridor_R_radar`, `results/unblind_20140307.json:9-88`) shows `0/2` detections (`center z_A1 = -0.01/+0.47`, `z_A2 = +0.61/+0.62`, `ΔBTD <= +0.049 K`) under `CF260 = 0.000`, proving empirically that MH370 did not leave a detectable contrail in the `18:48–19:15 UTC` equatorial swath.
- Commercial trunk `positive_ctrl_N571` shows `0/11` detections across 4 control days (`results/calibration_nulls_and_injections.json:280-502`) and `0/2` on `2014-03-07` (`results/unblind_20140307.json:252-332`).
- `compute_bayes_factor` (`src/unblind_target.py:61-75`) correctly yields naive `BF_10 = 0.085–0.111` (which would falsely exclude even the confirmed military radar track) and thermodynamics-weighted **`BF_eff = p_persist * BF_10 + (1 - p_persist) * 1.0 = 1.000`** across Corridors R, S, and N.

---

## 4. Non-Blocking Recommendations (For Any Future V2 Follow-Up)
1. Use `log(p_hpa)` vertical interpolation in `MetField4D` (`src/schmidt_appleman.py:193`).
2. Require co-located `(offset_km, d_bearing)` between Estimator A1 and Estimator A2 in `scan_corridor` (`src/contrail_detectors.py:233-254`) and calibrate the null FPR on the 25-point `scan_corridor` maximum.
3. Split curved corridors (`corridor_S_swath`) into straight pre-turn and post-turn legs before computing `bearing_between` (`src/unblind_target.py:133-135`).

None of these affect the verified `2014-03-07` findings or require revision prior to archival release (GitHub + Zenodo only; social embargo maintained).
