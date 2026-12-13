# LAUNCH_FACTS.md — MH370 MODIS/VIIRS Contrail & Schmidt-Appleman Audit (2026)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

## Publication & Provenance
- **Repository:** https://github.com/rpinho/mh370-modis-viirs-contrails-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25165221 (Concept DOI: `10.5281/zenodo.25165220`; Record: https://zenodo.org/records/25165221)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1 `VERDICT: ACCEPT`) performed by AI agents; all three pipeline stages reproduced byte-for-byte / bit-for-bit from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R1 **`VERDICT: ACCEPT`** (`5/5` pytest passed; `Model B` and `2014-03-07` unblinding byte-for-byte exact; `4,800`-trial `Model C` calibration bit-for-bit exact — see [`REFEREE_R1.md`](REFEREE_R1.md)).
- **License:** CC-BY-4.0 (`LICENSE`).

## Verified R1 Headline Numbers

### 1. Verdict
- **VERDICT: PHYSICALLY UNINFORMATIVE NULL (`BF_eff = 1.000`).**
- Non-detection of contrails in the `2014-03-07 18:48–19:15 UTC` Suomi NPP VIIRS and Aqua MODIS passes **cannot rule out either the Southern or Northern corridor**.

### 2. Primary Real Data Sources
- **NASA LAADS L1B Granules (`2014-03-07`, DOY `2014066`, 6 paired granules):**
  - Suomi NPP VIIRS `VNP02MOD/VNP03MOD` (`18:48`, `18:54`, `19:00 UTC`, 750 m, `M15–M16` split-window `10.76–12.01 µm` via raw uint16 LUT).
  - Aqua MODIS `MYD021KM/MYD03` (`19:05`, `19:10`, `19:15 UTC`, 1 km, `B31–B32` split-window `11.017–12.032 µm` via exact inverse Planck).
- **Control Days (`4` days, `31` valid MODIS+VIIRS patches):** `2014-03-01`, `2014-03-06`, `2014-03-10`, `2014-03-14`.
- **Meteorology (NOAA PSL OPeNDAP):** NCEP-DOE Reanalysis 2 (`air`, `rhum`, `uwnd`, `vwnd`, `400–150 hPa`, `2014-03-07T12Z–08T06Z`) + NCEP-R1 cross-check at `400, 300 hPa` (`|ΔT| <= 0.6 K`).

### 3. Pre-Unblinding Model C Calibration (`4,800` Trials)
- **Empirical FPR (`2,400` null trials):** **`0.167%`** (`4 / 2,400`) at the frozen joint threshold (`z_A1 >= 2.5` & `z_A2 >= 2.5` & `ΔBTD >= 0.20 K`).
- **Clear-Sky Injection-Recovery TPR (`2,400` planted contrails, `CF260 < 0.25`):** **`91.3%`** (`0.8 K`), **`94.5%`** (`1.2 K`), **`96.5%`** (`1.8 K`).
- **Commercial Airway Control (`N571/P628`):** **`0/11`** detections on control days despite `CF260 = 0.00`.

### 4. Unblinded `2014-03-07` Observations & Exact Schmidt-Appleman Thermodynamics
- **Clear Skies & Zero Detections (`0/6` target corridor passes):** `CF260 <= 0.035` (`0.000–0.035`) across all corridors, with `0` contrails detected on:
  - **Corridor R** (confirmed military radar track Penang → MEKAR): `0/2` (`center z_A1 = -0.01/+0.47`, `z_A2 = +0.61/+0.62`, `ΔBTD <= +0.04 K`),
  - **Corridor S** (Southern FMT corridor): `0/2` (`ΔBTD <= +0.02 K`),
  - **Corridor N** (Northern Andaman corridor): `0/2` (`ΔBTD <= +0.04 K`),
  - **Commercial Airway N571/P628** on `2014-03-07`: `0/2`,
  - **Off-corridor null controls**: `0/4`.
- **Exact Schmidt-Appleman Proof (Model B on NCEP-R2/R1):**
  - **FL300–FL350 (`300–238 hPa`):** **`6.0–18.4 K` too warm** to form a contrail (`T = 228.4–242.9 K` vs `T_LC = 222.3–224.5 K`, **`forms = 0.0%`**; `RH_i = 4.6%–32.6%`).
  - **FL390–FL400 (`200–188 hPa`):** Short-lived formation possible (`forms = 59.1%–100.0%`), but **`0.0%` ice supersaturation** (`p_persist(RHi >= 100%) = 0.0%`, `mean RHi = 17.0%–35.6%`).
- **Thermodynamics-Weighted Bayes Factor:**
  - Naive (`p_persist = 1.0`): `BF_10 = 0.085–0.111` (falsely excludes even the confirmed military radar track).
  - Exact thermodynamics-weighted (`p_persist = 0.00`): **`BF_eff = 1.000`** for Corridors R, S, and N.
