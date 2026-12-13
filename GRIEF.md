# GRIEF.md — Harsh Referee Critique & Self-Attack

This document attacks our own result as the harshest possible referee.

---

## Critique 1: "You used 2.5° NCEP-DOE Reanalysis 2 for Model B — couldn't a narrow mesoscale ice-supersaturated region (ISSR) have existed along MH370's path and formed a contrail anyway?"
- **Attack:** Reanalysis humidity at `2.5° × 2.5°` resolution is notoriously smooth and dry-biased in the upper troposphere (typically underestimating peak `RH_i` by `10%–25%`).
- **Response / Disclosure:**
  1. At **FL300–FL350 (`300–238 hPa`)** — MH370's nominal cruise band — the failure is **NOT** humidity-limited; it is **temperature-limited by `6.0–18.4 K`** (`T_amb = 228.4–242.9 K` vs `T_LC = 222.5–224.5 K`). Even if a mesoscale pocket were `100%` saturated with respect to *liquid water* (`RH_w = 100%`), `T_LM(238 hPa) = 232.6 K` is barely above ambient and requires impossible liquid-water supersaturation in clear tropical air (`CF260 = 0.00`). Moreover, NCEP1 and NCEP2 agree on temperature to within `0.5 K`.
  2. At **FL390–FL400 (`200–188 hPa`)**, `T_amb < T_LC` IS satisfied (`forms = 59%–100%`), so a narrow subgrid ISSR could in principle support localized persistence if `RH_i` spiked from `~25%–60%` to `> 100%`. However, the **empirical observation** on `2014-03-07` shows **0 detections** on Corridor R, Corridor S, Corridor N, AND on the busy commercial trunk N571/P628 (`0/11` control-day passes, `0/2` target-day passes), consistent with genuinely dry tropical upper-tropospheric air.
  3. **Honest limit:** Our satellite null does exclude a *bright, widespread* (`ΔBTD >= 0.8 K`, `L >= 60 km`) persistent contrail inside the 18:48–19:15 UTC clear-sky swath (`TPR = 89%–92%`, `BF_10 = 0.085–0.111`), which would rule out a hypothetical FL400+ climb through a strong ISSR — but it **cannot** rule out normal FL340–FL350 cruise on either corridor (`BF_eff = 1.000`).

## Critique 2: "Your `corridor_S_swath` bearing (`27.6°–38.2°`) was a chord across the FMT turn bend — did you miss a straight post-turn southbound contrail (`~190°` / `10°`)?"
- **Attack:** `unblind_target.py` computed the corridor bearing from `start_adv` (MEKAR `6.56°N, 96.35°E`) to `end_adv` (`3.80°N, 94.25°E`), yielding `27.6°–38.2°` instead of the `~10°` post-turn southbound leg (`18:34–19:15Z`), and `scan_corridor` only scanned `±10°` around that chord.
- **Response / Disclosure:** This is a genuine geometric limitation of our pre-registered chord bearing for the curved FMT turn segment (`18:22–19:15Z`). However:
  1. Model B shows `forms = 0%` at FL300–FL350 and `p_persist(RHi>=100%) = 0%` at FL300–FL400 along the entire `18:22–19:15Z` Southern swath regardless of bearing.
  2. Our unblinded `2014-03-07` `corridor_S_swath` patch (`300 km × 300 km` centered at `5.0°–6.0°N, 94.5°E`) is `96.5%–100%` clear ocean (`CF260 = 0.000–0.035`), and even the orthogonal (`+90°`) and center scores are pure noise (`z1 = -1.59 to +1.46`, `|ΔBTD| <= 0.017 K`).
  3. We disclose this bend-chord caveat transparently rather than post-hoc re-tuning `unblind_target.py` after unblinding.

## Critique 3: "Wait — on `2014-03-07` MODIS `positive_ctrl_N571`, `scan_max_z_A2 = +9.00` with `ΔBTD = +0.180 K` at `off = -20 km`! And `null_ctrl_SIO_central` MODIS had `scan_max_z_A2 = +4.39` with `ΔBTD = +0.196 K`! Why didn't your calibration catch that?"
- **Attack:** Your 2,400 null trials evaluated a *single* `(x0, y0, bearing)` per trial (`FPR = 0.167%`), whereas `scan_corridor` takes the maximum over a `5 × 5 = 25`-point grid (`±20 km`, `±10°`) — introducing a look-elsewhere / multiple-testing factor of up to `~10–25×`!
- **Response / Disclosure:** Valid statistical critique! Taking the maximum over 25 correlated grid points inflates single-point `z` values by `~1.5–2.0 σ` (and can bump single-sensor `z_A2` to `~4–5` on weak ocean/coastline BTD gradients, as seen in `null_ctrl_SIO_central` MODIS `z_A2 = +4.39`, `ΔBTD = +0.196 K`).
  - Notice two critical safeguards that held up anyway:
    1. Requiring **both** Estimator A1 (`z_A1 >= 2.5`) **and** Estimator A2 (`z_A2 >= 2.5`) **and** physical contrast `ΔBTD >= 0.20 K` produced **`0/4` false positives** on the `2014-03-07` off-corridor nulls and **`0/11`** on control-day N571.
    2. For MODIS `positive_ctrl_N571` (`z1 = +3.06, z2 = +9.00, ΔBTD = +0.144–0.180 K` at `-20 km` offset near `7.06°N, 96.94°E`), VIIRS 14 minutes earlier at the same corridor showed only `z1 = +2.21, ΔBTD = +0.067 K` — ruling out a persistent bright contrail and pointing to a weak sensor/cloud-edge or faint FL400+ jet signature just below the `0.20 K` floor.
  - Future work should calibrate the null distribution on the full `scan_corridor` maximum rather than single-point draws.

## Critique 4: "What about later overpasses (`20:00–00:30 UTC`) over the Southern Indian Ocean (`15°S–35°S`) or Tibet/Kazakhstan (`25°N–42°N`), where Model B DOES predict persistent contrails (`p100 = 13%–15%` at FL390–400 South, `6.7%` at FL300–350 North)?"
- **Attack:** Your LAADS granules only cover `18:48–19:15 UTC` (Aqua MODIS + Suomi NPP VIIRS ascending/descending equatorial pass). By the time MH370 reached the colder mid-latitude persistent-contrail zones (`20:30–00:19 UTC`), Aqua and Suomi NPP had already orbited away!
- **Response / Disclosure:** **Completely true and a central finding of this work!** The polar-orbiting 1 km/750 m MODIS & VIIRS night overpasses (`18:48–19:15 UTC`) occurred **while MH370 was still in the warm, dry tropical atmosphere (`0°N–10°N`)** where contrails cannot form at FL300–FL350. The persistent-contrail zones identified by Model B (`corridor_S_full` south of `15°S` at FL390–400; `corridor_N_full` north of `25°N` at FL300–390) were traversed **between `20:30` and `00:19 UTC`**, when only geostationary imagery (MTSAT-2 / FY-2E / Meteosat-7 at coarser 4–5 km IR resolution) or morning Terra MODIS (`~03:00–05:00 UTC`, 3–7 hours later) were overhead.

## Critique 5: "Could a contrail have been narrower than 1 km and diluted below `0.20 K` in 1 km MODIS / 750 m VIIRS pixels?"
- **Attack:** Fresh contrails (`age < 10 min`) can be `0.2–0.8 km` wide, suffering sub-pixel beam dilution in 1 km MODIS pixels.
- **Response / Disclosure:** Partly true for `age < 10 min`, which is why our `inject_aged_contrail` model uses realistic `FWHM(dt) = sqrt(2.0^2 + (0.04*dt)^2)` (`2.1–3.1 km` at `age = 17–60 min`) and shows `TPR < 3%` for weak `ΔBTD_0 = 0.3 K` contrails, rising to `89%–92%` for standard `ΔBTD_0 >= 0.8 K` persistent contrails. Again, this only affects altitudes where a contrail can physically form (`>= FL390`), not FL300–FL350 where `T_amb > T_LC` by `6–18 K`.
