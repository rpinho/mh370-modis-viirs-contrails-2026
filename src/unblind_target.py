"""Frozen Unblinding Script for 2014-03-07 Target Granules (Model A + Model B + Model C).

DO NOT RUN UNTIL:
  1. FREEZE.md is committed to git.
  2. pytest passes 100%.
  3. >= 4,000 control-day null & planted-contrail calibration trials pass.
"""
from __future__ import annotations

import json
import math
import os
import sys
from typing import Dict, List

import numpy as np

from contrail_detectors import (
    mannstein_score_segment,
    preprocess_btd_patch,
    radon_score_segment,
    scan_corridor,
)
from laads_io import (
    pair_granules_in_dir,
    read_modis_granule,
    read_viirs_granule,
    reproject_swaths_to_patch,
)


def bearing_between(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    """True bearing [0, 180) deg between two points."""
    dy = lat2 - lat1
    dx = (lon2 - lon1) * math.cos(math.radians(0.5 * (lat1 + lat2)))
    ang = math.degrees(math.atan2(dx, dy)) % 180.0
    return float(ang)


def lookup_tpr(cal: Dict, cf260: float, age_min: float, amp_k: float = 0.8) -> float:
    """Interpolate calibrated joint TPR for given cloud fraction and contrail age."""
    if cf260 < 0.25:
        cb = "low_cf_0_25"
    elif cf260 < 0.60:
        cb = "mid_cf_25_60"
    else:
        cb = "high_cf_60_100"
    k_cf = f"dBTD={amp_k:.1f}K_{cb}"
    tpr_cf = cal["tpr_by_amp_cf"].get(k_cf, {}).get("tpr_joint", 0.5)

    # Nearest age bin
    ages = [15, 30, 60, 90]
    nearest_age = min(ages, key=lambda a: abs(a - age_min))
    k_age = f"dBTD={amp_k:.1f}K_age={nearest_age}m"
    tpr_age = cal["tpr_by_amp_age"].get(k_age, {}).get("tpr_joint", 0.5)

    # Geometric mean of CF-conditioned and age-conditioned TPR (conservative)
    return float(math.sqrt(max(tpr_cf, 1e-4) * max(tpr_age, 1e-4)))


def compute_bayes_factor(
    detected: bool,
    tpr: float,
    fpr: float,
    p_persist: float,
) -> Dict[str, float]:
    """Compute Model C Bayes factors BF_10 (if persistent contrail) and BF_eff (thermodynamics-weighted)."""
    fpr_safe = max(fpr, 1e-4)
    tpr_safe = float(np.clip(tpr, 1e-4, 0.999))
    if detected:
        bf_10 = tpr_safe / fpr_safe
    else:
        bf_10 = (1.0 - tpr_safe) / (1.0 - fpr_safe)
    bf_eff = p_persist * bf_10 + (1.0 - p_persist) * 1.0
    return {"BF_10_given_persistent": float(bf_10), "BF_eff_thermo_weighted": float(bf_eff)}


def run_unblind(
    laads_root: str,
    model_b_json: str,
    cal_json: str,
    out_json: str,
) -> Dict:
    with open(model_b_json) as f:
        mb = json.load(f)
    with open(cal_json) as f:
        cal = json.load(f)

    z_thresh = float(cal["null_summary"]["joint_z_thresh"])
    db_min = float(cal["null_summary"]["joint_dBTD_min_k"])
    fpr = float(cal["null_summary"]["joint_fpr"])

    day_dir = os.path.join(laads_root, "2014-03-07")
    pairs = pair_granules_in_dir(day_dir)

    swaths_by_sensor = {}
    for sensor in ["VIIRS", "MODIS"]:
        sws = []
        for p02, p03 in pairs[sensor]:
            sw = read_modis_granule(p02, p03) if sensor == "MODIS" else read_viirs_granule(p02, p03)
            sws.append(sw)
        swaths_by_sensor[sensor] = sws
        print(f"Loaded {len(sws)} {sensor} granules for 2014-03-07.")

    corridors = [
        ("corridor_R_radar", "Confirmed Military Radar (Penang->MEKAR)"),
        ("corridor_S_swath", "Southern FMT Corridor (in-swath 18:22-19:15Z)"),
        ("corridor_N_swath", "Northern Andaman Corridor (in-swath 18:22-19:15Z)"),
        ("positive_ctrl_N571", "Positive Control Commercial Airway N571/P628"),
    ]

    # Also evaluate 2 off-corridor ocean null controls on 2014-03-07
    off_corridor_nulls = [
        ("null_ctrl_SIO_west", -16.0, 86.0, 45.0),
        ("null_ctrl_SIO_central", -22.0, 94.0, 135.0),
    ]

    corridor_results = {}
    for cname, desc in corridors:
        corridor_results[cname] = {"description": desc, "sensors": {}}
        # Nominal FL350 thermodynamic persistence from Model B (use RHi>=90% moderate & RHi>=100% strict)
        fl350 = mb["ncep2_nominal_eta034"][cname]["FL350_238hPa"]
        fl390 = mb["ncep2_nominal_eta034"][cname]["FL390_200hPa"]
        p_persist_strict = float(fl350["frac_persists_rhi100"])
        p_persist_mod = float(fl350["frac_persists_rhi90"])

        for sensor, obs_label in [("VIIRS", "VIIRS_1854Z"), ("MODIS", "MODIS_1908Z")]:
            adv = mb["advected_swath_tracks"][cname].get(obs_label)
            if not adv:
                continue
            lat0 = float(adv["mid_lat_adv"])
            lon0 = float(adv["mid_lon_adv"])
            bearing = bearing_between(
                adv["start_lat_adv"], adv["start_lon_adv"], adv["end_lat_adv"], adv["end_lon_adv"]
            )
            age_min = float(adv["mid_dt_min"])

            patch = reproject_swaths_to_patch(swaths_by_sensor[sensor], lat0, lon0, half_size_km=150.0, pixel_km=1.0)
            sc = scan_corridor(patch["btd"], patch["coords_km"], 0.0, 0.0, nominal_bearing_deg=bearing, length_km=60.0)

            det_center = bool(
                (sc["center_z_A1"] >= z_thresh)
                and (sc["center_z_A2"] >= z_thresh)
                and (sc["center_delta_btd_A1"] >= db_min)
                and (sc["center_delta_btd_A2"] >= db_min)
            )
            det_scan = bool(
                (sc["scan_max_z_A1"] >= z_thresh)
                and (sc["scan_max_z_A2"] >= z_thresh)
                and (sc["scan_max_delta_btd_A1"] >= db_min)
                and (sc["scan_max_delta_btd_A2"] >= db_min)
            )

            cf260 = float(patch["cloud_frac_260"])
            cf235 = float(patch["cloud_frac_235"])
            tpr_08 = lookup_tpr(cal, cf260, age_min, amp_k=0.8) if np.isfinite(cf260) else 0.0
            tpr_12 = lookup_tpr(cal, cf260, age_min, amp_k=1.2) if np.isfinite(cf260) else 0.0
            bf_strict = compute_bayes_factor(det_scan, tpr_08, fpr, p_persist_strict)
            bf_mod = compute_bayes_factor(det_scan, tpr_08, fpr, p_persist_mod)

            # Also compute rotated orthogonal (+90 deg) same-patch null control
            orth_bearing = (bearing + 90.0) % 180.0
            btd_hp, _ = preprocess_btd_patch(patch["btd"])
            orth_a1 = mannstein_score_segment(btd_hp, patch["coords_km"], 0.0, 0.0, orth_bearing, length_km=60.0)
            orth_a2 = radon_score_segment(patch["btd"], patch["coords_km"], 0.0, 0.0, orth_bearing, length_km=60.0)

            corridor_results[cname]["sensors"][sensor] = {
                "advected_center_lat": round(lat0, 3),
                "advected_center_lon": round(lon0, 3),
                "advected_bearing_deg": round(bearing, 1),
                "mean_contrail_age_min": round(age_min, 1),
                "valid_frac": round(float(patch["valid_frac"]), 3),
                "cloud_frac_260": round(cf260, 3) if np.isfinite(cf260) else None,
                "cloud_frac_235": round(cf235, 3) if np.isfinite(cf235) else None,
                "fl350_p_persist_rhi100": round(p_persist_strict, 3),
                "fl350_p_persist_rhi90": round(p_persist_mod, 3),
                "fl390_p_persist_rhi100": round(float(fl390["frac_persists_rhi100"]), 3),
                "calibrated_tpr_dBTD08": round(tpr_08, 3),
                "calibrated_tpr_dBTD12": round(tpr_12, 3),
                "detected_center": det_center,
                "detected_scan": det_scan,
                "bf_strict_rhi100": bf_strict,
                "bf_mod_rhi90": bf_mod,
                "orthogonal_ctrl_z_A1": round(float(orth_a1["z_A1"]), 3),
                "orthogonal_ctrl_z_A2": round(float(orth_a2["z_A2"]), 3),
                **{k: (round(float(v), 4) if isinstance(v, float) and np.isfinite(v) else v) for k, v in sc.items()},
            }

    off_null_res = {}
    for nname, lat0, lon0, bearing in off_corridor_nulls:
        off_null_res[nname] = {}
        for sensor in ["VIIRS", "MODIS"]:
            patch = reproject_swaths_to_patch(swaths_by_sensor[sensor], lat0, lon0, half_size_km=150.0, pixel_km=1.0)
            sc = scan_corridor(patch["btd"], patch["coords_km"], 0.0, 0.0, nominal_bearing_deg=bearing, length_km=60.0)
            det_scan = bool(
                (sc["scan_max_z_A1"] >= z_thresh)
                and (sc["scan_max_z_A2"] >= z_thresh)
                and (sc["scan_max_delta_btd_A1"] >= db_min)
                and (sc["scan_max_delta_btd_A2"] >= db_min)
            )
            off_null_res[nname][sensor] = {
                "lat0": lat0,
                "lon0": lon0,
                "valid_frac": round(float(patch["valid_frac"]), 3),
                "cloud_frac_260": round(float(patch["cloud_frac_260"]), 3),
                "detected_scan": det_scan,
                "scan_max_z_A1": round(float(sc["scan_max_z_A1"]), 3),
                "scan_max_z_A2": round(float(sc["scan_max_z_A2"]), 3),
                "scan_max_delta_btd_A1": round(float(sc["scan_max_delta_btd_A1"]), 3),
                "scan_max_delta_btd_A2": round(float(sc["scan_max_delta_btd_A2"]), 3),
            }

    out = {
        "target_date": "2014-03-07",
        "thresholds": {"joint_z_thresh": z_thresh, "joint_dBTD_min_k": db_min, "calibrated_fpr": fpr},
        "corridors": corridor_results,
        "off_corridor_nulls_20140307": off_null_res,
    }
    os.makedirs(os.path.dirname(out_json), exist_ok=True)
    with open(out_json, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Unblinding complete -> {out_json}")
    return out


if __name__ == "__main__":
    laads_root = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("LAADS_ROOT", "data/laads")
    mb_json = sys.argv[2] if len(sys.argv) > 2 else "results/model_b_schmidt_appleman.json"
    cal_json = sys.argv[3] if len(sys.argv) > 3 else "results/calibration_nulls_and_injections.json"
    out_j = sys.argv[4] if len(sys.argv) > 4 else "results/unblind_20140307.json"
    run_unblind(laads_root, mb_json, cal_json, out_j)
