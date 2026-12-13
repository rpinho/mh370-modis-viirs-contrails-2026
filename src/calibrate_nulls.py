"""Model C Pre-Unblinding Calibration: >=4,800 Null & Planted-Contrail Trials on Control Days.

STRICT BLINDING: Uses ONLY control days (2014-03-01, 2014-03-06, 2014-03-10, 2014-03-14).
NEVER touches 2014-03-07!
"""
from __future__ import annotations

import json
import os
import sys
import time
from typing import Dict, List

import numpy as np

from contrail_detectors import (
    inject_aged_contrail,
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

CONTROL_DAYS = ["2014-03-01", "2014-03-06", "2014-03-10", "2014-03-14"]

# Diverse ocean/cloud patch centers across the Indo-Malacca-Andaman domain
PATCH_CENTERS = [
    ("malacca_andaman", 6.0, 97.5),
    ("andaman_north", 9.0, 93.0),
    ("sumatra_west", 2.5, 94.0),
    ("equatorial_io", -3.0, 92.0),
    ("sio_subtrop", -14.0, 90.0),
    ("bay_of_bengal", 12.0, 91.0),
]


def load_control_patches(laads_root: str) -> List[Dict]:
    """Load real MODIS and VIIRS 1km patches from control days."""
    patches = []
    for day in CONTROL_DAYS:
        day_dir = os.path.join(laads_root, day)
        if not os.path.isdir(day_dir):
            continue
        pairs = pair_granules_in_dir(day_dir)
        for sensor in ["MODIS", "VIIRS"]:
            granule_pairs = pairs[sensor]
            if not granule_pairs:
                continue
            swaths = []
            for p02, p03 in granule_pairs:
                try:
                    sw = read_modis_granule(p02, p03) if sensor == "MODIS" else read_viirs_granule(p02, p03)
                    swaths.append(sw)
                except Exception as exc:
                    print(f"[WARN] Failed reading {p02}: {exc}", file=sys.stderr)
            if not swaths:
                continue
            for name, lat0, lon0 in PATCH_CENTERS:
                patch = reproject_swaths_to_patch(swaths, lat0, lon0, half_size_km=150.0, pixel_km=1.0)
                if patch["valid_frac"] >= 0.70 and np.isfinite(patch["cloud_frac_260"]):
                    btd_hp, _ = preprocess_btd_patch(patch["btd"])
                    patches.append(
                        {
                            "day": day,
                            "sensor": sensor,
                            "region": name,
                            "lat0": lat0,
                            "lon0": lon0,
                            "btd": patch["btd"],
                            "btd_hp": btd_hp,
                            "t12": patch["t12"],
                            "coords_km": patch["coords_km"],
                            "valid_frac": patch["valid_frac"],
                            "cf260": patch["cloud_frac_260"],
                            "cf235": patch["cloud_frac_235"],
                        }
                    )
    return patches


def cf_bin(cf: float) -> str:
    if cf < 0.25:
        return "low_cf_0_25"
    if cf < 0.60:
        return "mid_cf_25_60"
    return "high_cf_60_100"


def run_calibration(
    laads_root: str,
    out_json: str,
    n_null_trials: int = 2400,
    n_inj_trials: int = 2400,
    seed: int = 20140307,
) -> Dict:
    t0 = time.time()
    rng = np.random.default_rng(seed)
    patches = load_control_patches(laads_root)
    print(f"Loaded {len(patches)} valid real control-day patches (MODIS + VIIRS).")
    if len(patches) < 4:
        raise RuntimeError(f"Too few control patches loaded: {len(patches)}")

    # ------------------------------------------------------------------
    # 1. Off-corridor NULL trials (n = 2,400)
    # ------------------------------------------------------------------
    null_records = []
    for i in range(n_null_trials):
        p = patches[int(rng.integers(0, len(patches)))]
        x0 = float(rng.uniform(-75.0, 75.0))
        y0 = float(rng.uniform(-75.0, 75.0))
        bearing = float(rng.uniform(0.0, 180.0))

        r1 = mannstein_score_segment(p["btd_hp"], p["coords_km"], x0, y0, bearing, length_km=60.0)
        r2 = radon_score_segment(p["btd"], p["coords_km"], x0, y0, bearing, length_km=60.0)
        if np.isfinite(r1["z_A1"]) and np.isfinite(r2["z_A2"]):
            null_records.append(
                {
                    "sensor": p["sensor"],
                    "cf260": p["cf260"],
                    "cf_bin": cf_bin(p["cf260"]),
                    "z_A1": r1["z_A1"],
                    "dBTD_A1": r1["delta_btd_A1"],
                    "z_A2": r2["z_A2"],
                    "dBTD_A2": r2["delta_btd_A2"],
                }
            )

    # Calibrate thresholds targeting FPR <= 0.005 (0.5%)
    z1_null = np.array([r["z_A1"] for r in null_records])
    z2_null = np.array([r["z_A2"] for r in null_records])
    db1_null = np.array([r["dBTD_A1"] for r in null_records])
    db2_null = np.array([r["dBTD_A2"] for r in null_records])

    z1_thresh = float(np.quantile(z1_null, 0.995))
    z2_thresh = float(np.quantile(z2_null, 0.995))

    # Joint detection criterion: BOTH A1 and A2 exceed threshold AND raw dBTD >= 0.20 K
    # Also compute a clean joint threshold (z1 >= 3.0 & z2 >= 3.0 & dBTD >= 0.20 K)
    def is_detected_joint(z1, z2, db1, db2, t1=3.0, t2=3.0, db_min=0.20):
        return (z1 >= t1) & (z2 >= t2) & (db1 >= db_min) & (db2 >= db_min)

    # Tune (t1, t2) on null so joint FPR <= 0.005
    best_t = 3.0
    for cand_t in [2.5, 2.75, 3.0, 3.25, 3.5, 3.75, 4.0, 4.5, 5.0]:
        fpr_c = float(np.mean(is_detected_joint(z1_null, z2_null, db1_null, db2_null, cand_t, cand_t, 0.20)))
        if fpr_c <= 0.005:
            best_t = cand_t
            break
    joint_fpr = float(np.mean(is_detected_joint(z1_null, z2_null, db1_null, db2_null, best_t, best_t, 0.20)))

    # ------------------------------------------------------------------
    # 2. Planted-contrail INJECTION trials (n = 2,400)
    # ------------------------------------------------------------------
    amps = [0.3, 0.5, 0.8, 1.2, 1.8]
    ages = [15.0, 30.0, 60.0, 90.0]
    inj_records = []

    # To keep runtime fast, group injections per patch (only high-pass filter injected strip locally)
    for i in range(n_inj_trials):
        p = patches[int(rng.integers(0, len(patches)))]
        amp = float(amps[i % len(amps)])
        age = float(ages[(i // len(amps)) % len(ages)])
        x0 = float(rng.uniform(-65.0, 65.0))
        y0 = float(rng.uniform(-65.0, 65.0))
        bearing = float(rng.uniform(0.0, 180.0))

        # Inject directly onto a local 150x150 km sub-patch around (x0, y0) for 4x speedup!
        c = p["coords_km"]
        ix0 = int(np.argmin(np.abs(c - x0)))
        iy0 = int(np.argmin(np.abs(c - y0)))
        half_w = 70
        x_lo, x_hi = max(0, ix0 - half_w), min(len(c), ix0 + half_w + 1)
        y_lo, y_hi = max(0, iy0 - half_w), min(len(c), iy0 + half_w + 1)
        sub_btd = p["btd"][y_lo:y_hi, x_lo:x_hi]
        sub_t12 = p["t12"][y_lo:y_hi, x_lo:x_hi]
        sub_cx = c[x_lo:x_hi]
        sub_cy = c[y_lo:y_hi]
        if sub_btd.shape[0] != sub_btd.shape[1] or sub_btd.shape[0] < 120:
            # fallback to centered square
            sz = min(sub_btd.shape[0], sub_btd.shape[1])
            sub_btd = sub_btd[:sz, :sz]
            sub_t12 = sub_t12[:sz, :sz]
            sub_cx = sub_cx[:sz]
            sub_cy = sub_cy[:sz]

        # Shift coordinates to local square centered at 0
        local_coords = np.arange(sub_btd.shape[0], dtype=np.float32) - 0.5 * (sub_btd.shape[0] - 1)
        inj_btd = inject_aged_contrail(
            sub_btd, sub_t12, local_coords, 0.0, 0.0, bearing, delta_btd_0_k=amp, age_min=age, length_km=80.0
        )
        inj_hp, _ = preprocess_btd_patch(inj_btd)
        r1 = mannstein_score_segment(inj_hp, local_coords, 0.0, 0.0, bearing, length_km=60.0)
        r2 = radon_score_segment(inj_btd, local_coords, 0.0, 0.0, bearing, length_km=60.0)

        local_cf260 = float(np.nanmean(sub_t12 < 260.0)) if np.any(np.isfinite(sub_t12)) else float("nan")
        if np.isfinite(r1["z_A1"]) and np.isfinite(r2["z_A2"]) and np.isfinite(local_cf260):
            det_a1 = bool(r1["z_A1"] >= z1_thresh and r1["delta_btd_A1"] >= 0.20)
            det_a2 = bool(r2["z_A2"] >= z2_thresh and r2["delta_btd_A2"] >= 0.20)
            det_joint = bool(is_detected_joint(r1["z_A1"], r2["z_A2"], r1["delta_btd_A1"], r2["delta_btd_A2"], best_t, best_t, 0.20))
            inj_records.append(
                {
                    "sensor": p["sensor"],
                    "amp_k": amp,
                    "age_min": age,
                    "cf260": local_cf260,
                    "cf_bin": cf_bin(local_cf260),
                    "z_A1": r1["z_A1"],
                    "dBTD_A1": r1["delta_btd_A1"],
                    "z_A2": r2["z_A2"],
                    "dBTD_A2": r2["delta_btd_A2"],
                    "det_A1": det_a1,
                    "det_A2": det_a2,
                    "det_joint": det_joint,
                }
            )

    # Summarize TPR by (amp, age) and by (amp, cf_bin)
    tpr_by_amp_age = {}
    for amp in amps:
        for age in ages:
            sub = [r for r in inj_records if r["amp_k"] == amp and r["age_min"] == age]
            if sub:
                tpr_by_amp_age[f"dBTD={amp:.1f}K_age={int(age)}m"] = {
                    "n": len(sub),
                    "tpr_A1": float(np.mean([r["det_A1"] for r in sub])),
                    "tpr_A2": float(np.mean([r["det_A2"] for r in sub])),
                    "tpr_joint": float(np.mean([r["det_joint"] for r in sub])),
                    "mean_z_A1": float(np.mean([r["z_A1"] for r in sub])),
                    "mean_z_A2": float(np.mean([r["z_A2"] for r in sub])),
                }

    tpr_by_amp_cf = {}
    for amp in amps:
        for cb in ["low_cf_0_25", "mid_cf_25_60", "high_cf_60_100"]:
            sub = [r for r in inj_records if r["amp_k"] == amp and r["cf_bin"] == cb]
            if sub:
                tpr_by_amp_cf[f"dBTD={amp:.1f}K_{cb}"] = {
                    "n": len(sub),
                    "tpr_A1": float(np.mean([r["det_A1"] for r in sub])),
                    "tpr_A2": float(np.mean([r["det_A2"] for r in sub])),
                    "tpr_joint": float(np.mean([r["det_joint"] for r in sub])),
                }

    # ------------------------------------------------------------------
    # 3. Positive-Control Commercial Airway N571/P628 on Control Days
    #    (5.5N, 99.5E -> 10.5N, 91.5E, bearing ~302 deg -> 122 deg mod 180)
    # ------------------------------------------------------------------
    pos_ctrl_results = []
    for p in patches:
        if p["region"] in ("malacca_andaman", "andaman_north"):
            sc = scan_corridor(p["btd"], p["coords_km"], 0.0, 0.0, nominal_bearing_deg=122.0, length_km=60.0)
            det = bool(
                is_detected_joint(
                    sc["scan_max_z_A1"],
                    sc["scan_max_z_A2"],
                    sc["scan_max_delta_btd_A1"],
                    sc["scan_max_delta_btd_A2"],
                    best_t,
                    best_t,
                    0.20,
                )
            )
            pos_ctrl_results.append(
                {
                    "day": p["day"],
                    "sensor": p["sensor"],
                    "region": p["region"],
                    "cf260": p["cf260"],
                    "cf235": p["cf235"],
                    "detected_joint": det,
                    **sc,
                }
            )

    summary = {
        "control_days": CONTROL_DAYS,
        "n_patches_loaded": len(patches),
        "n_null_valid": len(null_records),
        "n_inj_valid": len(inj_records),
        "total_trials": len(null_records) + len(inj_records),
        "runtime_sec": round(time.time() - t0, 2),
        "null_summary": {
            "z_A1_median": float(np.median(z1_null)),
            "z_A1_p95": float(np.quantile(z1_null, 0.95)),
            "z_A1_p995": z1_thresh,
            "z_A2_median": float(np.median(z2_null)),
            "z_A2_p95": float(np.quantile(z2_null, 0.95)),
            "z_A2_p995": z2_thresh,
            "joint_z_thresh": best_t,
            "joint_dBTD_min_k": 0.20,
            "joint_fpr": joint_fpr,
            "null_z_A1_std": float(np.std(z1_null)),
            "null_z_A2_std": float(np.std(z2_null)),
        },
        "tpr_by_amp_age": tpr_by_amp_age,
        "tpr_by_amp_cf": tpr_by_amp_cf,
        "positive_control_N571_control_days": pos_ctrl_results,
    }

    os.makedirs(os.path.dirname(out_json), exist_ok=True)
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Calibration complete: {summary['total_trials']} trials in {summary['runtime_sec']}s -> {out_json}")
    return summary


if __name__ == "__main__":
    laads_root = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("LAADS_ROOT", "data/laads")
    out_json = sys.argv[2] if len(sys.argv) > 2 else "results/calibration_nulls_and_injections.json"
    run_calibration(laads_root, out_json)
