"""Run Model B: Exact Schmidt-Appleman Contrail Formation & Persistence Map (2014-03-07/08).

Uses ONLY public NOAA PSL NCEP-DOE Reanalysis 2 & NCEP1 fields (100% blind to 2014-03-07 BTD).
"""
from __future__ import annotations

import json
import os
import sys

from schmidt_appleman import (
    MetField4D,
    build_candidate_tracks,
    evaluate_track_thermodynamics,
)


def run_model_b(ncep2_npz: str, ncep1_npz: str, out_json: str) -> dict:
    met2 = MetField4D(ncep2_npz)
    met1 = MetField4D(ncep1_npz)
    tracks = build_candidate_tracks()

    # Flight levels: FL300 (300 hPa), FL340 (250 hPa), FL350 (238 hPa), FL390 (200 hPa), FL400 (188 hPa)
    levels = [
        ("FL300_300hPa", 300.0),
        ("FL340_250hPa", 250.0),
        ("FL350_238hPa", 238.0),
        ("FL390_200hPa", 200.0),
        ("FL400_188hPa", 188.0),
    ]

    results = {"ncep2_nominal_eta034": {}, "eta_sensitivity_FL350": {}, "ncep1_vs_ncep2_300hPa": {}, "advected_swath_tracks": {}}

    for tname, track in tracks.items():
        results["ncep2_nominal_eta034"][tname] = {}
        for fl_name, p_hpa in levels:
            ev = evaluate_track_thermodynamics(met2, track, p_hpa=p_hpa, eta=0.34)
            # Strip full point list for compact summary except for swath advection below
            summary = {k: v for k, v in ev.items() if k != "points"}
            results["ncep2_nominal_eta034"][tname][fl_name] = summary

        # Sensitivity to propulsion efficiency eta at FL350 (238 hPa)
        results["eta_sensitivity_FL350"][tname] = {}
        for eta in [0.30, 0.34, 0.38]:
            ev = evaluate_track_thermodynamics(met2, track, p_hpa=238.0, eta=eta)
            results["eta_sensitivity_FL350"][tname][f"eta_{eta:.2f}"] = {
                "frac_forms": ev["frac_forms"],
                "frac_persists_rhi100": ev["frac_persists_rhi100"],
                "frac_persists_rhi90": ev["frac_persists_rhi90"],
                "mean_margin_k": ev["mean_margin_k"],
                "mean_rhi_pct": ev["mean_rhi_pct"],
            }

        # NCEP1 vs NCEP2 cross-check at 300 hPa (FL300)
        ev1 = evaluate_track_thermodynamics(met1, track, p_hpa=300.0, eta=0.34)
        ev2 = evaluate_track_thermodynamics(met2, track, p_hpa=300.0, eta=0.34)
        results["ncep1_vs_ncep2_300hPa"][tname] = {
            "ncep1_mean_T_k": ev1["mean_T_k"],
            "ncep2_mean_T_k": ev2["mean_T_k"],
            "ncep1_mean_rhi_pct": ev1["mean_rhi_pct"],
            "ncep2_mean_rhi_pct": ev2["mean_rhi_pct"],
            "ncep1_frac_forms": ev1["frac_forms"],
            "ncep2_frac_forms": ev2["frac_forms"],
            "ncep1_frac_persists_rhi100": ev1["frac_persists_rhi100"],
            "ncep2_frac_persists_rhi100": ev2["frac_persists_rhi100"],
        }

    # Compute exact wind-advected track midpoints at FL350 (238 hPa) for VIIRS (18:54Z) and MODIS (19:08Z)
    for tname in ["corridor_R_radar", "corridor_S_swath", "corridor_N_swath", "positive_ctrl_N571"]:
        track = tracks[tname]
        results["advected_swath_tracks"][tname] = {}
        for obs_label, t_obs in [("VIIRS_1854Z", 18.0 + 54.0 / 60.0), ("MODIS_1908Z", 19.0 + 8.0 / 60.0)]:
            ev = evaluate_track_thermodynamics(met2, track, p_hpa=238.0, eta=0.34, t_obs_utc_h=t_obs)
            adv_pts = [p for p in ev["points"] if "lat_adv" in p]
            if adv_pts:
                mid = adv_pts[len(adv_pts) // 2]
                results["advected_swath_tracks"][tname][obs_label] = {
                    "n_adv_pts": len(adv_pts),
                    "mid_lat_orig": mid["lat"],
                    "mid_lon_orig": mid["lon"],
                    "mid_lat_adv": mid["lat_adv"],
                    "mid_lon_adv": mid["lon_adv"],
                    "mid_dt_min": mid["dt_min"],
                    "start_lat_adv": adv_pts[0]["lat_adv"],
                    "start_lon_adv": adv_pts[0]["lon_adv"],
                    "end_lat_adv": adv_pts[-1]["lat_adv"],
                    "end_lon_adv": adv_pts[-1]["lon_adv"],
                    "mean_u_ms": ev["mean_u_ms"],
                    "mean_v_ms": ev["mean_v_ms"],
                }

    os.makedirs(os.path.dirname(out_json), exist_ok=True)
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Model B complete -> {out_json}")
    return results


if __name__ == "__main__":
    ncep2 = sys.argv[1] if len(sys.argv) > 1 else "data/ncep2_20140307_08_contrail_met.npz"
    ncep1 = sys.argv[2] if len(sys.argv) > 2 else "data/ncep1_20140307_08_rhum300.npz"
    out_j = sys.argv[3] if len(sys.argv) > 3 else "results/model_b_schmidt_appleman.json"
    run_model_b(ncep2, ncep1, out_j)
