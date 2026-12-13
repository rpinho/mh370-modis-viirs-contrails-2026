"""Model B: Exact Schmidt-Appleman Thermodynamic Contrail Formation & Persistence.

Implements:
- Sonntag (1994) saturation vapor pressure over liquid water e_w(T) and ice e_i(T)
- Schumann (1996) mixing-line slope G and exact Newton-Raphson threshold temperatures
  T_LM (tangent point) and T_LC(p, RH_w, G) (liquid-saturation threshold)
- 4D linear interpolation of NCEP-DOE Reanalysis 2 (and NCEP1 cross-check)
- Lagrangian wind advection of contrail segments to satellite overpass timestamps
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Tuple

import numpy as np
from scipy.interpolate import RegularGridInterpolator

# Physical constants (Schumann 1996, Meteorol. Z. 5, 4-23)
CP_AIR = 1004.0          # J / (kg K)
EPSILON = 0.6222         # M_H2O / M_air
EI_H2O_JETA = 1.25       # kg H2O / kg Jet-A1 fuel
Q_JETA = 43.2e6          # J / kg lower heating value Jet-A1
ETA_B777_NOMINAL = 0.34  # Overall propulsion efficiency (B777-200ER / Trent 892)
R_EARTH_KM = 6371.0


def e_sat_water_pa(T_k: np.ndarray | float) -> np.ndarray | float:
    """Sonntag (1994) saturation vapor pressure over liquid water [Pa]."""
    T = np.asarray(T_k, dtype=np.float64)
    ln_e = (
        -6096.9385 / T
        + 16.635794
        - 2.711193e-2 * T
        + 1.673952e-5 * T * T
        + 2.433502 * np.log(T)
    )
    res = np.exp(ln_e) * 100.0  # hPa -> Pa
    return float(res) if np.ndim(T_k) == 0 else res


def de_sat_water_dT_pa(T_k: float) -> float:
    """Exact analytic derivative d(e_sat_water)/dT [Pa/K] from Sonntag (1994)."""
    e = e_sat_water_pa(T_k)
    dln_dT = (
        6096.9385 / (T_k * T_k)
        - 2.711193e-2
        + 2.0 * 1.673952e-5 * T_k
        + 2.433502 / T_k
    )
    return float(e * dln_dT)


def e_sat_ice_pa(T_k: np.ndarray | float) -> np.ndarray | float:
    """Sonntag (1994) saturation vapor pressure over ice [Pa]."""
    T = np.asarray(T_k, dtype=np.float64)
    ln_e = (
        -6024.5282 / T
        + 24.7219
        + 1.0613868e-2 * T
        - 1.3198825e-5 * T * T
        - 0.49382577 * np.log(T)
    )
    res = np.exp(ln_e) * 100.0  # hPa -> Pa
    return float(res) if np.ndim(T_k) == 0 else res


def rhw_to_rhi(rh_w_pct: np.ndarray | float, T_k: np.ndarray | float) -> np.ndarray | float:
    """Convert relative humidity w.r.t. liquid water [%] to ice [%]."""
    ew = e_sat_water_pa(T_k)
    ei = e_sat_ice_pa(T_k)
    return rh_w_pct * (ew / ei)


def mixing_slope_G(
    p_pa: float,
    eta: float = ETA_B777_NOMINAL,
    ei_h2o: float = EI_H2O_JETA,
    q_fuel: float = Q_JETA,
) -> float:
    """Schumann (1996) isobaric mixing-line slope G [Pa/K]."""
    return float((ei_h2o * CP_AIR * p_pa) / (EPSILON * q_fuel * (1.0 - eta)))


def solve_T_LM(G: float) -> float:
    """Solve de_w/dT(T_LM) = G [K] via Newton-Raphson on log(de_w/dT)."""
    # Good initial guess from Schumann (1996) Eq. (A4)
    G_safe = max(G, 1e-4)
    ln_g = math.log(G_safe - 0.053) if G_safe > 0.06 else math.log(G_safe)
    T = 273.15 - 46.46 + 9.43 * ln_g + 0.720 * (ln_g ** 2)
    T = float(np.clip(T, 180.0, 265.0))
    for _ in range(30):
        f = math.log(de_sat_water_dT_pa(T)) - math.log(G_safe)
        dT = 1e-4
        fp = (math.log(de_sat_water_dT_pa(T + dT)) - math.log(de_sat_water_dT_pa(T - dT))) / (2.0 * dT)
        step = f / fp
        T -= step
        T = float(np.clip(T, 170.0, 273.0))
        if abs(step) < 1e-7:
            break
    return T


def solve_T_LC(p_hpa: float, rh_w_pct: float, eta: float = ETA_B777_NOMINAL) -> Tuple[float, float, float]:
    """Exact Schmidt-Appleman threshold temperature T_LC [K] for contrail formation.

    Returns (T_LC_K, T_LM_K, G_Pa_per_K).
    Contrail forms iff ambient temperature T_amb < T_LC.
    """
    p_pa = p_hpa * 100.0
    G = mixing_slope_G(p_pa, eta=eta)
    T_LM = solve_T_LM(G)
    rh = float(np.clip(rh_w_pct / 100.0, 0.0, 1.0))
    e_LM = e_sat_water_pa(T_LM)

    if rh >= 0.9999:
        return T_LM, T_LM, G
    if rh <= 1e-6:
        # Linear tangent to e=0 axis: e_LM = G * (T_LM - T_LC)
        return float(T_LM - e_LM / G), T_LM, G

    # Solve F(T) = e_LM - rh * e_w(T) - G * (T_LM - T) = 0 for T <= T_LM
    T = T_LM - (e_LM * (1.0 - rh)) / G
    T = float(np.clip(T, 160.0, T_LM))
    for _ in range(40):
        f = e_LM - rh * e_sat_water_pa(T) - G * (T_LM - T)
        fp = -rh * de_sat_water_dT_pa(T) + G
        step = f / fp
        T -= step
        T = float(np.clip(T, 150.0, T_LM))
        if abs(step) < 1e-7:
            break
    return T, T_LM, G


def evaluate_sa_point(
    T_amb_k: float,
    p_hpa: float,
    rh_w_pct: float,
    eta: float = ETA_B777_NOMINAL,
) -> Dict[str, float | bool]:
    """Evaluate exact Schmidt-Appleman formation & ice-supersaturation persistence."""
    T_LC, T_LM, G = solve_T_LC(p_hpa, rh_w_pct, eta=eta)
    rh_i = float(rhw_to_rhi(rh_w_pct, T_amb_k))
    forms = bool(T_amb_k < T_LC)
    persists_100 = bool(forms and rh_i >= 100.0)
    persists_90 = bool(forms and rh_i >= 90.0)
    persists_80 = bool(forms and rh_i >= 80.0)
    return {
        "T_amb_k": float(T_amb_k),
        "T_LC_k": float(T_LC),
        "T_LM_k": float(T_LM),
        "G_pa_k": float(G),
        "margin_k": float(T_LC - T_amb_k),
        "rh_w_pct": float(rh_w_pct),
        "rh_i_pct": rh_i,
        "forms": forms,
        "persists_rhi100": persists_100,
        "persists_rhi90": persists_90,
        "persists_rhi80": persists_80,
    }


@dataclass
class TrackPoint:
    t_utc_h: float  # Hours since 2014-03-07T00:00:00Z (e.g. 18.5 = 18:30Z, 24.32 = 00:19Z Mar 8)
    lat: float
    lon: float


class MetField4D:
    """4D (time, pressure, lat, lon) linear interpolator for NCEP2 / NCEP1 NPZ."""

    def __init__(self, npz_path: str):
        d = np.load(npz_path, allow_pickle=True)
        # Parse times_iso into hours since 2014-03-07T00:00:00Z
        times_iso = [str(x) for x in d["times_iso"]]
        t_h = []
        for s in times_iso:
            day = int(s[8:10])
            hr = int(s[11:13])
            t_h.append((day - 7) * 24.0 + hr)
        self.t_h = np.asarray(t_h, dtype=np.float64)
        self.levels = np.asarray(d["levels_hpa"], dtype=np.float64)
        self.lats = np.asarray(d["lats"], dtype=np.float64)
        self.lons = np.asarray(d["lons"], dtype=np.float64)

        # Ensure ascending order for RegularGridInterpolator
        self._lev_flip = bool(self.levels[0] > self.levels[-1])
        self._lat_flip = bool(self.lats[0] > self.lats[-1])
        lev_axis = self.levels[::-1] if self._lev_flip else self.levels
        lat_axis = self.lats[::-1] if self._lat_flip else self.lats
        self._axes = (self.t_h, lev_axis, lat_axis, self.lons)

        self.interps: Dict[str, RegularGridInterpolator] = {}
        for var in ["air", "rhum", "uwnd", "vwnd"]:
            if var in d.files:
                arr = np.asarray(d[var], dtype=np.float64)
                if self._lev_flip:
                    arr = arr[:, ::-1, :, :]
                if self._lat_flip:
                    arr = arr[:, :, ::-1, :]
                self.interps[var] = RegularGridInterpolator(
                    self._axes, arr, bounds_error=False, fill_value=None
                )

    def query(self, t_utc_h: float, p_hpa: float, lat: float, lon: float) -> Dict[str, float]:
        pt = np.array([[t_utc_h, p_hpa, lat, lon]], dtype=np.float64)
        out: Dict[str, float] = {}
        for var, interp in self.interps.items():
            out[var] = float(interp(pt)[0])
        return out


def advect_point(
    lat: float, lon: float, u_ms: float, v_ms: float, dt_min: float
) -> Tuple[float, float]:
    """Advect a contrail point by wind (u_ms East, v_ms North) for dt_min minutes."""
    dt_s = dt_min * 60.0
    d_north_km = (v_ms * dt_s) / 1000.0
    d_east_km = (u_ms * dt_s) / 1000.0
    dlat = math.degrees(d_north_km / R_EARTH_KM)
    dlon = math.degrees(d_east_km / (R_EARTH_KM * max(math.cos(math.radians(lat)), 1e-4)))
    return lat + dlat, lon + dlon


def build_candidate_tracks() -> Dict[str, List[TrackPoint]]:
    """Return pre-registered MH370 candidate corridors from FREEZE.md."""
    def interp_waypoints(wps: List[Tuple[float, float, float]], n_steps: int) -> List[TrackPoint]:
        ts = np.array([w[0] for w in wps], dtype=np.float64)
        lats = np.array([w[1] for w in wps], dtype=np.float64)
        lons = np.array([w[2] for w in wps], dtype=np.float64)
        t_grid = np.linspace(ts[0], ts[-1], n_steps)
        return [
            TrackPoint(float(t), float(la), float(lo))
            for t, la, lo in zip(t_grid, np.interp(t_grid, ts, lats), np.interp(t_grid, ts, lons))
        ]

    # Corridor R: Confirmed Military Radar Track (17:52 - 18:22 UTC)
    radar_wps = [
        (17.0 + 52.0 / 60.0, 5.30, 100.20),  # Penang
        (18.0 + 2.0 / 60.0, 5.69, 98.94),    # Pulau Perak
        (18.0 + 22.0 / 60.0, 6.56, 96.35),   # MEKAR
    ]
    # Corridor S (in-swath 18:22 - 19:15 UTC)
    south_swath_wps = [
        (18.0 + 22.0 / 60.0, 6.56, 96.35),   # MEKAR
        (18.0 + 34.0 / 60.0, 6.40, 94.80),   # FMT turn initiation
        (18.0 + 54.0 / 60.0, 3.80, 94.25),   # ~18:54 VIIRS overpass
        (19.0 + 15.0 / 60.0, 1.05, 93.70),   # ~19:15 MODIS overpass
    ]
    # Corridor S (full flight 18:22 - 00:19 UTC to 7th arc ~34S, 90E)
    south_full_wps = south_swath_wps + [
        (20.0 + 41.0 / 60.0, -9.80, 92.40),
        (22.0 + 41.0 / 60.0, -24.50, 90.80),
        (24.0 + 19.0 / 60.0, -34.50, 89.80),
    ]
    # Corridor N (in-swath 18:22 - 19:15 UTC)
    north_swath_wps = [
        (18.0 + 22.0 / 60.0, 6.56, 96.35),   # MEKAR
        (18.0 + 54.0 / 60.0, 8.60, 93.20),   # Andaman Sea at VIIRS
        (19.0 + 15.0 / 60.0, 9.95, 91.10),   # Bay of Bengal at MODIS
    ]
    # Corridor N (full flight 18:22 - 00:19 UTC toward Kazakhstan ~42N, 76E)
    north_full_wps = north_swath_wps + [
        (20.0 + 41.0 / 60.0, 18.50, 87.50),
        (22.0 + 41.0 / 60.0, 31.00, 82.00),
        (24.0 + 19.0 / 60.0, 42.00, 76.00),
    ]
    # Positive control commercial airway N571 / P628 (Malacca -> Andaman -> Bay of Bengal)
    airway_n571_wps = [
        (18.0 + 30.0 / 60.0, 5.50, 99.50),
        (19.0 + 0.0 / 60.0, 8.00, 95.50),
        (19.0 + 30.0 / 60.0, 10.50, 91.50),
    ]

    return {
        "corridor_R_radar": interp_waypoints(radar_wps, 16),
        "corridor_S_swath": interp_waypoints(south_swath_wps, 22),
        "corridor_S_full": interp_waypoints(south_full_wps, 60),
        "corridor_N_swath": interp_waypoints(north_swath_wps, 22),
        "corridor_N_full": interp_waypoints(north_full_wps, 60),
        "positive_ctrl_N571": interp_waypoints(airway_n571_wps, 20),
    }


def evaluate_track_thermodynamics(
    met: MetField4D,
    track: List[TrackPoint],
    p_hpa: float,
    eta: float = ETA_B777_NOMINAL,
    t_obs_utc_h: float | None = None,
) -> Dict[str, object]:
    """Evaluate Schmidt-Appleman formation, persistence & advection along a track."""
    rows = []
    for pt in track:
        q = met.query(pt.t_utc_h, p_hpa, pt.lat, pt.lon)
        sa = evaluate_sa_point(q["air"], p_hpa, q["rhum"], eta=eta)
        row = {
            "t_utc_h": pt.t_utc_h,
            "lat": pt.lat,
            "lon": pt.lon,
            "u_ms": q.get("uwnd", 0.0),
            "v_ms": q.get("vwnd", 0.0),
            **sa,
        }
        if t_obs_utc_h is not None and t_obs_utc_h >= pt.t_utc_h:
            dt_min = (t_obs_utc_h - pt.t_utc_h) * 60.0
            lat_a, lon_a = advect_point(pt.lat, pt.lon, row["u_ms"], row["v_ms"], dt_min)
            row["dt_min"] = dt_min
            row["lat_adv"] = lat_a
            row["lon_adv"] = lon_a
        rows.append(row)

    n = len(rows)
    return {
        "p_hpa": p_hpa,
        "eta": eta,
        "n_points": n,
        "frac_forms": sum(1 for r in rows if r["forms"]) / n,
        "frac_persists_rhi100": sum(1 for r in rows if r["persists_rhi100"]) / n,
        "frac_persists_rhi90": sum(1 for r in rows if r["persists_rhi90"]) / n,
        "frac_persists_rhi80": sum(1 for r in rows if r["persists_rhi80"]) / n,
        "mean_T_k": float(np.mean([r["T_amb_k"] for r in rows])),
        "min_T_k": float(np.min([r["T_amb_k"] for r in rows])),
        "mean_T_LC_k": float(np.mean([r["T_LC_k"] for r in rows])),
        "mean_margin_k": float(np.mean([r["margin_k"] for r in rows])),
        "mean_rhi_pct": float(np.mean([r["rh_i_pct"] for r in rows])),
        "max_rhi_pct": float(np.max([r["rh_i_pct"] for r in rows])),
        "mean_u_ms": float(np.mean([r["u_ms"] for r in rows])),
        "mean_v_ms": float(np.mean([r["v_ms"] for r in rows])),
        "points": rows,
    }
