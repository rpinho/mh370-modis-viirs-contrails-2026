"""Model A (A1 Mannstein + A2 Directional Radon) & Synthetic Aged Contrail Injector.

All angles `bearing_deg` follow aviation true bearing modulo 180 deg:
  0 deg = N-S line (u_par = (0, 1) in (x=East, y=North))
 90 deg = E-W line (u_par = (1, 0))
115 deg = ESE-WNW line (e.g. Penang -> MEKAR heading 295 deg -> 115 deg mod 180)
"""
from __future__ import annotations

import math
from typing import Dict, List, Tuple

import numpy as np
from scipy.ndimage import gaussian_filter


def preprocess_btd_patch(
    btd: np.ndarray,
    clip_min: float = -2.0,
    clip_max: float = 6.0,
    bg_sigma_km: float = 6.0,
) -> Tuple[np.ndarray, np.ndarray]:
    """Clip BTD and remove broad cloud-deck background with NaN-safe Gaussian filter."""
    valid = np.isfinite(btd)
    clipped = np.where(valid, np.clip(btd, clip_min, clip_max), 0.0).astype(np.float32)
    weights = valid.astype(np.float32)

    smooth_val = gaussian_filter(clipped, sigma=bg_sigma_km, mode="nearest")
    smooth_w = gaussian_filter(weights, sigma=bg_sigma_km, mode="nearest")
    bg = np.where(smooth_w > 0.1, smooth_val / np.maximum(smooth_w, 1e-6), 0.0)
    btd_hp = np.where(valid, clipped - bg, np.nan).astype(np.float32)
    return btd_hp, valid


def _sample_strip(
    img: np.ndarray,
    coords_km: np.ndarray,
    x0_km: float,
    y0_km: float,
    bearing_deg: float,
    s_par: np.ndarray,
    s_perp: np.ndarray,
) -> np.ndarray:
    """Sample 2D image (row=y, col=x) on a local (n_par, n_perp) rotated strip."""
    rad = math.radians(bearing_deg)
    ux, uy = math.sin(rad), math.cos(rad)      # along-track unit vector
    px, py = math.cos(rad), -math.sin(rad)     # cross-track unit vector

    x = x0_km + s_par[:, None] * ux + s_perp[None, :] * px
    y = y0_km + s_par[:, None] * uy + s_perp[None, :] * py

    c0 = float(coords_km[0])
    dc = float(coords_km[1] - coords_km[0])
    ix = np.rint((x - c0) / dc).astype(np.int32)
    iy = np.rint((y - c0) / dc).astype(np.int32)

    ny, nx = img.shape
    inb = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
    out = np.full(ix.shape, np.nan, dtype=np.float32)
    if np.any(inb):
        out[inb] = img[iy[inb], ix[inb]]
    return out


def mannstein_score_segment(
    btd_hp: np.ndarray,
    coords_km: np.ndarray,
    x0_km: float,
    y0_km: float,
    bearing_deg: float,
    length_km: float = 60.0,
    sigma_core_km: float = 1.5,
    sigma_flank_km: float = 4.0,
    sigma_par_km: float = 12.0,
) -> Dict[str, float]:
    """Estimator A1: Oriented Mannstein (1999) Gaussian-derivative line filter.

    Evaluates the oriented DoG-along-line matched filter centered at (x0, y0, bearing)
    and normalizes by the robust MAD of the same kernel evaluated across parallel
    background strips in the local neighborhood ([-40, +40] km cross-track).
    """
    half_L = 0.5 * length_km
    s_par = np.arange(-half_L, half_L + 0.5, 1.0, dtype=np.float32)
    # Sample wide enough cross-track strip to compute local MAD of filter responses
    s_perp_wide = np.arange(-45.0, 45.5, 1.0, dtype=np.float32)
    strip = _sample_strip(btd_hp, coords_km, x0_km, y0_km, bearing_deg, s_par, s_perp_wide)

    # 1D cross-track DoG kernel (zero-mean)
    k_r = np.arange(-12.0, 12.5, 1.0, dtype=np.float32)
    g_core = np.exp(-0.5 * (k_r / sigma_core_km) ** 2)
    g_core /= g_core.sum()
    g_flank = np.exp(-0.5 * (k_r / sigma_flank_km) ** 2)
    g_flank /= g_flank.sum()
    dog_kernel = g_core - g_flank  # positive peak at center, negative flanks, sum=0

    # Along-track Gaussian weights
    w_par = np.exp(-0.5 * (s_par / sigma_par_km) ** 2)
    w_par /= w_par.sum()

    valid = np.isfinite(strip)
    # Along-track weighted average at each cross-track offset (NaN-safe)
    w_mat = np.where(valid, w_par[:, None], 0.0)
    w_sum = w_mat.sum(axis=0)
    prof = np.where(w_sum > 0.35, np.nansum(strip * w_mat, axis=0) / np.maximum(w_sum, 1e-6), np.nan)

    # Convolve 1D cross-track profile with DoG kernel (valid interior offsets)
    r_half = len(k_r) // 2
    n_p = len(prof)
    responses = np.full(n_p, np.nan, dtype=np.float32)
    for j in range(r_half, n_p - r_half):
        seg = prof[j - r_half : j + r_half + 1]
        if np.all(np.isfinite(seg)):
            responses[j] = float(np.dot(seg, dog_kernel))

    center_idx = n_p // 2
    resp_center = float(responses[center_idx]) if np.isfinite(responses[center_idx]) else float("nan")
    # Background responses excluding the central ±5 km
    bg_mask = np.isfinite(responses)
    bg_mask[max(0, center_idx - 5) : min(n_p, center_idx + 6)] = False
    bg_vals = responses[bg_mask]

    if not np.isfinite(resp_center) or len(bg_vals) < 15:
        return {"z_A1": float("nan"), "delta_btd_A1": float("nan"), "valid_frac": 0.0}

    med = float(np.median(bg_vals))
    mad = float(np.median(np.abs(bg_vals - med)))
    sigma_rob = max(1.4826 * mad, 1e-3)
    z_a1 = (resp_center - med) / sigma_rob

    # Raw core-minus-flank delta BTD on the strip center
    core_cols = np.abs(s_perp_wide) <= 2.0
    flank_cols = (np.abs(s_perp_wide) >= 4.0) & (np.abs(s_perp_wide) <= 10.0)
    core_vals = strip[:, core_cols]
    flank_vals = strip[:, flank_cols]
    valid_frac = float(np.mean(np.isfinite(core_vals)))
    delta_btd = float(np.nanmean(core_vals) - np.nanmean(flank_vals)) if valid_frac > 0.4 else float("nan")

    return {"z_A1": float(z_a1), "delta_btd_A1": delta_btd, "valid_frac": valid_frac}


def radon_score_segment(
    btd: np.ndarray,
    coords_km: np.ndarray,
    x0_km: float,
    y0_km: float,
    bearing_deg: float,
    length_km: float = 60.0,
    core_half_km: float = 2.0,
    flank_in_km: float = 4.0,
    flank_out_km: float = 10.0,
    block_km: float = 10.0,
) -> Dict[str, float]:
    """Estimator A2: Finite-length directional Radon top-hat matched filter.

    Uses raw (clipped) BTD directly—independent of Mannstein high-pass filtering—
    and computes standard error over `block_km` along-track blocks to account for
    spatial autocorrelation along cloud edges.
    """
    half_L = 0.5 * length_km
    s_par = np.arange(-half_L, half_L + 0.5, 1.0, dtype=np.float32)
    s_perp = np.arange(-flank_out_km, flank_out_km + 0.5, 1.0, dtype=np.float32)
    btd_c = np.where(np.isfinite(btd), np.clip(btd, -2.0, 6.0), np.nan).astype(np.float32)
    strip = _sample_strip(btd_c, coords_km, x0_km, y0_km, bearing_deg, s_par, s_perp)

    core_m = np.abs(s_perp) <= core_half_km
    left_m = (s_perp <= -flank_in_km) & (s_perp >= -flank_out_km)
    right_m = (s_perp >= flank_in_km) & (s_perp <= flank_out_km)

    core_strip = strip[:, core_m]
    left_strip = strip[:, left_m]
    right_strip = strip[:, right_m]

    valid_frac = float(np.mean(np.isfinite(core_strip)))
    if valid_frac < 0.5:
        return {"z_A2": float("nan"), "delta_btd_A2": float("nan"), "se_A2": float("nan"), "valid_frac": valid_frac}

    # Block-wise contrast: each block compares core mean to symmetric average of left & right flanks
    # (linear background gradient cancels out automatically!)
    n_blocks = max(3, int(round(length_km / block_km)))
    block_edges = np.linspace(0, len(s_par), n_blocks + 1, dtype=int)
    contrasts = []
    for b in range(n_blocks):
        i0, i1 = block_edges[b], block_edges[b + 1]
        c_v = core_strip[i0:i1]
        l_v = left_strip[i0:i1]
        r_v = right_strip[i0:i1]
        if (
            np.mean(np.isfinite(c_v)) >= 0.4
            and np.mean(np.isfinite(l_v)) >= 0.4
            and np.mean(np.isfinite(r_v)) >= 0.4
        ):
            bg_b = 0.5 * (float(np.nanmean(l_v)) + float(np.nanmean(r_v)))
            contrasts.append(float(np.nanmean(c_v)) - bg_b)

    if len(contrasts) < 3:
        return {"z_A2": float("nan"), "delta_btd_A2": float("nan"), "se_A2": float("nan"), "valid_frac": valid_frac}

    arr = np.asarray(contrasts, dtype=np.float64)
    mean_c = float(np.mean(arr))
    # Empirical standard error across independent along-track blocks (with small floor 0.02 K for sensor noise)
    se_c = max(float(np.std(arr, ddof=1) / math.sqrt(len(arr))), 0.02)
    z_a2 = mean_c / se_c

    return {
        "z_A2": float(z_a2),
        "delta_btd_A2": mean_c,
        "se_A2": float(se_c),
        "n_blocks": len(contrasts),
        "valid_frac": valid_frac,
    }


def scan_corridor(
    btd: np.ndarray,
    coords_km: np.ndarray,
    x0_km: float,
    y0_km: float,
    nominal_bearing_deg: float,
    length_km: float = 60.0,
    perp_offsets_km: Tuple[float, ...] = (-20.0, -10.0, 0.0, 10.0, 20.0),
    bearing_offsets_deg: Tuple[float, ...] = (-10.0, -5.0, 0.0, 5.0, 10.0),
) -> Dict[str, float]:
    """Scan ±20 km cross-track and ±10 deg heading around a nominal advected corridor."""
    btd_hp, _ = preprocess_btd_patch(btd)
    best_a1 = {"z_A1": -np.inf, "delta_btd_A1": np.nan, "offset_km": 0.0, "d_bearing": 0.0}
    best_a2 = {"z_A2": -np.inf, "delta_btd_A2": np.nan, "offset_km": 0.0, "d_bearing": 0.0}
    center_a1 = mannstein_score_segment(btd_hp, coords_km, x0_km, y0_km, nominal_bearing_deg, length_km)
    center_a2 = radon_score_segment(btd, coords_km, x0_km, y0_km, nominal_bearing_deg, length_km)

    rad0 = math.radians(nominal_bearing_deg)
    px0, py0 = math.cos(rad0), -math.sin(rad0)

    for off in perp_offsets_km:
        xc = x0_km + off * px0
        yc = y0_km + off * py0
        for db in bearing_offsets_deg:
            b = (nominal_bearing_deg + db) % 180.0
            r1 = mannstein_score_segment(btd_hp, coords_km, xc, yc, b, length_km)
            r2 = radon_score_segment(btd, coords_km, xc, yc, b, length_km)
            if np.isfinite(r1["z_A1"]) and r1["z_A1"] > best_a1["z_A1"]:
                best_a1 = {
                    "z_A1": r1["z_A1"],
                    "delta_btd_A1": r1["delta_btd_A1"],
                    "offset_km": off,
                    "d_bearing": db,
                }
            if np.isfinite(r2["z_A2"]) and r2["z_A2"] > best_a2["z_A2"]:
                best_a2 = {
                    "z_A2": r2["z_A2"],
                    "delta_btd_A2": r2["delta_btd_A2"],
                    "offset_km": off,
                    "d_bearing": db,
                }

    return {
        "center_z_A1": center_a1["z_A1"],
        "center_delta_btd_A1": center_a1["delta_btd_A1"],
        "center_z_A2": center_a2["z_A2"],
        "center_delta_btd_A2": center_a2["delta_btd_A2"],
        "scan_max_z_A1": float(best_a1["z_A1"]) if np.isfinite(best_a1["z_A1"]) else float("nan"),
        "scan_max_delta_btd_A1": float(best_a1["delta_btd_A1"]),
        "scan_best_offset_A1_km": float(best_a1["offset_km"]),
        "scan_best_dbearing_A1_deg": float(best_a1["d_bearing"]),
        "scan_max_z_A2": float(best_a2["z_A2"]) if np.isfinite(best_a2["z_A2"]) else float("nan"),
        "scan_max_delta_btd_A2": float(best_a2["delta_btd_A2"]),
        "scan_best_offset_A2_km": float(best_a2["offset_km"]),
        "scan_best_dbearing_A2_deg": float(best_a2["d_bearing"]),
    }


def inject_aged_contrail(
    btd: np.ndarray,
    t12: np.ndarray,
    coords_km: np.ndarray,
    x0_km: float,
    y0_km: float,
    bearing_deg: float,
    delta_btd_0_k: float,
    age_min: float,
    length_km: float = 80.0,
    w0_fwhm_km: float = 2.0,
    shear_km_per_min: float = 0.04,
) -> np.ndarray:
    """Inject a physically aged contrail into a real BTD patch with cloud attenuation.

    - Width broadens with age: FWHM(dt) = sqrt(w0^2 + (shear * dt)^2)
    - Peak BTD dilutes: delta_btd(dt) = delta_btd_0 * sqrt(w0 / FWHM(dt))
    - Deep cold cloud masking: where underlying T_12 < 235 K, optical contrast is
      strongly attenuated (factor 0.15); for 235 <= T_12 < 260 K, linear ramp 0.15->1.0.
    """
    gx, gy = np.meshgrid(coords_km, coords_km)
    rad = math.radians(bearing_deg)
    ux, uy = math.sin(rad), math.cos(rad)
    px, py = math.cos(rad), -math.sin(rad)

    dx = gx - x0_km
    dy = gy - y0_km
    s_par = dx * ux + dy * uy
    s_perp = dx * px + dy * py

    fwhm = math.sqrt(w0_fwhm_km ** 2 + (shear_km_per_min * age_min) ** 2)
    sigma_perp = fwhm / 2.35482
    amp = delta_btd_0_k * math.sqrt(w0_fwhm_km / fwhm)

    # Smooth along-track taper at ends of segment
    half_L = 0.5 * length_km
    along_env = np.where(
        np.abs(s_par) <= half_L,
        1.0,
        np.exp(-0.5 * ((np.abs(s_par) - half_L) / 4.0) ** 2),
    )
    profile = amp * np.exp(-0.5 * (s_perp / sigma_perp) ** 2) * along_env

    # Cloud-top attenuation based on underlying T_12
    atten = np.ones_like(btd, dtype=np.float32)
    if t12 is not None:
        valid_t = np.isfinite(t12)
        atten = np.where(
            valid_t,
            np.clip((t12 - 235.0) / 25.0, 0.0, 1.0) * 0.85 + 0.15,
            1.0,
        ).astype(np.float32)

    out = btd.copy()
    valid = np.isfinite(out)
    out[valid] = out[valid] + (profile * atten)[valid].astype(np.float32)
    return out
