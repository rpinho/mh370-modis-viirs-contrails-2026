"""Exact NASA LAADS L1B Reader for Aqua MODIS (HDF4) & Suomi NPP VIIRS (NetCDF4).

- MODIS MYD021KM + MYD03:
  Band 31 (idx 10, 11.017 um) and Band 32 (idx 11, 12.032 um) converted from
  scaled integers -> radiance -> exact inverse Planck brightness temperature.
- VIIRS VNP02MOD + VNP03MOD:
  M15 (10.76 um) and M16 (12.01 um) read as raw unscaled uint16 indices
  (set_auto_maskandscale(False)) and mapped directly through NASA's embedded
  65536-entry brightness-temperature lookup tables, masking flag values >= 65528.
- Local tangent-plane (Azimuthal Equidistant) 1 km Cartesian patch reprojection.
"""
from __future__ import annotations

import glob
import math
import os
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.spatial import cKDTree

# Exact Planck constants in W / (m^2 sr um) and K um
PLANCK_C1 = 1.191042e8   # W um^4 m^-2 sr^-1
PLANCK_C2 = 1.4387752e4  # K um

# Aqua MODIS effective central wavelengths (NASA MODIS L1B / MCST)
MODIS_LAMBDA_B31_UM = 11.017
MODIS_LAMBDA_B32_UM = 12.032

R_EARTH_KM = 6371.0


def planck_radiance_to_bt(radiance: np.ndarray, wavelength_um: float) -> np.ndarray:
    """Invert Planck function: spectral radiance [W m^-2 sr^-1 um^-1] -> BT [K]."""
    rad = np.asarray(radiance, dtype=np.float64)
    out = np.full(rad.shape, np.nan, dtype=np.float32)
    valid = np.isfinite(rad) & (rad > 1e-6)
    if np.any(valid):
        arg = 1.0 + PLANCK_C1 / ((wavelength_um ** 5) * rad[valid])
        bt = PLANCK_C2 / (wavelength_um * np.log(arg))
        out[valid] = bt.astype(np.float32)
    return out


def bt_to_planck_radiance(bt_k: np.ndarray, wavelength_um: float) -> np.ndarray:
    """Forward Planck function: BT [K] -> spectral radiance [W m^-2 sr^-1 um^-1]."""
    bt = np.asarray(bt_k, dtype=np.float64)
    return (PLANCK_C1 / (wavelength_um ** 5)) / (np.exp(PLANCK_C2 / (wavelength_um * bt)) - 1.0)


@dataclass
class SwathData:
    sensor: str
    granule_id: str
    lat: np.ndarray       # float32 (H, W)
    lon: np.ndarray       # float32 (H, W)
    t11: np.ndarray       # float32 (H, W) [K]
    t12: np.ndarray       # float32 (H, W) [K]
    btd: np.ndarray       # float32 (H, W) [K] = t11 - t12
    zenith: np.ndarray    # float32 (H, W) [deg]


def read_modis_granule(myd02_path: str, myd03_path: str, max_zenith_deg: float = 60.0) -> SwathData:
    """Read Aqua MODIS MYD021KM + MYD03 and compute B31, B32, and BTD=T31-T32."""
    from pyhdf.SD import SD, SDC

    sd2 = SD(myd02_path, SDC.READ)
    em = sd2.select("EV_1KM_Emissive")
    attrs = em.attributes()
    band_names = [b.strip() for b in str(attrs["band_names"]).split(",")]
    idx31 = band_names.index("31")
    idx32 = band_names.index("32")
    scales = attrs["radiance_scales"]
    offsets = attrs["radiance_offsets"]

    si31 = em[idx31, :, :].astype(np.int32)
    si32 = em[idx32, :, :].astype(np.int32)
    sd2.end()

    valid31 = (si31 >= 0) & (si31 <= 32767)
    valid32 = (si32 >= 0) & (si32 <= 32767)

    r31 = np.where(valid31, scales[idx31] * (si31 - offsets[idx31]), np.nan)
    r32 = np.where(valid32, scales[idx32] * (si32 - offsets[idx32]), np.nan)

    t11 = planck_radiance_to_bt(r31, MODIS_LAMBDA_B31_UM)
    t12 = planck_radiance_to_bt(r32, MODIS_LAMBDA_B32_UM)

    sd3 = SD(myd03_path, SDC.READ)
    lat = sd3.select("Latitude")[:].astype(np.float32)
    lon = sd3.select("Longitude")[:].astype(np.float32)
    sza_raw = sd3.select("SensorZenith")[:].astype(np.float32)
    sza_scale = float(sd3.select("SensorZenith").attributes().get("scale_factor", 0.01))
    zenith = sza_raw * sza_scale
    sd3.end()

    mask = (~np.isfinite(t11)) | (~np.isfinite(t12)) | (zenith > max_zenith_deg) | (zenith < 0.0)
    t11 = np.where(mask, np.nan, t11).astype(np.float32)
    t12 = np.where(mask, np.nan, t12).astype(np.float32)
    btd = (t11 - t12).astype(np.float32)

    return SwathData(
        sensor="MODIS",
        granule_id=os.path.basename(myd02_path),
        lat=lat,
        lon=lon,
        t11=t11,
        t12=t12,
        btd=btd,
        zenith=zenith,
    )


def apply_viirs_bt_lut(raw_uint16: np.ndarray, lut: np.ndarray, valid_max: int = 65527) -> np.ndarray:
    """Map raw unscaled VIIRS uint16 counts directly through the 65536-entry BT LUT."""
    raw = np.asarray(raw_uint16)
    if not np.issubdtype(raw.dtype, np.integer):
        raise TypeError(
            f"VIIRS LUT indexing requires raw integer counts (auto_maskandscale=False), got {raw.dtype}"
        )
    lut_arr = np.asarray(lut, dtype=np.float32)
    out = np.full(raw.shape, np.nan, dtype=np.float32)
    valid = (raw >= 0) & (raw <= valid_max)
    if np.any(valid):
        vals = lut_arr[raw[valid]]
        # Mask invalid LUT values (e.g. negative or NaN)
        vals = np.where((vals > 120.0) & (vals < 400.0), vals, np.nan)
        out[valid] = vals
    return out


def read_viirs_granule(vnp02_path: str, vnp03_path: str, max_zenith_deg: float = 60.0) -> SwathData:
    """Read Suomi NPP VIIRS VNP02MOD + VNP03MOD and compute M15, M16, and BTD=T15-T16."""
    import netCDF4

    ds2 = netCDF4.Dataset(vnp02_path)
    ds2.set_auto_maskandscale(False)
    obs = ds2.groups["observation_data"]
    raw15 = np.asarray(obs.variables["M15"][:], dtype=np.uint16)
    raw16 = np.asarray(obs.variables["M16"][:], dtype=np.uint16)
    lut15 = np.asarray(obs.variables["M15_brightness_temperature_lut"][:], dtype=np.float32)
    lut16 = np.asarray(obs.variables["M16_brightness_temperature_lut"][:], dtype=np.float32)
    ds2.close()

    t11 = apply_viirs_bt_lut(raw15, lut15)
    t12 = apply_viirs_bt_lut(raw16, lut16)

    ds3 = netCDF4.Dataset(vnp03_path)
    geo = ds3.groups["geolocation_data"]
    lat = np.ma.filled(geo.variables["latitude"][:], np.nan).astype(np.float32)
    lon = np.ma.filled(geo.variables["longitude"][:], np.nan).astype(np.float32)
    zenith = np.ma.filled(geo.variables["sensor_zenith"][:], np.nan).astype(np.float32)
    ds3.close()

    mask = (
        (~np.isfinite(t11))
        | (~np.isfinite(t12))
        | (~np.isfinite(lat))
        | (~np.isfinite(lon))
        | (zenith > max_zenith_deg)
        | (zenith < 0.0)
    )
    t11 = np.where(mask, np.nan, t11).astype(np.float32)
    t12 = np.where(mask, np.nan, t12).astype(np.float32)
    btd = (t11 - t12).astype(np.float32)

    return SwathData(
        sensor="VIIRS",
        granule_id=os.path.basename(vnp02_path),
        lat=lat,
        lon=lon,
        t11=t11,
        t12=t12,
        btd=btd,
        zenith=zenith,
    )


def pair_granules_in_dir(day_dir: str) -> Dict[str, List[Tuple[str, str]]]:
    """Pair MYD021KM<->MYD03 and VNP02MOD<->VNP03MOD by AYYYYDDD.HHMM timestamp."""
    def key_of(path: str) -> str:
        parts = os.path.basename(path).split(".")
        return f"{parts[1]}.{parts[2]}"

    m02 = {key_of(p): p for p in glob.glob(os.path.join(day_dir, "MYD021KM*.hdf"))}
    m03 = {key_of(p): p for p in glob.glob(os.path.join(day_dir, "MYD03*.hdf"))}
    modis_pairs = [(m02[k], m03[k]) for k in sorted(m02.keys() & m03.keys())]

    v02 = {key_of(p): p for p in glob.glob(os.path.join(day_dir, "VNP02MOD*.nc"))}
    v03 = {key_of(p): p for p in glob.glob(os.path.join(day_dir, "VNP03MOD*.nc"))}
    viirs_pairs = [(v02[k], v03[k]) for k in sorted(v02.keys() & v03.keys())]

    return {"MODIS": modis_pairs, "VIIRS": viirs_pairs}


def latlon_to_local_km(
    lat: np.ndarray, lon: np.ndarray, lat0: float, lon0: float
) -> Tuple[np.ndarray, np.ndarray]:
    """Local tangent-plane projection (x=East [km], y=North [km]) around (lat0, lon0)."""
    cos0 = math.cos(math.radians(lat0))
    y_km = np.radians(lat - lat0) * R_EARTH_KM
    x_km = np.radians(lon - lon0) * R_EARTH_KM * cos0
    return x_km, y_km


def reproject_swaths_to_patch(
    swaths: List[SwathData],
    lat0: float,
    lon0: float,
    half_size_km: float = 150.0,
    pixel_km: float = 1.0,
    max_nn_dist_km: float = 2.5,
) -> Dict[str, np.ndarray | float]:
    """Reproject one or more swaths onto a centered 1 km Cartesian grid.

    Grid coordinates: x in [-half_size_km, +half_size_km] (East),
                      y in [-half_size_km, +half_size_km] (North).
    """
    n_pix = int(round(2.0 * half_size_km / pixel_km))
    coords = (np.arange(n_pix, dtype=np.float32) + 0.5) * pixel_km - half_size_km
    gx, gy = np.meshgrid(coords, coords)  # shape (ny, nx), row=y (North), col=x (East)

    xs, ys, btds, t12s = [], [], [], []
    margin = half_size_km + 15.0
    for sw in swaths:
        x_km, y_km = latlon_to_local_km(sw.lat, sw.lon, lat0, lon0)
        sel = (
            np.isfinite(sw.btd)
            & np.isfinite(sw.t12)
            & (np.abs(x_km) <= margin)
            & (np.abs(y_km) <= margin)
        )
        if np.any(sel):
            xs.append(x_km[sel].astype(np.float32))
            ys.append(y_km[sel].astype(np.float32))
            btds.append(sw.btd[sel].astype(np.float32))
            t12s.append(sw.t12[sel].astype(np.float32))

    if not xs:
        empty = np.full((n_pix, n_pix), np.nan, dtype=np.float32)
        return {
            "btd": empty,
            "t12": empty.copy(),
            "valid_frac": 0.0,
            "cloud_frac_260": np.nan,
            "cloud_frac_235": np.nan,
            "coords_km": coords,
            "lat0": lat0,
            "lon0": lon0,
        }

    pts = np.column_stack([np.concatenate(xs), np.concatenate(ys)])
    all_btd = np.concatenate(btds)
    all_t12 = np.concatenate(t12s)

    tree = cKDTree(pts)
    q_pts = np.column_stack([gx.ravel(), gy.ravel()])
    dists, idxs = tree.query(q_pts, distance_upper_bound=max_nn_dist_km)
    ok = np.isfinite(dists) & (idxs < len(all_btd))

    btd_grid = np.full(gx.size, np.nan, dtype=np.float32)
    t12_grid = np.full(gx.size, np.nan, dtype=np.float32)
    btd_grid[ok] = all_btd[idxs[ok]]
    t12_grid[ok] = all_t12[idxs[ok]]
    btd_grid = btd_grid.reshape(n_pix, n_pix)
    t12_grid = t12_grid.reshape(n_pix, n_pix)

    valid_mask = np.isfinite(btd_grid) & np.isfinite(t12_grid)
    valid_frac = float(np.mean(valid_mask))
    if np.any(valid_mask):
        cf260 = float(np.mean(t12_grid[valid_mask] < 260.0))
        cf235 = float(np.mean(t12_grid[valid_mask] < 235.0))
    else:
        cf260 = float("nan")
        cf235 = float("nan")

    return {
        "btd": btd_grid,
        "t12": t12_grid,
        "valid_frac": valid_frac,
        "cloud_frac_260": cf260,
        "cloud_frac_235": cf235,
        "coords_km": coords,
        "lat0": lat0,
        "lon0": lon0,
    }
