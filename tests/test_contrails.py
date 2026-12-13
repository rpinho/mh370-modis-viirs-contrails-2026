"""Permanent pytest regression suite for mh370_modis_viirs_contrails."""
from __future__ import annotations

import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from contrail_detectors import (
    inject_aged_contrail,
    mannstein_score_segment,
    preprocess_btd_patch,
    radon_score_segment,
)
from laads_io import (
    MODIS_LAMBDA_B31_UM,
    MODIS_LAMBDA_B32_UM,
    apply_viirs_bt_lut,
    bt_to_planck_radiance,
    planck_radiance_to_bt,
)
from schmidt_appleman import (
    e_sat_ice_pa,
    e_sat_water_pa,
    evaluate_sa_point,
    mixing_slope_G,
    rhw_to_rhi,
    solve_T_LC,
)


def test_sonntag_vapor_pressure_and_rhi_physics():
    # At 273.15 K (0 C), e_w == e_i == ~611.2 Pa
    ew0 = e_sat_water_pa(273.15)
    ei0 = e_sat_ice_pa(273.15)
    assert abs(ew0 - 611.2) < 1.5
    assert abs(ew0 - ei0) < 1.0

    # At cirrus temperature 225 K (-48 C), e_w > e_i by ~1.5x, so RHi > RHw
    rhi = rhw_to_rhi(70.0, 225.0)
    assert 105.0 < rhi < 120.0


def test_schmidt_appleman_schumann1996_benchmark():
    # Schumann (1996): at p=250 hPa, eta=0.34, G ~ 1.7 Pa/K, T_LC(RH=0) ~ 220-224 K, T_LC(RH=100%) ~ 232-235 K
    G = mixing_slope_G(25000.0, eta=0.34)
    assert 1.5 < G < 2.0

    t_lc_dry, t_lm, _ = solve_T_LC(250.0, 0.0, eta=0.34)
    t_lc_mid, _, _ = solve_T_LC(250.0, 50.0, eta=0.34)
    t_lc_sat, _, _ = solve_T_LC(250.0, 100.0, eta=0.34)
    assert t_lc_dry < t_lc_mid < t_lc_sat <= t_lm + 1e-6
    assert 215.0 < t_lc_dry < 226.0
    assert 228.0 < t_lc_sat < 237.0

    # Higher propulsion efficiency eta -> higher G -> warmer T_LC (easier contrail formation)
    t_lc_lo, _, _ = solve_T_LC(250.0, 50.0, eta=0.30)
    t_lc_hi, _, _ = solve_T_LC(250.0, 50.0, eta=0.38)
    assert t_lc_hi > t_lc_lo

    # Cold supersaturated air forms & persists; warm air neither forms nor persists
    cold = evaluate_sa_point(T_amb_k=218.0, p_hpa=250.0, rh_w_pct=75.0)
    assert cold["forms"] is True
    assert cold["persists_rhi100"] is True

    warm = evaluate_sa_point(T_amb_k=245.0, p_hpa=250.0, rh_w_pct=80.0)
    assert warm["forms"] is False
    assert warm["persists_rhi100"] is False


def test_modis_planck_roundtrip_accuracy():
    bts = np.array([200.0, 230.0, 260.0, 295.0, 310.0], dtype=np.float64)
    for lam in [MODIS_LAMBDA_B31_UM, MODIS_LAMBDA_B32_UM]:
        rad = bt_to_planck_radiance(bts, lam)
        bt_rec = planck_radiance_to_bt(rad, lam)
        assert np.max(np.abs(bt_rec - bts)) < 1e-3


def test_viirs_lut_requires_raw_integer_counts_regression():
    """Regression guard: VIIRS LUT must reject float scaled radiances and mask >=65528."""
    lut = np.linspace(180.0, 340.0, 65536, dtype=np.float32)
    raw = np.array([[1000, 65533], [32768, 65535]], dtype=np.uint16)
    bt = apply_viirs_bt_lut(raw, lut)
    assert np.isfinite(bt[0, 0]) and np.isfinite(bt[1, 0])
    assert np.isnan(bt[0, 1]) and np.isnan(bt[1, 1])  # bowtie-deleted & fill masked

    with pytest.raises(TypeError):
        apply_viirs_bt_lut(raw.astype(np.float32) * 0.00036, lut)


def test_detectors_recover_injected_contrail_and_reject_null():
    """Both Estimator A1 (Mannstein) and A2 (Radon) recover planted contrail and reject noise/gradient."""
    rng = np.random.default_rng(42)
    n = 161
    coords = np.arange(n, dtype=np.float32) - 80.0
    gx, gy = np.meshgrid(coords, coords)

    # Smooth background gradient + Gaussian sensor noise (0.15 K)
    bg_btd = (0.008 * gx - 0.005 * gy + rng.normal(0.0, 0.15, size=(n, n))).astype(np.float32)
    t12_clear = np.full((n, n), 290.0, dtype=np.float32)

    # Null check (no contrail): both A1 and A2 must stay well below threshold
    bg_hp, _ = preprocess_btd_patch(bg_btd)
    n1 = mannstein_score_segment(bg_hp, coords, 0.0, 0.0, bearing_deg=115.0, length_km=60.0)
    n2 = radon_score_segment(bg_btd, coords, 0.0, 0.0, bearing_deg=115.0, length_km=60.0)
    assert abs(n1["z_A1"]) < 2.5
    assert abs(n2["z_A2"]) < 2.5

    # Planted contrail (dBTD_0 = 1.0 K, age = 30 min, bearing = 115 deg)
    inj_btd = inject_aged_contrail(bg_btd, t12_clear, coords, 0.0, 0.0, bearing_deg=115.0, delta_btd_0_k=1.0, age_min=30.0)
    inj_hp, _ = preprocess_btd_patch(inj_btd)
    s1 = mannstein_score_segment(inj_hp, coords, 0.0, 0.0, bearing_deg=115.0, length_km=60.0)
    s2 = radon_score_segment(inj_btd, coords, 0.0, 0.0, bearing_deg=115.0, length_km=60.0)
    assert s1["z_A1"] > 4.0 and s1["delta_btd_A1"] > 0.30
    assert s2["z_A2"] > 4.0 and s2["delta_btd_A2"] > 0.30

    # Orthogonal bearing (+90 deg) must NOT trigger a false detection
    o1 = mannstein_score_segment(inj_hp, coords, 0.0, 0.0, bearing_deg=25.0, length_km=60.0)
    o2 = radon_score_segment(inj_btd, coords, 0.0, 0.0, bearing_deg=25.0, length_km=60.0)
    assert o1["z_A1"] < 2.5
    assert o2["z_A2"] < 2.5

    # Deep cold cloud masking (T12 = 220 K) must strongly attenuate contrail contrast
    t12_cloudy = np.full((n, n), 220.0, dtype=np.float32)
    inj_cloud = inject_aged_contrail(bg_btd, t12_cloudy, coords, 0.0, 0.0, bearing_deg=115.0, delta_btd_0_k=1.0, age_min=30.0)
    c2 = radon_score_segment(inj_cloud, coords, 0.0, 0.0, bearing_deg=115.0, length_km=60.0)
    assert c2["delta_btd_A2"] < 0.25 * s2["delta_btd_A2"]
