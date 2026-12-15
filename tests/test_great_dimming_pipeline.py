"""Unit, synthetic Betelgeuse-dip injection-recovery, and live-data regression tests."""
from __future__ import annotations

import pathlib
import sys
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from vet_candidates import load_gaia_clean, load_ztf_clean, vet_lightcurve


def test_synthetic_betelgeuse_dip_injection_recovery() -> None:
    """Positive control: inject an asymmetric 1.15-mag, 155-day Betelgeuse dip with reddening and recover it."""
    rng = np.random.default_rng(12345)
    t = np.sort(rng.uniform(58200.0, 60800.0, 450))
    # Quiescent RSG pulsation (0.12 mag, 420 d) + 0.035 mag noise
    base = 16.5 + 0.12 * np.sin(2.0 * np.pi * t / 420.0) + rng.normal(0.0, 0.035, len(t))
    t_dip = 59600.0
    dt = t - t_dip
    # Asymmetric dust-ejection dip (slower ingress, faster recovery)
    dip = np.where(dt < 0, 1.15 * np.exp(-0.5 * (dt / 45.0) ** 2), 1.15 * np.exp(-0.5 * (dt / 28.0) ** 2))
    mag = base + dip

    # Color reddening proportional to extinction
    color = 0.70 + 0.30 * dip + rng.normal(0.0, 0.03, len(t))

    res = vet_lightcurve("Synthetic Betelgeuse Control", t, mag, t, color, dip_thresh_mag=0.35)
    assert res["dip_depth_max"] >= 1.0
    assert res["resid_dip_max"] >= 0.9
    assert res["ls_peak"] < 0.45
    assert res["skew"] > 1.5
    assert res["dip_dur_days"] >= 60.0
    assert res["delta_color"] is not None and res["delta_color"] >= 0.15
    assert res["color_reddening_p"] is not None and res["color_reddening_p"] < 1e-4


def test_regular_mira_periodicity_veto() -> None:
    """Negative control: a pure sinusoidal 380-day Mira must be vetoed by Lomb-Scargle and low residual dip."""
    rng = np.random.default_rng(99)
    t = np.sort(rng.uniform(58200.0, 60800.0, 350))
    mag = 15.0 + 1.2 * np.sin(2.0 * np.pi * t / 380.0) + rng.normal(0.0, 0.04, len(t))
    res = vet_lightcurve("Synthetic Regular Mira", t, mag, dip_thresh_mag=0.4)
    assert res["ls_peak"] > 0.85
    assert abs(res["ls_period_days"] - 380.0) < 10.0
    assert res["resid_dip_max"] < 0.25
    assert abs(res["skew"]) < 0.35


def test_live_tier1_j01340055_m33_regression() -> None:
    """Verify Tier-1 M33 RSG Great Dimming candidate 2MASS J01340055+3029508 metrics on live ZTF DR24 data."""
    lc_path = ROOT / "data/ztf_simbad_lcs/2MASS_J01340055_3029508.csv"
    assert lc_path.exists()
    t, m, ct, cv = load_ztf_clean(lc_path)
    res = vet_lightcurve("2MASS J01340055+3029508", t, m, ct, cv, dip_thresh_mag=0.45)
    assert res["n_epochs"] >= 450
    assert res["dip_depth_max"] >= 0.95
    assert res["ls_peak"] < 0.25
    assert res["resid_dip_max"] >= 0.85
    assert res["dip_dur_days"] >= 100.0
    assert res["delta_color"] is not None and res["delta_color"] >= 0.20
    assert res["color_reddening_p"] is not None and res["color_reddening_p"] < 1e-5


def test_live_tier1_hv5961_lmc_regression() -> None:
    """Verify Tier-1 LMC RSG Great Dimming candidate SV* HV 5961 metrics on live Gaia DR3 epoch photometry."""
    lc_path = ROOT / "data/gaia_lcs/SV_HV__5961_4660280176112064512.csv"
    assert lc_path.exists()
    t, m, ct, cv = load_gaia_clean(lc_path)
    res = vet_lightcurve("SV* HV 5961", t, m, ct, cv, dip_thresh_mag=0.35)
    assert res["n_epochs"] >= 150
    assert res["dip_depth_max"] >= 0.95
    assert res["resid_dip_max"] >= 0.45
    assert res["dip_dur_days"] >= 120.0
    assert res["delta_color"] is not None and res["delta_color"] >= 0.30
    assert res["color_reddening_p"] is not None and res["color_reddening_p"] < 1e-3


def test_live_vetoed_control_lha120_s26() -> None:
    """Verify that periodic LMC RSG LHA 120-S 26 is cleanly vetoed (high LS power, low residual, no reddening)."""
    lc_path = ROOT / "data/gaia_lcs/LHA_120-S__26_4658750338777798400.csv"
    assert lc_path.exists()
    t, m, ct, cv = load_gaia_clean(lc_path)
    res = vet_lightcurve("LHA 120-S 26", t, m, ct, cv, dip_thresh_mag=0.35)
    assert res["ls_peak"] > 0.75
    assert res["resid_dip_max"] < 0.25
    assert res["delta_color"] is not None and res["delta_color"] < 0.05
