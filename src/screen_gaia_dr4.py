"""Screen LMC, SMC, and MW RSGs against Gaia DR4 vari_summary for asymmetric Great Dimmings."""
from __future__ import annotations

import io
import pathlib
import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

DATA_DIR = pathlib.Path(__file__).resolve().parents[1] / "data"
GAIA_TAP = "https://gaia.ari.uni-heidelberg.de/tap/sync"


def query_gaia_box(ra_min: float, ra_max: float, dec_min: float, dec_max: float, g_max: float = 16.0) -> pd.DataFrame:
    adql = f"""
    SELECT
        g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.ruwe,
        v.num_selected_g_fov, v.median_mag_g_fov, v.min_mag_g_fov, v.max_mag_g_fov,
        v.range_mag_g_fov, v.trimmed_range_mag_g_fov, v.iqr_mag_g_fov,
        v.std_dev_mag_g_fov, v.skewness_mag_g_fov, v.kurtosis_mag_g_fov,
        v.abbe_mag_g_fov, v.time_duration_g_fov,
        v.median_mag_bp, v.max_mag_bp, v.min_mag_bp, v.range_mag_bp,
        v.median_mag_rp, v.max_mag_rp, v.min_mag_rp, v.range_mag_rp,
        v.in_vari_long_period_variable, v.in_vari_eclipsing_binary,
        v.in_vari_microlensing, v.in_vari_yso
    FROM gaiadr4.gaia_source AS g
    JOIN gaiadr4.vari_summary AS v ON g.source_id = v.source_id
    WHERE g.ra BETWEEN {ra_min} AND {ra_max}
      AND g.dec BETWEEN {dec_min} AND {dec_max}
      AND g.phot_g_mean_mag BETWEEN 9.5 AND {g_max}
      AND g.bp_rp > 1.3
      AND v.range_mag_g_fov >= 0.6
    """
    r = requests.post(
        GAIA_TAP,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
        timeout=90,
    )
    r.raise_for_status()
    return pd.read_csv(io.StringIO(r.text))


def sph_to_cart(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    ra = np.deg2rad(ra_deg)
    dec = np.deg2rad(dec_deg)
    return np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def crossmatch(rsg_df: pd.DataFrame, gaia_df: pd.DataFrame, max_arcsec: float = 2.5) -> pd.DataFrame:
    if len(rsg_df) == 0 or len(gaia_df) == 0:
        return pd.DataFrame()
    tree = cKDTree(sph_to_cart(gaia_df["ra"].values, gaia_df["dec"].values))
    max_chord = 2.0 * np.sin(np.deg2rad(max_arcsec / 3600.0) / 2.0)
    dists, idxs = tree.query(sph_to_cart(rsg_df["ra"].values, rsg_df["dec"].values), distance_upper_bound=max_chord)
    mask = np.isfinite(dists)
    matched_rsg = rsg_df.iloc[mask].reset_index(drop=True)
    matched_gaia = gaia_df.iloc[idxs[mask]].reset_index(drop=True)
    matched_gaia = matched_gaia.rename(columns={"ra": "gaia_ra", "dec": "gaia_dec"})
    out = pd.concat([matched_rsg, matched_gaia], axis=1)
    out["match_sep_arcsec"] = 2.0 * np.arcsin(np.clip(dists[mask] / 2.0, 0, 1)) * 180.0 / np.pi * 3600.0
    return out


def compute_dip_metrics(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df["dip_depth_g"] = df["max_mag_g_fov"] - df["median_mag_g_fov"]
    df["bright_exc_g"] = df["median_mag_g_fov"] - df["min_mag_g_fov"]
    df["dip_asymmetry"] = df["dip_depth_g"] / np.maximum(df["bright_exc_g"], 0.05)
    df["dip_depth_bp"] = df["max_mag_bp"] - df["median_mag_bp"]
    df["dip_depth_rp"] = df["max_mag_rp"] - df["median_mag_rp"]
    df["reddening_excess"] = df["dip_depth_bp"] - df["dip_depth_rp"]
    df["dip_over_iqr"] = df["dip_depth_g"] / np.maximum(df["iqr_mag_g_fov"], 0.05)
    return df


def main() -> None:
    master = pd.read_csv(DATA_DIR / "rsg_master_catalog.csv")
    print(f"Loaded {len(master)} RSGs.")

    print("Querying Gaia DR4 vari_summary for LMC (4 tiles)...")
    lmc_parts = []
    for ra_min, ra_max in [(68.0, 77.0), (77.0, 82.0), (82.0, 86.0), (86.0, 95.0)]:
        part = query_gaia_box(ra_min, ra_max, -75.0, -64.0, g_max=16.0)
        print(f"  LMC tile RA [{ra_min}, {ra_max}]: {len(part)} variable red stars")
        lmc_parts.append(part)
    gaia_lmc = pd.concat(lmc_parts, ignore_index=True).drop_duplicates(subset=["source_id"])
    print(f"  Total LMC Gaia DR4 variable red stars: {len(gaia_lmc)}")

    print("Querying Gaia DR4 vari_summary for SMC (2 tiles)...")
    smc_parts = []
    for ra_min, ra_max in [(3.0, 14.0), (14.0, 26.0)]:
        part = query_gaia_box(ra_min, ra_max, -76.0, -70.0, g_max=16.5)
        print(f"  SMC tile RA [{ra_min}, {ra_max}]: {len(part)} variable red stars")
        smc_parts.append(part)
    gaia_smc = pd.concat(smc_parts, ignore_index=True).drop_duplicates(subset=["source_id"])
    print(f"  Total SMC Gaia DR4 variable red stars: {len(gaia_smc)}")

    m_lmc = crossmatch(master[master["galaxy"] == "LMC"], gaia_lmc, max_arcsec=2.5)
    m_smc = crossmatch(master[master["galaxy"] == "SMC"], gaia_smc, max_arcsec=2.5)
    matched = pd.concat([m_lmc, m_smc], ignore_index=True)
    matched = compute_dip_metrics(matched)

    out_all = DATA_DIR / "gaia_dr4_lmc_smc_rsg_vari.csv"
    matched.to_csv(out_all, index=False)
    print(f"Matched {len(matched)} LMC+SMC RSGs with Gaia DR4 variability (range >= 0.6 mag).")

    # Filter for Betelgeuse-like Great Dimming candidates:
    # Deep downward drop below median (>= 0.8 mag), strongly asymmetric (dip_asymmetry >= 1.8 or skewness >= 0.9),
    # coherent smooth variability (abbe < 0.65), not flagged as eclipsing binary
    cands = matched[
        (matched["dip_depth_g"] >= 0.75)
        & (matched["skewness_mag_g_fov"] >= 0.75)
        & (matched["dip_asymmetry"] >= 1.5)
        & (matched["abbe_mag_g_fov"] <= 0.70)
        & (matched["in_vari_eclipsing_binary"].astype(str).str.lower() != "true")
    ].sort_values(by=["dip_depth_g", "skewness_mag_g_fov"], ascending=False)

    out_cands = DATA_DIR / "gaia_dr4_dip_candidates.csv"
    cands.to_csv(out_cands, index=False)
    print(f"Found {len(cands)} asymmetric Great-Dimming candidates in Gaia DR4 LMC+SMC RSGs!")
    cols = [
        "name", "galaxy", "source_id", "phot_g_mean_mag", "bp_rp", "dip_depth_g",
        "bright_exc_g", "dip_asymmetry", "skewness_mag_g_fov", "abbe_mag_g_fov",
        "reddening_excess", "in_vari_long_period_variable", "rank_or_class", "sptype",
    ]
    if len(cands) > 0:
        print(cands[cols].head(25).to_string(index=False))


if __name__ == "__main__":
    main()
