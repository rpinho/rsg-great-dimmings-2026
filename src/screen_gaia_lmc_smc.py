"""Screen 4,213 confirmed LMC + SMC RSGs against Gaia vari_summary (VizieR I/358/varisum)."""
from __future__ import annotations

import io
import pathlib
import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

DATA_DIR = pathlib.Path(__file__).resolve().parents[1] / "data"
VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

COLS = [
    "Source", "RA_ICRS", "DE_ICRS", "NG", "DurG",
    "Gmagmin", "Gmagmax", "Gmagmed", "dGmag", "tdGmag",
    "GmagSkew", "GmagAbbe", "iqrGmag",
    "BPmagmed", "BPmagmax", "dBPmag",
    "RPmagmed", "RPmagmax", "dRPmag",
    "VLPV", "VEB",
]


def fetch_varisum_cone(center: str, radius_deg: float, g_max: float = 16.0, dg_min: float = 0.5) -> pd.DataFrame:
    params = {
        "-source": "I/358/varisum",
        "-c": center,
        "-c.rd": f"{radius_deg}",
        "Gmagmed": f"<{g_max}",
        "dGmag": f">={dg_min}",
        "-out": ",".join(COLS),
        "-out.max": "50000",
    }
    r = requests.get(VIZIER_URL, params=params, timeout=60)
    r.raise_for_status()
    lines = [ln for ln in r.text.splitlines() if ln and not ln.startswith("#")]
    if len(lines) < 4:
        return pd.DataFrame()
    df = pd.read_csv(io.StringIO("\n".join([lines[0]] + lines[3:])), sep="\t")
    for c in df.columns:
        if c != "Source":
            df[c] = pd.to_numeric(df[c], errors="coerce")
    df["Source"] = df["Source"].astype(str).str.strip()
    return df


def sph_to_cart(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    ra = np.deg2rad(ra_deg)
    dec = np.deg2rad(dec_deg)
    return np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def crossmatch(rsg_df: pd.DataFrame, gaia_df: pd.DataFrame, max_arcsec: float = 2.0) -> pd.DataFrame:
    if len(rsg_df) == 0 or len(gaia_df) == 0:
        return pd.DataFrame()
    tree = cKDTree(sph_to_cart(gaia_df["RA_ICRS"].values, gaia_df["DE_ICRS"].values))
    max_chord = 2.0 * np.sin(np.deg2rad(max_arcsec / 3600.0) / 2.0)
    dists, idxs = tree.query(sph_to_cart(rsg_df["ra"].values, rsg_df["dec"].values), distance_upper_bound=max_chord)
    mask = np.isfinite(dists)
    matched_rsg = rsg_df.iloc[mask].reset_index(drop=True)
    matched_gaia = gaia_df.iloc[idxs[mask]].reset_index(drop=True)
    out = pd.concat([matched_rsg, matched_gaia], axis=1)
    out["match_sep_arcsec"] = 2.0 * np.arcsin(np.clip(dists[mask] / 2.0, 0, 1)) * 180.0 / np.pi * 3600.0
    return out


def main() -> None:
    master = pd.read_csv(DATA_DIR / "rsg_master_catalog.csv")
    print("Fetching VizieR I/358/varisum for LMC (6.5 deg, Gmed<16, dG>=0.5)...")
    g_lmc = fetch_varisum_cone("80.894 -69.756", 6.5, g_max=16.0, dg_min=0.5)
    print(f"  LMC variable stars: {len(g_lmc)}")

    print("Fetching VizieR I/358/varisum for SMC (4.5 deg, Gmed<16.5, dG>=0.5)...")
    g_smc = fetch_varisum_cone("13.158 -72.800", 4.5, g_max=16.5, dg_min=0.5)
    print(f"  SMC variable stars: {len(g_smc)}")

    m_lmc = crossmatch(master[master["galaxy"] == "LMC"], g_lmc, max_arcsec=2.0)
    m_smc = crossmatch(master[master["galaxy"] == "SMC"], g_smc, max_arcsec=2.0)
    matched = pd.concat([m_lmc, m_smc], ignore_index=True)

    # Compute Great Dimming metrics
    matched["dip_depth_g"] = matched["Gmagmax"] - matched["Gmagmed"]
    matched["bright_exc_g"] = matched["Gmagmed"] - matched["Gmagmin"]
    matched["dip_asym"] = matched["dip_depth_g"] / np.maximum(matched["bright_exc_g"], 0.05)
    matched["dip_depth_bp"] = matched["BPmagmax"] - matched["BPmagmed"]
    matched["dip_depth_rp"] = matched["RPmagmax"] - matched["RPmagmed"]
    matched["reddening_excess"] = matched["dip_depth_bp"] - matched["dip_depth_rp"]
    matched["dip_over_iqr"] = matched["dip_depth_g"] / np.maximum(matched["iqrGmag"], 0.05)

    out_all = DATA_DIR / "gaia_lmc_smc_rsg_varisum.csv"
    matched.to_csv(out_all, index=False)
    print(f"Cross-matched {len(matched)} confirmed LMC+SMC RSGs with dGmag >= 0.5 mag.")

    # Betelgeuse-like Great Dimming filter:
    # Deep downward drop (>= 0.8 mag), strongly positive skew (>= 0.8), asymmetric (dip_asym >= 1.8),
    # coherent smooth variability (GmagAbbe <= 0.65), not an eclipsing binary (VEB == 0), reddening > 0
    cands = matched[
        (matched["dip_depth_g"] >= 0.80)
        & (matched["GmagSkew"] >= 0.80)
        & (matched["dip_asym"] >= 1.80)
        & (matched["GmagAbbe"] <= 0.65)
        & (matched["VEB"].fillna(0) == 0)
    ].sort_values(by=["dip_depth_g", "GmagSkew"], ascending=False)

    out_cands = DATA_DIR / "gaia_lmc_smc_dip_candidates.csv"
    cands.to_csv(out_cands, index=False)
    print(f"Found {len(cands)} Betelgeuse-like Great Dimming candidates in LMC+SMC RSGs!")
    cols = [
        "name", "galaxy", "Source", "Gmagmed", "dip_depth_g", "bright_exc_g",
        "dip_asym", "GmagSkew", "GmagAbbe", "iqrGmag", "reddening_excess",
        "VLPV", "rank_or_class", "sptype",
    ]
    if len(cands) > 0:
        print(cands[cols].head(25).to_string(index=False))


if __name__ == "__main__":
    main()
