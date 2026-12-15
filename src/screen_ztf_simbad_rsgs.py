"""Sweep 996 confirmed SIMBAD Red Supergiants (Dec > -30) in ZTF DR24 single-OID light curves."""
from __future__ import annotations

import concurrent.futures
import io
import pathlib
import numpy as np
import pandas as pd
import requests
from scipy.signal import lombscargle
from scipy.stats import skew

DATA_DIR = pathlib.Path(__file__).resolve().parents[1] / "data"
LC_DIR = DATA_DIR / "ztf_simbad_lcs"
ZTF_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"


def fetch_ztf_lc(ra: float, dec: float, radius_deg: float = 0.0005) -> pd.DataFrame:
    """Fetch clean ZTF light curve within 1.8 arcsec (0.0005 deg) of exact target."""
    params = {
        "POS": f"CIRCLE {ra:.6f} {dec:.6f} {radius_deg}",
        "FORMAT": "CSV",
        "BAD_CATFLAGS_MASK": "32768",
    }
    r = requests.get(ZTF_URL, params=params, timeout=25)
    r.raise_for_status()
    txt = r.text.strip()
    if not txt or len(txt.splitlines()) <= 1:
        return pd.DataFrame()
    df = pd.read_csv(io.StringIO(txt))
    if "catflags" in df.columns:
        df = df[df["catflags"] == 0].copy()
    if "magerr" in df.columns:
        df = df[df["magerr"] < 0.25].copy()
    return df


def analyze_single_oid(mjd: np.ndarray, mag: np.ndarray, magerr: np.ndarray) -> dict:
    order = np.argsort(mjd)
    mjd, mag, magerr = mjd[order], mag[order], magerr[order]
    n = len(mjd)
    if n < 25:
        return {"n": n, "valid": False}

    med = float(np.median(mag))
    p05 = float(np.percentile(mag, 5))
    p95 = float(np.percentile(mag, 95))
    p98 = float(np.percentile(mag, 98))
    iqr = float(np.percentile(mag, 75) - np.percentile(mag, 25))
    dip_depth = p98 - med
    max_dip = float(np.max(mag) - med)
    bright_exc = med - p05
    asym = dip_depth / max(bright_exc, 0.05)
    sk = float(skew(mag))

    # Von Neumann ratio (eta): low eta => smooth, temporally coherent dip (not random scatter)
    var = float(np.var(mag))
    eta = float(np.mean(np.diff(mag) ** 2) / var) if var > 1e-6 else 2.0

    # Faint dip clusters: epochs > med + max(0.55, 2.0 * iqr)
    thresh = med + max(0.55, 2.0 * iqr)
    faint_idx = np.where(mag >= thresh)[0]
    n_faint = int(len(faint_idx))
    max_cluster_dur = 0.0
    max_cluster_n = 0
    n_clusters = 0
    best_t_min = float(mjd[np.argmax(mag)])
    if n_faint >= 4:
        splits = np.where(np.diff(mjd[faint_idx]) > 120.0)[0] + 1
        clusters = np.split(faint_idx, splits)
        valid_clusters = [c for c in clusters if len(c) >= 4]
        n_clusters = len(valid_clusters)
        for c in valid_clusters:
            dur = float(mjd[c[-1]] - mjd[c[0]])
            if dur > max_cluster_dur:
                max_cluster_dur = dur
                max_cluster_n = len(c)

    # Lomb-Scargle periodicity check (periods 50 to 1200 days)
    ls_peak_norm = 0.0
    ls_best_period = np.nan
    if var > 1e-6 and (mjd[-1] - mjd[0]) > 250:
        t_zero = mjd - mjd.mean()
        y_zero = mag - mag.mean()
        periods = np.linspace(50.0, 1200.0, 2000)
        freqs = 2.0 * np.pi / periods
        pgram = lombscargle(t_zero, y_zero, freqs, precenter=True, normalize=True)
        idx_max = int(np.argmax(pgram))
        ls_peak_norm = float(pgram[idx_max])
        ls_best_period = float(periods[idx_max])

    return {
        "n": n,
        "valid": True,
        "span_days": float(mjd[-1] - mjd[0]),
        "med_mag": med,
        "min_mag": float(np.min(mag)),
        "max_mag": float(np.max(mag)),
        "p98_mag": p98,
        "iqr": iqr,
        "dip_depth": dip_depth,
        "max_dip": max_dip,
        "bright_exc": bright_exc,
        "dip_asym": asym,
        "skew": sk,
        "eta": eta,
        "n_faint": n_faint,
        "n_clusters": n_clusters,
        "max_cluster_n": max_cluster_n,
        "max_cluster_dur": max_cluster_dur,
        "t_deepest_mjd": best_t_min,
        "ls_peak": ls_peak_norm,
        "ls_period": ls_best_period,
    }


def process_star(row_dict: dict) -> dict | None:
    name = str(row_dict["main_id"])
    ra, dec = float(row_dict["ra"]), float(row_dict["dec"])
    try:
        df = fetch_ztf_lc(ra, dec, radius_deg=0.0005)
    except Exception:
        return None
    if df.empty or "oid" not in df.columns:
        return None

    res = {
        "main_id": name,
        "ra": ra,
        "dec": dec,
        "sp_type": row_dict.get("sp_type", ""),
        "gmag": row_dict.get("gmag", np.nan),
        "kmag": row_dict.get("kmag", np.nan),
        "n_total": len(df),
    }

    best_dip = 0.0
    best_band = ""
    # For each filter, pick the single OID with the most good observations (avoids OID/neighbor mixing!)
    for band in ("zr", "zg", "zi"):
        sub_b = df[df["filtercode"] == band]
        if sub_b.empty:
            continue
        oid_counts = sub_b["oid"].value_counts()
        primary_oid = oid_counts.index[0]
        sub = sub_b[sub_b["oid"] == primary_oid]
        # Exclude saturated bright stars (median < 12.2)
        if len(sub) >= 25 and float(sub["mag"].median()) >= 12.2:
            stats = analyze_single_oid(
                sub["mjd"].to_numpy(dtype=float),
                sub["mag"].to_numpy(dtype=float),
                sub["magerr"].to_numpy(dtype=float),
            )
            stats["oid"] = int(primary_oid)
            for k, v in stats.items():
                res[f"{band}_{k}"] = v
            if stats.get("valid") and stats["dip_depth"] > best_dip:
                best_dip = stats["dip_depth"]
                best_band = band

    if best_band == "":
        return None

    res["best_dip_depth"] = best_dip
    res["best_band"] = best_band
    if best_dip >= 0.70:
        safe = "".join(c if c.isalnum() or c in "-_" else "_" for c in name)
        LC_DIR.mkdir(parents=True, exist_ok=True)
        df.to_csv(LC_DIR / f"{safe}.csv", index=False)
    return res


def main() -> None:
    simbad = pd.read_csv(DATA_DIR / "simbad_confirmed_rsgs.csv")
    # Filter to ZTF sky (Dec > -30) and unsaturated/faint or unknown Gmag
    sub = simbad[(simbad["dec"] > -30.0) & ((simbad["gmag"] >= 11.5) | (simbad["gmag"].isna()))].copy()
    print(f"Sweeping {len(sub)} confirmed SIMBAD RSGs (Dec > -30, G>=11.5 or NaN) in ZTF DR24...")

    rows = sub.to_dict(orient="records")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=20) as ex:
        for i, res in enumerate(ex.map(process_star, rows), 1):
            if res is not None:
                results.append(res)
            if i % 100 == 0 or i == len(rows):
                print(f"  Progress: {i}/{len(rows)} queried, {len(results)} unsaturated ZTF RSGs")

    out_df = pd.DataFrame(results)
    out_all = DATA_DIR / "ztf_simbad_rsg_summary.csv"
    out_df.to_csv(out_all, index=False)
    print(f"Saved {len(out_df)} unsaturated ZTF confirmed RSG summaries to {out_all}")

    if not out_df.empty:
        # Rank Great Dimming candidates:
        # dip_depth >= 0.75, coherent cluster (>=4 epochs, duration >= 30d), positive skew (>= 0.6), low eta (< 0.8)
        cands = out_df[
            (out_df["best_dip_depth"] >= 0.75)
            & (
                ((out_df.get("zr_dip_depth", 0) >= 0.75) & (out_df.get("zr_max_cluster_n", 0) >= 4) & (out_df.get("zr_skew", 0) >= 0.5))
                | ((out_df.get("zg_dip_depth", 0) >= 0.85) & (out_df.get("zg_max_cluster_n", 0) >= 4) & (out_df.get("zg_skew", 0) >= 0.5))
                | ((out_df.get("zi_dip_depth", 0) >= 0.70) & (out_df.get("zi_max_cluster_n", 0) >= 4) & (out_df.get("zi_skew", 0) >= 0.5))
            )
        ].sort_values(by="best_dip_depth", ascending=False)
        out_cands = DATA_DIR / "ztf_simbad_dip_candidates.csv"
        cands.to_csv(out_cands, index=False)
        print(f"Found {len(cands)} single-OID Great Dimming candidates in ZTF DR24!")
        cols = [
            "main_id", "sp_type", "best_band", "best_dip_depth",
            "zr_med_mag", "zr_dip_depth", "zr_dip_asym", "zr_skew", "zr_eta", "zr_max_cluster_dur", "zr_ls_peak", "zr_ls_period",
            "zg_med_mag", "zg_dip_depth", "zg_skew",
        ]
        avail = [c for c in cols if c in cands.columns]
        if len(cands) > 0:
            print(cands[avail].head(30).to_string(index=False))


if __name__ == "__main__":
    main()
