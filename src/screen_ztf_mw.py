"""Sweep Milky Way confirmed RSGs (Dec > -30) in live ZTF IRSA multi-band light curves."""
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
LC_DIR = DATA_DIR / "ztf_lcs"
ZTF_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"


def fetch_ztf_lc(ra: float, dec: float, radius_deg: float = 0.0014) -> pd.DataFrame:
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
    return df


def analyze_band_lc(mjd: np.ndarray, mag: np.ndarray, magerr: np.ndarray) -> dict:
    order = np.argsort(mjd)
    mjd, mag, magerr = mjd[order], mag[order], magerr[order]
    n = len(mjd)
    if n < 20:
        return {"n": n, "valid": False}

    med = float(np.median(mag))
    p05 = float(np.percentile(mag, 5))
    p95 = float(np.percentile(mag, 95))
    p98 = float(np.percentile(mag, 98))
    iqr = float(np.percentile(mag, 75) - np.percentile(mag, 25))
    dip_depth = p98 - med
    bright_exc = med - p05
    asym = dip_depth / max(bright_exc, 0.05)
    sk = float(skew(mag))

    # Count epochs in deep faint tail (> med + max(0.5, 2.5*iqr)) and measure contiguous duration
    thresh = med + max(0.5, 2.0 * iqr)
    faint_idx = np.where(mag >= thresh)[0]
    n_faint = int(len(faint_idx))
    max_cluster_dur = 0.0
    n_clusters = 0
    best_t_min = float(mjd[np.argmax(mag)])
    if n_faint >= 3:
        # Group faint epochs separated by <= 120 days
        splits = np.where(np.diff(mjd[faint_idx]) > 120.0)[0] + 1
        clusters = np.split(faint_idx, splits)
        n_clusters = len([c for c in clusters if len(c) >= 3])
        for c in clusters:
            if len(c) >= 3:
                dur = float(mjd[c[-1]] - mjd[c[0]])
                if dur > max_cluster_dur:
                    max_cluster_dur = dur

    # Lomb-Scargle periodicity check (periods 50 to 1200 days)
    t_zero = mjd - mjd.mean()
    y_zero = mag - mag.mean()
    y_var = float(np.var(y_zero))
    ls_peak_norm = 0.0
    ls_best_period = np.nan
    if y_var > 1e-6 and (mjd[-1] - mjd[0]) > 200:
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
        "bright_exc": bright_exc,
        "dip_asym": asym,
        "skew": sk,
        "n_faint": n_faint,
        "n_clusters": n_clusters,
        "max_cluster_dur": max_cluster_dur,
        "t_deepest_mjd": best_t_min,
        "ls_peak": ls_peak_norm,
        "ls_period": ls_best_period,
    }


def process_star(row_dict: dict) -> dict | None:
    name = str(row_dict["name"])
    ra, dec = float(row_dict["ra"]), float(row_dict["dec"])
    try:
        df = fetch_ztf_lc(ra, dec)
    except Exception:
        return None
    if df.empty or "filtercode" not in df.columns:
        return None

    res = {
        "name": name,
        "ra": ra,
        "dec": dec,
        "sptype": row_dict.get("sptype", ""),
        "rank_or_class": row_dict.get("rank_or_class", ""),
        "ks_mag": row_dict.get("ks_mag", np.nan),
        "n_total": len(df),
    }

    best_dip = 0.0
    for band in ("zr", "zg", "zi"):
        sub = df[df["filtercode"] == band]
        stats = analyze_band_lc(
            sub["mjd"].to_numpy(dtype=float),
            sub["mag"].to_numpy(dtype=float),
            sub["magerr"].to_numpy(dtype=float),
        )
        for k, v in stats.items():
            res[f"{band}_{k}"] = v
        if stats.get("valid") and stats["dip_depth"] > best_dip:
            best_dip = stats["dip_depth"]

    res["best_dip_depth"] = best_dip
    if best_dip >= 0.70:
        safe = "".join(c if c.isalnum() or c in "-_" else "_" for c in name)
        LC_DIR.mkdir(parents=True, exist_ok=True)
        df.to_csv(LC_DIR / f"{safe}.csv", index=False)
    return res


def main() -> None:
    master = pd.read_csv(DATA_DIR / "rsg_master_catalog.csv")
    mw = master[(master["galaxy"] == "MW") & (master["dec"] > -30.0)].copy()
    print(f"Sweeping {len(mw)} Milky Way RSGs (Dec > -30) in ZTF IRSA...")

    rows = mw.to_dict(orient="records")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
        for i, res in enumerate(ex.map(process_star, rows), 1):
            if res is not None:
                results.append(res)
            if i % 100 == 0 or i == len(rows):
                print(f"  Progress: {i}/{len(rows)} queried, {len(results)} with ZTF LCs")

    out_df = pd.DataFrame(results)
    out_all = DATA_DIR / "ztf_mw_rsg_summary.csv"
    out_df.to_csv(out_all, index=False)
    print(f"Saved {len(out_df)} ZTF MW RSG light-curve summaries to {out_all}")

    # Filter for unsaturated, asymmetric, deep dip candidates
    if not out_df.empty:
        cands = out_df[
            (out_df["best_dip_depth"] >= 0.75)
            & (
                ((out_df.get("zr_valid", False) == True) & (out_df.get("zr_med_mag", 0) >= 12.0) & (out_df.get("zr_dip_depth", 0) >= 0.75) & (out_df.get("zr_n_faint", 0) >= 5))
                | ((out_df.get("zg_valid", False) == True) & (out_df.get("zg_med_mag", 0) >= 12.2) & (out_df.get("zg_dip_depth", 0) >= 0.85) & (out_df.get("zg_n_faint", 0) >= 5))
            )
        ].sort_values(by="best_dip_depth", ascending=False)
        out_cands = DATA_DIR / "ztf_mw_dip_candidates.csv"
        cands.to_csv(out_cands, index=False)
        print(f"Found {len(cands)} ZTF MW unsaturated deep-dip candidates!")
        cols = [
            "name", "sptype", "rank_or_class", "zr_med_mag", "zr_dip_depth", "zr_dip_asym",
            "zr_skew", "zr_n_faint", "zr_max_cluster_dur", "zr_ls_peak", "zr_ls_period",
            "zg_med_mag", "zg_dip_depth", "zg_skew",
        ]
        avail = [c for c in cols if c in cands.columns]
        if len(cands) > 0:
            print(cands[avail].head(25).to_string(index=False))


if __name__ == "__main__":
    main()
