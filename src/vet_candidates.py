"""Quantitative vetting of top LMC (Gaia DR3) and M33 (ZTF DR24) RSG Great Dimming candidates."""
from __future__ import annotations

import json
import pathlib
import numpy as np
import pandas as pd
from scipy.signal import lombscargle
from scipy.stats import mannwhitneyu, skew

DATA_DIR = pathlib.Path(__file__).resolve().parents[1] / "data"


def fit_best_sinusoid(t: np.ndarray, y: np.ndarray, period: float) -> tuple[np.ndarray, float]:
    """Fit y = a*cos(wt) + b*sin(wt) + c via linear least squares."""
    w = 2.0 * np.pi / period
    X = np.column_stack([np.cos(w * t), np.sin(w * t), np.ones_like(t)])
    coef, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    model = X @ coef
    amp = float(np.hypot(coef[0], coef[1]))
    return model, amp


def vet_lightcurve(
    name: str,
    t: np.ndarray,
    mag: np.ndarray,
    color_t: np.ndarray | None = None,
    color_val: np.ndarray | None = None,
    dip_thresh_mag: float = 0.35,
) -> dict:
    order = np.argsort(t)
    t, mag = t[order], mag[order]
    n = len(t)
    med = float(np.median(mag))
    iqr = float(np.percentile(mag, 75) - np.percentile(mag, 25))
    p05 = float(np.percentile(mag, 5))
    p98 = float(np.percentile(mag, 98))
    max_mag = float(np.max(mag))
    dip_depth = max_mag - med
    robust_dip_depth = p98 - med
    bright_exc = med - p05
    asym = dip_depth / max(bright_exc, 0.05)
    sk = float(skew(mag))

    # Von Neumann ratio
    var = float(np.var(mag))
    eta = float(np.mean(np.diff(mag) ** 2) / var) if var > 1e-6 else 2.0

    # Lomb-Scargle periodogram (50 - 1200 days)
    t0 = t - t.mean()
    y0 = mag - mag.mean()
    periods = np.linspace(50.0, 1200.0, 3000)
    freqs = 2.0 * np.pi / periods
    pgram = lombscargle(t0, y0, freqs, precenter=True, normalize=True)
    idx_best = int(np.argmax(pgram))
    ls_peak = float(pgram[idx_best])
    ls_period = float(periods[idx_best])

    # Subtract best sinusoid to check for episodic residual dimming (Betelgeuse test!)
    sin_model, sin_amp = fit_best_sinusoid(t, mag, ls_period)
    resid = mag - sin_model
    resid_med = float(np.median(resid))
    resid_dip_max = float(np.max(resid) - resid_med)
    resid_p98 = float(np.percentile(resid, 98) - resid_med)
    resid_skew = float(skew(resid))

    # Identify deepest coherent dip window (epochs > med + dip_thresh_mag around t_peak)
    idx_max = int(np.argmax(mag))
    t_peak = float(t[idx_max])
    # Expand left and right from idx_max while mag > med + dip_thresh_mag (allowing gaps up to 90d)
    faint_mask = mag >= (med + dip_thresh_mag)
    faint_idx = np.where(faint_mask)[0]
    dip_start, dip_end, dip_dur, n_in_dip = t_peak, t_peak, 0.0, 0
    ingress_dur, egress_dur = np.nan, np.nan
    if len(faint_idx) > 0:
        splits = np.where(np.diff(t[faint_idx]) > 100.0)[0] + 1
        clusters = np.split(faint_idx, splits)
        for c in clusters:
            if idx_max in c:
                dip_start = float(t[c[0]])
                dip_end = float(t[c[-1]])
                dip_dur = dip_end - dip_start
                n_in_dip = int(len(c))
                ingress_dur = t_peak - dip_start
                egress_dur = dip_end - t_peak
                break

    # Color reddening check during [dip_start, dip_end] vs outside
    delta_color = np.nan
    color_p = np.nan
    base_color = np.nan
    dip_color = np.nan
    if color_t is not None and color_val is not None and len(color_t) >= 10:
        in_win = (color_t >= dip_start - 15.0) & (color_t <= dip_end + 15.0)
        out_win = ~in_win
        if in_win.sum() >= 3 and out_win.sum() >= 5:
            base_color = float(np.median(color_val[out_win]))
            dip_color = float(np.median(color_val[in_win]))
            delta_color = dip_color - base_color
            _, pval = mannwhitneyu(color_val[in_win], color_val[out_win], alternative="greater")
            color_p = float(pval)

    return {
        "name": name,
        "n_epochs": n,
        "span_days": float(t[-1] - t[0]),
        "med_mag": round(med, 3),
        "iqr_mag": round(iqr, 3),
        "max_mag": round(max_mag, 3),
        "dip_depth_max": round(dip_depth, 3),
        "dip_depth_p98": round(robust_dip_depth, 3),
        "dip_over_iqr": round(dip_depth / max(iqr, 0.02), 1),
        "dip_asym": round(asym, 2),
        "skew": round(sk, 2),
        "von_neumann_eta": round(eta, 3),
        "t_peak": round(t_peak, 1),
        "dip_start": round(dip_start, 1),
        "dip_end": round(dip_end, 1),
        "dip_dur_days": round(dip_dur, 1),
        "n_in_dip": n_in_dip,
        "ingress_days": round(ingress_dur, 1) if np.isfinite(ingress_dur) else None,
        "egress_days": round(egress_dur, 1) if np.isfinite(egress_dur) else None,
        "ls_peak": round(ls_peak, 3),
        "ls_period_days": round(ls_period, 1),
        "sin_amp": round(sin_amp, 3),
        "resid_dip_max": round(resid_dip_max, 3),
        "resid_dip_p98": round(resid_p98, 3),
        "resid_skew": round(resid_skew, 2),
        "base_color": round(base_color, 3) if np.isfinite(base_color) else None,
        "dip_color": round(dip_color, 3) if np.isfinite(dip_color) else None,
        "delta_color": round(delta_color, 3) if np.isfinite(delta_color) else None,
        "color_reddening_p": float(f"{color_p:.2e}") if np.isfinite(color_p) else None,
    }


def load_gaia_clean(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    df = pd.read_csv(path)
    for c in ("TimeG", "Gmag", "BPmag", "RPmag", "RFG"):
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    g = df.dropna(subset=["TimeG", "Gmag"]).copy()
    # Reject obvious single-transit bad Gmag glitches where BP & RP are normal (e.g. HV 1001 G=15.33 while RP=10.64!)
    if "RPmag" in g.columns:
        g_minus_rp = g["Gmag"] - g["RPmag"]
        med_grp = g_minus_rp.median()
        bad = g["RPmag"].notna() & ((g_minus_rp - med_grp).abs() > 1.5)
        if bad.any():
            print(f"  [QC] Filtered {int(bad.sum())} bad-G/normal-RP outlier transit(s) in {path.name}")
            g = g[~bad]
    c_df = g.dropna(subset=["BPmag", "RPmag"])
    return (
        g["TimeG"].to_numpy(float),
        g["Gmag"].to_numpy(float),
        c_df["TimeG"].to_numpy(float),
        (c_df["BPmag"] - c_df["RPmag"]).to_numpy(float),
    )


def load_ztf_clean(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    df = pd.read_csv(path)
    # Primary zr OID
    zr_all = df[df["filtercode"] == "zr"]
    zr_oid = zr_all["oid"].value_counts().index[0]
    zr = zr_all[zr_all["oid"] == zr_oid].sort_values("mjd")

    # Primary zi OID for r-i color (match within 5 days)
    zi_all = df[df["filtercode"] == "zi"]
    ct, cv = np.array([]), np.array([])
    if not zi_all.empty:
        zi_oid = zi_all["oid"].value_counts().index[0]
        zi = zi_all[zi_all["oid"] == zi_oid].sort_values("mjd")
        t_r, m_r = zr["mjd"].to_numpy(float), zr["mag"].to_numpy(float)
        t_i, m_i = zi["mjd"].to_numpy(float), zi["mag"].to_numpy(float)
        c_ts, c_vs = [], []
        for ti, mi in zip(t_i, m_i):
            idx = int(np.argmin(np.abs(t_r - ti)))
            if abs(t_r[idx] - ti) <= 5.0:
                c_ts.append(0.5 * (ti + t_r[idx]))
                c_vs.append(m_r[idx] - mi)
        ct, cv = np.array(c_ts), np.array(c_vs)

    return zr["mjd"].to_numpy(float), zr["mag"].to_numpy(float), ct, cv


def main() -> None:
    results = []

    gaia_targets = [
        ("SV* HV 5961 (LMC)", DATA_DIR / "gaia_lcs/SV_HV__5961_4660280176112064512.csv"),
        ("LHA 120-S 26 (LMC)", DATA_DIR / "gaia_lcs/LHA_120-S__26_4658750338777798400.csv"),
        ("SV* HV 1001 (LMC)", DATA_DIR / "gaia_lcs/SV_HV__1001_4660103635770927872.csv"),
    ]
    for label, path in gaia_targets:
        t, m, ct, cv = load_gaia_clean(path)
        res = vet_lightcurve(label, t, m, ct, cv, dip_thresh_mag=0.35)
        results.append(res)

    ztf_targets = [
        ("2MASS J01331427+3029527 (M33)", DATA_DIR / "ztf_simbad_lcs/2MASS_J01331427_3029527.csv"),
        ("2MASS J01340055+3029508 (M33)", DATA_DIR / "ztf_simbad_lcs/2MASS_J01340055_3029508.csv"),
        ("2MASS J01332139+3040453 (M33)", DATA_DIR / "ztf_simbad_lcs/2MASS_J01332139_3040453.csv"),
    ]
    for label, path in ztf_targets:
        t, m, ct, cv = load_ztf_clean(path)
        res = vet_lightcurve(label, t, m, ct, cv, dip_thresh_mag=0.45)
        results.append(res)

    out_path = DATA_DIR / "vetted_candidates.json"
    out_path.write_text(json.dumps(results, indent=2))
    df = pd.DataFrame(results)
    cols = [
        "name", "n_epochs", "med_mag", "iqr_mag", "dip_depth_max", "dip_depth_p98",
        "dip_over_iqr", "skew", "dip_dur_days", "n_in_dip", "ls_peak", "ls_period_days",
        "resid_dip_max", "delta_color", "color_reddening_p",
    ]
    print(df[cols].to_string(index=False))


if __name__ == "__main__":
    main()
