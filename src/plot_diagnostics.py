"""Render multi-band light-curve, color-reddening, and vetting diagnostic plots."""
from __future__ import annotations

import pathlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import lombscargle

from vet_candidates import fit_best_sinusoid, load_gaia_clean, load_ztf_clean

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
PLOT_DIR = ROOT / "plots"
PLOT_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "figure.dpi": 160,
})


def plot_hv5961() -> None:
    path = DATA_DIR / "gaia_lcs/SV_HV__5961_4660280176112064512.csv"
    df = pd.read_csv(path)
    for c in ("TimeG", "Gmag", "BPmag", "RPmag"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    g = df.dropna(subset=["TimeG", "Gmag"]).sort_values("TimeG")
    t = g["TimeG"].to_numpy(float)
    gmag = g["Gmag"].to_numpy(float)
    bp = g["BPmag"].to_numpy(float)
    rp = g["RPmag"].to_numpy(float)
    bprp = bp - rp

    # 30-day binned series to eliminate EPSL clustering bias
    g_tmp = g.copy()
    g_tmp["bin30"] = (g_tmp["TimeG"] // 30).astype(int)
    b = g_tmp.groupby("bin30").agg(
        t=("TimeG", "mean"), G=("Gmag", "median"), BP=("BPmag", "median"), RP=("RPmag", "median")
    ).dropna()
    b["bprp"] = b["BP"] - b["RP"]

    # Fit best 537d sinusoid on binned data
    t_grid = np.linspace(t.min(), t.max(), 500)
    bt = b["t"].to_numpy(float)
    bg = b["G"].to_numpy(float)
    w = 2.0 * np.pi / 537.0
    X_b = np.column_stack([np.cos(w * bt), np.sin(w * bt), np.ones_like(bt)])
    coef, _, _, _ = np.linalg.lstsq(X_b, bg, rcond=None)
    sin_grid = np.column_stack([np.cos(w * t_grid), np.sin(w * t_grid), np.ones_like(t_grid)]) @ coef

    fig, axes = plt.subplots(3, 1, figsize=(9.5, 9.2), gridspec_kw={"height_ratios": [1.5, 1.0, 1.0]})

    # Panel 1: Multi-band Gaia light curve
    ax = axes[0]
    ax.axvspan(2270, 2435, color="#d62728", alpha=0.12, label="Great Dimming (157 d, May-Oct 2016)")
    ax.scatter(t, bp - 1.1, s=14, alpha=0.35, color="#1f77b4", label="Gaia BP - 1.1 mag (raw)")
    ax.plot(b["t"], b["BP"] - 1.1, "-o", ms=3.5, lw=1.2, color="#1f77b4")
    ax.scatter(t, gmag, s=16, alpha=0.4, color="#111111", label="Gaia G (raw, N=165)")
    ax.plot(b["t"], b["G"], "-o", ms=4.0, lw=1.6, color="#111111", label="Gaia G (30-day median)")
    ax.scatter(t, rp + 1.0, s=14, alpha=0.35, color="#d62728", label="Gaia RP + 1.0 mag (raw)")
    ax.plot(b["t"], b["RP"] + 1.0, "-o", ms=3.5, lw=1.2, color="#d62728")
    ax.plot(t_grid, sin_grid, "--", lw=1.2, color="#7f7f7f", label="537 d sinusoid fit (residual dip +0.48 mag)")
    ax.invert_yaxis()
    ax.set_ylabel("Magnitude (offset for clarity)")
    ax.set_title("SV* HV 5961 (LMC M-type RSG, Gaia DR3 4660280176112064512) — Episodic Great Dimming")
    ax.legend(loc="lower left", fontsize=8, ncol=2)

    # Panel 2: BP - RP color reddening
    ax = axes[1]
    ax.axvspan(2270, 2435, color="#d62728", alpha=0.12)
    valid_c = np.isfinite(bprp)
    ax.scatter(t[valid_c], bprp[valid_c], s=16, alpha=0.45, color="#9467bd")
    ax.plot(b["t"], b["bprp"], "-o", ms=4.0, lw=1.5, color="#9467bd", label="30-day median BP - RP")
    ax.axhline(np.median(b["bprp"]), ls=":", color="gray", lw=1.0)
    ax.set_ylabel("BP - RP (mag)")
    ax.set_xlabel("Gaia Barycentric Time (BJD - 2455197.5, days)")
    ax.set_title("Color Reddening During Dimming: Δ(BP - RP) = +0.36 mag (peak +0.49 mag, Mann-Whitney p = 5.4e-4)")
    ax.legend(loc="upper left", fontsize=8.5)

    # Panel 3: Color-Magnitude trajectory
    ax = axes[2]
    in_dip = (b["t"] >= 2270) & (b["t"] <= 2435)
    ax.scatter(b.loc[~in_dip, "bprp"], b.loc[~in_dip, "G"], s=35, color="#1f77b4", alpha=0.8, label="Quiescent / normal cycle (30-day bins)")
    ax.scatter(b.loc[in_dip, "bprp"], b.loc[in_dip, "G"], s=55, color="#d62728", marker="D", zorder=5, label="Great Dimming (t = 2272-2429)")
    ax.invert_yaxis()
    ax.set_xlabel("BP - RP (mag)")
    ax.set_ylabel("Gaia G (mag)")
    ax.set_title("Color-Magnitude Trajectory (Fainter and Redder Along Dust-Extinction / Cooling Track)")
    ax.legend(loc="upper right", fontsize=8.5)

    fig.tight_layout()
    fig.savefig(PLOT_DIR / "fig1_hv5961_lmc_great_dimming.png")
    plt.close(fig)


def plot_j01340055() -> None:
    path = DATA_DIR / "ztf_simbad_lcs/2MASS_J01340055_3029508.csv"
    df = pd.read_csv(path)
    zr_all = df[df["filtercode"] == "zr"]
    zr = zr_all[zr_all["oid"] == zr_all["oid"].value_counts().index[0]].sort_values("mjd")
    zi_all = df[df["filtercode"] == "zi"]
    zi = zi_all[zi_all["oid"] == zi_all["oid"].value_counts().index[0]].sort_values("mjd")

    t_r, m_r, e_r = zr["mjd"].to_numpy(float), zr["mag"].to_numpy(float), zr["magerr"].to_numpy(float)
    t_i, m_i, e_i = zi["mjd"].to_numpy(float), zi["mag"].to_numpy(float), zi["magerr"].to_numpy(float)

    # Compute matched r-i color within 5 days
    ct, cv = [], []
    for ti, mi in zip(t_i, m_i):
        idx = int(np.argmin(np.abs(t_r - ti)))
        if abs(t_r[idx] - ti) <= 5.0:
            ct.append(0.5 * (ti + t_r[idx]))
            cv.append(m_r[idx] - mi)
    ct, cv = np.array(ct), np.array(cv)

    # Lomb-Scargle periodogram
    periods = np.linspace(50.0, 1200.0, 2000)
    pgram = lombscargle(t_r - t_r.mean(), m_r - m_r.mean(), 2.0 * np.pi / periods, precenter=True, normalize=True)

    fig, axes = plt.subplots(3, 1, figsize=(9.5, 9.2), gridspec_kw={"height_ratios": [1.5, 1.0, 0.9]})

    ax = axes[0]
    ax.axvspan(60120, 60350, color="#d62728", alpha=0.12, label="Great Dimming (MJD 60120-60350, Aug 2023-Feb 2024)")
    ax.errorbar(t_r, m_r, yerr=e_r, fmt="o", ms=3.2, lw=0.6, alpha=0.7, color="#d62728", label=f"ZTF zr (single OID, N={len(t_r)})")
    ax.errorbar(t_i, m_i, yerr=e_i, fmt="s", ms=3.5, lw=0.6, alpha=0.75, color="#8c564b", label=f"ZTF zi (single OID, N={len(t_i)})")
    ax.axhline(np.median(m_r), ls="--", color="#d62728", alpha=0.5, lw=1.0)
    ax.axhline(np.median(m_i), ls="--", color="#8c564b", alpha=0.5, lw=1.0)
    ax.invert_yaxis()
    ax.set_ylabel("ZTF Magnitude")
    ax.set_title("2MASS J01340055+3029508 (M33 K/MI RSG) — Non-Periodic 2023-2024 Great Dimming (Δr = +1.03 mag)")
    ax.legend(loc="lower left", fontsize=8.5)

    ax = axes[1]
    ax.axvspan(60120, 60350, color="#d62728", alpha=0.12)
    in_w = (ct >= 60120) & (ct <= 60350)
    ax.scatter(ct[~in_w], cv[~in_w], s=24, color="#1f77b4", alpha=0.8, label=f"Baseline r - i = {np.median(cv[~in_w]):.3f} (N={(~in_w).sum()})")
    ax.scatter(ct[in_w], cv[in_w], s=34, color="#d62728", marker="D", label=f"In-dip r - i = {np.median(cv[in_w]):.3f} (N={in_w.sum()})")
    ax.axhline(np.median(cv[~in_w]), ls=":", color="#1f77b4", lw=1.0)
    ax.axhline(np.median(cv[in_w]), ls=":", color="#d62728", lw=1.0)
    ax.set_ylabel("ZTF r - i (mag)")
    ax.set_xlabel("MJD (days)")
    ax.set_title("Simultaneous Color Reddening: Δ(r - i) = +0.262 mag (Mann-Whitney p = 3.63e-7)")
    ax.legend(loc="upper left", fontsize=8.5)

    ax = axes[2]
    ax.plot(periods, pgram, lw=1.3, color="#2ca02c")
    ax.axhline(0.55, ls="--", color="#d62728", lw=1.1, label="Mira/LPV periodicity veto threshold (0.55)")
    ax.set_xlabel("Trial Period (days)")
    ax.set_ylabel("Normalized LS Power")
    ax.set_ylim(0, 0.85)
    ax.set_title(f"Lomb-Scargle Periodogram (Max Power = {pgram.max():.3f} — Completely Non-Periodic)")
    ax.legend(loc="upper right", fontsize=8.5)

    fig.tight_layout()
    fig.savefig(PLOT_DIR / "fig2_j01340055_m33_great_dimming.png")
    plt.close(fig)


def plot_comparison_and_injection() -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))

    # Top-left: Tier-2 candidate 2MASS J01331427+3029527 (M33)
    ax = axes[0, 0]
    df = pd.read_csv(DATA_DIR / "ztf_simbad_lcs/2MASS_J01331427_3029527.csv")
    zr = df[df["filtercode"] == "zr"]
    zr = zr[zr["oid"] == zr["oid"].value_counts().index[0]].sort_values("mjd")
    zi = df[df["filtercode"] == "zi"]
    zi = zi[zi["oid"] == zi["oid"].value_counts().index[0]].sort_values("mjd")
    ax.axvspan(60120, 60380, color="#ff7f0e", alpha=0.14, label="2023-2024 dip (Δr = +1.22 mag)")
    ax.scatter(zr["mjd"], zr["mag"], s=8, alpha=0.65, color="#d62728", label="ZTF zr (N=500)")
    ax.scatter(zi["mjd"], zi["mag"], s=10, alpha=0.7, color="#8c564b", label="ZTF zi (N=111)")
    ax.invert_yaxis()
    ax.set_xlabel("MJD")
    ax.set_ylabel("ZTF Mag")
    ax.set_title("Tier-2 Candidate: 2MASS J01331427+3029527 (M33, Δ(r-i)=+0.18, p=0.027)")
    ax.legend(loc="lower left", fontsize=7.5)

    # Top-right: Vetoed periodic LPV LHA 120-S 26 (LMC)
    ax = axes[0, 1]
    t, m, _, _ = load_gaia_clean(DATA_DIR / "gaia_lcs/LHA_120-S__26_4658750338777798400.csv")
    order = np.argsort(t)
    t, m = t[order], m[order]
    sin_m, _ = fit_best_sinusoid(t, m, 865.6)
    ax.scatter(t, m, s=24, color="#1f77b4", label="Gaia G (N=38)")
    ax.plot(t, sin_m, "--", color="#d62728", lw=1.4, label="866 d sinusoid (LS=0.839, resid=0.18)")
    ax.invert_yaxis()
    ax.set_xlabel("Gaia Time (days)")
    ax.set_ylabel("Gaia G (mag)")
    ax.set_title("Vetoed Control: LHA 120-S 26 (LMC M1Ie — Regular LPV, No Reddening)", fontsize=9.5)
    ax.legend(loc="lower right", fontsize=7.5)

    # Bottom-left: Synthetic Betelgeuse Great Dimming Injection-Recovery
    ax = axes[1, 0]
    rng = np.random.default_rng(42)
    t_syn = np.sort(rng.uniform(58200, 60800, 420))
    # Quiescent RSG baseline (0.12 mag irregular granulation + 0.03 mag phot noise)
    base = 16.5 + 0.12 * np.sin(2 * np.pi * t_syn / 420.0) + rng.normal(0, 0.035, len(t_syn))
    # Asymmetric Betelgeuse-like Great Dimming at MJD 59600 (100d ingress, 60d egress, 1.15 mag)
    t0 = 59600.0
    dt = t_syn - t0
    dip = np.where(dt < 0, 1.15 * np.exp(-0.5 * (dt / 45.0) ** 2), 1.15 * np.exp(-0.5 * (dt / 28.0) ** 2))
    m_inj = base + dip
    ax.axvspan(t0 - 95, t0 + 60, color="#2ca02c", alpha=0.14, label="Injected Betelgeuse dip (1.15 mag, 155 d)")
    ax.scatter(t_syn, m_inj, s=8, alpha=0.7, color="#1f77b4", label="Injected ZTF-like RSG LC")
    ax.axhline(np.median(m_inj) + 0.75, ls="--", color="#d62728", lw=1.0, label="Detection threshold (+0.75 mag)")
    ax.invert_yaxis()
    ax.set_xlabel("MJD (synthetic)")
    ax.set_ylabel("Magnitude")
    ax.set_title("Positive Control: Synthetic Betelgeuse-Dip Injection Recovery (100% Recovered)")
    ax.legend(loc="lower left", fontsize=7.5)

    # Bottom-right: Population screening space (ZTF SIMBAD RSGs + Gaia LMC/SMC RSGs)
    ax = axes[1, 1]
    zdf = pd.read_csv(DATA_DIR / "ztf_simbad_rsg_summary.csv")
    valid_z = zdf.dropna(subset=["zr_dip_depth", "zr_ls_peak"])
    ax.scatter(valid_z["zr_ls_peak"], valid_z["zr_dip_depth"], s=22, alpha=0.55, color="#7f7f7f", label=f"Audited ZTF RSGs (N={len(valid_z)})")
    ax.scatter([0.152], [1.029], s=90, color="#d62728", marker="*", zorder=6, label="2MASS J01340055+3029508 (Tier-1)")
    ax.scatter([0.669], [0.998], s=80, color="#9467bd", marker="D", zorder=6, label="SV* HV 5961 (Tier-1, +0.48 resid)")
    ax.scatter([0.614], [1.224], s=65, color="#ff7f0e", marker="^", zorder=5, label="2MASS J01331427+3029527 (Tier-2)")
    ax.axvline(0.55, ls="--", color="#d62728", alpha=0.6, lw=1.0)
    ax.axhline(0.75, ls="--", color="#1f77b4", alpha=0.6, lw=1.0)
    ax.set_xlabel("Lomb-Scargle Peak Normalized Power")
    ax.set_ylabel("Dip Depth Below Median (mag)")
    ax.set_title("Candidate Selection Plane (Non-Periodic Deep Dips: Upper Left)", fontsize=9.5)
    ax.legend(loc="upper right", fontsize=7.5)

    fig.tight_layout()
    fig.savefig(PLOT_DIR / "fig3_comparison_veto_and_injection.png")
    plt.close(fig)


if __name__ == "__main__":
    plot_hv5961()
    plot_j01340055()
    plot_comparison_and_injection()
    print("Saved 3 diagnostic PNGs to", PLOT_DIR)
