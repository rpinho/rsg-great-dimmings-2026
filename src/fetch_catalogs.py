"""Download confirmed Milky Way, LMC, and SMC Red Supergiant catalogs from VizieR."""
from __future__ import annotations

import io
import math
import pathlib
import re
import requests
import pandas as pd

VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
DATA_DIR = pathlib.Path(__file__).resolve().parents[1] / "data"


def parse_sexagesimal_ra(s: str) -> float:
    parts = re.split(r"[\s:]+", str(s).strip())
    if len(parts) == 1:
        return float(parts[0])
    h, m, sec = float(parts[0]), float(parts[1]), float(parts[2])
    return 15.0 * (h + m / 60.0 + sec / 3600.0)


def parse_sexagesimal_dec(s: str) -> float:
    s = str(s).strip()
    parts = re.split(r"[\s:]+", s)
    if len(parts) == 1:
        return float(parts[0])
    sign = -1.0 if s.startswith("-") else 1.0
    d, m, sec = abs(float(parts[0])), float(parts[1]), float(parts[2])
    return sign * (d + m / 60.0 + sec / 3600.0)


def fetch_vizier_tsv(source: str, cols: list[str], max_rows: int = 50000) -> pd.DataFrame:
    params = [
        ("-source", source),
        ("-out.max", str(max_rows)),
        ("-out", ",".join(cols)),
    ]
    r = requests.get(VIZIER_URL, params=params, timeout=60)
    r.raise_for_status()
    lines = [ln for ln in r.text.splitlines() if ln and not ln.startswith("#")]
    # Skip unit row and dashed separator row
    if len(lines) < 4:
        return pd.DataFrame()
    header = lines[0]
    data_lines = lines[3:]
    tsv_text = "\n".join([header] + data_lines)
    df = pd.read_csv(io.StringIO(tsv_text), sep="\t", dtype=str)
    for col in df.columns:
        df[col] = df[col].astype(str).str.strip()
    return df


def build_master_catalog() -> pd.DataFrame:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    records = []

    # 1. Messineo & Brown (2019) - Galactic K/M Supergiants (J/AJ/158/20/catalog)
    print("Fetching Messineo & Brown (2019) MW RSGs...")
    df_mw = fetch_vizier_tsv(
        "J/AJ/158/20/catalog",
        ["ID", "Alias", "RAJ2000", "DEJ2000", "Jmag", "Ksmag", "SpType", "Class", "SimbadName"],
    )
    print(f"  MW rows: {len(df_mw)}")
    for _, row in df_mw.iterrows():
        try:
            ra = parse_sexagesimal_ra(row["RAJ2000"])
            dec = parse_sexagesimal_dec(row["DEJ2000"])
        except Exception:
            continue
        name = row.get("SimbadName") or row.get("Alias") or f"MB19_{row.get('ID', '')}"
        records.append({
            "name": name,
            "galaxy": "MW",
            "catalog": "Messineo2019",
            "ra": ra,
            "dec": dec,
            "gmag": math.nan,
            "bp_rp": math.nan,
            "ks_mag": pd.to_numeric(row.get("Ksmag", ""), errors="coerce"),
            "sptype": row.get("SpType", ""),
            "rank_or_class": row.get("Class", ""),
        })

    # 2. Yang et al. (2020) - SMC RSGs (J/A+A/639/A116/table2)
    print("Fetching Yang et al. (2020) SMC RSGs...")
    df_smc = fetch_vizier_tsv(
        "J/A+A/639/A116/table2",
        ["ID", "RAJ2000", "DEJ2000", "Gmag", "BPmag", "RPmag", "Jmag", "Rank", "SimbadName"],
    )
    print(f"  SMC rows: {len(df_smc)}")
    for _, row in df_smc.iterrows():
        try:
            ra = float(row["RAJ2000"])
            dec = float(row["DEJ2000"])
        except Exception:
            continue
        gmag = pd.to_numeric(row.get("Gmag", ""), errors="coerce")
        bp = pd.to_numeric(row.get("BPmag", ""), errors="coerce")
        rp = pd.to_numeric(row.get("RPmag", ""), errors="coerce")
        name = row.get("SimbadName") or f"Yang20_SMC_{row.get('ID', '')}"
        records.append({
            "name": name,
            "galaxy": "SMC",
            "catalog": "Yang2020_SMC",
            "ra": ra,
            "dec": dec,
            "gmag": gmag,
            "bp_rp": bp - rp if (pd.notna(bp) and pd.notna(rp)) else math.nan,
            "ks_mag": math.nan,
            "sptype": "RSG",
            "rank_or_class": row.get("Rank", ""),
        })

    # 3. Yang et al. (2021) - LMC Confirmed RSGs (J/A+A/646/A141/tablersg)
    print("Fetching Yang et al. (2021) LMC RSGs (tablersg)...")
    df_lmc = fetch_vizier_tsv(
        "J/A+A/646/A141/tablersg",
        ["ID", "RAJ2000", "DEJ2000", "Gmag", "BPmag", "RPmag", "2MASSKs", "MKClSim", "MnTypeSim"],
    )
    print(f"  LMC rows: {len(df_lmc)}")
    for _, row in df_lmc.iterrows():
        try:
            ra = float(row["RAJ2000"])
            dec = float(row["DEJ2000"])
        except Exception:
            continue
        gmag = pd.to_numeric(row.get("Gmag", ""), errors="coerce")
        bp = pd.to_numeric(row.get("BPmag", ""), errors="coerce")
        rp = pd.to_numeric(row.get("RPmag", ""), errors="coerce")
        name = f"Yang21_LMC_{row.get('ID', '')}"
        records.append({
            "name": name,
            "galaxy": "LMC",
            "catalog": "Yang2021_LMC",
            "ra": ra,
            "dec": dec,
            "gmag": gmag,
            "bp_rp": bp - rp if (pd.notna(bp) and pd.notna(rp)) else math.nan,
            "ks_mag": pd.to_numeric(row.get("2MASSKs", ""), errors="coerce"),
            "sptype": row.get("MKClSim", "") or "RSG",
            "rank_or_class": row.get("MnTypeSim", ""),
        })

    master = pd.DataFrame(records)
    out_path = DATA_DIR / "rsg_master_catalog.csv"
    master.to_csv(out_path, index=False)
    print(f"Saved {len(master)} RSGs to {out_path}")
    print(master.groupby("galaxy").size())
    return master


if __name__ == "__main__":
    build_master_catalog()
