# Two Unreported Betelgeuse-Like Great Dimmings in Confirmed Red Supergiants (M33 & LMC)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25243217.svg)](https://doi.org/10.5281/zenodo.25243217)

**Status:** Independently checked (`CLEAN_ROOM` blind referee verdict: `ACCEPT_WITH_EDITS`, all edits applied; not peer-reviewed).
**Zenodo Archive:** Version DOI [`10.5281/zenodo.25243217`](https://doi.org/10.5281/zenodo.25243217) | Concept DOI [`10.5281/zenodo.25243216`](https://doi.org/10.5281/zenodo.25243216)

> **Disclosure:** Directed by Ricardo Pinho; analysis and blind referee check conducted with AI agents (Gemini / Antigravity). Not peer-reviewed.

## Overview

We searched **5,277 confirmed Red Supergiants (RSGs)** across the Milky Way, Large Magellanic Cloud (LMC), Small Magellanic Cloud (SMC), M31, M33, and Local Group dwarfs using VizieR Gaia DR3 variability summaries (`I/358/varisum`) + epoch photometry (`I/355/epphot`) and single-OID IRSA ZTF DR24 multi-band (`zg`, `zr`, `zi`) light curves.

Vetting every deep-dip candidate against Lomb-Scargle Mira/LPV periodicity, sinusoid-subtracted episodic residuals, EPSL 30-day binning, PSF/quality flags, and simultaneous color reddening identifies **two unreported Tier-1 Betelgeuse-like Great Dimming candidates** (and one Tier-2 candidate), with **zero overlap** against existing literature or Skydex submissions (including `macrogrants/skydex` PR `#1693`):

| Target | Galaxy | Survey | Band Med (mag) | Max Dip (mag) | Dip Dur (d) | LS Peak (Period) | Resid Dip (mag) | Simultaneous Reddening | Verdict |
|---|---|---|---|---|---|---|---|---|---|
| **`2MASS J01340055+3029508`** | M33 (`K/MI`) | ZTF DR24 | `zr = 18.97` | **+1.03** | **172.8** | **0.152** (non-per) | **+0.96** | `Δ(r-i) = +0.262` (`p = 3.63e-7`, `dt <= 5 d`; `p = 2.68e-4`, `dt <= 1 d`) | **Tier-1 Candidate** |
| **`SV* HV 5961`** (`Gaia DR3 4660280176112064512`) | LMC (`M`, `M_Ks ≈ -10.32`) | Gaia DR3 | `G = 11.65` | **+1.00** | **157.2** | 0.669 (537 d unbinned) / 0.794 (508 d 30-d binned) | **+0.48** (unbinned) / **+0.38** (30-d binned) | `Δ(BP-RP) = +0.363` (`p = 5.41e-4` unbinned; `+0.300`, `p = 0.0177` 30-d binned all 6 bins; `+0.338`, `p = 3.53e-4` 5 clean core/egress bins) | **Tier-1 Candidate** |
| `2MASS J01331427+3029527` | M33 | ZTF DR24 | `zr = 18.26` | +1.16 (2023–24) | ~200 | 0.614 (804 d) | +1.24 | `Δ(r-i) = +0.184` (`p = 0.027`) | Tier-2 Candidate |

## Diagnostic Figures

### 1. `2MASS J01340055+3029508` (M33) — Non-Periodic 2023–2024 Great Dimming
![2MASS J01340055+3029508 Great Dimming](plots/fig2_j01340055_m33_great_dimming.png)

### 2. `SV* HV 5961` (LMC) — Episodic May–Oct 2016 Great Dimming
![SV* HV 5961 Great Dimming](plots/fig1_hv5961_lmc_great_dimming.png)

### 3. Controls, Injection-Recovery & Selection Plane
![Comparison, Vetoed Control, and Injection Recovery](plots/fig3_comparison_veto_and_injection.png)

## Quick Reproduction

```bash
pip install -r requirements.txt
pytest -v tests/test_great_dimming_pipeline.py
python src/vet_candidates.py
python src/plot_diagnostics.py
```

## Repository Contents

- [`REPORT.md`](REPORT.md): Full methodology, catalog counts, candidate table, and caveats.
- [`REFEREE.md`](REFEREE.md): Independent blind `CLEAN_ROOM` referee audit and verification receipts.
- [`src/`](src/): Catalog fetching, Gaia DR3 & ZTF DR24 screening, quantitative vetting, and figure generation scripts.
- [`data/`](data/): Bundled archival catalogs, light curves, and `vetted_candidates.json`.
- [`tests/test_great_dimming_pipeline.py`](tests/test_great_dimming_pipeline.py): Synthetic injection-recovery, Mira negative control, and live-data regression tests (5/5 passing).
- [`plots/`](plots/): Diagnostic figures generated directly from bundled data.

## License

- Code and documentation: MIT License ([`LICENSE`](LICENSE)).
- Zenodo archival release bundle: CC-BY-4.0.
