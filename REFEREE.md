# Independent Blind `CLEAN_ROOM` Referee Audit

- **Target Study**: Search for Unreported Betelgeuse-Like Episodic Great Dimmings in Confirmed Red Supergiants (`2MASS J01340055+3029508` in M33; `SV* HV 5961` in LMC; Tier-2 `2MASS J01331427+3029527` in M33)
- **Audit Date**: 2026-12-15
- **Status Label**: `independently checked` (not peer-reviewed)
- **VERDICT**: `ACCEPT_WITH_EDITS` (all 5 required edits applied prior to public release)

---

## 1. Reproducibility & Test Suite Verification

- Executed `pytest -v tests/test_great_dimming_pipeline.py`: **5/5 PASSED** (1.13 s), covering synthetic Betelgeuse dip injection-recovery, synthetic 380 d Mira negative control, live `2MASS J01340055+3029508` ZTF DR24 regression, live `SV* HV 5961` Gaia DR3 regression, and live vetoed LPV control `LHA 120-S 26`.
- Re-verified all catalog counts directly from bundled CSVs:
  - Yang et al. (2021) LMC RSGs: **2,974**
  - Yang et al. (2020) SMC RSGs: **1,239** (LMC + SMC = **4,213**)
  - Messineo & Brown (2019) MW RSGs: **889**
  - SIMBAD `s*r` confirmed RSGs: **2,263** all-sky, **1,064** at `Dec > -30°` with `G >= 11.5` or null (4,213 + 1,064 = **5,277** screened)
  - Screened variable catalogs: **211** Gaia DR3 LMC/SMC RSGs (`gaia_lmc_smc_rsg_varisum.csv`) and **95** clean single-OID ZTF DR24 RSG light curves (`ztf_simbad_rsg_summary.csv`).

---

## 2. Candidate-by-Candidate Adversarial Audit

### 2.1 `2MASS J01340055+3029508` (M33, Tier-1) — **PASS**
- **Photometric quality**: All `N = 484` primary `zr` (`OID 651203100065668`) and `N = 106` primary `zi` (`OID 651303100072725`) epochs have `catflags == 0`. During `MJD 60120–60350` (`N = 43` `zr` epochs), `magerr <= 0.191`, `limitmag` (`20.06–20.92`) remains `0.17–1.10 mag` fainter than the faintest detections (`19.82–19.99`), PSF shape is stable (`sharp = -0.061` in-dip vs `-0.045` out-of-dip; `chi = 0.758` vs `0.744`), and median airmass is lower in-dip (`1.182` vs `1.832`).
- **Periodicity & dip metrics**: Verified `med_mag = 18.965`, `max_mag = 19.994`, `dip_depth_max = +1.029 mag`, `dip_dur = 172.8 d` (`MJD 60149.4–60322.3`), `LS peak = 0.152` (non-periodic), `resid_dip_max = +0.961 mag`.
- **Color reddening robustness**: Re-tested `r - i` matching at three pairing tolerances:
  - `dt <= 5.0 d`: `N_in = 17`, `N_out = 58`, `Δ(r - i) = +0.262 mag` (peak `+0.48 mag`), Mann-Whitney `p = 3.63e-7`.
  - `dt <= 2.0 d`: `N_in = 12`, `N_out = 37`, `Δ(r - i) = +0.290 mag`, `p = 1.50e-5`.
  - `dt <= 1.0 d`: `N_in = 9`, `N_out = 35`, `Δ(r - i) = +0.289 mag`, `p = 2.68e-4`.
- **Independent ZTF field confirmation**: A separate ZTF `zi` field/CCD (`OID 1648311400029419`, `N = 40`, `4` in-dip) independently detects the exact same 2023–2024 fade (`med_out = 18.140` -> `med_in = 18.509`, `max_in = 18.805`), ruling out single-CCD or reference-image artifacts.

### 2.2 `SV* HV 5961` (`Gaia DR3 4660280176112064512`, LMC, Tier-1) — **PASS WITH EPSL-DEBIASED EDIT**
- **RSG confirmation**: Confirmed `M`-type LMC RSG (`Yang21_LMC_142832`, `Ks = 8.179`, `M_Ks ≈ -10.32` at `DM = 18.50`, `0.116"` Gaia match).
- **Photometric quality**: All 7 dimming transits (`TimeG = 2272.0–2429.2`) have high signal-to-noise (`RFG = 305–759`). As noted in `REPORT.md`, the single ingress transit at `TimeG = 2272.0` has a noisy `RPmag = 11.616` (`BP - RP = 1.842`), while all 6 subsequent dimming transits (`TimeG = 2299.1–2429.2`, 5 independent 30-day bins) are strongly reddened (`BP - RP = 2.295–2.593`).
- **EPSL pseudo-replication audit (Required Edit #2)**: Because 123 of 165 Gaia transits fall in the 2014 EPSL window (`TimeG < 1700`), unbinned Mann-Whitney (`p = 5.41e-4`) and unbinned Lomb-Scargle (`LS = 0.669`, `P = 537.0 d`, `resid_dip_max = +0.482 mag`) weight the 2014 EPSL cluster heavily. Re-running both tests on **30-day binned medians (`N = 31` independent bins)** confirms the event persists cleanly without EPSL inflation:
  - 30-day binned Lomb-Scargle: `LS = 0.794` at `P = 508.2 d`, `resid_dip_max = +0.381 mag` (peaking at `TimeG = 2363.7`, `+0.50 mag` deeper than the prior cycle minimum at `TimeG = 1846`).
  - 30-day binned `BP - RP` Mann-Whitney: `Δ(BP - RP) = +0.300 mag`, `p = 0.0177` across all 6 dimming bins (`N_in = 6`, `N_out = 25`); `Δ(BP - RP) = +0.338 mag`, `p = 3.53e-4` across the 5 clean core/egress dimming bins (`TimeG = 2299–2429`, excluding the noisy `t = 2272` ingress RP point). Post-EPSL unbinned (`TimeG >= 1700`, `N_in = 7`, `N_out = 35`) yields `p = 9.09e-3`.

### 2.3 `2MASS J01331427+3029527` (M33, Tier-2) — **PASS WITH OUTLIER NOTE**
- Confirmed coherent 2023–2024 dimming (`MJD 60100–60400`, `N = 66` `zr` epochs, `med = 18.265`, `max = 19.421`, `Δr = +1.16 mag`) with moderate periodic power (`LS = 0.614`, `P = 804 d`).
- **Audit note (Required Edit #4)**: A single late outlier epoch at `MJD 60930.44` (`zr = 19.791`, `sharp = 0.437`) causes `vet_candidates.py` to anchor `t_peak` on that isolated point (`n_in_dip = 1`) unless masked; `REPORT.md` properly classifies this star as Tier-2 and focuses on the coherent 2023–2024 event.

---

## 3. Prior Art & Live Skydex Overlap Audit

- **arXiv API**: `0` entries for `"J01340055+3029508"`, `"HV 5961"`, `"4660280176112064512"`, and `"J01331427+3029527"`.
- **Web literature**: No prior Great Dimming or episodic mass-ejection reports found for any of these targets.
- **CDS SIMBAD**: Live `simbad.cds.unistra.fr` returned HTTP 404 during this audit (service outage); classifications verified against the archived SIMBAD snapshot (`data/simbad_confirmed_rsgs.csv`) and Yang et al. (2021) LMC catalog (`data/gaia_lmc_smc_rsg_varisum.csv`).
- **Live `macrogrants/skydex` check (Required Edit #1)**: Merged PR `#1693` (`rsg-five-galaxy-episodic-dimmings`) submitted 14 episodic RSG dimming candidates across 5 galaxies (`[W60] A80`, `SV* HV 1004`, `SP77 44-13`, `SV* HV 2228`, `PMMR 116`, `IRAS 12552-6300`, `2MASS J00404780+4109363`, `SV* HV 5848`, `[W60] C2`, `SV* HV 5845`, `SV* HV 832`, `PMMR 83`, `SV* HV 990`, `2MASS J01341671+3045183`). **Zero target overlap** with our 2 Tier-1 and 1 Tier-2 candidates. `REPORT.md` must be updated to cite PR `#1693` and document zero overlap.

---

## 4. Required Edits (Completed Before Release)

1. Update `REPORT.md` Executive Summary to cite `macrogrants/skydex` PR `#1693` (`rsg-five-galaxy-episodic-dimmings`) and state zero target overlap.
2. Add 30-day binned EPSL-debiased Lomb-Scargle and Mann-Whitney metrics for `SV* HV 5961` to `REPORT.md`.
3. Add independent secondary ZTF `zi` field (`OID 1648311400029419`) confirmation and strict `dt <= 1.0 d` reddening check (`p = 2.68e-4`) for `2MASS J01340055+3029508` to `REPORT.md`.
4. Note the single `MJD 60930.44` (`sharp = 0.437`) outlier in Tier-2 `2MASS J01331427+3029527` (`Δr = +1.16 mag` across `N = 66` epochs in `MJD 60100–60400`).
5. Replace hardcoded local filesystem paths in `src/` and `tests/` with portable `Path(__file__).resolve().parents[1]` in the public release bundle and verify `egress-gate scan` PASS.
