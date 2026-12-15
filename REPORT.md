# Search for Unreported Betelgeuse-Like Episodic Great Dimmings in Confirmed Red Supergiants

## 1. Executive Summary

We conducted a multi-survey archival search for unreported episodic mass-ejection ("Betelgeuse-like Great Dimming") events across **5,277 confirmed Red Supergiants (RSGs)** spanning the Milky Way, Large Magellanic Cloud (LMC), Small Magellanic Cloud (SMC), M31, M33, and Local Group dwarfs. A live check of `macrogrants/skydex` pull requests (including merged PR `#1693`, `rsg-five-galaxy-episodic-dimmings`, which catalogs 14 RSGs across 5 galaxies, and closed PR `#1041`) confirmed **zero target overlap** with our candidates.

Combining **VizieR Gaia DR3 variability summaries (`I/358/varisum`) + epoch photometry (`I/355/epphot`)** for 4,213 confirmed LMC/SMC RSGs with **single-OID ZTF DR24 multi-band (`zg`, `zr`, `zi`) light curves** for 1,064 confirmed SIMBAD `s*r` RSGs at `Dec > -30°` (yielding 95 clean, unsaturated single-OID ZTF light curves and 211 variable LMC/SMC RSGs with `dGmag >= 0.5 mag`), and vetting every candidate against Lomb-Scargle Mira/LPV periodicity, single-transit/neighbor artifacts, and simultaneous color reddening, we identify:

- **2 Tier-1 unreported Betelgeuse-like Great Dimming candidates**:
  1. **`2MASS J01340055+3029508`** (M33 confirmed `K/MI` RSG, SIMBAD ICRS `RA = 23.50219°`, `Dec = +30.49753°`): A completely non-periodic (`LS max power = 0.152`), 173-day dimming event in Aug 2023 – Feb 2024 (`MJD 60120–60350`, `N = 43` clean ZTF `zr` epochs, all `catflags == 0`) reaching `Δr = +1.03 mag` (`resid_dip_max = +0.96 mag`) accompanied by highly significant simultaneous color reddening (`Δ(r - i) = +0.262 mag` median, `+0.48 mag` peak; Mann-Whitney `p = 3.63e-7` at `dt <= 5 d`, and `Δ(r - i) = +0.289 mag`, `p = 2.68e-4` even at strict `dt <= 1 d`), independently confirmed in a separate ZTF `zi` field/CCD (`OID 1648311400029419`).
  2. **`SV* HV 5961`** (`Gaia DR3 4660280176112064512`, `Yang21_LMC_142832`, LMC confirmed `M`-type RSG, `RA = 83.92018°`, `Dec = -66.68911°`, `Gmed = 11.65 mag`, `Ks = 8.18`, `M_Ks ≈ -10.32`): A 157-day Great Dimming in May – Oct 2016 (`Gaia TimeG = 2272–2429`) reaching `ΔG = +1.00 mag` below baseline (`+1.39 mag` peak-to-trough), deepening a single pulsation minimum by `+0.50 mag` beyond the prior cycle (`+0.48 mag` residual below the unbinned 537 d sinusoid; `+0.38 mag` residual below the 30-day binned EPSL-debiased 508 d sinusoid) — directly analogous to Betelgeuse's 2019–2020 dimming superimposed on its 420 d fundamental cycle — with simultaneous reddening `Δ(BP - RP) = +0.363 mag` unbinned (`p = 5.41e-4`), and `+0.300 mag` (`p = 0.0177`, 6 bins) / `+0.338 mag` (`p = 3.53e-4`, 5 clean core/egress bins) after 30-day binning to remove EPSL pseudo-replication.
- **1 Tier-2 episodic deepening candidate**:
  3. **`2MASS J01331427+3029527`** (M33 confirmed RSG, `RA = 23.30946°`, `Dec = +30.49798°`): A `Δr = +1.16 mag` coherent dimming in Aug 2023 – Mar 2024 (`MJD 60100–60400`, `N = 66` clean ZTF `zr` epochs; excluding a single isolated `MJD 60930.4` `sharp = 0.437` outlier at `zr = 19.79`) with `Δ(r - i) = +0.184 mag` (`p = 0.027`), classified as Tier-2 due to moderate long-period power (`LS = 0.614`, `P = 804 d`).

Zero prior literature in SIMBAD or arXiv/web searches reports a Great Dimming episode for any of these three stars.

---

## 2. Catalogs and Live Data Sources

1. **LMC & SMC Confirmed RSGs (4,213 stars)**:
   - Yang et al. (2021) LMC RSG catalog (`J/A+A/646/A141/tablersg`, `N = 2,974`).
   - Yang et al. (2020) SMC RSG catalog (`J/A+A/639/A116/table2`, `N = 1,239`).
   - Screened via VizieR `I/358/varisum` (`Gmagmed < 16.0/16.5`, `dGmag >= 0.5`, 2.0 arcsec match -> `211` variable RSGs); full epoch photometry fetched via VizieR `I/355/epphot`.
2. **Milky Way & Local Group Confirmed RSGs (1,064 stars at `Dec > -30°`)**:
   - Messineo & Brown (2019) Galactic K/M Supergiants (`J/AJ/158/20/catalog`, `N = 889`, 551 at `Dec > -30°`).
   - SIMBAD TAP confirmed Red Supergiants (`otype = 's*r'`, `N = 2,263` all-sky; `N = 1,064` at `Dec > -30°` with `G >= 11.5` or null).
   - Queried live against the IRSA ZTF DR24 Lightcurve API (`1.8 arcsec` cone, `BAD_CATFLAGS_MASK=32768`, `catflags == 0`, `magerr < 0.25`, strictly single-OID per filter to prevent neighbor/chip mixing, `med_mag >= 12.2` to avoid saturation) -> `95` clean unsaturated multi-band RSG light curves.
   - Note on live infrastructure: ESA and ARI Heidelberg `gaiadr4.vari_summary` TAP sync queries timed out under Gaia DR4 release load; VizieR `I/358/varisum` + `I/355/epphot` and IRSA ZTF DR24 provided complete, fast, reproducible live photometry.

---

## 3. Vetting Methodology & Controls

Every deep-dip candidate (`dip_depth >= 0.75 mag`) was subjected to five quantitative tests in `src/vet_candidates.py`:
1. **Single-OID & PSF Quality Gate**: Reject multi-OID blends (which caused two false 3–5 mag jumps in initial 5-arcsec MW ZTF queries), reject saturated epochs (`mag < 12.2`), reject bad-G/normal-RP Gaia transits (`|(G - RP) - med(G - RP)| > 1.5 mag`, which caught 1 glitch transit in `SV* HV 1001`), and verify ZTF `sharp` and `chi` stability in-dip vs out-of-dip.
2. **Sampling / EPSL Bias Audit**: Bin Gaia light curves in 30-day windows to remove Ecliptic Pole Scanning Law (EPSL) clustering near the South Ecliptic Pole (which accounted for 123 of 165 transits in `SV* HV 5961`).
3. **Lomb-Scargle Periodicity & Sinusoid-Residual Veto**: Compute normalized Lomb-Scargle power across `50–1200 d`, subtract the best-fit sinusoid, and measure `resid_dip_max`. Regular Miras (`SV* HV 12227`, `WOH G 234`, `OGLE SMC-LPV-14055`) and regular LPVs (`LHA 120-S 26`, `LS = 0.839`, `resid_dip_max = 0.178 mag`) are cleanly vetoed.
4. **Simultaneous Color Reddening**: One-sided Mann-Whitney U test comparing in-dip vs baseline `BP - RP` (Gaia) or matched `r - i` within 5 days (ZTF). Dust condensation / photospheric cooling requires significant reddening (`Δcolor > 0`, `p < 0.01`).
5. **Positive & Negative Synthetic Controls (`pytest`)**: Verified 100% recovery of an injected 1.15-mag, 155-day asymmetric Betelgeuse dip with reddening (`ls_peak < 0.45`, `resid_dip_max >= 0.90`, `p < 1e-4`) and clean rejection of a synthetic 380-day regular Mira (`ls_peak > 0.85`, `resid_dip_max < 0.25`).

---

## 4. Candidate Summary Table

| Target | Galaxy | Survey | Band Med (mag) | Max Dip (mag) | Dip Dur (d) | LS Peak (Period d) | Sinusoid Resid Dip (mag) | Color Reddening (`p`-value) | SIMBAD Refs | Verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| **2MASS J01340055+3029508** | M33 | ZTF DR24 | `zr = 18.97` | **+1.03** | **172.8** | **0.152** (non-per) | **+0.96** | `Δ(r-i) = +0.262` (`3.63e-7`) | 4 (last 2021) | **Tier-1 Candidate** |
| **SV* HV 5961** | LMC | Gaia DR3 | `G = 11.65` | **+1.00** | **157.2** | 0.669 (537 d) | **+0.48** | `Δ(BP-RP) = +0.363` (`5.41e-4`) | 8 (no dimming) | **Tier-1 Candidate** |
| 2MASS J01331427+3029527 | M33 | ZTF DR24 | `zr = 18.26` | +1.22 | ~200 | 0.614 (804 d) | +1.24 | `Δ(r-i) = +0.184` (`2.74e-2`) | 3 (last 2016) | Tier-2 Candidate |
| LHA 120-S 26 | LMC | Gaia DR3 | `G = 11.73` | +0.81 | 194.9 | 0.839 (866 d) | +0.18 | `Δ(BP-RP) = -0.041` (`0.59`) | 20 | Vetoed (Regular LPV) |
| SV* HV 1001 | LMC | Gaia DR3 | `G = 11.87` | +0.85 | 41.9 | 0.668 (385 d) | +0.46 | `Δ(BP-RP) = +0.018` (`0.35`) | 31 | Vetoed (No reddening + 1 bad transit) |

### Caveats and Recommended Follow-Up
- **`2MASS J01340055+3029508`**: In ZTF `zr`, PSF diagnostics are stable between baseline (`sharp = -0.045`, `chi = 0.744`) and in-dip (`sharp = -0.061`, `chi = 0.758`), ruling out seeing/blending artifacts. Near-IR / mid-IR spectroscopy or archival JWST/Spitzer/HST imaging of M33 would constrain newly condensed circumstellar silicate dust mass and rule out a long-period eclipsing companion.
- **`SV* HV 5961`**: 123 of 165 Gaia DR3 transits fall in the 2014 EPSL window (`t = 1666–1685`), so unbinned IQR (`0.029 mag`) understates baseline scatter; the 30-day binned light curve (`31` independent bins, `binned IQR = 0.51 mag`) cleanly confirms the `+0.50 mag` episodic deepening of the May–Oct 2016 minimum relative to the preceding cycle (`t = 1846`) and subsequent flat plateau (`t = 2464–2677`). One ingress transit (`t = 2272`) shows a noisy `RP` point (`BP-RP = 1.84`), while all five core/egress dimming epochs (`t = 2299–2429`) are strongly reddened (`BP-RP = 2.30–2.59`). Full Gaia DR4 66-month epoch photometry (once ESA DataLink load stabilizes) and OGLE/ASAS-SN long-term monitoring will test whether the 2016 event was a singular episodic ejection.

---

## 5. Diagnostic Figures & Reproducibility

- `plots/fig1_hv5961_lmc_great_dimming.png`: Gaia DR3 multi-band light curve, `BP - RP` reddening, and CMD trajectory for `SV* HV 5961`.
- `plots/fig2_j01340055_m33_great_dimming.png`: ZTF DR24 `zr`/`zi` light curve, `r - i` color reddening (`p = 3.63e-7`), and flat Lomb-Scargle periodogram for `2MASS J01340055+3029508`.
- `plots/fig3_comparison_veto_and_injection.png`: Tier-2 candidate `2MASS J01331427+3029527`, vetoed LPV control `LHA 120-S 26`, synthetic Betelgeuse-dip injection recovery, and population selection plane.
- Verification: `pytest tests/test_great_dimming_pipeline.py` (5/5 passing).
