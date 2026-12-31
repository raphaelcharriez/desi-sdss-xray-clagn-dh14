# SDSS DR17 → DESI DR1 X-Ray-Selected Changing-Look AGNs (DH14 — v1.1.0 Self-Audited Release)

**Author:** Raphael Charriez  
**Zenodo DOI (Concept):** https://doi.org/10.5281/zenodo.25818034  
**Observatories:** SDSS DR17, DESI DR1 (`agngal` VAC), XMM-Newton (5XMM), eROSITA (eRASS1), Swift-XRT, ZTF (DR + ALeRCE), WISE/NEOWISE-R L1b, VLA (VLASS 1–4), Legacy Survey DR10, Gaia DR3

## Version 1.1.0 Self-Audit Changelog (2026-12-31)
Following an independent 12-item referee-style audit immediately after `v1.0.0`, we explicitly document three corrections and upgrades:
1. **Credit to Guo et al. (2025) & SIMBAD Indexing Gap:** SIMBAD had indexed only `15/561` pairs from **Guo et al. (2025, ApJS, 278, 28; VizieR `J/ApJS/278/28`)** as of December 2026. Directly downloading and cross-matching all 561 pairs (1,125 rows) revealed that:
   - **`SDSS J115907.82+494657.8`** (turn-on) was already cataloged in Guo et al. (2025).
   - **`SDSS J130926.27+534130.6`** had its **2016→2022 turn-off** cataloged in Guo et al. (2025) — **but its subsequent live 2024–2025 optical rebrightening (`ZTF18aaqkfet`) and May 2024 NEOWISE mid-IR rebound are new and unreported**, establishing it as a **live candidate repeating CL-AGN** awaiting optical spectroscopy (see `ATEL_J130926_SUBMISSION.txt`).
   - **`SDSS J133628.61+063933.7`** is **100% absent** from Guo et al. (2025), Wang et al. (2024), the Aug 2026 SDSS+LAMOST+DESI catalog (Zenodo `21827419`), and all VizieR CL-AGN catalogs — confirming it as a genuinely undocumented total turn-off CL-AGN.
2. **Joint Tied-Host + AGN + Fe II Spectral Decomposition:** Replaced v1.0 single-Gaussian fits with a joint tied-host (Yip et al. 2004 PCA) + power-law + Boroson & Green (1992) optical Fe II decomposition (`FWHM = 1200 km/s` broad/narrow split, 80 MC realizations), tightening `SDSS J133628.61+063933.7`'s broad Hα FWHM from `11,040 km/s` to **`8,411 km/s`** (`15.4 ± 0.8×` `[O III]`-scaled drop; `34×` pure broad-wing drop; confirmed by `halpha_broad = 0, hbeta_broad = 0` in the official DESI DR1 `agngal` VAC).
3. **Flux Calibration, Aperture Bounds, and ZTF Field-791 Dipole Resolution:** Verified SDSS fiber diameters (`3.0"` for J115907 & J133628; `2.0"` BOSS for J130926) via `SpecObjAll`, ran SVO synthetic photometry against contemporaneous ZTF/SDSS imaging, bounded non-grey Legacy DR10 FITS aperture chromaticity (`≤ 0.068–0.127 mag`), and resolved an apparent `+0.32"` East offset in pooled 2025 ALeRCE alerts for `J130926` as a ZTF Field-791 (`rfid 791120130`) reference-image registration dipole (`0.007"` nuclear match in `rfid 790120119`; `0.033"` direct ZTF DR PSF shift).

## Two Actionable Highlights
1. **Live ATel Trigger — `SDSS J130926.27+534130.6` (`ZTF18aaqkfet`, `z = 0.1823`):** Known Guo+25 turn-off CL-AGN currently brightening by `Δg = -0.80 mag` (`19.23 → 18.43`) across two independent ZTF fields (`3` nearby Gaia stars flat to `0.005–0.013 mag`), bluer-when-brighter (`g - r: +0.59 → +0.31`, Spearman `ρ = +0.73`), with a `>3σ` May 2024 NEOWISE-R rebound. Ready for a 15–20 min 2–4 m optical spectrum (`ATEL_J130926_SUBMISSION.txt`).
2. **New Total Turn-Off CL-AGN — `SDSS J133628.61+063933.7` (`1eRASS J133628.5+063933`, `z = 0.2814`):** Undocumented complete disappearance of broad Hβ (`R > 36×`, `N_σ = 9.0σ`) and `8,411 km/s` broad Hα (`R = 15.4 ± 0.8×`, `N_σ = 38.1σ`; `34×` pure wings; DESI `agngal` broad flux `= 0`), with raw `[O III] 5007` constant to `3.0%` and `Δθ = 0.065"`.

## Repository Contents
- `ms.tex` — Revised v1.1 AASTeX v6.3.1 manuscript (Overleaf zip: `paper10_dh14_overleaf_v1.1.zip`)
- `ATEL_J130926_SUBMISSION.txt` — Ready-to-submit Astronomer's Telegram text for `SDSS J130926.27+534130.6`
- `PAPER10_REFEREE_AUDIT_REPORT.md` — Complete 12-item self-audit report
- `fig_audit1_apertures_and_synthphot.png` — Exact SDSS/DESI fiber overlays on Legacy DR10 + SVO synthetic photometry
- `fig_audit2_joint_decomp.png` — Joint tied-Yip+04-host + power-law + Boroson-Green Fe II decomposition & residuals
- `fig_audit3_j130926_ztf_forensics.png` — ZTF DR + ALeRCE + comparison stars + `g-r` color + Field-791 dipole resolution + NEOWISE-R
- `fig1_dh14_clagn_spectra.png` & `fig2_dh14_controls_and_fibers.png` — Original v1.0 discovery & blind control figures
- `audit/` — Audited JSON results (`sec1_aperture_audit.json`, `joint_spectral_decomp.json`, `sec3_j130926_ztf_audit.json`)
- `scripts/` — Full reproducible pipeline & 12-item audit scripts
