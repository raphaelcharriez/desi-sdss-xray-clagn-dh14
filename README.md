# Three Nuclear-Locked Spectroscopic Changing-Look AGNs from a Blind X-Ray-Selected SDSS DR17 → DESI DR1 Search (DH14)

**Author:** Raphael Charriez  
**Observatories:** SDSS DR17, DESI DR1, XMM-Newton (5XMM), eROSITA (eRASS1), Swift-XRT (LSXPS), ZTF, WISE/unWISE, VLA (VLASS 1–4), Legacy Survey DR10

## Summary of Discoveries
From a blind cross-match of 13,723 high-latitude X-ray point sources against SDSS DR17 (`2,779` galaxies, `1,095` clean DESI DR1 spectral pairs, `225` raw-spectrum `[O III]`-calibrated diffs), our pipeline blindly recovered **6 published** CL-AGNs & coronal-line TDEs (`J1554+3629`, `J1011+5442`, `Mrk 1018`, `LEDA 94170`, `2MASX J07565279+2919423`, and `VT J154843.06+220812.6`), held 13 static QSO controls flat (`median dHbeta = +1.38s`), rejected 4 off-nuclear DESI fiber artifacts (`1.45"–1.96"` incl. `Mrk 864`), and identified **three undocumented, nuclear-locked (`0.053"–0.068"`), radio-quiet CL-AGNs**:

1. **SDSS J115907.82+494657.8** (`5XMM J115907.9+494658`, `z = 0.2097`): Dramatic 19.8-yr **Turn-On** (`dHbeta = +9.3s`, `dHalpha = +51.8s`, `FWHM = 7,581 km/s`, `log M_BH = 8.33`, previously listed in the Chandra Normal Galaxy Sample).
2. **SDSS J130926.27+534130.6** (`5XMM J130926.2+534131`, `z = 0.1823`): Rapid 5.7-yr **Turn-Off → Live 2025 Re-Ignition** (`dHbeta = -5.5s`, `dHalpha = -12.0s`, `log M_BH = 7.44`, `-25%` cumulative `unWISE W2` decline to a 2022 ZTF minimum `g = 19.23`, followed by a `+0.78 mag` surge to `g = 18.45` in 2025 ZTF!).
3. **SDSS J133628.61+063933.7** (`1eRASS J133628.5+063933`, `z = 0.2814`): Complete 15.2-yr **Total Turn-Off** of an ultra-broad `11,040 km/s` Hα emitter (`dHbeta = -10.7s`, `dHalpha = -22.6s`, `28x` broad Hα drop, `log M_BH = 8.98`).

## Contents
- `ms.tex` — Complete AASTeX v6.3.1 manuscript (Overleaf-ready zip included)
- `fig1_dh14_clagn_spectra.png` — Before-and-after SDSS vs DESI raw spectra, ZTF light curves, and Legacy DR10 cutouts
- `fig2_dh14_controls_and_fibers.png` — Blind control plane, VT J1548 coronal-line recovery, and fiber-offset rejection
- `paper10_measurements.json` — Complete forensic measurement ledger (virial masses, X-rays, VLASS, unWISE, ZTF)
- `dh14_sdss_desi_spectral_diff.csv` — Full 225-object spectral diff table
- `scripts/` — Reproducible Python pipeline scripts
