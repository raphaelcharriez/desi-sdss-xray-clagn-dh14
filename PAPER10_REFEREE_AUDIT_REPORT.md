# Paper #10 Referee-Proofing & Data-Audit Report (12/12 Complete)

**Date:** 2026-12-30  
**Audit Directory:** `data/xcube/paper10_referee_audit/`  
**Diagnostic Figures:**
- `fig_audit1_apertures_and_synthphot.png` (Exact SDSS/DESI fiber footprints on Legacy DR10 FITS + SVO synthetic vs. imaging photometry)
- `fig_audit2_joint_decomp.png` (Joint tied-Yip+04-host + AGN power-law + Boroson-Green Fe II decomposition & full fit residuals)
- `fig_audit3_j130926_ztf_forensics.png` (ZTF DR + ALeRCE difference-image alerts + 3 flat field stars + bluer-when-brighter color + 2025 centroid + NEOWISE-R L1b)

---

## Executive Headline (Critical Novelty Catch!)

Running Item 11 directly against **all 561 pairs (1,125 rows)** of **Guo et al. (2025, ApJS, 278, 28; `J/ApJS/278/28`)** via the IDIA VizieR mirror caught a major novelty gap that SIMBAD missed (SIMBAD only indexed 15/561 objects from `2025ApJS..278...28G`!):

| Target | Guo et al. (2025) `J/ApJS/278/28` | Wang+24 / Zenodo 21827419 (Aug 2026) / All VizieR CL-AGN | True Scientific Status |
| :--- | :---: | :---: | :--- |
| **`SDSS J115907.82+494657.8`** | **IN CATALOG** (`on`, plate 969, MJD 52442, fiber 272; DESI `39633244152399556`) | 0 hits | **Previously cataloged turn-on CL-AGN (Guo+25)** — independent confirmation & joint-host audit only. |
| **`SDSS J130926.27+534130.6`** | **2016→2022 turn-off IN CATALOG** (`off`, plate 8218, MJD 57519, fiber 116; DESI `39633304386798630`) | 0 hits (and **0 TNS / ATel reports** for `ZTF18aaqkfet`) | **NEW LIVE 2024–2025 PHOTOMETRIC REBRIGHTENING OF A KNOWN GUO+25 TURN-OFF CL-AGN** → **Prime ATel target (candidate repeating CL-AGN re-ignition)!** |
| **`SDSS J133628.61+063933.7`** | **NOT IN CATALOG (0 hits)** | **0 hits everywhere** (only 2 pre-2020 SIMBAD refs total) | **100% UNDOCUMENTED total turn-off CL-AGN** (`Hβ` `>36×`, `Hα` `15.4–15.9×` joint-fit / `34×` pure broad wings; official DESI `agngal` VAC confirms `hbeta_broad = 0`, `halpha_broad = 0`). |

---

## 12-Item Checklist Verification Summary

### 1. Flux Calibration & Aperture Audit
- **[x] 1. Synthetic photometry vs. contemporaneous light curves** (`sec1_aperture_audit.json`, `fig_audit1_apertures_and_synthphot.png`)
  - Convolved raw unscaled SDSS & DESI spectra with official SVO `SDSS g/r/i`, `ZTF g/r/i`, and `DECam g/r/z` curves:
    - **`J133628`:** DESI synth `ZTF g = 19.682` vs. contemporaneous ZTF DR `zg = 19.681` (**`0.001 mag`** agreement!). SDSS synth `g/r/i = 19.140 / 18.561 / 18.402` vs. SDSS `fiberMag = 19.621 / 18.970 / 18.805` (grey `-0.43 ± 0.04 mag` PSF-normalization offset).
    - **`J130926`:** DESI synth `ZTF g/r/i = 19.481 / 18.982 / 18.578` vs. contemporaneous ZTF DR (`±60d` of DESI MJD 59599.5) `19.182 / 18.598 / 18.223` (uniform `+0.30–0.38 mag` `1.5"`-fiber vs. PSF host aperture offset). eBOSS synth vs. `fiber2Mag` offset is grey to `±0.03 mag` (`-0.741, -0.679, -0.719`).
    - **`J115907`:** Even inside a `2×`-smaller diameter DESI fiber (`1.5"` vs. `3.0"`), raw unscaled DESI `g` brightened by **`-0.52 mag`** (`19.555 → 19.030`) while host-dominated `r, i` stayed constant (`+0.01 mag`), matching contemporaneous ZTF `g = 18.717`.
- **[x] 2. Check SDSS fiber diameter (`3.0"` vs. `2.0"` BOSS) + exact fiber overlays** (`fig_audit1_apertures_and_synthphot.png`)
  - Verified directly from SDSS DR17 `SpecObjAll`:
    - `J115907`: `SDSS` (**`3.0"`**, plate 969, MJD 52442, fiber 272) → DESI (`1.5"`)
    - `J130926`: **`BOSS` (`2.0"`**, plate 8218, MJD 57519, fiber 116) → DESI (`1.5"`)
    - `J133628`: `SDSS` (**`3.0"`**, plate 1801, MJD 54156, fiber 154) → DESI (`1.5"`)
- **[x] 3. Bound the `[O III]` aperture-correction error on Legacy DR10 FITS pixels**
  - Direct `5×5` sub-pixel circular aperture photometry on Legacy DR10 `g, r, z` FITS cutouts:
    - `J115907` (`1.5"/3.0"`): `g=0.369, r=0.393, z=0.421`, `Δ(g-r) = +0.067 mag` (core slightly *redder* than `3"` — opposite sign of DESI's `-0.61 mag` blue surge!).
    - `J130926` (`1.5"/2.0"`): `g=0.647, r=0.689, z=0.704`, `Δ(g-r) = +0.068 mag` (`<7%` chromaticity). Raw unscaled `[O III] 5007` is `411.7 ± 4.9` (eBOSS) vs. `447.9 ± 4.8` (DESI) — DESI actually measures *slightly more* `[O III]`, ruling out fiber-drop loss.
    - `J133628` (`1.5"/3.0"`): `g=0.411, r=0.462, z=0.454`, `Δ(g-r) = +0.127 mag` (`<11%` chromaticity). Raw unscaled `[O III] 5007` agrees to **`3.0%–3.4%`** (`521.1 ± 5.1` SDSS vs. `505.7 ± 5.5` DESI in joint fit), bounding `[O III]` NLR aperture error to `<4%`.
- **[x] 4. Nuclear fiber-centering offsets vs. 4 rejected off-nuclear controls**
  - Verified against Gaia DR3 & Legacy DR10 Tractor centroids (using actual DESI `mean_fiber_ra/dec` from `desi_dr1.zpix`):
    - Verified targets: SDSS-to-Gaia **`0.053"–0.069"`**, DESI-to-Gaia **`0.053"–0.164"`**, Legacy-to-Gaia **`0.000"–0.001"`**.
    - Top 4 rejected off-nuclear controls: `5XMM J155818.6+255126` (`1.988"`, fake `-44.1σ`), `1eRASS J130509.9-033208` (`1.450"`, fake `-32.6σ`), `1eRASS J085443.6+401909` (`1.622"`, fake `-32.6σ`), `1eRASS J125029.1+063612` (`1.786"`, fake `-14.3σ`).

### 2. Spectral Decomposition & Line Significance
- **[x] 5. Joint two-epoch host + AGN spectral decomposition** (`joint_spectral_decomp.json`, `fig_audit2_joint_decomp.png`)
  - Tied 5-component **Yip et al. (2004)** SDSS galaxy PCA host template across SDSS & DESI (`f_ap ≤ 1.05`), with independent per-epoch AGN power-law continuum + velocity-broadened **Boroson & Green (1992)** optical Fe II pseudo-continuum (`χ²_ν = 0.97–1.19`).
  - Cross-checked independently against official DESI DR1 `agngal` (FastSpecFit v2.1): confirms `J133628` `hbeta_broad=0, halpha_broad=0`, `J115907` `hbeta_broad=442, halpha_broad=2242 (FWHM=8,409 km/s)`, `J130926` `hbeta_broad=77.5, halpha_broad=473.7`.
- **[x] 6. Full fit residuals & continuum-robustness audit for `J133628` ultra-broad `Hα`**
  - **Important quantitative refinement caught by this audit:** In Paper #10 v1.0, a simpler single-Gaussian fit without host+Fe II subtraction yielded `FWHM = 11,040 km/s` (`28×` drop) with large amplitude uncertainty (`11.25 ± 6.11`). With full tied-host + power-law + Fe II + local residual baseline:
    - Broad `Hα` FWHM tightens to **`8,411 km/s`** with razor-flat residuals across `6150–6900 Å` (`χ²_ν = 1.18`), dropping **`15.9 ± 0.8×` raw (`15.4 ± 0.8×` `[O III]`-scaled; `N_σ = 38.2σ`)**.
    - Pure model-independent broad-wing flux (`6380–6520` ∪ `6605–6695 Å`, zero narrow-line contamination) collapses from **`996.1 ± 21.2` (`47.0σ`) in SDSS → `29.3 ± 10.8` (`2.7σ`, undetected!) in DESI (`34×` drop!)**.
    - Broad `Hβ` collapses from **`755 ± 81` → `18.9 ± 6.8` (`F_{σ,dim} = 2.77σ`, `N_σ = 9.0σ`, `R > 36×` at `3σ`, `EW: 65.0 → 2.3 Å`)**.
- **[x] 7. Standard CL-AGN significance metrics (`FWHM = 1200 km/s` split, 80 MC realizations; observed flux in `10⁻¹⁷ erg s⁻¹ cm⁻²`)**

| Target | Line | `F_bright ± σ` | `F_dim ± σ` | `N_σ` (raw / `[O III]`) | `R` (raw / `[O III]`) | `F_{σ,dim}` | `EW` (`Å`, SDSS→DESI) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`J115907`** *(Guo+25)* | `Hβ` | `505.8 ± 30.1` | `0.0 ± 14.3` | `15.2 / 15.4` | `>11.8 / >13.2` (`3σ`) | `0.0` | `0.0 → 37.5` |
| **`J115907`** *(Guo+25)* | `Hα` | `1994.0 ± 13.2` | `84.9 ± 18.4` | `84.5 / 91.0` | `23.5±5.1 / 26.2±5.7` | `4.6` | `4.6 → 133.9` |
| **`J130926`** *(Guo+25 off + 2025 rise)* | `Hβ` | `369.8 ± 9.5` | `123.9 ± 42.4` | `5.7 / 7.8` | `>2.9 / >3.7` (`3σ`) | `2.9` | `39.0 → 15.9` |
| **`J130926`** *(Guo+25 off + 2025 rise)* | `Hα` | `1795.4 ± 12.6` | `563.1 ± 13.4` | `67.0 / 81.8` | `3.19±0.08 / 4.02±0.10` | `41.9` | `149.3 → 62.9` |
| **`J133628`** *(NEW!)* | `Hβ` | `755.2 ± 81.2` | `18.9 ± 6.8` | `9.0 / 9.0` | `>36.9 / >35.8` (`3σ`) | `2.8` | `65.0 → 2.3` |
| **`J133628`** *(NEW!)* | `Hα` | `1744.9 ± 42.5` | `109.9 ± 4.9` | `38.2 / 38.1` | `15.9±0.8 / 15.4±0.8` | `22.5`* | `141.2 → 10.2` |

*\*In `J133628` DESI, the `110±5` fit hits the `FWHM = 1200 km/s` lower floor on the narrow-line base; pure broad-wing flux is undetected (`2.7σ`), and DESI `agngal` reports `halpha_broad = 0`.*

### 3. 2025 ZTF Rebrightening Audit (`SDSS J130926.27+534130.6` / `ZTF18aaqkfet`)
- **[x] 8. ZTF difference-image alert photometry + quality & field-star audit** (`sec3_j130926_ztf_audit.json`, `fig_audit3_j130926_ztf_forensics.png`)
  - **ALeRCE ZTF difference-image alerts (`ZTF18aaqkfet`):** `581` detections (`2018-12 → 2025-07-03`, `MJD 60859.3`); **`57` consecutive positive (`isdiffpos = +1`) detections in 2025** (`43` in `g`, `14` in `r`, `0` negative, **`median drb = 0.9989`**, `rb = 0.954`).
  - **Strict ZTF DR audit (`3,781 / 4,212` epochs passing `catflags=0, limitmag>19.2, airmass<2.0`):**
    - Independently confirmed across **both overlapping ZTF fields/quadrants**:
      - Field `790/5/4`: `zg 19.195 → 18.453` (**`-0.741 mag`**), `zr 18.630 → 18.122` (**`-0.508 mag`**).
      - Field `791/8/3`: `zg 19.253 → 18.444` (**`-0.809 mag`**), `zr 18.627 → 18.084` (**`-0.543 mag`**).
    - Late-2025 (`MJD ≥ 60750`): `zg = 18.433` (`-0.797 mag` vs. 2022 DESI-year `19.230`), `zr = 18.093` (`-0.535 mag` vs. `18.628`), with identical median `limitmag` (`21.19` vs `21.13`), `airmass` (`1.12` vs `1.17`), `chi` (`1.26` vs `1.32`).
    - **3 nearby Gaia DR3 field comparison stars (`124"–180"` away, `13,084` epochs):** dead-flat across 2022→2025 (`Δg = -0.005, -0.013, -0.005 mag`; including `ctrl2` at matched brightness `g = 19.18`).
- **[x] 9. Nuclear centroid of the 2025 ZTF flare (subtle reference-image dipole resolved!)**
  - Naive pooling of all 2025 ALeRCE alerts showed `ΔRA = +0.316"` East — **splitting by `rfid` exposed a subtle ZTF Field-791 reference-image registration dipole**: in `rfid 791120130`, `isdiffpos = -1` (2018–2023) sits at `ΔRA = -0.17"` West while `isdiffpos = +1` (2025) flips symmetrically to `+0.41"` East!
  - **Two direct proofs the brightening is 100% nuclear:**
    1. In **`rfid 790120119`** (clean registration, `N=18` in 2025), 2025 positive difference alerts sit at `ΔRA = +0.129", ΔDec = +0.095"` — matching 2020–2023 negative alerts (`ΔRA = +0.122"–0.175"`) to **`0.007"` (7 mas!)**.
    2. In **ZTF DR direct PSF astrometry** (no reference subtraction), Field `791` shifted by only **`ΔRA = +0.006", ΔDec = +0.032"` (`0.033"` = 100 pc)** between 2022 dim (`N=84`) and 2025 bright (`N=23`), ruling out a `0.4"` off-nuclear supernova (which would shift the total PSF centroid by `~0.20"` when doubling the flux) at `>6σ`.
- **[x] 10. Color evolution (`g - r`) & NEOWISE-R L1b mid-IR response**
  - **Strong bluer-when-brighter AGN locus (`1,528` paired `≤3 d` `g/r` epochs):** `g - r` shifted from **`+0.591` (2022 dim) → `+0.308` (2025 bright)** (`Δ(g-r) = -0.284 mag`; Spearman **`ρ = +0.729`, `p = 7.8 × 10⁻²⁵⁴`**, slope **`d(g-r)/dg = +0.483`**).
  - **NEOWISE-R L1b (`285` clean exposures, `21` semi-annual visits through mission end May 2024):** After fading steadily from 2016 (`W1=13.88, W2=13.06`) to its 2023 minimum (`W1=14.53±0.03, W2=13.88±0.05`), the **very final NEOWISE visit (`MJD 60441.9 = 2024 May 11`) ALREADY turned upward** (`W1 = 14.377 ± 0.030`, `-0.154 mag` [`3.6σ`]; `W2 = 13.694 ± 0.047`, `-0.181 mag` [`3.2σ`]; `W1-W2` reddening `0.647 → 0.697`), directly tracking the onset of the 2024–2025 optical rise!

### 4. Novelty & Manuscript Framing
- **[x] 11. Full 2025–2026 DESI DR1 CL-AGN catalog & `agngal` VAC audit:** Completed directly against all 561 rows of Guo+25 (`J/ApJS/278/28`), Wang+24 (`J/ApJS/272/13`), Aug 2026 Zenodo `21827419`, VizieR `changing-look`/`CL-AGN`/`CLAGN` catalogs, and NOIRLab Data Lab `desi_dr1.agngal`.
- **[x] 12. Tightened framing on `J130926`:** Strictly framed as a **live photometric rebrightening / candidate repeating CL-AGN re-ignition** of the known Guo+25 turn-off CL-AGN, requesting a rapid 20-minute optical spectrum.

---

## Draft Astronomer's Telegram (ATel) — Ready for Submission

**Title:** Live Optical Rebrightening and Candidate Spectroscopic Re-Ignition of the DESI Turn-Off Changing-Look AGN SDSS J130926.27+534130.6 (ZTF18aaqkfet)

**Text:**
> We report a sustained, nuclear, bluer-when-brighter optical rebrightening of the changing-look active galactic nucleus **SDSS J130926.27+534130.6** (`RA = 13:09:26.29`, `Dec = +53:41:30.57` J2000, `z = 0.1823`, `5XMM J130926.2+534131`, `ZTF18aaqkfet`), making it a high-priority candidate repeating changing-look AGN for immediate optical spectroscopic follow-up.
>
> Between eBOSS spectroscopy on 2016-05-11 (MJD 57519; `2.0"` fiber) and DESI DR1 spectroscopy on 2022-01-20 (MJD 59599.5; `1.5"` fiber), SDSS J130926.27+534130.6 underwent a strong turn-off transition cataloged by Guo et al. (2025, ApJS, 278, 28): joint tied-host + AGN power-law + Fe II decomposition confirms broad Hβ fading below `3σ` (`R > 3.7` `[O III]`-normalized) and broad Hα dropping by `4.02 ± 0.10×` (`N_σ = 81.8σ`; consistent with the DESI DR1 `agngal` VAC). In parallel, NEOWISE-R L1b mid-infrared photometry faded monotonically from `W1 = 13.88, W2 = 13.06` (2016) to a minimum of `W1 = 14.53 ± 0.03, W2 = 13.88 ± 0.05` in late 2023.
>
> Following its 2022–2023 minimum (`ZTF g = 19.23`, `r = 18.63`), public ZTF DR and ALeRCE difference-image alert photometry (`ZTF18aaqkfet`, `3,781` clean ZTF DR epochs; `57` consecutive positive 2025 alerts through MJD 60859.3 / 2025-07-03 with median `drb = 0.999`) show a monotonic optical rebrightening reaching `g = 18.43` (`Δg = -0.80 mag`) and `r = 18.09` (`Δr = -0.54 mag`). The surge is independently confirmed across both overlapping ZTF fields (`790/5/4`: `Δg = -0.74 mag`; `791/8/3`: `Δg = -0.81 mag`), while three nearby Gaia DR3 comparison stars remain flat within `0.005–0.013 mag`. Paired (`≤3 d`) ZTF colors show strong bluer-when-brighter evolution (`g - r` shifting from `+0.59` in 2022 to `+0.31` in 2025; Spearman `ρ = +0.73`, `d(g-r)/dg = +0.48`), and the final NEOWISE-R visit on 2024-05-11 (MJD 60441.9) already showed a `>3σ` mid-IR rebound (`W1 = 14.38 ± 0.03`, `W2 = 13.69 ± 0.05`, `W1 - W2 = 0.70`). Direct ZTF DR PSF astrometry shifts by only `0.033"` (`~100 pc`) between 2022 and 2025 (and well-registered `rfid 790120119` positive difference alerts agree with 2020–2023 negative alerts to `0.007"`), confirming a nuclear AGN origin rather than an off-nuclear supernova.
>
> At `g ~ 18.4` (`r ~ 18.1`), a short (~15–20 min) optical spectrum on a 2–4 m telescope covering `4500–8000 Å` (rest-frame Hβ through Hα) will immediately test whether broad Balmer emission has re-emerged, establishing SDSS J130926.27+534130.6 as a rare repeating changing-look AGN.
