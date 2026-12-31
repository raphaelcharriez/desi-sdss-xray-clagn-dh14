#!/usr/bin/env python3
"""
DH14 Stage 2: Direct raw-spectrum comparison of SDSS DR17 (2000-2015) vs
DESI DR1 (2021-2024) across our blind X-ray x SDSS parent sample + blind controls.

Zero-bloat design: streams DESI redrock/coadd and SDSS lite FITS in memory via BytesIO,
normalizes DESI -> SDSS using narrow [O III] 5007 (with aperture-safe broad-wing masking
and blue-continuum ratio checks), and hunts:
  1. Turn-On Changing-Look AGNs (narrow/quiescent SDSS -> emergent broad Hbeta/Halpha in DESI)
  2. Turn-Off Changing-Look AGNs (broad-line SDSS -> vanished broad Hbeta/Halpha in DESI)
  3. Extreme Coronal Line Emitters / hidden TDEs ([Fe X] 6374 / [Fe XIV] 5303 / He II 4686)
"""
import csv
import io
import json
import math
import os
import ssl
import sys
import time
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

SSL_CTX = ssl._create_unverified_context()

import numpy as np
from astropy.io import fits

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from healpix_util import ang2pix_nest

OUT_DIR = "data/xcube/dh14_desi_sdss"
HEADERS = {"User-Agent": "Mozilla/5.0 (compatible; AstroArchivalResearch/1.0)"}

# Blind positive control benchmark: famous published CL-AGNs in SDSS footprint
# (We check automatically which ones also have DESI DR1 coverage!)
KNOWN_CLAGN_CONTROLS = [
    {"survey": "CTRL_CLAGN", "xname": "J1011+5442_Runnoe16", "sdss_ra": 152.97075, "sdss_dec": 54.70178,
     "sdss_z": 0.246, "sdss_class": "QSO", "sdss_subclass": "BROADLINE", "plate": 771, "mjd": 52370, "fiberid": 438, "run2d": "26"},
    {"survey": "CTRL_CLAGN", "xname": "J0159+0033_LaMassa15", "sdss_ra": 29.99017, "sdss_dec": 0.55292,
     "sdss_z": 0.312, "sdss_class": "QSO", "sdss_subclass": "BROADLINE", "plate": 403, "mjd": 51871, "fiberid": 547, "run2d": "26"},
    {"survey": "CTRL_CLAGN", "xname": "J1554+3629_Gezari17", "sdss_ra": 238.66771, "sdss_dec": 36.49778,
     "sdss_z": 0.2368, "sdss_class": "GALAXY", "sdss_subclass": "AGN", "plate": 1681, "mjd": 53172, "fiberid": 534, "run2d": "26"},
    {"survey": "CTRL_CLAGN", "xname": "J1115+0544_Yan19", "sdss_ra": 168.90238, "sdss_dec": 5.74714,
     "sdss_z": 0.0899, "sdss_class": "GALAXY", "sdss_subclass": "", "plate": 835, "mjd": 52326, "fiberid": 456, "run2d": "26"},
    {"survey": "CTRL_CLAGN", "xname": "J1259+5515_Yang18", "sdss_ra": 194.79458, "sdss_dec": 55.25250,
     "sdss_z": 0.1987, "sdss_class": "GALAXY", "sdss_subclass": "AGN", "plate": 1039, "mjd": 52707, "fiberid": 233, "run2d": "26"},
]

def fetch_bytes(url, timeout=30, retries=2):
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            ctx = SSL_CTX if "sdss.org" in url else None
            with urllib.request.urlopen(req, timeout=timeout, context=ctx) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if attempt == retries - 1:
                return None
            time.sleep(1.5 * (attempt + 1))
        except urllib.error.URLError as e:
            if "nodename nor servname" in str(e):
                raise
            if attempt == retries - 1:
                return None
            time.sleep(1.5 * (attempt + 1))
        except Exception:
            if attempt == retries - 1:
                return None
            time.sleep(1.5 * (attempt + 1))
    return None

def check_desi_healpix(hp, targets):
    """Fetch redrock files for a single nside=64 healpix across main/bright & main/dark and match targets."""
    matched = {}
    hdir = hp // 100
    for survey, prog in [("main", "bright"), ("main", "dark"), ("sv3", "bright"), ("sv3", "dark")]:
        unmatched = [t for idx, t in targets if idx not in matched]
        if not unmatched:
            break
        url = f"https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/{survey}/{prog}/{hdir}/{hp}/redrock-{survey}-{prog}-{hp}.fits"
        raw = fetch_bytes(url, timeout=25, retries=2)
        if raw is None:
            continue
        try:
            with fits.open(io.BytesIO(raw)) as hdul:
                fm = hdul["FIBERMAP"].data
                zb = hdul["REDSHIFTS"].data
                efm = hdul["EXP_FIBERMAP"].data
                ra_arr = np.asarray(fm["TARGET_RA"], dtype=np.float64)
                dec_arr = np.asarray(fm["TARGET_DEC"], dtype=np.float64)
                tids = np.asarray(fm["TARGETID"], dtype=np.int64)
                # Build quick median MJD lookup
                mjd_by_tid = defaultdict(list)
                if "MJD" in efm.columns.names:
                    for tid_e, mjd_e in zip(efm["TARGETID"], efm["MJD"]):
                        if np.isfinite(mjd_e) and mjd_e > 50000:
                            mjd_by_tid[int(tid_e)].append(float(mjd_e))
                for idx, t in targets:
                    if idx in matched:
                        continue
                    tra, tdec = float(t["sdss_ra"]), float(t["sdss_dec"])
                    cosd = math.cos(math.radians(tdec))
                    sep_arcsec = np.hypot((ra_arr - tra) * cosd, dec_arr - tdec) * 3600.0
                    j = int(np.argmin(sep_arcsec))
                    if sep_arcsec[j] <= 2.0:
                        tid = int(tids[j])
                        zwarn = int(zb["ZWARN"][j])
                        desi_z = float(zb["Z"][j])
                        stype = str(zb["SPECTYPE"][j]).strip()
                        mjds = mjd_by_tid.get(tid, [])
                        desi_mjd = float(np.median(mjds)) if mjds else 59500.0
                        matched[idx] = {
                            "desi_survey": survey, "desi_program": prog, "desi_hp": hp,
                            "desi_row": j, "desi_tid": tid,
                            "desi_sep": round(float(sep_arcsec[j]), 3),
                            "desi_z": round(desi_z, 5), "desi_zwarn": zwarn,
                            "desi_spectype": stype, "desi_mjd": round(desi_mjd, 1),
                        }
        except Exception:
            continue
    return matched

def load_sdss_spectrum(plate, mjd, fiberid, run2d):
    p4 = f"{int(plate):04d}"
    f4 = f"{int(fiberid):04d}"
    m5 = f"{int(mjd):05d}"
    urls = []
    if str(run2d) in ("26", "103", "104"):
        urls.append(f"https://dr17.sdss.org/sas/dr17/sdss/spectro/redux/{run2d}/spectra/lite/{p4}/spec-{p4}-{m5}-{f4}.fits")
    else:
        urls.append(f"https://dr17.sdss.org/sas/dr17/eboss/spectro/redux/{run2d}/spectra/lite/{p4}/spec-{p4}-{m5}-{f4}.fits")
        urls.append(f"https://dr17.sdss.org/sas/dr17/eboss/spectro/redux/v5_13_2/spectra/lite/{p4}/spec-{p4}-{m5}-{f4}.fits")
        urls.append(f"https://dr17.sdss.org/sas/dr17/sdss/spectro/redux/26/spectra/lite/{p4}/spec-{p4}-{m5}-{f4}.fits")
    for u in urls:
        raw = fetch_bytes(u, timeout=25, retries=2)
        if raw:
            with fits.open(io.BytesIO(raw)) as hdul:
                c = hdul["COADD"].data
                wave = 10.0 ** np.asarray(c["loglam"], dtype=np.float64)
                flux = np.asarray(c["flux"], dtype=np.float64)
                ivar = np.asarray(c["ivar"], dtype=np.float64)
                mask = np.asarray(c["and_mask"], dtype=np.int64)
                good = (ivar > 0) & (mask == 0) & np.isfinite(flux)
                ivar = np.where(good, ivar, 0.0)
                return wave, flux, ivar, u
    return None

def load_desi_coadd_spectra(survey, prog, hp, rows_needed):
    """Download one DESI coadd FITS in RAM and extract combined B+R+Z 1D spectra for requested rows."""
    hdir = hp // 100
    url = f"https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/{survey}/{prog}/{hdir}/{hp}/coadd-{survey}-{prog}-{hp}.fits"
    raw = fetch_bytes(url, timeout=90, retries=2)
    if not raw:
        return {}
    out = {}
    try:
        with fits.open(io.BytesIO(raw)) as hdul:
            bw = np.asarray(hdul["B_WAVELENGTH"].data, dtype=np.float64)
            rw = np.asarray(hdul["R_WAVELENGTH"].data, dtype=np.float64)
            zw = np.asarray(hdul["Z_WAVELENGTH"].data, dtype=np.float64)
            bf, bi, bm = hdul["B_FLUX"].data, hdul["B_IVAR"].data, hdul["B_MASK"].data
            rf, ri, rm = hdul["R_FLUX"].data, hdul["R_IVAR"].data, hdul["R_MASK"].data
            zf, zi, zm = hdul["Z_FLUX"].data, hdul["Z_IVAR"].data, hdul["Z_MASK"].data
            # Stitch cleanly without overlap duplication: B < 5760, 5760 <= R < 7560, Z >= 7560
            mb = bw < 5760.0
            mr = (rw >= 5760.0) & (rw < 7560.0)
            mz = zw >= 7560.0
            wave = np.concatenate([bw[mb], rw[mr], zw[mz]])
            for j in rows_needed:
                # Handle both (Nobj, Nwave) and (Nwave,) shapes
                def row_slice(arr, idx):
                    a = np.asarray(arr, dtype=np.float64)
                    return a[idx] if a.ndim == 2 else a
                f = np.concatenate([row_slice(bf, j)[mb], row_slice(rf, j)[mr], row_slice(zf, j)[mz]])
                iv = np.concatenate([row_slice(bi, j)[mb], row_slice(ri, j)[mr], row_slice(zi, j)[mz]])
                mk = np.concatenate([row_slice(bm, j)[mb], row_slice(rm, j)[mr], row_slice(zm, j)[mz]])
                good = (iv > 0) & (mk == 0) & np.isfinite(f)
                iv = np.where(good, iv, 0.0)
                out[j] = (wave, f, iv, url)
    except Exception as e:
        print(f"  DESI coadd parse err {survey}/{prog}/{hp}: {e}")
    return out

def measure_line_window(rest_w, flux, ivar, line_wins, cont_left, cont_right):
    """Integrate excess flux above linear local continuum over one or more rest-frame windows."""
    valid = (ivar > 0) & np.isfinite(flux)
    ml = valid & (rest_w >= cont_left[0]) & (rest_w <= cont_left[1])
    mr = valid & (rest_w >= cont_right[0]) & (rest_w <= cont_right[1])
    if ml.sum() < 5 or mr.sum() < 5:
        return np.nan, np.nan, np.nan, np.nan
    wl = float(np.median(rest_w[ml]))
    wr = float(np.median(rest_w[mr]))
    fl = float(np.median(flux[ml]))
    fr = float(np.median(flux[mr]))
    # Continuum scatter estimate for conservative error floor
    sl = float(1.4826 * np.median(np.abs(flux[ml] - fl)))
    sr = float(1.4826 * np.median(np.abs(flux[mr] - fr)))
    cont_rms = max(1e-6, 0.5 * (sl + sr))

    mwin = np.zeros_like(valid)
    for lo, hi in line_wins:
        mwin |= valid & (rest_w >= lo) & (rest_w <= hi)
    if mwin.sum() < 4:
        return np.nan, np.nan, np.nan, np.nan

    w = rest_w[mwin]
    f = flux[mwin]
    iv = ivar[mwin]
    cont = fl + (fr - fl) * (w - wl) / max(1e-6, wr - wl)
    excess = f - cont
    # Pixel width dlambda in rest frame
    dw = np.median(np.diff(rest_w[valid])) if valid.sum() > 20 else 1.0
    if not np.isfinite(dw) or dw <= 0 or dw > 10:
        dw = 1.0
    integ = float(np.sum(excess) * dw)
    # Propagate formal + continuum-baseline uncertainty
    var_pix = np.maximum(1.0 / iv, cont_rms ** 2)
    err_stat = float(np.sqrt(np.sum(var_pix)) * dw)
    # Continuum level error across window
    n_pix = float(mwin.sum())
    err_cont = cont_rms * dw * n_pix / math.sqrt(max(1.0, min(ml.sum(), mr.sum())))
    err = math.hypot(err_stat, err_cont)
    snr = integ / err if err > 0 else 0.0
    cont_mid = max(0.05, 0.5 * (fl + fr))
    ew = integ / cont_mid
    return integ, err, snr, ew

def measure_band_median(rest_w, flux, ivar, lo, hi):
    m = (ivar > 0) & np.isfinite(flux) & (rest_w >= lo) & (rest_w <= hi)
    if m.sum() < 5:
        return np.nan
    return float(np.median(flux[m]))

def analyze_pair(z, sdss_spec, desi_spec):
    sw, sf, siv, _ = sdss_spec
    dw, df, div, _ = desi_spec
    srw = sw / (1.0 + z)
    drw = dw / (1.0 + z)

    # 1. Narrow [O III] 5007 flux for absolute aperture normalization
    so3_f, so3_e, so3_snr, _ = measure_line_window(srw, sf, siv, [(4990, 5025)], (4915, 4945), (5045, 5090))
    do3_f, do3_e, do3_snr, _ = measure_line_window(drw, df, div, [(4990, 5025)], (4915, 4945), (5045, 5090))

    # Continuum 5100-5200 & 4000-4100 & 5500-5650
    s_5100 = measure_band_median(srw, sf, siv, 5090, 5200)
    d_5100 = measure_band_median(drw, df, div, 5090, 5200)
    s_4050 = measure_band_median(srw, sf, siv, 3980, 4120)
    d_4050 = measure_band_median(drw, df, div, 3980, 4120)
    s_5600 = measure_band_median(srw, sf, siv, 5500, 5680)
    d_5600 = measure_band_median(drw, df, div, 5500, 5680)

    # Scaling factor DESI -> SDSS
    if np.isfinite(so3_f) and np.isfinite(do3_f) and so3_snr >= 5.0 and do3_snr >= 5.0 and do3_f > 0 and so3_f > 0:
        scale = so3_f / do3_f
        scale_mode = "OIII"
    elif np.isfinite(s_5100) and np.isfinite(d_5100) and d_5100 > 0.1 and s_5100 > 0.1:
        scale = s_5100 / d_5100
        scale_mode = "CONT5100"
    else:
        scale = 1.0
        scale_mode = "UNITY"
    scale = float(np.clip(scale, 0.25, 4.0))

    df_sc = df * scale
    div_sc = div / (scale ** 2)

    # 2. Broad Hbeta wings (mask narrow Hbeta 4848-4874!)
    shb_f, shb_e, shb_snr, shb_ew = measure_line_window(srw, sf, siv, [(4790, 4846), (4876, 4925)], (4600, 4720), (5060, 5160))
    dhb_f, dhb_e, dhb_snr, dhb_ew = measure_line_window(drw, df_sc, div_sc, [(4790, 4846), (4876, 4925)], (4600, 4720), (5060, 5160))

    # 3. Broad Halpha wings (mask narrow Halpha + [N II] 6535-6600!)
    sha_f, sha_e, sha_snr, sha_ew = measure_line_window(srw, sf, siv, [(6455, 6532), (6602, 6685)], (6310, 6420), (6770, 6880))
    dha_f, dha_e, dha_snr, dha_ew = measure_line_window(drw, df_sc, div_sc, [(6455, 6532), (6602, 6685)], (6310, 6420), (6770, 6880))

    # 4. Extreme coronal lines: [Fe X] 6374.5, [Fe XIV] 5302.9, He II 4685.7
    sfex_f, _, sfex_snr, _ = measure_line_window(srw, sf, siv, [(6363, 6386)], (6315, 6352), (6395, 6435))
    dfex_f, _, dfex_snr, _ = measure_line_window(drw, df_sc, div_sc, [(6363, 6386)], (6315, 6352), (6395, 6435))
    sfexiv_f, _, sfexiv_snr, _ = measure_line_window(srw, sf, siv, [(5292, 5314)], (5240, 5280), (5325, 5365))
    dfexiv_f, _, dfexiv_snr, _ = measure_line_window(drw, df_sc, div_sc, [(5292, 5314)], (5240, 5280), (5325, 5365))
    she2_f, _, she2_snr, _ = measure_line_window(srw, sf, siv, [(4665, 4705)], (4580, 4640), (4725, 4775))
    dhe2_f, _, dhe2_snr, _ = measure_line_window(drw, df_sc, div_sc, [(4665, 4705)], (4580, 4640), (4725, 4775))

    # Significance of broad-line flux change (DESI_scaled - SDSS)
    def delta_sigma(f2, e2, f1, e1):
        if not (np.isfinite(f2) and np.isfinite(e2) and np.isfinite(f1) and np.isfinite(e1)):
            return np.nan
        tot_e = math.hypot(e2, e1)
        return (f2 - f1) / tot_e if tot_e > 0 else 0.0

    dhb_sig = delta_sigma(dhb_f, dhb_e, shb_f, shb_e)
    dha_sig = delta_sigma(dha_f, dha_e, sha_f, sha_e)

    s_blue = (s_4050 / s_5600) if (np.isfinite(s_4050) and np.isfinite(s_5600) and s_5600 > 0.1) else np.nan
    d_blue = (d_4050 / d_5600) if (np.isfinite(d_4050) and np.isfinite(d_5600) and d_5600 > 0.1) else np.nan
    blue_ratio = (d_blue / s_blue) if (np.isfinite(s_blue) and np.isfinite(d_blue) and s_blue > 0.05) else np.nan

    def r2(v):
        return round(float(v), 2) if (v is not None and np.isfinite(v)) else ""

    return {
        "scale_mode": scale_mode, "scale": r2(scale),
        "s_o3_snr": r2(so3_snr), "d_o3_snr": r2(do3_snr),
        "s_hb_f": r2(shb_f), "d_hb_f": r2(dhb_f), "s_hb_snr": r2(shb_snr), "d_hb_snr": r2(dhb_snr),
        "s_hb_ew": r2(shb_ew), "d_hb_ew": r2(dhb_ew), "delta_hb_sig": r2(dhb_sig),
        "s_ha_f": r2(sha_f), "d_ha_f": r2(dha_f), "s_ha_snr": r2(sha_snr), "d_ha_snr": r2(dha_snr),
        "s_ha_ew": r2(sha_ew), "d_ha_ew": r2(dha_ew), "delta_ha_sig": r2(dha_sig),
        "s_fex_snr": r2(sfex_snr), "d_fex_snr": r2(dfex_snr),
        "s_fexiv_snr": r2(sfexiv_snr), "d_fexiv_snr": r2(dfexiv_snr),
        "s_he2_snr": r2(she2_snr), "d_he2_snr": r2(dhe2_snr),
        "blue_change": r2(blue_ratio),
    }

def main():
    in_csv = os.path.join(OUT_DIR, "xray_sdss_matches.csv")
    with open(in_csv) as f:
        rows = list(csv.DictReader(f))
    print(f"[1/4] Loaded {len(rows)} X-ray x SDSS DR17 galaxies + {len(KNOWN_CLAGN_CONTROLS)} blind CL-AGN controls")
    for ctrl in KNOWN_CLAGN_CONTROLS:
        c = dict(ctrl)
        c.setdefault("ra", c["sdss_ra"]); c.setdefault("dec", c["sdss_dec"])
        c.setdefault("flux", 0.0); c.setdefault("detlike", 0.0)
        c.setdefault("sep_arcsec", 0.0); c.setdefault("specObjID", c["xname"])
        rows.append(c)

    # Group by nside=64 nested healpix
    by_hp = defaultdict(list)
    for idx, r in enumerate(rows):
        hp = ang2pix_nest(64, float(r["sdss_ra"]), float(r["sdss_dec"]))
        by_hp[hp].append((idx, r))
    print(f"[2/4] Checking {len(by_hp)} unique DESI DR1 nside=64 healpixels across main/bright, main/dark, sv3...")

    desi_matches = {}
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = {ex.submit(check_desi_healpix, hp, tlist): hp for hp, tlist in by_hp.items()}
        for done_i, fut in enumerate(as_completed(futs), 1):
            res = fut.result()
            desi_matches.update(res)
            if done_i % 150 == 0 or done_i == len(by_hp):
                print(f"  Healpixels {done_i}/{len(by_hp)} | DESI matches found: {len(desi_matches)}")

    # Filter clean redshift matches
    pairs = []
    for idx, dm in desi_matches.items():
        r = dict(rows[idx])
        r.update(dm)
        z_s = float(r["sdss_z"])
        z_d = float(r["desi_z"])
        if dm["desi_zwarn"] == 0 and abs(z_s - z_d) < 0.01:
            pairs.append(r)

    ctrl_hits = [p["xname"] for p in pairs if p["survey"] == "CTRL_CLAGN"]
    print(f"[3/4] Clean (SDSS + DESI DR1) spectral pairs (ZWARN=0, |dz|<0.01): {len(pairs)}", flush=True)
    print(f"      Blind positive CL-AGN controls with DESI DR1 spectra: {ctrl_hits}", flush=True)

    # Save ALL 1096 matched pairs immediately so we never re-scan 2101 healpixels!
    pairs_csv = os.path.join(OUT_DIR, "dh14_all_sdss_desi_pairs.csv")
    if pairs:
        with open(pairs_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(pairs[0].keys()))
            w.writeheader()
            w.writerows(pairs)
        print(f"      Saved full pair list -> {pairs_csv}", flush=True)

    # Smart Two-Pass Selection for full raw coadd FITS streaming (avoids downloading 960 x 150 MB files!):
    # 1. ALL blind CL-AGN controls
    # 2. ALL SPECTYPE flips (SDSS GALAXY -> DESI QSO  OR  SDSS QSO -> DESI GALAXY!)
    # 3. ALL narrow-line / quiescent SDSS GALAXY targets (Turn-On CL-AGN & ECLE candidates!)
    # 4. 15 static broad-line QSO->QSO negative controls (calibrates aperture/noise floor!)
    selected = []
    n_flips_on = n_flips_off = n_narrow = n_neg = 0
    for p in pairs:
        sc = p["sdss_class"].upper()
        ss = p["sdss_subclass"].upper()
        dc = p["desi_spectype"].upper()
        if p["survey"] == "CTRL_CLAGN":
            p["dh14_bucket"] = "CTRL_POS"
            selected.append(p)
        elif sc == "GALAXY" and dc == "QSO":
            p["dh14_bucket"] = "FLIP_GAL_TO_QSO"
            n_flips_on += 1
            selected.append(p)
        elif (sc == "QSO" or "BROADLINE" in ss) and dc == "GALAXY":
            p["dh14_bucket"] = "FLIP_QSO_TO_GAL"
            n_flips_off += 1
            selected.append(p)
        elif sc == "GALAXY" and "BROADLINE" not in ss:
            p["dh14_bucket"] = "NARROW_GAL"
            n_narrow += 1
            selected.append(p)
        elif sc == "QSO" and dc == "QSO" and n_neg < 15:
            p["dh14_bucket"] = "CTRL_NEG_QSO"
            n_neg += 1
            selected.append(p)

    print(f"      Selected {len(selected)} priority pairs for full raw coadd diffing: "
          f"GAL->QSO flips={n_flips_on}, QSO/BL->GAL flips={n_flips_off}, "
          f"narrow GAL={n_narrow}, pos_ctrl={len(ctrl_hits)}, neg_ctrl={n_neg}", flush=True)

    # Group selected pairs by (desi_survey, desi_program, desi_hp)
    by_coadd = defaultdict(list)
    for i, p in enumerate(selected):
        by_coadd[(p["desi_survey"], p["desi_program"], int(p["desi_hp"]))].append((i, p))

    print(f"[4/4] Streaming {len(by_coadd)} DESI coadd FITS + {len(selected)} SDSS lite FITS in RAM...", flush=True)

    def process_coadd_group(key, plist):
        survey, prog, hp = key
        need_rows = sorted(set(int(p["desi_row"]) for _, p in plist))
        desi_map = load_desi_coadd_spectra(survey, prog, hp, need_rows)
        results = []
        for _, p in plist:
            dspec = desi_map.get(int(p["desi_row"]))
            if dspec is None:
                continue
            sspec = load_sdss_spectrum(p["plate"], p["mjd"], p["fiberid"], p["run2d"])
            if sspec is None:
                continue
            metrics = analyze_pair(float(p["sdss_z"]), sspec, dspec)
            out_row = dict(p)
            out_row.update(metrics)
            results.append(out_row)
        return results

    scored = []
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = {ex.submit(process_coadd_group, k, v): k for k, v in by_coadd.items()}
        for done_i, fut in enumerate(as_completed(futs), 1):
            try:
                scored.extend(fut.result())
            except Exception as e:
                print(f"  Group {futs[fut]} err: {e}", flush=True)
            if done_i % 15 == 0 or done_i == len(by_coadd):
                print(f"  Coadd groups {done_i}/{len(by_coadd)} | spectra analyzed: {len(scored)}", flush=True)

    out_csv = os.path.join(OUT_DIR, "dh14_sdss_desi_spectral_diff.csv")
    if scored:
        cols = list(scored[0].keys())
        with open(out_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols)
            w.writeheader()
            w.writerows(scored)
        print(f"\nSaved {len(scored)} analyzed SDSS-vs-DESI spectra -> {out_csv}")

    # Quick summary of top Turn-On, Turn-Off, ECLE, and Control results
    def fval(r, k):
        try:
            return float(r[k])
        except Exception:
            return float("nan")

    print("\n=== BLIND CL-AGN CONTROLS ===")
    for r in scored:
        if r["survey"] == "CTRL_CLAGN":
            print(f"  {r['xname']:22s} SDSS={r['sdss_class']}/{r['sdss_subclass']:9s} DESI={r['desi_spectype']:6s} "
                  f"scale={r['scale']}({r['scale_mode']}) dHb={r['delta_hb_sig']}s (EW {r['s_hb_ew']}->{r['d_hb_ew']}) "
                  f"dHa={r['delta_ha_sig']}s (EW {r['s_ha_ew']}->{r['d_ha_ew']}) blue={r['blue_change']}")

    print("\n=== TOP TURN-ON CANDIDATES (SDSS narrow/absent -> DESI broad emergent) ===")
    turnon = [r for r in scored if r["survey"] != "CTRL_CLAGN"
              and np.isfinite(fval(r, "delta_hb_sig")) and fval(r, "delta_hb_sig") >= 5.0
              and (not np.isfinite(fval(r, "s_hb_snr")) or fval(r, "s_hb_snr") < 4.0)
              and fval(r, "d_hb_snr") >= 6.0]
    turnon.sort(key=lambda r: fval(r, "delta_hb_sig"), reverse=True)
    for r in turnon[:20]:
        print(f"  {r['xname']:24s} ({r['survey']:6s}) z={float(r['sdss_z']):.4f} {r['sdss_class']}/{r['sdss_subclass']:10s}->{r['desi_spectype']:6s} "
              f"scale={r['scale']}({r['scale_mode']}) dHb={r['delta_hb_sig']}s (SNR {r['s_hb_snr']}->{r['d_hb_snr']}, EW {r['s_hb_ew']}->{r['d_hb_ew']}) "
              f"dHa={r['delta_ha_sig']}s (SNR {r['s_ha_snr']}->{r['d_ha_snr']}) blue={r['blue_change']}")

    print("\n=== TOP TURN-OFF CANDIDATES (SDSS strong broad -> DESI faded/vanished) ===")
    turnoff = [r for r in scored if r["survey"] != "CTRL_CLAGN"
               and np.isfinite(fval(r, "delta_hb_sig")) and fval(r, "delta_hb_sig") <= -5.0
               and fval(r, "s_hb_snr") >= 8.0]
    turnoff.sort(key=lambda r: fval(r, "delta_hb_sig"))
    for r in turnoff[:20]:
        print(f"  {r['xname']:24s} ({r['survey']:6s}) z={float(r['sdss_z']):.4f} {r['sdss_class']}/{r['sdss_subclass']:10s}->{r['desi_spectype']:6s} "
              f"scale={r['scale']}({r['scale_mode']}) dHb={r['delta_hb_sig']}s (SNR {r['s_hb_snr']}->{r['d_hb_snr']}, EW {r['s_hb_ew']}->{r['d_hb_ew']}) "
              f"dHa={r['delta_ha_sig']}s (SNR {r['s_ha_snr']}->{r['d_ha_snr']}) blue={r['blue_change']}")

    print("\n=== TOP EMERGENT CORONAL LINE ([Fe X] 6374 / [Fe XIV] 5303) CANDIDATES ===")
    ecle = [r for r in scored if r["survey"] != "CTRL_CLAGN"
            and ((np.isfinite(fval(r, "d_fex_snr")) and fval(r, "d_fex_snr") >= 5.0 and fval(r, "s_fex_snr") < 2.5)
                 or (np.isfinite(fval(r, "d_fexiv_snr")) and fval(r, "d_fexiv_snr") >= 5.0 and fval(r, "s_fexiv_snr") < 2.5))]
    ecle.sort(key=lambda r: max(fval(r, "d_fex_snr") if np.isfinite(fval(r, "d_fex_snr")) else 0,
                                fval(r, "d_fexiv_snr") if np.isfinite(fval(r, "d_fexiv_snr")) else 0), reverse=True)
    for r in ecle[:20]:
        print(f"  {r['xname']:24s} ({r['survey']:6s}) z={float(r['sdss_z']):.4f} "
              f"[FeX]: {r['s_fex_snr']}->{r['d_fex_snr']}s | [FeXIV]: {r['s_fexiv_snr']}->{r['d_fexiv_snr']}s | HeII: {r['s_he2_snr']}->{r['d_he2_snr']}s")

if __name__ == "__main__":
    main()
