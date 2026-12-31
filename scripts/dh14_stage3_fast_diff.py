#!/usr/bin/env python3
"""
DH14 Stage 3 (Ultra-Fast HTTP-Range DESI Coadd Reader):
Reads ONLY the 1D wavelength/flux/ivar/mask rows needed from DESI DR1 coadd FITS
files via HTTP Range requests — skipping the massive 3D *_RESOLUTION matrices
(which are ~92% of every DESI coadd FITS file!), making raw-spectrum diffing
~25x faster with ZERO disk bloat!

Analyzes:
  - ALL 43 pure narrow/quiescent SDSS GALAXY -> DESI QSO flips (Turn-On CL-AGNs!)
  - ALL 94 SDSS QSO/BROADLINE -> DESI GALAXY flips (Turn-Off CL-AGNs!)
  - ALL 3 blind positive CL-AGN controls (J0159+0033, J1011+5442, J1554+3629)
  - 15 static broad-line QSO -> QSO negative controls
"""
import csv
import io
import math
import os
import http.client
import ssl
import struct
import sys
import threading
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
from astropy.io import fits

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dh14_stage2_spectral_scan import analyze_pair, load_sdss_spectrum

OUT_DIR = "data/xcube/dh14_desi_sdss"
HEADERS = {"User-Agent": "Mozilla/5.0 (compatible; AstroArchivalResearch/1.0)", "Connection": "keep-alive"}
SSL_CTX = ssl._create_unverified_context()
_TLS = threading.local()

def get_conn(host):
    conns = getattr(_TLS, "conns", None)
    if conns is None:
        conns = {}
        _TLS.conns = conns
    if host not in conns:
        conns[host] = http.client.HTTPSConnection(host, timeout=30)
    return conns[host]

def http_range(url, start, end, timeout=30, retries=5):
    parsed = urllib.parse.urlparse(url)
    host = parsed.netloc
    path = parsed.path
    for attempt in range(retries):
        try:
            conn = get_conn(host)
            conn.request("GET", path, headers={**HEADERS, "Range": f"bytes={start}-{end}"})
            resp = conn.getresponse()
            body = resp.read()
            if resp.status in (200, 206):
                return body
            if resp.status in (429, 500, 502, 503, 504) and attempt < retries - 1:
                time.sleep(1.5 * (attempt + 1))
                continue
            raise RuntimeError(f"HTTP {resp.status} for {path}")
        except OSError as e:
            if "nodename nor servname" in str(e):
                raise
            # Reset stale keep-alive socket and retry
            if hasattr(_TLS, "conns") and host in _TLS.conns:
                try: _TLS.conns[host].close()
                except Exception: pass
                del _TLS.conns[host]
            if attempt < retries - 1:
                time.sleep(1.0 * (attempt + 1))
                continue
            raise
        except Exception:
            if hasattr(_TLS, "conns") and host in _TLS.conns:
                try: _TLS.conns[host].close()
                except Exception: pass
                del _TLS.conns[host]
            if attempt < retries - 1:
                time.sleep(1.5 * (attempt + 1))
                continue
            raise

def parse_fits_header_cards(hdr_bytes):
    cards = {}
    for i in range(0, len(hdr_bytes), 80):
        card = hdr_bytes[i:i+80].decode("ascii", errors="ignore")
        if card.startswith("END     "):
            return cards, True
        if "=" in card[:10]:
            k = card[:8].strip()
            v = card[10:].split("/")[0].strip().strip("'").strip()
            cards[k] = v
    return cards, False

def read_hdu_header_at(url, offset):
    """Read one FITS HDU header starting at `offset` (2880-byte blocks) via HTTP Range."""
    buf = http_range(url, offset, offset + 2880 * 4 - 1)  # 11.5 KB grabs almost any header in 1 RTT
    pos = 0
    all_cards = {}
    while True:
        while pos + 2880 <= len(buf):
            block = buf[pos:pos+2880]
            cards, done = parse_fits_header_cards(block)
            all_cards.update(cards)
            pos += 2880
            if done:
                return all_cards, offset + pos
        more = http_range(url, offset + len(buf), offset + len(buf) + 2880 * 4 - 1)
        if not more:
            return all_cards, offset + len(buf)
        buf += more

def hdu_data_bytes(cards):
    bitpix = abs(int(cards.get("BITPIX", 8))) // 8
    naxis = int(cards.get("NAXIS", 0))
    if naxis == 0:
        return 0
    n = 1
    for i in range(1, naxis + 1):
        n *= int(cards.get(f"NAXIS{i}", 1))
    pcount = int(cards.get("PCOUNT", 0))
    gcount = int(cards.get("GCOUNT", 1))
    raw = bitpix * gcount * (pcount + n)
    return ((raw + 2879) // 2880) * 2880

def fetch_desi_rows_range(survey, prog, hp, rows_needed):
    """Stream ONLY the exact requested rows of B/R/Z wavelength, flux, ivar, mask via HTTP Range!"""
    hdir = hp // 100
    url = f"https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/{survey}/{prog}/{hdir}/{hp}/coadd-{survey}-{prog}-{hp}.fits"
    want_1d = {"B_WAVELENGTH", "R_WAVELENGTH", "Z_WAVELENGTH"}
    want_2d = {"B_FLUX", "B_IVAR", "B_MASK", "R_FLUX", "R_IVAR", "R_MASK", "Z_FLUX", "Z_IVAR", "Z_MASK"}
    wanted = want_1d | want_2d

    # Walk FITS HDU headers via HTTP Range (skipping huge *_RESOLUTION data blocks completely!)
    offset = 0
    hdu_info = {}
    for _ in range(25):
        cards, data_start = read_hdu_header_at(url, offset)
        dbytes = hdu_data_bytes(cards)
        extname = cards.get("EXTNAME", "PRIMARY").strip()
        if extname in wanted:
            hdu_info[extname] = (cards, data_start)
        offset = data_start + dbytes
        if len(hdu_info) == len(wanted):
            break
        if extname == "SCORES" or (extname == "" and _ > 0):
            break

    if len(hdu_info) < len(wanted):
        return {}

    def read_1d(name):
        cards, dstart = hdu_info[name]
        n = int(cards["NAXIS1"])
        bp = int(cards["BITPIX"])
        dt = ">f8" if bp == -64 else (">f4" if bp == -32 else ">i4")
        esz = abs(bp) // 8
        raw = http_range(url, dstart, dstart + n * esz - 1)
        return np.frombuffer(raw, dtype=dt).astype(np.float64)

    def read_row(name, row_idx):
        cards, dstart = hdu_info[name]
        n1 = int(cards["NAXIS1"])
        bp = int(cards["BITPIX"])
        dt = ">f8" if bp == -64 else (">f4" if bp == -32 else ">i4")
        esz = abs(bp) // 8
        rstart = dstart + row_idx * n1 * esz
        raw = http_range(url, rstart, rstart + n1 * esz - 1)
        return np.frombuffer(raw, dtype=dt)

    bw, rw, zw = read_1d("B_WAVELENGTH"), read_1d("R_WAVELENGTH"), read_1d("Z_WAVELENGTH")
    mb = bw < 5760.0
    mr = (rw >= 5760.0) & (rw < 7560.0)
    mz = zw >= 7560.0
    wave = np.concatenate([bw[mb], rw[mr], zw[mz]])

    out = {}
    for j in rows_needed:
        f = np.concatenate([read_row("B_FLUX", j)[mb], read_row("R_FLUX", j)[mr], read_row("Z_FLUX", j)[mz]]).astype(np.float64)
        iv = np.concatenate([read_row("B_IVAR", j)[mb], read_row("R_IVAR", j)[mr], read_row("Z_IVAR", j)[mz]]).astype(np.float64)
        mk = np.concatenate([read_row("B_MASK", j)[mb], read_row("R_MASK", j)[mr], read_row("Z_MASK", j)[mz]]).astype(np.int64)
        good = (iv > 0) & (mk == 0) & np.isfinite(f)
        iv = np.where(good, iv, 0.0)
        out[j] = (wave, f, iv, url)
    return out

def main():
    pairs_csv = os.path.join(OUT_DIR, "dh14_all_sdss_desi_pairs.csv")
    with open(pairs_csv) as f:
        pairs = list(csv.DictReader(f))

    selected = []
    n_neg = 0
    for p in pairs:
        sc = p["sdss_class"].upper()
        ss = p["sdss_subclass"].upper()
        dc = p["desi_spectype"].upper()
        if p["survey"] == "CTRL_CLAGN":
            p["dh14_bucket"] = "CTRL_POS"
            selected.append(p)
        elif sc == "GALAXY" and "BROADLINE" not in ss and dc == "QSO":
            p["dh14_bucket"] = "FLIP_GAL_TO_QSO"
            selected.append(p)
        elif (sc == "QSO" or "BROADLINE" in ss) and dc == "GALAXY":
            p["dh14_bucket"] = "FLIP_QSO_TO_GAL"
            selected.append(p)
        elif sc == "GALAXY" and "BROADLINE" not in ss:
            p["dh14_bucket"] = "NARROW_GAL"
            selected.append(p)
        elif sc == "QSO" and dc == "QSO" and n_neg < 15:
            p["dh14_bucket"] = "CTRL_NEG_QSO"
            n_neg += 1
            selected.append(p)

    by_coadd = defaultdict(list)
    for p in selected:
        by_coadd[(p["desi_survey"], p["desi_program"], int(p["desi_hp"]))].append(p)

    print(f"[DH14 Stage 3] Fast HTTP-Range diffing {len(selected)} priority pairs across {len(by_coadd)} healpixels...", flush=True)

    def run_group(key, plist):
        survey, prog, hp = key
        rows_need = sorted(set(int(p["desi_row"]) for p in plist))
        dmap = fetch_desi_rows_range(survey, prog, hp, rows_need)
        res = []
        for p in plist:
            dspec = dmap.get(int(p["desi_row"]))
            if dspec is None:
                continue
            sspec = load_sdss_spectrum(p["plate"], p["mjd"], p["fiberid"], p["run2d"])
            if sspec is None:
                continue
            m = analyze_pair(float(p["sdss_z"]), sspec, dspec)
            rec = dict(p)
            rec.update(m)
            res.append(rec)
        return res

    scored = []
    errs = 0
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(run_group, k, v): k for k, v in by_coadd.items()}
        for i, fut in enumerate(as_completed(futs), 1):
            try:
                scored.extend(fut.result())
            except Exception as e:
                errs += 1
                if errs <= 5:
                    print(f"  Group {futs[fut]} err: {e}", flush=True)
            if i % 15 == 0 or i == len(by_coadd):
                print(f"  Progress {i}/{len(by_coadd)} healpixels | spectra analyzed: {len(scored)} | errs: {errs}", flush=True)

    out_csv = os.path.join(OUT_DIR, "dh14_sdss_desi_spectral_diff.csv")
    if scored:
        with open(out_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(scored[0].keys()))
            w.writeheader()
            w.writerows(scored)
        print(f"\nSaved {len(scored)} diffed spectra -> {out_csv}")

    def fval(r, k):
        try: return float(r[k])
        except Exception: return float("nan")

    print("\n=== BLIND POSITIVE CL-AGN CONTROLS ===")
    for r in scored:
        if r["dh14_bucket"] == "CTRL_POS":
            print(f"  [POS] {r['xname']:22s} scale={r['scale']}({r['scale_mode']}) "
                  f"dHb={r['delta_hb_sig']}s (SNR {r['s_hb_snr']}->{r['d_hb_snr']}, EW {r['s_hb_ew']}->{r['d_hb_ew']}) "
                  f"dHa={r['delta_ha_sig']}s (SNR {r['s_ha_snr']}->{r['d_ha_snr']}) blue={r['blue_change']}")

    print("\n=== BLIND STATIC QSO NEGATIVE CONTROLS (median |dHb|, |dHa|) ===")
    negs = [r for r in scored if r["dh14_bucket"] == "CTRL_NEG_QSO"]
    if negs:
        print(f"  N={len(negs)} | median dHb={np.nanmedian([fval(r,'delta_hb_sig') for r in negs]):.2f}s | "
              f"median blue_change={np.nanmedian([fval(r,'blue_change') for r in negs]):.2f}")

    print("\n=== TOP TURN-ON CL-AGN CANDIDATES (SDSS narrow/absent -> DESI strong broad Hb/Ha + blue rise!) ===")
    turnon = [r for r in scored if r["dh14_bucket"] in ("FLIP_GAL_TO_QSO", "NARROW_GAL")
              and ((np.isfinite(fval(r, "delta_hb_sig")) and fval(r, "delta_hb_sig") >= 5.0 and fval(r, "d_hb_snr") >= 6.0 and fval(r, "s_hb_snr") < 4.0)
                   or (np.isfinite(fval(r, "delta_ha_sig")) and fval(r, "delta_ha_sig") >= 6.0 and fval(r, "d_ha_snr") >= 8.0 and fval(r, "s_ha_snr") < 4.0))]
    turnon.sort(key=lambda r: max(fval(r, "delta_hb_sig") if np.isfinite(fval(r, "delta_hb_sig")) else 0,
                                  fval(r, "delta_ha_sig") if np.isfinite(fval(r, "delta_ha_sig")) else 0), reverse=True)
    for r in turnon[:25]:
        print(f"  [{r['dh14_bucket']:15s}] {r['xname']:23s} z={float(r['sdss_z']):.4f} {r['sdss_class']}/{r['sdss_subclass']:11s}->{r['desi_spectype']:6s} "
              f"sc={r['scale']}({r['scale_mode']}) dHb={r['delta_hb_sig']}s(SNR {r['s_hb_snr']}->{r['d_hb_snr']}) "
              f"dHa={r['delta_ha_sig']}s(SNR {r['s_ha_snr']}->{r['d_ha_snr']}) blue={r['blue_change']}")

    print("\n=== TOP TURN-OFF CL-AGN CANDIDATES (SDSS strong broad -> DESI vanished/faded!) ===")
    turnoff = [r for r in scored if r["dh14_bucket"] == "FLIP_QSO_TO_GAL"
               and ((np.isfinite(fval(r, "delta_hb_sig")) and fval(r, "delta_hb_sig") <= -5.0 and fval(r, "s_hb_snr") >= 6.0)
                    or (np.isfinite(fval(r, "delta_ha_sig")) and fval(r, "delta_ha_sig") <= -6.0 and fval(r, "s_ha_snr") >= 8.0))]
    turnoff.sort(key=lambda r: min(fval(r, "delta_hb_sig") if np.isfinite(fval(r, "delta_hb_sig")) else 0,
                                   fval(r, "delta_ha_sig") if np.isfinite(fval(r, "delta_ha_sig")) else 0))
    for r in turnoff[:25]:
        print(f"  [{r['dh14_bucket']:15s}] {r['xname']:23s} z={float(r['sdss_z']):.4f} {r['sdss_class']}/{r['sdss_subclass']:11s}->{r['desi_spectype']:6s} "
              f"sc={r['scale']}({r['scale_mode']}) dHb={r['delta_hb_sig']}s(SNR {r['s_hb_snr']}->{r['d_hb_snr']}) "
              f"dHa={r['delta_ha_sig']}s(SNR {r['s_ha_snr']}->{r['d_ha_snr']}) blue={r['blue_change']}")

    print("\n=== TOP EMERGENT CORONAL LINE ([Fe X] 6374 / [Fe XIV] 5303) CANDIDATES ===")
    ecle = [r for r in scored if r["dh14_bucket"] != "CTRL_POS"
            and ((np.isfinite(fval(r, "d_fex_snr")) and fval(r, "d_fex_snr") >= 5.0 and fval(r, "s_fex_snr") < 2.5)
                 or (np.isfinite(fval(r, "d_fexiv_snr")) and fval(r, "d_fexiv_snr") >= 5.0 and fval(r, "s_fexiv_snr") < 2.5))]
    for r in ecle[:20]:
        print(f"  {r['xname']:23s} z={float(r['sdss_z']):.4f} [FeX]:{r['s_fex_snr']}->{r['d_fex_snr']}s | "
              f"[FeXIV]:{r['s_fexiv_snr']}->{r['d_fexiv_snr']}s | HeII:{r['s_he2_snr']}->{r['d_he2_snr']}s")

if __name__ == "__main__":
    main()
