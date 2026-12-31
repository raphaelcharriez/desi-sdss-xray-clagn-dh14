#!/usr/bin/env python3
"""
DH14 Stage 1 (Fast HEASARC TAP edition):
Pull bright point-like eRASS1 (`erass1main`) and XMM (`xmmssc`) X-ray sources
in the DESI DR1 footprint (Dec >= -10, |b| >= 20) via HEASARC TAP, combine with
our already-saved live Swift LSXPS transients, and cross-match against SDSS DR17
SpecObj (z = 0.015-0.38) via SkyServer SQL.
"""
import csv
import io
import json
import math
import os
import ssl
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

SDSS_SSL_CTX = ssl._create_unverified_context()

OUT_DIR = "data/xcube/dh14_desi_sdss"
DH16_DIR = "data/xcube/dh16_swift_lsxps"
os.makedirs(OUT_DIR, exist_ok=True)
HEADERS = {"User-Agent": "Mozilla/5.0 (compatible; AstroArchivalResearch/1.0)"}

def http_get(url, timeout=60, retries=3):
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode("utf-8", errors="replace")
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(2 * (attempt + 1))

def http_post(url, data_dict, timeout=60, retries=3, ctx=None):
    payload = urllib.parse.urlencode(data_dict).encode("utf-8")
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, data=payload, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=timeout, context=ctx) as r:
                return r.read().decode("utf-8", errors="replace")
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(2 * (attempt + 1))

def galactic_b(ra_deg, dec_deg):
    ra = math.radians(ra_deg)
    dec = math.radians(dec_deg)
    ra_ngp = math.radians(192.85948)
    dec_ngp = math.radians(27.12825)
    sin_b = math.sin(dec) * math.sin(dec_ngp) + math.cos(dec) * math.cos(dec_ngp) * math.cos(ra - ra_ngp)
    return math.degrees(math.asin(max(-1.0, min(1.0, sin_b))))

from astropy.io.votable import parse_single_table

def heasarc_tap(adql, label):
    url = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
    q = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable", "QUERY": adql})
    req = urllib.request.Request(url + "?" + q, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=120) as r:
        raw = r.read()
    if b'name="QUERY_STATUS" value="ERROR"' in raw:
        raise RuntimeError(f"TAP ERROR ({label}): {raw.decode('utf-8', 'replace')[:400]}")
    tbl = parse_single_table(io.BytesIO(raw)).to_table()
    rows = [{c: tbl[c][i] for c in tbl.colnames} for i in range(len(tbl))]
    print(f"  {label}: {len(rows)} rows", flush=True)
    return rows

def query_sdss_batch(chunk):
    conds = []
    for src in chunk:
        ra, dec = src["ra"], src["dec"]
        dra = 0.0020 / max(0.2, math.cos(math.radians(dec)))
        ddec = 0.0020
        conds.append(f"(s.ra BETWEEN {ra-dra:.5f} AND {ra+dra:.5f} AND s.dec BETWEEN {dec-ddec:.5f} AND {dec+ddec:.5f})")
    sql = (
        "SELECT s.specObjID, s.ra, s.dec, s.z, s.class, s.subClass, s.plate, s.mjd, s.fiberid, s.run2d "
        "FROM SpecObj AS s "
        "WHERE s.zWarning = 0 AND s.z BETWEEN 0.015 AND 0.38 AND (" + " OR ".join(conds) + ")"
    )
    url = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?" + urllib.parse.urlencode({"cmd": sql, "format": "csv"})
    txt = ""
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=45, context=SDSS_SSL_CTX) as r:
                txt = r.read().decode("utf-8", errors="replace")
            break
        except Exception:
            if attempt == 2:
                raise
            time.sleep(1.5 * (attempt + 1))
    lines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#")]
    if len(lines) < 2:
        return []
    sdss_rows = list(csv.DictReader(io.StringIO("\n".join(lines))))
    matches = []
    for sr in sdss_rows:
        sra, sdec = float(sr["ra"]), float(sr["dec"])
        best_src, best_sep = None, 999.0
        for src in chunk:
            dra = (sra - src["ra"]) * math.cos(math.radians(sdec))
            ddec = sdec - src["dec"]
            sep = math.hypot(dra, ddec) * 3600.0
            if sep < best_sep:
                best_sep = sep
                best_src = src
        if best_src and best_sep <= 5.0:
            row = dict(best_src)
            row.update({
                "sep_arcsec": round(best_sep, 2),
                "specObjID": sr["specObjID"],
                "sdss_ra": sra, "sdss_dec": sdec,
                "sdss_z": float(sr["z"]),
                "sdss_class": sr["class"].strip(),
                "sdss_subclass": sr["subClass"].strip(),
                "plate": int(sr["plate"]), "mjd": int(sr["mjd"]),
                "fiberid": int(sr["fiberid"]), "run2d": sr["run2d"].strip(),
            })
            matches.append(row)
    return matches

def main():
    # 1. Load already-saved live LSXPS transients
    with open(os.path.join(DH16_DIR, "lsxps_transients.json")) as f:
        lsxps = json.load(f)["rows"]
    print(f"[1/3] Loaded {len(lsxps)} live Swift LSXPS transients", flush=True)

    # 2. Pull bright point-like eRASS1 + XMM from HEASARC TAP (auto-detect exact columns)
    print("[2/3] Querying HEASARC xamin TAP for eRASS1 and XMM point sources (Dec >= -10, |b| >= 20)...", flush=True)
    er_sample = heasarc_tap("SELECT TOP 1 * FROM erass1main", "eRASS1 schema check")
    ecols = list(er_sample[0].keys()) if er_sample else []
    e_fl = next((c for c in ["b1_flux", "ml_flux_1", "flux_1", "b0_flux", "flux"] if c in ecols),
                next((c for c in ecols if "flux" in c.lower() and "err" not in c.lower()), None))
    e_lk = next((c for c in ["b0_detect_likelihood", "det_like_0", "det_like"] if c in ecols),
                next((c for c in ecols if "like" in c.lower() and "ext" not in c.lower()), None))
    e_ex = next((c for c in ["source_extent", "ext", "extent"] if c in ecols), None)
    print(f"  eRASS1 picked: flux={e_fl}, like={e_lk}, ext={e_ex}", flush=True)
    e_where = ["dec >= -10.0", "dec <= 65.0"]
    if e_ex: e_where.append(f"{e_ex} = 0")
    if e_lk: e_where.append(f"{e_lk} >= 25.0")
    if e_fl: e_where.append(f"{e_fl} >= 2.0e-13")
    erass_rows = heasarc_tap(
        f"SELECT name, ra, dec, {e_fl} AS ml_flux_1 FROM erass1main WHERE " + " AND ".join(e_where),
        "eRASS1 (F>=2e-13)"
    )

    xmm_sample = heasarc_tap("SELECT TOP 1 * FROM xmmssc", "XMMSSC schema check")
    xcols = list(xmm_sample[0].keys()) if xmm_sample else []
    ext_c = next((c for c in ["sc_extent", "ep_extent", "extent"] if c in xcols),
                 next((c for c in xcols if "extent" in c.lower() and "err" not in c.lower() and "ml" not in c.lower()), None))
    ml_c = next((c for c in ["sc_det_ml", "ep_8_det_ml", "det_ml", "sc_ep_8_det_ml"] if c in xcols),
                next((c for c in xcols if "det_ml" in c.lower()), None))
    fl_c = next((c for c in ["sc_ep_8_flux", "ep_8_flux", "flux"] if c in xcols),
                next((c for c in xcols if "flux" in c.lower() and "err" not in c.lower()), None))
    print(f"  XMMSSC picked: flux={fl_c}, ml={ml_c}, ext={ext_c}", flush=True)
    x_where = ["dec >= -10.0", "dec <= 65.0"]
    if ext_c: x_where.append(f"{ext_c} = 0")
    if ml_c: x_where.append(f"{ml_c} >= 25.0")
    if fl_c: x_where.append(f"{fl_c} >= 2.5e-13")
    xmm_rows = heasarc_tap(
        f"SELECT name, ra, dec, {fl_c} AS ep_8_flux FROM xmmssc WHERE " + " AND ".join(x_where),
        "XMMSSC (F>=2.5e-13)"
    )

    all_x = []
    for r in lsxps:
        if -10.0 <= r["dec"] <= 65.0 and abs(galactic_b(r["ra"], r["dec"])) >= 15.0:
            all_x.append({"survey": "LSXPS", "xname": r["name"], "ra": r["ra"], "dec": r["dec"], "flux": 0.0, "detlike": 0.0})
    for r in erass_rows:
        try:
            ra, dec = float(r["ra"]), float(r["dec"])
            if abs(galactic_b(ra, dec)) >= 20.0:
                all_x.append({"survey": "eRASS1", "xname": str(r["name"]).strip(), "ra": ra, "dec": dec,
                              "flux": float(r["ml_flux_1"]), "detlike": 99.0})
        except Exception:
            pass
    for r in xmm_rows:
        try:
            ra, dec = float(r["ra"]), float(r["dec"])
            if abs(galactic_b(ra, dec)) >= 20.0:
                all_x.append({"survey": "XMMSSC", "xname": str(r["name"]).strip(), "ra": ra, "dec": dec,
                              "flux": float(r["ep_8_flux"]), "detlike": 99.0})
        except Exception:
            pass

    print(f"[3/3] Cross-matching {len(all_x)} high-lat X-ray sources against SDSS DR17 SpecObj (z=0.015-0.38)...", flush=True)
    chunks = [all_x[i:i+25] for i in range(0, len(all_x), 25)]
    all_matches = []
    errors = 0
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(query_sdss_batch, ch): idx for idx, ch in enumerate(chunks)}
        for done_i, fut in enumerate(as_completed(futs), 1):
            try:
                all_matches.extend(fut.result())
            except Exception as e:
                errors += 1
                if errors <= 5:
                    print(f"  Batch {futs[fut]} err: {e}", flush=True)
            if done_i % 50 == 0 or done_i == len(chunks):
                print(f"  SDSS batches {done_i}/{len(chunks)} | matches: {len(all_matches)} | errs: {errors}", flush=True)

    prio = {"LSXPS": 0, "eRASS1": 1, "XMMSSC": 2}
    by_spec = {}
    for m in all_matches:
        k = m["specObjID"]
        if k not in by_spec or prio.get(m["survey"], 9) < prio.get(by_spec[k]["survey"], 9):
            by_spec[k] = m

    dedup = list(by_spec.values())
    n_narrow = sum(1 for m in dedup if m["sdss_class"] == "GALAXY" and "BROADLINE" not in m["sdss_subclass"].upper())
    n_broad = sum(1 for m in dedup if m["sdss_class"] == "QSO" or "BROADLINE" in m["sdss_subclass"].upper())
    print(f"\nDONE! Unique X-ray x SDSS DR17 galaxies (z=0.015-0.38): {len(dedup)}")
    print(f"  Narrow/quiescent GALAXY (Turn-On / ECLE targets): {n_narrow}")
    print(f"  Broad-line / QSO (Turn-Off targets): {n_broad}")

    out_csv = os.path.join(OUT_DIR, "xray_sdss_matches.csv")
    if dedup:
        with open(out_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(dedup[0].keys()))
            w.writeheader()
            w.writerows(dedup)
        print(f"Saved -> {out_csv}")

if __name__ == "__main__":
    main()
