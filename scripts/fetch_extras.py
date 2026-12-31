#!/usr/bin/env python3
"""
Fetch remaining metadata:
1. DESI DR1 agngal VAC, zpix (exact fiber coords), emfit, stellar_mass_emline from NOIRLab Data Lab
2. SDSS DR17 SpecObjAll (instrument, survey, plate, mjd, fiberid, plug_ra, plug_dec) from SkyServer
3. CDS FTP /ftp/cats/ for Guo+25 (J/ApJS/278/28 — 561 DESI DR1 CL-AGNs!), Guo+24 (J/ApJS/270/26),
   Zeltyn+24 (J/ApJ/966/85), Wang+24 (J/ApJS/272/13)
4. ALeRCE /lightcurve endpoint for ZTF18aaqkfet (includes forced_photometry if present!)
"""
import json, csv, ssl, re, gzip, urllib.request, urllib.parse
from pathlib import Path

OUT = Path("data/xcube/paper10_referee_audit")
(OUT / "catalogs").mkdir(exist_ok=True)
CTX = ssl._create_unverified_context()
UA = {"User-Agent": "Paper10RefereeAudit/1.0"}

TARGETS = [
    ("J115907", 179.78258, 49.782743, 1091071817491179520, 39633244152399556),
    ("J130926", 197.35950, 53.691834, 9252677446419109888, 39633304386798630),
    ("J133628", 204.11924,  6.6593615, 2027788133147371520, 39627950953337335),
]

def fetch(url, timeout=45, binary=False):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, context=CTX, timeout=timeout) as r:
        d = r.read()
        return d if binary else d.decode("utf-8", errors="replace")

def datalab_csv(adql):
    url = "https://datalab.noirlab.edu/tap/sync?" + urllib.parse.urlencode({
        "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql
    })
    txt = fetch(url, timeout=45)
    if txt.lstrip().startswith("<"):
        raise RuntimeError(txt[:400])
    return list(csv.DictReader(txt.splitlines()))

def main():
    res = {}
    tids = [t[4] for t in TARGETS]
    sids = [t[3] for t in TARGETS]

    # Add rejected off-nuclear targets from audit_fetched_clean.json
    prev = json.loads((OUT / "audit_fetched_clean.json").read_text())
    rej = prev.get("rejected_offnuclear", [])
    all_tids = tids + [int(r["desi_tid"]) for r in rej if r.get("desi_tid")]
    all_sids = sids + [int(r["specObjID"]) for r in rej if r.get("specObjID")]

    # 1. DESI DR1 zpix, agngal, emfit, stellar_mass_emline
    for tbl in ["desi_dr1.zpix", "desi_dr1.agngal", "desi_dr1.emfit", "desi_dr1.stellar_mass_emline"]:
        try:
            rows = datalab_csv(f"SELECT * FROM {tbl} WHERE targetid IN ({','.join(map(str, all_tids))})")
            res[tbl] = rows
            print(f"OK  {tbl}: {len(rows)} rows")
        except Exception as e:
            res[tbl] = f"ERR: {e}"
            print(f"ERR {tbl}: {e}")

    # 2. SDSS DR17 SpecObjAll via SkyServer
    try:
        sql = f"""SELECT specObjID, plate, mjd, fiberID, instrument, survey, programname,
                         ra AS plug_ra, dec AS plug_dec, z, class, subClass, bestObjID, run2d
                  FROM SpecObjAll WHERE specObjID IN ({','.join(map(str, all_sids))})"""
        url = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?" + urllib.parse.urlencode({"cmd": sql, "format": "json"})
        j = json.loads(fetch(url, timeout=45))
        res["sdss_specobj"] = j[0]["Rows"] if j and "Rows" in j[0] else []
        print(f"OK  sdss_specobj: {len(res['sdss_specobj'])} rows")
    except Exception as e:
        res["sdss_specobj"] = f"ERR: {e}"
        print(f"ERR sdss_specobj: {e}")

    # 3. CDS FTP /ftp/cats/ for Guo+25, Guo+24, Zeltyn+24, Wang+24 + Guo+25/26 check
    cds = {}
    for name, path in [
        ("guo2025_ApJS278_28", "J/ApJS/278/28"),
        ("guo2024_ApJS270_26", "J/ApJS/270/26"),
        ("zeltyn2024_ApJ966_85", "J/ApJ/966/85"),
        ("wang2024_ApJS272_13", "J/ApJS/272/13"),
    ]:
        base = f"https://cdsarc.cds.unistra.fr/ftp/{path}/"
        alt = f"https://vizier.cds.unistra.fr/ftp/cats/{path}/"
        ok = False
        for b in [alt, base]:
            try:
                idx = fetch(b, timeout=30)
                files = re.findall(r'href="([^"]+)"', idx)
                files = [f for f in files if not f.startswith(("?", "/", "http")) and f != "../"]
                saved = []
                for fn in files:
                    if fn.endswith((".dat", ".dat.gz", ".txt", ".csv", ".tsv")) or fn == "ReadMe":
                        d = fetch(b + fn, timeout=35, binary=True)
                        if fn.endswith(".gz"):
                            d = gzip.decompress(d)
                            fn_out = fn[:-3]
                        else:
                            fn_out = fn
                        (OUT / "catalogs" / f"{name}_{fn_out}").write_bytes(d)
                        saved.append(f"{name}_{fn_out} ({len(d)} B)")
                cds[name] = {"url": b, "files": files, "saved": saved}
                print(f"OK  CDS {name}: {saved}")
                ok = True
                break
            except Exception as e:
                cds[name] = f"ERR ({b}): {e}"
        if not ok:
            print(f"ERR CDS {name}: {cds[name]}")
    res["cds"] = cds

    # 4. ALeRCE full /lightcurve (detections + non_detections + forced_photometry!) for ZTF18aaqkfet and ZTF19aavkyoh
    for oid in ["ZTF18aaqkfet", "ZTF19aavkyoh"]:
        try:
            lc = json.loads(fetch(f"https://api.alerce.online/ztf/v1/objects/{oid}/lightcurve", timeout=30))
            (OUT / f"alerce_{oid}_lightcurve.json").write_text(json.dumps(lc, indent=2))
            res[f"alerce_{oid}"] = {k: len(v) if isinstance(v, list) else type(v).__name__ for k, v in lc.items()}
            print(f"OK  ALeRCE {oid} lightcurve: {res[f'alerce_{oid}']}")
        except Exception as e:
            res[f"alerce_{oid}"] = f"ERR: {e}"
            print(f"ERR ALeRCE {oid}: {e}")

    # 5. Also check TNS via direct public CSV/API or web check? And check DESI DR1 CL-AGN paper Guo+25 Part II bibcode on ADS/VizieR
    try:
        # Check CDS FTP for any J/ApJS/278/ or J/ApJ/ or J/ApJS/279+ Guo catalogs via VizieR TAP
        adql = "SELECT table_name, description FROM tap_schema.tables WHERE LOWER(description) LIKE '%cl-agn%' OR LOWER(description) LIKE '%changing-look%'"
        url = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync?" + urllib.parse.urlencode({
            "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql
        })
        txt = fetch(url, timeout=45)
        rows = list(csv.DictReader(txt.splitlines()))
        res["vizier_all_clagn_tables"] = rows
        print(f"OK  VizieR TAP CL-AGN tables: {len(rows)} tables found")
        for rw in rows[-15:]:
            print("   ", rw)
    except Exception as e:
        res["vizier_all_clagn_tables"] = f"ERR: {e}"
        print(f"ERR VizieR TAP CL-AGN tables: {e}")

    (OUT / "audit_extras.json").write_text(json.dumps(res, indent=2))
    print("\nDONE -> audit_extras.json")

if __name__ == "__main__":
    main()
