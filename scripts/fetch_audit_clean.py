#!/usr/bin/env python3
"""
Clean, fast, resilient archive fetcher for Paper #10 Referee-Proofing Audit.
"""
import os, sys, json, csv, ssl, math, re, gzip, urllib.request, urllib.parse
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

OUT = Path("data/xcube/paper10_referee_audit")
OUT.mkdir(parents=True, exist_ok=True)
(OUT / "catalogs").mkdir(exist_ok=True)

CTX = ssl._create_unverified_context()
UA = {"User-Agent": "Paper10RefereeAudit/1.0"}

TARGETS = [
    {"key": "J115907", "sdss_name": "SDSS J115907.82+494657.8", "xname": "5XMM J115907.9+494658",
     "ra": 179.78258, "dec": 49.782743, "z": 0.2096577, "specObjID": 1091071817491179520,
     "plate": 969, "mjd": 52442, "fiberid": 272, "desi_tid": 39633244152399556, "desi_mjd": 59656.3},
    {"key": "J130926", "sdss_name": "SDSS J130926.27+534130.6", "xname": "5XMM J130926.2+534131",
     "ra": 197.35950, "dec": 53.691834, "z": 0.1823297, "specObjID": 9252677446419109888,
     "plate": 8218, "mjd": 57519, "fiberid": 116, "desi_tid": 39633304386798630, "desi_mjd": 59599.5},
    {"key": "J133628", "sdss_name": "SDSS J133628.61+063933.7", "xname": "1eRASS J133628.5+063933",
     "ra": 204.11924, "dec":  6.6593615, "z": 0.2813944, "specObjID": 2027788133147371520,
     "plate": 1801, "mjd": 54156, "fiberid": 154, "desi_tid": 39627950953337335, "desi_mjd": 59722.2},
]

def fetch(url, timeout=45, binary=False):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, context=CTX, timeout=timeout) as r:
        d = r.read()
        return d if binary else d.decode("utf-8", errors="replace")

def datalab_csv(adql, timeout=45):
    url = "https://datalab.noirlab.edu/tap/sync?" + urllib.parse.urlencode({
        "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql
    })
    txt = fetch(url, timeout=timeout)
    if txt.lstrip().startswith("<"):
        raise RuntimeError(f"DataLab XML/HTML error: {txt[:300]}")
    return list(csv.DictReader(txt.splitlines()))

def box_where(ra, dec, arcsec=5.0, racol="ra", deccol="dec"):
    ddec = arcsec / 3600.0
    dra = ddec / max(0.1, math.cos(math.radians(dec)))
    return f"{racol} BETWEEN {ra-dra:.7f} AND {ra+dra:.7f} AND {deccol} BETWEEN {dec-ddec:.7f} AND {dec+ddec:.7f}"

def load_rejected_offnuclear():
    pairs = {}
    with open("data/xcube/dh14_desi_sdss/dh14_all_sdss_desi_pairs.csv") as f:
        for r in csv.DictReader(f):
            pairs[r["xname"]] = r
    out = []
    with open("data/xcube/dh14_desi_sdss/dh14_sdss_desi_spectral_diff.csv") as f:
        for r in csv.DictReader(f):
            sep = float(r.get("desi_sep", 0) or 0)
            if sep > 1.2:
                pr = pairs.get(r["xname"], {})
                out.append({
                    "xname": r["xname"], "ra": float(r["ra"]), "dec": float(r["dec"]),
                    "desi_sep": sep, "delta_hb_sig": float(r.get("delta_hb_sig", 0) or 0),
                    "delta_ha_sig": float(r.get("delta_ha_sig", 0) or 0),
                    "scale": float(r.get("scale", 0) or 0),
                    "specObjID": pr.get("specObjID", ""), "desi_tid": pr.get("desi_tid", ""),
                    "sdss_ra": pr.get("sdss_ra", ""), "sdss_dec": pr.get("sdss_dec", ""),
                    "plate": pr.get("plate", ""), "mjd": pr.get("mjd", ""), "fiberid": pr.get("fiberid", ""),
                    "run2d": pr.get("run2d", ""),
                })
    out.sort(key=lambda x: abs(x["delta_ha_sig"]), reverse=True)
    return out

def main():
    res = {"errors": []}
    rejected = load_rejected_offnuclear()
    res["rejected_offnuclear"] = rejected
    all_tids = [t["desi_tid"] for t in TARGETS] + [int(r["desi_tid"]) for r in rejected if r.get("desi_tid")]
    all_sids = [t["specObjID"] for t in TARGETS] + [int(r["specObjID"]) for r in rejected if r.get("specObjID")]

    def q_desi():
        return datalab_csv(f"""
        SELECT targetid, target_ra, target_dec, z, zwarn, spectype, subtype, survey, program,
               flux_g, flux_r, flux_z, fiberflux_g, fiberflux_r, fiberflux_z,
               fibertotflux_g, fibertotflux_r, fibertotflux_z,
               mean_fiber_ra, mean_fiber_dec, mean_mjd, coadd_numexp, coadd_exptime
        FROM desi_dr1.zpix WHERE targetid IN ({','.join(map(str, all_tids))})
        """)

    def q_sdss_spec():
        return datalab_csv(f"""
        SELECT specobjid, plate, mjd, fiberid, instrument, survey, programname,
               ra AS plug_ra, dec AS plug_dec, z, class, subclass, bestobjid
        FROM sdss_dr17.specobj WHERE specobjid IN ({','.join(map(str, all_sids))})
        """)

    def q_sdss_photo_skyserver(ra, dec):
        sql = f"""SELECT TOP 5 objID, ra, dec, type, psfMag_g, psfMag_r, psfMag_i,
                  fiberMag_g, fiberMag_r, fiberMag_i, fiber2Mag_g, fiber2Mag_r, fiber2Mag_i,
                  cModelMag_g, cModelMag_r, cModelMag_i, petroMag_g, petroMag_r, petroMag_i,
                  petroR50_r, petroR90_r
                  FROM PhotoObjAll WHERE {box_where(ra, dec, 4.0)}"""
        url = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?" + urllib.parse.urlencode({"cmd": sql, "format": "json"})
        j = json.loads(fetch(url, timeout=45))
        return j[0]["Rows"] if j and "Rows" in j[0] else []

    def q_gaia(ra, dec, arcsec=5.0):
        return datalab_csv(f"""
        SELECT source_id, ra, dec, ra_error, dec_error, phot_g_mean_mag, bp_rp, parallax, pmra, pmdec, ruwe
        FROM gaia_dr3.gaia_source WHERE {box_where(ra, dec, arcsec)}
        """)

    def q_ls(ra, dec, arcsec=4.0):
        return datalab_csv(f"""
        SELECT ls_id, ra, dec, type, flux_g, flux_r, flux_i, flux_z,
               fiberflux_g, fiberflux_r, fiberflux_i, fiberflux_z,
               fibertotflux_g, fibertotflux_r, fibertotflux_i, fibertotflux_z,
               mag_g, mag_r, mag_i, mag_z, shape_r, sersic, ref_cat, gaia_phot_g_mean_mag
        FROM ls_dr10.tractor WHERE {box_where(ra, dec, arcsec)}
        """)

    def q_ps1(ra, dec):
        url = f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?ra={ra}&dec={dec}&radius=0.001&nDetections.gte=1"
        txt = fetch(url, timeout=35)
        return list(csv.DictReader(txt.splitlines()))

    def q_alerce(ra, dec):
        url = f"https://api.alerce.online/ztf/v1/objects/?ra={ra}&dec={dec}&radius=5.0&page_size=10"
        j = json.loads(fetch(url, timeout=25))
        details = []
        for it in j.get("items", []):
            oid = it["oid"]
            dets = json.loads(fetch(f"https://api.alerce.online/ztf/v1/objects/{oid}/detections", timeout=25))
            ndets = json.loads(fetch(f"https://api.alerce.online/ztf/v1/objects/{oid}/non_detections", timeout=25))
            details.append({"object": it, "detections": dets, "non_detections": ndets})
        return details

    def q_neowise_gator(key, ra, dec):
        # IRSA Gator cone query (much faster than IRSA TAP!)
        url = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?" + urllib.parse.urlencode({
            "catalog": "neowiser_p1bs_psd",
            "spatial": "cone",
            "objstr": f"{ra} {dec}",
            "radius": "3",
            "radunits": "arcsec",
            "outfmt": "1",
            "selcols": "mjd,ra,dec,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked,cc_flags"
        })
        txt = fetch(url, timeout=60)
        p = OUT / f"{key}_neowise_gator.tbl"
        p.write_text(txt)
        data_lines = [l for l in txt.splitlines() if l.strip() and not l.startswith(("\\", "|"))]
        return len(data_lines)

    def q_cds_catalogs():
        out = {}
        for name, base in [
            ("guo2025", "https://cdsarc.cds.unistra.fr/ftp/J/ApJS/278/28/"),
            ("guo2024", "https://cdsarc.cds.unistra.fr/ftp/J/ApJS/270/26/"),
            ("zeltyn2024", "https://cdsarc.cds.unistra.fr/ftp/J/ApJ/966/85/"),
            ("wang2024", "https://cdsarc.cds.unistra.fr/ftp/J/ApJS/272/13/"),
        ]:
            try:
                idx = fetch(base, timeout=30)
                files = re.findall(r'href="([^"]+)"', idx)
                files = [f for f in files if not f.startswith(("?", "/", "http")) and f not in ("../",)]
                out[name] = {"files": files, "saved": []}
                for fn in files:
                    if fn.endswith((".dat", ".dat.gz", ".txt", ".csv", ".tsv")) or fn == "ReadMe":
                        d = fetch(base + fn, timeout=35, binary=True)
                        if fn.endswith(".gz"):
                            d = gzip.decompress(d)
                            fn_out = fn[:-3]
                        else:
                            fn_out = fn
                        (OUT / "catalogs" / f"{name}_{fn_out}").write_bytes(d)
                        out[name]["saved"].append(f"{name}_{fn_out} ({len(d)} B)")
            except Exception as e:
                out[name] = f"ERR: {e}"
        # DESI DR1 agngal/v1.0/ directory listing
        try:
            out["agngal_v1"] = fetch("https://data.desi.lbl.gov/public/dr1/vac/dr1/agngal/v1.0/", timeout=25)
        except Exception as e:
            out["agngal_v1"] = f"ERR: {e}"
        # Check CDS FTP for any newer Guo+26 / DESI DR1 CL-AGN catalog via ADS/CDS ReadMe or VizieR mirror
        try:
            # Query Data Lab for desi_dr1 agn tables
            out["dl_desi_tables"] = datalab_csv("SELECT table_name FROM tap_schema.tables WHERE table_name LIKE 'desi_dr1.%'")
        except Exception as e:
            out["dl_desi_tables"] = f"ERR: {e}"
        return out

    def q_ztf_one(label, ra, dec):
        url = f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+{ra}+{dec}+{1.5/3600.0}&FORMAT=CSV"
        txt = fetch(url, timeout=75)
        p = OUT / f"{label}_ztf_dr.csv"
        p.write_text(txt)
        return max(0, len(txt.splitlines()) - 1)

    tasks = {}
    with ThreadPoolExecutor(max_workers=8) as ex:
        tasks["desi_zpix"] = ex.submit(q_desi)
        tasks["sdss_spec"] = ex.submit(q_sdss_spec)
        tasks["cds_cats"] = ex.submit(q_cds_catalogs)
        for t in TARGETS:
            k, ra, dec = t["key"], t["ra"], t["dec"]
            tasks[f"{k}_sdss_photo"] = ex.submit(q_sdss_photo_skyserver, ra, dec)
            tasks[f"{k}_gaia"] = ex.submit(q_gaia, ra, dec, 5.0)
            tasks[f"{k}_ls"] = ex.submit(q_ls, ra, dec, 4.0)
            tasks[f"{k}_ps1"] = ex.submit(q_ps1, ra, dec)
            tasks[f"{k}_alerce"] = ex.submit(q_alerce, ra, dec)
            tasks[f"{k}_neowise"] = ex.submit(q_neowise_gator, k, ra, dec)
        for idx, r in enumerate(rejected[:6]):
            tasks[f"rej{idx}_gaia"] = ex.submit(q_gaia, r["ra"], r["dec"], 5.0)
            tasks[f"rej{idx}_ls"] = ex.submit(q_ls, r["ra"], r["dec"], 4.0)
        j13 = TARGETS[1]
        tasks["j13_ctrl_stars_meta"] = ex.submit(datalab_csv, f"""
            SELECT TOP 15 source_id, ra, dec, phot_g_mean_mag, bp_rp, ruwe
            FROM gaia_dr3.gaia_source
            WHERE {box_where(j13['ra'], j13['dec'], 180.0)}
              AND phot_g_mean_mag BETWEEN 16.5 AND 19.2
              AND parallax_over_error > 3 AND ruwe < 1.2
            ORDER BY phot_g_mean_mag ASC
        """)
        for name, fut in tasks.items():
            try:
                val = fut.result()
                res[name] = val
                info = len(val) if isinstance(val, (list, dict)) else val
                print(f"  OK  {name}: {str(info)[:120]}")
            except Exception as e:
                res[name] = f"ERR: {e}"
                res["errors"].append(f"{name}: {e}")
                print(f"  ERR {name}: {e}")

    # Fetch ZTF DR full CSV in parallel for J130926 + 3 nearby control stars + J115907
    ztf_jobs = [("J130926", TARGETS[1]["ra"], TARGETS[1]["dec"]), ("J115907", TARGETS[0]["ra"], TARGETS[0]["dec"])]
    ctrl_meta = res.get("j13_ctrl_stars_meta", [])
    if isinstance(ctrl_meta, list):
        used = []
        for st in ctrl_meta:
            if "ra" not in st:
                continue
            sra, sdec = float(st["ra"]), float(st["dec"])
            sep = math.hypot((sra - TARGETS[1]["ra"]) * math.cos(math.radians(TARGETS[1]["dec"])), sdec - TARGETS[1]["dec"]) * 3600.0
            if sep > 15.0 and len(used) < 3:
                lbl = f"J130926_ctrl{len(used)}"
                ztf_jobs.append((lbl, sra, sdec))
                st["label"] = lbl
                st["sep_arcsec"] = round(sep, 2)
                used.append(st)
        res["j13_ctrl_stars_used"] = used

    print(f"\nFetching {len(ztf_jobs)} ZTF DR full CSVs in parallel...")
    with ThreadPoolExecutor(max_workers=5) as ex:
        futs = {lbl: ex.submit(q_ztf_one, lbl, ra, dec) for lbl, ra, dec in ztf_jobs}
        for lbl, fut in futs.items():
            try:
                n = fut.result()
                res[f"ztf_dr_{lbl}"] = n
                print(f"  OK  ZTF DR {lbl}: {n} rows")
            except Exception as e:
                res[f"ztf_dr_{lbl}"] = f"ERR: {e}"
                print(f"  ERR ZTF DR {lbl}: {e}")

    (OUT / "audit_fetched_clean.json").write_text(json.dumps(res, indent=2))
    print(f"\nDONE -> {OUT / 'audit_fetched_clean.json'}")

if __name__ == "__main__":
    main()
