#!/usr/bin/env python3
"""
Section 1 Referee Audit (Items 1, 2, 3, 4):
1. Synthetic photometry (exact SVO SDSS/ZTF/DECam g,r,i,z filters) vs contemporaneous SDSS, PS1, Legacy DR10, ZTF
2. SDSS fiber diameter verification (3.0" SDSS-I/II vs 2.0" BOSS/eBOSS) + exact fiber overlays on Legacy DR10 FITS
3. Direct circular aperture photometry on Legacy DR10 FITS at 1.5", 2.0", 3.0" diameter -> non-grey aperture bias & [O III] error bound
4. Nuclear fiber-centering astrometric table (3 targets vs 4 rejected off-nuclear DESI fiber artifacts) against Gaia DR3 & Legacy DR10
"""
import json, csv, math
import numpy as np
from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

OUT = Path("data/xcube/paper10_referee_audit")
C_A = 2.99792458e18

TARGETS = [
    {"key": "J115907", "sdss_name": "SDSS J115907.82+494657.8", "xname": "5XMM J115907.9+494658",
     "ra": 179.78258, "dec": 49.782743, "z": 0.2096577, "specObjID": 1091071817491179520,
     "desi_tid": 39633244152399556, "sdss_mjd": 52442, "desi_mjd": 59656.3,
     "npz": "data/xcube/dh14_desi_sdss/top_forensics/5XMM_J115907.9p494658_spectra.npz"},
    {"key": "J130926", "sdss_name": "SDSS J130926.27+534130.6", "xname": "5XMM J130926.2+534131",
     "ra": 197.35950, "dec": 53.691834, "z": 0.1823297, "specObjID": 9252677446419109888,
     "desi_tid": 39633304386798630, "sdss_mjd": 57519, "desi_mjd": 59599.5,
     "npz": "data/xcube/dh14_desi_sdss/top_forensics/5XMM_J130926.2p534131_spectra.npz"},
    {"key": "J133628", "sdss_name": "SDSS J133628.61+063933.7", "xname": "1eRASS J133628.5+063933",
     "ra": 204.11924, "dec":  6.6593615, "z": 0.2813944, "specObjID": 2027788133147371520,
     "desi_tid": 39627950953337335, "sdss_mjd": 54156, "desi_mjd": 59722.2,
     "npz": "data/xcube/dh14_desi_sdss/top_forensics/1eRASS_J133628.5p063933_spectra.npz"},
]

def angsep_arcsec(ra1, dec1, ra2, dec2):
    ddec = (dec2 - dec1) * 3600.0
    dra = (ra2 - ra1) * math.cos(math.radians(0.5 * (dec1 + dec2))) * 3600.0
    return math.hypot(dra, ddec), dra, ddec

def load_svo_filter(name):
    ws, ts = [], []
    for ln in (OUT / "templates" / f"filter_{name}.dat").read_text().splitlines():
        ln = ln.strip()
        if not ln or ln.startswith("#"):
            continue
        p = ln.split()
        ws.append(float(p[0])); ts.append(float(p[1]))
    return np.array(ws), np.array(ts)

def synth_mag_svo(wave_obs, flux_1e17, filt_name):
    fw, ft = load_svo_filter(filt_name)
    m = np.isfinite(flux_1e17) & (wave_obs >= fw[0]) & (wave_obs <= fw[-1])
    if np.sum(m) < 20:
        return None
    w = wave_obs[m]
    f = flux_1e17[m] * 1e-17
    t = np.interp(w, fw, ft, left=0.0, right=0.0)
    cov = np.trapezoid(t, w) / np.trapezoid(ft, fw)
    if cov < 0.85:
        return None
    f_nu = np.trapezoid(f * t * w, w) / (C_A * np.trapezoid(t / w, w))
    if f_nu <= 0:
        return None
    return round(-2.5 * math.log10(f_nu) - 48.60, 3)

def measure_fits_apertures(fits_path, ra_nuc, dec_nuc):
    """
    Measure exact circular aperture flux on Legacy Survey DR10 FITS cube (bands g, r, z; units: nanomaggies/pixel).
    Diameters: 1.5" (DESI), 2.0" (BOSS/eBOSS), 3.0" (SDSS-I/II), 6.0" (host total reference).
    Uses sub-pixel 5x5 oversampling for exact circular boundary integration!
    """
    hdul = fits.open(fits_path)
    data = hdul[0].data  # shape (3, ny, nx) -> g, r, z
    hdr = hdul[0].header
    wcs = WCS(hdr, naxis=2)
    xc, yc = wcs.world_to_pixel_values(ra_nuc, dec_nuc)
    xc, yc = float(xc), float(yc)
    pixscale = abs(hdr.get("CD2_2", hdr.get("CDELT2", 0.262 / 3600.0))) * 3600.0
    if pixscale < 0.05 or pixscale > 2.0:
        pixscale = 0.262

    ny, nx = data.shape[1], data.shape[2]
    bands = ["g", "r", "z"]
    diams = [1.5, 2.0, 3.0, 6.0]

    # Build 5x5 subpixel grid around center (within +/- 35 pix)
    x0 = max(0, int(xc) - 35); x1 = min(nx, int(xc) + 36)
    y0 = max(0, int(yc) - 35); y1 = min(ny, int(yc) + 36)
    sub = 5
    xs = np.linspace(x0 - 0.5 + 0.5 / sub, x1 - 0.5 - 0.5 / sub, (x1 - x0) * sub)
    ys = np.linspace(y0 - 0.5 + 0.5 / sub, y1 - 0.5 - 0.5 / sub, (y1 - y0) * sub)
    XX, YY = np.meshgrid(xs, ys)
    RR_arcsec = np.hypot(XX - xc, YY - yc) * pixscale

    # Background annulus (8" to 13")
    yy_p, xx_p = np.mgrid[0:ny, 0:nx]
    rr_p = np.hypot(xx_p - xc, yy_p - yc) * pixscale
    bg_mask = (rr_p >= 8.0) & (rr_p <= 13.0)

    out = {"xc": round(xc, 2), "yc": round(yc, 2), "pixscale": round(pixscale, 4), "bands": {}}
    for bi, b in enumerate(bands):
        img = data[bi].astype(float)
        bg = float(np.median(img[bg_mask]))
        img_sub = img - bg
        # Upsample box by repeating pixels 5x5 and dividing by sub^2
        patch = np.repeat(np.repeat(img_sub[y0:y1, x0:x1], sub, axis=0), sub, axis=1) / (sub * sub)
        bdict = {"bg_nmgy_pix": round(bg, 6)}
        for d in diams:
            rad = d / 2.0
            flx = float(np.sum(patch[RR_arcsec <= rad]))
            mag = round(22.5 - 2.5 * math.log10(flx), 3) if flx > 0 else None
            bdict[f"flux_{d:.1f}arcsec_nmgy"] = round(flx, 4)
            bdict[f"mag_{d:.1f}arcsec"] = mag
        bdict["ratio_1p5_over_2p0"] = round(bdict["flux_1.5arcsec_nmgy"] / max(1e-6, bdict["flux_2.0arcsec_nmgy"]), 4)
        bdict["ratio_1p5_over_3p0"] = round(bdict["flux_1.5arcsec_nmgy"] / max(1e-6, bdict["flux_3.0arcsec_nmgy"]), 4)
        bdict["ratio_3p0_over_1p5"] = round(bdict["flux_3.0arcsec_nmgy"] / max(1e-6, bdict["flux_1.5arcsec_nmgy"]), 4)
        bdict["ratio_2p0_over_1p5"] = round(bdict["flux_2.0arcsec_nmgy"] / max(1e-6, bdict["flux_1.5arcsec_nmgy"]), 4)
        out["bands"][b] = bdict

    # Chromatic / non-grey aperture bias: color difference (g-r) between 1.5" and 2.0"/3.0"
    gr_1p5 = out["bands"]["g"]["mag_1.5arcsec"] - out["bands"]["r"]["mag_1.5arcsec"]
    gr_2p0 = out["bands"]["g"]["mag_2.0arcsec"] - out["bands"]["r"]["mag_2.0arcsec"]
    gr_3p0 = out["bands"]["g"]["mag_3.0arcsec"] - out["bands"]["r"]["mag_3.0arcsec"]
    out["color_gr"] = {
        "1.5arcsec": round(gr_1p5, 3),
        "2.0arcsec": round(gr_2p0, 3),
        "3.0arcsec": round(gr_3p0, 3),
        "delta_gr_1p5_minus_2p0": round(gr_1p5 - gr_2p0, 3),
        "delta_gr_1p5_minus_3p0": round(gr_1p5 - gr_3p0, 3),
    }
    return out, data, wcs

def ztf_near_mjd(key, target_mjd, window=60.0):
    """Get contemporaneous ZTF DR g, r median mags within +/- window days of DESI MJD."""
    p = OUT / f"{key}_ztf_dr.csv"
    if not p.exists():
        # Fall back to paper10 cached json
        p2 = Path(f"data/xcube/paper10_dh14_desi_clagn/")
        matches = list(p2.glob(f"*{key[1:]}*ztf.json"))
        if not matches:
            return {}
        z = json.loads(matches[0].read_text())
        out = {}
        for b in ["zg", "zr"]:
            pts = [row[1] for row in z.get(b, []) if abs(row[0] - target_mjd) <= window]
            if not pts:
                pts = [row[1] for row in z.get(b, []) if abs(row[0] - target_mjd) <= 180.0]
            if pts:
                out[b] = {"n": len(pts), "med": round(float(np.median(pts)), 3), "std": round(float(np.std(pts)), 3)}
        return out
    rows = list(csv.DictReader(p.read_text().splitlines()))
    out = {}
    for b in ["zg", "zr", "zi"]:
        pts = [float(r["mag"]) for r in rows if r.get("filtercode") == b and int(r.get("catflags", 1)) == 0
               and abs(float(r["mjd"]) - target_mjd) <= window]
        if not pts:
            pts = [float(r["mag"]) for r in rows if r.get("filtercode") == b and int(r.get("catflags", 1)) == 0
                   and abs(float(r["mjd"]) - target_mjd) <= 180.0]
        if pts:
            out[b] = {"n": len(pts), "med": round(float(np.median(pts)), 3), "std": round(float(np.std(pts)), 3)}
    return out

def main():
    fetched = json.loads((OUT / "audit_fetched_clean.json").read_text())
    extras = json.loads((OUT / "audit_extras.json").read_text()) if (OUT / "audit_extras.json").exists() else {}

    sdss_spec_map = {}
    if isinstance(extras.get("sdss_specobj"), list):
        for r in extras["sdss_specobj"]:
            sdss_spec_map[str(r["specObjID"])] = r
    desi_zpix_map = {}
    if isinstance(extras.get("desi_dr1.zpix"), list):
        for r in extras["desi_dr1.zpix"]:
            desi_zpix_map[str(r["targetid"])] = r

    results = {"targets": {}, "astrometry_control_table": []}

    fig, axes = plt.subplots(2, 3, figsize=(15.5, 9.6), gridspec_kw={"height_ratios": [1.15, 1.0]})
    plt.subplots_adjust(left=0.055, right=0.985, top=0.875, bottom=0.07, hspace=0.28, wspace=0.22)

    for idx, t in enumerate(TARGETS):
        k = t["key"]
        d = np.load(t["npz"])
        sw, sf = d["sdss_w"], d["sdss_f"]
        dw, df = d["desi_w"], d["desi_f"]

        # 1. Exact SVO synthetic photometry
        synth_sdss = {b: synth_mag_svo(sw, sf, f"sdss_{b}") for b in ["g", "r", "i"]}
        synth_desi_sdss = {b: synth_mag_svo(dw, df, f"sdss_{b}") for b in ["g", "r", "i"]}
        synth_desi_ztf = {b: synth_mag_svo(dw, df, f"ztf_{b}") for b in ["g", "r", "i"]}
        synth_desi_decam = {b: synth_mag_svo(dw, df, f"decam_{b}") for b in ["g", "r", "z"]}

        # 2. SDSS SpecObj instrument/fiber diameter + PhotoObj mags
        sp = sdss_spec_map.get(str(t["specObjID"]), {})
        inst = sp.get("instrument", "BOSS" if t["sdss_mjd"] >= 55000 else "SDSS")
        sdss_diam = 2.0 if str(inst).upper() in ("BOSS", "EBOSS") else 3.0
        plug_ra = float(sp["plug_ra"]) if "plug_ra" in sp else t["ra"]
        plug_dec = float(sp["plug_dec"]) if "plug_dec" in sp else t["dec"]

        # Nearest SDSS PhotoObj
        ph_list = fetched.get(f"{k}_sdss_photo", [])
        ph = min(ph_list, key=lambda r: angsep_arcsec(float(r["ra"]), float(r["dec"]), t["ra"], t["dec"])[0]) if isinstance(ph_list, list) and ph_list else {}

        # Nearest Gaia DR3 nuclear centroid
        g_list = fetched.get(f"{k}_gaia", [])
        gaia = min(g_list, key=lambda r: angsep_arcsec(float(r["ra"]), float(r["dec"]), t["ra"], t["dec"])[0]) if isinstance(g_list, list) and g_list else {}
        gaia_ra = float(gaia["ra"]) if "ra" in gaia else t["ra"]
        gaia_dec = float(gaia["dec"]) if "dec" in gaia else t["dec"]

        # Nearest Legacy DR10 Tractor
        ls_list = fetched.get(f"{k}_ls", [])
        ls = min(ls_list, key=lambda r: angsep_arcsec(float(r["ra"]), float(r["dec"]), gaia_ra, gaia_dec)[0]) if isinstance(ls_list, list) and ls_list else {}
        ls_ra = float(ls["ra"]) if "ra" in ls else gaia_ra
        ls_dec = float(ls["dec"]) if "dec" in ls else gaia_dec

        # DESI fiber position from zpix
        dz = desi_zpix_map.get(str(t["desi_tid"]), {})
        desi_ra = float(dz.get("mean_fiber_ra") or dz.get("ra") or t["ra"])
        desi_dec = float(dz.get("mean_fiber_dec") or dz.get("dec") or t["dec"])

        # Nearest PS1 DR2
        ps_list = fetched.get(f"{k}_ps1", [])
        ps1 = min(ps_list, key=lambda r: angsep_arcsec(float(r["raMean"]), float(r["decMean"]), gaia_ra, gaia_dec)[0]) if isinstance(ps_list, list) and ps_list and "raMean" in ps_list[0] else {}

        # 3. Direct Legacy DR10 FITS circular aperture photometry (1.5", 2.0", 3.0", 6.0")
        ap_res, cube, wcs = measure_fits_apertures(OUT / "cutouts" / f"{k}_ls_dr10_grz.fits", gaia_ra, gaia_dec)

        # 4. Contemporaneous ZTF around DESI MJD
        ztf_c = ztf_near_mjd(k, t["desi_mjd"], window=60.0)

        # Astrometric offsets relative to Gaia DR3 nucleus
        sep_sdss_gaia, dra_s, ddec_s = angsep_arcsec(gaia_ra, gaia_dec, plug_ra, plug_dec)
        sep_desi_gaia, dra_d, ddec_d = angsep_arcsec(gaia_ra, gaia_dec, desi_ra, desi_dec)
        sep_ls_gaia, _, _ = angsep_arcsec(gaia_ra, gaia_dec, ls_ra, ls_dec)
        sep_desi_sdss, _, _ = angsep_arcsec(plug_ra, plug_dec, desi_ra, desi_dec)

        # Fiber-matched SDSS imaging mag (fiberMag for 3", fiber2Mag for 2")
        sdss_fib_key = "fiber2Mag" if sdss_diam == 2.0 else "fiberMag"
        sdss_img_fib = {b: round(float(ph[f"{sdss_fib_key}_{b}"]), 3) for b in ["g", "r", "i"] if f"{sdss_fib_key}_{b}" in ph}
        sdss_img_cmod = {b: round(float(ph[f"cModelMag_{b}"]), 3) for b in ["g", "r", "i"] if f"cModelMag_{b}" in ph}

        # LS DR10 Tractor 1.5" fiberflux -> mag
        ls_fib_mag = {}
        for b in ["g", "r", "z"]:
            v = float(ls.get(f"fiberflux_{b}", 0) or 0)
            if v > 0:
                ls_fib_mag[b] = round(22.5 - 2.5 * math.log10(v), 3)

        ps1_mag = {}
        for b in ["g", "r", "i"]:
            for col in [f"{b}MeanPSFMag", f"{b}MeanKronMag"]:
                v = float(ps1.get(col, -999) or -999)
                if v > 0:
                    ps1_mag[col] = round(v, 3)

        rec = {
            "sdss_name": t["sdss_name"],
            "sdss_instrument": inst,
            "sdss_survey": sp.get("survey", ""),
            "sdss_fiber_diam_arcsec": sdss_diam,
            "desi_fiber_diam_arcsec": 1.5,
            "synth_sdss_gri": synth_sdss,
            "sdss_img_fiber_gri": sdss_img_fib,
            "sdss_img_cmodel_gri": sdss_img_cmod,
            "synth_sdss_minus_img_fiber": {b: round(synth_sdss[b] - sdss_img_fib[b], 3) for b in ["g", "r", "i"] if synth_sdss.get(b) and b in sdss_img_fib},
            "synth_desi_sdss_gri": synth_desi_sdss,
            "synth_desi_ztf_gri": synth_desi_ztf,
            "synth_desi_decam_grz": synth_desi_decam,
            "ls_tractor_fiber_grz": ls_fib_mag,
            "ls_tractor_morph": {"type": ls.get("type"), "shape_r": ls.get("shape_r"), "sersic": ls.get("sersic")},
            "ps1_mags": ps1_mag,
            "ztf_contemp_desi": ztf_c,
            "fits_apertures": ap_res,
            "astrometry_vs_gaia": {
                "gaia_ra": gaia_ra, "gaia_dec": gaia_dec,
                "sdss_plug_sep_arcsec": round(sep_sdss_gaia, 3),
                "desi_fiber_sep_arcsec": round(sep_desi_gaia, 3),
                "ls_tractor_sep_arcsec": round(sep_ls_gaia, 3),
                "desi_minus_sdss_arcsec": round(sep_desi_sdss, 3),
            },
        }
        results["targets"][k] = rec
        results["astrometry_control_table"].append({
            "role": "VERIFIED CL-AGN",
            "name": t["sdss_name"],
            "sdss_diam": sdss_diam,
            "sdss_to_gaia_arcsec": round(sep_sdss_gaia, 3),
            "desi_to_gaia_arcsec": round(sep_desi_gaia, 3),
            "desi_to_sdss_arcsec": round(sep_desi_sdss, 3),
            "ls_to_gaia_arcsec": round(sep_ls_gaia, 3),
        })

        print(f"\n=== {k} ({t['sdss_name']}) | SDSS={inst} ({sdss_diam}\") -> DESI (1.5\") ===")
        print(f"  Astrometry vs Gaia DR3: SDSS={sep_sdss_gaia:.3f}\", DESI={sep_desi_gaia:.3f}\", LS={sep_ls_gaia:.3f}\", DESI-SDSS={sep_desi_sdss:.3f}\"")
        print(f"  SDSS synth g/r/i: {synth_sdss}  vs  SDSS {sdss_fib_key}: {sdss_img_fib}  (diff={rec['synth_sdss_minus_img_fiber']})")
        print(f"  DESI synth (ZTF g/r/i): {synth_desi_ztf}  vs  Contemp ZTF: {ztf_c}")
        print(f"  DESI synth (DECam g/r/z): {synth_desi_decam}  vs  LS DR10 1.5\" FITS ap: g={ap_res['bands']['g']['mag_1.5arcsec']}, r={ap_res['bands']['r']['mag_1.5arcsec']}, z={ap_res['bands']['z']['mag_1.5arcsec']}")
        print(f"  Legacy DR10 FITS aperture ratios (1.5\"/{sdss_diam:.1f}\"): "
              + ", ".join(f"{b}={ap_res['bands'][b]['ratio_1p5_over_2p0' if sdss_diam==2.0 else 'ratio_1p5_over_3p0']:.3f}" for b in ["g", "r", "z"]))
        print(f"  Legacy DR10 color (g-r) 1.5\" vs {sdss_diam:.1f}\": {ap_res['color_gr']}")

        # --- Plot Row 0: Legacy DR10 RGB cutout with exact SDSS & DESI fiber circles ---
        ax_img = axes[0, idx]
        # Lupton-like RGB from z, r, g
        def stretch(im):
            lo = np.percentile(im, 5)
            hi = np.percentile(im, 99.6)
            return np.clip(np.arcsinh((im - lo) / max(1e-4, (hi - lo) * 0.08)) / np.arcsinh(1.0 / 0.08), 0, 1)
        rgb = np.dstack([stretch(cube[2]), stretch(cube[1]), stretch(cube[0])])
        # Zoom to central 46x46 pix (~12" x 12")
        ny, nx = cube.shape[1], cube.shape[2]
        cx, cy = ap_res["xc"], ap_res["yc"]
        half = 23
        x0, x1 = int(round(cx)) - half, int(round(cx)) + half + 1
        y0, y1 = int(round(cy)) - half, int(round(cy)) + half + 1
        ax_img.imshow(rgb[y0:y1, x0:x1], origin="lower")

        # Exact pixel coords of Gaia, SDSS plug, DESI fiber
        px_g, py_g = wcs.world_to_pixel_values(gaia_ra, gaia_dec)
        px_s, py_s = wcs.world_to_pixel_values(plug_ra, plug_dec)
        px_d, py_d = wcs.world_to_pixel_values(desi_ra, desi_dec)
        ps = ap_res["pixscale"]

        ax_img.add_patch(Circle((px_s - x0, py_s - y0), (sdss_diam / 2.0) / ps, fill=False, ec="#00d4ff", lw=2.0, ls="--",
                                label=f"SDSS {inst} ({sdss_diam:.1f}\")"))
        ax_img.add_patch(Circle((px_d - x0, py_d - y0), (1.5 / 2.0) / ps, fill=False, ec="#ff4444", lw=2.0,
                                label="DESI (1.5\")"))
        ax_img.plot(px_g - x0, py_g - y0, "+", color="#ffe119", ms=10, mew=1.8, label="Gaia DR3 nucleus")
        # 2" scale bar
        ax_img.plot([3, 3 + 2.0 / ps], [3, 3], color="white", lw=2.5)
        ax_img.text(3 + 1.0 / ps, 4.3, "2\"", color="white", fontsize=8.5, ha="center", fontweight="bold")
        ax_img.set_xticks([]); ax_img.set_yticks([])
        ax_img.set_title(f"{t['sdss_name']}\nΔ(DESI–Gaia)={sep_desi_gaia:.3f}\", Δ(SDSS–Gaia)={sep_sdss_gaia:.3f}\"", fontsize=9.5, fontweight="bold")
        ax_img.legend(fontsize=7.3, loc="upper right", framealpha=0.85)

        # --- Plot Row 1: Synthetic photometry vs imaging photometry (g, r, i) ---
        ax_p = axes[1, idx]
        x_b = np.array([0, 1, 2])
        b_lbls = ["g", "r", "i"]
        # SDSS imaging fiber mag
        y_sf = [sdss_img_fib.get(b, np.nan) for b in b_lbls]
        y_ss = [synth_sdss.get(b, np.nan) for b in b_lbls]
        y_ds = [synth_desi_sdss.get(b, np.nan) for b in b_lbls]
        y_ls15 = [ap_res["bands"]["g"]["mag_1.5arcsec"], ap_res["bands"]["r"]["mag_1.5arcsec"], np.nan]
        y_ls_sdss = [ap_res["bands"]["g"][f"mag_{sdss_diam:.1f}arcsec"], ap_res["bands"]["r"][f"mag_{sdss_diam:.1f}arcsec"], np.nan]
        y_ztf = [ztf_c.get("zg", {}).get("med", np.nan), ztf_c.get("zr", {}).get("med", np.nan), np.nan]

        ax_p.plot(x_b - 0.12, y_sf, "s-", color="#1f77b4", ms=7, lw=1.4, label=f"SDSS img ({sdss_diam:.0f}\" fiber)")
        ax_p.plot(x_b - 0.04, y_ss, "o--", color="#084594", ms=7, lw=1.6, label="SDSS spec synth")
        ax_p.plot(x_b + 0.04, y_ds, "^-", color="#d62728", ms=7.5, lw=1.6, label="DESI spec synth")
        ax_p.plot(x_b + 0.12, y_ls15, "D:", color="#ff7f0e", ms=6.5, lw=1.3, label="LS DR10 1.5\" FITS ap")
        if any(np.isfinite(y_ztf)):
            ax_p.plot(x_b + 0.16, y_ztf, "*", color="#2ca02c", ms=10, label="ZTF DR (at DESI MJD)")
        ax_p.invert_yaxis()
        ax_p.set_xticks(x_b); ax_p.set_xticklabels(b_lbls, fontsize=10, fontweight="bold")
        ax_p.set_ylabel("AB Magnitude (brighter up)", fontsize=9)
        ax_p.set_title(f"Synthetic vs Imaging Photometry ({k})", fontsize=9.5, fontweight="bold")
        ax_p.legend(fontsize=7.2, loc="best", framealpha=0.88)
        ax_p.grid(alpha=0.25)

    # Add the rejected off-nuclear DESI fiber artifacts to the astrometry control table
    for ridx, r in enumerate(fetched.get("rejected_offnuclear", [])[:6]):
        g_list = fetched.get(f"rej{ridx}_gaia", [])
        ls_list = fetched.get(f"rej{ridx}_ls", [])
        ra0, dec0 = float(r["sdss_ra"] or r["ra"]), float(r["sdss_dec"] or r["dec"])
        gaia = min(g_list, key=lambda x: angsep_arcsec(float(x["ra"]), float(x["dec"]), ra0, dec0)[0]) if isinstance(g_list, list) and g_list else None
        ls = min(ls_list, key=lambda x: angsep_arcsec(float(x["ra"]), float(x["dec"]), ra0, dec0)[0]) if isinstance(ls_list, list) and ls_list else None
        nuc_ra = float(gaia["ra"]) if gaia else (float(ls["ra"]) if ls else ra0)
        nuc_dec = float(gaia["dec"]) if gaia else (float(ls["dec"]) if ls else dec0)
        dz = desi_zpix_map.get(str(r.get("desi_tid", "")), {})
        sp = sdss_spec_map.get(str(r.get("specObjID", "")), {})
        s_ra = float(sp.get("plug_ra", ra0))
        s_dec = float(sp.get("plug_dec", dec0))
        d_ra = float(dz.get("mean_fiber_ra", 0) or 0)
        d_dec = float(dz.get("mean_fiber_dec", 0) or 0)
        sep_s = angsep_arcsec(nuc_ra, nuc_dec, s_ra, s_dec)[0]
        sep_d = angsep_arcsec(nuc_ra, nuc_dec, d_ra, d_dec)[0] if d_ra else float(r["desi_sep"])
        results["astrometry_control_table"].append({
            "role": "REJECTED OFF-NUCLEAR",
            "name": r["xname"],
            "sdss_diam": 2.0 if str(sp.get("instrument", "")).upper() in ("BOSS", "EBOSS") else 3.0,
            "sdss_to_gaia_arcsec": round(sep_s, 3),
            "desi_to_gaia_arcsec": round(sep_d, 3),
            "desi_to_sdss_arcsec": round(float(r["desi_sep"]), 3),
            "apparent_delta_ha_sig": round(float(r["delta_ha_sig"]), 1),
        })

    fig.suptitle("Paper #10 v1.1 Audit (Section 1): Exact SDSS/DESI Fiber Footprints on Legacy DR10 & SVO Synthetic vs. Imaging Photometry",
                 fontsize=11.5, fontweight="bold", y=0.965)
    fig_p = OUT / "fig_audit1_apertures_and_synthphot.png"
    fig.savefig(fig_p, dpi=180)
    plt.close(fig)

    (OUT / "sec1_aperture_audit.json").write_text(json.dumps(results, indent=2))
    print(f"\nSaved {OUT / 'sec1_aperture_audit.json'} and {fig_p}")

if __name__ == "__main__":
    main()
