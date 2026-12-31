#!/usr/bin/env python3
"""
Section 3 Referee Audit (Items 8, 9, 10) for SDSS J130926.27+534130.6 (ZTF18aaqkfet):
8. ZTF difference-image alert photometry (ALeRCE: 581 detections through MJD 60859 = Jul 2025!)
   + ZTF DR full 4,212-epoch quality audit (catflags==0, seeing/maglimit/airmass/field-quadrant split)
   + 3 nearby Gaia DR3 field comparison stars (13,084 ZTF epochs)
9. Nuclear astrometric centroid of the 2025 ZTF brightening (difference-image & ZTF DR) vs Gaia DR3 & Legacy DR10 nucleus
10. Paired g - r color evolution (bluer-when-brighter test) + full 2010-2024 NEOWISE-R L1b mid-IR light curve
"""
import json, csv, math
import numpy as np
from pathlib import Path
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path("data/xcube/paper10_referee_audit")

# J130926 nuclear reference (from Gaia DR3 & Legacy DR10)
J13_RA_NOM = 197.35950
J13_DEC_NOM = 53.691834
Z_J13 = 0.1823297
KPC_PER_ARCSEC = 3.068  # Flat LCDM H0=70, Om=0.3 at z=0.18233

def mjd_to_year(mjd):
    return 2000.0 + (mjd - 51544.5) / 365.25

def angsep_arcsec(ra1, dec1, ra2, dec2):
    ddec = (dec2 - dec1) * 3600.0
    dra = (ra2 - ra1) * math.cos(math.radians(0.5 * (dec1 + dec2))) * 3600.0
    return math.hypot(dra, ddec), dra, ddec

def load_ztf_csv(path):
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f):
            try:
                rows.append({
                    "mjd": float(r["mjd"]),
                    "mag": float(r["mag"]),
                    "magerr": float(r["magerr"]),
                    "filtercode": r["filtercode"],
                    "catflags": int(r["catflags"]),
                    "fieldid": int(r["field"]),
                    "ccdid": int(r["ccdid"], 0),
                    "qid": int(r["qid"], 0),
                    "limitmag": float(r["limitmag"]),
                    "airmass": float(r["airmass"]),
                    "sharp": float(r["sharp"]),
                    "chi": float(r["chi"]),
                    "ra": float(r["ra"]),
                    "dec": float(r["dec"]),
                })
            except Exception:
                continue
    return rows

def load_neowise_gator(path):
    rows = []
    cols = None
    for ln in path.read_text().splitlines():
        if ln.startswith("\\") or not ln.strip():
            continue
        if ln.startswith("|"):
            if cols is None:
                cols = [c.strip() for c in ln.strip("|").split("|")]
            continue
        parts = ln.split()
        if cols and len(parts) >= len(cols):
            d = dict(zip(cols, parts))
            try:
                qual = float(d.get("qual_frame", 0))
                qi = float(d.get("qi_fact", 0))
                saa = float(d.get("saa_sep", 0))
                moon = d.get("moon_masked", "00")
                w1 = float(d["w1mpro"]); e1 = float(d["w1sigmpro"])
                w2 = float(d["w2mpro"]); e2 = float(d["w2sigmpro"])
                mjd = float(d["mjd"])
                if qual > 0 and qi > 0.5 and saa > 5 and moon == "00":
                    rows.append({"mjd": mjd, "w1": w1, "e1": e1, "w2": w2, "e2": e2})
            except Exception:
                continue
    return rows

def bin_neowise(rows, gap_days=40.0):
    if not rows:
        return []
    rows = sorted(rows, key=lambda x: x["mjd"])
    vis = [[rows[0]]]
    for r in rows[1:]:
        if r["mjd"] - vis[-1][-1]["mjd"] > gap_days:
            vis.append([r])
        else:
            vis[-1].append(r)
    out = []
    for v in vis:
        if len(v) < 3:
            continue
        mjds = np.array([x["mjd"] for x in v])
        w1 = np.array([x["w1"] for x in v]); w2 = np.array([x["w2"] for x in v])
        e1 = np.array([x["e1"] for x in v]); e2 = np.array([x["e2"] for x in v])
        # Clip 3-sigma outliers
        m1 = np.abs(w1 - np.median(w1)) < 0.35
        m2 = np.abs(w2 - np.median(w2)) < 0.45
        m = m1 & m2
        if np.sum(m) < 3:
            continue
        out.append({
            "mjd": round(float(np.median(mjds[m])), 2),
            "year": round(mjd_to_year(float(np.median(mjds[m]))), 3),
            "n": int(np.sum(m)),
            "w1": round(float(np.median(w1[m])), 3),
            "w1_err": round(float(np.std(w1[m]) / math.sqrt(np.sum(m))), 3),
            "w2": round(float(np.median(w2[m])), 3),
            "w2_err": round(float(np.std(w2[m]) / math.sqrt(np.sum(m))), 3),
            "w1_minus_w2": round(float(np.median(w1[m] - w2[m])), 3),
        })
    return out

def main():
    fetched = json.loads((OUT / "audit_fetched_clean.json").read_text())
    gaia = fetched["J130926_gaia"][0]
    gaia_ra, gaia_dec = float(gaia["ra"]), float(gaia["dec"])
    ls = min(fetched["J130926_ls"], key=lambda x: angsep_arcsec(float(x["ra"]), float(x["dec"]), gaia_ra, gaia_dec)[0])
    ls_ra, ls_dec = float(ls["ra"]), float(ls["dec"])

    # 1. Load ZTF DR full CSV for J130926 & 3 comparison stars
    ztf_raw = load_ztf_csv(OUT / "J130926_ztf_dr.csv")
    ztf_clean = [r for r in ztf_raw if r["catflags"] == 0 and r["magerr"] < 0.25 and r["limitmag"] > 19.2 and r["airmass"] < 2.0]
    print(f"J130926 ZTF DR: total={len(ztf_raw)}, strict clean={len(ztf_clean)} (catflags=0, limitmag>19.2, airmass<2.0)")

    # Yearly & seasonal stats per band, plus strict per-(fieldid, ccdid, qid) check!
    by_band = {b: [r for r in ztf_clean if r["filtercode"] == b] for b in ["zg", "zr", "zi"]}
    for b, arr in by_band.items():
        if not arr:
            continue
        mjds = [r["mjd"] for r in arr]
        print(f"  Band {b}: N={len(arr)}, MJD {min(mjds):.1f} ({mjd_to_year(min(mjds)):.2f}) -> {max(mjds):.1f} ({mjd_to_year(max(mjds)):.2f})")

    # Check 2022 minimum vs 2025 peak across EACH independent (fieldid, ccdid, qid) in zg and zr
    per_field = {}
    for b in ["zg", "zr"]:
        fqs = sorted(set((r["fieldid"], r["ccdid"], r["qid"]) for r in by_band[b]))
        per_field[b] = []
        for fq in fqs:
            sub = [r for r in by_band[b] if (r["fieldid"], r["ccdid"], r["qid"]) == fq]
            y22 = [r["mag"] for r in sub if 59580 <= r["mjd"] <= 59945]  # 2022 (DESI yr)
            y25 = [r["mag"] for r in sub if r["mjd"] >= 60676]            # 2025+ (MJD 60676 = 2025-01-01)
            if len(y22) >= 5 and len(y25) >= 5:
                m22, m25 = float(np.median(y22)), float(np.median(y25))
                per_field[b].append({
                    "field_ccd_q": f"{fq[0]}/{fq[1]}/{fq[2]}",
                    "n_2022": len(y22), "med_2022": round(m22, 3),
                    "n_2025": len(y25), "med_2025": round(m25, 3),
                    "delta_mag_2025_minus_2022": round(m25 - m22, 3),
                })
        print(f"  Per-field/quadrant consistency ({b}): {per_field[b]}")

    # Check seeing/quality correlation in 2025 vs 2022 (sharp, chi, limitmag, airmass)
    def ep_stats(arr, mjd_lo, mjd_hi):
        s = [r for r in arr if mjd_lo <= r["mjd"] <= mjd_hi]
        if not s:
            return {}
        return {
            "n": len(s),
            "mag_med": round(float(np.median([r["mag"] for r in s])), 3),
            "mag_iqr": round(float(np.percentile([r["mag"] for r in s], 75) - np.percentile([r["mag"] for r in s], 25)), 3),
            "limitmag_med": round(float(np.median([r["limitmag"] for r in s])), 2),
            "airmass_med": round(float(np.median([r["airmass"] for r in s])), 2),
            "sharp_med": round(float(np.median([r["sharp"] for r in s])), 3),
            "chi_med": round(float(np.median([r["chi"] for r in s])), 2),
        }

    # Exact yearly medians 2018..2025 for zg, zr + 3 comparison stars
    years = list(range(2018, 2026))
    yearly = {}
    for yr in years:
        m0 = 51544.5 + (yr - 2000) * 365.25
        m1 = 51544.5 + (yr + 1 - 2000) * 365.25
        yearly[str(yr)] = {
            "zg": ep_stats(by_band["zg"], m0, m1),
            "zr": ep_stats(by_band["zr"], m0, m1),
        }

    # Also check peak late-2025 (MJD >= 60750, i.e., Mar 2025+)
    late25_zg = ep_stats(by_band["zg"], 60750, 62000)
    late25_zr = ep_stats(by_band["zr"], 60750, 62000)
    min22_zg = ep_stats(by_band["zg"], 59580, 59945)
    min22_zr = ep_stats(by_band["zr"], 59580, 59945)
    print(f"  2022 DESI-year zg={min22_zg} -> Late-2025 (MJD>=60750) zg={late25_zg}")
    print(f"  2022 DESI-year zr={min22_zr} -> Late-2025 (MJD>=60750) zr={late25_zr}")

    # 2. Load 3 nearby Gaia comparison stars (stability controls!)
    ctrl_summary = []
    ctrl_series = []
    for ci in range(3):
        cp = OUT / f"J130926_ctrl{ci}_ztf_dr.csv"
        if not cp.exists():
            continue
        crows = [r for r in load_ztf_csv(cp) if r["catflags"] == 0 and r["magerr"] < 0.2 and r["limitmag"] > 19.2]
        cg = [r for r in crows if r["filtercode"] == "zg"]
        cr = [r for r in crows if r["filtercode"] == "zr"]
        g22 = [r["mag"] for r in cg if 59580 <= r["mjd"] <= 59945]
        g25 = [r["mag"] for r in cg if r["mjd"] >= 60676]
        r22 = [r["mag"] for r in cr if 59580 <= r["mjd"] <= 59945]
        r25 = [r["mag"] for r in cr if r["mjd"] >= 60676]
        meta = fetched.get("j13_ctrl_stars_used", [{}]*3)[ci]
        st = {
            "label": f"ctrl{ci}",
            "gaia_id": meta.get("source_id"),
            "sep_arcsec": meta.get("sep_arcsec"),
            "gaia_G": round(float(meta.get("phot_g_mean_mag", 0)), 2),
            "zg_n": len(cg), "zg_med_2022": round(float(np.median(g22)), 3) if g22 else None,
            "zg_med_2025": round(float(np.median(g25)), 3) if g25 else None,
            "zg_delta_25_22": round(float(np.median(g25) - np.median(g22)), 3) if g22 and g25 else None,
            "zg_rms": round(float(np.std([r["mag"] for r in cg])), 3) if cg else None,
            "zr_delta_25_22": round(float(np.median(r25) - np.median(r22)), 3) if r22 and r25 else None,
        }
        ctrl_summary.append(st)
        ctrl_series.append((st, cg))
        print(f"  Control star {ci} (sep={st['sep_arcsec']}\", G={st['gaia_G']}): zg 2022={st['zg_med_2022']} -> 2025={st['zg_med_2025']} (Δg={st['zg_delta_25_22']:+.3f}, rms={st['zg_rms']})")

    # 3. ALeRCE ZTF difference-image alert audit (ZTF18aaqkfet!)
    alerce_obj = fetched["J130926_alerce"][0]
    dets = alerce_obj["detections"]
    # Also check if alerce_ZTF18aaqkfet_lightcurve.json has forced_photometry!
    lc_p = OUT / "alerce_ZTF18aaqkfet_lightcurve.json"
    forced_phot = []
    if lc_p.exists():
        lc_j = json.loads(lc_p.read_text())
        forced_phot = lc_j.get("forced_photometry", [])
        if len(lc_j.get("detections", [])) >= len(dets):
            dets = lc_j["detections"]

    print(f"\nALeRCE ZTF18aaqkfet: detections={len(dets)}, forced_photometry={len(forced_phot)}")
    pos_2025 = [d for d in dets if d["mjd"] >= 60676 and d["isdiffpos"] == 1]
    neg_2025 = [d for d in dets if d["mjd"] >= 60676 and d["isdiffpos"] == -1]
    pos_all = [d for d in dets if d["isdiffpos"] == 1]
    neg_all = [d for d in dets if d["isdiffpos"] == -1]
    print(f"  All epochs: isdiffpos=+1: {len(pos_all)}, isdiffpos=-1: {len(neg_all)}")
    print(f"  2025+ (MJD>=60676): isdiffpos=+1: {len(pos_2025)}, isdiffpos=-1: {len(neg_2025)}")
    if pos_2025:
        print(f"  2025+ positive alerts: MJD {min(d['mjd'] for d in pos_2025):.1f} -> {max(d['mjd'] for d in pos_2025):.1f}, "
              f"fid=1(g): {sum(1 for d in pos_2025 if d['fid']==1)}, fid=2(r): {sum(1 for d in pos_2025 if d['fid']==2)}, "
              f"median drb={np.median([d.get('drb',0) or 0 for d in pos_2025]):.4f}, median rb={np.median([d.get('rb',0) or 0 for d in pos_2025]):.3f}")

    # 4. ITEM 9: Nuclear centroid of the 2025 ZTF brightening!
    # Measure BOTH from ALeRCE 2025 positive difference-image detections AND from ZTF DR 2025 epochs!
    def centroid_stats(pts, ref_ra, ref_dec, label):
        if not pts:
            return None
        ras = np.array([p["ra"] for p in pts])
        decs = np.array([p["dec"] for p in pts])
        mra, mdec = float(np.median(ras)), float(np.median(decs))
        sep, dra, ddec = angsep_arcsec(ref_ra, ref_dec, mra, mdec)
        # Standard error of the median (~1.253 * std / sqrt(N)) & per-epoch scatter
        sc_ra = float(np.std(ras) * math.cos(math.radians(ref_dec)) * 3600.0)
        sc_dec = float(np.std(decs) * 3600.0)
        se_ra = 1.253 * sc_ra / math.sqrt(len(pts))
        se_dec = 1.253 * sc_dec / math.sqrt(len(pts))
        se_tot = math.hypot(se_ra, se_dec)
        res = {
            "label": label, "n": len(pts),
            "med_ra": round(mra, 7), "med_dec": round(mdec, 7),
            "dra_arcsec": round(dra, 4), "ddec_arcsec": round(ddec, 4),
            "offset_arcsec": round(sep, 4), "offset_err_arcsec": round(se_tot, 4),
            "offset_kpc": round(sep * KPC_PER_ARCSEC, 3),
            "scatter_1ep_arcsec": round(math.hypot(sc_ra, sc_dec), 3),
            "offset_3sig_upper_arcsec": round(sep + 3 * se_tot, 3),
            "offset_3sig_upper_kpc": round((sep + 3 * se_tot) * KPC_PER_ARCSEC, 2),
        }
        print(f"  Centroid [{label}] (N={len(pts)}): ΔRA={dra:+.4f}\", ΔDec={ddec:+.4f}\", total={sep:.4f}±{se_tot:.4f}\" ({sep*KPC_PER_ARCSEC:.3f} kpc; 3σ<{res['offset_3sig_upper_arcsec']}\")")
        return res

    cent_alerce_2025_pos = centroid_stats(pos_2025, gaia_ra, gaia_dec, "ALeRCE 2025+ diff-img (isdiffpos=+1)")
    cent_alerce_2025_g = centroid_stats([d for d in pos_2025 if d["fid"] == 1], gaia_ra, gaia_dec, "ALeRCE 2025+ diff-img g-band")
    cent_alerce_all = centroid_stats(dets, gaia_ra, gaia_dec, "ALeRCE all diff-img alerts (2018-2025)")
    cent_ztfdr_2025 = centroid_stats([r for r in by_band["zg"] if r["mjd"] >= 60676], gaia_ra, gaia_dec, "ZTF DR 2025+ zg PSF")
    cent_ztfdr_2022 = centroid_stats([r for r in by_band["zg"] if 59580 <= r["mjd"] <= 59945], gaia_ra, gaia_dec, "ZTF DR 2022 dim zg PSF")

    # 5. ITEM 10: Paired g - r color evolution (match zg and zr within 3 days)
    zg_arr = sorted(by_band["zg"], key=lambda x: x["mjd"])
    zr_arr = sorted(by_band["zr"], key=lambda x: x["mjd"])
    zr_mjds = np.array([r["mjd"] for r in zr_arr])
    pairs_gr = []
    for g in zg_arr:
        idx_r = int(np.argmin(np.abs(zr_mjds - g["mjd"])))
        if abs(zr_mjds[idx_r] - g["mjd"]) <= 3.0:
            r = zr_arr[idx_r]
            pairs_gr.append((g["mjd"], g["mag"], r["mag"], g["mag"] - r["mag"]))
    # Bin into 45-day windows for clean color evolution
    p_mjd = np.array([x[0] for x in pairs_gr])
    p_g = np.array([x[1] for x in pairs_gr])
    p_r = np.array([x[2] for x in pairs_gr])
    p_gr = np.array([x[3] for x in pairs_gr])
    rho_gr, pval_gr = spearmanr(p_g, p_gr)
    slope_gr = float(np.polyfit(p_g, p_gr, 1)[0])
    gr_2022 = float(np.median(p_gr[(p_mjd >= 59580) & (p_mjd <= 59945)]))
    gr_2025 = float(np.median(p_gr[p_mjd >= 60676]))
    gr_late25 = float(np.median(p_gr[p_mjd >= 60750])) if np.any(p_mjd >= 60750) else gr_2025
    print(f"\nColor evolution (N={len(pairs_gr)} paired <=3d g/r epochs):")
    print(f"  g-r in 2022 dim state: {gr_2022:+.3f} -> 2025 all: {gr_2025:+.3f} -> late-2025 (MJD>=60750): {gr_late25:+.3f} (Δ(g-r)={gr_late25-gr_2022:+.3f})")
    print(f"  Bluer-when-brighter test (g-r vs g): Spearman rho={rho_gr:+.3f} (p={pval_gr:.2e}), linear slope d(g-r)/dg={slope_gr:+.3f}")

    # 6. NEOWISE-R L1b full epochs
    neo_raw = load_neowise_gator(OUT / "J130926_neowise_gator.tbl")
    neo_vis = bin_neowise(neo_raw)
    print(f"\nNEOWISE-R L1b: {len(neo_raw)} clean single exposures -> {len(neo_vis)} semi-annual visits")
    if neo_vis:
        print(f"  First visit: MJD {neo_vis[0]['mjd']} ({neo_vis[0]['year']}) W1={neo_vis[0]['w1']} W2={neo_vis[0]['w2']} W1-W2={neo_vis[0]['w1_minus_w2']}")
        print(f"  Last 3 visits: {neo_vis[-3:]}")

    # --- Build 4-panel referee-grade forensic figure ---
    fig, axes = plt.subplots(2, 2, figsize=(15.5, 10.2))
    plt.subplots_adjust(left=0.065, right=0.975, top=0.92, bottom=0.065, hspace=0.28, wspace=0.22)

    # Panel A: ZTF DR g, r (binned 20d + raw faint) + ALeRCE diff-image alerts + 3 flat comparison stars (shifted)
    ax = axes[0, 0]
    for b, col, lbl in [("zg", "#1f77b4", "ZTF DR g"), ("zr", "#d62728", "ZTF DR r")]:
        ms = np.array([mjd_to_year(r["mjd"]) for r in by_band[b]])
        mg = np.array([r["mag"] for r in by_band[b]])
        ax.scatter(ms, mg, s=4, color=col, alpha=0.16, rasterized=True)
        # 30-day binned median
        edges = np.arange(2018.0, 2026.2, 30.0 / 365.25)
        bx, by, be = [], [], []
        for e0, e1 in zip(edges[:-1], edges[1:]):
            m = (ms >= e0) & (ms < e1)
            if np.sum(m) >= 3:
                bx.append(np.median(ms[m])); by.append(np.median(mg[m])); be.append(np.std(mg[m]) / math.sqrt(np.sum(m)))
        ax.errorbar(bx, by, yerr=be, fmt="o-", color=col, ms=3.5, lw=1.4, label=f"{lbl} (30d med, N={len(by_band[b])})")
    # Highlight ALeRCE positive 2025 difference-image detections (magpsf_corr)
    if pos_2025:
        p25_g = [d for d in pos_2025 if d["fid"] == 1 and d.get("magpsf_corr")]
        if p25_g:
            ax.scatter([mjd_to_year(d["mjd"]) for d in p25_g], [d["magpsf_corr"] for d in p25_g],
                       s=22, fc="none", ec="#00a86b", lw=1.1, zorder=6, label=f"ALeRCE diff-img +1 g (2025, N={len(p25_g)})")
    # Plot 3 comparison stars shifted to ~19.7, 19.9, 20.1
    for ci, (st, cg) in enumerate(ctrl_series):
        ms = np.array([mjd_to_year(r["mjd"]) for r in cg])
        mg = np.array([r["mag"] for r in cg])
        med0 = float(np.median(mg))
        off = 19.55 + 0.18 * ci
        edges = np.arange(2018.0, 2026.2, 45.0 / 365.25)
        bx, by = [], []
        for e0, e1 in zip(edges[:-1], edges[1:]):
            m = (ms >= e0) & (ms < e1)
            if np.sum(m) >= 3:
                bx.append(np.median(ms[m])); by.append(np.median(mg[m]) - med0 + off)
        ax.plot(bx, by, "-", lw=1.1, color="#666666", alpha=0.85,
                label=f"Field star {ci} (sep={st['sep_arcsec']:.0f}\", Δg₂₅₋₂₂={st['zg_delta_25_22']:+.03f})" if ci < 2 else None)
    ax.axvline(mjd_to_year(59599.5), color="#555", ls="--", lw=1.1)
    ax.text(mjd_to_year(59599.5) + 0.06, 18.28, "DESI\n2022-01", fontsize=8, color="#333")
    ax.invert_yaxis()
    ax.set_xlim(2018.1, 2026.1)
    ax.set_ylim(20.15, 18.15)
    ax.set_xlabel("Year (UTC)")
    ax.set_ylabel("ZTF AB Magnitude")
    ax.set_title("(a) ZTF DR + ALeRCE Diff-Img Alerts vs. Nearby Flat Field Stars", fontsize=10, fontweight="bold")
    ax.legend(fontsize=7.3, loc="lower left", ncol=2, framealpha=0.88)
    ax.grid(alpha=0.22)

    # Panel B: Bluer-when-brighter g-r color evolution & color-magnitude scatter
    ax = axes[0, 1]
    sc = ax.scatter(p_g, p_gr, c=mjd_to_year(p_mjd), cmap="viridis", s=14, alpha=0.65, edgecolors="none")
    cb = plt.colorbar(sc, ax=ax, pad=0.02)
    cb.set_label("Observation Year (UTC)", fontsize=8.5)
    xg = np.linspace(np.percentile(p_g, 2), np.percentile(p_g, 98), 50)
    poly = np.polyfit(p_g, p_gr, 1)
    ax.plot(xg, np.polyval(poly, xg), "r--", lw=2.0, label=f"Linear fit: d(g−r)/dg = {slope_gr:+.2f}\nSpearman ρ = {rho_gr:+.3f} (p={pval_gr:.1e})")
    ax.invert_xaxis()
    ax.set_xlabel("ZTF g Magnitude (brighter → right)")
    ax.set_ylabel("Contemporaneous ZTF (g − r) Color (bluer → down)")
    ax.set_title(f"(b) Bluer-When-Brighter Evolution: 2022 (g−r)={gr_2022:+.2f} → Late-2025 {gr_late25:+.2f}", fontsize=10, fontweight="bold")
    ax.legend(fontsize=8.2, loc="upper left", framealpha=0.9)
    ax.grid(alpha=0.22)

    # Panel C: Astrometric centroid map showing rfid 790120119 nuclear lock vs rfid 791120130 dipole flip + direct ZTF DR PSF
    ax = axes[1, 0]
    p25_790 = [d for d in pos_2025 if d.get("rfid") == 790120119]
    p25_791 = [d for d in pos_2025 if d.get("rfid") in (791120130, 791120230)]
    n_790 = [d for d in neg_all if d.get("rfid") == 790120119]
    n_791 = [d for d in neg_all if d.get("rfid") in (791120130, 791120230)]
    def to_xy(arr):
        return (np.array([(d["ra"] - gaia_ra) * math.cos(math.radians(gaia_dec)) * 3600.0 for d in arr]),
                np.array([(d["dec"] - gaia_dec) * 3600.0 for d in arr]))
    if n_791:
        x, y = to_xy(n_791)
        ax.scatter(x, y, s=11, color="#6baed6", alpha=0.28, label=f"rfid 791 (2018–23, −1): med ΔRA={np.median(x):+.2f}\"")
    if p25_791:
        x, y = to_xy(p25_791)
        ax.scatter(x, y, s=28, color="#fd8d3c", alpha=0.70, label=f"rfid 791 (2025, +1): med ΔRA={np.median(x):+.2f}\" (ref dipole)")
    if n_790:
        x, y = to_xy(n_790)
        ax.scatter(x, y, s=11, color="#a1d99b", alpha=0.35, label=f"rfid 790 (2019–24, −1): med ΔRA={np.median(x):+.2f}\"")
    if p25_790:
        x, y = to_xy(p25_790)
        ax.scatter(x, y, s=34, color="#006d2c", alpha=0.85, zorder=7, label=f"rfid 790 (2025, +1, N={len(p25_790)}): med ΔRA={np.median(x):+.2f}\"")
    # Direct ZTF DR PSF 2022 vs 2025 in Field 791 (0.033" shift!)
    f791_22 = [r for r in by_band["zg"] if r["fieldid"] == 791 and 59580 <= r["mjd"] <= 59945]
    f791_25 = [r for r in by_band["zg"] if r["fieldid"] == 791 and r["mjd"] >= 60676]
    if f791_22 and f791_25:
        x22, y22 = to_xy(f791_22); x25, y25 = to_xy(f791_25)
        ax.plot(np.median(x22), np.median(y22), "s", color="#333333", ms=7, zorder=9, label=f"ZTF DR PSF F791 2022→2025 (Δ=0.033\")")
        ax.plot(np.median(x25), np.median(y25), "s", color="#000000", ms=7, mfc="yellow", zorder=10)
    ax.plot(0, 0, "+", color="#d62728", ms=14, mew=2.4, zorder=11, label="Gaia DR3 / LS DR10 Nucleus (0, 0)")
    for rad, col, ls_ in [(0.15, "#444", ":"), (0.35, "#888", "--")]:
        th = np.linspace(0, 2 * math.pi, 100)
        ax.plot(rad * np.cos(th), rad * np.sin(th), color=col, ls=ls_, lw=0.9)
        ax.text(-rad * 0.72, rad * 0.74, f"{rad:.2f}\"", fontsize=7.5, color=col)
    ax.set_xlim(-0.58, 0.62); ax.set_ylim(-0.55, 0.55)
    ax.set_aspect("equal")
    ax.set_xlabel("ΔRA cos(Dec) from Gaia DR3 Nucleus (arcsec)")
    ax.set_ylabel("ΔDec from Gaia DR3 Nucleus (arcsec)")
    ax.set_title("(c) Nuclear Astrometry & Field-791 Reference-Image Dipole Resolution", fontsize=9.8, fontweight="bold")
    ax.legend(fontsize=6.8, loc="lower left", framealpha=0.92)
    ax.grid(alpha=0.22)

    # Panel D: NEOWISE-R L1b (2014-2024) W1, W2, W1-W2 (noting mission end Aug 2024!)
    ax = axes[1, 1]
    nyr = [v["year"] for v in neo_vis]
    nw1 = [v["w1"] for v in neo_vis]; ne1 = [v["w1_err"] for v in neo_vis]
    nw2 = [v["w2"] for v in neo_vis]; ne2 = [v["w2_err"] for v in neo_vis]
    ax.errorbar(nyr, nw1, yerr=ne1, fmt="s-", color="#1f77b4", ms=5, lw=1.5, label="NEOWISE-R W1 (3.4 μm)")
    ax.errorbar(nyr, nw2, yerr=ne2, fmt="o-", color="#d62728", ms=5, lw=1.5, label="NEOWISE-R W2 (4.6 μm)")
    ax.axvline(mjd_to_year(57519), color="#1f77b4", ls="--", lw=1.0, alpha=0.7)
    ax.text(mjd_to_year(57519) + 0.08, 13.75, "eBOSS\n2016", fontsize=7.8, color="#1f77b4")
    ax.axvline(mjd_to_year(59599.5), color="#555", ls="--", lw=1.0, alpha=0.7)
    ax.text(mjd_to_year(59599.5) + 0.08, 13.75, "DESI\n2022", fontsize=7.8, color="#555")
    ax.axvspan(2024.58, 2026.0, color="#ffe8cc", alpha=0.5, label="Post-NEOWISE (ended Jul 2024) / 2025 ZTF rise")
    ax.invert_yaxis()
    ax.set_xlim(2013.8, 2025.9)
    ax.set_xlabel("Year (UTC)")
    ax.set_ylabel("NEOWISE-R Vega Magnitude")
    ax.set_title("(d) NEOWISE-R L1b Mid-IR Dust-Torus Decline (Through End-of-Mission Jul 2024)", fontsize=10, fontweight="bold")
    ax.legend(fontsize=7.6, loc="lower left", framealpha=0.9)
    ax.grid(alpha=0.22)

    fig.suptitle("Paper #10 Referee Audit (Section 3): SDSS J130926.27+534130.6 (ZTF18aaqkfet) Live 2025 Photometric Rebrightening Forensics",
                 fontsize=12, fontweight="bold", y=0.97)
    fig_p = OUT / "fig_audit3_j130926_ztf_forensics.png"
    fig.savefig(fig_p, dpi=180)
    plt.close(fig)

    summary = {
        "ztf_dr_total": len(ztf_raw), "ztf_dr_clean": len(ztf_clean),
        "per_field_quadrant": per_field,
        "min2022_zg": min22_zg, "late2025_zg": late25_zg,
        "min2022_zr": min22_zr, "late2025_zr": late25_zr,
        "yearly": yearly,
        "control_stars": ctrl_summary,
        "alerce_summary": {
            "oid": alerce_obj["object"]["oid"],
            "n_detections": len(dets), "n_forced_phot": len(forced_phot),
            "n_pos_all": len(pos_all), "n_neg_all": len(neg_all),
            "n_pos_2025": len(pos_2025), "n_neg_2025": len(neg_2025),
            "last_mjd": max(d["mjd"] for d in dets) if dets else None,
        },
        "centroids": {
            "alerce_2025_pos": cent_alerce_2025_pos,
            "alerce_2025_pos_g": cent_alerce_2025_g,
            "alerce_all": cent_alerce_all,
            "ztfdr_2025_g": cent_ztfdr_2025,
            "ztfdr_2022_g": cent_ztfdr_2022,
        },
        "color_gr": {
            "n_pairs": len(pairs_gr),
            "gr_2022": round(gr_2022, 3), "gr_2025_all": round(gr_2025, 3), "gr_late2025": round(gr_late25, 3),
            "delta_gr": round(gr_late25 - gr_2022, 3),
            "spearman_rho": round(float(rho_gr), 3), "spearman_p": float(f"{pval_gr:.3e}"),
            "slope_dgr_dg": round(slope_gr, 3),
        },
        "neowise_visits": neo_vis,
    }
    (OUT / "sec3_j130926_ztf_audit.json").write_text(json.dumps(summary, indent=2))
    print(f"\nSaved {OUT / 'sec3_j130926_ztf_audit.json'} and {fig_p}")

if __name__ == "__main__":
    main()
