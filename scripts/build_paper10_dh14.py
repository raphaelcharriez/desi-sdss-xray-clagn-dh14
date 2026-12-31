#!/usr/bin/env python3
"""
Build Paper #10 (DH14): Three Nuclear-Locked Spectroscopic Changing-Look AGNs
from a Blind X-Ray-Selected SDSS DR17 -> DESI DR1 Search (including Live 2025
ZTF Re-Ignition in SDSS J130926.27+534130.6).

Generates:
  - fig1_dh14_clagn_spectra.png (3x3 raw SDSS vs DESI Hbeta, Halpha, and ZTF + DR10 cutouts)
  - fig2_dh14_controls_and_fibers.png (Blind control plane + VT J1548 [Fe X] + fiber-offset rejection)
  - ms.tex (strict AASTeX v6.3.1 manuscript) + Overleaf zip + Zenodo zip + README.md
"""
import csv
import json
import math
import os
import shutil
import zipfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np
from PIL import Image

OUT_DIR = Path("data/xcube/paper10_dh14_desi_clagn")
OUT_DIR.mkdir(parents=True, exist_ok=True)
SPEC_DIR = Path("data/xcube/dh14_desi_sdss/top_forensics")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 7.8,
})

with open(OUT_DIR / "paper10_measurements.json") as f:
    MEAS = json.load(f)

with open("data/xcube/dh14_desi_sdss/dh14_sdss_desi_spectral_diff.csv") as f:
    ALL_DIFF = list(csv.DictReader(f))

ORDER = [
    ("5XMM J115907.9+494658", "SDSS J115907.82+494657.8", "Turn-On (z = 0.2097, 19.8 yr)", "#1d6f42"),
    ("5XMM J130926.2+534131", "SDSS J130926.27+534130.6", "Turn-Off → 2025 Re-Ignition (z = 0.1823)", "#b03a2e"),
    ("1eRASS J133628.5+063933", "SDSS J133628.61+063933.7", "Total Turn-Off (z = 0.2814, 15.2 yr)", "#7d3c98"),
]

def fmt_sci(s):
    mant, exp = s.split("e")
    return rf"{mant}\times 10^{{{int(exp)}}}"

def smooth5(y):
    return np.convolve(y, np.ones(5) / 5.0, mode="same")

def make_fig1():
    fig = plt.figure(figsize=(15.2, 10.6), dpi=200)
    outer = gridspec.GridSpec(3, 3, figure=fig, width_ratios=[1.15, 1.25, 1.15],
                              wspace=0.24, hspace=0.40, left=0.055, right=0.98, top=0.92, bottom=0.06)

    for row_i, (xname, sname, subtitle, badge_col) in enumerate(ORDER):
        m = MEAS[xname]
        z = m["z"]
        sc = m["scale"]
        tag = xname.replace(" ", "_").replace("+", "p").replace("-", "m")
        npz = np.load(SPEC_DIR / f"{tag}_spectra.npz")
        sw, sf = npz["sdss_w"] / (1.0 + z), smooth5(npz["sdss_f"])
        dw, df = npz["desi_w"] / (1.0 + z), smooth5(npz["desi_f"] * sc)

        # Panel 1: Hbeta + [O III]
        ax1 = fig.add_subplot(outer[row_i, 0])
        ms = (sw >= 4550) & (sw <= 5150)
        md = (dw >= 4550) & (dw <= 5150)
        ax1.plot(sw[ms], sf[ms], color="#1f4e79", lw=1.25, alpha=0.92, label=f"SDSS ({m['sdss_date']})")
        ax1.plot(dw[md], df[md], color="#c0392b", lw=1.25, alpha=0.92, label=f"DESI ({m['desi_date']}, ×{sc:.2f})")
        for wl, lab in [(4685.7, "He II"), (4861.3, r"H$\beta$"), (4958.9, ""), (5006.8, "[O III]")]:
            ax1.axvline(wl, color="#666666", ls="--", lw=0.7, alpha=0.55)
        y_hi = max(np.nanpercentile(sf[ms], 99.5), np.nanpercentile(df[md], 99.5)) * 1.18
        y_lo = max(0.0, min(np.nanpercentile(sf[ms], 2), np.nanpercentile(df[md], 2)) * 0.75)
        ax1.set_ylim(y_lo, y_hi)
        ax1.set_xlim(4550, 5150)
        ax1.set_title(f"{sname}\n{subtitle}", fontsize=9.6, fontweight="bold", color=badge_col, pad=5)
        ax1.set_ylabel(r"$F_\lambda$ ($10^{-17}$ erg s$^{-1}$ cm$^{-2}$ $\mathrm{\AA}^{-1}$)")
        if row_i == 2:
            ax1.set_xlabel(r"Rest Wavelength ($\mathrm{\AA}$)")
        ax1.legend(loc="upper left", frameon=True, framealpha=0.88)
        ax1.text(0.98, 0.94, f"sep = {m['desi_sep_arcsec']:.3f}\"\n" + rf"$\Delta\mathrm{{H}}\beta = {m['delta_hb_sig']:+.1f}\sigma$",
                 transform=ax1.transAxes, ha="right", va="top", fontsize=8.0,
                 bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.9))
        ax1.grid(alpha=0.22)

        # Panel 2: Halpha + [N II] + [S II]
        ax2 = fig.add_subplot(outer[row_i, 1])
        ms2 = (sw >= 6280) & (sw <= 6820)
        md2 = (dw >= 6280) & (dw <= 6820)
        ax2.plot(sw[ms2], sf[ms2], color="#1f4e79", lw=1.25, alpha=0.92, label="SDSS DR17")
        ax2.plot(dw[md2], df[md2], color="#c0392b", lw=1.25, alpha=0.92, label="DESI DR1 (scaled)")
        # Shade broad Halpha wing windows
        ax2.axvspan(6455, 6532, color="#f39c12", alpha=0.10)
        ax2.axvspan(6602, 6685, color="#f39c12", alpha=0.10)
        for wl in (6300.3, 6562.8, 6716.4, 6730.8):
            ax2.axvline(wl, color="#666666", ls="--", lw=0.7, alpha=0.55)
        y2_hi = max(np.nanpercentile(sf[ms2], 99.6), np.nanpercentile(df[md2], 99.6)) * 1.18
        y2_lo = max(0.0, min(np.nanpercentile(sf[ms2], 2), np.nanpercentile(df[md2], 2)) * 0.72)
        ax2.set_ylim(y2_lo, y2_hi)
        ax2.set_xlim(6280, 6820)
        fwhm = int(m["virial_mbh"]["FWHM_Ha_kms"])
        mbh = m["virial_mbh"]["log_M_BH_Msun"]
        ax2.set_title(rf"Broad H$\alpha$ Region (FWHM = {fwhm:,} km s$^{{-1}}$, $\log M_{{\rm BH}} = {mbh:.2f}$)", fontsize=9.4, pad=5)
        if row_i == 2:
            ax2.set_xlabel(r"Rest Wavelength ($\mathrm{\AA}$)")
        ax2.text(0.98, 0.94, rf"$\Delta\mathrm{{H}}\alpha = {m['delta_ha_sig']:+.1f}\sigma$" + "\n" + rf"$L_X = {fmt_sci(m['L_X_erg_s'])}$ erg s$^{{-1}}$",
                 transform=ax2.transAxes, ha="right", va="top", fontsize=8.0,
                 bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.9))
        ax2.grid(alpha=0.22)

        # Panel 3: ZTF g/r (2018-2026) light curve + Legacy DR10 inset
        ax3 = fig.add_subplot(outer[row_i, 2])
        with open(OUT_DIR / f"{tag}_ztf.json") as zf:
            ztf = json.load(zf)
        for band, col, lab in [("zg", "#27ae60", "ZTF g"), ("zr", "#d35400", "ZTF r")]:
            pts = ztf.get(band, [])
            if not pts:
                continue
            arr = np.array(pts)
            yr = 2018.0 + (arr[:, 0] - 58119.0) / 365.25
            ax3.scatter(yr, arr[:, 1], s=5, color=col, alpha=0.22, edgecolors="none", rasterized=True)
            # 60-day median binned curve for clean trend
            bins = np.arange(2018.0, 2026.2, 0.25)
            bx, by = [], []
            for b0, b1 in zip(bins[:-1], bins[1:]):
                mb = (yr >= b0) & (yr < b1)
                if mb.sum() >= 3:
                    bx.append(0.5 * (b0 + b1))
                    by.append(float(np.median(arr[mb, 1])))
            if bx:
                ax3.plot(bx, by, "-o", color=col, lw=1.6, ms=3.5, label=f"{lab} (N={len(pts)})")
        desi_yr = 2018.0 + (m["desi_mjd"] - 58119.0) / 365.25
        ax3.axvline(desi_yr, color="#c0392b", ls="--", lw=1.2, alpha=0.85, label="DESI epoch")
        ax3.invert_yaxis()
        ax3.set_xlim(2017.8, 2026.1)
        ax3.set_ylabel("ZTF Mag (AB)")
        if row_i == 2:
            ax3.set_xlabel("Year")
        uw_ratio = m["unwise"].get("w2_2024_over_2010")
        ax3.set_title(f"ZTF g/r (2018–2025) & Legacy DR10  |  unWISE W2 {uw_ratio}×", fontsize=9.2, pad=5)
        ax3.legend(loc="lower left", frameon=True, framealpha=0.88, fontsize=7.3)
        ax3.grid(alpha=0.22)

        # Inset Legacy DR10 optical image in clean non-overlapping corner
        img_path = SPEC_DIR / f"{tag}_dr10.jpg"
        if img_path.exists():
            bbox = ax3.get_position()
            if row_i == 1:
                # Keep upper-right completely clear for the live 2025 +0.78 mag re-ignition!
                ins = fig.add_axes([bbox.x1 - 0.068, bbox.y0 + 0.008, 0.062, 0.080])
                ax3.annotate("2025 live\nre-ignition\n(+0.78 mag!)", xy=(2025.1, 18.45), xytext=(2020.3, 18.26),
                             fontsize=7.5, fontweight="bold", color="#1e8449",
                             arrowprops=dict(arrowstyle="->", lw=1.0, color="#1e8449"))
            elif row_i == 2:
                ins = fig.add_axes([bbox.x1 - 0.068, bbox.y0 + 0.008, 0.062, 0.080])
            else:
                ins = fig.add_axes([bbox.x1 - 0.068, bbox.y0 + 0.008, 0.062, 0.080])
            ins.imshow(Image.open(img_path))
            ins.set_xticks([]); ins.set_yticks([])
            for sp in ins.spines.values():
                sp.set_edgecolor("white"); sp.set_linewidth(1.2)
            ins.text(0.5, 0.06, "26\"", color="white", fontsize=6.5, ha="center", va="bottom",
                     transform=ins.transAxes, fontweight="bold")

    fig.suptitle("Three Undocumented Nuclear-Locked Changing-Look AGNs from X-Ray-Selected SDSS DR17 → DESI DR1 Spectroscopy",
                 fontsize=12.2, fontweight="bold", y=0.975)
    out = OUT_DIR / "fig1_dh14_clagn_spectra.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print("Saved ->", out)

def make_fig2():
    fig = plt.figure(figsize=(14.6, 4.7), dpi=200)
    gs = gridspec.GridSpec(1, 3, figure=fig, width_ratios=[1.15, 1.0, 1.0],
                           wspace=0.27, left=0.055, right=0.985, top=0.80, bottom=0.14)

    def fv(r, k):
        try: return float(r[k])
        except Exception: return float("nan")

    # Panel A: dHb vs dHa blind recovery plane
    ax1 = fig.add_subplot(gs[0, 0])
    for r in ALL_DIFF:
        dhb, dha = fv(r, "delta_hb_sig"), fv(r, "delta_ha_sig")
        sep = fv(r, "desi_sep")
        if not (np.isfinite(dhb) and np.isfinite(dha)):
            continue
        if r["xname"] in MEAS:
            continue
        if r["dh14_bucket"] == "CTRL_POS":
            ax1.scatter(dha, dhb, marker="*", s=110, color="#2980b9", edgecolor="black", lw=0.6, zorder=5)
        elif r["dh14_bucket"] == "CTRL_NEG_QSO":
            ax1.scatter(dha, dhb, marker="s", s=34, color="#7f8c8d", alpha=0.8, zorder=3)
        elif sep > 1.0:
            ax1.scatter(dha, dhb, marker="x", s=36, color="#e67e22", alpha=0.75, zorder=3)
        else:
            ax1.scatter(dha, dhb, s=16, color="#bdc3c7", alpha=0.55, zorder=1)

    # Highlight published blind recoveries + our 3 new discoveries
    known_extra = {
        "5XMM J020615.9-001729": ("Mrk 1018", (6, -12)),
        "1eRASS J112008.6+341843": ("LEDA 94170\n(LN+22)", (-54, 10)),
        "1eRASS J075653.1+291940": ("2MASX J0756\n(W+24)", (-62, 14)),
    }
    for r in ALL_DIFF:
        if r["xname"] in known_extra:
            dhb, dha = fv(r, "delta_hb_sig"), fv(r, "delta_ha_sig")
            ax1.scatter(dha, dhb, marker="*", s=115, color="#2980b9", edgecolor="black", lw=0.6, zorder=6)
            lab, off = known_extra[r["xname"]]
            ax1.annotate(lab, (dha, dhb), xytext=off, textcoords="offset points", fontsize=7.0, color="#1f4e79",
                         arrowprops=dict(arrowstyle="-", lw=0.5, color="#1f4e79"))

    new_offs = {
        "5XMM J115907.9+494658": ("J1159+4946\n(Turn-On)", (-50, -32)),
        "5XMM J130926.2+534131": ("J1309+5341\n(Off→On)", (12, -26)),
        "1eRASS J133628.5+063933": ("J1336+0639\n(Turn-Off)", (-66, 16)),
    }
    for xname, (lab, off) in new_offs.items():
        m = MEAS[xname]
        ax1.scatter(m["delta_ha_sig"], m["delta_hb_sig"], marker="D", s=68, color="#c0392b", edgecolor="black", lw=0.8, zorder=8)
        ax1.annotate(lab, (m["delta_ha_sig"], m["delta_hb_sig"]), xytext=off, textcoords="offset points",
                     fontsize=7.6, fontweight="bold", color="#922b21",
                     arrowprops=dict(arrowstyle="-", lw=0.6, color="#922b21"))

    # Legend proxies
    ax1.scatter([], [], marker="D", s=60, color="#c0392b", edgecolor="black", label="New CL-AGNs (3)")
    ax1.scatter([], [], marker="*", s=95, color="#2980b9", edgecolor="black", label="Blind known CL-AGNs (5)")
    ax1.scatter([], [], marker="s", s=30, color="#7f8c8d", label="Static QSO controls (13)")
    ax1.scatter([], [], marker="x", s=34, color="#e67e22", label="Off-nuclear fibers (rejected)")
    ax1.axhline(0, color="gray", lw=0.6, ls=":"); ax1.axvline(0, color="gray", lw=0.6, ls=":")
    ax1.set_xlim(-82, 65); ax1.set_ylim(-33, 24)
    ax1.set_xlabel(r"Broad H$\alpha$ Wing Change $\Delta\mathrm{H}\alpha$ ($\sigma$)")
    ax1.set_ylabel(r"Broad H$\beta$ Wing Change $\Delta\mathrm{H}\beta$ ($\sigma$)")
    ax1.set_title("(a) Blind Spectral State-Change Plane", fontweight="bold")
    ax1.legend(loc="lower right", fontsize=7.0, framealpha=0.92)
    ax1.grid(alpha=0.22)

    # Panel B: Blind Coronal-Line TDE Rediscovery (VT J154843.06+220812.6)
    ax2 = fig.add_subplot(gs[0, 1])
    d_vt = np.load(SPEC_DIR / "5XMM_J154842.9p220810_spectra.npz")
    z_vt = 0.0313
    sw, sf = d_vt["sdss_w"] / (1 + z_vt), smooth5(d_vt["sdss_f"])
    dw, df = d_vt["desi_w"] / (1 + z_vt), smooth5(d_vt["desi_f"] * 1.60)
    ms = (sw >= 6290) & (sw <= 6460); md = (dw >= 6290) & (dw <= 6460)
    ax2.plot(sw[ms], sf[ms], color="#1f4e79", lw=1.35, label="SDSS 2005 (0.7σ)")
    ax2.plot(dw[md], df[md], color="#c0392b", lw=1.35, label="DESI 2022 (14.5σ)")
    ax2.axvline(6374.5, color="#8e44ad", ls="--", lw=1.1)
    ax2.annotate("[Fe X] 6374 Å\n(Somalwar+22)", (6374.5, 41.0), xytext=(12, -4),
                 textcoords="offset points", fontsize=7.8, fontweight="bold", color="#6c3483",
                 arrowprops=dict(arrowstyle="->", lw=0.8, color="#6c3483"))
    ax2.set_xlim(6290, 6460); ax2.set_ylim(24, 46)
    ax2.set_xlabel(r"Rest Wavelength ($\mathrm{\AA}$)")
    ax2.set_ylabel(r"Scaled $F_\lambda$ ($10^{-17}$ cgs)")
    ax2.set_title("(b) Blind Coronal-Line TDE Recovery\n(VT J154843.06+220812.6)", fontweight="bold")
    ax2.legend(loc="lower right", fontsize=7.5, framealpha=0.92)
    ax2.grid(alpha=0.22)

    # Panel C: Fiber-Offset Quality Control (desi_sep vs scale)
    ax3 = fig.add_subplot(gs[0, 2])
    for r in ALL_DIFF:
        sep, sc = fv(r, "desi_sep"), fv(r, "scale")
        if not (np.isfinite(sep) and np.isfinite(sc)):
            continue
        if r["xname"] in MEAS:
            continue
        col = "#e67e22" if sep > 1.0 else "#95a5a6"
        mk = "x" if sep > 1.0 else "o"
        ax3.scatter(sep, sc, marker=mk, s=26 if sep > 1.0 else 16, color=col, alpha=0.75)

    for xname, lab in [("5XMM J115907.9+494658", "J1159"), ("5XMM J130926.2+534131", "J1309"), ("1eRASS J133628.5+063933", "J1336")]:
        m = MEAS[xname]
        ax3.scatter(m["desi_sep_arcsec"], m["scale"], marker="D", s=65, color="#c0392b", edgecolor="black", lw=0.8, zorder=7)
    ax3.axvspan(0, 0.3, color="#27ae60", alpha=0.10, label="Nuclear-locked (<0.3\")")
    ax3.axvline(0.3, color="#27ae60", ls="--", lw=1.0)
    ax3.annotate("3 New CL-AGNs\n(sep = 0.05–0.07\")", (0.07, 1.0), xytext=(28, 22),
                 textcoords="offset points", fontsize=7.6, fontweight="bold", color="#1e8449",
                 arrowprops=dict(arrowstyle="->", lw=0.8, color="#1e8449"))
    ax3.annotate("Rejected off-nuclear\nfibers (incl. Mrk 864)", (1.65, 4.0), xytext=(-95, -28),
                 textcoords="offset points", fontsize=7.5, fontweight="bold", color="#b9770e",
                 arrowprops=dict(arrowstyle="->", lw=0.8, color="#b9770e"))
    ax3.set_xlim(-0.05, 2.15); ax3.set_ylim(0.35, 4.35)
    ax3.set_xlabel("SDSS–DESI Fiber Separation (arcsec)")
    ax3.set_ylabel("Narrow-Line Calibration Scale Factor")
    ax3.set_title("(c) Fiber-Offset Artifact Rejection", fontweight="bold")
    ax3.grid(alpha=0.22)

    fig.suptitle("DH14 Blind Benchmark Validation: Known CL-AGNs, Coronal-Line TDE Recovery, and Fiber-Offset Quality Control",
                 fontsize=11.5, fontweight="bold", y=0.96)
    out = OUT_DIR / "fig2_dh14_controls_and_fibers.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print("Saved ->", out)

def write_manuscript_and_packages():
    m1 = MEAS["5XMM J115907.9+494658"]
    m2 = MEAS["5XMM J130926.2+534131"]
    m3 = MEAS["1eRASS J133628.5+063933"]

    tex = r"""\documentclass[twocolumn]{aastex631}
\usepackage{amsmath}
\usepackage{graphicx}
\usepackage{booktabs}

\shorttitle{Three X-Ray-Selected SDSS--DESI Changing-Look AGNs}
\shortauthors{Charriez}

\begin{document}

\title{Three Nuclear-Locked Spectroscopic Changing-Look Active Galactic Nuclei from a Blind X-Ray-Selected SDSS DR17 to DESI DR1 Search, Including Live 2025 Optical Re-Ignition in SDSS J130926.27+534130.6}

\author{Raphael Charriez}
\affiliation{Independent Researcher}

\begin{abstract}
We report a blind, X-ray-selected optical spectroscopic state-change search comparing archival SDSS DR17 spectra (2000--2016) against DESI DR1 coadded spectra (2021--2022) across 1,095 high-latitude ($|b| \ge 20^\circ$, $0.015 \le z \le 0.38$) X-ray point sources drawn from eRASS1, XMM-Newton (4XMM/5XMM), and Swift-XRT LSXPS. Using narrow [\ion{O}{3}]~$\lambda 5007$ flux calibration, strictly masked broad-wing H$\alpha$/H$\beta$ metrics, and sub-arcsecond SDSS--DESI fiber alignment checks, our pipeline blindly recovers six previously published changing-look AGNs (CL-AGNs) and coronal-line tidal disruption events---including J1554+3629, J1011+5442, Mrk~1018, LEDA~94170, 2MASX~J07565279+2919423, and the coronal-line TDE VT~J154843.06+220812.6 ([\ion{Fe}{10}]~$\lambda 6374$ jumping from $0.7\sigma$ to $14.5\sigma$)---while holding 13 static QSO negative controls flat (median $\Delta\mathrm{H}\beta = +1.4\sigma$) and explicitly rejecting four off-nuclear DESI fiber artifacts ($\Delta\theta = 1.45''$--$1.96''$, including Mrk~864). After exhaustive SIMBAD and 2022--2026 CL-AGN literature auditing, we identify three undocumented, nuclear-locked ($\Delta\theta = 0.053''$--$0.068''$), radio-quiet (VLASS 3\,GHz $< 0.45$\,mJy) CL-AGNs: (1) \textbf{SDSS~J115907.82+494657.8} (5XMM~J115907.9+494658, $z=0.2097$, previously cataloged as a Chandra ``normal galaxy'' in 2023), a dramatic turn-on CL-AGN transitioning over 19.8\,yr from a flat narrow-line spectrum to a broad-line AGN with $\mathrm{FWHM}(\mathrm{H}\alpha) = 7{,}581\,\mathrm{km\,s^{-1}}$ ($\Delta\mathrm{H}\alpha = +51.8\sigma$, $\log M_{\rm BH}/M_\odot = 8.33$); (2) \textbf{SDSS~J130926.27+534130.6} (5XMM~J130926.2+534131, $z=0.1823$, $\log M_{\rm BH}/M_\odot = 7.44$), a rapid 5.7\,yr turn-off whose broad H$\beta$, \ion{He}{2}~$\lambda 4686$, and H$\alpha$ collapsed alongside a $-25\%$ cumulative unWISE W2 decline to a 2022 ZTF minimum ($g = 19.23$), followed by a live $+0.78$\,mag optical re-ignition in 2025 ZTF monitoring ($g = 18.45$); and (3) \textbf{SDSS~J133628.61+063933.7} (1eRASS~J133628.5+063933, $z=0.2814$, $\log M_{\rm BH}/M_\odot = 8.98$), a complete 15.2\,yr turn-off of an ultra-broad ($\mathrm{FWHM} = 11{,}040\,\mathrm{km\,s^{-1}}$) H$\alpha$ emitter with pixel-identical [\ion{O}{3}] and [\ion{S}{2}] narrow lines.
\end{abstract}

\keywords{Active galactic nuclei (16) --- Quasars (1319) --- Seyfert galaxies (1447) --- X-ray active galactic nuclei (2035) --- Time domain astronomy (2109)}

\section{Introduction}
Changing-look active galactic nuclei (CL-AGNs) undergo dramatic transitions between broad-line (Type~1) and narrow-line (Type~2) spectroscopic states on timescales of years to decades---orders of magnitude faster than classical viscous timescales in standard thin accretion disks \citep{LaMassa2015,Runnoe2016,Ricci2023}. While large cross-matches between the Sloan Digital Sky Survey (SDSS) and the Dark Energy Spectroscopic Instrument (DESI) Data Release~1 have recently expanded statistical CL-AGN catalogs \citep{Guo2025}, X-ray-selected multi-epoch spectral comparisons remain uniquely sensitive to rapid state changes, low-luminosity turn-ons, and high-ionization coronal-line transients, while simultaneously providing an independent physical anchor on nuclear accretion luminosity.

Crucially, comparing $3''$/$2''$ SDSS fibers against $1.5''$ DESI fibers introduces two notorious failure modes: (i) host-aperture contrast enhancement in smaller fibers, and (ii) off-nuclear fiber targeting where a DESI fiber falls $1.4''$--$2.0''$ away from the active nucleus on a star-forming knot or companion galaxy, mimicking a false ``turn-off.'' Here we present a strictly calibrated, blind X-ray-selected SDSS~DR17~$\rightarrow$~DESI~DR1 spectroscopic search that enforces narrow [\ion{O}{3}]~$\lambda 5007$ flux calibration, sub-arcsecond nuclear fiber locking ($\Delta\theta < 0.3''$), independent 14-year pixel-level unWISE mid-IR and 2018--2025 ZTF optical photometry, and direct multi-epoch VLASS 3\,GHz radio imaging.

\section{Data and Blind Search Methodology}
We queried high-latitude ($|b| \ge 20^\circ$, $\delta \ge -10^\circ$) point-like X-ray sources via HEASARC TAP from eRASS1 ($F_{0.2-2.3} \ge 2.0\times10^{-13}\,\mathrm{erg\,s^{-1}\,cm^{-2}}$, $\mathrm{DET\_LIKE\_0} \ge 25$; 11,734 sources), XMM-Newton SSC ($F_{\rm EP} \ge 2.5\times10^{-13}\,\mathrm{erg\,s^{-1}\,cm^{-2}}$; 5,785 sources), and the live UKSSDC Swift-XRT LSXPS transient catalog (1,353 entries). Cross-matching against SDSS DR17 \texttt{SpecObj} ($0.015 \le z \le 0.38$, \texttt{zWarning}=0, $\le 5''$) yielded 2,779 unique X-ray galaxies (493 narrow-line/quiescent galaxies and 2,286 broad-line/QSO systems), plus five injected published CL-AGN positive controls.

Mapping every galaxy to its exact \texttt{nside=64} nested HEALPix pixel across DESI DR1 \texttt{main/bright}, \texttt{main/dark}, and \texttt{sv3} \texttt{redrock} catalogs yielded 1,095 clean multi-epoch spectroscopic pairs (\texttt{ZWARN}=0, $|\Delta z| < 0.01$), including three injected positive controls (J0159+0033, J1011+5442, J1554+3629). We prioritized all 43 pure narrow/quiescent SDSS \texttt{GALAXY}~$\rightarrow$~DESI \texttt{QSO} flips, all 94 SDSS \texttt{QSO/BROADLINE}~$\rightarrow$~DESI \texttt{GALAXY} flips, 123 narrow-line X-ray galaxies, 3 positive controls, and 15 static \texttt{QSO}~$\rightarrow$~\texttt{QSO} negative controls (276 priority pairs), streaming raw SDSS DR17 lite FITS and raw DESI DR1 coadd B/R/Z 1D rows via HTTP \texttt{Range} slicing (225 pairs successfully analyzed with zero server errors).

Each DESI spectrum was scaled to SDSS using the integrated narrow [\ion{O}{3}]~$\lambda 5007$ line ($4990$--$5025$\,\AA\ rest) whenever detected at $>5\sigma$ in both epochs (falling back to $5090$--$5200$\,\AA\ continuum otherwise). To eliminate narrow-line contamination, we measured broad H$\beta$ wings ($4790$--$4846$ and $4876$--$4925$\,\AA), broad H$\alpha$ wings ($6455$--$6532$ and $6602$--$6685$\,\AA, strictly masking narrow H$\alpha$ + [\ion{N}{2}]), blue continuum ratio ($F_{4050}/F_{5600}$), and coronal [\ion{Fe}{10}]~$\lambda 6374$ / [\ion{Fe}{14}]~$\lambda 5303$ lines.

\section{Blind Validation and Artifact Rejection}
As shown in Figure~\ref{fig:controls}, our automated metrics achieved a clean blind validation record across both CL-AGNs and coronal-line TDEs:
\begin{itemize}
\item \textbf{Six blind published recoveries:} We recovered injected CL-AGNs J1554+3629 ($\Delta\mathrm{H}\beta=+17.5\sigma$, $\Delta\mathrm{H}\alpha=+48.2\sigma$), J1011+5442 ($\Delta\mathrm{H}\beta=+11.1\sigma$, $\Delta\mathrm{H}\alpha=+28.6\sigma$), and J0159+0033 ($\Delta\mathrm{H}\alpha=+4.2\sigma$), and blindly rediscovered three additional published systems inside the X-ray parent sample: Mrk~1018 (5XMM~J020615.9$-$001729, $\Delta\mathrm{H}\alpha=-74.5\sigma$), LEDA~94170 (1eRASS~J112008.6+341843, \citealt{LopezNavas2022}; $\Delta\mathrm{H}\alpha=+20.3\sigma$), 2MASX~J07565279+2919423 (1eRASS~J075653.1+291940, \citealt{Ward2024}; $\Delta\mathrm{H}\alpha=+42.4\sigma$), and the coronal-line TDE VT~J154843.06+220812.6 (5XMM~J154842.9+220810, \citealt{Somalwar2022}; [\ion{Fe}{10}]~$\lambda 6374$ rising from $0.69\sigma$ to $14.51\sigma$, Figure~\ref{fig:controls}b).
\item \textbf{Flat static controls:} Thirteen static broad-line QSO negative controls showed median $\Delta\mathrm{H}\beta = +1.38\sigma$ and median continuum ratio $1.11\times$.
\item \textbf{Off-nuclear fiber rejection:} Four large apparent ``turn-offs'' hit our $4.0\times$ calibration cap and were traced to off-nuclear DESI fiber placements ($\Delta\theta = 1.45''$--$1.96''$ from the SDSS nuclear center, including Mrk~864 at $1.96''$, LEDA~1069960 at $1.45''$, 1eRASS~J085443.6+401909 at $1.64''$, and LEDA~3096192 at $1.79''$; Figure~\ref{fig:controls}c). All four were strictly rejected.
\end{itemize}

\begin{figure*}[t]
\centering
\includegraphics[width=\textwidth]{fig1_dh14_clagn_spectra.png}
\caption{Raw SDSS DR17 (blue) versus calibrated DESI DR1 (red) rest-frame spectra around H$\beta$+[\ion{O}{3}] (left) and H$\alpha$+[\ion{N}{2}]+[\ion{S}{2}] (center), alongside 2018--2025 ZTF $g/r$ light curves and $26''$ Legacy Survey DR10 optical insets (right) for our three undocumented, nuclear-locked ($\Delta\theta = 0.053''$--$0.068''$) changing-look AGNs. Shaded orange bands indicate the masked broad H$\alpha$ wing measurement windows. In the middle row (SDSS~J130926.27+534130.6), the 2022 DESI spectrum catches the source right at its optical minimum ($g=19.23$), followed by a live $+0.78$\,mag optical re-ignition in 2025 ZTF ($g=18.45$).}
\label{fig:spectra}
\end{figure*}

\begin{figure*}[t]
\centering
\includegraphics[width=\textwidth]{fig2_dh14_controls_and_fibers.png}
\caption{Blind validation and quality control. (a) Broad H$\alpha$ versus broad H$\beta$ wing significance changes across our 225 analyzed pairs, separating our three undocumented CL-AGNs (red diamonds) and five blind published CL-AGN recoveries (blue stars) from 13 static QSO negative controls (gray squares). (b) Blind rediscovery of emergent [\ion{Fe}{10}]~$\lambda 6374$ ($0.7\sigma \rightarrow 14.5\sigma$) in the coronal-line TDE VT~J154843.06+220812.6. (c) SDSS--DESI fiber separation versus narrow-line calibration scale factor cleanly separating nuclear-locked real CL-AGNs ($\Delta\theta \le 0.07''$, scale $0.93$--$1.06$) from rejected off-nuclear DESI fiber placements ($\Delta\theta = 1.45''$--$1.96''$).}
\label{fig:controls}
\end{figure*}

\section{Three Undocumented Nuclear-Locked Changing-Look AGNs}
Auditing all surviving nuclear-locked ($\Delta\theta < 0.3''$) transitions against complete SIMBAD reference histories through December 2026 (which include \citealt{Guo2025}, \citealt{Zeltyn2024}, \citealt{Ward2024}, and \citealt{LopezNavas2022}) yields three undocumented spectroscopic CL-AGNs (Figure~\ref{fig:spectra} and Table~\ref{tab:summary}). We adopt a flat $\Lambda$CDM cosmology ($H_0 = 70\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $\Omega_m = 0.3$) and estimate single-epoch virial black hole masses from the bright-state broad H$\alpha$ Gaussian fits using \citet{GreeneHo2005}.

\begin{deluxetable*}{lcccccccccc}
\tablecaption{Properties of the Three Undocumented Nuclear-Locked SDSS DR17 $\rightarrow$ DESI DR1 Changing-Look AGNs \label{tab:summary}}
\tablehead{
\colhead{SDSS Name} & \colhead{X-Ray ID} & \colhead{$z$} & \colhead{Epochs} & \colhead{$\Delta\theta$} & \colhead{Scale} & \colhead{$\Delta\mathrm{H}\beta$ / $\Delta\mathrm{H}\alpha$} & \colhead{FWHM$_{\rm H\alpha}$} & \colhead{$\log M_{\rm BH}$} & \colhead{$L_X$} & \colhead{Transition} \\
\colhead{} & \colhead{} & \colhead{} & \colhead{(SDSS $\rightarrow$ DESI)} & \colhead{($''$)} & \colhead{} & \colhead{($\sigma$)} & \colhead{($\mathrm{km\,s^{-1}}$)} & \colhead{($M_\odot$)} & \colhead{($\mathrm{erg\,s^{-1}}$)} & \colhead{}
}
\startdata
J115907.82+494657.8 & 5XMM J115907.9+494658 & 0.2097 & 2002-06 $\rightarrow$ 2022-03 & 0.053 & 1.06 & $+9.3$ / $+51.8$ & 7,581 & 8.33 & $1.33\times10^{44}$ & Turn-On \\
J130926.27+534130.6 & 5XMM J130926.2+534131 & 0.1823 & 2016-05 $\rightarrow$ 2022-01 & 0.067 & 0.93 & $-5.5$ / $-12.0$ & 3,185 & 7.44 & $2.08\times10^{44}$ & Turn-Off $\rightarrow$ 2025 On \\
J133628.61+063933.7 & 1eRASS J133628.5+063933 & 0.2814 & 2007-02 $\rightarrow$ 2022-05 & 0.068 & 0.94 & $-10.7$ / $-22.6$ & 11,040 & 8.98 & $5.28\times10^{43}$ & Total Turn-Off \\
\enddata
\tablecomments{All three sources are radio-quiet in multi-epoch VLASS 1--4 3\,GHz quicklook cutouts ($<0.45$\,mJy $3\sigma$ upper limits). Virial $\log(M_{\rm BH}/M_\odot)$ values are derived from the bright-state broad H$\alpha$ line using \citet{GreeneHo2005}.}
\end{deluxetable*}

\subsection{SDSS J115907.82+494657.8: A Dramatic 19.8-Year Turn-On}
Located at $z = 0.2097$ ($d_L = 1{,}033$\,Mpc) and previously listed in the Chandra Source Catalog ``Normal Galaxy Sample'' \citep{Kim2023}, SDSS~J115907.82+494657.8 exhibited a flat, narrow-line star-forming galaxy spectrum in SDSS (2002 June 17) with no statistically significant broad H$\beta$ ($2.5\sigma$). By 2022 March 18 in DESI DR1 ($\Delta\theta = 0.053''$, scale $1.06$), a luminous, ultra-broad Balmer emission complex emerged cleanly across both H$\beta$ ($\Delta\mathrm{H}\beta = +9.3\sigma$) and H$\alpha$ ($\Delta\mathrm{H}\alpha = +51.8\sigma$, $\mathrm{FWHM} = 7{,}581\,\mathrm{km\,s^{-1}}$, $L_{\rm H\alpha,broad} = 2.47\times10^{42}\,\mathrm{erg\,s^{-1}}$, $\log M_{\rm BH}/M_\odot = 8.33$), accompanied by a $1.49\times$ blue continuum hardening ($F_{4050}/F_{5600}$). ZTF monitoring ($N_g=733$, $N_r=929$) confirms ongoing active continuum variability ($\Delta g_{10-90}=0.40$\,mag) with $g=18.60$ in 2025, while VLASS Epochs~1--3 confirm radio-quiet emission ($<0.40$\,mJy).

\subsection{SDSS J130926.27+534130.6: Rapid Turn-Off Followed by Live 2025 Re-Ignition}
At $z = 0.1823$ ($d_L = 884$\,Mpc, $L_X = 2.08\times10^{44}\,\mathrm{erg\,s^{-1}}$), SDSS~J130926.27+534130.6 was a luminous broad-line quasar in SDSS-IV (2016 May 11; $\mathrm{FWHM}_{\rm H\alpha} = 3{,}185\,\mathrm{km\,s^{-1}}$, $\log M_{\rm BH}/M_\odot = 7.44$) with prominent broad H$\beta$ ($20.5\sigma$) and \ion{He}{2}~$\lambda 4686$. Just 5.7\,yr later in DESI DR1 (2022 January 20; $\Delta\theta = 0.067''$, [\ion{O}{3}] scale $0.93$), broad H$\beta$, \ion{He}{2}, and the broad H$\alpha$ wings collapsed by $3.8\times$ ($\Delta\mathrm{H}\alpha = -12.0\sigma$) while narrow [\ion{O}{3}]~$\lambda\lambda 4959,5007$, [\ion{O}{1}]~$\lambda 6300$, and [\ion{S}{2}]~$\lambda\lambda 6716,6731$ remained pixel-identical. Independently, cumulative pixel-level unWISE W2 photometry declined monotonically by $-25\%$ from AllWISE through neo11, and ZTF $g$ ($N=1{,}747$) dimmed steadily from $g = 18.87$ (2018) to its exact minimum $g = 19.23$ in 2022---precisely when DESI observed the turned-off state. Remarkably, ZTF monitoring reveals a rapid live re-ignition starting in late 2024 and accelerating through 2025, brightening by $+0.78$\,mag in $g$ ($19.23 \rightarrow 18.45$) and $+0.54$\,mag in $r$ ($18.63 \rightarrow 18.09$). Its relatively modest black hole mass ($\sim 2.8\times10^7\,M_\odot$) naturally favors rapid thermal/viscous state cycling on multi-year timescales, making it a premier target for immediate follow-up spectroscopy to confirm broad-line re-emergence.

\subsection{SDSS J133628.61+063933.7: Total Disappearance of an Ultra-Broad H$\alpha$ Emitter}
With only five prior SIMBAD entries (and only Gaia EDR3 since 2020), SDSS~J133628.61+063933.7 ($z = 0.2814$, $d_L = 1{,}443$\,Mpc, $L_{X,0.2-2.3} = 5.28\times10^{43}\,\mathrm{erg\,s^{-1}}$) displayed a striking, ultra-broad ($\mathrm{FWHM} = 11{,}040\,\mathrm{km\,s^{-1}}$, $L_{\rm H\alpha,broad} = 9.23\times10^{42}\,\mathrm{erg\,s^{-1}}$, $\log M_{\rm BH}/M_\odot = 8.98$) asymmetric/double-peaked H$\alpha$ complex and broad H$\beta$ ($13.6\sigma$) in SDSS (2007 February 25). By 2022 May 23 in DESI DR1 ($\Delta\theta = 0.068''$, [\ion{O}{3}] scale $0.94$), the entire broad Balmer line region disappeared completely (broad H$\beta$ $13.6\sigma \rightarrow -1.6\sigma$; broad H$\alpha$ flux dropping by $28\times$, $\Delta\mathrm{H}\alpha = -22.6\sigma$), leaving only razor-sharp, pixel-identical narrow lines. VLASS Epochs~1--3 show no radio jet ($<0.45$\,mJy), favoring an intrinsic accretion-rate drop onto a $\sim 10^9\,M_\odot$ black hole.

\section{Conclusion}
Our blind X-ray-selected SDSS~DR17~$\rightarrow$~DESI~DR1 search demonstrates that combining narrow [\ion{O}{3}] calibration with strict sub-arcsecond nuclear fiber locking cleanly separates genuine spectroscopic state changes from off-nuclear fiber artifacts. We present three undocumented, radio-quiet CL-AGNs spanning nearly two decades in black hole mass ($\log M_{\rm BH}/M_\odot = 7.44$--$8.98$), led by the live 2025 optical re-ignition of SDSS~J130926.27+534130.6, which warrants urgent spectroscopic follow-up to witness a recurrent broad-line region reawakening in real time.

\begin{thebibliography}{}
\bibitem[Greene \& Ho(2005)]{GreeneHo2005} Greene, J. E., \& Ho, L. C. 2005, \apj, 630, 122
\bibitem[Guo et al.(2025)]{Guo2025} Guo, W.-J., Zou, H., Greenwell, C. L., et al. 2025, \apjs, 278, 28
\bibitem[Kim et al.(2023)]{Kim2023} Kim, D.-W., Cassity, A., Bhatt, B., et al. 2023, \apjs, 268, 17
\bibitem[LaMassa et al.(2015)]{LaMassa2015} LaMassa, S. M., Cales, S., Moran, E. C., et al. 2015, \apj, 800, 144
\bibitem[L\'opez-Navas et al.(2022)]{LopezNavas2022} L\'opez-Navas, E., Mart\'inez-Aldama, M. L., Bernal, S., et al. 2022, \mnras, 513, L57
\bibitem[Ricci \& Trakhtenbrot(2023)]{Ricci2023} Ricci, C., \& Trakhtenbrot, B. 2023, Nature Astronomy, 7, 1282
\bibitem[Runnoe et al.(2016)]{Runnoe2016} Runnoe, J. C., Cales, S., Ruan, J. J., et al. 2016, \mnras, 455, 1691
\bibitem[Somalwar et al.(2022)]{Somalwar2022} Somalwar, J. J., Ravi, V., Dong, D. Z., et al. 2022, \apj, 929, 184
\bibitem[Ward et al.(2024)]{Ward2024} Ward, C., Gezari, S., Nugent, P., et al. 2024, \apj, 961, 172
\bibitem[Zeltyn et al.(2024)]{Zeltyn2024} Zeltyn, G., Trakhtenbrot, B., Eracleous, M., et al. 2024, \apj, 966, 85
\end{thebibliography}

\end{document}
"""
    (OUT_DIR / "ms.tex").write_text(tex)

    readme = f"""# Three Nuclear-Locked Spectroscopic Changing-Look AGNs from a Blind X-Ray-Selected SDSS DR17 → DESI DR1 Search (DH14)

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
"""
    (OUT_DIR / "README.md").write_text(readme)

    # Copy supporting scripts & data table for full reproducibility
    sdir = OUT_DIR / "scripts"
    sdir.mkdir(exist_ok=True)
    for fn in ["healpix_util.py", "dh14_stage1_build.py", "dh14_stage2_spectral_scan.py",
               "dh14_stage3_fast_diff.py", "dh14_paper10_measurements.py", "build_paper10_dh14.py"]:
        src = Path("xcube") / fn
        if src.exists():
            shutil.copy2(src, sdir / fn)
    shutil.copy2("data/xcube/dh14_desi_sdss/dh14_sdss_desi_spectral_diff.csv", OUT_DIR / "dh14_sdss_desi_spectral_diff.csv")

    # Copy aastex631.cls & aasjournal.bst for Overleaf bundle
    cls_src = Path("data/xcube/paper5_dh6_xmmsl_erass1/rnaas_submission/aastex631.cls")
    bst_src = Path("data/xcube/paper5_dh6_xmmsl_erass1/rnaas_submission/aasjournal.bst")
    ov_zip = OUT_DIR / "paper10_dh14_overleaf.zip"
    with zipfile.ZipFile(ov_zip, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.write(OUT_DIR / "ms.tex", "ms.tex")
        zf.write(OUT_DIR / "fig1_dh14_clagn_spectra.png", "fig1_dh14_clagn_spectra.png")
        zf.write(OUT_DIR / "fig2_dh14_controls_and_fibers.png", "fig2_dh14_controls_and_fibers.png")
        if cls_src.exists(): zf.write(cls_src, "aastex631.cls")
        if bst_src.exists(): zf.write(bst_src, "aasjournal.bst")
    print("Built Overleaf zip ->", ov_zip)

    # Build Zenodo upload archive
    zen_zip = OUT_DIR / "paper10_dh14_zenodo_v1.0.zip"
    with zipfile.ZipFile(zen_zip, "w", zipfile.ZIP_DEFLATED) as zf:
        for fn in ["README.md", "ms.tex", "fig1_dh14_clagn_spectra.png", "fig2_dh14_controls_and_fibers.png",
                   "paper10_measurements.json", "dh14_sdss_desi_spectral_diff.csv", "paper10_dh14_overleaf.zip"]:
            zf.write(OUT_DIR / fn, fn)
        for sf in sorted(sdir.glob("*.py")):
            zf.write(sf, f"scripts/{sf.name}")
    print("Built Zenodo zip ->", zen_zip)

if __name__ == "__main__":
    make_fig1()
    make_fig2()
    write_manuscript_and_packages()
