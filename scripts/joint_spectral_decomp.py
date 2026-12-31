#!/usr/bin/env python3
"""
Section 2 Referee Audit (Items 5, 6, 7):
- Joint two-epoch host + AGN power-law + Boroson & Green (1992) Fe II decomposition
  using Yip et al. (2004) SDSS galaxy PCA eigenspectra TIED across SDSS & DESI epochs.
- Strict FWHM = 1200 km/s separation between narrow and broad Balmer lines.
- Monte Carlo uncertainties (100 realizations) on F_bright, F_dim, N_sigma, R, F_{sigma,dim}.
- Dedicated full-residual & continuum-robustness audit for J133628 ultra-broad Halpha.
- Generates publication-grade residual diagnostic figure: fig_audit2_joint_decomp.png.
"""
import json, math
import numpy as np
from pathlib import Path
from astropy.io import fits
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter1d
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path("data/xcube/paper10_referee_audit")
C_KMS = 299792.458

TARGETS = [
    ("J115907", "SDSS J115907.82+494657.8", "Turn-On", 0.2096577, "2002 (SDSS 3.0\")", "2022 (DESI 1.5\")",
     "data/xcube/dh14_desi_sdss/top_forensics/5XMM_J115907.9p494658_spectra.npz"),
    ("J130926", "SDSS J130926.27+534130.6", "Turn-Off", 0.1823297, "2016 (eBOSS 2.0\")", "2022 (DESI 1.5\")",
     "data/xcube/dh14_desi_sdss/top_forensics/5XMM_J130926.2p534131_spectra.npz"),
    ("J133628", "SDSS J133628.61+063933.7", "Total Turn-Off", 0.2813944, "2007 (SDSS 3.0\")", "2022 (DESI 1.5\")",
     "data/xcube/dh14_desi_sdss/top_forensics/1eRASS_J133628.5p063933_spectra.npz"),
]

# Load Yip et al. (2004) galaxy eigenspectra
hdul = fits.open(OUT / "templates/gal_eigenspec_Yip2004.fits")
YIP_W = np.asarray(hdul[1].data["WAVE"][0], dtype=float)
YIP_PCA = np.asarray(hdul[1].data["PCA"][0], dtype=float)  # shape (10, 3839)
if YIP_PCA.shape[0] != 10:
    YIP_PCA = YIP_PCA.T

# Load Boroson & Green (1992) optical Fe II template
fe_rows = []
for ln in (OUT / "templates/fe_optical.txt").read_text().splitlines():
    ln = ln.strip()
    if not ln or ln.startswith("#"):
        continue
    parts = ln.split()
    fe_rows.append((10.0 ** float(parts[0]), float(parts[1])))
fe_arr = np.array(fe_rows)
FE_W = fe_arr[:, 0]
FE_F = fe_arr[:, 1]
FE_F = np.maximum(FE_F, 0.0)
FE_F /= np.max(FE_F)
# Native log-lambda pixel spacing in km/s
FE_DLOG = np.median(np.diff(np.log10(FE_W)))
FE_PIX_KMS = FE_DLOG * math.log(10.0) * C_KMS

def broadened_fe(wave_rest, fwhm_kms):
    # Native BG92 template has FWHM ~ 900 km/s
    sig_kms = math.sqrt(max(100.0**2, (fwhm_kms / 2.35482)**2 - (900.0 / 2.35482)**2))
    sig_pix = sig_kms / FE_PIX_KMS
    sm = gaussian_filter1d(FE_F, sig_pix)
    return np.interp(wave_rest, FE_W, sm, left=0.0, right=0.0)

def cont_mask(wr):
    """True for continuum-only pixels (masking strong emission lines + broad wings)."""
    m = (wr >= 3650.0) & (wr <= 7050.0)
    excl = [
        (3700, 3760),   # [O II]
        (3840, 3910),   # [Ne III] + H8
        (4050, 4150),   # Hdelta
        (4270, 4410),   # Hgamma + [O III] 4363
        (4620, 5060),   # He II + Hbeta (broad+narrow) + [O III] 4959,5007
        (5830, 5930),   # He I + Na D
        (6260, 6820),   # [O I] + broad/narrow Halpha + [N II] + [S II]
    ]
    for a, b in excl:
        m &= ~((wr >= a) & (wr <= b))
    return m

def fit_joint_continuum(ws, fs, ivs, wd, fd, ivd, n_pca=5):
    """
    Joint two-epoch continuum fit:
      SDSS: H(w) + A_s * (w/5100)^alpha_s + B_s * FeII(w; fwhm_fe)
      DESI: f_ap * H(w) + A_d * (w/5100)^alpha_d + B_d * FeII(w; fwhm_fe)
    where H(w) = sum_{k=0..n_pca-1} c_k * Yip_k(w) is TIED across both epochs!
    Non-linear params: (f_ap, alpha_s, alpha_d, fwhm_fe).
    Linear params solved analytically via weighted least squares at every evaluation (variable projection)!
    """
    ms = cont_mask(ws) & (ivs > 0) & np.isfinite(fs)
    md = cont_mask(wd) & (ivd > 0) & np.isfinite(fd)
    ws_m, fs_m, ss_m = ws[ms], fs[ms], 1.0 / np.sqrt(ivs[ms])
    wd_m, fd_m, sd_m = wd[md], fd[md], 1.0 / np.sqrt(ivd[md])

    # Interpolate Yip PCA onto both grids once
    Ps_full = np.vstack([np.interp(ws, YIP_W, YIP_PCA[k], left=0.0, right=0.0) for k in range(n_pca)])
    Pd_full = np.vstack([np.interp(wd, YIP_W, YIP_PCA[k], left=0.0, right=0.0) for k in range(n_pca)])
    Ps = Ps_full[:, ms]
    Pd = Pd_full[:, md]

    # Normalize each PCA vector to unit RMS on SDSS grid for numerical stability
    pnorm = np.sqrt(np.mean(Ps**2, axis=1))
    Ps_full /= pnorm[:, None]
    Pd_full /= pnorm[:, None]
    Ps = Ps_full[:, ms]
    Pd = Pd_full[:, md]

    ns, nd = len(ws_m), len(wd_m)
    y_all = np.concatenate([fs_m, fd_m])
    w_all = np.concatenate([1.0 / ss_m, 1.0 / sd_m])

    def solve_linear(params):
        f_ap, alpha_s, alpha_d, fwhm_fe = params
        fe_s = broadened_fe(ws_m, fwhm_fe)
        fe_d = broadened_fe(wd_m, fwhm_fe)
        pl_s = (ws_m / 5100.0) ** alpha_s
        pl_d = (wd_m / 5100.0) ** alpha_d

        # Columns: [c_0..c_{n_pca-1}, A_s, B_s, A_d, B_d]
        X = np.zeros((ns + nd, n_pca + 4))
        X[:ns, :n_pca] = Ps.T
        X[ns:, :n_pca] = f_ap * Pd.T
        X[:ns, n_pca + 0] = pl_s
        X[:ns, n_pca + 1] = fe_s
        X[ns:, n_pca + 2] = pl_d
        X[ns:, n_pca + 3] = fe_d

        # Enforce non-negative A_s, B_s, A_d, B_d via bounded lsq? Quick check: clip negatives via scipy lsq_linear
        from scipy.optimize import lsq_linear
        lb = np.array([-np.inf] * n_pca + [0.0, 0.0, 0.0, 0.0])
        ub = np.array([np.inf] * (n_pca + 4))
        # First eigenspectrum (mean galaxy) must be >= 0 so host flux is positive
        lb[0] = 0.0
        sol = lsq_linear(X * w_all[:, None], y_all * w_all, bounds=(lb, ub))
        return sol.x, X @ sol.x

    def resid(params):
        _, pred = solve_linear(params)
        return (y_all - pred) * w_all

    # Multi-start over f_ap and slopes
    best = None
    for p0 in [
        [0.85, -1.5, -1.5, 3500.0],
        [0.65, -2.0, -1.0, 2500.0],
        [1.00, -1.0, -2.0, 5000.0],
    ]:
        r = least_squares(resid, p0, bounds=([0.35, -3.5, -3.5, 1200.0], [1.05, 1.0, 1.0, 10000.0]), max_nfev=250)
        if best is None or r.cost < best.cost:
            best = r

    f_ap, alpha_s, alpha_d, fwhm_fe = best.x
    lin, _ = solve_linear(best.x)
    c_host = lin[:n_pca]
    A_s, B_s, A_d, B_d = lin[n_pca:]

    # Evaluate full components on both spectra
    host_s = c_host @ Ps_full
    host_d = f_ap * (c_host @ Pd_full)
    pl_s = A_s * (ws / 5100.0) ** alpha_s
    pl_d = A_d * (wd / 5100.0) ** alpha_d
    fe_s = B_s * broadened_fe(ws, fwhm_fe)
    fe_d = B_d * broadened_fe(wd, fwhm_fe)

    tot_s = host_s + pl_s + fe_s
    tot_d = host_d + pl_d + fe_d
    chi2_red = float(np.sum(best.fun**2) / max(1, len(best.fun) - (n_pca + 8)))

    # Host fraction at 5100A
    m51s = (ws >= 5080) & (ws <= 5130)
    m51d = (wd >= 5080) & (wd <= 5130)
    fhost51_s = float(np.median(host_s[m51s]) / max(1e-6, np.median(tot_s[m51s])))
    fhost51_d = float(np.median(host_d[m51d]) / max(1e-6, np.median(tot_d[m51d])))

    return {
        "f_ap_host": round(float(f_ap), 3),
        "alpha_s": round(float(alpha_s), 3),
        "alpha_d": round(float(alpha_d), 3),
        "fwhm_fe_kms": round(float(fwhm_fe), 1),
        "A_s_5100": round(float(A_s), 3),
        "A_d_5100": round(float(A_d), 3),
        "B_s_fe": round(float(B_s), 3),
        "B_d_fe": round(float(B_d), 3),
        "fhost5100_sdss": round(fhost51_s, 3),
        "fhost5100_desi": round(fhost51_d, 3),
        "cont_chi2_red": round(chi2_red, 3),
        "host_s": host_s, "pl_s": pl_s, "fe_s": fe_s, "tot_s": tot_s,
        "host_d": host_d, "pl_d": pl_d, "fe_d": fe_d, "tot_d": tot_d,
    }

def gauss(w, a, mu, sig):
    return a * np.exp(-0.5 * ((w - mu) / sig) ** 2)

def fit_hbeta_region(wr, sub, iv, z, broad_mu_hint=4861.33, broad_sig_hint=40.0, allow_2g=False):
    """
    Fit Hbeta + [O III] 4959, 5007 on host+PL+FeII-subtracted spectrum (4680-5100 A rest).
    Strict FWHM=1200 km/s boundary:
      Narrow sigma_max = 1200 / 2.35482 / C * 4861.33 = 8.26 A
      Broad  sigma_min = 8.26 A (FWHM >= 1200 km/s), sigma_max = 135 A (~19,600 km/s)
    Also allows tiny residual linear baseline (b0 + b1*(w-4900)/200) to prevent continuum bias!
    """
    m = (wr >= 4680.0) & (wr <= 5100.0) & (iv > 1e-3) & np.isfinite(sub)
    w, y, sig = wr[m], sub[m], 1.0 / np.sqrt(iv[m])
    sig_split = 1200.0 / 2.35482 / C_KMS * 4861.33  # 8.26 A

    # Params: [dv_n, sig_n, a_o3_5007, a_hb_n, a_hb_b, dv_b, sig_b, b0, b1]
    def model(p):
        dv_n, sig_n, a_o3, a_hbn, a_hbb, dv_b, sig_b, b0, b1 = p
        fac_n = 1.0 + dv_n / C_KMS
        fac_b = 1.0 + dv_b / C_KMS
        s_o3 = sig_n * (5006.84 / 4861.33)
        s_49 = sig_n * (4958.91 / 4861.33)
        narrow = (gauss(w, a_o3, 5006.84 * fac_n, s_o3)
                  + gauss(w, a_o3 / 2.98, 4958.91 * fac_n, s_49)
                  + gauss(w, a_hbn, 4861.33 * fac_n, sig_n))
        broad = gauss(w, a_hbb, 4861.33 * fac_b, sig_b)
        base = b0 + b1 * (w - 4900.0) / 200.0
        return narrow + broad + base

    lb = [-400.0, 1.0,  0.0,   0.0,   0.0, -2500.0, sig_split, -3.0, -3.0]
    ub = [ 400.0, sig_split, 500.0, 200.0, 200.0,  2500.0, 130.0,     3.0,  3.0]
    p0 = [0.0, 3.0, max(1.0, float(np.max(y))), 1.0, 2.0, 0.0, max(sig_split + 5.0, min(80.0, broad_sig_hint)), 0.0, 0.0]

    sol = least_squares(lambda p: (y - model(p)) / sig, p0, bounds=(lb, ub), max_nfev=3000)
    p = sol.x
    # Compute fluxes (observed frame: multiply rest-frame integral by (1+z))
    flux_o3 = p[2] * (p[1] * 5006.84 / 4861.33) * math.sqrt(2 * math.pi) * (1.0 + z)
    flux_hbb = p[4] * p[6] * math.sqrt(2 * math.pi) * (1.0 + z)
    fwhm_hbb = 2.35482 * p[6] / 4861.33 * C_KMS
    fwhm_n = 2.35482 * p[1] / 4861.33 * C_KMS
    chi2_red = float(np.sum(sol.fun**2) / max(1, len(w) - len(p)))

    # Monte Carlo error estimation (80 realizations)
    rng = np.random.default_rng(42)
    mc_o3, mc_hbb, mc_fwhm = [], [], []
    for _ in range(80):
        yi = y + rng.normal(0.0, sig)
        si = least_squares(lambda q: (yi - model(q)) / sig, p, bounds=(lb, ub), max_nfev=800)
        q = si.x
        mc_o3.append(q[2] * (q[1] * 5006.84 / 4861.33) * math.sqrt(2 * math.pi) * (1.0 + z))
        mc_hbb.append(q[4] * q[6] * math.sqrt(2 * math.pi) * (1.0 + z))
        mc_fwhm.append(2.35482 * q[6] / 4861.33 * C_KMS)

    # Also compute no-broad-line chi2 for delta_chi2
    p0_nb = p.copy(); p0_nb[4] = 0.0
    ub_nb = ub.copy(); ub_nb[4] = 1e-9
    sol_nb = least_squares(lambda q: (y - model(q)) / sig, p0_nb, bounds=(lb, ub_nb), max_nfev=1500)
    dchi2 = float(np.sum(sol_nb.fun**2) - np.sum(sol.fun**2))

    # Full component curves for plotting
    dv_n, sig_n, a_o3, a_hbn, a_hbb, dv_b, sig_b, b0, b1 = p
    fac_n = 1.0 + dv_n / C_KMS
    fac_b = 1.0 + dv_b / C_KMS
    narrow_c = (gauss(w, a_o3, 5006.84 * fac_n, sig_n * 5006.84 / 4861.33)
                + gauss(w, a_o3 / 2.98, 4958.91 * fac_n, sig_n * 4958.91 / 4861.33)
                + gauss(w, a_hbn, 4861.33 * fac_n, sig_n))
    broad_c = gauss(w, a_hbb, 4861.33 * fac_b, sig_b)
    base_c = b0 + b1 * (w - 4900.0) / 200.0

    return {
        "flux_oiii_obs": round(float(flux_o3), 2),
        "err_oiii_obs": round(float(np.std(mc_o3)), 2),
        "flux_broad_obs": round(float(flux_hbb), 2),
        "err_broad_obs": round(float(np.std(mc_hbb)), 2),
        "fwhm_broad_kms": round(float(fwhm_hbb), 1),
        "err_fwhm_kms": round(float(np.std(mc_fwhm)), 1),
        "fwhm_narrow_kms": round(float(fwhm_n), 1),
        "dchi2_broad": round(dchi2, 1),
        "chi2_red": round(chi2_red, 3),
        "base_b0": round(float(b0), 3),
        "base_b1": round(float(b1), 3),
        "p": p.tolist(),
        "w": w, "y": y, "sig": sig, "narrow": narrow_c, "broad": broad_c, "base": base_c,
    }

def fit_halpha_region(wr, sub, iv, z, broad_sig_fixed=None, two_gauss=False):
    """
    Fit Halpha + [N II] 6548, 6584 + [S II] 6717, 6731 on host+PL+FeII-subtracted spectrum (6150-6900 A rest).
    Strict FWHM = 1200 km/s boundary:
      Narrow sigma_max = 1200 / 2.35482 / C * 6562.80 = 11.15 A
      Broad  sigma_min = 11.15 A (FWHM >= 1200 km/s)
    Also allows tiny residual linear baseline (b0 + b1*(w-6563)/300) so continuum-slope mismatch is explicitly tested!
    """
    m = (wr >= 6150.0) & (wr <= 6900.0) & (iv > 1e-3) & np.isfinite(sub)
    w, y, sig = wr[m], sub[m], 1.0 / np.sqrt(iv[m])
    sig_split = 1200.0 / 2.35482 / C_KMS * 6562.80  # 11.15 A

    if not two_gauss:
        # Params: [dv_n, sig_n, a_ha_n, a_n2_6584, a_s2_1, a_s2_2, a_ha_b, dv_b, sig_b, b0, b1]
        def model(p):
            dv_n, sig_n, a_han, a_n2, a_s1, a_s2, a_hab, dv_b, sig_b, b0, b1 = p
            fn = 1.0 + dv_n / C_KMS
            fb = 1.0 + dv_b / C_KMS
            narrow = (gauss(w, a_han, 6562.80 * fn, sig_n)
                      + gauss(w, a_n2, 6583.45 * fn, sig_n)
                      + gauss(w, a_n2 / 2.96, 6548.05 * fn, sig_n)
                      + gauss(w, a_s1, 6716.44 * fn, sig_n)
                      + gauss(w, a_s2, 6730.82 * fn, sig_n))
            broad = gauss(w, a_hab, 6562.80 * fb, sig_b)
            base = b0 + b1 * (w - 6562.80) / 300.0
            return narrow + broad + base

        s_lo = broad_sig_fixed * 0.999 if broad_sig_fixed else sig_split
        s_hi = broad_sig_fixed * 1.001 if broad_sig_fixed else 160.0
        s_init = broad_sig_fixed if broad_sig_fixed else 55.0

        lb = [-400.0, 1.0,  0.0,   0.0,   0.0,   0.0,   0.0, -2500.0, s_lo, -3.0, -3.0]
        ub = [ 400.0, sig_split, 500.0, 500.0, 200.0, 200.0, 250.0,  2500.0, s_hi,  3.0,  3.0]
        p0 = [0.0, 3.5, max(1.0, float(np.max(y)) * 0.5), 5.0, 2.0, 2.0, 3.0, 0.0, s_init, 0.0, 0.0]

        best = None
        for si in ([s_init] if broad_sig_fixed else [28.0, 65.0, 105.0]):
            pt = p0.copy(); pt[8] = si
            r = least_squares(lambda q: (y - model(q)) / sig, pt, bounds=(lb, ub), max_nfev=3000)
            if best is None or r.cost < best.cost:
                best = r
        sol = best
        p = sol.x
        flux_hab = p[6] * p[8] * math.sqrt(2 * math.pi) * (1.0 + z)
        fwhm_hab = 2.35482 * p[8] / 6562.80 * C_KMS
        fwhm_n = 2.35482 * p[1] / 6562.80 * C_KMS
        chi2_red = float(np.sum(sol.fun**2) / max(1, len(w) - len(p)))

        # Monte Carlo (80 realizations)
        rng = np.random.default_rng(123)
        mc_hab, mc_fwhm = [], []
        for _ in range(80):
            yi = y + rng.normal(0.0, sig)
            si = least_squares(lambda q: (yi - model(q)) / sig, p, bounds=(lb, ub), max_nfev=800)
            q = si.x
            mc_hab.append(q[6] * q[8] * math.sqrt(2 * math.pi) * (1.0 + z))
            mc_fwhm.append(2.35482 * q[8] / 6562.80 * C_KMS)

        # No-broad-line fit for delta_chi2
        p0_nb = p.copy(); p0_nb[6] = 0.0
        ub_nb = ub.copy(); ub_nb[6] = 1e-9
        sol_nb = least_squares(lambda q: (y - model(q)) / sig, p0_nb, bounds=(lb, ub_nb), max_nfev=1500)
        dchi2 = float(np.sum(sol_nb.fun**2) - np.sum(sol.fun**2))

        dv_n, sig_n, a_han, a_n2, a_s1, a_s2, a_hab, dv_b, sig_b, b0, b1 = p
        fn, fb = 1.0 + dv_n / C_KMS, 1.0 + dv_b / C_KMS
        narrow_c = (gauss(w, a_han, 6562.80 * fn, sig_n)
                    + gauss(w, a_n2, 6583.45 * fn, sig_n)
                    + gauss(w, a_n2 / 2.96, 6548.05 * fn, sig_n)
                    + gauss(w, a_s1, 6716.44 * fn, sig_n)
                    + gauss(w, a_s2, 6730.82 * fn, sig_n))
        broad_c = gauss(w, a_hab, 6562.80 * fb, sig_b)
        base_c = b0 + b1 * (w - 6562.80) / 300.0

        # Model-independent integrated wing flux in [6360-6520] U [6605-6700] U [6750-6830] (clean of narrow Ha/[NII]/[SII])
        mw = (((w >= 6380) & (w <= 6520)) | ((w >= 6605) & (w <= 6695)))
        dw = np.gradient(w)
        wing_flux_obs = float(np.sum((y[mw] - base_c[mw]) * dw[mw]) * (1.0 + z))
        wing_err_obs = float(np.sqrt(np.sum((sig[mw] * dw[mw]) ** 2)) * (1.0 + z))

        return {
            "flux_broad_obs": round(float(flux_hab), 2),
            "err_broad_obs": round(float(np.std(mc_hab)), 2),
            "fwhm_broad_kms": round(float(fwhm_hab), 1),
            "err_fwhm_kms": round(float(np.std(mc_fwhm)), 1),
            "fwhm_narrow_kms": round(float(fwhm_n), 1),
            "dchi2_broad": round(dchi2, 1),
            "chi2_red": round(chi2_red, 3),
            "wing_flux_obs": round(wing_flux_obs, 2),
            "wing_err_obs": round(wing_err_obs, 2),
            "wing_snr": round(wing_flux_obs / wing_err_obs, 2) if wing_err_obs > 0 else 0.0,
            "base_b0": round(float(b0), 3),
            "base_b1": round(float(b1), 3),
            "p": p.tolist(),
            "w": w, "y": y, "sig": sig, "narrow": narrow_c, "broad": broad_c, "base": base_c,
        }

def clagn_metrics(f_b, e_b, f_d, e_d):
    e_b = max(e_b, 1e-3)
    e_d = max(e_d, 1e-3)
    n_sig = (f_b - f_d) / math.sqrt(e_b**2 + e_d**2)
    f_sig_dim = f_d / e_d
    if f_d > 3.0 * e_d:
        R = f_b / f_d
        R_err = R * math.sqrt((e_b / max(f_b, 1e-3))**2 + (e_d / f_d)**2)
        R_str = f"{R:.2f} +/- {R_err:.2f}"
    else:
        R_lim = f_b / max(f_d, 3.0 * e_d)
        R = f_b / max(f_d, 1e-3)
        R_str = f">{R_lim:.1f} (3sig lim; raw {R:.1f}x)"
    return {
        "F_bright": round(f_b, 2), "err_bright": round(e_b, 2),
        "F_dim": round(f_d, 2), "err_dim": round(e_d, 2),
        "N_sigma": round(n_sig, 2),
        "F_sigma_dim": round(f_sig_dim, 2),
        "R_summary": R_str,
    }

def main():
    all_res = {}
    fig, axes = plt.subplots(3, 3, figsize=(16.5, 11.5), gridspec_kw={"width_ratios": [1.45, 1.0, 1.15]})
    plt.subplots_adjust(left=0.055, right=0.985, top=0.93, bottom=0.055, hspace=0.34, wspace=0.22)

    for row_i, (key, name, state, z, sdss_lbl, desi_lbl, npz_path) in enumerate(TARGETS):
        d = np.load(npz_path)
        ws, fs, ivs = d["sdss_w"] / (1.0 + z), d["sdss_f"], d["sdss_iv"]
        wd, fd, ivd = d["desi_w"] / (1.0 + z), d["desi_f"], d["desi_iv"]

        print(f"\n================ {key} ({name}, {state}, z={z:.5f}) ================")
        cont = fit_joint_continuum(ws, fs, ivs, wd, fd, ivd, n_pca=5)
        print(f"  Joint Continuum: f_ap_host={cont['f_ap_host']}, fhost5100(S/D)={cont['fhost5100_sdss']}/{cont['fhost5100_desi']}, "
              f"A5100(S/D)={cont['A_s_5100']}/{cont['A_d_5100']}, alpha(S/D)={cont['alpha_s']}/{cont['alpha_d']}, "
              f"FeII_FWHM={cont['fwhm_fe_kms']}, chi2_r={cont['cont_chi2_red']}")

        sub_s = fs - cont["tot_s"]
        sub_d = fd - cont["tot_d"]

        hb_s = fit_hbeta_region(ws, sub_s, ivs, z)
        hb_d = fit_hbeta_region(wd, sub_d, ivd, z)
        ha_s = fit_halpha_region(ws, sub_s, ivs, z)
        ha_d = fit_halpha_region(wd, sub_d, ivd, z)

        # Also test J133628 (and all 3) with bright-state broad FWHM fixed in dim state (and vice versa)
        is_turnon = (state == "Turn-On")
        bright_ha = ha_d if is_turnon else ha_s
        dim_ha = ha_s if is_turnon else ha_d
        bright_hb = hb_d if is_turnon else hb_s
        dim_hb = hb_s if is_turnon else hb_d

        # Fixed-width check in dim state
        bright_sig_A = bright_ha["p"][8]
        dim_ha_fixed = fit_halpha_region(ws if is_turnon else wd, sub_s if is_turnon else sub_d,
                                         ivs if is_turnon else ivd, z, broad_sig_fixed=bright_sig_A)

        # [O III] scale factor (SDSS / DESI from joint decomposition!)
        o3_ratio_s_over_d = hb_s["flux_oiii_obs"] / max(1e-3, hb_d["flux_oiii_obs"])

        # Raw unscaled metrics
        m_ha_raw = clagn_metrics(bright_ha["flux_broad_obs"], bright_ha["err_broad_obs"],
                                 dim_ha["flux_broad_obs"], dim_ha["err_broad_obs"])
        m_hb_raw = clagn_metrics(bright_hb["flux_broad_obs"], bright_hb["err_broad_obs"],
                                 dim_hb["flux_broad_obs"], dim_hb["err_broad_obs"])

        # [O III]-scaled metrics (scale DESI by o3_ratio_s_over_d)
        if is_turnon:
            m_ha_o3 = clagn_metrics(ha_d["flux_broad_obs"] * o3_ratio_s_over_d, ha_d["err_broad_obs"] * o3_ratio_s_over_d,
                                    ha_s["flux_broad_obs"], ha_s["err_broad_obs"])
            m_hb_o3 = clagn_metrics(hb_d["flux_broad_obs"] * o3_ratio_s_over_d, hb_d["err_broad_obs"] * o3_ratio_s_over_d,
                                    hb_s["flux_broad_obs"], hb_s["err_broad_obs"])
        else:
            m_ha_o3 = clagn_metrics(ha_s["flux_broad_obs"], ha_s["err_broad_obs"],
                                    ha_d["flux_broad_obs"] * o3_ratio_s_over_d, ha_d["err_broad_obs"] * o3_ratio_s_over_d)
            m_hb_o3 = clagn_metrics(hb_s["flux_broad_obs"], hb_s["err_broad_obs"],
                                    hb_d["flux_broad_obs"] * o3_ratio_s_over_d, hb_d["err_broad_obs"] * o3_ratio_s_over_d)

        # Broad-line Equivalent Widths (EW = F_broad_rest / F_cont, completely scale-independent!)
        c_ha_s = float(np.median(cont["tot_s"][(ws >= 6540) & (ws <= 6590)]))
        c_ha_d = float(np.median(cont["tot_d"][(wd >= 6540) & (wd <= 6590)]))
        c_hb_s = float(np.median(cont["tot_s"][(ws >= 4840) & (ws <= 4880)]))
        c_hb_d = float(np.median(cont["tot_d"][(wd >= 4840) & (wd <= 4880)]))
        ew_ha_s = round((ha_s["flux_broad_obs"] / (1 + z)) / max(1e-3, c_ha_s), 1)
        ew_ha_d = round((ha_d["flux_broad_obs"] / (1 + z)) / max(1e-3, c_ha_d), 1)
        ew_hb_s = round((hb_s["flux_broad_obs"] / (1 + z)) / max(1e-3, c_hb_s), 1)
        ew_hb_d = round((hb_d["flux_broad_obs"] / (1 + z)) / max(1e-3, c_hb_d), 1)

        # Flux ratio F(broad)/F([O III]) (also 100% scale-independent!)
        ha_o3_s = round(ha_s["flux_broad_obs"] / max(1e-3, hb_s["flux_oiii_obs"]), 3)
        ha_o3_d = round(ha_d["flux_broad_obs"] / max(1e-3, hb_d["flux_oiii_obs"]), 3)
        hb_o3_s = round(hb_s["flux_broad_obs"] / max(1e-3, hb_s["flux_oiii_obs"]), 3)
        hb_o3_d = round(hb_d["flux_broad_obs"] / max(1e-3, hb_d["flux_oiii_obs"]), 3)

        print(f"  [O III]5007 (raw obs): SDSS={hb_s['flux_oiii_obs']}+/-{hb_s['err_oiii_obs']}, DESI={hb_d['flux_oiii_obs']}+/-{hb_d['err_oiii_obs']} (S/D={o3_ratio_s_over_d:.3f})")
        print(f"  Hbeta RAW: {m_hb_raw}  |  EW(S->D)={ew_hb_s}->{ew_hb_d} A  |  Hb/[OIII]={hb_o3_s}->{hb_o3_d}")
        print(f"  Hbeta O3 : {m_hb_o3}")
        print(f"  Halpha RAW: {m_ha_raw}  |  FWHM(S/D)={ha_s['fwhm_broad_kms']}/{ha_d['fwhm_broad_kms']} km/s  |  EW(S->D)={ew_ha_s}->{ew_ha_d} A  |  Ha/[OIII]={ha_o3_s}->{ha_o3_d}")
        print(f"  Halpha O3 : {m_ha_o3}")
        print(f"  Halpha WINGS (model-indep): SDSS={ha_s['wing_flux_obs']}+/-{ha_s['wing_err_obs']} ({ha_s['wing_snr']}sig), DESI={ha_d['wing_flux_obs']}+/-{ha_d['wing_err_obs']} ({ha_d['wing_snr']}sig)")
        print(f"  Halpha dim-state FIXED bright FWHM ({bright_ha['fwhm_broad_kms']} km/s): F_dim={dim_ha_fixed['flux_broad_obs']}+/-{dim_ha_fixed['err_broad_obs']} (dchi2={dim_ha_fixed['dchi2_broad']})")

        # Strip numpy arrays before JSON dump
        def clean(d_):
            return {k: v for k, v in d_.items() if not isinstance(v, np.ndarray)}

        all_res[key] = {
            "name": name, "state": state, "z": z,
            "joint_continuum": clean(cont),
            "oiii_sdss_over_desi": round(float(o3_ratio_s_over_d), 3),
            "hb_sdss": clean(hb_s), "hb_desi": clean(hb_d),
            "ha_sdss": clean(ha_s), "ha_desi": clean(ha_d),
            "ha_dim_fixed_width": clean(dim_ha_fixed),
            "metrics_ha_raw": m_ha_raw, "metrics_ha_oiii_norm": m_ha_o3,
            "metrics_hb_raw": m_hb_raw, "metrics_hb_oiii_norm": m_hb_o3,
            "ew_rest_A": {"ha_sdss": ew_ha_s, "ha_desi": ew_ha_d, "hb_sdss": ew_hb_s, "hb_desi": ew_hb_d},
            "broad_over_oiii": {"ha_sdss": ha_o3_s, "ha_desi": ha_o3_d, "hb_sdss": hb_o3_s, "hb_desi": hb_o3_d},
        }

        # --- Plot Row ---
        # Col 0: Full joint continuum + host + AGN decomposition (unscaled raw spectra)
        ax0 = axes[row_i, 0]
        ms_p = (ws >= 3700) & (ws <= 7050)
        md_p = (wd >= 3700) & (wd <= 7050)
        ax0.plot(ws[ms_p], gaussian_filter1d(fs[ms_p], 1.5), color="#1f77b4", lw=0.9, alpha=0.85, label=f"{sdss_lbl}")
        ax0.plot(wd[md_p], gaussian_filter1d(fd[md_p], 2.0), color="#d62728", lw=0.9, alpha=0.85, label=f"{desi_lbl}")
        ax0.plot(ws[ms_p], cont["host_s"][ms_p], color="#555555", lw=1.0, ls="--", label=f"Tied Host (f_ap={cont['f_ap_host']:.2f})")
        ax0.plot(ws[ms_p], cont["tot_s"][ms_p], color="#084594", lw=1.0, ls=":")
        ax0.plot(wd[md_p], cont["tot_d"][md_p], color="#99000d", lw=1.0, ls=":")
        ax0.set_xlim(3700, 7050)
        ymax0 = float(np.percentile(np.concatenate([fs[ms_p], fd[md_p]]), 98.5)) * 1.35
        ax0.set_ylim(-2, ymax0)
        ax0.set_title(f"{name} ({state}, z={z:.4f}) — Raw Unscaled Joint Host+PL+FeII", fontsize=9.5, fontweight="bold")
        ax0.set_ylabel("F_λ (10⁻¹⁷ erg/s/cm²/Å)", fontsize=8.5)
        ax0.legend(fontsize=7.5, loc="upper right", framealpha=0.85)
        ax0.grid(alpha=0.2)

        # Col 1: Hbeta + [O III] continuum-subtracted + broad/narrow + residuals
        ax1 = axes[row_i, 1]
        ax1.axhline(0, color="gray", lw=0.7)
        ax1.plot(hb_s["w"], hb_s["y"], color="#1f77b4", lw=0.8, alpha=0.55)
        ax1.plot(hb_d["w"], hb_d["y"], color="#d62728", lw=0.8, alpha=0.55)
        ax1.plot(hb_s["w"], hb_s["broad"], color="#084594", lw=1.8, label=f"SDSS broad Hβ ({hb_s['flux_broad_obs']:.0f}±{hb_s['err_broad_obs']:.0f})")
        ax1.plot(hb_d["w"], hb_d["broad"], color="#99000d", lw=1.8, label=f"DESI broad Hβ ({hb_d['flux_broad_obs']:.0f}±{hb_d['err_broad_obs']:.0f})")
        # Residuals shifted to bottom
        res_s1 = hb_s["y"] - (hb_s["narrow"] + hb_s["broad"] + hb_s["base"])
        res_d1 = hb_d["y"] - (hb_d["narrow"] + hb_d["broad"] + hb_d["base"])
        ytop1 = max(float(np.percentile(hb_s["y"], 96)), float(np.percentile(hb_d["y"], 96)), 8.0) * 1.4
        off1 = -0.35 * ytop1
        ax1.axhline(off1, color="#cccccc", lw=0.6, ls="--")
        ax1.plot(hb_s["w"], res_s1 + off1, color="#1f77b4", lw=0.6, alpha=0.75)
        ax1.plot(hb_d["w"], res_d1 + off1, color="#d62728", lw=0.6, alpha=0.75)
        ax1.text(4690, off1 + 0.08 * ytop1, "Residuals", fontsize=7, color="#444")
        ax1.set_xlim(4680, 5060)
        ax1.set_ylim(off1 * 1.9, ytop1)
        ax1.set_title(f"Hβ+[OIII] | Nσ={m_hb_raw['N_sigma']:.1f} (raw), {m_hb_o3['N_sigma']:.1f} ([OIII])", fontsize=9, fontweight="bold")
        ax1.legend(fontsize=7.2, loc="upper left", framealpha=0.85)
        ax1.grid(alpha=0.2)

        # Col 2: Halpha + [N II] + [S II] continuum-subtracted + broad component + residuals
        ax2 = axes[row_i, 2]
        ax2.axhline(0, color="gray", lw=0.7)
        ax2.plot(ha_s["w"], ha_s["y"], color="#1f77b4", lw=0.8, alpha=0.55)
        ax2.plot(ha_d["w"], ha_d["y"], color="#d62728", lw=0.8, alpha=0.55)
        ax2.plot(ha_s["w"], ha_s["broad"], color="#084594", lw=1.8,
                 label=f"SDSS bHα ({ha_s['flux_broad_obs']:.0f}±{ha_s['err_broad_obs']:.0f}, {ha_s['fwhm_broad_kms']:.0f} km/s)")
        ax2.plot(ha_d["w"], ha_d["broad"], color="#99000d", lw=1.8,
                 label=f"DESI bHα ({ha_d['flux_broad_obs']:.0f}±{ha_d['err_broad_obs']:.0f}, {ha_d['fwhm_broad_kms']:.0f} km/s)")
        res_s2 = ha_s["y"] - (ha_s["narrow"] + ha_s["broad"] + ha_s["base"])
        res_d2 = ha_d["y"] - (ha_d["narrow"] + ha_d["broad"] + ha_d["base"])
        ytop2 = max(float(np.percentile(ha_s["y"], 97)), float(np.percentile(ha_d["y"], 97)), 12.0) * 1.45
        off2 = -0.35 * ytop2
        ax2.axhline(off2, color="#cccccc", lw=0.6, ls="--")
        ax2.plot(ha_s["w"], res_s2 + off2, color="#1f77b4", lw=0.6, alpha=0.75)
        ax2.plot(ha_d["w"], res_d2 + off2, color="#d62728", lw=0.6, alpha=0.75)
        ax2.text(6170, off2 + 0.08 * ytop2, "Residuals", fontsize=7, color="#444")
        ax2.set_xlim(6150, 6900)
        ax2.set_ylim(off2 * 1.9, ytop2)
        ax2.set_title(f"Hα+[NII]+[SII] | Nσ={m_ha_raw['N_sigma']:.1f} (raw), {m_ha_o3['N_sigma']:.1f} ([OIII])", fontsize=9, fontweight="bold")
        ax2.legend(fontsize=7.0, loc="upper left", framealpha=0.85)
        ax2.grid(alpha=0.2)

        if row_i == 2:
            ax0.set_xlabel("Rest Wavelength (Å)", fontsize=9)
            ax1.set_xlabel("Rest Wavelength (Å)", fontsize=9)
            ax2.set_xlabel("Rest Wavelength (Å)", fontsize=9)

    fig.suptitle("Paper #10 Referee Audit (Section 2): Joint Tied-Host + Power-Law + Boroson-Green Fe II Decomposition & Full Fit Residuals",
                 fontsize=12, fontweight="bold", y=0.975)
    fig_p = OUT / "fig_audit2_joint_decomp.png"
    fig.savefig(fig_p, dpi=180)
    plt.close(fig)

    (OUT / "joint_spectral_decomp.json").write_text(json.dumps(all_res, indent=2))
    print(f"\nSaved {OUT / 'joint_spectral_decomp.json'} and {fig_p}")

if __name__ == "__main__":
    main()
