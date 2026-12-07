#!/usr/bin/env python3
"""
brus.py (v5)  -  size-dependent bandgap of beta-Ag2Te quantum dots

Hyperbolic (Kane) Brus model with ALL model inputs from our own HSE06+SOC
calculations, compared with the measured sizing data of Wang et al. 2024
(Nat. Photonics 18, 236; Fig. 1m) and their empirical (Aubert-form) curve.

Usage:
  python3 brus.py --electron electron_mass_results.dat \
                  --hole hole_mass_results.dat --wang wang_fig1m
    --electron / --hole : outputs of carrier_mass.py
    --wang              : folder with the WebPlotDigitizer csv files, any names
                          (one file per measured point; rows: centre, right end
                          of x bar, left end of x bar, top of y bar, bottom of y bar;
                          'x;y' with decimal comma or 'x,y' with decimal point)

Main model ("main"):
  E_QD = Eg + Ee + Eh - 1.786 e^2/(4 pi eps0 eps_inf R)
  Eg   = direct gap at Gamma (0.178 eV)
  Ee, Eh: hyperbolic (two-band Kane, E0 = Eg):  E(1 + E/E0) = hbar^2 pi^2/(2 m R^2)
          with the Kane masses of carrier_mass.py (same E0, same k window)
  eps_inf = 15.6 (QD value from scissor_kk.py, see below)

Outputs: tables on screen, brus_main_eV.png, brus_main_nm.png,
         brus_compare_eV.png, brus_compare_nm.png,
         brus_main_curve.dat  (d, E_QD of the main model and its uncertainty band;
                               read by scissor_kk.py --ens-curve)
"""
import sys
import glob
import argparse
import itertools
import numpy as np

# ================= constants =================
HB   = 3.80998    # hbar^2 / (2 m0)                [eV * A^2]
E2   = 14.39964   # e^2 / (4 pi eps0)              [eV * A]
COUL = 1.786      # Coulomb prefactor for a sphere (Kayanuma, PRB 38, 9797 (1988))
HC   = 1239.84    # E [eV] * lambda [nm]

# ================= in-house inputs (HSE06+SOC+D3, band POSCAR) =================
EG = {"direct": 0.178,      # direct gap at Gamma (CB 7.2700 - VB 7.0919 eV, band run)
      "indirect": 0.1286}   # smallest gap on the band path (VB max on B-Gamma, CB Gamma)
MH_VBM = 2.48               # hole at the path VBM (0,0,1/3), parabolic, mass_avg.py
                            #   (only used by the indirect comparison variant)
EPS_INF     = 15.6          # QD eps_inf: scissor_kk.py, target 0.801 eV, mean of
EPS_RANGE   = (15.1, 16.2)  #   cut (15.08) and tail (16.16) variants

# ================= ICFO sizing curve (Aubert et al. form) =================
# parameters fitted by Wang et al. 2024 to their own data (comparison only)
A_E0, A_D0     = 0.53, 10.0      # bulk-gap limit [eV], exciton Bohr diameter [nm]
A_EPS, A_ALPHA = 16.0, 0.7
RY, A0_NM      = 13.6057, 0.0529177


# ================= readers =================
def read_mass(fname):
    """harmonic-mean and leave-one-out masses from carrier_mass.py"""
    out = {}
    for line in open(fname):
        if line.startswith("# harmonic mean:") or line.startswith("# leave-one-out:"):
            p = line.split(":", 1)[1].replace("=", " ").split()
            for key, val in zip(p[0::2], p[1::2]):
                out[key] = float(val)
    need = ["m_par", "m_Kane", "m_Kane_min", "m_Kane_max"]
    if not all(k in out for k in need):
        sys.exit(f"{fname}: missing harmonic-mean / leave-one-out lines (run carrier_mass.py)")
    return out


def parse_xy(line):
    """one WebPlotDigitizer row: 'x;y' (decimal comma) or 'x,y' (decimal point)"""
    line = line.strip().lstrip("\ufeff")
    if ";" in line:
        x, y = line.split(";")
        return float(x.replace(",", ".")), float(y.replace(",", "."))
    x, y = line.split(",")
    return float(x), float(y)


def read_wang(folder):
    """one csv file per measured point -> arrays sorted by diameter"""
    import os
    if not os.path.isdir(folder):
        sys.exit(f"folder not found: {folder}  (current folder: {os.getcwd()})")
    files = sorted(f for f in glob.glob(os.path.join(folder, "*"))
                   if f.lower().endswith(".csv"))
    if not files:
        sys.exit(f"no .csv file in {folder}; it contains: {os.listdir(folder)}")
    pts = []
    for f in files:
        rows = [parse_xy(l) for l in open(f, encoding="utf-8-sig") if l.strip()]
        if len(rows) != 5:
            sys.exit(f"{f}: expected 5 rows (centre, right, left, top, bottom), found {len(rows)}")
        (xc, yc), (xr, _), (xl, _), (_, yt), (_, yb) = rows
        pts.append((xc, xc - xl, xr - xc, yc, yc - yb, yt - yc, os.path.basename(f)))
    pts.sort()
    a = np.array([p[:6] for p in pts])
    print("measured points read from: " + ", ".join(p[6] for p in pts))
    return dict(d=a[:, 0], dl=a[:, 1], dr=a[:, 2], E=a[:, 3], Elo=a[:, 4], Ehi=a[:, 5],
                files=[p[6] for p in pts])


# ================= model =================
def conf(m, R):
    """parabolic confinement energy hbar^2 pi^2 / (2 m R^2) [eV]; R in A"""
    return HB * np.pi**2 / (m * R**2)


def kane(C, E0):
    """solve E (1 + E/E0) = C for E (positive root)"""
    return 0.5 * E0 * (np.sqrt(1.0 + 4.0 * C / E0) - 1.0)


def brus(d_nm, me, mh, gap="direct", e_hyp=True, h_hyp=True, coul=True, eps=EPS_INF):
    Eg = EG[gap]
    R = 5.0 * np.asarray(d_nm, dtype=float)      # radius [A]
    Ce, Ch = conf(me, R), conf(mh, R)
    Ee = kane(Ce, Eg) if e_hyp else Ce
    Eh = kane(Ch, Eg) if h_hyp else Ch
    E = Eg + Ee + Eh
    if coul:
        E = E - COUL * E2 / (eps * R)
    return E


def aubert(d_nm):
    C = 8 * A_E0 * A_ALPHA * np.pi**2 * RY * A0_NM / (A_EPS * A_D0)
    u = np.exp(-np.asarray(d_nm, dtype=float) / A_D0)
    return 0.5 * (A_E0 + np.sqrt(A_E0**2 + C * u / (1 - u)**2))


DGRID = np.linspace(1.5, 12.0, 20001)
def d_for(E_target, f):
    E = f(DGRID)
    return float(np.interp(E_target, E[::-1], DGRID[::-1]))


def main():
    ap = argparse.ArgumentParser(usage=__doc__)
    ap.add_argument("--electron", required=True)
    ap.add_argument("--hole", required=True)
    ap.add_argument("--wang", required=True)
    if len(sys.argv) < 2:
        print(__doc__); sys.exit(0)
    a = ap.parse_args()

    el, ho, W = read_mass(a.electron), read_mass(a.hole), read_wang(a.wang)
    me, mh = el["m_Kane"], ho["m_Kane"]
    ME_RANGE = (el["m_Kane_min"], el["m_Kane_max"])
    MH_RANGE = (ho["m_Kane_min"], ho["m_Kane_max"])

    # ---------- models ----------
    main_f = lambda d: brus(d, me, mh)
    MODELS = [  # (short, long label, function, line style)
        ("Aubert",  "Wang 2024 empirical fit (Aubert form)", aubert, "k--"),
        ("main",    "main: hyp e+h, direct gap, Coulomb",    main_f, "C3-"),
        ("main-noC","hyp e+h, direct gap, no Coulomb",       lambda d: brus(d, me, mh, coul=False), "C3:"),
        ("hyp-e",   "hyp e, parabolic h (Gamma), direct, Coulomb",
                    lambda d: brus(d, me, ho["m_par"], h_hyp=False), "C0-"),
        ("ind",     "hyp e, parabolic h (VBM), indirect gap, Coulomb",
                    lambda d: brus(d, me, MH_VBM, gap="indirect", h_hyp=False), "C2-"),
        ("par",     "parabolic e+h (parabolic-fit masses), direct, Coulomb",
                    lambda d: brus(d, el["m_par"], ho["m_par"], e_hyp=False, h_hyp=False), "C4--"),
    ]
    S = [m[0] for m in MODELS]

    # ---------- table 0: inputs ----------
    print("\nTABLE 0  Model inputs and where they come from")
    print("  Eg (direct, Gamma)   = %.4f eV     band run (HSE06+SOC)" % EG["direct"])
    print("  Eg (path, indirect)  = %.4f eV     band run (indirect variant only)" % EG["indirect"])
    print("  m_e Kane             = %.4f m0     %s  (leave-one-out %.4f ... %.4f)"
          % (me, a.electron, *ME_RANGE))
    print("  m_h Kane             = %.4f m0     %s  (leave-one-out %.4f ... %.4f)"
          % (mh, a.hole, *MH_RANGE))
    print("  m_e, m_h parabolic   = %.4f, %.4f m0  (comparison variants only)" % (el["m_par"], ho["m_par"]))
    print("  m_h VBM (parabolic)  = %.2f m0       mass_avg.py (indirect variant only)" % MH_VBM)
    print("  eps_inf (QD)         = %.1f  (range %.1f ... %.1f)   scissor_kk.py, 0.801 eV target"
          % (EPS_INF, *EPS_RANGE))
    print("  Coulomb prefactor    = %.3f          Kayanuma 1988 (number from the integral)" % COUL)
    print("  measured points      = %d files in %s (Wang 2024 Fig. 1m, WebPlotDigitizer)"
          % (len(W["d"]), a.wang))
    print("\n  model labels:")
    for s, lab, _, _ in MODELS:
        print("    %-9s %s" % (s, lab))

    # ---------- table 1 ----------
    ds = np.arange(2.0, 8.01, 0.5)
    print("\nTABLE 1  First-exciton wavelength [nm] vs QD diameter")
    print("  d[nm]" + "".join("%10s" % s for s in S))
    for d in ds:
        print("  %5.1f" % d + "".join("%10.0f" % (HC / f(d)) for _, _, f, _ in MODELS))

    # ---------- table 2: uncertainty of the main model ----------
    E1550 = HC / 1550.0
    d0 = d_for(E1550, main_f)
    def env(fun_list, x):
        Es = np.array([f(x) for f in fun_list]); return Es.min(0), Es.max(0)
    sets = {
        "m_e only":  [lambda d, m=m: brus(d, m, mh) for m in ME_RANGE],
        "m_h only":  [lambda d, m=m: brus(d, me, m) for m in MH_RANGE],
        "eps only":  [lambda d, e=e: brus(d, me, mh, eps=e) for e in EPS_RANGE],
        "all":       [lambda d, m1=m1, m2=m2, e=e: brus(d, m1, m2, eps=e)
                      for m1, m2, e in itertools.product(ME_RANGE, MH_RANGE, EPS_RANGE)],
    }
    print("\nTABLE 2  Uncertainty of the main model (inputs varied over their ranges)")
    print("  source       gap at d=%.2f nm [eV]     d(1550 nm) [nm]" % d0)
    for k, fl in sets.items():
        lo, hi = env(fl, d0)
        dlist = [d_for(E1550, f) for f in fl]
        print("  %-10s  %.3f ... %.3f  (%+.3f/%+.3f)   %.2f ... %.2f"
              % (k, lo, hi, lo - E1550, hi - E1550, min(dlist), max(dlist)))
    band_lo = lambda x: env(sets["all"], x)[0]
    band_hi = lambda x: env(sets["all"], x)[1]

    # ---------- table 3 ----------
    print("\nTABLE 3  QD diameter for a first exciton at 1550 nm (%.3f eV)" % E1550)
    for s, lab, f, _ in MODELS:
        print("  %-9s d = %.2f nm" % (s, d_for(E1550, f)))

    # ---------- tables 4-5 ----------
    dm, Em = W["d"], W["E"]
    sx, sy = 0.5 * (W["dl"] + W["dr"]), 0.5 * (W["Elo"] + W["Ehi"])
    print("\nTABLE 4  Measured (Wang 2024 Fig. 1m) vs models [eV]")
    print("  d[nm]  -dx   +dx    E_meas  -dE   +dE " + "".join("%9s" % s for s in S))
    for i in range(len(dm)):
        print("  %5.2f %5.2f %5.2f  %6.3f %5.3f %5.3f" % (dm[i], W["dl"][i], W["dr"][i],
              Em[i], W["Elo"][i], W["Ehi"][i])
              + "".join("%9.3f" % f(dm[i]) for _, _, f, _ in MODELS))

    print("\nTABLE 5  Model minus measured [eV]; chi2/N uses x and y error bars")
    print("  d[nm] " + "".join("%9s" % s for s in S))
    for i in range(len(dm)):
        print("  %5.2f " % dm[i] + "".join("%+9.3f" % (f(dm[i]) - Em[i]) for _, _, f, _ in MODELS))
    rows = {"mean": [], "RMS": [], "chi2/N": []}
    for _, _, f, _ in MODELS:
        r = f(dm) - Em
        slope = (f(dm + 0.01) - f(dm - 0.01)) / 0.02            # dE/dd of the model
        sig2 = sy**2 + (slope * sx)**2                          # effective variance
        rows["mean"].append(np.mean(r)); rows["RMS"].append(np.sqrt(np.mean(r**2)))
        rows["chi2/N"].append(np.mean(r**2 / sig2))
    print("  mean  " + "".join("%+9.3f" % v for v in rows["mean"]))
    print("  RMS   " + "".join("%9.3f" % v for v in rows["RMS"]))
    print("  chi2/N" + "".join("%9.2f" % v for v in rows["chi2/N"]))

    # ---------- table 6: hole model ----------
    print("\nTABLE 6  Hole model (hyp electron, direct gap, Coulomb, eps %.1f)" % EPS_INF)
    print("  hole term                          m_h[m0]  E_h at d(1550) [eV]  d(1550) [nm]  RMS [eV]")
    for lab, m, hyp in (("Kane, Gamma (main)", mh, True),
                        ("parabolic, Gamma", ho["m_par"], False),
                        ("parabolic, VBM (inconsistent*)", MH_VBM, False)):
        f = lambda d, m=m, hyp=hyp: brus(d, me, m, h_hyp=hyp)
        dd = d_for(E1550, f); Ch = conf(m, 5 * dd)
        Eh = kane(Ch, EG["direct"]) if hyp else Ch
        print("  %-33s %7.3f  %12.3f        %8.2f     %7.3f"
              % (lab, m, Eh, dd, np.sqrt(np.mean((f(dm) - Em)**2))))
    print("  * Gamma gap combined with the VBM mass; shown only as a bound")

    # ---------- table 7: scissor targets ----------
    print("\nTABLE 7  Main-model QD gaps (targets for scissor_kk.py)")
    print("  d[nm]   E_QD[eV]  band[eV]")
    for d in (2.5, 3.0, 3.5, d0, 4.5, 5.0, 6.0, 7.0):
        print("  %5.2f   %7.3f   %.3f ... %.3f" % (d, main_f(d), band_lo(d), band_hi(d)))
    t = [main_f(3.5), main_f(d0), main_f(4.5)]
    print("  command for the next step:")
    print("  python3 scissor_kk.py vasprun.xml --egap-dft %.3f --target %.3f %.3f %.3f"
          % (EG["direct"], *t))

    # ---------- main-model curve for the size-ensemble step ----------
    dc = np.round(np.arange(1.5, 10.0001, 0.01), 2)
    np.savetxt("brus_main_curve.dat",
               np.column_stack([dc, main_f(dc), band_lo(dc), band_hi(dc)]), fmt="%8.2f %10.5f %10.5f %10.5f",
               header=("d[nm] E_QD[eV] E_low[eV] E_high[eV]   brus.py v5 main model: hyp e+h, direct "
                       "gap %.4f eV, Coulomb, m_e %.4f, m_h %.4f, eps_inf %.1f; band = m_e, m_h "
                       "leave-one-out and eps_inf %.1f-%.1f" % (EG["direct"], me, mh, EPS_INF, *EPS_RANGE)))
    print("  written: brus_main_curve.dat  (for scissor_kk.py --ens-curve)")

    # ---------- table 8: size dispersion of the measured samples ----------
    print("\nTABLE 8  Size dispersion of the measured samples (Wang 2024 Fig. 1m x error bars)")
    print("  d[nm]   sigma_d[nm]   sigma_d/d")
    for i in range(len(dm)):
        print("  %5.2f     %5.2f        %5.3f" % (dm[i], sx[i], sx[i] / dm[i]))
    i0 = int(np.argmin(np.abs(dm - d0)))
    rel = sx[i0] / dm[i0]
    print("  sample closest to d(1550) = %.2f nm: d = %.2f nm, sigma_d/d = %.3f" % (d0, dm[i0], rel))
    print("  command for the size-ensemble step (same sigma_d/d for all mean sizes):")
    print("  python3 scissor_kk.py vasprun.xml --egap-dft %.3f --ens-curve brus_main_curve.dat "
          "--ens-mean 3.50 %.2f 4.50 --ens-rel %.3f" % (EG["direct"], d0, rel))

    # ---------- plots ----------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("\nmatplotlib not found, plots skipped"); return
    x = np.linspace(2.0, 8.0, 400)

    def data(ax, unit):
        if unit == "eV":
            ax.errorbar(dm, Em, xerr=[W["dl"], W["dr"]], yerr=[W["Elo"], W["Ehi"]],
                        fmt="ks", ms=5, capsize=3, zorder=5, label="measured (Wang 2024, Fig. 1m)")
        else:
            y = HC / Em
            yerr = [y - HC / (Em + W["Ehi"]), HC / (Em - W["Elo"]) - y]
            ax.errorbar(dm, y, xerr=[W["dl"], W["dr"]], yerr=yerr,
                        fmt="ks", ms=5, capsize=3, zorder=5, label="measured (Wang 2024, Fig. 1m)")

    def finish(ax, unit, fname):
        if unit == "eV":
            ax.axhline(E1550, color="gray", lw=0.8, ls=":")
            ax.set_ylim(0.3, 1.6); ax.set_ylabel("first exciton / QD gap [eV]")
        else:
            ax.axhline(1550, color="gray", lw=0.8, ls=":")
            ax.set_ylim(800, 3000); ax.set_ylabel("first exciton wavelength [nm]")
        ax.set_xlim(2, 8); ax.set_xlabel("QD diameter [nm]")
        ax.legend(fontsize=7.5, loc="upper right" if unit == "eV" else "upper left")
        plt.tight_layout(); plt.savefig(fname, dpi=200); plt.close()
        print("plot saved: " + fname)

    conv = {"eV": lambda E: E, "nm": lambda E: HC / E}
    for unit in ("eV", "nm"):
        c = conv[unit]
        fig, ax = plt.subplots(figsize=(7, 5))
        ax.fill_between(x, c(band_lo(x)), c(band_hi(x)), color="C3", alpha=0.18, lw=0,
                        label="main-model uncertainty (m_e, m_h leave-one-out; eps_inf %.1f-%.1f)"
                        % EPS_RANGE)
        ax.plot(x, c(main_f(x)), "C3-", lw=2, label=MODELS[1][1])
        ax.plot(x, c(aubert(x)), "k--", lw=1, label=MODELS[0][1])
        data(ax, unit)
        finish(ax, unit, "brus_main_%s.png" % unit)

        fig, ax = plt.subplots(figsize=(7, 5))
        for s, lab, f, st in MODELS:
            ax.plot(x, c(f(x)), st, lw=1.5, label=lab)
        data(ax, unit)
        finish(ax, unit, "brus_compare_%s.png" % unit)


if __name__ == "__main__":
    main()
