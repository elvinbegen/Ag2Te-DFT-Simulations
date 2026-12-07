#!/usr/bin/env python3
"""
carrier_mass.py  -  electron or hole effective mass at a k-point from
                    band-structure data (parabolic and hyperbolic/Kane fits,
                    harmonic mean, leave-one-out range)
                    (replaces hole_mass.py; identical method for both carriers)

Input  : the two files written by bandplot.py
           band_structure_data.dat   (k-dist [1/A], kx ky kz, bands: E-VBM [eV])
           band_structure_ticks.dat  (k-dist  label)
Usage  : python3 carrier_mass.py band_structure_data.dat band_structure_ticks.dat --carrier hole
         python3 carrier_mass.py band_structure_data.dat band_structure_ticks.dat --carrier electron
         options: --carrier hole|electron   (default hole)
                  --kmax 0.17   fit window |k - k0| <= kmax [1/A]   (QD: k ~ pi/R)
                  --e0 0.178    Kane E0 [eV] (= direct gap, same E0 as the
                                hyperbolic Brus model)
                  --point GAMMA centre label in the ticks file
                  --use Z,Y_2   force the directions used in the mean
                                (default: automatic, see below)

Method
  For every path segment that starts or ends at --point:
    hole    : VB (highest band with max <= VBM),  dE(k) = E_VB(k0) - E_VB(k)
    electron: CB (next band above the VB),       dE(k) = E_CB(k) - E_CB(k0)
  dE > 0 means the carrier energy goes up. Only points with
  0 < |k-k0| <= kmax are fitted.

    parabolic : dE              = C k^2 / m          C = hbar^2/(2 m0) = 3.80998 eV A^2
    Kane      : dE (1 + dE/E0)  = C k^2 / m          (hyperbolic band, E0 fixed)

  Both are linear in 1/m, so they are least-squares fits through the origin.

  A direction is USED in the mean only if dE rises monotonically inside the
  window and the fitted mass is positive. Other directions (saddle point)
  give a negative or ill-defined mass and are listed as EXCLUDED.

  Mean over the used directions (spherical QD ground state):
      1/m_mean = (1/m_1 + ... + 1/m_n) / n      (harmonic mean)
  Uncertainty: leave-one-out harmonic means (each used direction dropped once).

Outputs: <carrier>_mass_results.dat, <carrier>_mass_fit.png
"""
import sys
import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C = 3.80998  # hbar^2 / (2 m0) in eV A^2


def read_ticks(fname):
    ticks = []
    for line in open(fname):
        p = line.split()
        if len(p) >= 2:
            ticks.append((float(p[0]), p[1]))
    return ticks


def nice(label):
    return {"GAMMA": "Γ"}.get(label, label.replace("_", ""))


def fit_mass(q, dE, e0, kind):
    """least-squares through the origin; returns mass [m0] and rms [meV]"""
    x = q**2
    y = dE if kind == "par" else dE * (1.0 + dE / e0)
    s = (x @ y) / (x @ x)            # = C/m
    m = C / s if s != 0 else np.nan
    model = s * x if kind == "par" else 0.5*e0*(np.sqrt(np.clip(1 + 4*s*x/e0, 0, None)) - 1)
    rms = 1000*np.sqrt(np.mean((model - dE)**2))
    return m, rms


def kane_curve(q, m, e0):
    return 0.5*e0*(np.sqrt(1 + 4*C*q**2/(m*e0)) - 1)


def main():
    ap = argparse.ArgumentParser(usage=__doc__)
    ap.add_argument("data")
    ap.add_argument("ticks")
    ap.add_argument("--kmax", type=float, default=0.17)
    ap.add_argument("--e0", type=float, default=0.178)
    ap.add_argument("--point", default="GAMMA")
    ap.add_argument("--use", default=None)
    ap.add_argument("--carrier", choices=["hole", "electron"], default="hole")
    if len(sys.argv) < 3:
        print(__doc__); sys.exit(0)
    a = ap.parse_args()

    d = np.loadtxt(a.data)
    k, E = d[:, 0], d[:, 4:]
    ivb = np.where(E.max(axis=0) <= 1e-3)[0][-1]       # highest band with max <= VBM
    ib = ivb if a.carrier == "hole" else ivb + 1        # band used
    sgn = 1.0 if a.carrier == "hole" else -1.0          # dE = sgn*(E(k0) - E(k))
    ticks = read_ticks(a.ticks)
    bname = "VB" if a.carrier == "hole" else "CB"

    print(f"carrier = {a.carrier}: {bname} = band column {ib+1} (bands counted from 1)")
    print(f"fit window: 0 < |k-k0| <= {a.kmax} 1/A,  Kane E0 = {a.e0} eV\n")

    force = [s.strip() for s in a.use.split(",")] if a.use else None
    rows = []
    for (ka, la), (kb, lb) in zip(ticks[:-1], ticks[1:]):
        if a.point not in (la, lb):
            continue
        k0, other = (ka, lb) if la == a.point else (kb, la)
        sel = (k >= min(ka, kb) - 1e-6) & (k <= max(ka, kb) + 1e-6)
        i0 = np.argmin(np.abs(k - k0))
        q_all = np.abs(k[sel] - k0)
        dE_all = sgn * (E[i0, ib] - E[sel, ib])
        o = np.argsort(q_all); q_all, dE_all = q_all[o], dE_all[o]
        w = (q_all > 1e-6) & (q_all <= a.kmax + 1e-6)
        q, dE = q_all[w], dE_all[w]
        name = f"{nice(a.point)}-{nice(other)}"
        if len(q) < 2:
            print(f"{name}: fewer than 2 points in the window, skipped"); continue
        mp, rp = fit_mass(q, dE, a.e0, "par")
        mk, rk = fit_mass(q, dE, a.e0, "kane")
        down = np.all(np.diff(dE) > 0)
        if force is not None:
            used = other in force or nice(other) in force
            reason = "forced by --use" if used else "not in --use"
        elif not down:
            used, reason = False, f"{bname} energy not rising monotonically for the carrier (saddle)"
        elif mp <= 0 or mk <= 0:
            used, reason = False, "negative mass"
        else:
            used, reason = True, "carrier energy rises monotonically"
        rows.append(dict(name=name, n=len(q), qmax=q.max(), mp=mp, rp=rp, mk=mk, rk=rk,
                         used=used, reason=reason, q_all=q_all, dE_all=dE_all, q=q, dE=dE))

    print(f"{'direction':<10}{'npts':>5}{'k_max':>8}{'m_par':>9}{'rms':>7}{'m_Kane':>9}{'rms':>7}   status")
    print(f"{'':<10}{'':>5}{'[1/A]':>8}{'[m0]':>9}{'[meV]':>7}{'[m0]':>9}{'[meV]':>7}")
    for r in rows:
        st = "USED" if r["used"] else "EXCLUDED"
        print(f"{r['name']:<10}{r['n']:>5}{r['qmax']:>8.3f}{r['mp']:>9.3f}{r['rp']:>7.1f}"
              f"{r['mk']:>9.3f}{r['rk']:>7.1f}   {st}: {r['reason']}")

    used = [r for r in rows if r["used"]]
    hm = lambda ms: len(ms) / np.sum(1.0/np.array(ms))
    if used:
        mp_h = hm([r["mp"] for r in used]); mk_h = hm([r["mk"] for r in used])
        print(f"\nharmonic mean over {len(used)} direction(s) "
              f"({', '.join(r['name'] for r in used)}):")
        lab = "m_h" if a.carrier == "hole" else "m_e"
        print(f"  {lab} parabolic = {mp_h:.4f} m0")
        print(f"  {lab} Kane      = {mk_h:.4f} m0   (E0 = {a.e0} eV)")
        if len(used) > 1:
            loo_p = [hm([r["mp"] for r in used if r is not x]) for x in used]
            loo_k = [hm([r["mk"] for r in used if r is not x]) for x in used]
        else:
            loo_p = loo_k = [mp_h]
        print(f"  leave-one-out range: parabolic {min(loo_p):.4f} ... {max(loo_p):.4f} m0,"
              f"  Kane {min(loo_k):.4f} ... {max(loo_k):.4f} m0")
    else:
        mp_h = mk_h = np.nan
        loo_p = loo_k = [np.nan]
        print("\nno direction passed the test; use --use to choose directions")

    out = f"{a.carrier}_mass_results.dat"
    with open(out, "w") as f:
        f.write(f"# carrier_mass.py  carrier={a.carrier}  point={a.point}  kmax={a.kmax} 1/A  "
                f"E0={a.e0} eV  band column={ib+1}\n")
        f.write("# direction npts kmax[1/A] m_par[m0] rms_par[meV] m_Kane[m0] rms_Kane[meV] used\n")
        for r in rows:
            f.write(f"{r['name']:<10} {r['n']:3d} {r['qmax']:.4f} {r['mp']:9.4f} {r['rp']:6.2f} "
                    f"{r['mk']:9.4f} {r['rk']:6.2f} {int(r['used'])}\n")
        f.write(f"# harmonic mean: m_par = {mp_h:.4f}  m_Kane = {mk_h:.4f}\n")
        f.write(f"# leave-one-out: m_par_min = {min(loo_p):.4f}  m_par_max = {max(loo_p):.4f}  "
                f"m_Kane_min = {min(loo_k):.4f}  m_Kane_max = {max(loo_k):.4f}\n")

    n = len(rows)
    fig, axs = plt.subplots(1, n, figsize=(3.6*n, 3.4), sharey=True, squeeze=False)
    for ax, r in zip(axs[0], rows):
        show = r["q_all"] <= 2.2*a.kmax
        ax.axvspan(0, a.kmax, color="0.92", zorder=0)
        ax.plot(r["q_all"][show], 1000*r["dE_all"][show], "o", color="0.55", ms=4, label="DFT path")
        ax.plot(r["q"], 1000*r["dE"], "o", color="k", ms=5, label="fitted points")
        qq = np.linspace(0, 2.2*a.kmax, 200)
        if r["mp"] > 0:
            ax.plot(qq, 1000*C*qq**2/r["mp"], "--", color="#185FA5", label=f"parabolic {r['mp']:.2f}")
        if r["mk"] > 0:
            ax.plot(qq, 1000*kane_curve(qq, r["mk"], a.e0), "-", color="#993C1D", label=f"Kane {r['mk']:.2f}")
        ax.axhline(0, color="0.6", lw=0.6)
        ax.set_title(f"{r['name']}  ({'used' if r['used'] else 'excluded'})", fontsize=10)
        ax.set_xlabel(r"$|k-k_0|$ [Å$^{-1}$]")
        ax.legend(fontsize=7, frameon=False)
    axs[0][0].set_ylabel(r"$E_{VB}(k_0)-E_{VB}(k)$ [meV]" if a.carrier == "hole"
                         else r"$E_{CB}(k)-E_{CB}(k_0)$ [meV]")
    fig.suptitle(f"{a.carrier.capitalize()} effective mass at {nice(a.point)} (window k ≤ {a.kmax} Å$^{{-1}}$, Kane E$_0$ = {a.e0} eV)",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(f"{a.carrier}_mass_fit.png", dpi=200)
    print(f"\nwritten: {out}, {a.carrier}_mass_fit.png")


if __name__ == "__main__":
    main()
