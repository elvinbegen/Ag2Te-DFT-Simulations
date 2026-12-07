"""
scissor_kk.py
Scissor correction + Kramers-Kronig for a VASP LOPTICS run (bulk beta-Ag2Te).

What it does
  1. Reads the density-density dielectric tensor (IPA, no local fields) from
     vasprun.xml, full energy grid (same format as optics_quick.py).
  2. KK check: rebuilds eps1 from the UNSHIFTED eps2 with Kramers-Kronig and
     compares it with VASP's own eps1. This tests the KK routine and the
     energy cut-off (last E of the grid). Do not trust step 3 if this fails.
  3. For every target gap Eg_target (e.g. the QD gaps from brus.py):
        delta = Eg_target - Eg_DFT
        eps2_new(E) = eps2_DFT(E - delta)                     (mode "shift")
        eps2_new(E) = (E - delta)/E * eps2_DFT(E - delta)     (mode "fsum")
     and then eps1_new = 1 + KK[eps2_new]  (off-diagonal: no "1").
     Two variants are written for each target:
        "tail": eps2 as shifted (keeps the CSHIFT broadening tail below the gap)
        "cut" : eps2 set to 0 below Eg_target (no absorption below the gap)
  4. Orientation average (xx+yy+zz)/3, n, k, absorption coefficient alpha.

Which mode?
  "shift" (default): rigid shift of eps2 along the energy axis. This is what the
     scissor operator gives when the momentum matrix elements are renormalised
     consistently with the shifted energies (Levine & Allan 1989; Del Sole &
     Girlanda 1993). VASP's density-density eps uses <u_c|du_v/dk>, which the
     scissor does not change, so the rigid shift is the consistent choice here.
  "fsum": extra factor (E-delta)/E. It keeps the f-sum rule integral
     int E*eps2 dE unchanged. Use it only as a comparison.

References
  Z. H. Levine, D. C. Allan, Phys. Rev. Lett. 63, 1719 (1989).
  R. Del Sole, R. Girlanda, Phys. Rev. B 48, 11789 (1993).
  KK numerics: singularity subtraction, e.g. K. Ohta, H. Ishida,
  Appl. Spectrosc. 42, 952 (1988) (comparison of KK methods).

Usage
  python3 scissor_kk.py vasprun.xml --egap-dft 0.10 --target 0.80
  python3 scissor_kk.py vasprun.xml --egap-dft 0.10 --target 0.687 0.764 0.80 0.865
  python3 scissor_kk.py vasprun.xml --egap-dft 0.10 --target 0.80 --mode fsum
  python3 scissor_kk.py vasprun.xml --check-only       (only the KK check and the gap)

  --egap-dft : HSE06+SOC bulk gap in eV. Take it from the BAND calculation
               (or the tensor run), not from the optics mesh: the 4x6x4 mesh
               may miss the true VBM/CBM. If omitted, the gap found on the
               optics mesh (from the eigenvalues in vasprun.xml) is used,
               with a warning.

Output (per target, e.g. 0.800 eV, mode shift)
  nk_sc0.800_shift_tail.dat, nk_sc0.800_shift_cut.dat
      E[eV] lambda[nm] eps1 eps2 n k alpha[cm^-1]   (orientation average)
  eps_tensor_sc0.800_shift_tail.dat   (xx yy zz zx, eps1 and eps2)
  scissor_kk_nk.png, scissor_kk_check.png
  scissor_kk_nk_freq.png       same n, k as scissor_kk_nk.png, x axis = frequency [THz]
  nk_bulk_noscissor.dat        unshifted bulk: E lambda freq eps1 eps2 n k alpha
  bulk_nk_extended.png         unshifted bulk n, k up to --lmax-bulk (default 20000 nm),
                               vs wavelength (log axis) and vs frequency
  (frequency [THz] = E[eV] * 241.799; 1550 nm = 193.4 THz)

Size ensemble (polydispersity)  --ens-curve FILE --ens-mean D1 [D2 ...] --ens-rel S | --ens-sigma S
  A real QD film contains a distribution of sizes, each with its own gap.
  For every mean diameter D:
    sizes d: Gaussian number distribution, centre D, sigma = S*D (--ens-rel) or S nm
             (--ens-sigma), 81 sizes over +-4 sigma
    gap of each size: E_QD(d) from FILE (brus_main_curve.dat written by brus.py)
    eps2_d(E) = eps2_DFT(E - [E_QD(d) - Eg_DFT]), set to 0 below E_QD(d)   ("cut" per size)
    eps2_ens  = sum_d w(d) eps2_d ,  w(d) ~ N(d) * d^3   (volume fraction of each size)
    eps1_ens  = 1 + KK[eps2_ens]
  The edge broadening then comes from the measured size distribution, not from
  CSHIFT, and the tail/cut choice disappears. The height of the near-edge peak
  is NOT changed by this step (it depends on the k-point mesh).
  Output: nk_ens<D>_rel<S>.dat (E lambda freq eps1 eps2 n k alpha),
          eps_tensor_ens<D>_rel<S>.dat, scissor_kk_ensemble.png
  Example:
    python3 scissor_kk.py vasprun.xml --egap-dft 0.178 --ens-curve brus_main_curve.dat \
            --ens-mean 3.50 4.03 4.50 --ens-rel 0.130
"""
import argparse
import os
import sys
import xml.etree.ElementTree as ET
import numpy as np

HC = 1239.84193          # E[eV] * lambda[nm]
EV_THZ = 241.798924      # E[eV] * EV_THZ = frequency [THz]
TRAP = getattr(np, "trapezoid", None) or np.trapz
COMPS = ["xx", "yy", "zz", "xy", "yz", "zx"]
DIAG = ["xx", "yy", "zz"]
WAVELENGTHS_NM = [905.0, 1310.0, 1550.0]


# ----------------------------------------------------------------- reading
def read_dielectric(fname):
    """(imag, real) arrays of the density-density <dielectricfunction> block.
    Columns: E, xx, yy, zz, xy, yz, zx."""
    blocks = []
    inside, part, comment = False, None, ""
    with open(fname) as f:
        for line in f:
            s = line.strip()
            if s.startswith("<dielectricfunction"):
                inside, comment, imag, real = True, s, [], []
                continue
            if not inside:
                continue
            if s.startswith("<imag>"):
                part = imag
            elif s.startswith("<real>"):
                part = real
            elif s.startswith("</imag>") or s.startswith("</real>"):
                part = None
            elif s.startswith("</dielectricfunction>"):
                blocks.append((comment, np.array(imag), np.array(real)))
                inside = False
            elif part is not None and s.startswith("<r>"):
                part.append([float(x) for x in s[3:-4].split()])
    if not blocks:
        sys.exit("no <dielectricfunction> block found in " + fname)
    for c, i, r in blocks:
        if "density" in c:
            return i, r
    return blocks[0][1], blocks[0][2]


def read_gap(fname):
    """Gap on the k-points of this run, from <eigenvalues> (spin 1).
    Returns (Eg, VBM, CBM, k_vbm, k_cbm) or None if no eigenvalues."""
    stack, eig = [], None
    try:
        for ev, el in ET.iterparse(fname, events=("start", "end")):
            if ev == "start":
                stack.append(el.tag)
                continue
            stack.pop()
            if el.tag == "eigenvalues" and "projected" not in stack and eig is None:
                spin = el.find("array/set/set")
                eig = [np.array([[float(x) for x in r.text.split()] for r in kset.findall("r")])
                       for kset in spin.findall("set")]
                break
            if el.tag in ("projected", "dos", "dielectricfunction"):
                el.clear()
    except ET.ParseError:
        return None
    if not eig:
        return None
    vbm, cbm, kv, kc = -1e9, 1e9, -1, -1
    for ik, a in enumerate(eig):
        e, occ = a[:, 0], a[:, 1]
        if (occ > 0.5).any() and e[occ > 0.5].max() > vbm:
            vbm, kv = e[occ > 0.5].max(), ik
        if (occ <= 0.5).any() and e[occ <= 0.5].min() < cbm:
            cbm, kc = e[occ <= 0.5].min(), ik
    return cbm - vbm, vbm, cbm, kv + 1, kc + 1


# ----------------------------------------------------------------- KK
def kk_eps1(E, e2, diagonal=True):
    """eps1(E) = [1] + (2/pi) P int_0^Emax  E' e2(E') / (E'^2 - E^2) dE'
    Principal value by singularity subtraction:
      P int f(E')/(E'^2-E^2) = int [f(E')-f(E)]/(E'^2-E^2) dE'
                               + f(E)/(2E) ln((Emax-E)/(Emax+E)),   f = E' e2
    The first integrand is smooth; at E'=E it equals f'(E)/(2E)."""
    f = E * e2
    df = np.gradient(f, E)
    W = E[-1]
    out = np.empty_like(E)
    E2 = E ** 2
    chunk = 400
    for i0 in range(0, len(E), chunk):
        idx = np.arange(i0, min(i0 + chunk, len(E)))
        Ei = E[idx][:, None]
        den = E2[None, :] - Ei ** 2
        num = f[None, :] - f[idx][:, None]
        with np.errstate(divide="ignore", invalid="ignore"):
            g = num / den
        for r, i in enumerate(idx):           # removable singularity
            if E[i] > 0:
                g[r, i] = df[i] / (2.0 * E[i])
            else:                             # E = 0: integrand is e2(E')/E'
                g[r, i] = (e2[1] - e2[0]) / (E[1] - E[0])
        val = TRAP(g, E, axis=1)
        Ev = E[idx]
        ok = (Ev > 0) & (Ev < W)
        val[ok] += f[idx][ok] / (2.0 * Ev[ok]) * np.log((W - Ev[ok]) / (W + Ev[ok]))
        out[idx] = val
    out[-1] = out[-2]                         # log term diverges at E = Emax
    return (1.0 if diagonal else 0.0) + 2.0 / np.pi * out


# ----------------------------------------------------------------- scissor
def scissor(E, e2, delta, mode):
    src = E - delta
    new = np.interp(src, E, e2, left=0.0, right=0.0)
    if mode == "fsum":
        with np.errstate(divide="ignore", invalid="ignore"):
            fac = np.where(E > 0, src / E, 0.0)
        new = new * np.clip(fac, 0.0, None)
    return new


def nk_alpha(E, e1, e2):
    nk = np.sqrt(e1 + 1j * e2)               # principal root: n, k >= 0
    n, k = nk.real, nk.imag
    with np.errstate(divide="ignore"):
        lam_nm = np.where(E > 0, HC / np.where(E > 0, E, 1.0), np.inf)
    alpha = 4.0 * np.pi * k / (lam_nm * 1e-7)   # cm^-1
    return n, k, lam_nm, alpha


def at_lambda(E, y, lam_nm):
    return float(np.interp(HC / lam_nm, E, y))


# ----------------------------------------------------------------- size ensemble
def run_ensemble(a, E, e2, eg_dft, k_bulk_eps1, have_plt):
    if not a.ens_curve:
        sys.exit("--ens-mean needs --ens-curve brus_main_curve.dat")
    if (a.ens_rel is None) == (a.ens_sigma is None):
        sys.exit("give exactly one of --ens-rel or --ens-sigma")
    cur = np.loadtxt(a.ens_curve)
    dc, Ec = cur[:, 0], cur[:, 1]
    def Eqd(d):
        if np.any(d < dc[0]) or np.any(d > dc[-1]):
            sys.exit("ensemble sizes %.2f-%.2f nm outside %s range %.2f-%.2f nm"
                     % (d.min(), d.max(), a.ens_curve, dc[0], dc[-1]))
        return np.interp(d, dc, Ec)
    comps = DIAG + ["xy", "yz", "zx"]
    print("\nSIZE ENSEMBLE (polydispersity), Eg_DFT = %.4f eV, curve: %s" % (eg_dft, a.ens_curve))
    print("  per size: rigid shift to E_QD(d), eps2 = 0 below E_QD(d); weights N(d)*d^3")
    hdr = "  %-6s %-6s %-7s %-7s %-7s |" % ("<d>nm", "sig_d", "E(<d>)", "<E>vol", "sig_E") + "".join(
        "   n(%4.0f)  k(%4.0f)  a(%4.0f)[1/cm] |" % (l, l, l) for l in WAVELENGTHS_NM) + "  eps1(0)"
    print(hdr)
    out = []
    for D in a.ens_mean:
        sig = a.ens_rel * D if a.ens_rel is not None else a.ens_sigma
        d = np.linspace(D - 4 * sig, D + 4 * sig, 81)
        w = np.exp(-0.5 * ((d - D) / sig) ** 2) * d ** 3
        w /= w.sum()
        Ed = Eqd(d)
        s2 = {c: np.zeros_like(E) for c in comps}
        for di, wi, Ei in zip(d, w, Ed):
            for c in comps:
                s2[c] += wi * np.where(E < Ei, 0.0, scissor(E, e2[c], Ei - eg_dft, a.mode))
        s1 = {c: kk_eps1(E, s2[c], diagonal=(c in DIAG)) for c in DIAG + ["zx"]}
        e1a = sum(s1[c] for c in DIAG) / 3
        e2a = sum(s2[c] for c in DIAG) / 3
        n, k, lam, alpha = nk_alpha(E, e1a, e2a)
        Emean = float(np.sum(w * Ed)); Esig = float(np.sqrt(np.sum(w * (Ed - Emean) ** 2)))
        rtag = ("rel%.3f" % a.ens_rel) if a.ens_rel is not None else ("sig%.2fnm" % a.ens_sigma)
        tag = "ens%.2f_%s" % (D, rtag)
        np.savetxt("nk_%s.dat" % tag,
                   np.column_stack([E, lam, E * EV_THZ, e1a, e2a, n, k, alpha]), fmt="%14.6g",
                   header=("E[eV] lambda[nm] freq[THz] eps1 eps2 n k alpha[cm^-1]  orientation average; "
                           "HSE06+SOC IPA; size ensemble <d>=%.2f nm, sigma_d=%.3f nm, Gaussian number "
                           "distribution, volume weights; per size rigid scissor to E_QD(d) from %s "
                           "(cut below E_QD); eps1 from KK" % (D, sig, a.ens_curve)))
        np.savetxt("eps_tensor_%s.dat" % tag,
                   np.column_stack([E] + [s1[c] for c in ["xx", "yy", "zz", "zx"]]
                                   + [s2[c] for c in ["xx", "yy", "zz", "zx"]]),
                   fmt="%14.6g", header="E[eV]  eps1: xx yy zz zx   eps2: xx yy zz zx")
        row = "  %-6.2f %-6.3f %-7.3f %-7.3f %-7.3f |" % (D, sig, float(Eqd(np.array([D]))[0]), Emean, Esig)
        for l in WAVELENGTHS_NM:
            row += "  %7.3f %7.3f %10.3g |" % (at_lambda(E, n, l), at_lambda(E, k, l), at_lambda(E, alpha, l))
        print(row + "  %.3f" % e1a[0])
        out.append((D, sig, n, k, float(Eqd(np.array([D]))[0])))
    print("  sig_E: spread of the gaps in the ensemble; FWHM = 2.355*sig_E "
          "(compare with the absorption-peak FWHM of Wang 2024 Fig. 1m)")
    print("written: nk_ens*.dat, eps_tensor_ens*.dat")

    if not have_plt:
        return
    import matplotlib.pyplot as plt
    nu = E * EV_THZ
    lam = np.where(E > 0, HC / np.where(E > 0, E, 1.0), np.inf)
    sel = (lam > 600) & (lam < 2500)
    selv = (nu > 0) & (nu <= HC / 600 * EV_THZ)
    colors = ["#2b6cb0", "#d0662e", "#2f855a", "#9b2c6f", "#b7791f", "#4a5568"]
    fig, ax = plt.subplots(2, 2, figsize=(10, 7))
    for j, (D, sig, n, k, Ec0) in enumerate(out):
        col = colors[j % len(colors)]
        # single size at the mean, tail and cut, for comparison
        for var, ls in (("tail", ":"), ("cut", "--")):
            s2 = {c: scissor(E, e2[c], Ec0 - eg_dft, a.mode) for c in DIAG}
            if var == "cut":
                s2 = {c: np.where(E < Ec0, 0.0, s2[c]) for c in DIAG}
            e2a = sum(s2[c] for c in DIAG) / 3
            e1a = sum(kk_eps1(E, s2[c]) for c in DIAG) / 3
            n1, k1, _, _ = nk_alpha(E, e1a, e2a)
            lab = "single %.2f nm, %s" % (D, var) if j == 0 else None
            for r, xs, sl in ((0, lam, sel), (1, nu, selv)):
                ax[r, 0].plot(xs[sl], n1[sl], color=col, lw=0.9, ls=ls, alpha=0.7, label=lab)
                ax[r, 1].plot(xs[sl], k1[sl], color=col, lw=0.9, ls=ls, alpha=0.7, label=lab)
        lab = "ensemble <d>=%.2f nm, sigma %.2f nm" % (D, sig)
        for r, xs, sl in ((0, lam, sel), (1, nu, selv)):
            ax[r, 0].plot(xs[sl], n[sl], color=col, lw=2, label=lab)
            ax[r, 1].plot(xs[sl], k[sl], color=col, lw=2, label=lab)
    for c in (0, 1):
        ax[0, c].axvline(1550, color="#999999", lw=0.8, ls=":")
        ax[0, c].set_xlabel("wavelength [nm]")
        ax[1, c].axvline(HC / 1550 * EV_THZ, color="#999999", lw=0.8, ls=":")
        ax[1, c].set_xlabel("frequency [THz]   (1550 nm = 193.4 THz)")
        for r in (0, 1):
            ax[r, c].set_ylabel(("n" if c == 0 else "k") + " (orientation average)")
    ax[0, 1].legend(frameon=False, fontsize=7)
    fig.suptitle("Size ensemble (thick) vs single size tail (dotted) / cut (dashed); "
                 "HSE06+SOC IPA, Eg_DFT = %.3f eV" % eg_dft, fontsize=10)
    fig.tight_layout()
    fig.savefig("scissor_kk_ensemble.png", dpi=200)
    plt.close(fig)
    print("plot: scissor_kk_ensemble.png")


# ----------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("file", nargs="?", default="vasprun.xml")
    ap.add_argument("--egap-dft", type=float, help="HSE06+SOC bulk gap [eV]")
    ap.add_argument("--target", type=float, nargs="+", help="target gap(s) [eV]")
    ap.add_argument("--mode", choices=["shift", "fsum"], default="shift")
    ap.add_argument("--check-only", action="store_true")
    ap.add_argument("--lmax-bulk", type=float, default=20000.0,
                    help="longest wavelength [nm] in bulk_nk_extended.png")
    ap.add_argument("--ens-curve", help="brus_main_curve.dat from brus.py (d[nm], E_QD[eV])")
    ap.add_argument("--ens-mean", type=float, nargs="+", help="mean QD diameter(s) [nm]")
    ap.add_argument("--ens-rel", type=float, help="size dispersion sigma_d/d (e.g. 0.130)")
    ap.add_argument("--ens-sigma", type=float, help="size dispersion sigma_d [nm] (absolute)")
    a = ap.parse_args()

    if not os.path.exists(a.file):
        sys.exit("file not found: " + a.file)
    print("reading: " + a.file)
    im, re = read_dielectric(a.file)
    E = im[:, 0]
    if len(re) != len(im) or not np.allclose(re[:, 0], E):
        sys.exit("REAL and IMAGINARY tables have different energy grids")
    e2 = {c: im[:, j + 1] for j, c in enumerate(COMPS)}
    e1 = {c: re[:, j + 1] for j, c in enumerate(COMPS)}
    step = E[1] - E[0]
    print("grid: %d points, step %.4f eV, last E %.2f eV" % (len(E), step, E[-1]))
    if step > 0.02:
        print("WARNING: step > 0.02 eV, near-gap region poorly resolved.")

    # ---- gap
    g = read_gap(a.file)
    if g:
        print("\nGAP ON THE K-POINTS OF THIS RUN (from vasprun.xml eigenvalues)")
        print("  Eg = %.4f eV  (VBM %.4f eV at k-point %d, CBM %.4f eV at k-point %d)"
              % (g[0], g[1], g[3], g[2], g[4]))
        print("  This mesh can miss the true band edges: prefer the band/tensor gap.")
    else:
        print("\nno eigenvalues found in %s (gap not read)" % a.file)

    # ---- KK check on the unshifted data
    print("\nKK CHECK (unshifted eps2 -> eps1, compared with VASP eps1)")
    print("  comp   eps1_VASP(0)  eps1_KK(0)   eps1_VASP(0.8eV)  eps1_KK(0.8eV)")
    kk0 = {}
    for c in DIAG + ["zx"]:
        kk0[c] = kk_eps1(E, e2[c], diagonal=(c in DIAG))
        print("  %-4s   %10.3f  %10.3f    %12.3f   %12.3f"
              % (c, e1[c][0], kk0[c][0],
                 np.interp(0.8, E, e1[c]), np.interp(0.8, E, kk0[c])))
    v_avg = sum(e1[c] for c in DIAG) / 3
    k_avg = sum(kk0[c] for c in DIAG) / 3
    m = (E > 0.05) & (E < 5)
    rel = np.max(np.abs(k_avg[m] - v_avg[m])) / np.max(np.abs(v_avg[m]))
    print("  average: eps1_VASP(0) = %.3f, eps1_KK(0) = %.3f;  max deviation 0.05-5 eV = %.1f %%"
          % (v_avg[0], k_avg[0], 100 * rel))
    if rel > 0.05:
        print("  WARNING: deviation > 5 %. Possible causes: eps2 cut off at last E,"
              " CSHIFT tails, or the VASP eps1 was not built from the same eps2.")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        have_plt = True
    except ImportError:
        have_plt = False
        print("matplotlib not found, plots skipped")

    if have_plt:
        fig, ax = plt.subplots(figsize=(6.5, 4))
        ax.plot(E, v_avg, color="#222222", lw=2, label="eps1 from VASP")
        ax.plot(E, k_avg, color="#d0662e", lw=1.5, ls="--", label="eps1 from KK of eps2")
        ax.plot(E, sum(e2[c] for c in DIAG) / 3, color="#2b6cb0", lw=1.2, label="eps2 (VASP)")
        ax.set_xlim(0, 8)
        ax.set_xlabel("photon energy [eV]")
        ax.set_ylabel("orientation-averaged eps")
        ax.set_title("Kramers-Kronig check (no scissor)", fontsize=10)
        ax.legend(frameon=False, fontsize=9)
        ax.axhline(0, color="#bbbbbb", lw=0.6)
        fig.tight_layout()
        fig.savefig("scissor_kk_check.png", dpi=200)
        plt.close(fig)
        print("  plot: scissor_kk_check.png")

    # ---- unshifted bulk n, k over the full grid (file + extended plot)
    e2b = sum(e2[c] for c in DIAG) / 3
    nb, kb, lamb, alb = nk_alpha(E, v_avg, e2b)
    np.savetxt("nk_bulk_noscissor.dat",
               np.column_stack([E, lamb, E * EV_THZ, v_avg, e2b, nb, kb, alb]), fmt="%14.6g",
               header="E[eV] lambda[nm] freq[THz] eps1 eps2 n k alpha[cm^-1]  orientation average; "
                      "HSE06+SOC IPA, NO scissor (bulk), eps1 from VASP")
    print("  bulk (no scissor) n, k: nk_bulk_noscissor.dat")
    if have_plt:
        egb = a.egap_dft if a.egap_dft else (g[0] if g else None)
        fig, ax = plt.subplots(2, 2, figsize=(10, 7))
        sel = (lamb >= 600) & (lamb <= a.lmax_bulk)
        nu = E * EV_THZ
        selv = (nu > 0) & (nu <= HC / 600 * EV_THZ)
        for j, (y, lab) in enumerate(((nb, "n"), (kb, "k"))):
            ax[0, j].plot(lamb[sel], y[sel], color="#222222", lw=1.8)
            ax[0, j].set_xscale("log")
            ax[0, j].set_xlabel("wavelength [nm] (log scale)")
            ax[0, j].axvline(1550, color="#999999", lw=0.8, ls=":")
            ax[1, j].plot(nu[selv], y[selv], color="#222222", lw=1.8)
            ax[1, j].set_xlabel("frequency [THz]")
            ax[1, j].axvline(HC / 1550 * EV_THZ, color="#999999", lw=0.8, ls=":")
            if egb:
                ax[0, j].axvline(HC / egb, color="#d0662e", lw=1, ls="--",
                                 label="Eg_DFT = %.3f eV (%.0f nm)" % (egb, HC / egb))
                ax[1, j].axvline(egb * EV_THZ, color="#d0662e", lw=1, ls="--",
                                 label="Eg_DFT = %.3f eV (%.1f THz)" % (egb, egb * EV_THZ))
            for r in (0, 1):
                ax[r, j].set_ylabel(lab + " (orientation average)")
                ax[r, j].legend(frameon=False, fontsize=8)
        fig.suptitle("Bulk beta-Ag2Te, HSE06+SOC IPA, no scissor (dotted: 1550 nm = 193.4 THz)",
                     fontsize=10)
        fig.tight_layout()
        fig.savefig("bulk_nk_extended.png", dpi=200)
        plt.close(fig)
        print("  plot: bulk_nk_extended.png")

    if a.check_only:
        return
    if not a.target and not a.ens_mean:
        sys.exit("\ngive --target gap(s) and/or --ens-mean size(s) (or use --check-only)")
    eg_dft = a.egap_dft
    if eg_dft is None:
        if not g:
            sys.exit("--egap-dft is needed (no eigenvalues in the file)")
        eg_dft = g[0]
        print("\nWARNING: --egap-dft not given, using the mesh gap %.4f eV" % eg_dft)

    # ---- scissor + KK
    print("\nSCISSOR (mode = %s), Eg_DFT = %.4f eV" % (a.mode, eg_dft))
    hdr = "  %-7s %-5s %8s |" % ("Eg[eV]", "var", "delta") + "".join(
        "   n(%4.0f)  k(%4.0f)  a(%4.0f)[1/cm] |" % (l, l, l) for l in WAVELENGTHS_NM)
    print(hdr)
    results = []
    for t in (a.target or []):
        delta = t - eg_dft
        if delta < 0:
            print("  NOTE: target %.3f < Eg_DFT: negative shift (moves eps2 down)." % t)
        for var in ("tail", "cut"):
            s2 = {}
            for c in DIAG + ["xy", "yz", "zx"]:
                s2[c] = scissor(E, e2[c], delta, a.mode)
                if var == "cut":
                    s2[c] = np.where(E < t, 0.0, s2[c])
            s1 = {c: kk_eps1(E, s2[c], diagonal=(c in DIAG)) for c in DIAG + ["zx"]}
            e1a = sum(s1[c] for c in DIAG) / 3
            e2a = sum(s2[c] for c in DIAG) / 3
            n, k, lam, alpha = nk_alpha(E, e1a, e2a)
            tag = "sc%.3f_%s_%s" % (t, a.mode, var)
            np.savetxt("nk_%s.dat" % tag,
                       np.column_stack([E, lam, e1a, e2a, n, k, alpha]), fmt="%14.6g",
                       header=("E[eV] lambda[nm] eps1 eps2 n k alpha[cm^-1]  orientation average; "
                               "HSE06+SOC IPA; scissor %s to Eg=%.4f eV (delta=%+.4f eV), "
                               "variant=%s, eps1 from KK" % (a.mode, t, delta, var)))
            np.savetxt("eps_tensor_%s.dat" % tag,
                       np.column_stack([E] + [s1[c] for c in ["xx", "yy", "zz", "zx"]]
                                       + [s2[c] for c in ["xx", "yy", "zz", "zx"]]),
                       fmt="%14.6g",
                       header="E[eV]  eps1: xx yy zz zx   eps2: xx yy zz zx")
            row = "  %-7.3f %-5s %+8.3f |" % (t, var, delta)
            for l in WAVELENGTHS_NM:
                row += "  %7.3f %7.3f %10.3g |" % (at_lambda(E, n, l), at_lambda(E, k, l),
                                                   at_lambda(E, alpha, l))
            print(row)
            results.append((t, var, E, n, k, e1a[0]))
    print("\n  eps1(0) after scissor (= eps_inf of the shifted material):")
    for t, var, _, _, _, e10 in results:
        print("    Eg = %.3f eV, %-4s : %.3f" % (t, var, e10))
    print("\nwritten: nk_sc*.dat, eps_tensor_sc*.dat")

    if a.ens_mean:
        run_ensemble(a, E, e2, eg_dft, k_avg, have_plt)

    if have_plt and a.target:
        n0, k0, lam0, _ = nk_alpha(E, k_avg, sum(e2[c] for c in DIAG) / 3)
        fig, ax = plt.subplots(1, 2, figsize=(10, 4))
        sel = (lam0 > 600) & (lam0 < 2500)
        ax[0].plot(lam0[sel], n0[sel], color="#222222", lw=2, label="no scissor")
        ax[1].plot(lam0[sel], k0[sel], color="#222222", lw=2, label="no scissor")
        colors = ["#2b6cb0", "#d0662e", "#2f855a", "#9b2c6f", "#b7791f", "#4a5568"]
        for j, t in enumerate(a.target):
            col = colors[j % len(colors)]
            for t2, var, E_, n_, k_, _ in results:
                if t2 != t:
                    continue
                ls = "-" if var == "tail" else "--"
                lab = "Eg=%.3f eV, %s" % (t, var)
                ax[0].plot(lam0[sel], n_[sel], color=col, lw=1.4, ls=ls, label=lab)
                ax[1].plot(lam0[sel], k_[sel], color=col, lw=1.4, ls=ls, label=lab)
        for x in ax:
            x.axvline(1550, color="#999999", lw=0.8, ls=":")
            x.set_xlabel("wavelength [nm]")
        ax[0].set_ylabel("n (orientation average)")
        ax[1].set_ylabel("k (orientation average)")
        ax[1].legend(frameon=False, fontsize=8)
        fig.suptitle("HSE06+SOC IPA, scissor mode = %s, Eg_DFT = %.3f eV" % (a.mode, eg_dft),
                     fontsize=10)
        fig.tight_layout()
        fig.savefig("scissor_kk_nk.png", dpi=200)
        plt.close(fig)
        print("plot: scissor_kk_nk.png")

        nu = E * EV_THZ
        selv = (nu > 0) & (nu <= HC / 600 * EV_THZ)
        fig, ax = plt.subplots(1, 2, figsize=(10, 4))
        ax[0].plot(nu[selv], n0[selv], color="#222222", lw=2, label="no scissor")
        ax[1].plot(nu[selv], k0[selv], color="#222222", lw=2, label="no scissor")
        for j, t in enumerate(a.target):
            col = colors[j % len(colors)]
            for t2, var, E_, n_, k_, _ in results:
                if t2 != t:
                    continue
                ls = "-" if var == "tail" else "--"
                lab = "Eg=%.3f eV, %s" % (t, var)
                ax[0].plot(nu[selv], n_[selv], color=col, lw=1.4, ls=ls, label=lab)
                ax[1].plot(nu[selv], k_[selv], color=col, lw=1.4, ls=ls, label=lab)
        for x in ax:
            x.axvline(HC / 1550 * EV_THZ, color="#999999", lw=0.8, ls=":")
            x.set_xlabel("frequency [THz]   (1550 nm = 193.4 THz, 600 nm = 500 THz)")
        ax[0].set_ylabel("n (orientation average)")
        ax[1].set_ylabel("k (orientation average)")
        ax[1].legend(frameon=False, fontsize=8)
        fig.suptitle("HSE06+SOC IPA, scissor mode = %s, Eg_DFT = %.3f eV" % (a.mode, eg_dft),
                     fontsize=10)
        fig.tight_layout()
        fig.savefig("scissor_kk_nk_freq.png", dpi=200)
        plt.close(fig)
        print("plot: scissor_kk_nk_freq.png")


if __name__ == "__main__":
    main()
