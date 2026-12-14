#!/usr/bin/env python3
"""
ema_film.py  --  effective-medium (EMA) optical constants of Ag2Te QD films
=============================================================================

Step 5 of the Ag2Te chain:
    DFT -> carrier masses -> Brus -> scissor + KK + size ensemble  ->  EMA film  -> Lumerical

Input : one QD dielectric function written by scissor_kk.py, e.g.
            nk_ens4.03_rel0.130.dat   (size ensemble, <d> = 4.03 nm)
        The mean QD diameter <d> is read from the file header ("<d>=4.03 nm");
        use --d to give it by hand for a file without that header.

What it does
------------
1. Builds three film datasets (D1 EDT, D2 AgNO3, D3 AgNO3+EDT).  For each,
   the volume fractions come from the hard-sphere packing model
        f_QD    = PF * [ r / (r + l) ]^3      (Chehaibou et al. 2022, Eq. 3; r = d/2)
        f_shell = PF - f_QD          (ligand layer of thickness l around each QD)
        f_void  = 1 - PF             (empty space between the packed spheres)
   with PF = random-close-packing fraction and l = ligand length (shell thickness).
2. Solves the Bruggeman equation for every wavelength
        sum_i f_i (eps_i - eps) / (eps_i + 2 eps) = 0
   (3 phases: QD + shell + void, or 2 phases: QD + host).  The physical root
   (Im eps >= 0, continuous in energy) is selected.
3. Writes, for every dataset and variant (main / lower bound / upper bound):
     ema_<DS>_<variant>_nk.dat        full table with header (lambda, E, f, eps1, eps2, n, k, alpha)
     ema_<DS>_<variant>_lumerical.txt numbers only: f[Hz]  eps1  eps2  (for Lumerical readdata)
   and one Lumerical script, ema_load_materials.lsf, that creates all of them
   as "Sampled 3D data" materials.
4. Compares Bruggeman with Maxwell Garnett (both host choices) and the
   Wiener limits at 1550 nm, and sweeps f_QD to show the sensitivity.

Every number that does not come from our own calculation is listed in
LITERATURE below with its source.  Nothing else is typed in by hand.

Usage
-----
    python3 ema_film.py nk_ens4.03_rel0.130.dat
    python3 ema_film.py nk_ens4.03_rel0.130.dat --extra nk_ens3.50_rel0.130.dat nk_ens4.50_rel0.130.dat
(type the two dashes "--" by hand; copied dashes can turn into a single long dash)

Outputs go to ./ema_out/ (change with --outdir).
"""

import argparse
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from numpy.polynomial import polynomial as P

HC = 1239.84198        # eV nm  (E = HC / lambda)
EV_THZ = 241.798924    # 1 eV = 241.799 THz
LAM_REPORT = (1310.0, 1450.0, 1550.0)   # nm: Wang 2025 LiDAR laser, Wang 2025 EQE peak, FMCW target

# ---------------------------------------------------------------------------
# LITERATURE: every external number, with its source.  Edit only here.
# ---------------------------------------------------------------------------
LITERATURE = {
    "PF": dict(
        value=0.64,
        what="random close packing fraction of equal spheres",
        source="Chehaibou et al., Nanoscale 14, 2711 (2022), doi:10.1039/D1NR07770H, Eq. 3 and Methods "
               "(PF = 64 %, citing Murray, Kagan & Bawendi, Annu. Rev. Mater. Sci. 30, 545 (2000), "
               "doi:10.1146/annurev.matsci.30.1.545); random close packing: Scott & Kilgour, J. Phys. D 2, 863 "
               "(1969), doi:10.1088/0022-3727/2/6/311"),
    "l_EDT": dict(
        value=0.5,
        what="ligand length (shell thickness) of EDT in the hard-sphere model [nm]",
        source="Chehaibou et al. 2022, Results ('EDT ~0.5 nm') and Methods (Eq. 3), from Weidman, Yager & "
               "Tisdale, Chem. Mater. 27, 474 (2015), doi:10.1021/cm503626s. Check: with it the model gave "
               "f_NC = 33 % vs 32 % fitted to ellipsometry (PbS 1200-EDT)."),
    "l_atomic": dict(
        value=0.3,
        what="ligand length (shell thickness) of an atomic ligand, iodide/NH4I [nm]; used for Ag+ (AgNO3) by analogy",
        source="Chehaibou et al. 2022 (as above), I- ~0.3 nm. Model 42 % vs 49 % fitted (PbS 1200-NH4I): "
               "the model underestimates f for this ligand. Analogy: no measured value for Ag2Te-AgNO3."),
    "n_EDT": dict(
        value=1.558,
        what="refractive index of liquid 1,2-ethanedithiol (k = 0), n20/D",
        source="Sigma-Aldrich product 02390, https://sigmaaldrich.com/AE/en/product/sial/02390"),
    "n_AgNO3": dict(
        value=1.744,
        what="refractive index of crystalline AgNO3 (middle of 1.729/1.744/1.788), only for an upper bound",
        source="CRC Handbook of Chemistry and Physics, 61st ed. (1980); listed at "
               "https://cameo.mfa.org/wiki/Silver_nitrate"),
    "nh_EDT_fit": dict(
        value=1.9,
        what="host index fitted to ellipsometry of EDT-capped PbS NC films (2-phase Bruggeman, constant, k = 0)",
        source="Chehaibou et al., Nanoscale 14, 2711 (2022), doi:10.1039/D1NR07770H, Fig. 4 and text "
               "(host = ligands + air + residual organics; Im = 0, Re constant; ellipsometry 450-2100 nm)"),
    "nh_NH4I_fit": dict(
        value=2.1,
        what="host index fitted to ellipsometry of NH4I-capped PbS NC films (2-phase Bruggeman, constant, k = 0)",
        source="Chehaibou et al. 2022 (as above)"),
    "n_void": dict(
        value=1.0,
        what="empty space (air/vacuum)",
        source="definition; standard void phase in ellipsometry EMA, Aspnes, Thin Solid Films 89, 249 (1982), "
               "doi:10.1016/0040-6090(82)90590-9"),
}
L = {k: v["value"] for k, v in LITERATURE.items()}

# ---------------------------------------------------------------------------
# DATASETS.  A variant is either
#   3-phase: QD + shell(n_shell) + void, fractions from (l, PF)
#   2-phase: QD + host(n_host),     f_QD from (l, PF), host = 1 - f_QD
# ---------------------------------------------------------------------------
DATASETS = [
    dict(tag="D1_EDT", title="D1  Ag2Te-EDT (current architecture)", variants=[
        dict(var="main", l="l_EDT",    n_shell="n_EDT",
             note="3-phase: QD + EDT shell + void"),
        dict(var="low",  l="l_EDT",    n_shell="n_void",
             note="lower bound: shell taken as void"),
        dict(var="high", l="l_EDT",    n_host="nh_EDT_fit",
             note="upper bound: 2-phase, fitted EDT host (Chehaibou)"),
    ]),
    dict(tag="D2_AgNO3", title="D2  Ag2Te-AgNO3 (Wang 2025, bottom layer)", variants=[
        dict(var="main", l="l_atomic", n_shell="n_void",
             note="3-phase with void shell (salt rinsed off): QD + void"),
        dict(var="highsalt", l="l_atomic", n_shell="n_AgNO3",
             note="upper bound: shell = crystalline AgNO3 left in film"),
        dict(var="high", l="l_atomic", n_host="nh_NH4I_fit",
             note="upper bound: 2-phase, fitted atomic-ligand host (Chehaibou NH4I)"),
    ]),
    dict(tag="D3_AgNO3EDT", title="D3  Ag2Te-AgNO3+EDT (Wang 2025, top layer)", variants=[
        dict(var="main", l="l_EDT",    n_shell="n_EDT",
             note="3-phase: EDT is the last step -> EDT ligand length and shell (optically = D1 main)"),
        dict(var="low",  l="l_EDT",    n_shell="n_void",
             note="lower bound: shell taken as void"),
        dict(var="high", l="l_atomic", n_shell="n_EDT",
             note="upper bound: AgNO3 (short) ligand length with EDT shell"),
    ]),
]


# ---------------------------------------------------------------------------
# reading the QD file
# ---------------------------------------------------------------------------
def read_qd(path, d_cli=None):
    """Return E (ascending, eV), complex eps, mean diameter d [nm], header text."""
    header = []
    with open(path, encoding="utf-8-sig") as fh:
        for line in fh:
            if line.lstrip().startswith("#"):
                header.append(line.lstrip("# ").rstrip())
            elif line.strip():
                break
    if not header:
        sys.exit("ERROR: %s has no header line; cannot find the eps1/eps2 columns." % path)
    cols = header[0].split()
    try:
        i1, i2, iE = cols.index("eps1"), cols.index("eps2"), cols.index("E[eV]")
    except ValueError:
        sys.exit("ERROR: header of %s does not name E[eV], eps1 and eps2 columns:\n  %s" % (path, header[0]))
    data = np.loadtxt(path, comments="#")
    E, e1, e2 = data[:, iE], data[:, i1], data[:, i2]
    order = np.argsort(E)
    E, e1, e2 = E[order], e1[order], e2[order]
    d = d_cli
    if d is None:
        m = re.search(r"<d>\s*=\s*([0-9.]+)\s*nm", " ".join(header))
        if m is None:
            sys.exit("ERROR: no '<d>=... nm' in the header of %s; give the diameter with --d" % path)
        d = float(m.group(1))
    return E, e1 + 1j * e2, d, " | ".join(header)


def wavelength_grid():
    """600-2200 nm: 10 nm steps, 2 nm steps in 1400-1600 nm (descending lambda = ascending E)."""
    lam = np.unique(np.concatenate([np.arange(600, 1400, 10.0),
                                    np.arange(1400, 1600.001, 2.0),
                                    np.arange(1610, 2200.001, 10.0)]))
    return lam


# ---------------------------------------------------------------------------
# effective-medium formulas
# ---------------------------------------------------------------------------
def bruggeman(eps_list, f_list):
    """N-phase Bruggeman on a common energy grid.

    eps_list: list of arrays (complex) or scalars, f_list: volume fractions (sum 1).
    Returns eps_eff (array) and the max relative residual.
    The polynomial  sum_i f_i (eps_i - x) prod_{j!=i} (eps_j + 2x) = 0  is solved at
    every point; the physical root is taken as the one with Im >= 0 that continues the
    root of the previous (lower-energy) point. At the first point the root with
    Im >= 0 and the largest real part is taken (for real positive eps there is exactly
    one positive root).
    """
    f = np.asarray(f_list, float)
    if abs(f.sum() - 1) > 1e-9 or np.any(f < -1e-12):
        raise ValueError("volume fractions must be >= 0 and sum to 1, got %s" % f)
    n_pts = max(np.size(e) for e in eps_list)
    eps = [np.broadcast_to(np.asarray(e, complex), (n_pts,)) for e in eps_list]
    out = np.empty(n_pts, complex)
    prev = None
    worst = 0.0
    for p in range(n_pts):
        ei = [e[p] for e in eps]
        coef = np.zeros(len(ei) + 1, complex)
        for i, (a, fi) in enumerate(zip(ei, f)):
            if fi == 0:
                continue
            poly = np.array([a, -1.0], complex) * fi
            for j, b in enumerate(ei):
                if j != i:
                    poly = P.polymul(poly, np.array([b, 2.0], complex))
            coef[:len(poly)] += poly
        roots = P.polyroots(np.trim_zeros(coef, "b"))
        tol = 1e-8 * max(1.0, np.max(np.abs(roots)))
        cand = [r for r in roots if r.imag >= -tol and r.real > 0]
        if not cand:
            cand = [r for r in roots if r.imag >= -tol]
        if not cand:
            raise RuntimeError("no root with Im >= 0 at point %d" % p)
        if prev is None:
            r = max(cand, key=lambda z: z.real)
        else:
            r = min(cand, key=lambda z: abs(z - prev))
        res = sum(fi * (a - r) / (a + 2 * r) for a, fi in zip(ei, f))
        worst = max(worst, abs(res) / max(1e-30, sum(abs(fi * (a - r) / (a + 2 * r)) for a, fi in zip(ei, f))))
        out[p] = r
        prev = r
    return out, worst


def maxwell_garnett(eps_host, eps_inc, f_inc):
    """Spheres of eps_inc (volume fraction f_inc) in eps_host."""
    d = eps_inc - eps_host
    return eps_host * (eps_inc + 2 * eps_host + 2 * f_inc * d) / (eps_inc + 2 * eps_host - f_inc * d)


def nk_from_eps(eps):
    n = np.sqrt((np.abs(eps) + eps.real) / 2)
    k = np.sqrt(np.maximum(np.abs(eps) - eps.real, 0) / 2)
    return n, k


def alpha_cm(k, lam_nm):
    return 4 * np.pi * k / (lam_nm * 1e-7)


def fractions(d, l, pf):
    r = d / 2.0
    f_qd = pf * (r / (r + l)) ** 3
    return f_qd, pf - f_qd, 1 - pf


def variant_phases(v, eps_qd, d):
    """Return (list of eps, list of f, description dict) for one variant."""
    s = L[v["l"]]
    f_qd, f_sh, f_void = fractions(d, s, L["PF"])
    if "n_host" in v:
        nh = L[v["n_host"]]
        return [eps_qd, nh ** 2], [f_qd, 1 - f_qd], dict(
            s=s, f_qd=f_qd, f_shell=np.nan, f_void=np.nan, n_shell=np.nan, n_host=nh, phases=2)
    nsh = L[v["n_shell"]]
    return [eps_qd, nsh ** 2, L["n_void"] ** 2], [f_qd, f_sh, f_void], dict(
        s=s, f_qd=f_qd, f_shell=f_sh, f_void=f_void, n_shell=nsh, n_host=np.nan, phases=3)


def first_peak(lam, y, frac=0.2, edge_frac=0.1):
    """Near-edge (first) absorption peak: the longest-wavelength local maximum of y that is
    at least `frac` of the overall maximum. Returns (lambda_peak, y_peak, lambda_edge), where
    lambda_edge is the wavelength on the red side at which y has fallen to edge_frac * y_peak."""
    o = np.argsort(lam)
    x, v = np.asarray(lam)[o], np.asarray(y)[o]
    i_loc = [i for i in range(1, len(v) - 1) if v[i] > v[i - 1] and v[i] >= v[i + 1] and v[i] >= frac * v.max()]
    if not i_loc:
        return np.nan, np.nan, np.nan
    ip = max(i_loc)
    red = np.where((x > x[ip]) & (v <= edge_frac * v[ip]))[0]
    return x[ip], v[ip], (x[red[0]] if red.size else np.nan)


def at(lam_grid, arr, lam0):
    return np.interp(lam0, lam_grid, arr)


# ---------------------------------------------------------------------------
# output writers
# ---------------------------------------------------------------------------
def write_variant(outdir, tag, v, info, lam, eps, src_file, src_header, d):
    n, k = nk_from_eps(eps)
    E = HC / lam
    fr = E * EV_THZ
    base = os.path.join(outdir, "ema_%s_%s" % (tag, v["var"]))
    lines = [
        "EMA film optical constants -- ema_film.py",
        "dataset %s, variant %s: %s" % (tag, v["var"], v["note"]),
        "QD input file: %s  (<d> = %.2f nm)" % (os.path.basename(src_file), d),
        "QD file header: %s" % src_header[:300],
        "Bruggeman %d-phase; l = %.2f nm; f_QD = %.4f; f_shell = %s; f_void = %s; n_shell = %s; n_host = %s" % (
            info["phases"], info["s"], info["f_qd"],
            "%.4f" % info["f_shell"] if np.isfinite(info["f_shell"]) else "-",
            "%.4f" % info["f_void"] if np.isfinite(info["f_void"]) else "-",
            "%.3f" % info["n_shell"] if np.isfinite(info["n_shell"]) else "-",
            "%.3f" % info["n_host"] if np.isfinite(info["n_host"]) else "-"),
        "sources: see ema_parameters_and_sources.txt",
        "lambda[nm] E[eV] freq[THz] eps1 eps2 n k alpha[cm^-1]",
    ]
    np.savetxt(base + "_nk.dat",
               np.column_stack([lam, E, fr, eps.real, eps.imag, n, k, alpha_cm(k, lam)]),
               fmt="%14.6g", header="\n".join(lines))
    # Lumerical: numbers only, frequency in Hz (ascending), eps1, eps2 (eps2 >= 0 = loss)
    order = np.argsort(fr)
    np.savetxt(base + "_lumerical.txt",
               np.column_stack([fr[order] * 1e12, eps.real[order], eps.imag[order]]), fmt="%.10e")
    return base + "_lumerical.txt"


def write_lsf(outdir, files, d):
    lines = ["# ema_load_materials.lsf -- written by ema_film.py",
             "# Run in Lumerical (FDTD/MODE) from the folder that holds the *_lumerical.txt files.",
             "# Each file: f[Hz]  eps1  eps2  (Im eps > 0 = absorption).",
             "# Check after import: Material Explorer fit, and a thin-slab absorption test.", ""]
    for path in files:
        fn = os.path.basename(path)
        name = "Ag2Te_%.2fnm_" % d + fn.replace("ema_", "").replace("_lumerical.txt", "")
        lines += [
            'd = readdata("%s");' % fn,
            'f = d(:,1);',
            'eps = d(:,2) + 1i*d(:,3);',
            'mat = addmaterial("Sampled 3D data");',
            'setmaterial(mat, "name", "%s");' % name,
            'setmaterial("%s", "max coefficients", 6);' % name,
            'setmaterial("%s", "sampled 3d data", [f, eps]);' % name,
            ""]
    with open(os.path.join(outdir, "ema_load_materials.lsf"), "w") as fh:
        fh.write("\n".join(lines))


def write_sources(outdir, d, src_file):
    with open(os.path.join(outdir, "ema_parameters_and_sources.txt"), "w") as fh:
        fh.write("ema_film.py -- parameters and sources\n\n")
        fh.write("IN-HOUSE (this work):\n")
        fh.write("  eps_QD(E): %s  (DFT HSE06+SOC -> Brus v5 -> scissor + KK -> size ensemble)\n" % src_file)
        fh.write("  d = %.2f nm: brus.py v5 (1550 nm gap), read from the file header\n\n" % d)
        fh.write("LITERATURE:\n")
        for k, v in LITERATURE.items():
            fh.write("  %-12s = %-6g  %s\n               source: %s\n" % (k, v["value"], v["what"], v["source"]))
        fh.write("\nFORMULAS:\n")
        fh.write("  f_QD = PF [r/(r+l)]^3 (r = d/2),  f_shell = PF - f_QD,  f_void = 1 - PF   (Chehaibou 2022, Eq. 3)\n")
        fh.write("  Bruggeman: sum_i f_i (eps_i - eps)/(eps_i + 2 eps) = 0\n")
        fh.write("  Maxwell Garnett: eps = eh (ei + 2eh + 2f(ei-eh)) / (ei + 2eh - f(ei-eh))\n")
        fh.write("  n + ik = sqrt(eps);  alpha = 4 pi k / lambda\n")


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("nkfile", help="QD dielectric function from scissor_kk.py (nk_ens*.dat)")
    ap.add_argument("--d", type=float, default=None, help="mean QD diameter [nm] if not in the header")
    ap.add_argument("--extra", nargs="*", default=[], help="other nk_ens files: main variants only, for comparison")
    ap.add_argument("--outdir", default="ema_out")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    E_in, eps_in, d, hdr = read_qd(a.nkfile, a.d)
    lam = wavelength_grid()
    E = HC / lam
    if E.min() < E_in.min() or E.max() > E_in.max():
        sys.exit("ERROR: %s covers %.3f-%.3f eV, the grid needs %.3f-%.3f eV" % (
            a.nkfile, E_in.min(), E_in.max(), E.min(), E.max()))
    # continuation runs from low to high energy -> sort by E ascending (lambda descending)
    order = np.argsort(E)
    lam, E = lam[order], E[order]
    eps_qd = np.interp(E, E_in, eps_in.real) + 1j * np.interp(E, E_in, eps_in.imag)
    dE_in = np.median(np.diff(E_in))

    print("=" * 78)
    print("ema_film.py   QD file: %s   <d> = %.2f nm" % (a.nkfile, d))
    print("input energy step %.4f eV (= %.1f nm at 1550 nm); output grid %d points, 600-2200 nm"
          % (dE_in, 1550 ** 2 * dE_in / HC, lam.size))
    print("=" * 78)

    print("\nTABLE 0  Literature parameters (all external numbers)")
    for k, v in LITERATURE.items():
        print("  %-12s %-6g %s" % (k, v["value"], v["what"]))
    print("  (full sources in %s/ema_parameters_and_sources.txt)" % a.outdir)

    results, lum_files, worst_all, neg_k = {}, [], 0.0, 0
    print("\nTABLE 1  Geometry of each variant (hard-sphere model, PF = %.2f)" % L["PF"])
    print("  %-12s %-9s %5s %6s %7s %6s %7s %7s  %s" % ("dataset", "variant", "l nm", "f_QD", "f_shell",
                                                       "f_void", "n_shell", "n_host", "note"))
    for ds in DATASETS:
        for v in ds["variants"]:
            eps_l, f_l, info = variant_phases(v, eps_qd, d)
            eps_eff, worst = bruggeman(eps_l, f_l)
            worst_all = max(worst_all, worst)
            neg_k += int(np.sum(eps_eff.imag < -1e-10))
            results[(ds["tag"], v["var"])] = (eps_eff, info, v)
            lum_files.append(write_variant(a.outdir, ds["tag"], v, info, lam, eps_eff, a.nkfile, hdr, d))
            fmt = lambda x, p: ("%" + p) % x if np.isfinite(x) else "-"
            print("  %-12s %-9s %5.2f %6.3f %7s %6s %7s %7s  %s" % (
                ds["tag"], v["var"], info["s"], info["f_qd"], fmt(info["f_shell"], ".3f"),
                fmt(info["f_void"], ".3f"), fmt(info["n_shell"], ".3f"), fmt(info["n_host"], ".3f"), v["note"]))
    write_lsf(a.outdir, lum_files, d)
    write_sources(a.outdir, d, a.nkfile)

    print("\nTABLE 2  Film n, k, alpha (Bruggeman)")
    print("  %-12s %-9s" % ("dataset", "variant") + "".join(
        "  | %4.0f nm: n     k      alpha" % l for l in LAM_REPORT))
    for (tag, var), (eps_eff, info, v) in results.items():
        n, k = nk_from_eps(eps_eff)
        row = "  %-12s %-9s" % (tag, var)
        for l0 in LAM_REPORT:
            nn, kk = at(lam[::-1], n[::-1], l0), at(lam[::-1], k[::-1], l0)
            row += "  | %13.3f %6.3f %8.2e" % (nn, kk, alpha_cm(kk, l0))
        print(row)
    nq, kq = nk_from_eps(eps_qd)
    row = "  %-12s %-9s" % ("QD only", "(input)")
    for l0 in LAM_REPORT:
        kk = at(lam[::-1], kq[::-1], l0)
        row += "  | %13.3f %6.3f %8.2e" % (at(lam[::-1], nq[::-1], l0), kk, alpha_cm(kk, l0))
    print(row)

    print("\nTABLE 2b  Position of the first (near-edge) absorption peak")
    print("  first peak = longest-wavelength local maximum >= 20 % of the maximum; "
          "red edge = where it has fallen to 10 % on the long-wavelength side; grid 2 nm in 1400-1600 nm, 10 nm elsewhere")
    print("  %-12s %-9s %12s %8s %14s %12s %10s" % ("dataset", "variant", "k peak [nm]", "k max",
                                                  "alpha peak[nm]", "alpha max", "edge [nm]"))
    rows_pk = [(t, vv, nk_from_eps(e)[1]) for (t, vv), (e, _, _) in results.items()]
    rows_pk.append(("QD only", "(input)", kq))
    for tag, var, kk in rows_pk:
        lk, vk, le = first_peak(lam, kk)
        la, va, _ = first_peak(lam, alpha_cm(kk, lam))
        print("  %-12s %-9s %12.0f %8.3f %14.0f %12.2e %10.0f" % (tag, var, lk, vk, la, va, le))

    # --- method comparison at 1550 nm for the main variants -----------------
    print("\nTABLE 3  EMA method comparison at 1550 nm (main variants; matrix = shell + void mixed by Bruggeman)")
    print("  %-12s %-28s %8s %8s %10s" % ("dataset", "method", "n", "k", "alpha"))
    i15 = np.argmin(np.abs(lam - 1550))
    comp_rows = []
    for ds in DATASETS:
        v = ds["variants"][0]
        eps_l, f_l, info = variant_phases(v, eps_qd[i15:i15 + 1], d)
        eq = eps_l[0][0]
        f_qd = info["f_qd"]
        if info["phases"] == 3:
            fm = np.array(f_l[1:]) / (1 - f_qd)
            em = bruggeman([np.array([eps_l[1]]), np.array([eps_l[2]])], fm)[0][0]
        else:
            em = eps_l[1]
        methods = [
            ("Bruggeman %d-phase (main)" % info["phases"], bruggeman([np.array([x]) if np.ndim(x) == 0 else x
                                                                    for x in eps_l], f_l)[0][0]),
            ("Bruggeman 2-phase QD+matrix", bruggeman([np.array([eq]), np.array([em])], [f_qd, 1 - f_qd])[0][0]),
            ("MG, matrix host (low)", maxwell_garnett(em, eq, f_qd)),
            ("MG, QD host (high)", maxwell_garnett(eq, em, 1 - f_qd)),
            ("Wiener series", 1 / (f_qd / eq + (1 - f_qd) / em)),
            ("Wiener parallel", f_qd * eq + (1 - f_qd) * em),
        ]
        for name, e in methods:
            nn, kk = nk_from_eps(np.array([e]))
            print("  %-12s %-28s %8.3f %8.3f %10.2e" % (ds["tag"], name, nn[0], kk[0], alpha_cm(kk[0], lam[i15])))
            comp_rows.append((ds["tag"], name, nn[0], kk[0], alpha_cm(kk[0], lam[i15])))
        print("  %-12s matrix index (shell+void) = %.3f" % ("", np.sqrt(em).real))
    with open(os.path.join(a.outdir, "ema_methods_1550nm.dat"), "w") as fh:
        fh.write("# dataset  method  n  k  alpha[cm^-1]   at %.0f nm\n" % lam[i15])
        for r in comp_rows:
            fh.write("%-12s %-30s %8.4f %8.4f %10.4e\n" % (r[0], r[1].replace(" ", "_"), r[2], r[3], r[4]))

    # --- sensitivity: alpha(1550) vs f_QD ------------------------------------
    f_sweep = np.linspace(0.10, L["PF"] - 1e-3, 60)
    eq15 = eps_qd[i15]
    sweep = {}
    for lab, nsh, nhost in [("shell = void", L["n_void"], None),
                            ("shell = EDT (n %.3f)" % L["n_EDT"], L["n_EDT"], None),
                            ("2-phase host n %.1f (EDT fit)" % L["nh_EDT_fit"], None, L["nh_EDT_fit"]),
                            ("2-phase host n %.1f (NH4I fit)" % L["nh_NH4I_fit"], None, L["nh_NH4I_fit"])]:
        al = []
        for fq in f_sweep:
            if nhost is None:
                e = bruggeman([np.array([eq15]), np.array([nsh ** 2 + 0j]), np.array([1.0 + 0j])],
                              [fq, L["PF"] - fq, 1 - L["PF"]])[0][0]
            else:
                e = bruggeman([np.array([eq15]), np.array([nhost ** 2 + 0j])], [fq, 1 - fq])[0][0]
            al.append(alpha_cm(nk_from_eps(np.array([e]))[1][0], lam[i15]))
        sweep[lab] = np.array(al)

    # --- extra QD sizes ----------------------------------------------------------
    if a.extra:
        print("\nTABLE 4  Other QD sizes (main variants, alpha at 1550 nm; first k peak of QD and of D1 film)")
        for fx in a.extra:
            Ex, ex, dx, _ = read_qd(fx)
            eq_x = np.interp(E, Ex, ex.real) + 1j * np.interp(E, Ex, ex.imag)
            lq, _, leq = first_peak(lam, nk_from_eps(eq_x)[1])
            row = "  %-28s <d> %.2f nm: QD k-peak %4.0f nm (edge %4.0f nm) |" % (os.path.basename(fx), dx, lq, leq)
            for ds in DATASETS:
                eps_l, f_l, info = variant_phases(ds["variants"][0], eq_x, dx)
                ee = bruggeman(eps_l, f_l)[0]
                kk = at(lam[::-1], nk_from_eps(ee)[1][::-1], 1550.0)
                row += "  %s f_QD %.3f alpha %.2e" % (ds["tag"], info["f_qd"], alpha_cm(kk, 1550.0))
                if ds["tag"] == "D1_EDT":
                    row += " k-peak %4.0f nm" % first_peak(lam, nk_from_eps(ee)[1])[0]
                row += " |"
            print(row)

    print("\nTABLE 5  Checks")
    print("  max relative Bruggeman residual: %.1e   (should be < 1e-8)" % worst_all)
    print("  points with k < 0: %d   (should be 0)" % neg_k)
    mg_ok = []
    for ds in DATASETS:
        rows = [r for r in comp_rows if r[0] == ds["tag"]]
        bg2, lo, hi = rows[1][4], rows[2][4], rows[3][4]
        mg_ok.append(bool(min(lo, hi) - 1e-12 <= bg2 <= max(lo, hi) + 1e-12))
    print("  Bruggeman alpha between the two MG limits at 1550 nm: %s" % mg_ok)

    # --- figures -------------------------------------------------------------------
    plot_nk(a.outdir, lam, results, eps_qd)
    plot_sweep(a.outdir, f_sweep, sweep, results)
    print("\nwritten to %s/: ema_<dataset>_<variant>_nk.dat, *_lumerical.txt, ema_load_materials.lsf,"
          " ema_parameters_and_sources.txt, ema_methods_1550nm.dat, ema_nk.png, ema_nk_freq.png,"
          " ema_alpha1550_vs_fQD.png" % a.outdir)


STYLE = {"main": dict(ls="-", lw=2.0), "low": dict(ls=":", lw=1.6),
         "high": dict(ls="--", lw=1.6), "highsalt": dict(ls="-.", lw=1.6)}
COLORS = {"D1_EDT": "#1f5fa8", "D2_AgNO3": "#c2571a", "D3_AgNO3EDT": "#2e8b57"}


def plot_nk(outdir, lam, results, eps_qd):
    for xkind in ("lambda", "freq"):
        fig, axes = plt.subplots(2, 3, figsize=(13, 7), sharex=True)
        for col, ds in enumerate(DATASETS):
            for (tag, var), (eps_eff, info, v) in results.items():
                if tag != ds["tag"]:
                    continue
                n, k = nk_from_eps(eps_eff)
                x = lam if xkind == "lambda" else HC / lam * EV_THZ
                lab = "%s (f_QD %.2f)" % (var, info["f_qd"])
                axes[0, col].plot(x, n, color=COLORS[tag], label=lab, **STYLE[var])
                axes[1, col].plot(x, k, color=COLORS[tag], label=lab, **STYLE[var])
            axes[0, col].set_title(ds["title"], fontsize=10)
            for r in range(2):
                xv = 1550.0 if xkind == "lambda" else HC / 1550.0 * EV_THZ
                axes[r, col].axvline(xv, color="0.5", lw=0.8, ls=":")
                axes[r, col].grid(alpha=0.25)
            axes[1, col].set_xlabel("wavelength (nm)" if xkind == "lambda" else "frequency (THz)")
            axes[0, col].legend(fontsize=8, frameon=False)
        axes[0, 0].set_ylabel("n (film)")
        axes[1, 0].set_ylabel("k (film)")
        fig.suptitle("Effective-medium Ag$_2$Te QD films (Bruggeman); dotted line = 1550 nm", fontsize=11)
        fig.tight_layout()
        fig.savefig(os.path.join(outdir, "ema_nk.png" if xkind == "lambda" else "ema_nk_freq.png"), dpi=200)
        plt.close(fig)


def plot_sweep(outdir, f_sweep, sweep, results):
    fig, ax = plt.subplots(figsize=(7, 4.6))
    styles = ["-", "--", "-.", ":"]
    for (lab, al), ls in zip(sweep.items(), styles):
        ax.plot(f_sweep, al, ls=ls, color="0.2", label=lab)
    ax.set_xlabel("QD volume fraction f$_{QD}$")
    ax.set_ylabel(r"film $\alpha$ at 1550 nm (cm$^{-1}$)")
    groups = {}
    for t, _ in results:
        fq = round(results[(t, "main")][1]["f_qd"], 4)
        groups.setdefault(fq, [])
        if t not in groups[fq]:
            groups[fq].append(t)
    for fq, tags in groups.items():
        ax.axvline(fq, color=COLORS[tags[0]], lw=1.2, alpha=0.8)
        ax.text(fq, ax.get_ylim()[1] * 0.97, " " + " = ".join(t.split("_")[0] for t in tags) + " main",
                color=COLORS[tags[0]], rotation=90, va="top", ha="right", fontsize=8)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    ax.set_title("Sensitivity of film absorption to packing and matrix (1550 nm)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "ema_alpha1550_vs_fQD.png"), dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()
