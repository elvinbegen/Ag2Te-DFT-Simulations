"""
mass_fit.py
Effective mass tensor from a zero-weight k-point run (HSE06+SOC, beta-Ag2Te).

Input (same folder): vasprun.xml of the tensor run (tensor.py or tensor2.py).
  tensor2.py runs also contain lines through the VBM: the hole tensor is then
  fitted at the VBM (parabolic + linear term, because the VBM is not a
  high-symmetry point), see "VB (holes) AT THE VBM" in the output.
  The zero-weight k-points made by tensor.py are found automatically:
  Gamma + 6 Cartesian directions (x, y, z, x+y, x+z, y+z) x 8 points
  (step 0.005 1/A, 2*pi included). Extra zero-weight points that are not on
  these six lines (e.g. the VBM line of a newer tensor.py) are ignored here.

What it does, for the lowest conduction band (CB) and highest valence band
(VB) at Gamma:
  1. dE(k) = E(k) - E(Gamma)   (CB)      dE(k) = E(Gamma) - E(k)   (VB, holes)
  2. Three fits per direction (C = hbar^2/2m0 = 3.80998 eV A^2):
       parab : dE = C k^2 / m            first NFIT points (k <= 0.02 1/A)
       quart : dE = C k^2 / m + b k^4    all 8 points; m = band-edge curvature
       kane  : dE (1 + alpha dE) = C k^2 / m   all 8 points (Kane, non-parabolic)
  3. Inverse mass tensor W (1/m0 units) from the six directional values w(u):
       W_ii = w(i);   W_ij = w((i+j)/sqrt2) - (W_ii + W_jj)/2
  4. Diagonalise W -> principal masses m1, m2, m3 and principal axes.
     The main result uses the Kane fit (same non-parabolic picture as the
     hyperbolic Brus model); the parab and quart fits give the error bar.
     Harmonic mean 3/(1/m1+1/m2+1/m3) (confinement / Brus),
     geometric mean (m1 m2 m3)^(1/3) (density of states).
  5. Uncertainty: spread of the result over the three fit types, plus the
     standard error of the "quart" fit.

Usage
  python3 mass_fit.py               (reads vasprun.xml)
  python3 mass_fit.py vasprun.xml

Output
  mass_fit_results.dat   directional masses, tensors, principal masses
  mass_fit_data.dat      k and dE for every direction (CB and VB)
  mass_fit.png           dE(k) with the fits, CB and VB

References
  Kane non-parabolic band: E. O. Kane, J. Phys. Chem. Solids 1, 249 (1957).
  Effective mass tensor from finite differences: A. Fonari, C. Sutton,
  Effective Mass Calculator for Semiconductors (2012),
  https://github.com/afonari/emc
"""
import os
import sys
import xml.etree.ElementTree as ET
import numpy as np

C = 3.80998          # hbar^2 / (2 m0) in eV * Angstrom^2
NFIT = 4             # points used in the small-k parabolic fit
KMAX_G = 0.06        # only zero-weight points with |k| < KMAX_G belong to the Gamma lines
KMAX_V = 0.10        # zero-weight points closer than this to the VBM belong to the VBM lines
DIRS = [("x", [1, 0, 0]), ("y", [0, 1, 0]), ("z", [0, 0, 1]),
        ("xy", [1, 1, 0]), ("xz", [1, 0, 1]), ("yz", [0, 1, 1])]
AX = {"x": 0, "y": 1, "z": 2}


def read_vasprun(fname):
    kpts = weights = rec = eig = None
    stack = []
    for ev, el in ET.iterparse(fname, events=("start", "end")):
        if ev == "start":
            stack.append(el.tag)
            continue
        stack.pop()
        tag = el.tag
        parent = stack[-1] if stack else None
        if tag == "varray" and parent == "kpoints":
            vals = np.array([[float(x) for x in v.text.split()] for v in el.findall("v")])
            if el.get("name") == "kpointlist" and kpts is None:
                kpts = vals
            elif el.get("name") == "weights" and weights is None:
                weights = vals[:, 0]
        elif tag == "varray" and el.get("name") == "rec_basis":
            rec = np.array([[float(x) for x in v.text.split()] for v in el.findall("v")])
        elif tag == "eigenvalues" and "projected" not in stack:
            spin = el.find("array/set/set")
            eig = np.array([[[float(x) for x in r.text.split()] for r in ks.findall("r")]
                            for ks in spin.findall("set")])
        if tag in ("projected", "dos", "dielectricfunction"):
            el.clear()
    if kpts is None or eig is None or rec is None or weights is None:
        sys.exit("could not read k-points / weights / eigenvalues / lattice from " + fname)
    return kpts, weights, rec, eig


def lsq(A, y):
    """least squares y = A p; returns p and standard errors of p."""
    p, res, rank, _ = np.linalg.lstsq(A, y, rcond=None)
    dof = max(len(y) - A.shape[1], 1)
    r = y - A.dot(p)
    s2 = r.dot(r) / dof
    try:
        cov = s2 * np.linalg.inv(A.T.dot(A))
        se = np.sqrt(np.abs(np.diag(cov)))
    except np.linalg.LinAlgError:
        se = np.full(A.shape[1], np.nan)
    return p, se


def fits(k, dE):
    """returns dict fit-name -> (w = 1/m, error of w, extra parameter)"""
    out = {}
    kk = k[:NFIT]
    p, se = lsq((C * kk ** 2)[:, None], dE[:NFIT])
    out["parab"] = (p[0], se[0], None)
    p, se = lsq(np.column_stack([C * k ** 2, k ** 4]), dE)
    out["quart"] = (p[0], se[0], p[1])
    # Kane: dE = C k^2 w - alpha dE^2   (linear in w and alpha)
    p, se = lsq(np.column_stack([C * k ** 2, -dE ** 2]), dE)
    out["kane"] = (p[0], se[0], p[1])
    return out


def tensor_from(w):
    W = np.zeros((3, 3))
    for d in "xyz":
        W[AX[d], AX[d]] = w[d]
    for d in ("xy", "xz", "yz"):
        i, j = AX[d[0]], AX[d[1]]
        W[i, j] = W[j, i] = w[d] - 0.5 * (W[i, i] + W[j, j])
    return W


def principal(W):
    lam, vec = np.linalg.eigh(W)
    order = np.argsort(-np.abs(lam))          # lightest mass first
    lam, vec = lam[order], vec[:, order]
    m = 1.0 / lam
    harm = 3.0 / np.sum(lam)
    geo = np.sign(np.prod(m)) * np.abs(np.prod(m)) ** (1.0 / 3.0)
    return m, vec, harm, geo


def main():
    fname = sys.argv[1] if len(sys.argv) > 1 else "vasprun.xml"
    if not os.path.exists(fname):
        sys.exit("file not found: " + fname)
    print("reading: " + fname)
    kpts, w, rec, eig = read_vasprun(fname)
    E, occ = eig[:, :, 0], eig[:, :, 1]
    B = 2.0 * np.pi * rec
    kc = kpts.dot(B)

    nocc = int(np.median((occ[w > 1e-12] > 0.5).sum(axis=1)))
    ivb, icb = nocc - 1, nocc
    print("k-points: %d (zero weight: %d); occupied bands: %d -> VB = band %d, CB = band %d"
          % (len(w), int((w < 1e-12).sum()), nocc, ivb + 1, icb + 1))

    ig = np.where(np.linalg.norm(kc, axis=1) < 1e-6)[0]
    if len(ig) == 0:
        sys.exit("Gamma point not found among the k-points")
    ig = ig[0]
    Eg_cb, Eg_vb = E[ig, icb], E[ig, ivb]
    print("at Gamma: VB = %.4f eV, CB = %.4f eV, direct gap at Gamma = %.4f eV"
          % (Eg_vb, Eg_cb, Eg_cb - Eg_vb))
    print("Kramers check at Gamma (should be ~0): CB pair split %.2e eV, VB pair split %.2e eV"
          % (abs(E[ig, icb + 1] - E[ig, icb]), abs(E[ig, ivb] - E[ig, ivb - 1])))
    vbm_all = E[w > 1e-12][occ[w > 1e-12] > 0.5].max()
    if vbm_all > Eg_vb + 1e-3:
        print("NOTE: the VBM of the run (%.4f eV) is NOT at Gamma (%.1f meV higher)."
              " Holes are fitted at the VBM (if the run has lines there)."
              % (vbm_all, 1000 * (vbm_all - Eg_vb)))

    # ---- where are the band edges? (all k-points of the run: mesh + zero weight)
    def edge_table(title, band, sign):
        e = E[:, band]
        order = np.argsort(sign * e)[:6]          # 6 best k-points
        ref = e[order[0]]
        print("\n" + title)
        print("  rank  k#   kx      ky      kz    (fractional)  |k|[1/A]  type   E[eV]     dE[meV]  on (0,0,t)?")
        for r, i in enumerate(order):
            on_line = abs(kpts[i, 0]) < 1e-6 and abs(kpts[i, 1]) < 1e-6
            print("  %3d  %3d  %7.4f %7.4f %7.4f      %8.4f   %-5s %9.4f  %8.1f   %s"
                  % (r + 1, i + 1, kpts[i, 0], kpts[i, 1], kpts[i, 2],
                     np.linalg.norm(kc[i]), "mesh" if w[i] > 1e-12 else "zero",
                     e[i], 1000 * (e[i] - ref), "yes" if on_line else "no"))
        return order[0]
    print("\nBAND EDGES OVER ALL K-POINTS OF THIS RUN")
    print("(the mesh is coarse: the true edge can lie between these points)")
    iv_edge = edge_table("highest valence band, 6 highest points (VBM candidates):", ivb, -1)
    ic_edge = edge_table("lowest conduction band, 6 lowest points (CBM candidates):", icb, +1)
    print("\n  VBM at k = (%.4f %.4f %.4f), CBM at k = (%.4f %.4f %.4f)"
          % (*kpts[iv_edge], *kpts[ic_edge]))
    print("  CBM at Gamma: %s" % ("yes" if np.linalg.norm(kc[ic_edge]) < 1e-6 else "NO"))
    print("  gap on these k-points = %.4f eV (%s)"
          % (E[ic_edge, icb] - E[iv_edge, ivb],
             "direct" if iv_edge == ic_edge else "indirect"))

    # ---- collect the six lines
    zero = np.where(w < 1e-12)[0]
    lines = {}
    for name, d in DIRS:
        u = np.array(d, float) / np.linalg.norm(d)
        sel = []
        for i in zero:
            kn = np.linalg.norm(kc[i])
            if kn < 1e-6 or kn > KMAX_G:
                continue
            if np.dot(kc[i], u) / kn > 1 - 1e-6:
                sel.append((kn, i))
        sel.sort()
        if len(sel) < NFIT + 1:
            sys.exit("direction %s: only %d points found" % (name, len(sel)))
        lines[name] = (np.array([s[0] for s in sel]), np.array([s[1] for s in sel]))
    print("points per direction: " + ", ".join("%s %d" % (n, len(lines[n][0])) for n, _ in DIRS)
          + "   (k max = %.3f 1/A)" % lines["x"][0][-1])

    results = {}
    datacols, dataheads = [], []
    vbm_at_gamma = not (vbm_all > Eg_vb + 1e-3)
    carriers = [("CB (electrons)", icb, +1.0)]
    if vbm_at_gamma:
        carriers.append(("VB (holes)", ivb, -1.0))
    else:
        print("VB at Gamma skipped: the VBM is not at Gamma (see the VBM section below).")
    for car, ib, sgn in carriers:
        wdir = {}
        for name, _ in DIRS:
            k, idx = lines[name]
            dE = sgn * (E[idx, ib] - E[ig, ib])
            wdir[name] = (k, dE, fits(k, dE))
            datacols += [k, dE]
            dataheads += ["k_%s_%s" % (car[:2], name), "dE_%s_%s" % (car[:2], name)]
        results[car] = wdir

    with open("mass_fit_results.dat", "w") as fo:
        def out(s=""):
            print(s)
            fo.write(s + "\n")

        for car, wdir in results.items():
            out("\n" + "=" * 74)
            out(car + "   masses in units of m0")
            out("=" * 74)
            out("  dir    m_parab        m_quart (+- se)      m_kane   alpha_kane[1/eV]")
            for name, _ in DIRS:
                f = wdir[name][2]
                wq, sq = f["quart"][0], f["quart"][1]
                mq_err = sq / wq ** 2 if wq != 0 else np.nan
                out("  %-4s %8.4f      %8.4f (+- %.4f)   %8.4f   %8.3f"
                    % (name, 1 / f["parab"][0], 1 / wq, mq_err, 1 / f["kane"][0], f["kane"][2]))

            tens = {}
            for ft in ("parab", "quart", "kane"):
                W = tensor_from({n: wdir[n][2][ft][0] for n, _ in DIRS})
                tens[ft] = (W,) + principal(W)
            W = tens["kane"][0]
            out("\n  inverse mass tensor W [1/m0] (Kane fit, Cartesian x y z of POSCAR):")
            for r in W:
                out("    %9.3f %9.3f %9.3f" % tuple(r))
            off = max(abs(W[0, 1]), abs(W[1, 2]))
            out("  monoclinic check (b along y): |W_xy|, |W_yz| = %.3f, %.3f  (should be ~0;"
                " W_xz may be nonzero)" % (abs(W[0, 1]), abs(W[1, 2])))
            if off > 0.05 * np.max(np.abs(np.diag(W))):
                out("  WARNING: W_xy or W_yz is not small. Check the directions / band crossing.")

            out("\n  principal masses        m1        m2        m3   harmonic  geometric")
            for ft in ("parab", "quart", "kane"):
                _, m, vec, harm, geo = tens[ft]
                out("    %-6s           %8.4f  %8.4f  %8.4f  %8.4f  %8.4f"
                    % (ft, m[0], m[1], m[2], harm, geo))
            allm = np.array([tens[ft][1] for ft in tens])
            allh = np.array([tens[ft][3] for ft in tens])
            allg = np.array([tens[ft][4] for ft in tens])
            out("    spread (max-min)  %8.4f  %8.4f  %8.4f  %8.4f  %8.4f"
                % tuple(list(np.ptp(allm, axis=0)) + [np.ptp(allh), np.ptp(allg)]))
            _, m, vec, harm, geo = tens["kane"]
            alph = np.mean([wdir[n][2]["kane"][2] for n, _ in DIRS])
            out("\n  RESULT (Kane fit, consistent with the hyperbolic model in brus.py;")
            out("          error = half the spread over the three fit types):")
            for i in range(3):
                out("    m%d = %.4f +- %.4f m0   axis (x y z) = (%6.3f %6.3f %6.3f)"
                    % (i + 1, m[i], np.ptp(allm[:, i]) / 2, *vec[:, i]))
            out("    harmonic mean  = %.4f +- %.4f m0   (use in brus.py)" % (harm, np.ptp(allh) / 2))
            out("    geometric mean = %.4f +- %.4f m0   (density of states)" % (geo, np.ptp(allg) / 2))
            out("    mean Kane alpha = %.3f 1/eV  (simple Kane model: alpha ~ 1/Eg)" % alph)
            if np.any(m < 0):
                out("    NOTE: negative mass = the band curves the other way in that direction"
                    " (not an extremum at Gamma).")

        # ---------------------------------------------------------- holes at the VBM
        mesh_idx = np.where(w > 1e-12)[0]
        i0 = mesh_idx[np.argmax(E[mesh_idx, ivb])]      # VBM mesh point = centre of the lines
        k0 = kc[i0]
        vlines = {}
        if np.linalg.norm(k0) > 1e-6:
            for name, d in DIRS:
                u = np.array(d, float) / np.linalg.norm(d)
                sel = [(0.0, i0)]
                for i in zero:
                    dv = kc[i] - k0
                    dn = np.linalg.norm(dv)
                    if dn < 1e-6 or dn > KMAX_V:
                        continue
                    if abs(np.dot(dv, u)) / dn > 1 - 1e-6:
                        sel.append((np.dot(dv, u), i))
                sel.sort()
                if len(sel) >= 5:
                    vlines[name] = (np.array([x[0] for x in sel]), np.array([x[1] for x in sel]))
        out("\n" + "=" * 74)
        out("VB (holes) AT THE VBM   k0 = (%.4f %.4f %.4f) fractional   masses in m0"
            % tuple(kpts[i0]))
        out("=" * 74)
        if len(vlines) < len(DIRS):
            out("  no zero-weight lines around the VBM in this run (made by tensor2.py);"
                " hole tensor at the VBM skipped.")
        else:
            Ev0 = E[i0, ivb]
            out("  dE = E(VBM) - E(k0 + q u);  fits: dE = C w q^2 + v q (+ c q^3 + b q^4)")
            out("  dir   n   m_parab   m_quart (+- se)    v[meV*A]   shift of true max q*[1/A]")
            vw = {"parab": {}, "quart": {}}
            for name, _ in DIRS:
                q, idx = vlines[name]
                dE = Ev0 - E[idx, ivb]
                near = np.argsort(np.abs(q))[:5]            # centre + 2 points per side
                p1, _ = lsq(np.column_stack([C * q[near] ** 2, q[near]]), dE[near])
                p2, se2 = lsq(np.column_stack([C * q ** 2, q, q ** 3, q ** 4]), dE)
                vw["parab"][name], vw["quart"][name] = p1[0], p2[0]
                qstar = -p2[1] / (2 * C * p2[0]) if p2[0] != 0 else np.nan
                out("  %-4s %2d  %8.4f  %8.4f (+- %.4f)  %9.3f   %9.4f"
                    % (name, len(q), 1 / p1[0], 1 / p2[0], se2[0] / p2[0] ** 2,
                       1000 * p2[1], qstar))
                datacols.extend([q, dE])
                dataheads.extend(["q_VBM_%s" % name, "dE_VBM_%s" % name])
                vlines[name] = (q, idx, dE, p2)
            tv = {}
            for ft in ("parab", "quart"):
                Wv = tensor_from(vw[ft])
                tv[ft] = (Wv,) + principal(Wv)
            Wv = tv["quart"][0]
            out("\n  inverse mass tensor W [1/m0] (quart fit):")
            for r in Wv:
                out("    %9.3f %9.3f %9.3f" % tuple(r))
            out("  monoclinic check (b along y): |W_xy|, |W_yz| = %.3f, %.3f  (should be ~0)"
                % (abs(Wv[0, 1]), abs(Wv[1, 2])))
            if max(abs(Wv[0, 1]), abs(Wv[1, 2])) > 0.05 * np.max(np.abs(np.diag(Wv))):
                out("  WARNING: W_xy or W_yz is not small.")
            out("\n  principal masses        m1        m2        m3   harmonic  geometric")
            for ft in ("parab", "quart"):
                _, m, vec, harm, geo = tv[ft]
                out("    %-6s           %8.4f  %8.4f  %8.4f  %8.4f  %8.4f"
                    % (ft, m[0], m[1], m[2], harm, geo))
            allm = np.array([tv[ft][1] for ft in tv])
            allh = np.array([tv[ft][3] for ft in tv])
            allg = np.array([tv[ft][4] for ft in tv])
            _, m, vec, harm, geo = tv["quart"]
            out("\n  RESULT for holes (parabolic band at the VBM; error = half the spread"
                " of the two fits):")
            for i in range(3):
                out("    m%d = %.4f +- %.4f m0   axis (x y z) = (%6.3f %6.3f %6.3f)"
                    % (i + 1, m[i], np.ptp(allm[:, i]) / 2, *vec[:, i]))
            out("    harmonic mean  = %.4f +- %.4f m0   (use in brus.py)" % (harm, np.ptp(allh) / 2))
            out("    geometric mean = %.4f +- %.4f m0   (density of states)" % (geo, np.ptp(allg) / 2))
            if np.any(m < 0):
                out("    NOTE: negative mass: the VBM mesh point is not a maximum in that direction.")
            results["VB (holes) at VBM"] = vlines

    nmax = max(len(c) for c in datacols)
    datacols = [np.concatenate([c, np.full(nmax - len(c), np.nan)]) for c in datacols]
    np.savetxt("mass_fit_data.dat", np.column_stack(datacols), fmt="%12.6f",
               header="  ".join(dataheads) + "   (k in 1/A, dE in eV; VB: dE = E(G)-E(k))")
    print("\nwritten: mass_fit_results.dat, mass_fit_data.dat")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not found, plot skipped")
        return
    cols = ["#1f4e79", "#b5442c", "#2f855a", "#7b4fa0", "#b7791f", "#4a5568"]
    vb_vbm = results.pop("VB (holes) at VBM", None)
    npan = len(results) + (1 if vb_vbm else 0)
    fig, axs = plt.subplots(1, npan, figsize=(5 * npan, 4.2))
    axs = np.atleast_1d(axs)
    if vb_vbm:
        ax = axs[-1]
        for c, (name, _) in zip(cols, DIRS):
            q, idx, dE, p2 = vb_vbm[name]
            ax.plot(q, 1000 * dE, "o", ms=4, color=c, label=name)
            qf = np.linspace(q.min(), q.max(), 100)
            ax.plot(qf, 1000 * (C * p2[0] * qf ** 2 + p2[1] * qf + p2[2] * qf ** 3 + p2[3] * qf ** 4),
                    "-", lw=1.2, color=c)
        ax.set_xlabel(r"$q$ from the VBM (1/$\mathrm{\AA}$)")
        ax.set_ylabel(r"$E_\mathrm{VBM} - E$ (meV)")
        ax.set_title("VB (holes) at the VBM", fontsize=10)
        ax.axhline(0, color="#bbbbbb", lw=0.6)
    for ax, (car, wdir) in zip(axs, results.items()):
        for c, (name, _) in zip(cols, DIRS):
            k, dE, f = wdir[name]
            ax.plot(k, 1000 * dE, "o", ms=4, color=c, label=name)
            kf = np.linspace(0, k[-1], 100)
            wq, bq = f["quart"][0], f["quart"][2]
            ax.plot(kf, 1000 * (C * wq * kf ** 2 + bq * kf ** 4), "-", lw=1.2, color=c)
            wk, al = f["kane"][0], f["kane"][2]
            y = C * wk * kf ** 2
            dk = (-1 + np.sqrt(1 + 4 * al * y)) / (2 * al) if abs(al) > 1e-9 else y
            ax.plot(kf, 1000 * dk, ":", lw=1.0, color=c)
        ax.set_xlabel(r"$|k|$ (1/$\mathrm{\AA}$)")
        ax.set_ylabel(r"$\Delta E$ (meV)")
        ax.set_title(car + " at Gamma", fontsize=10)
        ax.axhline(0, color="#bbbbbb", lw=0.6)
    axs[0].legend(frameon=False, fontsize=8, title="direction", title_fontsize=8)
    fig.text(0.5, 0.005, "points: HSE06+SOC;  solid: quadratic+quartic fit;  dotted: Kane fit",
             ha="center", fontsize=8, color="#555555")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig("mass_fit.png", dpi=200)
    plt.close(fig)
    print("plot: mass_fit.png")


if __name__ == "__main__":
    main()
