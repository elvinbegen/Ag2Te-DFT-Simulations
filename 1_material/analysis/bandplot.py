"""
bandplot.py
Band-structure figure for a hybrid (HSE06+SOC) band calculation done with the
zero-weight k-point method (also works for an ordinary line-mode run).

What it does
  - Reads k-points, weights, eigenvalues, occupations and the reciprocal
    lattice from vasprun.xml (memory-friendly streaming parser).
  - Keeps only the zero-weight k-points (the path). If no zero-weight points
    exist (line-mode run), all k-points are used.
  - Builds the k-distance axis in 1/Angstrom (2*pi included). A jump between
    two path segments (e.g. "Y2|C") gets zero length on the axis.
  - Labels the high-symmetry points from KPATH.in (VASPKIT format, the file
    used to make the band KPOINTS). Without KPATH.in the segment ends get
    ticks without names; their fractional coordinates are printed so you can
    pass names with --labels.
  - Puts the VBM at 0 eV (VBM taken over ALL k-points of the run, mesh + path),
    reports the gap (indirect and smallest direct gap along the path) and
    marks VBM and CBM on the figure.

Usage
  python3 bandplot.py                       (vasprun.xml and KPATH.in in this folder)
  python3 bandplot.py vasprun.xml --kpath KPATH.in --emin -2 --emax 2
  python3 bandplot.py vasprun.xml --labels "G Y A B D E C Z"   (if no KPATH.in)
  python3 bandplot.py vasprun.xml --out band_HSE06_SOC --title "HSE06+SOC"

Output
  <out>.png (300 dpi), <out>.pdf (vector, for the thesis),
  <out>_data.dat (k-distance and all band energies, E - VBM)
  <out>_ticks.dat (tick positions and labels)
"""
import argparse
import os
import re
import sys
import xml.etree.ElementTree as ET
import numpy as np


# ----------------------------------------------------------------- reading
def read_vasprun(fname):
    kpts = weights = rec = eig = None
    efermi = None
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
                            for ks in spin.findall("set")])   # [k, band, (E, occ)]
        elif tag == "i" and el.get("name") == "efermi":
            efermi = float(el.text)
        if tag in ("projected", "dos", "dielectricfunction", "partial", "total"):
            el.clear()
    if kpts is None or eig is None or rec is None:
        sys.exit("could not read k-points / eigenvalues / reciprocal lattice from " + fname)
    if weights is None:
        weights = np.ones(len(kpts))
    return kpts, weights, rec, eig, efermi


def read_kpath(fname):
    """VASPKIT KPATH.in (line mode, reciprocal): returns list of segments
    [((k1, label1), (k2, label2)), ...]."""
    pts = []
    with open(fname) as f:
        lines = f.readlines()
    for l in lines[4:]:
        p = l.split()
        if len(p) < 3:
            continue
        try:
            k = np.array([float(x) for x in p[:3]])
        except ValueError:
            continue
        lab = p[3] if len(p) > 3 else "?"
        lab = lab.lstrip("!").strip()
        pts.append((k, lab))
    if len(pts) % 2:
        sys.exit("KPATH.in: odd number of points, expected pairs (segment start/end)")
    return [(pts[i], pts[i + 1]) for i in range(0, len(pts), 2)]


def pretty(lab):
    """GAMMA -> Gamma symbol, Y_2 / Y2 -> Y with subscript 2."""
    u = lab.upper().replace("\\", "")
    if u in ("G", "GAMMA", "Γ"):
        return r"$\Gamma$"
    m = re.match(r"^([A-Za-z]+?)_?\{?(\d+)\}?$", lab)
    if m:
        return r"$\mathrm{%s}_{%s}$" % (m.group(1), m.group(2))
    return r"$\mathrm{%s}$" % lab


# ----------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description="band-structure figure from vasprun.xml")
    ap.add_argument("file", nargs="?", default="vasprun.xml")
    ap.add_argument("--kpath", default="KPATH.in")
    ap.add_argument("--labels", help='names of the tick points in order, e.g. "G Y A B"')
    ap.add_argument("--emin", type=float, default=-2.0)
    ap.add_argument("--emax", type=float, default=2.0)
    ap.add_argument("--out", default="band_structure")
    ap.add_argument("--title", default="")
    ap.add_argument("--gap-label", action="store_true",
                    help="write Eg in the figure (default: no; give Eg in the caption)")
    a = ap.parse_args()

    if not os.path.exists(a.file):
        sys.exit("file not found: " + a.file)
    print("reading: " + a.file)
    kpts, w, rec, eig, efermi = read_vasprun(a.file)
    E_all, occ_all = eig[:, :, 0], eig[:, :, 1]
    nk, nb = E_all.shape
    print("k-points: %d (zero weight: %d), bands: %d" % (nk, int((w < 1e-12).sum()), nb))

    # ---- band edges over ALL k-points (mesh + path)
    occ_mask = occ_all > 0.5
    vbm = E_all[occ_mask].max()
    cbm = E_all[~occ_mask].min()
    nocc = occ_mask.sum(axis=1)
    if nocc.min() != nocc.max():
        print("WARNING: number of occupied bands changes between k-points (%d..%d):"
              " metallic or partially occupied states." % (nocc.min(), nocc.max()))
    ivb = int(np.median(nocc)) - 1           # index of the highest valence band
    print("occupied bands: %d  (highest valence band = band %d)" % (ivb + 1, ivb + 1))

    # ---- path k-points
    path = np.where(w < 1e-12)[0]
    if len(path) == 0:
        path = np.arange(nk)
        print("no zero-weight k-points: using all k-points as the path (line-mode run)")
    kf = kpts[path]
    B = 2.0 * np.pi * rec                    # rows = b1, b2, b3 in 1/Angstrom
    kc = kf.dot(B)
    E = E_all[path] - vbm

    # ---- segments and labels
    segs = None
    if os.path.exists(a.kpath):
        segs = read_kpath(a.kpath)
        print("labels from: " + a.kpath + "  (%d segments)" % len(segs))
    vert = []                                 # unique vertices (k, label)
    if segs:
        for s in segs:
            for k, lab in s:
                if not any(np.allclose(k, v[0], atol=1e-4) for v in vert):
                    vert.append((k, lab))

    def label_of(k):
        for v, lab in vert:
            if np.allclose(k, v, atol=1e-4):
                return lab
        return None

    def is_segment(k1, k2):
        for (a1, _), (a2, _) in segs:
            if (np.allclose(k1, a1, atol=1e-4) and np.allclose(k2, a2, atol=1e-4)) or \
               (np.allclose(k1, a2, atol=1e-4) and np.allclose(k2, a1, atol=1e-4)):
                return True
        return False

    labs = [label_of(k) for k in kf] if vert else [None] * len(kf)
    d = np.linalg.norm(np.diff(kc, axis=0), axis=1)
    step = np.median(d[d > 1e-8]) if (d > 1e-8).any() else 1.0
    jump = np.zeros(len(d), bool)
    for i in range(len(d)):
        if vert and labs[i] and labs[i + 1] and d[i] > 1e-8:
            jump[i] = not is_segment(kf[i], kf[i + 1])
        else:
            jump[i] = d[i] > 3.0 * step
    d[jump] = 0.0
    x = np.concatenate([[0.0], np.cumsum(d)])
    if vert and not any(labs):
        print("WARNING: no path k-point matches a KPATH.in vertex. Is KPATH.in from the same cell?")

    # tick positions: path ends, jumps, labelled points
    corners = []
    if not vert:                              # no KPATH.in: a corner = change of direction
        dk = np.diff(kc, axis=0)
        for i in range(1, len(dk)):
            if jump[i - 1] or jump[i]:
                continue
            a1, a2 = dk[i - 1], dk[i]
            n1, n2 = np.linalg.norm(a1), np.linalg.norm(a2)
            if n1 < 1e-8 or n2 < 1e-8:        # repeated point = segment boundary
                corners.append(i)
            elif np.dot(a1, a2) / (n1 * n2) < 0.9998:
                corners.append(i)
    tick_idx = sorted(set([0, len(x) - 1] + corners + [i for i in range(len(d)) if jump[i]]
                          + [i + 1 for i in range(len(d)) if jump[i]]
                          + [i for i, l in enumerate(labs) if l]))
    ticks = {}
    for i in tick_idx:
        key = next((t for t in ticks if abs(t - x[i]) < 1e-6), x[i])
        ticks.setdefault(key, [])
        name = labs[i]
        if name is None:
            name = "k%d" % (len(ticks))
        if name not in ticks[key]:
            ticks[key].append(name)
    tx = sorted(ticks)
    if a.labels:
        names = a.labels.split()
        if len(names) != len(tx):
            print("WARNING: --labels has %d names but there are %d ticks; names ignored"
                  % (len(names), len(tx)))
        else:
            ticks = {t: n.split("|") for t, n in zip(tx, names)}
    tl = ["|".join(pretty(n) for n in ticks[t]) for t in tx]
    if not vert and not a.labels:
        print("\nno KPATH.in: tick points (fractional coordinates) - name them with --labels")
        for t in tx:
            i = int(np.argmin(np.abs(x - t)))
            print("  x = %.4f  k = (%.4f %.4f %.4f)" % (t, *kf[i]))

    # ---- gaps
    vb, cb = E[:, ivb], E[:, ivb + 1]
    iv = int(np.argmax(vb))
    # the CBM can appear at several equivalent points (e.g. every Gamma on the path):
    # mark the one closest to the VBM, so the indirect gap is visible in the figure
    cand = np.where(cb < cb.min() + 1e-3)[0]
    ic = int(cand[np.argmin(np.abs(cand - iv))])
    dir_gap = cb - vb
    idg = int(np.argmin(dir_gap))
    print("\nBAND EDGES (E = 0 at the VBM over all k-points of the run)")
    print("  gap over all k-points (mesh + path): Eg = %.4f eV" % (cbm - vbm))
    print("  along the path: VBM %.4f eV at k = (%.4f %.4f %.4f)" % (vb[iv], *kf[iv]))
    print("                  CBM %.4f eV at k = (%.4f %.4f %.4f)" % (cb[ic], *kf[ic]))
    print("                  gap along path = %.4f eV (%s)"
          % (cb[ic] - vb[iv], "direct" if np.allclose(kf[iv], kf[ic]) else "indirect"))
    print("  smallest direct gap along path = %.4f eV at k = (%.4f %.4f %.4f)"
          % (dir_gap[idg], *kf[idg]))
    if vb[iv] < -1e-4 or cb[ic] > (cbm - vbm) + 1e-4:
        print("  NOTE: the true band edge lies on a mesh k-point that is not on the path.")
    if efermi is not None:
        print("  (E_fermi in vasprun = %.4f eV; VBM = %.4f eV)" % (efermi, vbm))

    # ---- files
    np.savetxt(a.out + "_data.dat", np.column_stack([x, kf, E]), fmt="%11.5f",
               header="k-distance[1/A]  kx ky kz (fractional)  bands 1..%d: E-VBM [eV]" % nb)
    with open(a.out + "_ticks.dat", "w") as f:
        for t in tx:
            f.write("%10.5f  %s\n" % (t, "|".join(ticks[t])))

    # ---- figure
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 11, "axes.linewidth": 0.8,
                         "xtick.major.width": 0.8, "ytick.major.width": 0.8})
    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    COL_V, COL_C = "#1f4e79", "#b5442c"
    # draw each continuous piece separately (no line across a jump)
    starts = [0] + [i + 1 for i in range(len(d)) if jump[i]]
    ends = [i + 1 for i in range(len(d)) if jump[i]] + [len(x)]
    for s, e in zip(starts, ends):
        for b in range(nb):
            col = COL_V if b <= ivb else COL_C
            ax.plot(x[s:e], E[s:e, b], color=col, lw=1.1, solid_capstyle="round")
    for t in tx:
        ax.axvline(t, color="#9a9a9a", lw=0.6, zorder=0)
    ax.axhline(0.0, color="#555555", lw=0.7, ls="--", zorder=0)
    ax.plot(x[iv], vb[iv], "o", ms=6, mfc="white", mec=COL_V, mew=1.4, zorder=5, clip_on=False)
    ax.plot(x[ic], cb[ic], "o", ms=6, mfc="white", mec=COL_C, mew=1.4, zorder=5, clip_on=False)
    if a.gap_label:
        # the band gap region is empty at every k, so the label can sit there safely
        kind = "direct" if np.allclose(kf[iv], kf[ic]) else "indirect"
        ax.text(0.5 * (x[0] + x[-1]), 0.5 * (cb[ic] + vb[iv]),
                r"$E_g$ = %.2f eV (%s)" % (cb[ic] - vb[iv], kind),
                fontsize=9, ha="center", va="center", color="#333333")
    ax.set_xticks(tx)
    ax.set_xticklabels(tl)
    ax.set_xlim(x[0], max(x[-1], tx[-1]))
    ax.set_ylim(a.emin, a.emax)
    ax.set_ylabel(r"$E - E_\mathrm{VBM}$ (eV)")
    if a.title:
        ax.set_title(a.title, fontsize=11)
    fig.tight_layout()
    fig.savefig(a.out + ".png", dpi=300)
    fig.savefig(a.out + ".pdf")
    plt.close(fig)
    print("\nwritten: %s.png, %s.pdf, %s_data.dat, %s_ticks.dat" % ((a.out,) * 4))


if __name__ == "__main__":
    main()
