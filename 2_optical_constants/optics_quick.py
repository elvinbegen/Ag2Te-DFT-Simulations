"""
optics_quick.py
Preliminary analysis of a VASP LOPTICS run (HSE06+SOC, bulk beta-Ag2Te).

Reads the density-density dielectric tensor (independent-particle
approximation, no local-field effects) from vasprun.xml (full energy grid)
or, as a fallback, from OUTCAR (VASP writes only every 10th point there), then:
  - reports the energy grid (number of points, step, maximum energy),
  - gives eps_inf = eps1(omega -> 0) for each component and the trace average,
  - computes the orientation-averaged eps = (xx + yy + zz) / 3,
  - computes n and k of the BULK material (no scissor, no QD, no EMA yet),
  - writes tables and three plots.

Usage:
  python3 optics_quick.py              (reads vasprun.xml if present, else OUTCAR)
  python3 optics_quick.py vasprun.xml
  python3 optics_quick.py OUTCAR
"""
import os
import sys
import numpy as np

HC = 1239.84  # E [eV] * lambda [nm]


def read_block(lines, kind):
    """Return the first density-density table of the given kind
    ('IMAGINARY' or 'REAL') as an array with columns E, xx, yy, zz, xy, yz, zx."""
    for i, line in enumerate(lines):
        if ("frequency dependent" in line and kind in line
                and "DIELECTRIC FUNCTION" in line and "density-density" in line):
            data = []
            started = False
            for l in lines[i + 1:]:
                parts = l.split()
                if len(parts) == 7:
                    try:
                        data.append([float(p) for p in parts])
                        started = True
                        continue
                    except ValueError:
                        pass
                if started and len(parts) == 0:
                    break
            return np.array(data)
    sys.exit("table not found in OUTCAR: %s DIELECTRIC FUNCTION (density-density)" % kind)


def read_vasprun(fname):
    """Return (imag, real) arrays of the first <dielectricfunction> block in
    vasprun.xml (the density-density one if comments are present).
    Columns: E, xx, yy, zz, xy, yz, zx."""
    blocks = []          # list of (comment, imag_rows, real_rows)
    inside = False
    part = None
    comment = ""
    with open(fname) as f:
        for line in f:
            s = line.strip()
            if s.startswith("<dielectricfunction"):
                inside = True
                comment = s
                imag, real = [], []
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


if len(sys.argv) > 1:
    fname = sys.argv[1]
else:
    fname = "vasprun.xml" if os.path.exists("vasprun.xml") else "OUTCAR"
print("reading: " + fname)

if fname.endswith(".xml"):
    im, re = read_vasprun(fname)
else:
    with open(fname) as f:
        lines = f.readlines()
    im = read_block(lines, "IMAGINARY")
    re = read_block(lines, "REAL")
E = im[:, 0]
if len(re) != len(im) or not np.allclose(re[:, 0], E):
    sys.exit("REAL and IMAGINARY tables have different energy grids")

names = ["xx", "yy", "zz", "xy", "yz", "zx"]
e2 = {n: im[:, j + 1] for j, n in enumerate(names)}
e1 = {n: re[:, j + 1] for j, n in enumerate(names)}
e1_avg = (e1["xx"] + e1["yy"] + e1["zz"]) / 3.0
e2_avg = (e2["xx"] + e2["yy"] + e2["zz"]) / 3.0

eps = e1_avg + 1j * e2_avg
nk = np.sqrt(eps)                 # principal root: n >= 0, k >= 0 for e2 >= 0
n_ref, k_ref = nk.real, nk.imag

# ---------------- report ----------------
step = E[1] - E[0]
print("\nENERGY GRID")
print("  points = %d,  step = %.4f eV,  last E = %.2f eV" % (len(E), step, E[-1]))
if step > 0.02:
    print("  WARNING: step > 0.02 eV. The near-gap region is poorly resolved.")
    if not fname.endswith(".xml"):
        print("           OUTCAR keeps only every 10th point: try vasprun.xml first.")
    print("           Otherwise rerun with NEDOS >= %d." % int(np.ceil(E[-1] / 0.01)))

print("\nSTATIC (HIGH-FREQUENCY) DIELECTRIC CONSTANT, eps1(omega -> 0)")
print("  (independent particle, no local-field effects)")
for n in ["xx", "yy", "zz", "zx"]:
    print("  eps_inf_%s = %8.2f" % (n, e1[n][0]))
print("  trace average (xx+yy+zz)/3 = %8.2f" % e1_avg[0])
print("  value used so far in brus.py (from literature) = 16")

print("\nSYMMETRY CHECK (monoclinic, unique axis along y: xy and yz should be ~0)")
print("  max |eps2_xy| = %.4f,  max |eps2_yz| = %.4f,  max |eps2_zx| = %.4f"
      % (np.abs(e2["xy"]).max(), np.abs(e2["yz"]).max(), np.abs(e2["zx"]).max()))

print("\nORIENTATION-AVERAGED BULK OPTICAL CONSTANTS (no scissor, no QD)")
print("   E[eV]   lambda[nm]   eps1      eps2       n        k")
every = max(1, int(round(0.05 / step)))      # print about every 0.05 eV
for i in range(0, len(E), every):
    if 0 < E[i] <= 3.0:
        print("  %6.3f   %8.0f  %8.3f  %8.3f  %7.3f  %7.3f"
              % (E[i], HC / E[i], e1_avg[i], e2_avg[i], n_ref[i], k_ref[i]))

# ---------------- files ----------------
out = np.column_stack([E, e1_avg, e2_avg, n_ref, k_ref])
np.savetxt("eps_avg_bulk.dat", out, fmt="%12.6f",
           header="E[eV]  eps1_avg  eps2_avg  n  k   (HSE06+SOC, IPA, bulk, no scissor)")
np.savetxt("eps_tensor_bulk.dat",
           np.column_stack([E] + [e1[n] for n in names] + [e2[n] for n in names]),
           fmt="%12.6f",
           header="E[eV]  eps1: xx yy zz xy yz zx   eps2: xx yy zz xy yz zx")
print("\nwritten: eps_avg_bulk.dat, eps_tensor_bulk.dat")

# ---------------- plots ----------------
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    note = "HSE06+SOC, IPA, bulk; grid step %.3f eV" % step

    fig, ax = plt.subplots(2, 1, figsize=(7, 7), sharex=True)
    for n, st in [("xx", "-"), ("yy", "-"), ("zz", "-"), ("zx", "--")]:
        ax[0].plot(E, e2[n], st, label=n)
        ax[1].plot(E, e1[n], st, label=n)
    ax[0].plot(E, e2_avg, "k-", lw=2, label="average")
    ax[1].plot(E, e1_avg, "k-", lw=2, label="average")
    ax[0].set_ylabel("Im eps (eps2)")
    ax[1].set_ylabel("Re eps (eps1)")
    ax[1].set_xlabel("photon energy [eV]")
    ax[1].set_xlim(0, 6)
    ax[0].legend(fontsize=8)
    ax[0].set_title(note, fontsize=9)
    plt.tight_layout()
    plt.savefig("eps_tensor_bulk.png", dpi=200)
    plt.close()

    fig, ax = plt.subplots(figsize=(7, 4.5))
    m = (E > 0) & (HC / np.where(E > 0, E, 1) >= 600) & (HC / np.where(E > 0, E, 1) <= 2200)
    lam = HC / E[m]
    mk = "o-" if m.sum() < 40 else "-"
    ax.plot(lam, n_ref[m], mk, label="n")
    ax.plot(lam, k_ref[m], mk, label="k")
    ax.axvline(1550, color="gray", ls=":", lw=0.8)
    ax.set_xlabel("wavelength [nm]")
    ax.set_ylabel("n, k (bulk, orientation-averaged)")
    ax.set_title(note + "\nbulk only: no scissor, no QD confinement, no EMA", fontsize=9)
    ax.legend()
    plt.tight_layout()
    plt.savefig("nk_bulk.png", dpi=200)
    plt.close()
    print("plots saved: eps_tensor_bulk.png, nk_bulk.png")
except ImportError:
    print("matplotlib not found, plots skipped")
