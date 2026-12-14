import numpy as np

HB = 3.80998  # hbar^2 / (2 m0)  [eV * A^2]

# ---------- read VASP files ----------
def read_eigenval(fn="EIGENVAL"):
    L = open(fn).readlines()
    nk, nb = int(L[5].split()[1]), int(L[5].split()[2])
    k, w, E, occ, i = [], [], [], [], 6
    for _ in range(nk):
        i += 1
        p = L[i].split()
        k.append([float(x) for x in p[:3]])
        w.append(float(p[3]))
        i += 1
        E.append([float(L[i + b].split()[1]) for b in range(nb)])
        occ.append([float(L[i + b].split()[2]) for b in range(nb)])
        i += nb
    return np.array(k), np.array(w), np.array(E), np.array(occ)

def reciprocal(fn="POSCAR"):
    L = open(fn).readlines()
    s = float(L[1].split()[0])
    A = np.array([[float(x) for x in L[j].split()[:3]] for j in (2, 3, 4)]) * s
    return 2 * np.pi * np.linalg.inv(A).T

k, w, E, occ = read_eigenval()
kc = k.dot(reciprocal())                   # k-points in Cartesian units [1/A]
nocc = int((occ[0] > 0.5).sum())
CB, VB = E[:, nocc], E[:, nocc - 1]        # conduction / valence band edges
path = set(np.where(w == 0)[0].tolist())   # band-path points (zero weight)

# ---------- follow a band along the path, away from the extremum ----------
def walk(start, step, maxpts=15):
    idx, d_prev, j = [start], 0.0, start + step
    while j in path and len(idx) < maxpts:
        d = np.linalg.norm(kc[j] - kc[start])
        if d <= d_prev + 1e-9:
            break
        idx.append(j)
        d_prev, j = d, j + step
    return idx

# ---------- fit one direction: parabolic and hyperbolic (Kane) ----------
def fit(idx, band, sign, emax):
    dk = np.linalg.norm(kc[idx] - kc[idx[0]], axis=1)
    dE = sign * (band[idx] - band[idx[0]])
    m = (dE > 1e-6) & (dE <= emax)
    n = int(m.sum())
    if n < 2:
        return None
    x, y = dE[m], dk[m] ** 2
    m_par = HB * (x * y).sum() / (x * x).sum()
    p1, p2 = np.linalg.lstsq(np.vstack([x, x ** 2]).T, y, rcond=-1)[0]
    kane_ok = p2 > 1e-12
    E0 = p1 / p2 if kane_ok else float("inf")
    return n, m_par, HB * p1, E0, kane_ok

# ---------- collect all directions starting from given points ----------
def collect(band, sign, starts, emax):
    rows = []
    for s in starts:
        for step in (1, -1):
            idx = walk(s, step)
            if len(idx) < 3:
                continue
            r = fit(idx, band, sign, emax)
            if r is not None:
                rows.append((k[idx[-1]],) + r)
    return rows

# ---------- reduce to a single mass (harmonic mean of 1/m) ----------
def single_mass(title, rows, emax, use_kane):
    print("\n" + title + "   [window %.1f eV, %s mass]"
          % (emax, "Kane" if use_kane else "parabolic"))
    print("  %-24s %3s %9s %9s %9s" % ("direction (frac.)", "n", "m_par", "m_kane", "E0 [eV]"))
    inv = []
    for kend, n, mp, mk, E0, ok in rows:
        print("  %-24s %3d %9.4f %9.4f %9.3f" % (np.round(kend, 3), n, mp, mk, E0))
        m_used = mk if (use_kane and ok) else mp
        inv.append(1.0 / m_used)
    inv = np.array(inv)
    m_avg = 1.0 / inv.mean()
    print("  -> single mass (harmonic mean) = %.4f m0" % m_avg)
    print("     range over directions       = %.4f ... %.4f m0"
          % (1.0 / inv.max(), 1.0 / inv.min()))
    return m_avg

# ---------- run ----------
gammas = [g for g in sorted(path) if np.allclose(k[g], 0, atol=1e-6)]
p = sorted(path)
vbm = p[int(np.argmax(VB[p]))]

for emax in (0.6, 1.0):
    single_mass("ELECTRON (conduction band, from Gamma)",
                collect(CB, +1, gammas, emax), emax, use_kane=True)

for emax in (0.6, 1.0):
    single_mass("HOLE (valence band, from VBM)",
                collect(VB, -1, [vbm], emax), emax, use_kane=False)