"""
bz_figure.py  -  Brillouin zone + band path figure for the band POSCAR cell.
Lattice: band POSCAR (the structure used for all calculations).
Fractional atomic positions: from the SeeK-path JSON (same P2_1/c structure).
High-symmetry points and path: SeeK-path (HPKOT convention, Hinuma et al. 2017).
"""
import json, sys
import numpy as np
import seekpath
from scipy.spatial import Voronoi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

LAT = np.array([[7.92873296, 0, 0], [0, 4.35731392, 0], [-4.78326152, 0, 7.60970491]])
d = json.load(open(sys.argv[1]))
pos = d["primitive_positions"]
num = [47 if s == "Ag" else 52 for s in d["primitive_symbols"]]
res = seekpath.get_path((LAT, pos, num), with_time_reversal=True)
P = np.array(res["primitive_lattice"])
print("spacegroup:", res["spacegroup_international"], res["bravais_lattice_extended"])
print("primitive lattice (should equal band POSCAR):\n", np.round(P, 5))
Brec = np.array(res["reciprocal_primitive_lattice"])          # rows, 2*pi included
PERM = [0, 2, 1]   # plot (x, z, y): b2 (monoclinic axis, along y) points up
Brec = Brec[:, PERM] if False else Brec
pts = {k: np.array(v).dot(Brec)[PERM] for k, v in res["point_coords"].items()}
path = res["path"]
print("path:", " ".join("%s-%s" % p for p in path))
for k in sorted(res["point_coords"]):
    print("  %-6s frac = (%8.4f %8.4f %8.4f)" % (k, *res["point_coords"][k]))

# Wigner-Seitz cell of the reciprocal lattice = first Brillouin zone
G = np.array([i * Brec[0] + j * Brec[1] + l * Brec[2]
              for i in range(-2, 3) for j in range(-2, 3) for l in range(-2, 3)])
vor = Voronoi(G)
i0 = int(np.argmin(np.linalg.norm(G, axis=1)))
faces = []
for (p1, p2), rv in zip(vor.ridge_points, vor.ridge_vertices):
    if i0 in (p1, p2) and -1 not in rv:
        faces.append(vor.vertices[rv][:, PERM])

def lab(s):
    s = s.replace("GAMMA", r"\Gamma")
    if "_" in s:
        a, b = s.split("_"); return r"$\mathrm{%s}_{%s}$" % (a, b) if a != r"\Gamma" else r"$\Gamma_{%s}$" % b
    return r"$%s$" % s if s == r"\Gamma" else r"$\mathrm{%s}$" % s

fig = plt.figure(figsize=(5.6, 5.6))
ax = fig.add_subplot(111, projection="3d")
pc = Poly3DCollection(faces, facecolor="#9db7d5", edgecolor="#3a4a5c", linewidths=0.7, alpha=0.18)
ax.add_collection3d(pc)
NUDGE = {"Z": (0.07, 0.0, -0.06), "B": (0.0, 0.0, -0.09), "GAMMA": (-0.02, 0.0, -0.03)}
onpath = set(sum(([a, b] for a, b in path), []))
for a, b in path:
    ab = np.array([pts[a], pts[b]])
    ax.plot(ab[:, 0], ab[:, 1], ab[:, 2], color="#b5442c", lw=2.0, zorder=10)
for k in onpath:
    v = pts[k]
    ax.scatter(*v, color="#b5442c", s=18, depthshade=False, zorder=11)
    off = 0.06 * (v / np.linalg.norm(v) if np.linalg.norm(v) > 1e-9 else np.array([-1, -1, -1]) / np.sqrt(3))
    off = off + np.array(NUDGE.get(k, (0, 0, 0)))
    ax.text(*(v + off), lab(k), fontsize=11, zorder=12)
for i, nm in enumerate(["b_1", "b_2", "b_3"]):
    v = Brec[i][PERM] * 0.66
    ax.quiver(0, 0, 0, *v, color="#1f4e79", lw=1.0, arrow_length_ratio=0.08)
    ax.text(*(v * 1.06), r"$\mathbf{%s}_%s$" % (nm[0], nm[2]), color="#1f4e79", fontsize=11)
allv = np.vstack(faces)
r = max(np.abs(allv).max(), 0.74 * np.linalg.norm(Brec, axis=1).max()) * 1.03
ax.set_xlim(-r, r); ax.set_ylim(-r, r); ax.set_zlim(-r, r)
ax.set_box_aspect((1, 1, 1), zoom=1.5)
ax.set_axis_off()
ax.view_init(elev=float(sys.argv[2]) if len(sys.argv) > 2 else 18, azim=float(sys.argv[3]) if len(sys.argv) > 3 else -62)
fig.tight_layout()
out = sys.argv[4] if len(sys.argv) > 4 else "Ag2Te_BZ"
fig.savefig(out + ".png", dpi=300, bbox_inches="tight")
fig.savefig(out + ".pdf", bbox_inches="tight")
print("written: Ag2Te_BZ.png, Ag2Te_BZ.pdf")
