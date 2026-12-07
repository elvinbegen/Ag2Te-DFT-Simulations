"""
make_kpoints_tensor.py
Builds the KPOINTS file for the effective mass tensor calculation
(zero-weight k-point method, HSE06+SOC).

KPOINTS = regular SCF mesh (from IBZKPT, with weights)
        + Gamma + 6 directions x NPTS points around Gamma (weight 0)
        + points on the line Gamma -> (0,0,1/2) to locate the VBM (weight 0)

Directions are Cartesian (same x, y, z axes as the POSCAR):
  x, y, z, (x+y)/sqrt2, (x+z)/sqrt2, (y+z)/sqrt2
These six directions are enough to determine the 6 independent
elements of the symmetric 3x3 inverse effective mass tensor.

Usage:
  python3 tensor.py POSCAR KPOINTS_or_IBZKPT
  POSCAR : the exact structure file the tensor run will use
  second : IBZKPT, or the KPOINTS of a zero-weight band run
           (only its non-zero-weight points, i.e. the SCF mesh, are kept)
Output:
  KPOINTS_tensor         -> rename to KPOINTS in the run folder
  tensor_kpoints_info.dat -> list of the zero-weight points (keep it, the
                             fit script will read it)
"""
import sys
import numpy as np

STEP = 0.005      # k step [1/A] (2*pi included, same convention as mass.py)
NPTS = 8          # points per direction (max k = STEP*NPTS = 0.04 1/A)

# extra zero-weight points on the line Gamma -> (0,0,1/2) (fractional),
# to locate the VBM (it was at (0,0,1/3) in the band structure)
VBM_LINE = [0.20 + 0.025 * i for i in range(11)]      # 0.200 ... 0.450

DIRS = [("x",  [1, 0, 0]), ("y",  [0, 1, 0]), ("z",  [0, 0, 1]),
        ("xy", [1, 1, 0]), ("xz", [1, 0, 1]), ("yz", [0, 1, 1])]


def read_lattice(fname):
    with open(fname) as f:
        lines = f.readlines()
    scale = float(lines[1].split()[0])
    A = np.array([[float(v) for v in lines[i].split()[:3]] for i in (2, 3, 4)])
    return scale * A                      # rows = a1, a2, a3 [A]


def read_mesh(fname):
    """Reads an IBZKPT file OR the KPOINTS file of a zero-weight band run.
    Keeps only the points with non-zero weight (= the SCF mesh)."""
    with open(fname) as f:
        lines = f.readlines()
    n = int(lines[1].split()[0])
    if not lines[2].strip().lower().startswith("r"):
        sys.exit("k-points are not in reciprocal (fractional) coordinates")
    pts = []
    for i in range(3, 3 + n):
        v = lines[i].split()
        if float(v[3]) != 0.0:
            pts.append((float(v[0]), float(v[1]), float(v[2]), v[3]))
    return pts


if len(sys.argv) != 3:
    sys.exit("usage: python3 tensor.py POSCAR KPOINTS_or_IBZKPT")

A = read_lattice(sys.argv[1])
B = 2.0 * np.pi * np.linalg.inv(A).T     # rows = b1, b2, b3 [1/A]
Binv = np.linalg.inv(B)
mesh = read_mesh(sys.argv[2])

# zero-weight points: Gamma + 6 directions x NPTS
zero = [("G", 0, 0.0, np.zeros(3))]
for name, d in DIRS:
    u = np.array(d, dtype=float)
    u = u / np.linalg.norm(u)
    for j in range(1, NPTS + 1):
        kc = j * STEP * u                 # Cartesian k [1/A]
        zero.append((name, j, j * STEP, kc))

for t in VBM_LINE:
    kc = np.array([0.0, 0.0, t]).dot(B)
    zero.append(("vbm", 0, t, kc))

# check: fractional -> Cartesian must give back the same point
for _, _, _, kc in zero:
    kf = kc.dot(Binv)
    assert np.allclose(kf.dot(B), kc, atol=1e-10)

ntot = len(mesh) + len(zero)
with open("KPOINTS_tensor", "w") as f:
    f.write("Mass tensor: SCF mesh (%d) + %d zero-weight points\n"
            % (len(mesh), len(zero)))
    f.write("%d\n" % ntot)
    f.write("Reciprocal lattice\n")
    for kx, ky, kz, w in mesh:
        f.write("%14.10f %14.10f %14.10f %8s\n" % (kx, ky, kz, w))
    for _, _, _, kc in zero:
        kf = np.round(kc.dot(Binv), 12) + 0.0
        f.write("%14.10f %14.10f %14.10f %8s\n" % (kf[0], kf[1], kf[2], "0"))

with open("KPOINTS_scf", "w") as f:
    f.write("SCF mesh only (%d points), for the PBE+SOC run\n" % len(mesh))
    f.write("%d\n" % len(mesh))
    f.write("Reciprocal lattice\n")
    for kx, ky, kz, w in mesh:
        f.write("%14.10f %14.10f %14.10f %8s\n" % (kx, ky, kz, w))

with open("tensor_kpoints_info.dat", "w") as f:
    f.write("# index_in_KPOINTS  dir  step  |k|[1/A]  kx  ky  kz [1/A, Cartesian]\n")
    f.write("# (for dir = vbm, the |k| column is the fractional coordinate t of (0,0,t))\n")
    for i, (name, j, kabs, kc) in enumerate(zero):
        f.write("%5d  %3s  %2d  %8.5f  %10.6f %10.6f %10.6f\n"
                % (len(mesh) + i + 1, name, j, kabs, kc[0], kc[1], kc[2]))

print("lattice (rows a1, a2, a3) [A]:")
print(A)
print("SCF mesh points       : %d (non-zero weight, sum of weights = %g)"
      % (len(mesh), sum(float(m[3]) for m in mesh)))
print("zero-weight points    : %d (Gamma + %d directions x %d + %d VBM-line points)"
      % (len(zero), len(DIRS), NPTS, len(VBM_LINE)))
print("total in KPOINTS      : %d" % ntot)
print("k step / max |k|      : %.4f / %.4f 1/A" % (STEP, STEP * NPTS))
print("written: KPOINTS_tensor, KPOINTS_scf, tensor_kpoints_info.dat")
