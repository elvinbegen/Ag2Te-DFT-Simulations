"""
tensor2.py
KPOINTS for the second effective mass tensor run (zero-weight k-point method,
HSE06+SOC). Same run as mass_tensor2 (same INCAR, POSCAR and SCF mesh); only
the zero-weight points change.

KPOINTS = SCF mesh (non-zero weights, taken from the old KPOINTS or IBZKPT)
        + electrons: 6 directions x NPTS_E points from Gamma, step STEP_E
          (5 times smaller than in the first run, so that the first points
          lie inside the region where the conduction band is parabolic)
        + holes: 6 directions x NPTS_H points on EACH side of the VBM
          K_VBM, step STEP_H (the VBM is not a high-symmetry point, so the
          band need not be symmetric around it)

Directions are Cartesian (same x, y, z as the POSCAR):
  x, y, z, (x+y)/sqrt2, (x+z)/sqrt2, (y+z)/sqrt2

Why a larger step for the holes: the hole is heavy (~2.5 m0). With
0.001 1/A the energy change would be ~1e-6 eV, inside the numerical noise.
With 0.01 1/A it is 0.15 meV at the first point and ~1.4 meV at 0.03 1/A.

Usage
  python3 tensor2.py POSCAR KPOINTS_of_mass_tensor2
  POSCAR : the exact structure file of the run (the band POSCAR)
  second : the KPOINTS of the first tensor run (or IBZKPT); only its
           non-zero-weight points (the SCF mesh) are kept

Output
  KPOINTS_tensor2           -> copy as KPOINTS into the new run folder
  tensor2_kpoints_info.dat  -> list of the zero-weight points (for checking)
"""
import sys
import numpy as np

STEP_E = 0.001          # electron step [1/A], 2*pi included
NPTS_E = 6              # points per direction (max 0.006 1/A)
K_VBM = [0.0, 0.0, 1.0 / 3.0]   # VBM, fractional (found in the first tensor run)
STEP_H = 0.01           # hole step [1/A]
NPTS_H = 3              # points per side and direction (max +-0.03 1/A)

DIRS = [("x",  [1, 0, 0]), ("y",  [0, 1, 0]), ("z",  [0, 0, 1]),
        ("xy", [1, 1, 0]), ("xz", [1, 0, 1]), ("yz", [0, 1, 1])]


def read_lattice(fname):
    with open(fname) as f:
        lines = f.readlines()
    scale = float(lines[1].split()[0])
    A = np.array([[float(v) for v in lines[i].split()[:3]] for i in (2, 3, 4)])
    return scale * A                      # rows = a1, a2, a3 [A]


def read_mesh(fname):
    """non-zero-weight points of an explicit k-point list (IBZKPT or KPOINTS)"""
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
    sys.exit("usage: python3 tensor2.py POSCAR KPOINTS_of_mass_tensor2")

A = read_lattice(sys.argv[1])
B = 2.0 * np.pi * np.linalg.inv(A).T     # rows = b1, b2, b3 [1/A]
Binv = np.linalg.inv(B)
mesh = read_mesh(sys.argv[2])

k0f = np.array(K_VBM)
if not any(np.allclose(k0f, m[:3], atol=1e-6) for m in mesh):
    print("WARNING: the VBM point %s is not in the SCF mesh. The fit uses the mesh point"
          " with the highest valence band as the centre; check the result." % K_VBM)
k0 = k0f.dot(B)

zero = []                                # (group, dir, signed step, Cartesian k)
for name, d in DIRS:
    u = np.array(d, float) / np.linalg.norm(d)
    for j in range(1, NPTS_E + 1):
        zero.append(("CB", name, j * STEP_E, j * STEP_E * u))
for name, d in DIRS:
    u = np.array(d, float) / np.linalg.norm(d)
    for j in list(range(-NPTS_H, 0)) + list(range(1, NPTS_H + 1)):
        zero.append(("VB", name, j * STEP_H, k0 + j * STEP_H * u))

for _, _, _, kc in zero:                 # fractional <-> Cartesian round trip
    assert np.allclose(kc.dot(Binv).dot(B), kc, atol=1e-10)

ntot = len(mesh) + len(zero)
with open("KPOINTS_tensor2", "w") as f:
    f.write("Mass tensor 2: SCF mesh (%d) + %d zero-weight points (CB at Gamma, VB at VBM)\n"
            % (len(mesh), len(zero)))
    f.write("%d\n" % ntot)
    f.write("Reciprocal lattice\n")
    for kx, ky, kz, w in mesh:
        f.write("%14.10f %14.10f %14.10f %8s\n" % (kx, ky, kz, w))
    for _, _, _, kc in zero:
        kf = np.round(kc.dot(Binv), 12) + 0.0
        f.write("%14.10f %14.10f %14.10f %8s\n" % (kf[0], kf[1], kf[2], "0"))

with open("tensor2_kpoints_info.dat", "w") as f:
    f.write("# index_in_KPOINTS  group  dir  signed_step[1/A]  kx ky kz [1/A, Cartesian]\n")
    f.write("# CB: measured from Gamma;  VB: measured from the VBM %s (fractional)\n" % K_VBM)
    for i, (g, name, s, kc) in enumerate(zero):
        f.write("%5d  %2s  %3s  %8.4f  %10.6f %10.6f %10.6f\n"
                % (len(mesh) + i + 1, g, name, s, kc[0], kc[1], kc[2]))

print("lattice (rows a1, a2, a3) [A]:")
print(A)
print("SCF mesh points  : %d (sum of weights = %g)"
      % (len(mesh), sum(float(m[3]) for m in mesh)))
print("electron points  : %d  (6 directions x %d from Gamma, step %.4f, max %.4f 1/A)"
      % (6 * NPTS_E, NPTS_E, STEP_E, STEP_E * NPTS_E))
print("hole points      : %d  (6 directions x 2 x %d around VBM %s, step %.3f, max +-%.3f 1/A)"
      % (12 * NPTS_H, NPTS_H, [round(x, 4) for x in K_VBM], STEP_H, STEP_H * NPTS_H))
print("VBM in Cartesian : (%.4f %.4f %.4f) 1/A, |k| = %.4f 1/A" % (*k0, np.linalg.norm(k0)))
print("total in KPOINTS : %d  (first tensor run: 77)" % ntot)
print("written: KPOINTS_tensor2, tensor2_kpoints_info.dat")
