# Diagnostic and archived scripts

These scripts were used to investigate the band edges of β-Ag₂Te. Their results are reported in the thesis as findings on the electronic structure, but they are **not** used to produce the inputs of the QD model. They are kept for reproducibility.

## 1. tensor.py — k-points for the first effective-mass tensor run

**Purpose.** Builds a KPOINTS file for an HSE06+SOC zero-weight run that samples short lines around Γ, from which the inverse effective-mass tensor can be obtained by finite differences.

**What it does.**
- Reads the lattice from POSCAR and the SCF mesh (non-zero-weight points) from IBZKPT or from the KPOINTS of a zero-weight band run.
- Adds, with zero weight: Γ; 8 points with step 0.005 Å⁻¹ (2π included) along six Cartesian directions x, y, z, (x+y)/√2, (x+z)/√2, (y+z)/√2; and points on the line Γ → (0, 0, 1/2) to locate the VBM.
- Six directions are enough to determine the six independent elements of the symmetric 3 × 3 tensor.

**Usage.** `python3 tensor.py POSCAR IBZKPT_or_KPOINTS` → `KPOINTS_tensor` (rename to KPOINTS), `tensor_kpoints_info.dat` (list of the zero-weight points).

## 2. tensor2.py — k-points for the second tensor run

**Purpose.** Same idea with smaller steps, to test whether the scatter of the first run was caused by a too-large step.

**What it does.** Conduction band: 6 directions × 6 points from Γ with step 0.001 Å⁻¹. Valence band: 6 directions × 3 points on each side of K_VBM = (0, 0, 1/3) with step 0.01 Å⁻¹ (the hole is heavy; with 0.001 Å⁻¹ its energy change would be ~1 µeV, inside the numerical noise). Points on both sides are needed because (0, 0, 1/3) is not a high-symmetry point. 28 SCF points + 100 zero-weight points.

**Usage.** `python3 tensor2.py POSCAR KPOINTS_of_first_tensor_run` → `KPOINTS_tensor2`, `tensor2_kpoints_info.dat`.

## 3. mass_fit.py — tensor analysis

**What it does.**
1. Finds the zero-weight lines in `vasprun.xml`; ΔE = E(k) − E(Γ) for the CB and E(Γ) − E(k) for the VB.
2. Three fits per direction: parabola (first points), ΔE = Ck²/m + bk⁴ (all points), and Kane ΔE(1 + αΔE) = Ck²/m with free α.
3. Inverse mass tensor from the six directional inverse masses w(u):
   $$W_{ii} = w(i), \qquad W_{ij} = w\!\left(\tfrac{i+j}{\sqrt2}\right) - \frac{W_{ii}+W_{jj}}{2},$$
   which follows from w(u) = uᵀWu for u = (eᵢ + eⱼ)/√2.
4. Eigenvalues of W → principal masses; harmonic and geometric means.
5. Around the VBM (tensor2 runs) a linear term is added, ΔE = Cwq² + vq (+ cq³ + bq⁴), because the point need not be an extremum; the shift of the true maximum is q* = −v/(2Cw).
6. Symmetry check: in a monoclinic cell with b along y, W_xy = W_yz = 0.

**Findings.**
- Conduction band: strongly non-parabolic already at 0.005 Å⁻¹; at 0.001 Å⁻¹ the energy rises by an almost constant amount per step (e.g. 3.2, 6.6, 10.1, 13.7, 17.4, 21.2 meV along (y+z)/√2), i.e. the band is nearly linear (Kane E₀ ≈ 1–4 meV). W_xy and W_yz were 431 and 780 m₀⁻¹ instead of zero: the finite-difference tensor is not meaningful for this band. This is consistent with β-Ag₂Te being a narrow-gap topological insulator with band inversion at Γ (Zhang et al. 2011).
- Valence band: Γ is a saddle point. (0, 0, 1/3) is the maximum along the band path but not a stationary point in 3D (one principal "mass" negative); a point at (−0.027, −0.015, 0.350) is 8.9 meV higher. The fundamental gap is therefore ≤ 0.120 eV.
- Conclusion: band-edge tensors describe the band only within a few meV of the edge, while a confined carrier occupies k ≈ π/R ≈ 0.16 Å⁻¹. The QD masses are therefore taken from fits over that k-range (`carrier_mass.py`).

**Figure.** `figures/mass_fittensor.png` (tensor2 run): points are HSE06+SOC eigenvalues; solid lines, quadratic + quartic fit; dotted lines, Kane fit.

**Reference.** A. Fonari, C. Sutton, Effective Mass Calculator for Semiconductors (2012), https://github.com/afonari/emc — finite-difference tensor approach.

## 4. hole_mass.py (superseded by carrier_mass.py)

First version of the energy-window hole fit at Γ (parabolic and Kane, k ≤ 0.17 Å⁻¹). Identical results to `carrier_mass.py --carrier hole`; replaced so that both carriers use the same script.

## 5. mass_avg.py (superseded)

Now kept in `monoclinic/03_Effective_Mass/archive/`.

Earlier energy-window fit of the electron along the four Γ directions (windows 0.6 and 1.0 eV) with a **free** Kane E₀ per direction (0.13–1.05 eV), harmonic mean 0.033 m₀. Replaced because the Brus model uses E₀ = E_g = 0.178 eV; a mass fitted with a different E₀ is not consistent with that term. The hole mass at the path VBM (2.48 m₀, parabolic), used only in the indirect-gap comparison variant, comes from this script.
