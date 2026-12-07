# VASP calculations

This file lists the first-principles calculations that feed the analysis scripts, with the settings that matter for reproducing them. All runs use **one and the same structure** (the "band POSCAR", see below), so that band structure, masses and optics are consistent with each other.

## 1. Common settings

| Setting | Value | Meaning |
|---|---|---|
| Code | VASP, PAW method | plane-wave DFT |
| Functional | HSE06 (`LHFCALC = .TRUE.`, `HFSCREEN = 0.2`, `AEXX = 0.25`) | 25% short-range exact exchange, screening length ω = 0.2 Å⁻¹ |
| Spin–orbit coupling | `LSORBIT = .TRUE.` (non-collinear) | required for Ag and Te |
| Dispersion | D3 with Becke–Johnson damping, `IVDW = 12` | van der Waals correction |
| Cut-off | `ENCUT = 500` eV | (relaxation value to be confirmed in the thesis) |
| Other | `LASPH = .TRUE.`, `LMAXMIX = 4`, `PREC = Normal`, `LREAL = .FALSE.` | aspherical gradient corrections, d-electrons |
| Smearing | `ISMEAR = 0`, `SIGMA = 0.01` | Gaussian, small width for a semiconductor |

**Structure.** Monoclinic β-Ag₂Te, space group P2₁/c, 12 atoms. Lattice: a = 7.929 Å, b = 4.357 Å, c = 8.988 Å, β = 122.15°, V = 262.9 Å³. The monoclinic b axis lies along the Cartesian y axis of the POSCAR. The structure is an intermediate stage of an HSE06+SOC+D3(BJ) relaxation (5 × 7 × 4 Γ-centred mesh, `EDIFFG = −0.02` eV/Å); the largest residual force is 0.111 eV/Å. Full relaxation was not continued because a single relaxation run took about six days.

## 2. Band structure (zero-weight k-point method)

Hybrid functionals cannot be run non-self-consistently along a line in VASP. The band path is therefore added to the regular SCF mesh with **zero weight**: these points do not change the density but their eigenvalues are computed.

- SCF mesh: the regular Γ-centred mesh of the run (non-zero weights, taken from IBZKPT).
- Path: Γ–Z–D–B–Γ–A–E–Z–C₂–Y₂–Γ (HPKOT convention, Hinuma et al. 2017), generated with VASPKIT (`KPATH.in`) and checked with SeeK-path.
- Because the number of k-points is large, the path was split into parts; each part was a separate run.
- Each run started from a converged PBE+SOC WAVECAR with the same KPOINTS, symmetry and NBANDS.
- Convergence checks: (i) all Γ points along the path give identical eigenvalues for the nine bands around the gap (spread 0.00 meV); (ii) eigenvalues of the final run differ from an independent earlier run by at most 0.61 meV.

Analysis: `bandplot.py` → `carrier_mass.py`.

## 3. Effective-mass tensor runs (diagnostic)

Same structure and HSE06+SOC settings as the band run. The zero-weight points are short lines along six Cartesian directions (x, y, z, (x+y)/√2, (x+z)/√2, (y+z)/√2) around Γ and around (0, 0, 1/3). K-point lists were made with `tensor.py` (step 0.005 Å⁻¹) and `tensor2.py` (step 0.001 Å⁻¹ for the conduction band, 0.01 Å⁻¹ for the valence band). These runs showed that the conduction band near Γ is almost linear and that (0, 0, 1/3) is not the true VBM; they are not used for the QD masses (see `08_diagnostic_scripts.md`).

## 4. Optics (LOPTICS), two steps

**Step A — PBE + SOC.** Produces a converged WAVECAR on the same Γ-centred **4 × 6 × 4** mesh with `NBANDS = 240`. Do **not** set `ISYM = 3` in this step: it stops the run with "internal error in CHECK_FULL_KPOINTS: KPOINTS_FULL not properly initialised".

**Step B — HSE06 + SOC with LOPTICS**, started from the WAVECAR of step A. The INCAR (`INCAR_HSE_LOPTICS`), annotated:

```
ISTART  = 1          # read the WAVECAR of step A
ICHARG  = 0          # build the density from it
ENCUT   = 500
LHFCALC = .TRUE.     # HSE06
HFSCREEN= 0.2
AEXX    = 0.25
NKRED   = 2          # Fock exchange on a 2x coarser k grid -> needs EVEN mesh dimensions
ALGO    = Damped     # robust for hybrid + SOC
TIME    = 0.4
ISMEAR  = 0 ; SIGMA = 0.01
EDIFF   = 1E-06
NELM    = 60
NBANDS  = 240        # must equal step A; enough empty bands for optics up to ~40 eV
KPAR    = 4
LOPTICS = .TRUE.     # frequency-dependent dielectric tensor (IPA)
NEDOS   = 4000       # energy grid points (step ~0.010 eV)
CSHIFT  = 0.05       # Lorentzian broadening [eV] in the Kramers-Kronig step of VASP
NSW = 0 ; IBRION = -1
LSORBIT = .TRUE. ; LNONCOLLINEAR = .TRUE.
IVDW    = 12
```

Practical lessons from the setup:

1. **Always give KPOINTS explicitly.** A first test without a KPOINTS file silently used VASP's default spacing (a 2 × 2 × 2 mesh, 8 irreducible points) and gave ε∞ ≈ 193, almost eight times too large. That run was discarded.
2. **Even mesh for NKRED = 2.** The relaxation mesh 5 × 7 × 4 cannot be used with NKRED = 2; 4 × 6 × 4 is the nearest even mesh.
3. **Same KPOINTS, symmetry and NBANDS in both steps**, otherwise the WAVECAR of step A cannot be read.
4. **Read vasprun.xml, not OUTCAR.** OUTCAR lists only every tenth energy point of the dielectric function; vasprun.xml has the full 4000-point grid.

**Known limitation of the optics run.** With the 4 × 6 × 4 mesh the k-points are 0.21–0.24 Å⁻¹ apart. The Γ point represents a region of ±0.11 Å⁻¹ in which the real transition energies range from about 0.18 to 0.75 eV, but all of its weight is placed at its own transition energy. This produces an over-sized absorption peak just above the gap (≈ 0.2–0.35 eV in bulk) followed by an under-filled valley. The evidence: ε∞ changes from 193 (2 × 2 × 2) to 33.8 (4 × 6 × 4), about 60% of ε∞ comes from below 0.5 eV, and the shape (a large peak at the edge followed by a deep minimum) is not typical of a semiconductor, whose absorption normally grows with energy above the gap. The effect of this on the device results is handled as an uncertainty (see `07_scissor_kk.md`, Section 7).
