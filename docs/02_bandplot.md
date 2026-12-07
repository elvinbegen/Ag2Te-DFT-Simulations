# bandplot.py — band structure from a zero-weight hybrid run

## Purpose

Draws the HSE06+SOC band structure and writes it as a plain-text table. The table (`band_structure_data.dat`) and the tick file (`band_structure_ticks.dat`) are the inputs of `carrier_mass.py`, so this script is the first link of the effective-mass → Brus chain.

## What it does

1. **Reads `vasprun.xml`** with a streaming XML parser (the file of a hybrid band run is large): k-points (fractional), k-point weights, eigenvalues, occupations and the reciprocal lattice.
2. **Selects the path.** Only the zero-weight k-points are kept (the band path of the zero-weight method). If the run has no zero-weight points (an ordinary line-mode run), all k-points are used.
3. **Builds the horizontal axis** as the cumulative Cartesian distance along the path,
   $$x_j = \sum_{i<j} \left| (\mathbf{f}_{i+1}-\mathbf{f}_i)\cdot \mathbf{B} \right|,$$
   where **f** are fractional coordinates and **B** is the reciprocal lattice matrix with 2π included. A jump between two disconnected segments (e.g. "Y₂|C") gets zero length.
4. **Labels the high-symmetry points** from `KPATH.in` (VASPKIT format). Without `KPATH.in`, segment ends get unnamed ticks and their fractional coordinates are printed so that names can be given with `--labels`.
5. **Sets the energy zero at the VBM.** The VBM is taken over *all* k-points of the run (SCF mesh + path), using the occupations.
6. **Reports the gaps**: the gap over all k-points, the gap along the path (with the k-points of VBM and CBM), and the smallest direct gap along the path with its k-point.
7. **Marks VBM and CBM** with open circles. When the CBM occurs at several equivalent points (Γ appears several times on the path), the marker is placed on the one closest to the VBM so that the indirect gap is visible.

## Usage

```bash
python3 bandplot.py                                   # vasprun.xml and KPATH.in in this folder
python3 bandplot.py vasprun.xml --kpath KPATH.in --emin -2 --emax 2
python3 bandplot.py vasprun.xml --labels "G Z D B G A E Z C2 Y2 G"   # if no KPATH.in
python3 bandplot.py vasprun.xml --out band_HSE06_SOC --title "HSE06+SOC" --gap-label
```

| Option | Default | Meaning |
|---|---|---|
| `file` | `vasprun.xml` | VASP output of the band run |
| `--kpath` | `KPATH.in` | high-symmetry labels (VASPKIT) |
| `--labels` | – | tick names in path order, if no KPATH.in |
| `--emin`, `--emax` | −2, 2 | energy window of the figure (eV, relative to VBM) |
| `--out` | `band_structure` | base name of the output files |
| `--title` | empty | figure title |
| `--gap-label` | off | write the gap value on the figure |

## Outputs

| File | Content |
|---|---|
| `band_structure.png` (300 dpi), `.pdf` (vector) | figure |
| `band_structure_data.dat` | columns: k-distance [Å⁻¹], k₁ k₂ k₃ (fractional), then one column per band, E − E_VBM [eV] |
| `band_structure_ticks.dat` | k-distance and label of every tick |

## Results for β-Ag₂Te (HSE06+SOC)

- Direct gap at Γ: **0.178 eV** (CB 7.2700 eV, VB 7.0919 eV in absolute VASP energies).
- Smallest gap along the path: 0.1286 eV (VB maximum on B–Γ at (0, 0, 1/3), CBM at Γ).
- The valence band at Γ lies 49.5 meV below the path VBM (a "camel-back" shape). A tensor run showed that the true VBM lies off the path, 8.9 meV higher, so the fundamental gap is ≤ 0.120 eV. The direct gap at Γ, which is the reference of the QD model, is not affected.

## Notes

- With SOC and inversion symmetry every band is doubly degenerate (Kramers pairs); the data table therefore contains each band twice.
- The script does not interpolate between k-points; the figure shows exactly the computed eigenvalues (path step ≈ 0.042 Å⁻¹).

## References

- Y. Hinuma et al., Comput. Mater. Sci. 128, 140 (2017) — band-path convention.
- V. Wang et al., Comput. Phys. Commun. 267, 108033 (2021) — VASPKIT.
- VASP Wiki, "Band-structure calculation using hybrid functionals" — zero-weight method.
