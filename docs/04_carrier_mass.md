# carrier_mass.py — electron and hole effective masses for the QD model

## 1. Purpose

Extracts the effective masses of the electron (conduction band, CB) and of the hole (valence band, VB) at Γ from the HSE06+SOC band structure, in the form that the hyperbolic Brus model (`brus.py`) needs. Both carriers are treated with **exactly the same method**: same input file, same directions, same fitting window, same non-parabolicity energy. The script replaces two earlier scripts (`hole_mass.py`, which treated only the hole, and `mass_avg.py`, which fitted the electron with a free non-parabolicity energy; see `08_diagnostic_scripts.md`).

## 2. Physics

### 2.1 Effective mass

Near a band extremum k₀ the band energy can be expanded to second order. In one direction,

$$E(\mathbf{k}_0 + q\mathbf{u}) - E(\mathbf{k}_0) = \frac{\hbar^2 q^2}{2 m^*(\mathbf{u})}, \qquad \frac{1}{m^*(\mathbf{u})} = \frac{1}{\hbar^2}\frac{\partial^2 E}{\partial q^2}.$$

The effective mass is the inverse curvature of the band. It is called a mass because a carrier in the crystal responds to an external force F as a free particle of mass m*: with the group velocity v = ħ⁻¹ dE/dk and ħ dk/dt = F, the acceleration is a = ħ⁻² (d²E/dk²) F. In the scripts, masses are in units of m₀ and C = ħ²/(2m₀) = 3.80998 eV·Å², so that ΔE = C q²/m.

### 2.2 Non-parabolic (Kane) band

In a narrow-gap semiconductor the CB and the VB are coupled by the k·p interaction. Keeping only these two bands gives a 2 × 2 Hamiltonian whose eigenvalues are hyperbolas,

$$E_\pm(k) = \pm\sqrt{\left(\frac{E_g}{2}\right)^2 + P^2k^2},$$

with P = (ħ/m₀)⟨c|p|v⟩ the interband momentum matrix element. Measured from the band edge, this is the Kane dispersion

$$E\left(1 + \frac{E}{E_0}\right) = \frac{\hbar^2k^2}{2m^*}, \qquad E_0 = E_g, \qquad \frac{1}{m^*} = \frac{2P^2}{\hbar^2 E_g}.$$

Near the edge the band is parabolic; far from it, it becomes linear in k. For β-Ag₂Te (E_g = 0.178 eV at Γ) the parabolic region is very small, and the tensor runs found the CB to be almost linear already 0.001 Å⁻¹ from Γ. In the two-band model the CB and VB are mirror images, so the same E₀ applies to both carriers. The hyperbolic Brus model uses exactly this form with E₀ = E_g (Wang, Suna, Mahler, Kasowski 1987).

### 2.3 Which part of the band matters for a QD

A carrier confined in a sphere of radius R occupies k ≈ π/R. For the 1550 nm dots (d ≈ 4 nm), π/R ≈ 0.16 Å⁻¹. The mass that enters the confinement energy must therefore describe the band **in this k-range**, not only its curvature at k → 0. The fit window is k ≤ 0.17 Å⁻¹ (option `--kmax`).

### 2.4 Rule: fit form = Brus form

A mass obtained from a Kane fit must be used in a hyperbolic (Kane) confinement term with the same E₀, and a mass from a parabolic fit in a parabolic term. Because both fits reproduce the DFT points at k ≈ π/R, both pairs give almost the same confinement energy; mixing them (e.g. a Kane-fit mass in a parabolic term) would not.

### 2.5 Harmonic mean

β-Ag₂Te is monoclinic, so the mass depends on direction. In the ground state of a spherical dot the carrier has the same mean square wavevector along every principal axis, ⟨k₁²⟩ = ⟨k₂²⟩ = ⟨k₃²⟩ = (π/R)²/3, so

$$E = \frac{\hbar^2\pi^2}{2R^2}\cdot\frac{1}{3}\left(\frac{1}{m_1}+\frac{1}{m_2}+\frac{1}{m_3}\right) \equiv \frac{\hbar^2\pi^2}{2\bar m R^2}, \qquad \frac{1}{\bar m} = \frac{1}{N}\sum_{i=1}^{N}\frac{1}{m_i}.$$

The inverse masses are averaged because the energy depends on 1/m (as for the conductivity mass of Si). Here the average runs over the N used path directions that leave Γ, which is an estimate of the full directional average.

## 3. Algorithm

1. Read `band_structure_data.dat` (k-distance, fractional k, band energies relative to the VBM) and `band_structure_ticks.dat` (path labels) written by `bandplot.py`.
2. Identify the VB as the highest band whose maximum over the path is ≤ VBM (+1 meV), and the CB as the next band.
3. For every path segment that starts or ends at Γ (`--point GAMMA`), compute the carrier energy measured from Γ so that it is positive when the carrier energy increases:
   - hole: ΔE(k) = E_VB(Γ) − E_VB(k)
   - electron: ΔE(k) = E_CB(k) − E_CB(Γ)
4. Keep the points with 0 < |k − k₀| ≤ k_max.
5. Fit two models by least squares through the origin (both are linear in 1/m):
   - parabolic: ΔE = (C/m) q²
   - Kane: ΔE (1 + ΔE/E₀) = (C/m) q², E₀ fixed (`--e0`, default 0.178 eV)

   and report the rms deviation (meV) of each fit.
6. **Selection of directions.** A direction is used only if ΔE rises monotonically inside the window and the fitted mass is positive. Otherwise it is listed as EXCLUDED (saddle point). `--use` overrides the selection.
7. Harmonic mean over the used directions, for both fits.
8. **Uncertainty: leave-one-out.** The harmonic mean is recomputed with each used direction removed once; the minimum and maximum are reported. These ranges define the mass uncertainty band of the Brus model.

## 4. Usage

```bash
python3 carrier_mass.py band_structure_data.dat band_structure_ticks.dat --carrier hole
python3 carrier_mass.py band_structure_data.dat band_structure_ticks.dat --carrier electron
```

| Option | Default | Meaning |
|---|---|---|
| `--carrier` | `hole` | `hole` (VB) or `electron` (CB) |
| `--kmax` | 0.17 | fit window |k − k₀| ≤ kmax [Å⁻¹] (≈ π/R for the 1550 nm dot) |
| `--e0` | 0.178 | Kane non-parabolicity energy [eV] (= direct gap, same as in `brus.py`) |
| `--point` | `GAMMA` | label of the centre point in the ticks file |
| `--use` | automatic | comma-separated list of end labels to force, e.g. `Z,Y_2` |

## 5. Outputs

| File | Content |
|---|---|
| `<carrier>_mass_results.dat` | one line per direction: npts, kmax, m_par, rms_par, m_Kane, rms_Kane, used flag; then `# harmonic mean: m_par = … m_Kane = …` and `# leave-one-out: m_par_min … m_Kane_max …` (these two lines are read by `brus.py`) |
| `<carrier>_mass_fit.png` | one panel per direction: DFT points (fitted points black, points outside the window grey), parabolic fit (dashed), Kane fit (solid), fit window shaded |

## 6. Results (HSE06+SOC, k ≤ 0.17 Å⁻¹, E₀ = 0.178 eV)

**Hole (VB at Γ)**

| Direction | Points | m_par (m₀) | rms (meV) | m_Kane (m₀) | rms (meV) | Status |
|---|---|---|---|---|---|---|
| Γ–Z | 4 | 1.375 | 6.7 | 0.996 | 6.9 | used |
| Γ–B | 3 | 2.936 | 21.1 | 2.606 | 20.7 | excluded (VB not monotonic: rises towards the path VBM) |
| Γ–A | 3 | −3.728 | 3.0 | −4.152 | 3.2 | excluded (VB rises) |
| Γ–Y₂ | 3 | 1.222 | 11.7 | 0.911 | 13.3 | used |
| **Harmonic mean** | | **1.294** | | **0.952** | | LOO: par 1.222–1.375, Kane 0.911–0.996 |

**Electron (CB at Γ)**

| Direction | Points | m_par (m₀) | rms (meV) | m_Kane (m₀) | rms (meV) | Status |
|---|---|---|---|---|---|---|
| Γ–Z | 4 | 0.138 | 94.8 | 0.030 | 4.6 | used |
| Γ–B | 3 | 0.087 | 105.1 | 0.018 | 3.7 | used |
| Γ–A | 3 | 0.161 | 25.6 | 0.048 | 27.2 | used |
| Γ–Y₂ | 3 | 0.202 | 12.7 | 0.071 | 36.7 | used |
| **Harmonic mean** | | **0.1335** | | **0.0321** | | LOO: par 0.120–0.163, Kane 0.027–0.044 |

The masses used in the main QD model are the Kane values: **m_e = 0.0321 m₀, m_h = 0.952 m₀**.

**Interpretation.**
- Along Γ–Z and Γ–B the Kane fit describes the CB about 20–30 times better than a parabola (rms 4–5 meV versus ~100 meV), also outside the fit window. This is the clearest evidence that the electron must be treated as non-parabolic.
- Along Γ–A and Γ–Y₂ the CB is less non-parabolic than the two-band model with E₀ = 0.178 eV predicts; a single E₀ cannot describe all directions (anisotropic non-parabolicity). The harmonic mean is dominated by the light Γ–Z and Γ–B directions, where the Kane fit is good.
- The VB at Γ is a saddle point: it goes down along Γ–Z and Γ–Y₂ but up along Γ–A and towards the path VBM on Γ–B. The hole mass at Γ is therefore defined from the two directions in which a hole at Γ is a bound state.
- The electron is about 30 times lighter than the hole, so the QD gap is controlled mainly by the electron (`05_brus.md`).

## 7. Limitations

- Only 3–4 band-structure points per direction lie inside the window (path step ≈ 0.042 Å⁻¹).
- The path directions are not the principal axes of the mass tensor; the harmonic mean over them is an estimate of the directional average.
- One E₀ for all directions (see above).
- Band-edge mass tensors from dedicated runs could not replace this approach because the CB is almost linear near Γ (`08_diagnostic_scripts.md`).

## 8. References

- E. O. Kane, J. Phys. Chem. Solids 1, 249 (1957) — k·p non-parabolic band.
- Y. Wang, A. Suna, W. Mahler, R. Kasowski, J. Chem. Phys. 87, 7315 (1987) — hyperbolic band model for QDs.
- P. Y. Yu, M. Cardona, Fundamentals of Semiconductors, Springer (2010), Ch. 2 — k·p method, two-band model.
- N. W. Ashcroft, N. D. Mermin, Solid State Physics (1976), Ch. 12 — effective mass, semiclassical dynamics.
- G. E. Tudury et al., Phys. Rev. B 62, 7357 (2000) — isotropic averaged mass vs anisotropic QD calculation.
- S. M. Sze, K. K. Ng, Physics of Semiconductor Devices (2007) — conductivity (harmonic-mean) mass.
