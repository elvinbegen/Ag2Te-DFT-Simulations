# scissor_kk.py — QD dielectric function: scissor, Kramers–Kronig and size ensemble

## 1. Purpose

Converts the bulk HSE06+SOC dielectric function into the dielectric function and the optical constants (n, k, α) of a β-Ag₂Te QD layer. Three operations are combined:

1. **Kramers–Kronig (KK) check** of the bulk data.
2. **Scissor shift** of the bulk spectrum to the QD gap of a single QD size.
3. **Size ensemble (polydispersity)**: average over the measured size distribution of a real QD film, each size shifted to its own gap.

The output n, k table of the size ensemble is the input of the Bruggeman effective-medium step (QDs + ligand matrix) and then of the Lumerical device simulations.

## 2. Background

**Dielectric function.** ε(E) = ε₁(E) + iε₂(E). ε₂ describes absorption; ε₁ describes polarization and refraction. They give the optical constants through

$$(n + ik)^2 = \varepsilon_1 + i\varepsilon_2, \qquad \varepsilon_1 = n^2 - k^2,\quad \varepsilon_2 = 2nk, \qquad \alpha = \frac{4\pi k}{\lambda}.$$

**Kramers–Kronig.** ε₁ and ε₂ are not independent; ε₁ follows from ε₂ over all energies:

$$\varepsilon_1(E) = 1 + \frac{2}{\pi}\,\mathcal{P}\!\int_0^{\infty}\frac{E'\,\varepsilon_2(E')}{E'^2-E^2}\,dE'.$$

At E = 0 this gives ε∞ = 1 + (2/π)∫ε₂(E')/E' dE'. Because of the 1/E' weight, ε∞ is dominated by low-energy transitions.

**Scissor operator.** DFT gaps differ from the real (here: QD) gap. In the density–density form of ε₂ that VASP computes, the momentum matrix elements are not changed by a rigid shift of the conduction bands, so the scissor correction reduces to a rigid shift of ε₂ along the energy axis (Levine & Allan 1989; Del Sole & Girlanda 1993):

$$\varepsilon_2^{QD}(E) = \varepsilon_2^{DFT}(E-\Delta), \qquad \Delta = E_{QD} - E_g^{DFT},$$

after which ε₁ is rebuilt with KK. An alternative ("fsum" mode) multiplies by (E−Δ)/E to keep the f-sum integral unchanged; it is kept only for comparison.

**Independent-particle approximation (IPA).** LOPTICS does not include the electron–hole interaction (excitons). The spectrum therefore has an absorption onset at the gap but no excitonic peak. The QD gap from `brus.py` is fitted to the measured first exciton peak; in the scissor step it is used as the position of the absorption onset.

## 3. Numerics

- **Input**: the density–density dielectric tensor (xx, yy, zz, xy, yz, zx) on the full NEDOS grid from `vasprun.xml` (4000 points, step 0.0103 eV, up to 41 eV).
- **KK integral** by singularity subtraction:
  $$\mathcal{P}\!\int_0^{W}\frac{f(E')}{E'^2-E^2}dE' = \int_0^{W}\frac{f(E')-f(E)}{E'^2-E^2}dE' + \frac{f(E)}{2E}\ln\frac{W-E}{W+E}, \qquad f = E'\varepsilon_2,$$
  where W is the last energy of the grid. The first integrand is smooth (at E' = E it equals f′(E)/2E) and is integrated with the trapezoidal rule. Off-diagonal components get no "1".
- **Shift**: linear interpolation of ε₂ at E − Δ; zero outside the grid.
- **Orientation average** (xx + yy + zz)/3 before n, k are computed; the full tensors are also written.
- **Gap on the optics mesh**: read from the eigenvalues in `vasprun.xml` and printed. The scissor uses the gap of the band run (`--egap-dft 0.178`), because a 4 × 6 × 4 mesh can miss the true band edges.

## 4. Single-size scissor (`--target`)

For every target gap two variants are written:

- **tail**: ε₂ as shifted. Below the QD gap it keeps the tail of the Lorentzian broadening (`CSHIFT = 0.05` eV) that VASP applies.
- **cut**: ε₂ set to zero below the QD gap.

The two differ strongly just below the gap. Close to 1550 nm, where the target gap lies, k differs by a factor of 28 between them. The cut variant also produces sharp spikes in n (n ≈ 7) at the cut energy, because a step in ε₂ gives a logarithmic peak in ε₁ through KK. Neither variant is physical for a real film; this motivates the size ensemble.

## 5. Size ensemble (polydispersity) (`--ens-*`)

A real QD film contains a distribution of sizes, and every size has its own gap. The film's absorption edge is therefore broadened by the size distribution (inhomogeneous broadening; Alivisatos et al. 1988). For a mean diameter ⟨d⟩:

1. **Sizes**: Gaussian number distribution with standard deviation σ_d = s·⟨d⟩ (`--ens-rel s`) or σ_d in nm (`--ens-sigma`); 81 sizes over ±4σ_d.
2. **Gap of each size**: E_QD(d) interpolated from `brus_main_curve.dat` (written by `brus.py`).
3. **Spectrum of each size**: rigid scissor to its own gap, set to zero below it ("cut" per size):
   $$\varepsilon_{2,d}(E) = \varepsilon_2^{DFT}\!\left(E-[E_{QD}(d)-E_g^{DFT}]\right)\;\;\text{for } E \ge E_{QD}(d),\quad 0 \text{ otherwise}.$$
4. **Weights**: w(d) ∝ N(d)·d³, normalized to 1. The d³ factor is the volume of each dot: in a film the contribution of each size to ε is proportional to its volume fraction, and the absorption of a QD well above its gap scales with its volume (Moreels et al. 2009; Hens & Moreels 2012).
5. **Ensemble**: ε₂,ens = Σ_d w(d) ε₂,d; then ε₁,ens = KK[ε₂,ens]; then n, k, α.

The edge broadening now comes from a **measured** quantity (the TEM size distribution of Wang et al. 2024) instead of the numerical CSHIFT, and the tail/cut choice disappears. The approach is the forward version of the method of Segets et al. (2012), who reconstruct size distributions of PbS/PbSe QDs from their absorbance using bulk absorption data and a gap–size relation.

The script also reports the spread of the gaps in the ensemble, σ_E (volume weighted), so that FWHM = 2.355 σ_E can be compared with the measured width of the first absorption peak.

## 6. Usage

```bash
# KK check and gap only
python3 scissor_kk.py vasprun.xml --check-only

# single sizes (QD gaps from brus.py TABLE 7)
python3 scissor_kk.py vasprun.xml --egap-dft 0.178 --target 0.911 0.800 0.722

# size ensemble (command printed by brus.py TABLE 8)
python3 scissor_kk.py vasprun.xml --egap-dft 0.178 --ens-curve brus_main_curve.dat \
        --ens-mean 3.50 4.03 4.50 --ens-rel 0.130
```

| Option | Default | Meaning |
|---|---|---|
| `file` | `vasprun.xml` | LOPTICS run |
| `--egap-dft` | gap on the optics mesh (with warning) | bulk gap used for the shift [eV]; use the band-run value 0.178 |
| `--target` | – | single-size QD gaps [eV] |
| `--mode` | `shift` | `shift` (rigid) or `fsum` (comparison) |
| `--check-only` | off | only the KK check and the gap |
| `--lmax-bulk` | 20000 | longest wavelength [nm] in `bulk_nk_extended.png` |
| `--ens-curve` | – | `brus_main_curve.dat` from `brus.py` |
| `--ens-mean` | – | mean diameter(s) [nm] |
| `--ens-rel` / `--ens-sigma` | – | size dispersion σ_d/d, or σ_d in nm (exactly one) |

## 7. Outputs

| File | Content |
|---|---|
| `scissor_kk_check.png` | ε₁ from VASP vs ε₁ from KK of the unshifted ε₂ |
| `nk_bulk_noscissor.dat`, `bulk_nk_extended.png` | bulk (unshifted) E, λ, frequency, ε₁, ε₂, n, k, α; figure to 20 µm, wavelength (log) and frequency axes |
| `nk_sc<E>_<mode>_<tail/cut>.dat` | single size: E, λ, ε₁, ε₂, n, k, α (orientation average) |
| `eps_tensor_sc<E>_*.dat` | single size: ε₁ and ε₂ of xx, yy, zz, zx |
| `scissor_kk_nk.png`, `scissor_kk_nk_freq.png` | single-size n, k vs wavelength and vs frequency |
| `nk_ens<d>_rel<s>.dat` | size ensemble: E, λ, frequency [THz], ε₁, ε₂, n, k, α; header lists ⟨d⟩, σ_d, weights and the Brus curve used |
| `eps_tensor_ens<d>_rel<s>.dat` | size ensemble tensors |
| `scissor_kk_ensemble.png` | ensemble (thick) vs single-size tail (dotted) and cut (dashed); wavelength and frequency axes |

Frequency: ν [THz] = 241.799 × E [eV]; 1550 nm = 193.4 THz.

## 8. Results

**KK check.** ε₁(0) from VASP vs from KK: xx 14.836/14.836, yy 19.856/19.855, zz 66.669/66.659, zx 4.412/4.411; average 33.787/33.783; maximum deviation 0.2% between 0.05 and 5 eV. The KK routine and the energy range of the grid are adequate. Gap on the optics mesh: 0.164 eV.

**Bulk spectrum (no scissor).** A strong absorption band at ≈ 80 THz (0.33 eV, 3.8 µm) with k ≈ 3.9 dominates the infrared; at 1550 nm (193 THz) the bulk has k ≈ 0.1. The rise of k beyond 2500 nm in the 600–2500 nm plots is the high-frequency side of this band, not a numerical error; the extended plot shows the full band.

**Single sizes** (orientation average):

| E_QD (eV) | variant | n(1550) | k(1550) | α(1550) (cm⁻¹) | ε₁(0) |
|---|---|---|---|---|---|
| 0.911 | tail / cut | 5.21 / 4.68 | 0.280 / 0.000 | 2.3×10⁴ / 0 | 15.29 / 14.48 |
| 0.800 | tail / cut | 5.95 / 6.91 | 1.917 / 0.069 | 1.6×10⁵ / 5.7×10³ | 16.16 / 15.07 |
| 0.722 | tail / cut | 4.99 / 5.24 | 2.564 / 2.442 | 2.1×10⁵ / 2.0×10⁵ | 16.89 / 15.75 |

**Size ensemble** (σ_d/d = 0.130):

| ⟨d⟩ (nm) | σ_d (nm) | E(⟨d⟩) (eV) | ⟨E⟩_vol (eV) | σ_E (eV) | n(1550) | k(1550) | α(1550) (cm⁻¹) | ε₁(0) |
|---|---|---|---|---|---|---|---|---|
| 3.50 | 0.455 | 0.911 | 0.884 | 0.105 | 5.05 | 0.563 | 4.6×10⁴ | 14.64 |
| **4.03** | **0.524** | **0.799** | **0.776** | **0.091** | **5.17** | **1.757** | **1.4×10⁵** | **15.40** |
| 4.50 | 0.585 | 0.722 | 0.702 | 0.080 | 4.42 | 2.570 | 2.1×10⁵ | 15.99 |

- ε₁(0) of the 4.03 nm ensemble (15.40) lies inside the range assumed in `brus.py` (15.1–16.2): the ε∞ loop is closed.
- FWHM = 2.355 × 0.091 = 0.21 eV. The measured vertical error bar of the 3.96 nm sample spans 0.24 eV (±0.12 eV). If this bar represents the FWHM of the first absorption peak, the size distribution alone explains about 90% of the measured width — an independent check of both the method and the slope of the Brus model. (The caption of Wang et al. does not state whether the bar is the full FWHM or half of it.)
- The volume weighting shifts the absorption edge 23 meV below the gap of the mean size, because larger dots absorb more.
- The n spikes of the cut variant disappear (maximum n ≈ 5.2–5.4), and the k peak is broadened (≈ 4.1 → 2.4–2.7).

## 9. Limitations

**Height of the near-edge peak.** The ensemble removes the arbitrary tail/cut choice, but it does **not** correct the magnitude of the strong peak just above the gap. That peak originates from the 4 × 6 × 4 k-point mesh (see `01_vasp_calculations.md`): the bulk band at 0.2–0.35 eV is too tall and narrow, and the region above it (the valley) is under-filled. After the shift, the peak lies at 1150–1450 nm and the valley near 900 nm. Consequences:

- k at 1550 nm is probably **over**estimated;
- k at 905 nm is probably **under**estimated (the ensemble gives α(905) ≈ 1.9×10⁴ cm⁻¹, seven times lower than at 1550 nm, whereas real QD films absorb more strongly at shorter wavelengths).

This is treated as an uncertainty in the device simulations (k scaling, comparison with the measured EQE of Wang et al. 2025) rather than with a new, denser optics calculation.

**Other.** IPA (no excitons, no local fields); one orientation average; a Gaussian size distribution with the dispersion of the nearest measured sample; bulk matrix elements for all sizes.

## 10. References

- Z. H. Levine, D. C. Allan, Phys. Rev. Lett. 63, 1719 (1989); R. Del Sole, R. Girlanda, Phys. Rev. B 48, 11789 (1993) — scissor operator.
- K. Ohta, H. Ishida, Appl. Spectrosc. 42, 952 (1988) — numerical Kramers–Kronig methods.
- M. Gajdoš et al., Phys. Rev. B 73, 045112 (2006) — LOPTICS.
- A. P. Alivisatos et al., J. Chem. Phys. 89, 4001 (1988) — homogeneous and inhomogeneous broadening of QD spectra.
- D. Segets et al., ACS Nano 6, 9021 (2012); D. Segets, KONA Powder Part. J. 33, 48 (2016) — QD absorbance as a superposition of size-dependent spectra.
- I. Moreels et al., ACS Nano 3, 3023 (2009); Z. Hens, I. Moreels, J. Mater. Chem. 22, 10406 (2012) — QD absorption and volume scaling.
- I. Moreels et al., Phys. Rev. B 81, 235319 (2010) — QD dielectric function from Kramers–Kronig analysis.
- Y. Wang et al., Nat. Photonics 18, 236 (2024) — size distributions (Fig. 1c–k) and sizing data (Fig. 1m).
