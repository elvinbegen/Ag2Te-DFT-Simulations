# brus.py (v5) — size-dependent band gap of β-Ag₂Te quantum dots

## 1. Purpose

Calculates the band gap (first exciton energy) of a spherical β-Ag₂Te QD as a function of its diameter with a hyperbolic (two-band Kane) Brus model, using **only in-house inputs** from the HSE06+SOC calculations. It then

- compares the model with the measured sizing data of Wang et al. (Nat. Photonics 18, 236, 2024; Fig. 1m), including their error bars;
- gives the QD diameter for a first exciton at 1550 nm and its uncertainty;
- writes the full model curve E_QD(d) that the optics step (`scissor_kk.py`) uses for every QD size;
- reads the measured size dispersion from the error bars and prints the ready-to-run commands for the optics step.

## 2. Model

### 2.1 Brus model with hyperbolic bands

The QD is a sphere of radius R = d/2 with infinitely high walls. In the strong-confinement regime (R much smaller than the bulk exciton Bohr radius) the electron and the hole are confined separately and their Coulomb attraction is added as a first-order correction (Brus 1984):

$$E_{QD}(d) = E_g + E_e(R) + E_h(R) - 1.786\,\frac{e^2}{4\pi\varepsilon_0\varepsilon_\infty R}.$$

For an infinite spherical well the ground state has k = π/R. The parabolic confinement energy of carrier i is

$$C_i = \frac{\hbar^2\pi^2}{2m_iR^2}.$$

Following Wang, Suna, Mahler and Kasowski (1987), the same k = π/R is put into the two-band Kane dispersion E(1 + E/E₀) = ħ²k²/2m with E₀ = E_g:

$$E_i\left(1+\frac{E_i}{E_g}\right) = C_i \;\Rightarrow\; E_i = \frac{E_g}{2}\left[\sqrt{1+\frac{4C_i}{E_g}}-1\right], \qquad i = e, h.$$

In the **main model both carriers are hyperbolic** (the two-band Kane model couples CB and VB symmetrically), with the Kane masses from `carrier_mass.py`, which were fitted with the same E₀. The constant 1.786 is the value of the Coulomb integral over the two ground-state densities sin²(πr/R)/r² (Kayanuma 1988); e²/(4πε₀) = 14.39964 eV·Å.

**Strong confinement check.** With μ = m_e m_h/(m_e + m_h) = 0.031 m₀ and ε∞ = 15.6, the bulk exciton Bohr radius is a_B = 0.0529 nm × ε∞/μ ≈ 27 nm, much larger than R ≈ 2 nm. The Brus treatment is therefore appropriate.

### 2.2 Inputs (all in-house)

| Input | Value | Source |
|---|---|---|
| E_g (direct, Γ) | 0.178 eV | band run (`bandplot.py`) |
| m_e (Kane) | 0.0321 m₀ (leave-one-out 0.0272–0.0442) | `electron_mass_results.dat` |
| m_h (Kane) | 0.952 m₀ (leave-one-out 0.911–0.996) | `hole_mass_results.dat` |
| ε∞ of the QD | 15.6 (range 15.1–16.2) | `scissor_kk.py`: ε₁(0) of the spectrum shifted to the 1550 nm gap (cut 15.07, tail 16.16) |
| Coulomb prefactor | 1.786 | Kayanuma (1988) |

Why the QD ε∞ and not the bulk value 33.8: by Kramers–Kronig, ε∞ = 1 + (2/π)∫ε₂(E)/E dE. The 1/E weight makes ε∞ very sensitive to low-energy transitions. When the spectrum is moved up to the QD gap (≈ 0.8 eV), these transitions lose weight and ε∞ falls to about 15–16. The value used here therefore comes from the same calculation, evaluated for the QD.

**Consistency loop.** ε∞ depends on the QD gap, and the QD gap depends weakly on ε∞ (changing ε∞ from 15.1 to 16.2 changes the gap by ±3 meV). One iteration is enough: with the final gaps the scissor step gives ε₁(0) = 16.16 (tail) / 15.07 (cut) for the single 4.03 nm dot and 15.40 for the size ensemble, all inside the assumed range.

### 2.3 Comparison variants

| Label | Gap | Electron term | Hole term | Coulomb |
|---|---|---|---|---|
| `main` | direct 0.178 | Kane, 0.0321 | Kane, 0.952 | yes |
| `main-noC` | direct 0.178 | Kane, 0.0321 | Kane, 0.952 | no |
| `hyp-e` | direct 0.178 | Kane, 0.0321 | parabolic, 1.294 (Γ) | yes |
| `ind` | indirect 0.1286 | Kane, 0.0321 | parabolic, 2.48 (path VBM) | yes |
| `par` | direct 0.178 | parabolic, 0.1335 | parabolic, 1.294 | yes |
| `Aubert` | Wang et al.'s empirical fit (comparison only) | | | |

Each variant uses masses from the fit form that matches its confinement term (`04_carrier_mass.md`, Section 2.4).

**Why the direct gap.** The detector depends on absorption, and strong absorption comes from vertical (k-conserving) transitions. An electron at Γ and a hole at the off-Γ VBM (0.275 Å⁻¹ away) would need a phonon; in a 4 nm dot the confinement spread in k (≈ π/R ≈ 0.16 Å⁻¹) does not bridge this distance. Wang et al. define the QD gap as the first excitonic absorption peak, which is a strong (direct) feature. Analogous cases: in Ge quantum wells the strong quantum-confined absorption edge is at the direct Γ gap although the bulk gap is indirect (Kuo et al. 2005); in inverted-band topological insulators such as Bi₂Se₃, DFT can place the VBM slightly off Γ while GW and ARPES find a direct gap at Γ (Nechaev et al. 2013; Yazyev et al. 2012); β-Ag₂Te itself has its band inversion at Γ (Zhang et al. 2011). No study of Ag₂Te QDs with DFT masses was found, so this choice rests on these arguments and on the comparison with experiment (χ²/N below).

### 2.4 Comparison with experiment

The measured points are read from WebPlotDigitizer files, one file per point, five rows each: centre, right end of the x bar, left end of the x bar, top of the y bar, bottom of the y bar. Decimal commas are handled. The horizontal bars are the standard deviation of the TEM size distribution, the vertical bars the FWHM of the first absorption peak (Wang et al. 2024, caption of Fig. 1).

For each model:

- mean deviation ⟨E_model − E_meas⟩ (bias),
- RMS deviation,
- χ²/N with an effective variance that includes the size error through the slope of the model:

$$\chi^2/N = \frac{1}{N}\sum_j \frac{\left(E_{model}(d_j)-E_j\right)^2}{\sigma_{E,j}^2 + \left(\frac{dE_{model}}{dd}\bigg|_{d_j}\sigma_{d,j}\right)^2},$$

with σ the mean of the two half-bars. χ²/N ≈ 1 means that the model agrees with the data within the measurement uncertainty.

### 2.5 Uncertainty band of the main model

The main model is recalculated for all 2³ combinations of the input limits (m_e and m_h at their leave-one-out limits, ε∞ = 15.1 and 16.2). The envelope of these curves is the uncertainty band. TABLE 2 also gives the effect of each input separately.

### 2.6 Size dispersion

The relative size dispersion σ_d/d of every measured sample is computed from its horizontal error bar. The value of the sample closest to the 1550 nm diameter is used for the size-ensemble step of `scissor_kk.py`.

## 3. Usage

```bash
python3 brus.py --electron electron_mass_results.dat --hole hole_mass_results.dat --wang wang_fig1m
```

| Option | Meaning |
|---|---|
| `--electron`, `--hole` | outputs of `carrier_mass.py` (harmonic mean and leave-one-out lines are read) |
| `--wang` | folder with the WebPlotDigitizer csv files of Wang et al. Fig. 1m (any file names; `x;y` with decimal comma or `x,y` with decimal point) |

## 4. Outputs

| Output | Content |
|---|---|
| TABLE 0 | all inputs and their sources |
| TABLE 1 | first-exciton wavelength vs diameter (2–8 nm) for all models |
| TABLE 2 | uncertainty of the main model at d(1550), per input and combined |
| TABLE 3 | diameter for 1550 nm for every model |
| TABLE 4, 5 | measured points (with error bars) vs models; differences, mean, RMS, χ²/N |
| TABLE 6 | effect of the hole model (Kane Γ, parabolic Γ, parabolic VBM) |
| TABLE 7 | main-model gaps with uncertainty band; command for `scissor_kk.py --target` |
| TABLE 8 | size dispersion of the measured samples; command for the size-ensemble step |
| `brus_main_eV.png`, `brus_main_nm.png` | main model, uncertainty band, measured points with error bars, Wang's fit |
| `brus_compare_eV.png`, `brus_compare_nm.png` | all model variants |
| `brus_main_curve.dat` | d [nm], E_QD [eV], lower and upper band [eV], 1.5–10 nm in 0.01 nm steps (input of `scissor_kk.py --ens-curve`) |

## 5. Results

**1550 nm diameter.** Main model: **d = 4.03 nm** (uncertainty 3.43–4.39 nm). Wang et al.'s empirical curve: 3.88 nm. The measured sample at 3.96 nm (0.814 eV) differs from the main model by −0.002 eV.

**Contributions at d = 4.03 nm** (R = 20.15 Å): E_g 0.178 + E_e 0.633 + E_h 0.070 − Coulomb 0.082 = 0.799 eV. The parabolic electron energy at this size would be C_e = 2.89 eV; the hyperbolic band reduces it by a factor of 4.6.

**Agreement with experiment**

| Model | Mean (eV) | RMS (eV) | χ²/N | d(1550) (nm) |
|---|---|---|---|---|
| Wang et al. fit (reference) | +0.010 | 0.022 | 0.13 | 3.88 |
| **main** | **+0.022** | **0.107** | **1.11** | **4.03** |
| main-noC | +0.104 | 0.165 | 0.75 | 4.47 |
| hyp-e (parabolic hole) | +0.028 | 0.119 | 1.22 | 4.04 |
| ind (indirect gap) | −0.144 | 0.158 | 5.51 | 3.16 |
| par (parabolic e and h) | +0.147 | 0.347 | 3.68 | 4.21 |

- The main model agrees with the data within the error bars (χ²/N = 1.11). The indirect-gap and parabolic variants do not (χ²/N 5.5 and 3.7).
- Wang et al.'s curve has χ²/N ≪ 1 because it was fitted to the same points; it is not an independent model.
- The variant without the Coulomb term has a lower χ²/N, mainly because the largest dot (6.63 nm) has a small error bar, but it is biased by +0.10 eV. The Coulomb attraction is physically present and is kept.

**Uncertainty budget at 4.03 nm**: m_e −0.105/+0.062 eV, m_h ±0.002 eV, ε∞ ±0.003 eV. Almost all of the uncertainty comes from the electron mass (leave-one-out: removing the lightest direction Γ–B raises m_e to 0.044 m₀).

**Hole model** (TABLE 6): Kane Γ (main) 4.03 nm, RMS 0.107; parabolic Γ 4.04 nm, RMS 0.119. Both masses reproduce the DFT band at k ≈ π/R, so the hole energy is almost the same (0.070 vs 0.071 eV); the difference in RMS comes from the smallest dots, where k exceeds the fit window. The VBM mass (2.48 m₀) combined with the Γ gap is inconsistent and is shown only as a bound.

**Size dispersion** (TABLE 8): σ_d/d = 0.199, 0.138, 0.130, 0.129, 0.075 for d = 2.89, 3.30, 3.96, 5.27, 6.63 nm. The value 0.130 (3.96 nm sample) is used for the ensemble step.

**Main-model gaps (scissor targets):** 3.50 nm → 0.911 eV, 4.03 nm → 0.800 eV, 4.50 nm → 0.722 eV.

**Known limitation — slope.** The model is steeper than the data: too high for the smallest dots (+0.17 eV at 2.89 nm) and too low for the largest (−0.10 eV at 6.63 nm). For large dots the model approaches the bulk direct gap (0.178 eV), while the empirical curve approaches 0.53 eV. Possible reasons are the infinite barrier (which overestimates confinement in small dots), the single E₀ and the 0 K / room-temperature difference. The model is accurate where it matters for this work, near 0.8 eV.

## 6. References

- L. E. Brus, J. Chem. Phys. 80, 4403 (1984).
- Y. Kayanuma, Phys. Rev. B 38, 9797 (1988).
- Y. Wang, A. Suna, W. Mahler, R. Kasowski, J. Chem. Phys. 87, 7315 (1987).
- E. O. Kane, J. Phys. Chem. Solids 1, 249 (1957).
- Y. Wang et al., Nat. Photonics 18, 236 (2024) — measured sizing data and empirical curve.
- Aubert et al., Nano Lett. (2022) — form of the empirical sizing curve.
- Y.-H. Kuo et al., Nature 437, 1334 (2005) — direct-gap quantum-confined absorption in indirect-gap Ge.
- I. A. Nechaev et al., Phys. Rev. B 87, 121111(R) (2013); O. V. Yazyev et al., Phys. Rev. B 85, 161101 (2012) — VBM position in Bi₂Se₃ (DFT vs GW).
- W. Zhang et al., Phys. Rev. Lett. 106, 156808 (2011) — β-Ag₂Te as a topological insulator with band inversion at Γ.
- M. S. Hybertsen, Phys. Rev. Lett. 72, 1514 (1994) — phonon-assisted vs zero-phonon transitions in Si nanostructures.
