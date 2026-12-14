# ema_film.py — effective-medium optical constants of Ag₂Te QD films

## 1. Purpose

`scissor_kk.py` gives the dielectric function of the **QDs themselves** (`nk_ens4.03_rel0.130.dat`). A real QD film is not pure Ag₂Te: it contains QD cores, the ligand layer on each QD surface, and empty space between the particles. `ema_film.py` mixes these phases with an effective-medium approximation (EMA) and writes the film n, k in a form Lumerical can import.

Three film types are produced. They are the two QD layers of the Wang et al. 2025 photodiode and the EDT film of our own architecture.

| Dataset | Film | Used for |
|---|---|---|
| D1_EDT | Ag₂Te QDs after 1,2-ethanedithiol (EDT) exchange | current architecture |
| D2_AgNO3 | Ag₂Te QDs after AgNO₃ exchange | bottom QD layer of Wang 2025 |
| D3_AgNO3EDT | Ag₂Te QDs after AgNO₃, then EDT | top QD layer of Wang 2025 |

Each dataset has a **main** variant and **lower/upper bounds** that carry the uncertainty of the literature inputs.

## 2. Background

**Bruggeman EMA.** Each phase i, with dielectric function εᵢ and volume fraction fᵢ, is treated as spheres embedded in the effective medium itself. The effective ε is the root of

$$\sum_i f_i\,\frac{\varepsilon_i-\varepsilon}{\varepsilon_i+2\varepsilon}=0,\qquad \sum_i f_i = 1 .$$

All phases are treated the same way, which suits dense films where no phase is a dilute "host" (Chehaibou et al. 2022).

**Maxwell Garnett (MG)** treats one phase as the host and the other as isolated inclusions:

$$\varepsilon_{MG}=\varepsilon_h\,\frac{\varepsilon_i+2\varepsilon_h+2f_i(\varepsilon_i-\varepsilon_h)}{\varepsilon_i+2\varepsilon_h-f_i(\varepsilon_i-\varepsilon_h)} .$$

For a two-phase film, the two host choices give the Hashin–Shtrikman limits:
- matrix as host: the dilute, lower limit;
- QD as host: the upper limit.

The Wiener limits (series and parallel averages) are wider still. The script reports all of them at 1550 nm as a check of the EMA choice. Only Bruggeman results are written for Lumerical.

**Hard-sphere packing (volume fractions).** Each QD of radius r = d/2 carries a ligand shell of thickness l (the ligand length). These coated spheres pack randomly at the random-close-packing fraction PF = 0.64. The formula is Eq. 3 of Chehaibou et al. 2022:

$$f_{QD}=PF\left(\frac{r}{r+l}\right)^3,\qquad f_{shell}=PF-f_{QD},\qquad f_{void}=1-PF .$$

The first expression is Chehaibou's; the split of the remaining volume into shell and void is this work's addition.

- **shell:** the ligand layer around each QD.
- **void:** the empty space between the packed spheres (n = 1). This is the standard "void" phase of ellipsometry EMA modelling (Aspnes 1982).

Only l changes from one ligand to the next. Treating the whole shell as ligand overestimates the ligand content, because a short ligand such as EDT does not fill the shell completely. This is why the lower bound (shell = void) is also given.

**Optical constants.** (n + ik)² = ε, and α = 4πk/λ.

## 3. Inputs and sources

Everything not computed in this work sits in the `LITERATURE` dictionary at the top of the script, with its source. The same list is written to `ema_parameters_and_sources.txt` in every run.

| Symbol | Value | Meaning | Source |
|---|---|---|---|
| ε_QD(E) | file | QD dielectric function (size ensemble) | this work: `scissor_kk.py` |
| d | 4.03 nm | mean QD diameter (read from the file header) | this work: `brus.py` v5 |
| PF | 0.64 | random close packing | Chehaibou 2022, Eq. 3 and Methods (citing Murray, Kagan & Bawendi, Annu. Rev. Mater. Sci. 30, 545 (2000), doi:10.1146/annurev.matsci.30.1.545); Scott & Kilgour, J. Phys. D 2, 863 (1969), doi:10.1088/0022-3727/2/6/311 |
| l_EDT | 0.5 nm | ligand length (shell thickness), EDT | Chehaibou 2022, Results and Methods, from Weidman, Yager & Tisdale, Chem. Mater. 27, 474 (2015), doi:10.1021/cm503626s |
| l_atomic | 0.3 nm | ligand length, iodide (NH₄I); used for Ag⁺ by analogy | Chehaibou 2022 (as above); analogy, not measured for Ag₂Te |
| n_EDT | 1.558 | liquid EDT, n20/D, k = 0 | Sigma-Aldrich 02390 |
| n_AgNO3 | 1.744 | crystalline AgNO₃ (upper bound only) | CRC Handbook, 61st ed. (1980) |
| nh_EDT_fit | 1.9 | host index fitted to ellipsometry of EDT-capped PbS films | Chehaibou et al., Nanoscale 14, 2711 (2022), doi:10.1039/D1NR07770H |
| nh_NH4I_fit | 2.1 | same, NH₄I-capped films | Chehaibou 2022 |
| n_void | 1 | empty space | definition |

**Constant ligand index.** The ligand indices are taken as constant and lossless over 600–2200 nm. The precedent is Chehaibou 2022, who modelled PbS NC film ellipsometry over 0.45–2.1 µm with a constant, real host index. No measured near-infrared dispersion of EDT was found. The bounds cover this uncertainty.

**Consistency check (Chehaibou 2022, PbS 1200 films).** With these l values, the hard-sphere model gave:
- EDT: f_NC = 33 %, against 32 % fitted to ellipsometry. Good agreement.
- NH₄I: 42 %, against 49 % fitted. The model underestimates f for the atomic ligand, so the D2 main value is conservative.

Chehaibou also reports that the host index's spectral dependence is weak: replacing n(λ) by its spectral average changed the simulated diode absorption only little.

**Note on Wang 2025.** Supplementary Note 1 of Wang 2025 uses a "packing density ~0.75" to estimate the density of states. That is an estimate without a measurement and is close to the ordered close-packing limit of bare spheres (0.74). It is not used here; it would be an extreme upper bound for f_QD.

## 4. Datasets and variants

| Dataset | Variant | Phases | l (nm) | Shell / host |
|---|---|---|---|---|
| D1_EDT | main | QD + shell + void | 0.5 | EDT 1.558 |
| | low | QD + void | 0.5 | shell → void |
| | high | QD + host | 0.5 | host 1.9 (EDT fit) |
| D2_AgNO3 | main | QD + void | 0.3 | void (salt rinsed off) |
| | highsalt | QD + shell + void | 0.3 | AgNO₃ crystal 1.744 |
| | high | QD + host | 0.3 | host 2.1 (NH₄I fit) |
| D3_AgNO3EDT | main | QD + shell + void | 0.5 | EDT (EDT is the last step) |
| | low | QD + void | 0.5 | shell → void |
| | high | QD + shell + void | 0.3 | EDT shell with the AgNO₃ ligand length |

**Why the AgNO₃ shell is void.** In Wang 2025 every layer is treated for 30 s and then rinsed twice with acetonitrile and once with toluene. Their supporting information gives two pieces of evidence:
- **Fig. S6 (FTIR):** after AgNO₃ treatment, the C–H stretching bands of the organic ligands (~2850–2920 cm⁻¹) and most of the carboxylate bands disappear, and no strong nitrate band (~1350–1380 cm⁻¹) appears. The organic shell is removed and the salt is not left in the film in a detectable amount.
- **Fig. S7 (XPS):** the Ag/Te ratio rises to 6.35, against 1.70 for EDT only and 2.56 for AgNO₃+EDT. Ag⁺ stays on the QD surface.

AgNO₃ is therefore not a separate optical phase. Its effect is a short ligand (Ag⁺ on the surface), which means a larger f_QD. The `highsalt` variant covers the opposite case, where salt is left in the film.

**D1 and D3 main are optically identical.** The two films differ in doping: hole concentration p ≈ 3×10¹⁷ cm⁻³ for EDT versus p ≈ 2×10¹³ cm⁻³ for AgNO₃+EDT (Wang 2025). That difference enters the electrical model, not the optical one. D3 is kept as a separate file so it can be updated independently.

**QD size for the Wang stack.** The films of Wang 2025 absorb at about 1400 nm (Fig. S8, read by eye; EDT-only slightly longer, ~1420 nm), not at 1550 nm. To reproduce their device, run the script with a QD ensemble whose gap is at that wavelength, not with the 4.03 nm file:
- 1400 nm corresponds to 0.886 eV. Find the matching d in `brus_main_curve.dat` (about 3.6 nm).
- Generate that ensemble with `scissor_kk.py --ens-mean <d>`.

The 4.03 nm file is for our own 1550 nm architecture.

## 5. Numerics

- **Wavelength grid:** 600–2200 nm; 10 nm steps, and 2 nm steps in 1400–1600 nm. The input ε_QD is interpolated linearly in energy onto this grid. Note: the input energy step (~0.01 eV ≈ 12 nm at 1550 nm) is coarser than the 2 nm output step, so points in between are interpolated, not new information.
- **Bruggeman root:** The N-phase equation is turned into a polynomial of degree N, and its roots are found at every point.
  - At the lowest energy, the root with Im ε ≥ 0 and the largest real part is taken. For real, positive εᵢ there is exactly one positive root.
  - At each following point, the root closest to the previous one is taken (continuation). This follows the physical branch.
  - The residual is checked; the script reports the maximum relative residual (TABLE 5).
- **Checks printed (TABLE 5):**
  - maximum Bruggeman residual (< 1e-8);
  - number of points with k < 0 (must be 0);
  - Bruggeman α(1550) inside the two MG limits.
- **Validation of the solver:**
  - The 2-phase result was compared with the analytic root ε = [b + √(b² + 8ε₁ε₂)]/4, with b = (3f₁−1)ε₁ + (3f₂−1)ε₂: identical.
  - The 3-phase result was compared with an independent implementation: identical.

## 6. Usage

```
python3 ema_film.py nk_ens4.03_rel0.130.dat
python3 ema_film.py nk_ens4.03_rel0.130.dat --extra nk_ens3.50_rel0.130.dat nk_ens4.50_rel0.130.dat
```

Options:

| Option | Meaning |
|---|---|
| `--d` | mean QD diameter, needed only if the header has no `<d>=… nm` |
| `--extra` | other QD sizes, main variants only (TABLE 4) |
| `--outdir` | output folder (default `ema_out`) |

Type `--` by hand; copied dashes can turn into a single long dash.

### Runs used in the thesis

```bash
python3 scissor_kk.py vasprun.xml --egap-dft 0.178 --ens-curve brus_main_curve.dat --ens-mean 3.61 4.80 4.90 5.00 5.10 --ens-rel 0.130
python3 ema_film.py nk_ens4.03_rel0.130.dat --extra nk_ens3.61_rel0.130.dat nk_ens4.80_rel0.130.dat nk_ens4.90_rel0.130.dat nk_ens5.00_rel0.130.dat nk_ens5.10_rel0.130.dat --outdir ema_out_4.03
python3 ema_film.py nk_ens3.61_rel0.130.dat --outdir ema_out_3.61
python3 ema_film.py nk_ens4.80_rel0.130.dat --outdir ema_out_4.80
```

- **4.03 nm:** Brus gap of the main model at 1550 nm.
- **3.61 nm:** Brus gap equals the first absorption peak of the QDs of Wang et al. 2025 (1400 nm = 0.886 eV).
- **4.80 nm:** k peak of the QD ensemble at 1550 nm (chosen from the 4.80 / 4.90 / 5.00 / 5.10 nm scan, TABLE 4).

All with σ_d/d = 0.130.

## 7. Outputs (`ema_out/`)

| File | Content |
|---|---|
| `ema_<DS>_<var>_nk.dat` | λ [nm], E [eV], f [THz], ε₁, ε₂, n, k, α [cm⁻¹]; the header records the input file, its header, s, all fractions and indices |
| `ema_<DS>_<var>_lumerical.txt` | numbers only: f [Hz], ε₁, ε₂ (ε₂ > 0 = loss), ascending frequency |
| `ema_load_materials.lsf` | Lumerical script; creates every variant as a "Sampled 3D data" material named `Ag2Te_<DS>_<var>` |
| `ema_parameters_and_sources.txt` | all parameters, sources and formulas of the run |
| `ema_methods_1550nm.dat` | Bruggeman vs MG vs Wiener at 1550 nm |
| `ema_nk.png`, `ema_nk_freq.png` | film n and k of all variants vs wavelength and vs frequency |
| `ema_alpha1550_vs_fQD.png` | α(1550 nm) vs f_QD for four matrix choices; vertical lines are the dataset main values |

Printed tables:

| Table | Content |
|---|---|
| 0 | literature parameters |
| 1 | geometry of each variant |
| 2 | n, k, α at 1310 nm (Wang LiDAR laser), 1450 nm (Wang EQE peak) and 1550 nm |
| 3 | EMA method comparison |
| 4 | other QD sizes |
| 5 | checks |

**Lumerical import.** Run `ema_load_materials.lsf` from the folder that holds the `*_lumerical.txt` files. Then:
1. Check the fit of each material in the Material Explorer.
2. Run a thin-slab absorption test, to confirm the loss sign convention (Im ε > 0 must absorb).

## 8. Limitations

- **Ligand lengths are PbS values** (Chehaibou 2022 / Weidman 2015). For AgNO₃ the value is an analogy with atomic ligands. f_QD is the parameter the film absorption depends on most strongly (see `ema_alpha1550_vs_fQD.png`).
- **The geometry is idealized.** The hard-sphere model assumes a random close-packed, crack-free film; real films may have cracks or extra voids, which would lower f_QD.
- **The QD spectrum carries its own limitation.** The near-gap peak–valley limitation of the QD dielectric function (docs/07) is carried into the film. The EMA does not correct it.
- **EMA validity.** Spherical inclusions and the quasi-static limit (QD ≪ λ) are assumed. Near touching particles, neither MG nor Bruggeman is exact; the MG limits printed in TABLE 3 show the possible range.

## 9. References

- D. E. Aspnes, Thin Solid Films 89, 249 (1982), doi:10.1016/0040-6090(82)90590-9.
- G. D. Scott, D. M. Kilgour, J. Phys. D 2, 863 (1969), doi:10.1088/0022-3727/2/6/311.
- C. B. Murray, C. R. Kagan, M. G. Bawendi, Annu. Rev. Mater. Sci. 30, 545 (2000), doi:10.1146/annurev.matsci.30.1.545.
- M. C. Weidman, K. G. Yager, W. A. Tisdale, Chem. Mater. 27, 474 (2015), doi:10.1021/cm503626s.
- A. Chehaibou et al., Nanoscale 14, 2711 (2022), doi:10.1039/D1NR07770H; A. Chehaibou, PhD thesis, Univ. Lille (2023).
- Y. Wang et al., Adv. Mater. 37, 2500977 (2025), doi:10.1002/adma.202500977, and its Supporting Information (Note S1, Figs. S6–S8, S11).
- Sigma-Aldrich, 1,2-Ethanedithiol, product 02390. CRC Handbook of Chemistry and Physics, 61st ed. (1980), AgNO₃.
