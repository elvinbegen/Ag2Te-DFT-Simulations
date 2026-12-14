# Ag₂Te quantum-dot photodetector: computational pipeline

**Supporting documentation for the analysis scripts**
Elvin Beğen, İzmir Institute of Technology (İYTE), MSc thesis (supervisor: Michael Barbier)
Last updated: 8 December 2026

---

## 1. Purpose of the pipeline

The thesis evaluates colloidal β-Ag₂Te quantum dots (QDs) as the absorber of a short-wave-infrared photodetector for frequency-modulated continuous-wave (FMCW) LiDAR at 1550 nm. The optical constants of the QD layer, which are needed for the device simulations in Lumerical, are not taken from the literature. They are built step by step from our own first-principles (DFT) calculations:

1. **Bulk electronic structure** (VASP, HSE06 + spin–orbit coupling + D3(BJ)): band structure, band gaps.
2. **Effective masses** of the electron and the hole, fitted over the k-range that a carrier confined in a QD actually occupies.
3. **Size-dependent QD gap** from a hyperbolic (two-band Kane) Brus model, validated against the measured sizing data of Wang et al. (2024).
4. **Bulk dielectric function** (VASP LOPTICS, HSE06 + SOC).
5. **QD dielectric function**: scissor shift of the bulk spectrum to the QD gap, Kramers–Kronig transformation, and averaging over the measured size distribution (polydispersity).
6. **Film optical constants**: three-phase Bruggeman effective medium (QD + ligand shell + void), with the QD volume fraction from hard-sphere packing, f_QD = 0.64·[r/(r+l)]³ (Chehaibou et al. 2022), for three film datasets (D1 EDT, D2 AgNO₃, D3 AgNO₃+EDT) → n, k tables for Lumerical. *(done)*

Every number that enters the QD model (band gap, electron and hole masses, high-frequency dielectric constant) comes from our own calculations. Experimental data (Wang et al. 2024, Fig. 1m) are used only for validation and for the measured size dispersion. The film model (step 6) uses literature values for the film geometry and the ligands (packing fraction, ligand length, refractive indices); each has its source in the `LITERATURE` dictionary of `ema_film.py`.

## 2. Data flow

```mermaid
flowchart TD
    A[VASP band run<br/>HSE06+SOC, zero-weight k-points] -->|vasprun.xml| B[bandplot.py]
    B -->|band_structure_data.dat<br/>band_structure_ticks.dat| C[carrier_mass.py<br/>--carrier hole / electron]
    C -->|hole_mass_results.dat<br/>electron_mass_results.dat| D[brus.py]
    W[Wang 2024 Fig. 1m<br/>WebPlotDigitizer csv] --> D
    E[VASP LOPTICS run<br/>HSE06+SOC 4x6x4] -->|vasprun.xml| F[optics_quick.py]
    E -->|vasprun.xml| G[scissor_kk.py]
    D -->|brus_main_curve.dat<br/>QD gaps, sigma_d/d| G
    G -->|eps_inf of the QD| D
    G -->|nk_ens*.dat| H[ema_film.py<br/>Bruggeman EMA]
    H -->|ema_load_materials.lsf<br/>*_lumerical.txt| I[Lumerical]
    S[SeeK-path JSON] --> J[bz_figure.py]
```

The arrow from `scissor_kk.py` back to `brus.py` is a consistency loop: the Coulomb term of the Brus model needs the high-frequency dielectric constant ε∞ of the QD, which in turn is obtained from the scissor-shifted spectrum at the QD gap. The loop closes after one iteration because ε∞ changes the QD gap by only a few meV (Section 5 of `05_brus.md`).

## 3. Script index

| Script | Role | Documentation |
|---|---|---|
| `INCAR_HSE_LOPTICS` (+ relaxation, band, tensor inputs) | VASP inputs | `01_vasp_calculations.md` |
| `bandplot.py` | Band-structure figure and data table from a zero-weight HSE06 run | `02_bandplot.md` |
| `bz_figure.py` | Brillouin zone and band path figure | `03_bz_figure.md` |
| `carrier_mass.py` | Electron and hole effective masses (parabolic and Kane), harmonic mean, leave-one-out range | `04_carrier_mass.md` |
| `brus.py` | Hyperbolic Brus model, validation against Wang 2024, uncertainty band, size dispersion | `05_brus.md` |
| `optics_quick.py` | First check of a LOPTICS run (ε∞, bulk n, k) | `06_optics.md` |
| `scissor_kk.py` | Scissor shift, Kramers–Kronig, size-ensemble (polydispersity) n, k | `07_scissor_kk.md` |
| `ema_film.py` | Bruggeman film n, k (three datasets, bounds, MG/Wiener limits), Lumerical export | `09_ema_film.md` |
| `tensor.py`, `tensor2.py`, `mass_fit.py` (archived: `hole_mass.py`, `mass_avg.py`) | Effective-mass tensor runs and earlier mass analyses | `08_diagnostic_scripts.md` |

## 4. Computing environment

**DFT calculations.** All first-principles calculations were performed with the Vienna Ab initio Simulation Package (VASP) [Kresse & Furthmüller 1996] on the TRUBA high-performance computing infrastructure of TÜBİTAK ULAKBİM (Turkish National e-Science e-Infrastructure). Jobs were submitted with SLURM. The HSE06 + SOC runs are expensive: a structural relaxation took about six days and a LOPTICS run about [fill in] hours on [fill in: number of nodes / cores].

Acknowledgement (to be used in the thesis and in papers; check the exact wording required by TRUBA's user policy):

> The numerical calculations reported in this work were fully performed at TÜBİTAK ULAKBİM, High Performance and Grid Computing Center (TRUBA resources).

**Analysis.** All post-processing is done with Python 3 scripts that only need `numpy` and `matplotlib` (plus `scipy` and `seekpath` for `bz_figure.py`). Every script prints its usage when it is started without arguments, and every output file starts with a header line that states what it contains and where its inputs came from.

| Item | Value |
|---|---|
| DFT code | VASP [version: fill in], PAW potentials |
| HPC | TRUBA (TÜBİTAK ULAKBİM), SLURM |
| Analysis | Python 3, numpy, matplotlib; scipy, seekpath (BZ figure only) |
| Digitizing | WebPlotDigitizer (automeris.io) |

## 5. Units and conventions used in all scripts

| Quantity | Convention |
|---|---|
| Wavevector k | Cartesian, Å⁻¹, **2π included** (k = f₁b₁ + f₂b₂ + f₃b₃ with b including 2π) |
| ħ²/(2m₀) | C = 3.80998 eV·Å² |
| e²/(4πε₀) | 14.39964 eV·Å |
| Energy ↔ wavelength | E [eV] = 1239.84 / λ [nm]; 1550 nm = 0.800 eV |
| Energy ↔ frequency | ν [THz] = 241.799 × E [eV]; 1550 nm = 193.4 THz |
| Masses | in units of the free-electron mass m₀ |
| Orientation average | ε = (ε_xx + ε_yy + ε_zz)/3 (randomly oriented QDs) |
| Absorption coefficient | α = 4πk/λ, in cm⁻¹ |
| Band energies in tables | relative to the valence band maximum (VBM) on the band path |

## 6. Reproducing the results (command sequence)

```bash
# 1. band structure (in the band-run folder: vasprun.xml, KPATH.in)
python3 bandplot.py vasprun.xml --kpath KPATH.in

# 2. effective masses (same folder)
python3 carrier_mass.py band_structure_data.dat band_structure_ticks.dat --carrier hole     | tee log_mass_hole.txt
python3 carrier_mass.py band_structure_data.dat band_structure_ticks.dat --carrier electron | tee log_mass_electron.txt

# 3. QD gap model (folder with the two *_mass_results.dat and wang_fig1m/)
python3 brus.py --electron electron_mass_results.dat --hole hole_mass_results.dat --wang wang_fig1m | tee log_brus_v5.txt

# 4. optics (in the LOPTICS folder; copy brus_main_curve.dat there)
python3 optics_quick.py vasprun.xml
python3 scissor_kk.py vasprun.xml --egap-dft 0.178 --target 0.911 0.800 0.722 | tee log_scissor_v5.txt
python3 scissor_kk.py vasprun.xml --egap-dft 0.178 --ens-curve brus_main_curve.dat \
        --ens-mean 3.50 4.03 4.50 --ens-rel 0.130 | tee log_ensemble.txt

# 5. film optical constants (Bruggeman EMA; 4.03 / 3.61 / 4.80 nm, see 09_ema_film.md)
python3 scissor_kk.py vasprun.xml --egap-dft 0.178 --ens-curve brus_main_curve.dat \
        --ens-mean 3.61 4.80 4.90 5.00 5.10 --ens-rel 0.130
python3 ema_film.py nk_ens4.03_rel0.130.dat --extra nk_ens3.61_rel0.130.dat nk_ens4.80_rel0.130.dat \
        nk_ens4.90_rel0.130.dat nk_ens5.00_rel0.130.dat nk_ens5.10_rel0.130.dat --outdir ema_out_4.03
python3 ema_film.py nk_ens3.61_rel0.130.dat --outdir ema_out_3.61
python3 ema_film.py nk_ens4.80_rel0.130.dat --outdir ema_out_4.80
```

The `--target`, `--ens-mean` and `--ens-rel` values are not typed in by hand: `brus.py` prints both commands (TABLE 7 and TABLE 8 of its output).

## 7. What is *not* in the repository

- VASP pseudopotential files (POTCAR) — licensed, cannot be redistributed.
- Large VASP outputs (WAVECAR, CHGCAR, CHG, WAVEDER, full vasprun.xml). The small text tables written by the scripts are kept instead.
- Job scripts that contain user names or account information.
