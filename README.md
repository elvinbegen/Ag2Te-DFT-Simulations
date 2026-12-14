# Ag₂Te Colloidal Quantum Dot Receivers for FMCW LiDAR

### A first-principles-to-system design chain: from DFT band structure to quantum-dot optics, waveguide-integrated photodetectors and an FMCW link model

**Elvin Beğen** · MSc Thesis, Photonics · Izmir Institute of Technology (IZTECH) · Supervisor: Michael Barbier

> **Status (December 2026):** in progress. The material chain is complete up to the optical constants of the quantum dots: bulk electronic structure, effective masses, a validated size-dependent QD model, the bulk dielectric function, the QD dielectric function including the measured size distribution, and the effective-medium (Bruggeman) optical constants of QD films for three QD sizes. Next: Lumerical import test and device simulations. Results are preliminary and will be updated.

---

## 1. Motivation

Autonomous vehicles increasingly rely on **FMCW (frequency-modulated continuous-wave) LiDAR**. It measures distance and velocity by mixing the returning light with a reference beam, the local oscillator (LO), on a photodetector. Most systems operate near **1550 nm**, where eye-safety limits allow higher laser power. Real FMCW receivers are increasingly built as **photonic integrated circuits (PICs)** on silicon, with waveguide photodetectors on the chip. Detectors at this wavelength are mostly based on InGaAs or Ge, which require epitaxial growth or hybrid integration.

**Colloidal quantum dots (QDs)** are nanocrystals made in solution. They can be deposited directly on a silicon chip at low cost, and their absorption edge can be tuned by changing their size. **Silver telluride (Ag₂Te)** QDs absorb in the short-wave infrared and, unlike PbS or HgTe QDs, contain no lead or mercury (RoHS-compliant).

**Thesis question:** Can a Ag₂Te QD photodetector work as an efficient, low-cost receiver for FMCW LiDAR? If so, which device geometry and which operating window (range, chirp, bandwidth) make it possible?

## 2. What makes this work different

- **Coherent detection, not imaging or time-of-flight.** Ag₂Te QD photodetectors have been shown for imaging (Wang et al., *Nat. Photonics* 2024) and for pulsed time-of-flight LiDAR (Wang et al., *Adv. Mater.* 2025). In FMCW, the strong LO amplifies the weak signal. When the LO shot noise dominates, the detector's dark current and amplifier noise matter much less. What still matters are the quantum efficiency and the speed. Coherent detection therefore changes which properties of a QD detector matter. In an earlier on-chip comparison of Ge, InGaAs and QD photodetectors, which assumed direct detection, QDs stood out for their low dark current but were the slowest (Xu, Hu & Wang, *JOSA B* 2021). This thesis revisits that comparison under coherent detection.
- **Material properties from first principles.** Instead of a single literature absorption coefficient, the size- and fill-fraction-dependent optical constants n(λ), k(λ) of the QD film are derived from density functional theory (DFT). Experimental data are used for **validation only**, never as model inputs.

## 3. Simulation architecture

```
 1. MATERIAL            2. OPTICAL CONSTANTS        3. DEVICE OPTICS              4. ELECTRICAL           5. SYSTEM
 ───────────            ────────────────────        ────────────────              ─────────────           ─────────
 VASP, HSE06+SOC        ε(ω) (LOPTICS)              A. Vertical stack (baseline)  Transit time + RC       FMCW link model
 band structure    ──►  + scissor (QD gap)    ──►     TMM, FDTD check       ──►   (analytical)      ──►   (Python):
 effective masses       + Kramers–Kronig            B. Waveguide receiver         dark current            chirp, LO mixing,
 QD gap (Brus)          + Bruggeman EMA               FDE: Γ, modal loss, L₉₅     OghmaNano check         SNR vs range,
                        → n, k files                  FDTD: transitions           → responsivity,         range–Doppler
                                                                                   bandwidth, NEP
                                                                                                          ▲
 Validation: measured QD gaps,         Validation: measured film                                          │
 bulk-gap literature                   absorption spectrum                        6. BENCH: 650 nm FMCW-style
                                                                                     setup to validate the DSP chain
```

| Stage | Question it answers | Tools | Main output |
|---|---|---|---|
| 1. Material | What are the band gap, effective masses and QD gap vs size? | VASP, VASPKIT, Python | E_g, m*, QD size for 1550 nm |
| 2. Optical constants | What are n and k of a QD film for a given QD size and fill fraction? | VASP (LOPTICS), Python | n,k files (Lumerical "sampled data" format) |
| 3A. Vertical stack | What is the best a conventional top-illuminated QD photodiode can do? | TMM, Lumerical FDTD | Absorption vs thickness (baseline) |
| 3B. Waveguide receiver | How much of the guided mode overlaps the QD layer, and how long must the detector be? | Lumerical MODE (FDE, EME), FDTD | Confinement factor Γ, modal absorption, L₉₅, design map |
| 4. Electrical | How fast, how noisy, how efficient? | Analytical transit/RC model, OghmaNano | Responsivity, bandwidth, NEP, sensitivity table |
| 5. System | What range and resolution does the receiver allow in an FMCW LiDAR? | Python (optionally Lumerical INTERCONNECT) | SNR vs range; comparison of vertical stack, waveguide and InGaAs |
| 6. Bench | Does the signal-processing chain work on real data? | 650 nm laboratory setup | Validation figure for the DSP model |

## 4. Results so far (preliminary)

All inputs of the QD model come from our own HSE06+SOC calculations. Experimental data (Wang et al. 2024) are used for validation and for the measured size distribution only. Detailed documentation of every script: [`docs/`](docs/00_overview.md).

**Bulk electronic structure (monoclinic β-Ag₂Te, P2₁/c, HSE06+SOC+D3):**
- Narrow-gap semiconductor. **Direct gap at Γ: 0.178 eV** (reference gap of the QD model); smallest gap along the band path 0.129 eV.
- The valence band has a small dip at Γ; the true valence-band maximum lies off the high-symmetry path, so the fundamental gap is ≤ 0.120 eV.
- The conduction band near Γ is almost linear in k (consistent with β-Ag₂Te being a narrow-gap topological insulator), so band-edge effective-mass tensors are not meaningful for this material.

**Effective masses** (fitted over the k-range of a confined carrier, k ≤ π/R ≈ 0.17 Å⁻¹, two-band Kane model with E₀ = E_g, same method for both carriers):
- Electron: **0.032 m₀** (leave-one-out range 0.027–0.044); the Kane model fits the conduction band 20–30× better than a parabola along the light directions.
- Hole at Γ: **0.95 m₀** (0.91–1.00). Confinement in Ag₂Te QDs is controlled almost entirely by the electron.

**Size-dependent QD gap (hyperbolic Brus model, in-house inputs only):**
- Agrees with the measured first-exciton energies of Wang et al. within their error bars: **χ²/N = 1.11**, RMS 0.107 eV. Indirect-gap and parabolic variants are rejected by the data (χ²/N 5.5 and 3.7).
- QD diameter for a first exciton at 1550 nm: **4.03 nm** (uncertainty 3.43–4.39 nm, dominated by the electron mass); the empirical sizing curve gives 3.88 nm.

**Optical constants of the QDs:**
- Bulk dielectric function from HSE06+SOC LOPTICS (4×6×4 mesh); Kramers–Kronig implementation verified to 0.2%.
- QD dielectric function by a scissor shift to the QD gap and Kramers–Kronig, **averaged over the measured size distribution** (σ_d/d = 13%). The resulting edge width (FWHM 0.21 eV) matches the measured width of the first absorption peak (~0.24 eV).
- The high-frequency dielectric constant of the QD used in the Coulomb term of the QD model, ε∞ = 15.6 (range 15.1–16.2), comes from this calculation (scissor-shifted spectrum at the 1550 nm gap). The size-ensemble spectrum gives 15.4, inside this range, so the loop between the QD model and the optics is self-consistent.
- Known limitation: the height of the absorption peak just above the gap depends on the k-point mesh; its effect will be quantified at device level.

**Optical constants of QD films (Bruggeman EMA, `ema_film.py`):**
- A QD film is modelled as three phases: QD cores, the ligand shell and void. The QD volume fraction follows from hard-sphere packing, f_QD = 0.64·[r/(r+l)]³ (Chehaibou et al. 2022). Three film types are produced: D1 (EDT), D2 (AgNO₃) and D3 (AgNO₃ + EDT), each with lower and upper bounds. The film n, k are exported as Lumerical materials.
- Three QD sizes were run, all with σ_d/d = 0.130 (main variants, 1550 nm; D1 = EDT, D2 = AgNO₃):

| ⟨d⟩ (nm) | Size choice | f_QD D1 / D2 | α D1 (cm⁻¹) | α D2 (cm⁻¹) | QD k peak (nm) |
|---|---|---|---|---|---|
| 3.61 | Wang 2025 peak (1400 nm) | 0.307 / 0.404 | 1.09×10⁴ | 1.94×10⁴ | 1260 |
| 4.03 | Brus gap at 1550 nm | 0.329 / 0.422 | 2.75×10⁴ | 4.70×10⁴ | 1360 |
| 4.80 | QD k peak at 1550 nm | 0.363 / 0.449 | 5.77×10⁴ | 8.35×10⁴ | 1550 |

- Main finding: the QD volume fraction f_QD controls the film absorption; the matrix choice changes α(1550) by about ±20 % at f_QD = 0.33.

<p align="center">
  <img src="figures/band_structure.png" width="49%" alt="HSE06+SOC band structure of monoclinic beta-Ag2Te"/>
  <img src="figures/brus_main_eV.png" width="49%" alt="QD gap versus diameter: hyperbolic Brus model against measured points"/>
</p>
<p align="center"><em>Left: HSE06+SOC band structure of β-Ag₂Te. Right: QD gap vs diameter from the hyperbolic Brus model (in-house inputs, shaded: uncertainty) compared with the measured points of Wang et al. 2024; dotted line: 1550 nm (0.800 eV).</em></p>

<p align="center">
  <img src="figures/scissor_kk_ensemble.png" width="85%" alt="n and k of the QD size ensemble versus wavelength and frequency"/>
</p>
<p align="center"><em>Refractive index n and extinction coefficient k of the QDs for three mean sizes, averaged over the measured size distribution (thick lines), against wavelength (top) and frequency (bottom).</em></p>

<p align="center">
  <img src="figures/ema_alpha1550_vs_fQD_4.03nm.png" width="60%" alt="Film absorption coefficient at 1550 nm versus QD volume fraction"/>
</p>
<p align="center"><em>Absorption coefficient of the 4.03 nm QD film at 1550 nm versus QD volume fraction for four matrix choices; vertical lines: main values of the datasets.</em></p>

## 5. Project history

- **Earlier stage:** An earlier project report (TAP) modelled Ag₂Te with a tetragonal structure and PBE, and proposed a top-illuminated vertical photodiode (ITO / ZnO / Ag₂Te QD / MoO₃ / Au on Si). Two problems with that approach were identified. The tetragonal structure is the wrong crystal phase for room-temperature Ag₂Te. 
- **Current stage:** The material chain was rebuilt on the correct **monoclinic β-phase** with **HSE06 + spin–orbit coupling** and validated against experiment.

## 6. Roadmap

**Material and optical constants**
- [x] HSE06+SOC+D3 structure relaxation of monoclinic β-Ag₂Te
- [x] HSE06+SOC band structure and convergence checks
- [x] Effective-mass tensor runs (diagnostic: nearly linear conduction band, off-path VBM)
- [x] Electron and hole masses with one consistent method (`carrier_mass.py`)
- [x] Hyperbolic Brus model validated against measured QD gaps with error bars
- [x] HSE06+SOC LOPTICS (4×6×4), Kramers–Kronig check
- [x] Scissor shift and size-ensemble (polydispersity) dielectric function of the QDs
- [x] Bruggeman EMA (three-phase, D1/D2/D3 with bounds) for 3.61, 4.03 and 4.80 nm → Lumerical n,k files
- [ ] Validation against measured Ag₂Te QD film absorption / EQE (Wang et al. 2025)

**Device, electrical and system**
- [ ] Lumerical import test (single film)
- [ ] Vertical-stack device with the 3.61 nm films (Wang 2025 stack), compared with the measured EQE; k-scaling
- [ ] Design at 4.03 and 4.80 nm
- [ ] Baseline: vertical stack with TMM, FDTD check at the optimum
- [ ] Waveguide receiver (FDE): Γ, modal absorption and L₉₅ vs QD thickness, waveguide width and thickness; SiN vs Si platforms
- [ ] Taper and transition regions (EME / FDTD)
- [ ] Electrical model: transit time, RC limit, dark current; responsivity, bandwidth and NEP
- [ ] FMCW link model: SNR vs range; vertical stack vs waveguide vs InGaAs
- [ ] 650 nm bench validation of the signal-processing chain
- [ ] Open question: QD film linearity and saturation under strong LO power

## 7. Repository structure

```
.
├── README.md
├── docs/                         # script documentation (= Supporting Information)
│   ├── 00_overview.md            # pipeline, data flow, computing environment, conventions
│   ├── 01_vasp_calculations.md … 09_ema_film.md
│   └── Supporting_Information_scripts.docx
├── figures/                      # figures produced by the scripts
├── monoclinic/                   # β-Ag₂Te (P2₁/c), main results
│   ├── 01_Geometry_Optimization/ # HSE06+D3 relaxation inputs (INCAR, KPOINTS, POSCAR)
│   ├── 02_Band_Calculation/      # bandplot.py, bz_figure.py
│   │   ├── HSE06_Band_Calculation/   # zero-weight HSE06+SOC band run inputs
│   │   └── PBE_Band_Calculation/     # PBE+SOC run (starting WAVECAR) + plot
│   ├── 03_Effective_Mass/        # carrier_mass.py
│   │   └── archive/              # tensor.py, tensor2.py, mass_fit.py, hole_mass.py, mass_avg.py
│   ├── 04_QD_Model/              # brus.py
│   │   └── data/wang2024_fig1m/  # digitized points with error bars (5 csv files)
│   ├── 05_Optical_Properties/    # INCAR_HSE_LOPTICS, optics_quick.py, scissor_kk.py
│   └── 06_Film_EMA/              # ema_film.py (Bruggeman film n, k → Lumerical)
└── tetragonal/                   # earlier PBE work on the tetragonal phase (archived, see Section 5)
```

The device, electrical and system stages (3–6) will be kept in separate repositories, starting with [QD-Photodetector-Simulations](https://github.com/elvinbegen/QD-Photodetector-Simulations).

## 8. Tools

VASP · VASPKIT · SeeK-path · Python (NumPy, SciPy, Matplotlib) · Ansys Lumerical 2024 (MODE: FDE/EME, FDTD, INTERCONNECT) · Solcore / tmm · OghmaNano · WebPlotDigitizer · TRUBA HPC (TÜBİTAK ULAKBİM)

## 9. Key references

1. L. E. Brus, *J. Chem. Phys.* **80**, 4403 (1984).
2. Y. Wang, A. Suna, W. Mahler, R. Kasowski, *J. Chem. Phys.* **87**, 7315 (1987).
3. E. O. Kane, *J. Phys. Chem. Solids* **1**, 249 (1957).
4. J. Heyd, G. E. Scuseria, M. Ernzerhof, *J. Chem. Phys.* **118**, 8207 (2003).
5. Y. Wang, L. Peng, J. Schreier, Y. Bi, A. Black, A. Malla, S. Goossens, G. Konstantatos, *Nat. Photonics* **18**, 236–242 (2024) — Ag₂Te QD photodetectors and image sensors. https://doi.org/10.1038/s41566-023-01345-3
6. Y. Wang et al., *Adv. Mater.* (2025) — SWIR LiDAR with Ag₂Te QDs.
7. Q. Xu, J. Hu, X. Wang, *JOSA B* **38**, 194 (2021) — on-chip Ge, InGaAs and QD photodetectors compared.
8. PbS QD photodiodes integrated on SiN waveguides, *ACS Photonics* (2023); on Si waveguides, *APL Photonics* **9**, 066113 (2024).

## Acknowledgement

The numerical calculations reported in this work were fully performed at TÜBİTAK ULAKBİM, High Performance and Grid Computing Center (TRUBA resources).
