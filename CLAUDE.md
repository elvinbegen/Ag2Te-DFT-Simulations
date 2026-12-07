# CLAUDE.md — guide for this repository

## What this repository is

MSc thesis of Elvin Beğen (İYTE, supervisor Michael Barbier): Ag₂Te colloidal quantum-dot (QD) photodetectors as receivers for FMCW LiDAR at 1550 nm. A first-principles-to-system simulation chain: DFT (VASP, HSE06+SOC on TRUBA) → effective masses → hyperbolic Brus QD model → QD dielectric function → Bruggeman film → Lumerical device simulations → FMCW link model.

Audience of the repository: PhD admission committees and researchers. Keep it clean, in plain and precise English, and state the purpose of every folder in its first lines.

## Where things are

- `README.md` — overview, results, roadmap, repository structure (section 7 is the target layout).
- `docs/` — detailed documentation of every script (also the thesis Supporting Information). `docs/00_overview.md` has the pipeline, data flow, conventions and the full command sequence. **Read it before changing any script.**
- `1_material/analysis/` — `bandplot.py`, `bz_figure.py`, `carrier_mass.py`; `archive/` holds diagnostic or superseded scripts (`tensor.py`, `tensor2.py`, `mass_fit.py`, `hole_mass.py`, `mass_avg.py`).
- `1_material/qd_model/` — `brus.py` (v5); `data/wang2024_fig1m/` — five WebPlotDigitizer csv files (one per measured point; rows: centre, right end of x bar, left end of x bar, top of y bar, bottom of y bar; decimal comma, `;` separator).
- `2_optical_constants/` — `optics_quick.py`, `scissor_kk.py`.
- `figures/` — PNG figures produced by the scripts (file names are those written by the scripts).

## The chain (inputs → outputs)

```
bandplot.py      vasprun.xml (band run)        → band_structure_data.dat, band_structure_ticks.dat
carrier_mass.py  the two files above           → hole_mass_results.dat, electron_mass_results.dat
brus.py          mass results + wang csv       → tables, brus_main_*.png, brus_compare_*.png, brus_main_curve.dat
scissor_kk.py    vasprun.xml (LOPTICS) + brus_main_curve.dat → nk_sc*.dat, nk_ens*.dat, figures
```

`brus.py` prints the exact `scissor_kk.py` commands (TABLE 7 and TABLE 8). The Brus ε∞ (15.6, range 15.1–16.2) comes from `scissor_kk.py` (ε₁(0) of the shifted spectrum) — keep this loop consistent if inputs change.

## Rules for code changes

- Python 3 with numpy and matplotlib only (scipy and seekpath only in `bz_figure.py`). No other dependencies without asking.
- Every script prints its usage when started without arguments, and every output file starts with a header that states its content and its inputs. Keep both.
- Units: k in Å⁻¹ with 2π included; masses in m₀; ħ²/2m₀ = 3.80998 eV·Å²; e²/4πε₀ = 14.39964 eV·Å; E[eV] = 1239.84/λ[nm]; ν[THz] = 241.799·E[eV].
- **Fit form = model form**: a mass from a Kane fit (E₀ = 0.178 eV) goes into a hyperbolic term with the same E₀; a parabolic-fit mass into a parabolic term.
- All model inputs come from our own calculations; experimental data are only for validation (and the measured size dispersion). Do not introduce literature values as model inputs.
- Do not change numerical results silently. If a change alters any number in the logs, say so and update `docs/` and `README.md`.
- Comments and docstrings in English.

## Do NOT commit

- POTCAR files (VASP licence).
- Large VASP outputs: WAVECAR, CHGCAR, CHG, WAVEDER, vasprun.xml, OUTCAR, PROCAR, DOSCAR, EIGENVAL, XDATCAR.
- Cluster job scripts with user names, account names or HPC paths (e.g. `vasp_job.slurm`).
- Full INCAR files unless the author decides to share them; a template with the main tags is enough (`docs/01_vasp_calculations.md` shows them).

## Status (December 2026)

Done: structure, band structure, masses (`carrier_mass.py`), Brus v5 (validated, χ²/N = 1.11, 1550 nm → 4.03 nm), LOPTICS, scissor + KK, size ensemble (σ_d/d = 0.130).
Next: Bruggeman EMA (QDs + ligand matrix n = 1.5 or 1.0, fill fraction 0.3–0.6) → Lumerical n,k tables (600–2200 nm, ≤ 5 nm steps in 1400–1600 nm, frequency column). Then vertical-stack and waveguide device simulations.

Known limitation to keep visible: the absorption peak just above the QD gap is mesh-sensitive (4×6×4); its effect is handled at device level (k scaling, comparison with measured EQE).

## Acknowledgement text

"The numerical calculations reported in this work were fully performed at TÜBİTAK ULAKBİM, High Performance and Grid Computing Center (TRUBA resources)."
