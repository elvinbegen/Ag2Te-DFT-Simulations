# optics_quick.py — first check of a LOPTICS run

## Purpose

A quick sanity check of a VASP LOPTICS calculation before any further processing: is the dielectric function physically reasonable, and does it agree with the literature for bulk β-Ag₂Te? It does not apply any QD correction.

## What it does

1. Reads the frequency-dependent dielectric tensor from `vasprun.xml` (density–density response, independent-particle approximation, no local-field effects). It uses the full energy grid (NEDOS points). If only an OUTCAR is given, it falls back to the OUTCAR table, which contains only every tenth energy point.
2. Reports the energy grid (number of points, step, maximum energy).
3. Gives the high-frequency dielectric constant ε∞ = ε₁(ω → 0) for each tensor component and the trace average.
4. Computes the orientation average ε = (ε_xx + ε_yy + ε_zz)/3 (randomly oriented crystallites / QDs).
5. Computes the bulk refractive index and extinction coefficient from n + ik = √(ε₁ + iε₂) (principal root, n, k ≥ 0) and prints them at reference wavelengths.

## Usage

```bash
python3 optics_quick.py              # vasprun.xml if present, otherwise OUTCAR
python3 optics_quick.py vasprun.xml
python3 optics_quick.py OUTCAR
```

## Outputs

| File | Content |
|---|---|
| `eps_avg_bulk.dat` | E [eV], ε₁, ε₂ (orientation average), n, k |
| `eps_tensor_bulk.dat` | E, ε₁ (xx yy zz xy yz zx), ε₂ (xx yy zz xy yz zx) |
| `eps_tensor_bulk.png` | ε₂ and ε₁ of all components and the average, 0–6 eV |
| `nk_bulk.png` | bulk n and k |

## Results (HSE06+SOC, 4 × 6 × 4)

- ε₁(0): xx 14.84, yy 19.86, zz 66.67, zx 4.41; average **33.8**. The zz component is dominated by a strong peak of ε₂ at 0.2–0.35 eV.
- Above ~0.5 eV the spectrum is reasonable: n ≈ 4.0–4.3 at 700 nm, close to the 4.14–4.42 of Zhu and Pandey (2019).
- The large ε∞ is caused by the strong low-energy peak, which is sensitive to the k-point mesh (a 2 × 2 × 2 test gave ε∞ ≈ 193). See `01_vasp_calculations.md` and `07_scissor_kk.md`.

## References

- M. Gajdoš, K. Hummer, G. Kresse, J. Furthmüller, F. Bechstedt, Phys. Rev. B 73, 045112 (2006) — LOPTICS.
- J. Zhu, R. Pandey, J. Phys. Chem. Solids 129, 41 (2019) — reference optical data for Ag₂Te.
