# bz_figure.py — Brillouin zone and band path

## Purpose

Draws the first Brillouin zone (BZ) of the β-Ag₂Te cell used in all calculations, with the high-symmetry points and the band path. The figure documents which path the band structure follows.

## What it does

1. **Lattice**: the real-space lattice of the band POSCAR is written into the script (`LAT`, rows = a₁, a₂, a₃ in Å; b along y).
2. **Atomic positions**: fractional positions and species are read from a SeeK-path JSON export of the same P2₁/c structure (Ag → Z = 47, Te → Z = 52).
3. **SeeK-path** (`seekpath.get_path`, with time-reversal symmetry) returns the primitive lattice, the reciprocal lattice (2π included), the high-symmetry points and the path in the HPKOT convention. The script prints the space group and checks that the primitive lattice equals the band POSCAR lattice.
4. **First BZ = Wigner–Seitz cell of the reciprocal lattice.** A 5 × 5 × 5 block of reciprocal lattice points is built, its Voronoi diagram is computed (`scipy.spatial.Voronoi`), and the faces of the Voronoi cell around the origin are drawn.
5. **Plot**: the BZ is drawn in 3D with the path in red and labelled points. The axes are permuted so that b₂ (the monoclinic axis) points up.

## Usage

```bash
python3 bz_figure.py seekpath_structure.json [elev] [azim] [outname]
python3 bz_figure.py brzonerfigure.txt 22 -48 Ag2Te_BZ
```

| Argument | Default | Meaning |
|---|---|---|
| 1 | – | SeeK-path JSON (structure as returned by the SeeK-path web tool) |
| 2 | 18 | elevation angle of the 3D view (degrees) |
| 3 | −62 | azimuth angle (degrees) |
| 4 | `Ag2Te_BZ` | output base name |

## Outputs

`<outname>.png` (300 dpi) and `<outname>.pdf`. The terminal output lists the fractional coordinates of all high-symmetry points and the path segments.

## Requirements

`numpy`, `scipy`, `matplotlib`, `seekpath`.

## References

- Y. Hinuma, G. Pizzi, Y. Kumagai, F. Oba, I. Tanaka, Comput. Mater. Sci. 128, 140 (2017) — SeeK-path / HPKOT convention.
