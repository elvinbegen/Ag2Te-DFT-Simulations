# Digitized sizing data, Wang et al. 2024

Source: Y. Wang et al., Nat. Photonics 18, 236 (2024), Fig. 1m (QD bandgap vs QD size).
Digitized with WebPlotDigitizer (automeris.io), 2 December 2026.

One file per measured point, ordered by size (Dataset_1 = smallest dot). Each file has five rows, `x;y` with a decimal comma:

1. centre of the point (diameter [nm]; bandgap [eV])
2. right end of the horizontal error bar
3. left end of the horizontal error bar
4. top end of the vertical error bar
5. bottom end of the vertical error bar

Horizontal bars: standard deviation of the TEM size distribution; vertical bars: FWHM of the first absorption peak (caption of Fig. 1 in the paper). Read by `brus.py --wang`.
