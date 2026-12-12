# Fourier intensity measurements

All numerical inputs are constructed by the scripts. The CSVs are generated checks and illustrations, not measurements from a detector. The numerical checks do not replace the analytical proofs.

With Python 3.12 and the packages listed in the repository root, run from this directory:

```sh
python Verify-Resolution.py
python Independent-Resolution-Check.py
python Verify-L1-Threshold.py
python Verify-Subset-Fit.py
python Verify-Detector-Modulation.py
python Verify-Measurement-Limits.py
python draw_figures.py
```

The table checks write CSV files next to the scripts; the figure script writes vector and raster artwork to the repository's `figures/` directory. Small floating-point differences may occur on other platforms.
