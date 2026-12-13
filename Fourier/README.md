# Fourier intensity measurements

All numerical inputs are constructed by the scripts. The CSVs are generated checks and illustrations, not measurements from a detector. The numerical checks do not replace the analytical proofs.

To verify the committed tables without overwriting them, run `python ../verify-public.py --check fourier`.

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

These direct commands overwrite CSV files in the working directory or next to the scripts; the figure script writes vector and raster artwork to the repository's `figures/` directory. Small floating-point differences may occur on other platforms.
