# Research reproducibility

- [Fourier intensity measurements](Fourier/): deterministic numerical checks, generated tables, and figure scripts. No external dataset is required.
- [Robust care-station tariffs](Tariffs/): independent experiment code and a synthetic smoke test. The full benchmark uses five competition workbooks obtained separately from the organizer.

## Check the public examples

Install the pinned packages in `requirements.txt`, then run `python verify-public.py`
from the checkout root or by passing the script's path. The verifier runs in a
temporary directory and compares every regenerated Fourier table with the committed
copy. It also checks the generated file formats and SVG panel labels and runs the
tariff synthetic smoke example. It does not use the competition workbooks or change
the checkout. The table comparison uses relative tolerance `1e-8` and absolute
tolerance `3e-12` for numeric cells; headers, integer fields and nonnumeric fields must match exactly.

Use `--check fourier` or `--check tariff-smoke` to run just one section. These checks
reproduce numerical illustrations, not analytical proofs or empirical results.

This repository contains research artifacts, not manuscripts or preprints. No private working files, participant records, or third-party source archives are included.

Original code and generated synthetic examples are provided under the MIT license. Third-party competition materials referenced by the tariff scripts are not licensed by this repository.
