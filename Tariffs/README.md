# Robust care-station tariffs

The workbook benchmark is the organizer's Problem B, 嵌入式社区养老服务站的建设与优化问题. Obtain the archive through the [official competition announcement](https://shumo.neepu.edu.cn/info/1121/2171.htm); the workbooks are not redistributed here. To run the full benchmark, place the five original spreadsheets under `inputs/` as `Attachment-1.xlsx` through `Attachment-5.xlsx`. The SHA-256 checks identify the exact files used for the computations; the organizer did not issue these checksums. Archive access is subject to the organizer's controls.

Run `python verify_inputs.py` to check all five files before running the benchmark. It exits nonzero and lists each missing or mismatched workbook. To check a download outside the checkout, use `python verify_inputs.py --input-dir /path/to/workbooks`. The option only changes where the verifier reads; the benchmark scripts still read from `inputs/`. Matching hashes establish file identity, not the correctness of the benchmark results.

To test the capped subsidy case without external data:

```sh
python synthetic_smoke.py
```

The case constructs its own inputs; it neither contains nor substitutes for the benchmark data. To reproduce the benchmark, install the repository dependencies, supply the original workbooks, and run from this directory:

```sh
python verify_inputs.py
mkdir -p results
python Solve.py
python Verify.py
python audit.py
python rounding.py
python phase.py
python menus.py
python certificate.py
python check_menu.py
python protect.py
python test_tolerance.py
python Equal-Spacing-Check.py
```

The scripts report numerical outputs under `results/`. The workbook is a competition instance, not a survey of operating stations or real service demand.
