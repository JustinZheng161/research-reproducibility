"""Check the published synthetic examples without modifying the checkout."""
import argparse
import csv
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parent
FOURIER_STEPS = (
    "Verify-Resolution.py", "Independent-Resolution-Check.py",
    "Verify-L1-Threshold.py", "Verify-Subset-Fit.py",
    "Verify-Detector-Modulation.py", "Verify-Measurement-Limits.py", "draw_figures.py",
)
FOURIER_TABLES = (
    "Compression-Constants.csv", "Detector-Modulation-Checks.csv",
    "Detector-Sensitivity-Illustration.csv", "Histogram-Checks.csv",
    "L1-Threshold-Checks.csv", "Omitted-Band-Illustration.csv", "Resolution-Table.csv",
    "Sampled-Midpoint-Curves.csv", "Sampled-Trace-Illustration.csv",
    "Sensitivity-Constants.csv", "Subset-Fit-Checks.csv",
)
FIGURE_TITLES = {
    "Detector-Sensitivity": ("Sensitivity at large frequency", "Three disjoint omitted bands"),
    "Resolution-Check": ("Spectral cancellation at DC", "Peak by cell count"),
    "Sharp-Constants": ("Scalar compression", "Detector sensitivity"),
}
# Iterative minimizers and quadrature can differ slightly between platforms.
REL_TOL = 1e-8
ABS_TOL = 3e-12


def _matches(reference, observed):
    if reference.lstrip("+-").isascii() and reference.lstrip("+-").isdigit():
        return reference == observed
    try:
        expected_num, actual_num = float(reference), float(observed)
    except ValueError:
        return reference == observed
    return math.isfinite(expected_num) and math.isfinite(actual_num) and math.isclose(
        expected_num, actual_num, rel_tol=REL_TOL, abs_tol=ABS_TOL
    )


def compare_table(expected, actual):
    """Report row count and byte identity; raise on a content discrepancy."""
    def read(path):
        with path.open(encoding="utf-8", newline="") as stream:
            return list(csv.reader(stream, strict=True))

    reference, observed = read(expected), read(actual)
    if not reference or not reference[0] or not observed or reference[0] != observed[0]:
        raise ValueError(f"{expected.name}: header mismatch")
    if len(reference) != len(observed) or len(reference) <= 1:
        raise ValueError(f"{expected.name}: missing or extra data rows")
    width = len(reference[0])
    for row, (want, got) in enumerate(zip(reference[1:], observed[1:]), 2):
        if len(want) != width or len(got) != width:
            raise ValueError(f"{expected.name}: row {row} has the wrong field count")
        for column, (expected_cell, actual_cell) in enumerate(zip(want, got), 1):
            if not _matches(expected_cell, actual_cell):
                raise ValueError(f"{expected.name}: row {row}, column {column} differs")
    return len(reference) - 1, expected.read_bytes() == actual.read_bytes()


def _run(script, cwd, environment):
    try:
        result = subprocess.run(
            [sys.executable, script], cwd=cwd, env=environment,
            capture_output=True, text=True, timeout=180,
        )
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(f"{script}: exceeded 180 seconds") from exc
    if result.returncode != 0:
        raise RuntimeError(f"{script}: exited {result.returncode}\n{result.stderr[-1500:]}")
    return result.stdout


def _verify_figures(figure_dir):
    for name, labels in FIGURE_TITLES.items():
        for suffix, signature in (
            (".pdf", b"%PDF-"), (".png", b"\x89PNG\r\n\x1a\n"),
        ):
            with (figure_dir / (name + suffix)).open("rb") as stream:
                if stream.read(len(signature)) != signature:
                    raise ValueError(f"{name}{suffix}: unexpected output format")
        svg = ElementTree.parse(figure_dir / (name + ".svg"))
        text = {"".join(node.itertext()) for node in svg.iter("{http://www.w3.org/2000/svg}text")}
        if not set(labels).issubset(text):
            raise ValueError(f"{name}.svg: missing expected panel text")


def verify_public(selection="all"):
    with tempfile.TemporaryDirectory(prefix="public-repro-") as directory:
        workspace = Path(directory)
        environment = os.environ.copy()
        environment.pop("PYTHONOPTIMIZE", None)  # The published scripts use assert.
        environment.update(MPLBACKEND="Agg", MPLCONFIGDIR=str(workspace / "mpl"),
                           XDG_CACHE_HOME=str(workspace / "cache"), OPENBLAS_NUM_THREADS="1")
        if selection in ("all", "fourier"):
            fourier = workspace / "Fourier"
            fourier.mkdir()
            for script in FOURIER_STEPS:
                shutil.copyfile(ROOT / "Fourier" / script, fourier / script)
                _run(script, fourier, environment)
            compared = [compare_table(ROOT / "Fourier" / name, fourier / name)
                        for name in FOURIER_TABLES]
            _verify_figures(workspace / "figures")
            print(f"Fourier: {len(FOURIER_STEPS)} scripts, {len(compared)} tables, "
                  f"{sum(count for count, _ in compared)} rows verified; "
                  f"{sum(exact for _, exact in compared)} tables byte-identical.")
            print("Figures: 9 files checked for formats and SVG panel labels.")
        if selection in ("all", "tariff-smoke"):
            tariffs = workspace / "Tariffs"
            tariffs.mkdir()
            script = "synthetic_smoke.py"
            shutil.copyfile(ROOT / "Tariffs" / script, tariffs / script)
            synopsis = _run(script, tariffs, environment).strip()
            if synopsis != "Synthetic extrema: 148, 150; margin fractions: [Fraction(2, 35), Fraction(1, 14)]":
                raise ValueError("Tariffs: unexpected synthetic extrema or margin fractions")
            print("Tariffs: synthetic extrema 148, 150; margin fractions 2/35, 1/14. "
                  "Workbook benchmark not run.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", choices=("all", "fourier", "tariff-smoke"), default="all")
    options = parser.parse_args()
    try:
        verify_public(options.check)
    except (OSError, ValueError, RuntimeError, csv.Error, ElementTree.ParseError) as exc:
        parser.exit(1, f"Public checks failed: {exc}\n")


if __name__ == "__main__":
    main()
