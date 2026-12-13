"""Local regression checks for the public fixture verifier itself."""

from pathlib import Path
from runpy import run_path
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
audit = run_path(str(ROOT / "verify-public.py"))


class VerifierTests(unittest.TestCase):
    def pair(self, expected, actual):
        files = tempfile.TemporaryDirectory()
        self.addCleanup(files.cleanup)
        directory = Path(files.name)
        e, a = directory/"reference.csv", directory/"generated.csv"
        e.write_bytes(expected)
        a.write_bytes(actual)
        return e, a

    def test_csv_byte_match_and_tolerated_numeric_drift(self):
        e, a = self.pair(b"x,y\r\n1,0.47\r\n", b"x,y\r\n1,0.47\r\n")
        self.assertEqual(audit["compare_table"](e,a), (1,True))
        a.write_bytes(b"x,y\n1,0.4700000001\n")
        self.assertEqual(audit["compare_table"](e,a), (1,False))

    def test_csv_rejects_shifted_rows_missing_columns_and_nonfinite_numbers(self):
        reference = b"count,score\n137259,0.4\n"
        mutations = [
            (b"count,other\n137259,0.4\n", "header"),
            (b"count,score\n", "data rows"),
            (b"count,score\n137259\n", "field count"),
            (b"count,score\n137259,0.78\n", "column 2"),
            (b"count,score\n137259.000001,0.4\n", "column 1"),
            (b"count,score\n137259,nan\n", "column 2"),
        ]
        for mutation, error in mutations:
            with self.subTest(mutation=mutation):
                with self.assertRaisesRegex(ValueError, error):
                    audit["compare_table"](*self.pair(reference, mutation))

    def test_real_subprocess_bad_exit_is_reported(self):
        import os
        with tempfile.TemporaryDirectory() as directory:
            (Path(directory)/"fail.py").write_text("raise SystemExit(7)\n")
            with self.assertRaisesRegex(RuntimeError, "exited 7"):
                audit["_run"]("fail.py", directory, os.environ.copy())


if __name__ == "__main__":
    unittest.main()
