"""Exercise the offline workbook preflight without any organizer files."""
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / "Tariffs" / "verify_inputs.py"
NAMES = [f"Attachment-{i}.xlsx" for i in range(1, 6)]


class WorkbookVerifierTests(unittest.TestCase):
    def setUp(self):
        sandbox = tempfile.TemporaryDirectory()
        self.addCleanup(sandbox.cleanup)
        self.root = Path(sandbox.name)
        self.checkout = self.root / "checkout"
        self.checkout.mkdir()
        self.download = self.root / "download"
        self.download.mkdir()
        self.manifest = self.checkout / "input-sha256.tsv"
        self.verifier = self.checkout / SCRIPT.name
        shutil.copyfile(SCRIPT, self.verifier)
        self.payloads = [f"synthetic fixture {i}\n".encode() for i in range(1, 6)]
        self.manifest.write_text("".join(f"{name}\t{hashlib.sha256(data).hexdigest()}\n"
                                        for name, data in zip(NAMES, self.payloads)),
                                 encoding="utf-8")
        for name, data in zip(NAMES, self.payloads):
            (self.download / name).write_bytes(data)

    def invoke(self, *args):
        return subprocess.run([sys.executable, str(self.verifier), *args], cwd=self.root,
                              capture_output=True, text=True, timeout=15)

    def test_custom_location_detects_complete_byte_match(self):
        result = self.invoke("--input-dir", str(self.download))
        self.assertEqual(result.returncode, 0)
        self.assertEqual(result.stdout.splitlines(),
                         [f"{name}: OK" for name in NAMES] + ["5/5 workbook hashes matched."])
        self.assertEqual(result.stderr, "")
        self.assertEqual([(self.download / name).read_bytes() for name in NAMES], self.payloads)

    def test_default_location_is_relative_to_script(self):
        self.download.rename(self.checkout / "inputs")
        result = self.invoke()
        self.assertEqual(result.returncode, 0)
        self.assertIn("5/5 workbook hashes matched.", result.stdout)

    def test_one_run_reports_all_missing_and_mismatched_files(self):
        (self.download / NAMES[0]).unlink()
        (self.download / NAMES[1]).write_bytes(b"modified")
        (self.download / NAMES[3]).unlink()
        (self.download / NAMES[3]).mkdir()
        result = self.invoke("--input-dir", str(self.download))
        self.assertEqual(result.returncode, 1)
        self.assertEqual(result.stdout.splitlines(), [
            f"{NAMES[0]}: missing or not a regular file", f"{NAMES[1]}: SHA-256 mismatch",
            f"{NAMES[2]}: OK", f"{NAMES[3]}: missing or not a regular file",
            f"{NAMES[4]}: OK", "2/5 workbook hashes matched."])
        self.assertIn("organizer before running the benchmark", result.stderr)

    def test_invalid_manifest_is_not_misreported_as_workbook_failure(self):
        lines = self.manifest.read_text(encoding="utf-8").splitlines()
        for bad in ("", "\n".join(lines[1:]), "\n".join(lines + [lines[0]]),
                    "\n".join(lines[:4] + [NAMES[-1] + "\tnot-a-hash"])):
            with self.subTest(bad=bad):
                self.manifest.write_text(bad, encoding="utf-8")
                result = self.invoke("--input-dir", str(self.download))
                self.assertEqual(result.returncode, 2)
                self.assertEqual(result.stdout, "")
                self.assertIn("Cannot use checksum manifest", result.stderr)


if __name__ == "__main__":
    unittest.main()
