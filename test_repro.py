"""Synthetic regression tests for provenance and replay."""
from contextlib import redirect_stdout
import gzip
import io
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import qc
import verify


class ReplayTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.source = self.root / "private run"
        self.out = self.root / "results"
        self.a = self.source / "barcode01" / "private-name.fastq"
        self.b = self.source / "barcode02" / "other.fq"
        for i, path in enumerate((self.a, self.b)):
            path.parent.mkdir(parents=True)
            path.write_bytes(f"@private-id-{i}\nACGT\n+\nIIII\n".encode())
        qc.analyse(self.source, self.out)
        self.record = self.out / verify.RECORD
        self.meta = verify.load(self.out)
        self.log = io.StringIO()
        quiet = redirect_stdout(self.log)
        quiet.__enter__()
        self.addCleanup(quiet.__exit__, None, None, None)

    def test_preview_does_not_parse_or_write(self):
        self.a.write_text("not FASTQ")
        result = subprocess.run([sys.executable, "qc.py", "--preview", "--input", str(self.source)],
                                cwd=verify.ROOT, capture_output=True, check=True, text=True)
        self.assertEqual(result.stdout.strip(), "BC01=1,BC02=1")
        self.assertEqual(list(self.a.parent.iterdir()), [self.a])

    def test_progress_is_optional_and_preserves_results(self):
        dest = self.root / "with progress"
        self.assertEqual(self.log.getvalue(), "")
        qc.analyse(self.source, dest, progress=True, expected_groups="BC01=1,BC02=1")
        self.assertIn("Read 2/2 files", self.log.getvalue())
        self.assertNotIn("private", self.log.getvalue())
        self.assertEqual(self.meta["output_sha256"], verify.load(dest)["output_sha256"])
        verify.check(dest, self.source, progress=True)
        self.assertEqual(self.log.getvalue().count("Read 2/2 files"), 2)

    def test_preview_rejects_different_groups_with_same_file_count(self):
        dest = self.root / "invalid"
        spec = qc.inventory(qc.inputs(self.source))
        self.a.parent.rename(self.source / "barcode03")
        with self.assertRaisesRegex(ValueError, "counts changed"):
            qc.analyse(self.source, dest, expected_groups=spec)
        self.assertFalse(dest.exists())

    def test_privacy(self):
        for value in ("private", str(self.root), "ACGT", "IIII", "other.fq"):
            self.assertNotIn(value, self.record.read_text())

    def test_relocated_and_recompressed(self):
        saved = self.record.read_bytes()
        self.a.with_name("changed.fq.gz").write_bytes(gzip.compress(self.a.read_bytes()))
        self.a.unlink()
        moved = self.out.rename(self.root / "moved result")
        verify.check(moved, self.source.rename(self.root / "moved input"))
        self.assertEqual(saved, (moved / verify.RECORD).read_bytes())

    def test_header_change_invisible_to_summary(self):
        self.a.write_bytes(self.a.read_bytes().replace(b"id-0", b"id-3"))
        qc.analyse(self.source, self.root / "second")
        self.assertEqual(self.meta["output_sha256"], verify.load(self.root / "second")["output_sha256"])
        with self.assertRaisesRegex(ValueError, "Input contents"):
            verify.check(self.out, self.source)

    def test_swap_between_groups(self):
        a, b = self.a.read_bytes(), self.b.read_bytes()
        self.a.write_bytes(b)
        self.b.write_bytes(a)
        with self.assertRaisesRegex(ValueError, "Input contents"):
            verify.check(self.out, self.source)

    def test_duplicate_and_missing_chunk(self):
        shutil.copy(self.a, self.a.with_name("duplicate.fq"))
        with self.assertRaisesRegex(ValueError, "Input contents"):
            verify.check(self.out, self.source)
        shutil.rmtree(self.a.parent)
        with self.assertRaisesRegex(ValueError, "Input contents"):
            verify.check(self.out, self.source)

    def test_altered_and_missing_table(self):
        table = self.out / "profiles.csv"
        table.write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "profiles.csv"):
            verify.check(self.out)
        table.unlink()
        with self.assertRaises(FileNotFoundError):
            verify.check(self.out)

    def test_untrusted_output_names(self):
        self.meta["output_sha256"]["../private"] = "0" * 64
        verify.save(self.out, self.meta)
        with self.assertRaisesRegex(ValueError, "output_sha256"):
            verify.check(self.out)

    def test_missing_metadata(self):
        del self.meta["hnap"]
        self.record.write_text(json.dumps(self.meta))
        with self.assertRaisesRegex(ValueError, "metadata"):
            verify.check(self.out)

    def test_source_changed(self):
        self.meta["source_sha256"]["qc.py"] = "0" * 64
        verify.save(self.out, self.meta)
        verify.check(self.out)
        self.assertIn("Integrity only", self.log.getvalue())
        with self.assertRaisesRegex(ValueError, "source differs"):
            verify.check(self.out, self.source)

    def test_changed_settings(self):
        self.meta["settings"]["phred_offset"] = 64
        verify.save(self.out, self.meta)
        with self.assertRaisesRegex(ValueError, "settings differ"):
            verify.check(self.out, self.source)

    def test_recalculation_catches_replaced_table_and_digest(self):
        (self.out / "summary.csv").write_text("incorrect")
        self.meta["output_sha256"] = verify.hashes(self.out, verify.TABLES)
        verify.save(self.out, self.meta)
        verify.check(self.out)
        with self.assertRaisesRegex(ValueError, "Recalculated"):
            verify.check(self.out, self.source)

    def test_pending_report(self):
        new = self.root / "pending"
        qc.analyse(self.a, new, expect_report=True)
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            verify.check(new)
        (new / "report.pdf").write_bytes(b"bad")
        with self.assertRaisesRegex(ValueError, "PDF header"):
            verify.finish_report(new, "4.1.0")

    @unittest.skipUnless(shutil.which("Rscript"), "Rscript required")
    def test_demo_and_report(self):
        dest = self.root / "demo run"
        subprocess.run(["Rscript", "--vanilla", "run.R", "--demo", str(dest)],
                       cwd=verify.ROOT, check=True)
        verify.check(dest, replay_demo=True)
        with self.assertRaisesRegex(ValueError, "Use --demo"):
            verify.check(dest, self.source)
        with self.assertRaisesRegex(ValueError, "No report pending"):
            verify.finish_report(dest, "4.1.0")
        (dest / "report.pdf").write_bytes(b"%PDF-changed")
        with self.assertRaisesRegex(ValueError, "report.pdf"):
            verify.check(dest)


if __name__ == "__main__":
    unittest.main()
