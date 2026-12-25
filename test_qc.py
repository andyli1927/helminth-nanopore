import csv
import gzip
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import qc

ROOT = Path(__file__).resolve().parents[1]


class FastqTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="qc test ")
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.inp = self.root / "demultiplexed run"
        self.inp.mkdir()
        self.out = self.root / "new output"

    def put(self, name, data="@r\nACGT\n+\n!45I\n"):
        p = self.inp / name
        p.parent.mkdir(parents=True, exist_ok=True)
        opener = gzip.open if name.endswith(".gz") else open
        with opener(p, "wt") as f:
            f.write(data)
        return p

    def test_boundary(self):
        path = self.put("x.fq")
        self.assertEqual(list(qc.records(path)), [(4, 2)])

    def test_pooled(self):
        self.put("NB01/1.fastq.gz")
        self.put("NB01/2.fq", "@r2\nAAA\n+\nIII\n")
        self.put("barcode02/1.fq.gz", "@r3\nACGTACGT\n+\n!!!!!!!!\n")
        a, b, t = qc.analyse(self.inp, self.out)
        self.assertEqual((a["files"], a["median_bp"], b["barcode"]), (2, 3.5, "BC02"))
        self.assertEqual((t["bases"], t["reads"], t["q20_bases"]), (15, 3, 5))
        self.assertEqual((t["n50_bp"], t["median_bp"], t["q20_base_pct"]), (8, 4, 33.3333))
        self.assertEqual((t["p10_bp"], t["p90_bp"]), (3, 8))
        self.assertNotIn("ACGT", (self.out/"summary.csv").read_text())

    def test_bad_record(self):
        for bad in ["@r\nAA\n+\nI", "@r\nAA\n+\n", "r\nAA\n+\nII", "@r\nAA\n+\n I"]:
            with self.assertRaisesRegex(ValueError, "record 1"):
                qc.analyse(self.put("broken.fq", bad), self.out)
            self.assertFalse(self.out.exists())

    def test_empty(self):
        with self.assertRaisesRegex(ValueError, "no reads"):
            qc.analyse(self.put("empty.fq.gz", ""), self.out)

    def test_no_duplicate_groups(self):
        self.put("barcode01/a.fq")
        self.put("NB1/b.fq")
        with self.assertRaisesRegex(ValueError, "Two directories"):
            qc.analyse(self.inp, self.out)

    def test_protect_existing(self):
        path = self.put("a.fq")
        self.out.mkdir()
        with self.assertRaises(FileExistsError):
            qc.analyse(path, self.out)

    def test_single_file(self):
        path = self.put("read.fastq.gz")
        a, t = qc.analyse(path, self.out)
        self.assertEqual((a["barcode"], t["q20_base_pct"]), ("Single", 50))

    def test_no_silent_omissions(self):
        self.put("barcode01/a.fq")
        self.put("unexpected/run/b.fq.gz")
        with self.assertRaisesRegex(ValueError, "Unexpected"):
            qc.analyse(self.inp, self.out)

    def test_demo(self):
        qc.demo(self.inp)
        rows = qc.analyse(self.inp, self.out)
        self.assertEqual((len(rows), rows[-1]["reads"]), (5, 1000))

    @unittest.skipUnless(shutil.which("Rscript"), "Rscript required")
    def test_r_report(self):
        for i in range(1, 10):
            self.put(f"barcode{i:02d}/a.fq")
        self.put("unclassified/b.fq.gz")
        subprocess.run(["Rscript", "--vanilla", "run.R", str(self.inp), str(self.out)],
                       cwd=ROOT, check=True)
        pdf = (self.out / "report.pdf").read_bytes()
        self.assertTrue(pdf.startswith(b"%PDF"))
        self.assertEqual(pdf.count(b"/Type /Page "), 2)
        with (self.out / "summary.csv").open() as file:
            rows = list(csv.DictReader(file))
        self.assertEqual(rows[-1]["reads"], "10")
        self.assertEqual(rows[-2]["barcode"], "Unclassified")


if __name__ == "__main__":
    unittest.main()
