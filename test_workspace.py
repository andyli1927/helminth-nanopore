"""Exercise the offline workspace builder using generated inputs only."""
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest

import qc
import verify
import workspace


class WorkspaceTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="test workspace ")
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.folder = self.root / "private results"
        self.source = self.root / "private-name.fq"
        self.source.write_bytes(b"@private-id\nACGT\n+\nIIII\n")
        qc.analyse(self.source, self.folder)
        self.dest = self.root / "desk.html"

    def seed(self):
        text = self.dest.read_text(encoding="utf-8")
        return json.loads(re.search(r'<script id="seed" type="application/json">(.*?)</script>',
                                    text).group(1))

    def build(self):
        workspace.build_workspace(self.dest, "Study", [("One", self.folder)])

    def test_release_labels(self):
        for file in ("R/report.R", "dashboard-template.html", "figures.R", "compare.R"):
            self.assertIn(verify.VERSION, (verify.ROOT / file).read_text(encoding="utf-8"))
        label = "v" + verify.VERSION.rsplit(".", 1)[0]
        self.assertIn(">" + label + "<", workspace.TEMPLATE.read_text(encoding="utf-8"))

    def test_private_inputs_excluded(self):
        self.build()
        html = self.dest.read_text(encoding="utf-8")
        for value in ("private-id", "private-name", str(self.root),
                      verify.load(self.folder)["input_sha256"]["Single"][0]):
            self.assertNotIn(value, html)
        run = self.seed()[0]["runs"][0]
        self.assertEqual(run["name"], "One")
        for key in verify.TABLES:
            self.assertEqual(run["tables"][key].encode(), (self.folder / key).read_bytes())

    def test_inert_titles_and_no_overwrite(self):
        label = "</script><script>alert(1)</script>"
        workspace.build_workspace(self.dest, label, [])
        self.assertNotIn(label, self.dest.read_text())
        self.assertEqual(self.seed()[0]["name"], label)
        with self.assertRaises(FileExistsError):
            self.build()
        self.assertEqual(self.seed()[0]["name"], label)

    def test_changed_table(self):
        (self.folder / "profiles.csv").write_text("wrong")
        with self.assertRaisesRegex(ValueError, "differs"):
            self.build()
        self.assertFalse(self.dest.exists())

    def test_duplicate_runs(self):
        with self.assertRaisesRegex(ValueError, "Identical"):
            workspace.build_workspace(self.dest, "Study", [("One", self.folder), ("Two", self.folder)])

    def test_mixed_demo(self):
        demo = self.root / "demo"
        self.source.write_bytes(b"@synthetic\nTT\n+\nII\n")
        qc.analyse(self.source, demo, is_demo=True)
        with self.assertRaisesRegex(ValueError, "separate"):
            workspace.build_workspace(self.dest, "Study", [("One", self.folder), ("Two", demo)])

    def test_multiple_runs(self):
        second = self.root / "another"
        self.source.write_bytes(b"@synthetic\nTT\n+\nII\n")
        qc.analyse(self.source, second)
        workspace.build_workspace(self.dest, "Study", [("One", self.folder), ("Two", second)])
        self.assertEqual([r["name"] for r in self.seed()[0]["runs"]], ["One", "Two"])

    @unittest.skipUnless(shutil.which("Rscript"), "Rscript required")
    def test_r_workspace(self):
        subprocess.run(["Rscript", "--vanilla", "-e",
                        'source("Workspace.R"); a <- commandArgs(TRUE); '
                        'open_workspace(c(Example=a[1]), out=a[2], open=FALSE)',
                        str(self.folder), str(self.dest)], cwd=verify.ROOT, check=True)
        self.assertEqual(self.seed()[0]["runs"][0]["name"], "Example")


if __name__ == "__main__":
    unittest.main()
