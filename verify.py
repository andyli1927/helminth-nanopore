"""Provenance, integrity checks and reproducible QC replay for HNAP."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tempfile

VERSION = "1.0.0"
ROOT = Path(__file__).resolve().parent
RECORD = "run-manifest.json"
TABLES = ("summary.csv", "profiles.csv")
R_FILES = ("run.R", "R/report.R")
CORE = ("qc.py", "verify.py")
DIGEST = re.compile(r"[0-9a-f]{64}")


def fingerprint(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def hashes(folder, names):
    return {name: fingerprint(folder / name) for name in names}


def save(folder, meta):
    payload = json.dumps(meta, sort_keys=True, indent=2, allow_nan=False) + "\n"
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf8", dir=folder, delete=False) as tmp:
        tmp.write(payload)
    os.replace(tmp.name, folder / RECORD)


def record(folder, chunks, demo, parameters, *, expect_report=False):
    """Only opaque content digests and barcode groups identify inputs."""
    save(folder, dict(schema=1, hnap=VERSION, python=platform.python_version(),
                      status="awaiting_report" if expect_report else "complete",
                      platform=platform.system(), architecture=platform.machine(),
                      created_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"),
                      mode="demo" if demo else "fastq", settings=parameters,
                      input_sha256=chunks, output_sha256=hashes(folder, TABLES),
                      source_sha256=hashes(ROOT, CORE)))


def load(folder, *, allow_pending=False):
    meta = json.loads((folder / RECORD).read_text(encoding="utf-8"))
    if not isinstance(meta, dict) or meta.get("schema") != 1:
        raise ValueError("Unsupported manifest format")
    if meta.get("mode") not in ("demo", "fastq") or not isinstance(meta.get("settings"), dict):
        raise ValueError("Invalid analysis metadata")
    required = ("hnap", "platform", "architecture", "created_utc", "python")
    if "r" in meta:
        required += ("r",)
    if not all(isinstance(meta.get(key), str) and meta[key] for key in required):
        raise ValueError("Missing software or run metadata")
    if meta.get("status") != "complete":
        if not allow_pending or meta.get("status") != "awaiting_report" or "r" in meta:
            raise ValueError("Incomplete run. Recreate the report in a new output folder.")
    chunks = meta.get("input_sha256")
    if not isinstance(chunks, dict) or not chunks:
        raise ValueError("Missing input inventory")
    for label, group in chunks.items():
        if (not re.fullmatch(r"BC[0-9]{2,3}|Single|Unclassified", label)
                or not isinstance(group, list) or not group
                or not all(isinstance(h, str) and DIGEST.fullmatch(h) for h in group)):
            raise ValueError("Invalid input inventory")
    for key, names in (("output_sha256", TABLES + (("report.pdf",) if "r" in meta else ())),
                       ("source_sha256", CORE + (R_FILES if "r" in meta else ()))):
        saved = meta.get(key)
        if (not isinstance(saved, dict) or set(saved) != set(names)
                or not all(isinstance(h, str) and DIGEST.fullmatch(h) for h in saved.values())):
            raise ValueError("Invalid manifest field: " + key)
    return meta


def verify_files(folder, meta):
    for name, expected in meta["output_sha256"].items():
        if fingerprint(folder / name) != expected:
            raise ValueError(f"Output differs from recorded file: {name}")


def finish_report(folder, r_version):
    meta = load(folder, allow_pending=True)
    if meta["status"] != "awaiting_report":
        raise ValueError("No report pending")
    verify_files(folder, meta)
    with (folder / "report.pdf").open("rb") as f:
        if f.read(5) != b"%PDF-":
            raise ValueError("Invalid PDF header")
    meta["status"] = "complete"
    meta["r"] = r_version
    meta["output_sha256"].update(hashes(folder, ("report.pdf",)))
    meta["source_sha256"].update(hashes(ROOT, R_FILES))
    save(folder, meta)


def check(folder, original=None, replay_demo=False, progress=False):
    meta = load(folder)
    verify_files(folder, meta)
    print("PASS saved outputs:", ", ".join(sorted(meta["output_sha256"])))
    if original is None and not replay_demo:
        print("Integrity only. Inputs and software were not checked.")
        return
    if (meta["mode"] == "demo") != replay_demo:
        raise ValueError("Use --demo for demo runs and --input PATH for real runs")
    if meta["hnap"] != VERSION or hashes(ROOT, meta["source_sha256"]) != meta["source_sha256"]:
        raise ValueError("QC source differs. Replay with the original software archive.")
    print("PASS recorded source files")
    import qc
    with tempfile.TemporaryDirectory(prefix="hnap-replay-") as tmp:
        dest = Path(tmp) / "replay"
        if replay_demo:
            original = Path(tmp) / "fixture"
            original.mkdir()
            qc.demo(original)
        qc.analyse(original, dest, is_demo=replay_demo, progress=progress)
        new = load(dest)
        if new["settings"] != meta["settings"]:
            raise ValueError("QC settings differ")
        if new["input_sha256"] != meta["input_sha256"]:
            raise ValueError("Input contents, file counts or barcode assignments differ")
        print("PASS input inventory:", sum(map(len, meta["input_sha256"].values())), "files")
        for name in TABLES:
            if new["output_sha256"][name] != meta["output_sha256"][name]:
                raise ValueError("Recalculated table differs: " + name)
        print("PASS recalculated summary.csv and profiles.csv match byte for byte")


def doctor(test=False):
    if sys.version_info < (3, 9):
        raise ValueError("Python 3.9+ is required")
    print("Python", platform.python_version(), platform.system(), platform.machine(), flush=True)
    for name in CORE + R_FILES + ("dashboard.R", "dashboard-template.html", "study.R",
                                  "figures.R", "compare.R", "Start.R", "Workspace.R",
                                  "workspace.py", "Workspace.html"):
        if not (ROOT / name).is_file():
            raise ValueError("Missing project file: " + name)
    r = shutil.which("Rscript")
    if not r:
        raise ValueError("Rscript unavailable. Python-only QC is still available.")
    env = dict(os.environ, HNAP_PYTHON=sys.executable)
    code = """stopifnot(getRversion() >= '4.1')
    cat(R.version.string, '\\n')
    for(p in c('jsonlite','shiny')) cat(p, if(requireNamespace(p,quietly=TRUE))
      as.character(packageVersion(p)) else 'unavailable', '\\n')"""
    subprocess.run([r, "--vanilla", "-e", code], cwd=ROOT, check=True, env=env)
    print("Core requirements present. Dashboards need jsonlite. The optional launcher needs shiny.",
          flush=True)
    if test:
        commands = [[sys.executable, "-m", "unittest", "discover", "-s", "tests"],
                    [sys.executable, "-m", "unittest", "test_repro", "test_workspace"]]
        commands.extend([r, "--vanilla", name] for name in
                        ("test_compare.R", "test_dashboard.R", "test_study.R", "test_figures.R",
                         "test_guide.R"))
        for command in commands:
            if command[-1] == "test_guide.R":
                # Expected failures are part of the guide tests. Show the log only on failure.
                result = subprocess.run(command, cwd=ROOT, env=env, stdout=subprocess.PIPE,
                                        stderr=subprocess.STDOUT, text=True)
                if result.returncode:
                    print(result.stdout)
                    result.check_returncode()
                print("PASS guided workflow and error handling")
            else:
                subprocess.run(command, cwd=ROOT, check=True, env=env)
        print("PASS all local Python and R test suites")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="action", required=True)
    doctor_parser = subs.add_parser("doctor")
    doctor_parser.add_argument("--test", action="store_true")
    checker = subs.add_parser("check")
    checker.add_argument("folder", type=Path)
    checker.add_argument("--progress", action="store_true")
    mode = checker.add_mutually_exclusive_group()
    mode.add_argument("--input", type=Path)
    mode.add_argument("--demo", action="store_true")
    finalise = subs.add_parser("finish-report", help="Internal step called by run.R")
    finalise.add_argument("folder", type=Path)
    finalise.add_argument("r_version")
    args = parser.parse_args()
    try:
        if args.action == "doctor":
            doctor(args.test)
        elif args.action == "check":
            check(args.folder, args.input, args.demo, args.progress)
        else:
            finish_report(args.folder, args.r_version)
    except (OSError, EOFError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"FAIL {exc}\n")


if __name__ == "__main__":
    main()
