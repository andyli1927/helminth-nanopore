"""Build an offline HNAP workspace from previously saved QC results."""
import argparse
import hashlib
import json
from pathlib import Path

import verify

ROOT = Path(__file__).resolve().parent
TEMPLATE = ROOT / "Workspace.html"
MARKER = '<script id="seed" type="application/json">[]</script>'


def clean_label(value):
    value = value.strip()
    if not value or len(value) > 80 or not value.isprintable():
        raise ValueError("Use a name with 1 to 80 printable characters")
    return value


def read_run(folder, label):
    """Read exact CSV bytes once. Leave paths and input fingerprints behind."""
    meta = verify.load(folder)
    tables = {}
    digests = {}
    for name in verify.TABLES:
        data = (folder / name).read_bytes()
        if len(data) > 8 * 1024 * 1024:
            raise ValueError("Table exceeds the workspace limit of 8 MiB")
        if hashlib.sha256(data).hexdigest() != meta["output_sha256"][name]:
            raise ValueError("Saved table differs from the run record: " + name)
        tables[name] = data.decode("utf-8")
        digests[name] = meta["output_sha256"][name]
    return dict(name=clean_label(label), notes="", mode=meta["mode"], version=meta["hnap"],
                date=meta["created_utc"], tables=tables, digests=digests)


def build_workspace(out, title, sources):
    runs = []
    for name, folder in sources:
        run = read_run(Path(folder), name)
        for previous in runs:
            if previous["name"].casefold() == run["name"].casefold():
                raise ValueError("Choose distinct run names")
            if previous["digests"] == run["digests"]:
                raise ValueError("Identical tables already present in this project")
            if previous["mode"] != run["mode"]:
                raise ValueError("Keep synthetic and real runs in separate projects")
        runs.append(run)
    projects = [dict(name=clean_label(title), runs=runs)]
    template = TEMPLATE.read_text(encoding="utf-8")
    if template.count(MARKER) != 1:
        raise ValueError("Expected the original Workspace.html template")
    payload = json.dumps(projects, ensure_ascii=True).replace("<", r"\u003c")
    html = template.replace(MARKER, MARKER.replace("[]", payload))
    out = Path(out)
    if out.suffix.lower() != ".html":
        raise ValueError("Choose an .html destination")
    with out.open("x", encoding="utf-8", newline="") as f:
        f.write(html)
    return out.resolve()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", default="My project")
    parser.add_argument("--run", nargs=2, action="append", default=[], metavar=("NAME", "FOLDER"))
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        print(build_workspace(args.out, args.project, args.run))
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
