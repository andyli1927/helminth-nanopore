"""Streaming, sequence-free QC summaries of demultiplexed FASTQ files."""
import argparse
from collections import Counter
import csv
import gzip
import math
from pathlib import Path
import random
import re
import tempfile

SUFFIXES = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
BARCODE = re.compile(r"(?:barcode|nb)0*([1-9][0-9]{0,2})", re.I)
BASES = re.compile(rb"[ACGTURYSWKMBDHVNacgturyswkmbdhvn]+")
QUALITY = re.compile(rb"[!-~]+")
LOW = re.compile(rb"[!-4]")  # Phred+33 scores below 20


def inputs(root):
    """One file or one run with exactly one directory per barcode."""
    if root.is_file() and root.name.lower().endswith(SUFFIXES):
        return {"Single": [root]}
    if not root.is_dir():
        raise ValueError("Select a FASTQ file or a directory of barcode folders.")
    groups = {}
    for folder in sorted(root.iterdir()):
        if not folder.is_dir():
            if folder.name.lower().endswith(SUFFIXES):
                raise ValueError("Loose FASTQ found. Select one file or group files by barcode.")
            continue
        match = BARCODE.fullmatch(folder.name)
        if not match and folder.name.lower() != "unclassified":
            if any(p.name.lower().endswith(SUFFIXES) for p in folder.rglob("*")):
                raise ValueError(f"Unexpected FASTQ folder: {folder.name}. Select one run.")
            continue
        label = f"BC{int(match[1]):02d}" if match else "Unclassified"
        if label in groups:
            raise ValueError(f"Two directories represent {label}. Check input layout.")
        files = sorted(p for p in folder.rglob("*")
                       if p.is_file() and p.name.lower().endswith(SUFFIXES))
        if not files:
            raise ValueError(f"No FASTQ files in {folder.name}.")
        groups[label] = files
    if not groups:
        raise ValueError("No barcode folders. Select the directory containing barcode01 etc.")
    return groups


def records(path):
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    with opener(path, "rb") as handle:
        for number, line in enumerate(handle, 1):
            header = line.rstrip(b"\r\n")
            seq, plus, qual = (handle.readline().rstrip(b"\r\n") for _ in range(3))
            if not (header.startswith(b"@") and len(header) > 1 and plus.startswith(b"+")
                    and BASES.fullmatch(seq) and len(seq) == len(qual)
                    and QUALITY.fullmatch(qual)):
                raise ValueError(f"{path.name}, record {number}: invalid four-line FASTQ")
            yield len(seq), len(qual) - len(LOW.findall(qual))


def quantile(counts, rank, weighted=False):
    for length in sorted(counts, reverse=weighted):
        rank -= counts[length] * (length if weighted else 1)
        if rank <= 0:
            return length
    raise ValueError("No observations")


def summarise(label, files, counts, high):
    reads, bases = sum(counts.values()), sum(k*v for k, v in counts.items())
    if not reads:
        raise ValueError(f"{label}: no reads")
    return dict(barcode=label, files=files, reads=reads, bases=bases,
                p10_bp=quantile(counts, math.ceil(reads / 10)),
                median_bp=(quantile(counts, (reads+1)//2) + quantile(counts, reads//2+1))/2,
                p90_bp=quantile(counts, math.ceil(reads * .9)),
                n50_bp=quantile(counts, (bases+1)//2, True),
                q20_bases=high, q20_base_pct=round(high * 100 / bases, 4))


def analyse(root, out):
    groups = inputs(root)
    total = Counter()
    total_high = 0
    rows = []
    for label, files in groups.items():
        counts = Counter()
        group_high = 0
        for path in files:
            for length, high in records(path):
                counts[length] += 1
                group_high += high
        rows.append(summarise(label, len(files), counts, group_high))
        total.update(counts)
        total_high += group_high
    rows.append(summarise("Total", sum(row["files"] for row in rows), total, total_high))
    out.mkdir(parents=True, exist_ok=False)
    with (out / "summary.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    return rows


def demo(root):
    """Deterministic artificial strings. No biological sequences or sample metadata."""
    rng = random.Random(702)
    for i, (n, bp, spread, low) in enumerate([
            (420, 1700, 240, .044), (180, 1150, 370, .093),
            (316, 2200, 145, .012), (84, 550, 295, .165)], 1):
        folder = root / f"barcode{i:02}"
        folder.mkdir()
        with gzip.open(folder / "fixture.fastq.gz", "wt") as handle:
            for j in range(n):
                length = max(80, round(rng.gauss(bp, spread)))
                seq = ("ACGT" * ((length+3)//4))[:length]
                poor = round(length * low)
                handle.write(f"@synthetic-{i}-{j}\n{seq}\n+\n{'+'*poor}{'I'*(length-poor)}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--input", type=Path)
    mode.add_argument("--demo", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        if args.demo:
            with tempfile.TemporaryDirectory() as tmp:
                demo(Path(tmp))
                analyse(Path(tmp), args.out)
        else:
            analyse(args.input, args.out)
    except (OSError, EOFError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
