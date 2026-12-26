"""Streaming, sequence-free QC summaries of demultiplexed FASTQ files."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import math
from pathlib import Path
import random
import re
import tempfile

import verify

SUFFIXES = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
BARCODE = re.compile(r"(?:barcode|nb)0*([1-9][0-9]{0,2})", re.I)
BASES = re.compile(rb"[ACGTURYSWKMBDHVNacgturyswkmbdhvn]+")
QUALITY = re.compile(rb"[!-~]+")
# Upper bounds are inclusive. The final length band is open ended.
LENGTH_LIMITS = (499, 999, 1499, 1999, 2499, 2999, 3499, 3999, 4999)
QUALITY_LIMITS = (9, 19, 29, 93)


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


def inventory(groups):
    """Only group labels and file counts go to the guided preview."""
    return ",".join(f"{label}={len(files)}" for label, files in groups.items())


def read_lengths(path, scores, digest=None, progress=False):
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    with opener(path, "rb") as handle:
        for number, line in enumerate(handle, 1):
            header = line.rstrip(b"\r\n")
            fields = (handle.readline(), handle.readline(), handle.readline())
            if digest is not None:
                digest.update(line)
                for field in fields:
                    digest.update(field)
            seq, plus, qual = (field.rstrip(b"\r\n") for field in fields)
            if not (header.startswith(b"@") and len(header) > 1 and plus.startswith(b"+")
                    and BASES.fullmatch(seq) and len(seq) == len(qual)
                    and QUALITY.fullmatch(qual)):
                raise ValueError(f"{path.name}, record {number}: invalid four-line FASTQ")
            scores.update(qual)
            if progress and number % 100000 == 0:
                print(f"  {number:,} reads in current file", flush=True)
            yield len(seq)


def records(path):
    """Compatibility iterator returning length and Q20 base count for each read."""
    scores = Counter()
    for length in read_lengths(path, scores):
        yield length, sum(n for char, n in scores.items() if char >= 53)
        scores.clear()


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


def profile(label, counts, scores):
    """Return a full grid of bins including zeroes, ordered by lower bound."""
    from bisect import bisect_left
    for metric, values, limits, start in [
            ("length_bp", counts, LENGTH_LIMITS, 1),
            ("base_phred", scores, QUALITY_LIMITS, 0)]:
        ends = list(limits)
        if metric == "length_bp":
            ends.append(None)
        bins = [0] * len(ends)
        for value, n in values.items():
            bins[bisect_left(limits, value)] += n
        denominator = sum(bins)
        for lo, hi, n in zip([start] + [v + 1 for v in limits], ends, bins):
            yield dict(barcode=label, metric=metric, lower=lo, upper=hi,
                       count=n, percent=round(100*n/denominator, 6))


def add_group(label, nfiles, counts, scores, rows, profiles):
    high = sum(n for q, n in scores.items() if q >= 20)
    row = summarise(label, nfiles, counts, high)
    row.update(min_bp=min(counts), max_bp=max(counts),
               mean_bp=round(row["bases"]/row["reads"], 2),
               reads_lt_1kb=sum(n for bp, n in counts.items() if bp < 1000),
               q30_bases=sum(n for q, n in scores.items() if q >= 30))
    row["reads_lt_1kb_pct"] = round(100*row["reads_lt_1kb"]/row["reads"], 4)
    row["q30_base_pct"] = round(100*row["q30_bases"]/row["bases"], 4)
    rows.append(row)
    profiles.extend(profile(label, counts, scores))


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def analyse(root, out, *, is_demo=False, expect_report=False, progress=False,
            expected_groups=None):
    if out.exists():
        raise FileExistsError(f"Choose a new output directory: {out}")
    groups = inputs(root)
    if expected_groups is not None and inventory(groups) != expected_groups:
        raise ValueError("Group or file counts changed. Review the input again.")
    total_files = sum(map(len, groups.values()))
    done = 0
    if progress:
        print(f"Reading 0/{total_files} files", flush=True)
    totals, qualities = Counter(), Counter()
    chunks = {}
    rows, profiles = [], []
    for label, files in groups.items():
        counts, encoded = Counter(), Counter()
        chunks[label] = []
        for path in files:
            digest = hashlib.sha256()
            counts.update(read_lengths(path, encoded, digest, progress))
            done += 1
            if progress and (done == total_files or done % max(1, total_files // 20) == 0):
                print(f"Read {done}/{total_files} files  ({label})", flush=True)
            chunks[label].append(digest.hexdigest())
        chunks[label].sort()
        scores = Counter({char - 33: n for char, n in encoded.items()})
        add_group(label, len(files), counts, scores, rows, profiles)
        totals.update(counts)
        qualities.update(scores)
    add_group("Total", sum(row["files"] for row in rows), totals, qualities, rows, profiles)
    for row in rows:
        for unit in ("reads", "bases"):
            row[unit + "_share_pct"] = round(100*row[unit]/rows[-1][unit], 6)
    out.mkdir(parents=True, exist_ok=False)
    write_csv(out / "summary.csv", rows)
    write_csv(out / "profiles.csv", profiles)
    verify.record(out, chunks, is_demo, dict(
        length_upper_bp=LENGTH_LIMITS, quality_upper_phred=QUALITY_LIMITS,
        phred_offset=33, filters_applied=False, short_under_bp=1000,
        demo_seed=702 if is_demo else None), expect_report=expect_report)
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
                weak = poor // 4
                mid = (length - poor) * (i + 1) // 10
                qual = "&"*weak + "+"*(poor-weak) + ":"*mid + "I"*(length-poor-mid)
                handle.write(f"@synthetic-{i}-{j}\n{seq}\n+\n{qual}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--input", type=Path)
    mode.add_argument("--demo", action="store_true")
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--out", type=Path)
    target.add_argument("--preview", action="store_true",
                        help="List group counts without opening FASTQ files")
    parser.add_argument("--progress", action="store_true")
    parser.add_argument("--expected-groups", help=argparse.SUPPRESS)
    parser.add_argument("--expect-report", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.preview and args.demo:
        parser.error("--preview requires --input")
    options = dict(expect_report=args.expect_report, progress=args.progress,
                   expected_groups=args.expected_groups)
    try:
        if args.preview:
            print(inventory(inputs(args.input)))
        elif args.demo:
            with tempfile.TemporaryDirectory() as tmp:
                demo(Path(tmp))
                analyse(Path(tmp), args.out, is_demo=True, **options)
        else:
            analyse(args.input, args.out, **options)
    except (OSError, EOFError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
