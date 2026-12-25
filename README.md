# Helminth Nanopore Analysis Platform

**v0.1.0 · Local FASTQ quality control for RStudio and Python**

Inspect read yield, length distributions and base quality by barcode after basecalling and demultiplexing. Python reads each file once and writes aggregate statistics. R makes a vector PDF and returns a data frame for further analysis. The program does not contact external services.

## Try the demo

Requires Python 3.9+ and R 4.1+ with standard libraries. Tested on Apple Silicon with Python 3.11.9 and R 4.5.2. Open `Helminth-Nanopore.Rproj` in RStudio. Paste these lines into its Console.

```r
source("run.R")
demo_results <- run_qc()
View(demo_results)
```

Look in the newly printed results directory for **report.pdf** and **summary.csv**. The demo creates 1,000 artificial reads split across four temporary folders, then removes the temporary files. Expect 420, 180, 316 and 84 reads. No project samples are bundled.

## Use a local dataset

Select one file in RStudio with `one <- run_qc(file.choose())`. For a full run, supply the parent directory of barcode folders. Replace the example path below with your own.

```r
run_results <- run_qc("~/data/my-run/fastq_pass")
```

- Supported inputs are four-line Phred+33 FASTQ files with extensions .fastq, .fq, .fastq.gz and .fq.gz.
- The selected directory should contain barcode01, barcode02, etc. NB01 and similar names also work. File chunks in each folder are pooled. BC01 denotes either NB01 or barcode01. An unclassified folder is included in the total if present.
- Use a single export per run. Every record counts, including any duplicates. Do not mix pass and fail sets or copies of the same file. Empty barcode groups and malformed inputs stop the run.
- A single input file is labelled Single. The software does not assign barcodes, filter reads, open POD5/BAM files, align reads or call variants.
- If RStudio cannot locate Python, set `Sys.setenv(HNAP_PYTHON = "/full/path/to/python3")` first. Run from the project root.

## Read the results

| Metric | Definition |
| --- | --- |
| reads, bases | Number of records and total sequence length in the supplied files |
| p10_bp, median_bp, p90_bp | Nearest-rank 10th and 90th percentiles and ordinary median of read lengths |
| n50_bp | Length of the read that reaches half the bases when sorted longest first |
| q20_bases, q20_base_pct | Count and percentage of individual bases with Phred scores at least 20 |

The Total row pools all observations. Percentages use the total base count within the row. Base quality is distinct from the read-level threshold used during an upstream export. The input's filtering history must be checked separately. Read quality and length alone cannot establish organism, gene, site coverage or genotype.

## Terminal and verification

From the project directory, run one or more of these commands. Each output directory must be new.

```sh
Rscript --vanilla run.R --demo
python3 qc.py --demo --out results/python-demo
python3 -m unittest discover -s tests -v
```

Use `Rscript --vanilla run.R /path/to/run results/new-run` for both outputs or `python3 qc.py --input /path/to/run --out results/csv-only` for just the table. Tests use generated examples. The R integration test skips when Rscript is unavailable.

## Data handling

Keep private inputs outside the repository. Output tables and plots omit sequences, read names and paths, but aggregate results can still be confidential. Review staged changes before sharing. The ignore file is a convenience, not access control. This prototype has only been tested on synthetic data.
