# Helminth Nanopore Analysis Platform

**v1.0.0 · Local FASTQ quality control for RStudio and Python**

Inspect read yield, length distributions and base quality by barcode after basecalling and demultiplexing. Python reads each file once per pass and writes aggregate statistics. R makes a vector PDF and returns a data frame for further analysis. The program does not contact external services.


## Development update · 29 December 2026

**Public release: v1.0.0 (QC). Private development milestone: Alpha 4.4 (not yet released).**

HNAP is being extended into a reproducible, researcher-friendly post-Nanopore evidence workflow. The local Alpha 4.4 prototype integrates versioned reference records, BAM alignment statistics, target coverage and compatible FASTQ QC into a self-contained HTML report and machine-readable JSON. It includes fixed-scale coverage visualizations, provenance checks, and explicit warnings for missing reference checksums or insufficient coverage.

Initial verification used synthetic fixtures and a 5,000-read public *C. elegans* subset (SRR11808611), comparing alignment and coverage metrics against independent calculations. The integrated report has been exercised in native macOS RStudio and Chrome; incompatible records are rejected with actionable messages. A private beginner guide is prepared.

Next priorities are validation with genuine parasitic helminth data, external EPI2ME outputs, Windows/Linux workflows and independent researcher feedback. This is a development checkpoint, not a validated species identification, genotype or resistance analysis tool. The existing public release and its documented scope remain unchanged.

## New to Nanopore data?

[Read the illustrated guide (PDF, 3 pages)](HNAP-Quick-Guide.pdf) for a plain-language introduction and a step-by-step RStudio demo. No lab files or coding are needed for the demo.

The figures use 1,000 synthetic reads. Open either image to enlarge it.

| [Figure 1 · Reads by barcode](HNAP-Read-Counts.png) | [Figure 2 · Read lengths in BC04](HNAP-Read-Lengths.png) |
| --- | --- |
| [![Of 1,000 simulated reads, BC01 has 420, BC02 has 180, BC03 has 316 and BC04 has 84.](HNAP-Read-Counts.png)](HNAP-Read-Counts.png) | [![76 of 84 BC04 reads are shorter than 1,000 bases. BC04 contributes 8.4% of reads and 3.0% of bases.](HNAP-Read-Lengths.png)](HNAP-Read-Lengths.png) |

**AI disclosure** — OpenAI ChatGPT and Codex assisted with software development, documentation, and figure creation. The figures use values calculated by HNAP v1.0.0 from its built-in synthetic demo. The demo does not establish biological validity.

## Quick start

Open `Helminth-Nanopore.Rproj` in RStudio and click **Source** in `Start.R`. Choose **1** to select one FASTQ inside a barcode folder for a whole run, **3** to process only one file or **4** for the demo. Check the group counts, press Return for a new output folder and choose **1** for full replay. Select **Open the verified run in the workspace** to review results. Press **0** to finish.

The guided workflow builds `workspace.html` after verification. It sits beside the original CSVs, PDF and run record. You can open it directly from Finder. To make a fresh workspace from previous results, choose **6** and pick their `run-manifest.json`. The original folder stays unchanged. To resume notes or edits, open the HTML copy you saved in the browser.

## Open the offline workspace

Extract the ZIP and double-click **Workspace.html** in Finder. No RStudio, Shiny, local server or sign-in is needed for reviewing results. Use a current browser with Web Crypto enabled. Keep private files out of the public repository.

1. Rename **My project** or press **+** to add a project.
2. Choose **Import run**, give the run a name and select `summary.csv`, `profiles.csv` and `run-manifest.json` together from one completed HNAP run (v0.7 or later). Use Command-click on Mac. Only these three files are needed.
3. Select a barcode to focus the metrics and histogram. The balance chart and summary table retain all groups, including unclassified reads. Use **Notes** to record observations. **Report preview** always includes the whole run and its notes. Use **Print / Save PDF** to print this view.
4. Click **Save workspace** and keep the downloaded HTML. Reopen that copy to resume the selected project, run, view and barcode focus. Changes reside in memory until saved. The workspace stores all imported aggregate tables, their output checksums, labels, dates and notes. It omits raw reads, source paths and input file digests.

Use a trusted run record. The browser checks both CSVs against its SHA-256 values and checks totals, length bands and base quality counts. It rejects identical table pairs in one project and keeps demo and real runs separate. These checks do not establish that different runs are independent. The generated report is a new view of the tables. It does not verify or embed the original PDF. **Remove run** only affects the workspace copy. Empty projects can also be removed while at least one other project remains.

### Create a preloaded workspace

Use Python from the project directory. The following example makes synthetic results in a fresh directory, then creates a private HTML file.

```sh
python3 qc.py --demo --out results/workspace-demo
python3 workspace.py --project "Demo study" --run "First run" results/workspace-demo --out results/demo.html
```

Repeat `--run "Run label" folder` to add another run. In R, supply a named vector of existing result directories. The R helper uses Python and does not call the RStudio file picker.

```r
source("Workspace.R")
open_workspace(c("First run" = "results/workspace-demo"), project="Demo study")
```

To process new FASTQ inputs, use the guided workflow or Python commands below. Use the matching software archive when replaying older runs.

## Start in RStudio

Open `Helminth-Nanopore.Rproj`, open **Start.R** and click **Source**. Alternatively, run `source("Start.R")` from the project Console. The numbered menus use base R. No Shiny installation is needed. For a first run, type **4** for the demo, press Return for the suggested folder and type **1** for full replay.

| Selection | What to supply |
| --- | --- |
| 1 · Whole run | Pick one FASTQ inside a barcode folder. The guide finds its parent run and previews every group, including unclassified files. |
| 2 · Whole run by path | Paste the folder containing the barcode folders. Spaces are fine. |
| 3 · Single FASTQ | Pick one file. Only this file is counted. |
| 4 · Demo | Use the built-in artificial data. |
| 5 · Check saved results | Pick a trusted run-manifest.json from v0.7 or later. This checks only the saved outputs. |
| 6 · Open saved results | Choose a run record. Check all recorded outputs and create a new workspace under `results/`. |

Check the displayed folder, groups and file counts before starting. Preview lists files without reading FASTQ records. It cannot confirm sample identity. If group labels or file counts change before processing, the guide stops. A new timestamped folder under `results/` is suggested. You can type another unused destination. Enter **0** at a menu to cancel or finish.

**Full replay** reads the inputs twice and verifies both recalculated tables. **Integrity only** reads them once and compares saved outputs with the newly written record. The Console reports files completed and also shows progress every 100,000 reads within a large file. Progress by file count does not predict elapsed time.

After verification, open the workspace, open the PDF, view the summary table or create an additional dashboard if jsonlite is available. Both HTML views contain private aggregate data and are outside the manifest. Run `hnap_guide()` to start again. To capture the next run in R, use `result <- hnap_guide()` and inspect `result$folder`, `result$summary` and `result$workspace`.

Keep the matching software archive for full replay of earlier runs. Use the v0.7 software for a v0.7 replay. The whole-run picker, cancellation and saved-run picker were tested in RStudio 2026.12.1+304 with R 4.5.2 on Apple Silicon. The folder-path option also works in a standard interactive R console.

## Try the demo with R commands

The core QC workflow requires Python 3.9+ and R 4.1+ with standard libraries. Tested on Apple Silicon with Python 3.11.9 and R 4.5.2. Open `Helminth-Nanopore.Rproj` in RStudio. Paste these lines into its Console.

```r
source("run.R")
demo_results <- run_qc()
View(demo_results)
```

Look in the newly printed results directory for **report.pdf**, **summary.csv**, **profiles.csv** and **run-manifest.json**. The demo creates 1,000 artificial reads split across four temporary folders, then removes the temporary files. Expect 420, 180, 316 and 84 reads. No project samples are bundled.

## Verify a run

Version 0.7 adds a private record to each new run. In the Terminal tab of the project, run `python3 verify.py doctor` to check Python, R, project files and optional packages. Add `--test` to exercise all local suites, including the dashboard and figure tests that need jsonlite. The optional Shiny app and browser layout have separate checks.

Try a full replay in the RStudio Console. Choose a new output folder for the first call to `run_qc`.

```r
source("run.R")
run_qc(out="results/replay-demo")
verify_run("results/replay-demo")             # Check the saved files
verify_run("results/replay-demo", demo=TRUE)  # Repeat the calculations
```

For your own data, use the same file or barcode directory you passed to `run_qc`.

```r
verify_run("results/new-run", input="/path/to/run")
```

| Check | Coverage |
| --- | --- |
| Saved files | Compare both CSVs and the R report, when present, with recorded SHA-256 digests. This works without the original inputs. |
| Full replay | Also check the HNAP version, source files, QC settings and input inventory. Recalculate both CSVs in a temporary directory and require a byte-for-byte match. |
| Separate outputs | Dashboards, figure exports, comparison files and manually edited copies fall outside the QC record. |

The manifest records UTC time, platform, architecture, Python version and R version when used. Runtime versions are informational. Replay checks the saved PDF but does not render a second PDF because its creation time can change. Replaying requires another read of every input file. A failed check raises an R error or returns a nonzero terminal exit code.

File fingerprints cover decompressed FASTQ bytes, including headers and line endings. They are grouped by barcode and retain duplicate counts. Moving a run, renaming a chunk or recompressing identical bytes within the same group is fine. Splitting files or changing barcode assignments can cause a mismatch. Keep a trusted copy of the unsigned manifest with the matching software archive. It omits input paths, filenames and raw records, but fingerprints can still link copies of a private dataset. Earlier runs need a fresh analysis in a new folder to produce a record.

## Export a manuscript figure and descriptive statistics

From the RStudio project, choose an existing HNAP output folder containing summary.csv and profiles.csv from the same run. Use a new destination. For example, to make a synthetic figure with jsonlite installed, run the following commands.

```r
source("run.R")
source("figures.R")
run_qc(out="results/figure-demo")
tables <- export_figures("results/figure-demo", "results/figure-output")
View(tables$groups)
```

The exporter writes a 7 × 5.75 inch vector PDF and one PNG per page at 600 dpi (4,200 × 3,450 pixels). Each page shows up to six groups. Read and base shares use the complete selection across all pages. Set `dpi=300` for smaller images. Unclassified reads are excluded by default. Use `include_unclassified=TRUE` to retain them, or `nb_labels=TRUE` to display NB instead of BC labels. The input files stay unchanged.

| Output | Use |
| --- | --- |
| barcode-qc.pdf and barcode-qc-01.png | Read and base shares, base quality bands and within-group length distribution |
| groups.csv | Underlying group counts, shares, median, N50 and mean lengths |
| lengths.csv and quality.csv | Counts, bounds and denominators for each band. A blank upper limit is open-ended |
| totals.csv | Selected and excluded counts plus pooled descriptive measures |
| caption.txt and methods.txt | Draft caption, definitions, output resolution and software version |

Read fractions use reads as their denominator. Base quality percentages use individual bases. Mean length is the ratio of selected bases to selected reads. No hypothesis tests are applied to reads from a single run. These aggregate exports can contain confidential results.

## Compare multiple experiments

The v0.5 R workflow creates an offline dashboard from a CSV register of runs. Open the RStudio project, install jsonlite if necessary and try three artificial runs in a new folder.

```r
source("study.R")
demo_study()
```

Choose a baseline and switch between read count, base count, mean length, fraction below 1 kb, Q20+ and Q30+ base fractions. Select a chart row for the corresponding run dashboard. Export CSV follows the visible view. Comparisons use each run's own counts. The baseline differences for percentages are in percentage points. Unclassified reads start excluded. Only supplied files are represented. If a run contains only unclassified reads, its overview shows those records, while excluding them in Compare runs gives zero reads and unavailable rates.

### Add your own experiments

Create a private folder outside the repository. For each experiment copy the HNAP summary.csv and profiles.csv into a separate subfolder. In the parent folder create a UTF-8 file named runs.csv. For example, these rows refer to folders called first and second beside the register.

```csv
run_id,title,folder,kind,expected
Run-01,First run,first,real,
Run-02,Second run,second,real,
```

Add one row per independent run. To include a previous table, enter its CSV path in the optional expected column. All relative paths are resolved from the register. Use local aliases for run IDs and titles as both appear in the HTML. The folder paths are not included. Run IDs must start with a letter or digit and can contain up to 48 letters, digits, hyphens, periods or underscores.

```r
source("study.R")
build_study(file.choose())  # select runs.csv
```

This saves study.html next to the register. To update it later, use a fresh output file, e.g. `build_study(file.choose(), output="updated-study.html")`. A one-row register opens directly in the run overview. A second run enables Compare runs. The optional Shiny launcher remains single-run.

The register rejects mixed demo/real labels, repeated IDs, repeated folders and identical dashboard metrics and profiles, including reordered copies. It cannot identify all reprocessed exports from the same run. Verify independence and comparable filtering before interpretation. Barcodes are never assumed to identify the same samples across runs. A matching aggregate signature is a reason to review the source, not proof of duplication.

## Interactive dashboard

The dashboard takes aggregate QC tables only. It does not need sequences, read IDs, a database or an internet connection to display a report. R generation uses the jsonlite package. For a quick demo in RStudio, run these commands from the project root with a new output directory.

```r
source("run.R")
source("dashboard.R")
run_qc(out="results/dashboard-demo")
build_dashboard("results/dashboard-demo", demo=TRUE, title="Demo run")
```

For existing results, pass the folder containing summary.csv and profiles.csv from a single run. To include a comparison, add an expected table in the format below. Omit expected_csv to see the run overview only.

```r
build_dashboard("results/my-run", expected_csv="expected.csv",
                title="Local QC", output="results/my-run/review.html")
```

The generated HTML is self-contained. Open it in a browser with JavaScript enabled. A saved report embeds the aggregate data even when a group is hidden. Keep exported reports and CSVs private. Use a different filename to generate a new copy.

- Unclassified reads start hidden when assigned groups exist. The checkbox changes the denominator for run shares.
- Select a barcode to focus the tiles, length chart and table. The balance chart keeps all groups in scope for comparison. Select the same bar to reset.
- Switch between read and base shares. Quality percentages pool bases across the selection. The length histogram uses count per band with the last band open at 5 kb.
- The comparison view always uses the original reference groups. CSV export follows the current view and selection.

### Optional Shiny launcher

To load different aggregate tables without editing R code, install shiny and jsonlite in your local R library, open app.R in RStudio and choose Run App. Alternatively run `shiny::runApp(".", host="127.0.0.1")` from the project root. Choose summary.csv and profiles.csv from the same run, then optionally the expected figures table. Save dashboard creates a portable HTML copy. The Shiny launcher is experimental and has not been runtime-tested in the release environment. Use the standalone workflow above if Shiny is unavailable.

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

Start with the PDF overview for barcode yield, median length, N50 and Q20 base percentage. The following pages compare read lengths and quality distributions for up to eight groups at a time. All output is descriptive. Short reads are counted and retained.

**Demo example.** BC04 contributes 8.4% of all reads but only 3.0% of the bases. Its mean length is below the run average, and 76 of its 84 reads are shorter than 1,000 bp. This describes the distribution. It does not diagnose the cause.

### summary.csv

| Metric | Definition |
| --- | --- |
| reads, bases | Number of records and total sequence length in the supplied files |
| p10_bp, median_bp, p90_bp | Nearest-rank 10th and 90th percentiles and ordinary median of read lengths |
| n50_bp | Length of the read that reaches half the bases when sorted longest first |
| q20_bases, q20_base_pct | Count and percentage of individual bases with Phred scores at least 20 |
| min_bp, mean_bp, max_bp | Minimum, arithmetic mean and maximum length in bp |
| reads_lt_1kb, reads_lt_1kb_pct | Count and percentage of reads strictly shorter than 1,000 bp |
| q30_bases, q30_base_pct | Count and percentage of bases with Phred scores of 30 or higher |
| reads_share_pct, bases_share_pct | Group share of all supplied reads or bases, including unclassified records |

The Total row pools all observations. The original ten v0.1 columns are retained in order. New columns follow them. Base quality is distinct from the read-level threshold used during an upstream export. The input's filtering history must be checked separately. Read quality and length alone cannot establish organism, gene, site coverage or genotype.

### profiles.csv

Each barcode and the pooled Total have ten length bands and four base quality bands. Bounds are inclusive. The last length band has a blank upper bound and includes all reads at least 5,000 bp long. Zero-count bands are explicit. Each percentage uses the number of reads (length_bp) or bases (base_phred) within that group. The two metrics have different denominators. Exclude Total when aggregating groups.

To inspect a run in R, use the printed output directory in place of the example path.

```r
profiles <- read.csv("results/my-run/profiles.csv")
subset(profiles, metric == "length_bp" & barcode != "Total" & lower < 1000)
```

## Compare a previous table with your summary

The optional comparison module uses previously reported values for the same run. Keep the comparison inputs and outputs private. For the demo, save the following artificial values as `expected.csv` and use a fresh output directory.

```csv
barcode,reads,share_pct,mean_bp,median_bp
NB01,420,42.00,1693,1691.5
NB02,180,18.00,1152,1142
NB03,316,31.60,2214,NR
NB04,84,8.40,587,NR
```

```r
source("run.R")
source("compare.R")
run_qc(out="results/example")
checks <- compare_qc("results/example/summary.csv", "expected.csv", "results/comparison")
View(checks)
```

The comparison accepts NB01, BC01 and barcode01 for the same group. Include one row per selected group. Shares use the combined count of selected groups. See `scope.csv` for excluded groups. In `comparison.pdf` and `comparison.csv`, Match means exact counts or medians, or agreement after rounding the mean to whole bp and the percentage to two decimal places (half up). Review flags discrepancies. An empty cell or NR produces New and is excluded from the agreement count. Rounded input values must use these conventions. Only the four descriptive metrics above are compared.

## Terminal and verification

From the project directory, run one or more of these commands. Each output directory must be new.

```sh
Rscript --vanilla run.R --demo
python3 qc.py --demo --progress --out results/python-demo
python3 verify.py check results/python-demo --demo
python3 verify.py doctor --test
```

Preview a folder with `python3 qc.py --input /path/to/run --preview`. Use `Rscript --vanilla run.R /path/to/run results/new-run` for both CSVs, the report and the manifest, or `python3 qc.py --input /path/to/run --out results/csv-only` for the CSVs and manifest. Run `python3 verify.py check results/new-run --input /path/to/run` for a full replay. Without R, use `python3 -m unittest discover -s tests` and `python3 -m unittest test_repro` for the Python suites. R integration tests skip when Rscript is unavailable. Tests use generated examples.

## Browser layout checks

Run **Dashboard layout** manually under GitHub Actions. The Chrome test exercises workspace import, changed-table rejection, switching projects, notes, saving, view restoration and report preview. It uses synthetic values only and checks 320, 390, 768 and 1,440 px widths, screen overflow, control clipping, panel overlap, the comparison and run views, barcode selection and CSV download. The layout-screens artifact contains synthetic screenshots for seven days. Wide tables and charts can scroll inside their panels. This suite checks the offline dashboard and workspace. It does not cover the optional Shiny host, Safari or physical devices.

## Data handling

Keep private inputs outside the repository. Output tables and plots omit sequences, read names and paths, but aggregate results can still be confidential. Review staged changes before sharing. The ignore file is a convenience, not access control. All bundled tests use synthetic data.
