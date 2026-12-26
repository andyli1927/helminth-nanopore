# Vector PDF using only base R and grid. Units below are points from the top left.
render_report <- function(rows, file, demo = FALSE, preview = FALSE, profiles = NULL) {
  library(grid)
  total <- rows[rows$barcode == "Total", ]
  d <- rows[rows$barcode != "Total", ]
  stopifnot(nrow(total) == 1, nrow(d) > 0, sum(d$reads) == total$reads)
  pages <- split(seq_len(nrow(d)), ceiling(seq_len(nrow(d)) / 8))
  ink <- "#132F3D"
  muted <- "#476370"
  sea <- "#087C74"
  light <- "#E1EBEB"
  warm <- "#C95921"
  fmt <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
  pct <- function(x) sprintf("%.1f%%", x)
  if (preview) {
    png(file, width = 960, height = 700, res = 72)
  } else {
    pdf(file, width = 960/72, height = 700/72, family = "Helvetica",
        title = "Helminth Nanopore Analysis Platform | Read QC", useDingbats = FALSE)
  }
  on.exit(dev.off())
  word <- function(x, y, s, size = 12, col = ink, bold = FALSE, align = "left")
    grid.text(s, x/960, 1-y/700, just = c(align, "centre"),
              gp = gpar(col = col, fontsize = size, fontface = if (bold) 2 else 1))
  box <- function(x, y, w, h, fill)
    grid.rect(x/960, 1-y/700, w/960, h/700, just = c("left", "top"),
              gp = gpar(fill = fill, col = NA))
  top <- max(d$reads)
  scale <- max(d$p90_bp)
  n_pages <- length(pages) * if (is.null(profiles)) 1 else 2
  footer <- function(i) {
    word(924, 660, sprintf("v1.0.0    /    %d of %d", i, n_pages), 11, sea, TRUE, "right")
  }
  for (page in seq_along(pages)) {
    grid.newpage()
    box(0, 0, 960, 8, sea)
    word(36, 34, "HELMINTH NANOPORE ANALYSIS PLATFORM", 11, sea, TRUE)
    word(924, 34, if (demo) "SYNTHETIC DEMO" else "LOCAL FASTQ", 11,
         if (demo) warm else sea, TRUE, "right")
    word(36, 76, "Read quality by barcode", 28, ink, TRUE)
    word(924, 76, sprintf("%d groups  /  %d files", nrow(d), total$files), 13, muted, FALSE, "right")
    box(36, 110, 888, 88, ink)
    values <- c(fmt(total$reads), fmt(total$bases), fmt(total$n50_bp), pct(total$q20_base_pct))
    labels <- c("Reads", "Bases", "Read N50 (bp)", "Bases at Q20 or above")
    for (j in 1:4) {
      x <- 54 + (j-1)*222
      word(x, 134, labels[j], 12, "#B6DCD9")
      word(x, 168, values[j], if (nchar(values[j]) > 12) 17 else 22, "white", TRUE)
    }
    word(36, 233, "Barcode", 12, ink, TRUE)
    word(153, 233, "Reads", 12, ink, TRUE)
    word(400, 233, "Run share", 12, ink, TRUE, "right")
    word(440, 233, "Length P10 - P90 (bp)", 12, ink, TRUE)
    word(741, 233, "Median", 12, ink, TRUE, "right")
    word(832, 233, "N50", 12, ink, TRUE, "right")
    word(924, 233, "Q20 bases", 12, ink, TRUE, "right")
    box(36, 255, 888, 1, light)
    ids <- pages[[page]]
    gap <- min(64, 308/length(ids))
    for (j in seq_along(ids)) {
      a <- d[ids[j], ]
      y <- 256 + (j-.5)*gap
      word(36, y, a$barcode, 12, ink, TRUE)
      box(153, y-5, 100, 10, light)
      box(153, y-5, 100*a$reads/top, 10, sea)
      word(334, y, fmt(a$reads), 11, ink, TRUE, "right")
      word(400, y, pct(100*a$reads/total$reads), 11, muted, FALSE, "right")
      pos <- function(bp) 440 + bp/scale*208
      box(440, y-1, 208, 2, light)
      box(pos(a$p10_bp), y-3, max(1, pos(a$p90_bp)-pos(a$p10_bp)), 6, "#6AB7AE")
      box(pos(a$median_bp)-1.5, y-8, 3, 16, ink)
      word(741, y, fmt(a$median_bp), 11, ink, TRUE, "right")
      word(832, y, fmt(a$n50_bp), 11, ink, FALSE, "right")
      word(924, y, pct(a$q20_base_pct), 11, ink, FALSE, "right")
      box(36, y+gap/2, 888, 1, light)
    }
    y <- 256 + length(ids)*gap + 23
    word(36, y, paste0("Read bars scale to the largest group (", fmt(top),
         ").   Length scale runs from 0 to ", fmt(scale), " bp. The dark tick marks the median."), 11, muted)
    box(36, 607, 888, 1, light)
    word(36, 630, "Q20 is the fraction of individual bases with Phred scores of at least 20. No reads were filtered here.", 12)
    word(36, 660, "Read QC only. These metrics do not establish target identity, coverage or genotype.", 11, muted)
    footer(page)
  }
  if (is.null(profiles)) return(invisible(file))

  # All groups use the same length bands, colour scale and share denominators.
  extract <- function(id, metric, n, expected) {
    a <- profiles[profiles$barcode == id & profiles$metric == metric, ]
    stopifnot(nrow(a) == n, sum(a$count) == expected)
    a$count[order(a$lower)] / expected
  }
  colour <- colorRampPalette(c("#F0F5F5", "#AADDD0", "#349B90", "#075857"))(101)
  qcol <- c("#A84E32", "#F2B875", "#77BFB3", "#13576A")
  band <- c("<500", "500", "1,000", "1,500", "2,000", "2,500", "3,000", "3,500", "4,000", "5,000+")
  for (page in seq_along(pages)) {
    ids <- pages[[page]]
    grid.newpage()
    box(0, 0, 960, 8, sea)
    word(36, 34, "HELMINTH NANOPORE ANALYSIS PLATFORM", 11, sea, TRUE)
    word(924, 34, if (demo) "SYNTHETIC DEMO" else "LOCAL FASTQ", 11,
         if (demo) warm else sea, TRUE, "right")
    word(36, 75, "Read length and barcode balance", 27, ink, TRUE)
    word(36, 111, "Read length distribution", 15, ink, TRUE)
    word(924, 111, "Each cell shows the percentage of reads within that group.", 11, muted, FALSE, "right")
    word(36, 140, "Group", 11, muted, TRUE)
    for (k in 1:10) word(177 + 68*(k-1), 140, band[k], 11, muted, TRUE, "centre")
    word(924, 140, "Below 1 kb", 11, muted, TRUE, "right")
    step <- min(38, 171/length(ids))
    for (j in seq_along(ids)) {
      a <- d[ids[j], ]
      y <- 155 + (j-.5)*step
      frac <- extract(a$barcode, "length_bp", 10, a$reads)
      word(36, y, a$barcode, 11, ink, TRUE)
      for (k in 1:10) {
        x <- 177 + 68*(k-1)
        f <- frac[k]
        box(x-33, y-step/2, 66, step-2, colour[1+round(100*f)])
        label <- if (f == 0) "-" else if (f < .001) "<0.1" else sprintf("%.1f", 100*f)
        word(x, y, label, 11, if (f > .60) "white" else ink, f > .4, "centre")
      }
      word(924, y, pct(a$reads_lt_1kb_pct), 11, ink, TRUE, "right")
    }
    word(36, 155+step*length(ids)+16,
         "Columns show lower bounds in bp, except the first. Each band ends before the next starts. A dash means zero reads.", 11, muted)

    box(36, 363, 888, 1, light)
    word(36, 389, "Share of run", 15, ink, TRUE)
    word(529, 389, "Base quality", 15, ink, TRUE)
    word(36, 418, "Group", 11, muted, TRUE)
    box(144, 413, 13, 9, sea)
    word(164, 418, "Reads", 11, muted)
    box(230, 413, 13, 9, "#546A9A")
    word(250, 418, "Bases", 11, muted)
    word(393, 418, "Reads", 11, muted, TRUE, "right")
    word(469, 418, "Bases", 11, muted, TRUE, "right")
    for (k in 1:4) {
      x <- 529 + (k-1)*80
      box(x, 413, 11, 9, qcol[k])
      word(x+16, 418, c("<Q10", "Q10-19", "Q20-29", "Q30+")[k], 11, muted)
    }
    word(924, 418, "Q30+", 11, muted, TRUE, "right")
    step <- min(40, 168/length(ids))
    for (j in seq_along(ids)) {
      a <- d[ids[j], ]
      y <- 431 + (j-.5)*step
      word(36, y, a$barcode, 11, ink, TRUE)
      for (k in 1:2) {
        share <- c(a$reads_share_pct, a$bases_share_pct)[k]
        yy <- y + c(-6, 1)[k]
        box(144, yy, 183, 5, light)
        box(144, yy, 183*share/100, 5, c(sea, "#546A9A")[k])
        word(c(393,469)[k], y, pct(share), 11, ink, FALSE, "right")
      }
      fr <- extract(a$barcode, "base_phred", 4, a$bases)
      x <- 529
      for (k in 1:4) {
        box(x, y-6, 310*fr[k], 12, qcol[k])
        x <- x + 310*fr[k]
      }
      word(924, y, pct(a$q30_base_pct), 11, ink, TRUE, "right")
    }
    box(36, 610, 888, 1, light)
    word(36, 631, "Run shares include all supplied groups. Quality bars show the fraction of bases in each Phred score band.", 11, muted)
    word(36, 660, "A smaller share of bases than reads indicates a shorter mean read length than the run average.", 11, muted)
    footer(length(pages) + page)
  }
  invisible(file)
}
