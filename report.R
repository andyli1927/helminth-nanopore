# Vector PDF using only base R and grid. Units below are points from the top left.
render_report <- function(rows, file, demo = FALSE, preview = FALSE) {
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
    word(924, 660, sprintf("v0.1.0    /    %d of %d", page, length(pages)), 11, sea, TRUE, "right")
  }
  invisible(file)
}
