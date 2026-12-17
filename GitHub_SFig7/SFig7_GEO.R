#!/usr/bin/env Rscript
# Supplementary Figure 7a and 7f | External human miRNA expression
# Run: Rscript --vanilla SFig7_GEO.R [input_directory] [output_directory] [--offline]
# Install once: install.packages("BiocManager")
#               BiocManager::install(c("limma", "sva"))
# Default: cache missing NCBI GEO files in ./geo_input and export to ./results.
# No SIIT data enter these comparisons. Panels b-e are mouse experiments.
# Each analysis uses independent public data. No prediction model is validated here.

options(stringsAsFactors = FALSE, timeout = max(300, getOption("timeout")))
set.seed(21321L)
target <- "hsa-miR-502-3p"
args <- commandArgs(trailingOnly = TRUE)
offline <- "--offline" %in% args
args <- args[args != "--offline"]
if (length(args) > 2L || any(startsWith(args, "--"))) {
  stop("Usage: Rscript SFig7_GEO.R [input_directory] [output_directory] [--offline]")
}
input <- if (length(args)) args[1] else "geo_input"
out <- if (length(args) > 1L) args[2] else "results"
for (pkg in c("limma", "sva")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing Bioconductor package: ", pkg)
}
for (d in c(input, out)) {
  if (!dir.exists(d) && !dir.create(d, recursive = TRUE)) stop("Cannot create ", d)
}
if (normalizePath(input) == normalizePath(out)) stop("Use separate input and output directories.")
save_table <- function(x, name) {
  write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)
}

# Download only missing public input files. Never overwrite an existing input.
paths <- c(
  blood = "GSE21nnn/GSE21321/matrix/GSE21321-GPL10322_series_matrix.txt.gz",
  probes = "GSE21nnn/GSE21321/suppl/GSE21321_miRNA_raw_data.txt.gz",
  islet1 = "GSE52nnn/GSE52314/suppl/GSE52314_t2d-v-ctl-summary.txt.gz",
  islet2 = "GSE196nnn/GSE196797/suppl/GSE196797_DESeq_HP_smRNA_normalized_counts.csv.gz"
)
urls <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/", unname(paths))
get_input <- function(url) {
  dest <- file.path(input, basename(url))
  if (!file.exists(dest)) {
    if (offline) stop("Missing input in offline mode: ", dest)
    tmp <- tempfile(tmpdir = input)
    on.exit(unlink(tmp))
    rc <- download.file(url, tmp, mode = "wb", quiet = TRUE)
    if (rc != 0 || !identical(readBin(tmp, "raw", 2L), as.raw(c(31,139)))) {
      stop("Could not retrieve gzip file: ", url)
    }
    if (!file.rename(tmp, dest)) stop("Cannot save ", dest)
  }
  dest
}
files <- setNames(vapply(urls, get_input, character(1), USE.NAMES = FALSE), names(paths))
save_table(data.frame(file = basename(files), url = urls, md5 = unname(tools::md5sum(files))),
           "input_manifest")

# S7a. The series matrix supplies expression. The raw table supplies probe names
# in the same row order. Keep IFG samples during joint normalization of all 26.
read_blood <- function() {
  con <- gzfile(files["blood"], "rt")
  on.exit(close(con))
  txt <- readLines(con, warn = FALSE)
  begin <- which(startsWith(txt, "!series_matrix_table_begin"))
  end <- which(startsWith(txt, "!series_matrix_table_end"))
  stopifnot(length(begin) == 1L, length(end) == 1L, end > begin)
  field <- function(key) {
    line <- txt[startsWith(txt, paste0(key, "\t"))]
    stopifnot(length(line) == 1L)
    gsub('"', "", strsplit(line, "\t", fixed = TRUE)[[1]][-1], fixed = TRUE)
  }
  tab <- read.delim(text = txt[(begin + 1L):(end - 1L)], check.names = FALSE)
  raw <- read.delim(files["probes"], check.names = FALSE)
  x <- as.matrix(tab[, -1])
  stopifnot(nrow(x) == nrow(raw), identical(as.integer(tab[[1]]), seq_len(nrow(x))),
            identical(colnames(x), grep("^GSM", names(raw), value = TRUE)),
            identical(colnames(x), field("!Sample_geo_accession")),
            !anyDuplicated(colnames(x)), !any(is.infinite(x)), min(x, na.rm = TRUE) > -1)
  titles <- field("!Sample_title")
  group <- ifelse(grepl("^control", titles, ignore.case = TRUE), "Healthy",
           ifelse(grepl("^impaired fasting glucose", titles, ignore.case = TRUE), "IFG",
           ifelse(grepl("^type 2 diabetes", titles, ignore.case = TRUE), "T2D", NA)))
  group <- factor(group, levels = c("Healthy","IFG","T2D"))
  spot <- trimws(raw$Name)
  keep <- !is.na(spot) & nzchar(spot)
  ix <- which(spot == target)
  stopifnot(!anyNA(group), length(group) == ncol(x), all(table(group) == c(10,7,9)),
            length(ix) == 4L, all(raw$PROBE_ID[ix] == 46654))
  # Keep missing intensities as NA. limma normalizes the observed values.
  normalized <- limma::normalizeBetweenArrays(log2(x + 1), method = "quantile")
  values <- limma::avereps(normalized[keep, , drop = FALSE], ID = spot[keep])
  stopifnot(all(is.finite(values[target, ])))
  meta <- data.frame(sample = colnames(values), group = group,
                     normalized_log2 = as.numeric(values[target, ]))
  # Two separate moderated tests. BH across all aggregated features per contrast.
  contrast <- function(include_ifg) {
    use <- include_ifg | group != "IFG"
    case <- as.integer(group[use] == "T2D")
    fit <- limma::eBayes(limma::lmFit(values[, use, drop = FALSE], model.matrix(~ case)))
    tt <- limma::topTable(fit, coef = 2, number = Inf, adjust.method = "BH", sort.by = "none")
    z <- tt[target, ]
    v <- meta$normalized_log2[use]
    a <- v[case == 1]; b <- v[case == 0]
    stopifnot(is.finite(z$P.Value), abs(z$logFC - (mean(a) - mean(b))) < 1e-8)
    data.frame(comparison = if (include_ifg) "T2D vs healthy + IFG" else "T2D vs healthy",
               n_T2D = length(a), n_reference = length(b), mean_T2D = mean(a),
               mean_reference = mean(b), log2FC = z$logFC, P_limma = z$P.Value,
               FDR_BH = z$adj.P.Val, n_features = nrow(tt),
               P_Welch = t.test(a,b)$p.value,
               P_Wilcoxon = wilcox.test(a,b,exact = FALSE)$p.value)
  }
  results <- rbind(contrast(FALSE), contrast(TRUE))
  save_table(meta, "S7a_expression")
  save_table(results, "S7a_comparisons")
  list(samples = meta, results = results)
}

# S7f. Reconstruct the 463 shared features from the two GEO processed files.
# Preserve the first identifier for multi-identifier GSE52314 families.
# Sum same-name GSE196797 entries within samples after removing suffixes.
# The historical analysis used these scales without further log transformation.
read_islets <- function() {
  a <- read.delim(files["islet1"], check.names = FALSE)
  b <- read.csv(files["islet2"], check.names = FALSE)
  cols1 <- paste(c("T2D 1","CTL 1","CTL 2","CTL 3","T2D 2","T2D 3","T2D 4"), "[RPM]")
  # GSE196797, platform GPL16791. Match by source names, not column positions.
  cols2 <- c("X17300_S40_R1_001","X17307_S38_R1_001","X17328_S37_R1_001",
             "X18320_S39_R1_001","X2285_S41_R1_001","KC285_S36_R1_001")
  stopifnot(all(cols1 %in% names(a)), setequal(cols2, names(b)[-1]),
            !anyDuplicated(names(a)), !anyDuplicated(names(b)))
  left <- data.frame(miR = sub(",.*", "", a[["mir Family"]]), a[, cols1], check.names = FALSE)
  id <- sub("mir", "miR", sub("_.*", "", b[[1]]))
  right <- aggregate(b[, cols2], list(miR = id), sum)
  stopifnot(!anyDuplicated(left$miR), !anyDuplicated(right$miR))
  joined <- merge(left, right, by = "miR")
  mat <- as.matrix(joined[, -1])
  rownames(mat) <- joined$miR
  meta <- data.frame(sample = c("T2D1","CTL1","CTL2","CTL3","T2D2","T2D3","T2D4",
                                "T2D5","CTL4","CTL5","T2D6","CTL6","CTL7"),
                     dataset = rep(c("GSE52314","GSE196797"), c(7,6)),
                     source_column = c(cols1, cols2))
  meta$group <- ifelse(startsWith(meta$sample, "T2D"), "T2D", "CTL")
  stopifnot(identical(colnames(mat), meta$source_column), all(is.finite(mat)),
            nrow(mat) == 463L, target %in% rownames(mat), sum(meta$group == "CTL") == 7L)
  colnames(mat) <- meta$sample
  # The original ComBat design included dataset alone. These values are
  # continuous adjusted abundances, not raw counts for a count-based model.
  adj <- sva::ComBat(dat = mat, batch = meta$dataset, mod = NULL,
                     par.prior = TRUE, prior.plots = FALSE)
  order_ids <- c(paste0("T2D", 1:6), paste0("CTL", 1:7))
  meta <- meta[match(order_ids, meta$sample), ]
  adj <- adj[, order_ids]
  stopifnot(identical(colnames(adj), meta$sample), all(is.finite(adj)))
  meta$adjusted_abundance <- as.numeric(adj[target, ])
  save_table(data.frame(miRNA = rownames(adj), adj, check.names = FALSE), "S7f_ComBat")
  save_table(meta, "S7f_expression")
  # All samples are retained for both PCAs. Only axis direction is aligned for display.
  pca <- function(centered) {
    fit <- prcomp(t(adj), center = centered, scale. = TRUE)
    xy <- fit$x[, 1:2]
    if (!centered) {
      if (xy["T2D1",1] > 0) xy[,1] <- -xy[,1]
      if (xy["CTL6",2] < 0) xy[,2] <- -xy[,2]
    }
    method <- if (centered) "centered_SD" else "uncentered_RMS"
    pct <- 100 * fit$sdev^2 / sum(fit$sdev^2)
    save_table(data.frame(sample = rownames(xy), xy), paste0("S7f_scores_", method))
    save_table(data.frame(PC = seq_along(pct), percent = pct), paste0("S7f_axes_", method))
    list(xy = xy, pct = pct)
  }
  # The supplied figure's expression panel omits CTL1. Reproduce it only
  # as a sensitivity check. No PCA-based exclusion is made in the full analysis.
  compare <- function(drop_ctl1) {
    keep <- !drop_ctl1 | meta$sample != "CTL1"
    a <- meta$adjusted_abundance[keep & meta$group == "T2D"]
    b <- meta$adjusted_abundance[keep & meta$group == "CTL"]
    data.frame(analysis = if (drop_ctl1) "Without_CTL1" else "All_13",
               n_T2D = length(a), n_CTL = length(b), mean_T2D = mean(a), mean_CTL = mean(b),
               FC = mean(a)/mean(b), log2FC = log2(mean(a)/mean(b)),
               P_Student = t.test(a,b,var.equal = TRUE)$p.value,
               P_Welch = t.test(a,b)$p.value,
               P_Wilcoxon = wilcox.test(a,b,exact = FALSE)$p.value)
  }
  results <- rbind(compare(FALSE), compare(TRUE))
  save_table(results, "S7f_comparisons")
  list(samples = meta, results = results, original = pca(FALSE), centered = pca(TRUE))
}

# Vector analysis panels. Point jitter changes only the display.
# Boxes span the middle 50% with median and whiskers to the most extreme
# observations within 1.5 IQR. Each symbol represents one public sample.
panel_style <- function() {
  par(mar = c(3.1, 3.8, 2.9, 0.7), mgp = c(2.25, 0.65, 0),
      tcl = -0.22, las = 1, cex = 1, cex.axis = 0.92, cex.lab = 1,
      bty = "l", lwd = 0.85, family = "Helvetica")
}
box_panel <- function(y, group, palette, symbols, axis_title, seed) {
  z <- split(y, group)
  n <- lengths(z)
  stopifnot(all(n > 0))
  boxplot(z, outline = FALSE, ylim = extendrange(y, f = 0.10),
          xaxt = "n",
          col = adjustcolor(palette, alpha.f = 0.18), border = "#333333",
          ylab = axis_title, boxwex = 0.55, whisklty = 1, medlwd = 1.5)
  axis(1, at = seq_along(n), labels = names(n), tick = FALSE, line = 0.45)
  mtext(paste0("(n = ", n, ")"), side = 1, at = seq_along(n), line = 2.02, cex = 0.92)
  set.seed(seed)
  for (k in seq_along(z)) {
    points(k + runif(n[k], -0.105, 0.105), z[[k]], pch = symbols[k],
           col = adjustcolor(palette[k], alpha.f = 0.86), cex = 1.05)
  }
}
plot_blood <- function(x) {
  pdf(file.path(out, "S7a_blood.pdf"), width = 80/25.4, height = 82/25.4,
      pointsize = 9, useDingbats = FALSE)
  on.exit(dev.off())
  panel_style()
  par(mar = c(3.2, 3.8, 3.5, 0.7))
  box_panel(x$samples$normalized_log2, x$samples$group,
            c("#447DB5","#AB7516","#B94065"), c(16,17,15),
            "Normalized log2 expression", 21321)
  mtext("a", side = 3, adj = 0, line = 2.3, font = 2, cex = 12/9)
  mtext("GSE21321    hsa-miR-502-3p", side = 3, line = 2.35)
  for (i in 1:2) {
    mtext(sprintf("T2D vs %s    log2FC = %.3f, P = %.3f",
                  c("healthy", "non-T2D")[i], x$results$log2FC[i],
                  x$results$P_limma[i]), side = 3, line = 2.2 - i, cex = 0.9)
  }
}
plot_islet <- function(x, historical) {
  mode <- if (historical) "figure_match" else "all_samples"
  pdf(file.path(out, paste0("S7f_", mode, ".pdf")), width = 170/25.4, height = 82/25.4,
      pointsize = 9, useDingbats = FALSE)
  on.exit(dev.off())
  par(mfrow = c(1,2))
  panel_style()
  pc <- if (historical) x$original else x$centered
  xy <- pc$xy
  pal <- c(CTL = "#386FA4", T2D = "#913C88")
  sym <- c(CTL = 16, T2D = 15)
  g <- x$samples$group
  plot(xy, type = "n", xlim = extendrange(xy[,1], f = 0.19),
       ylim = extendrange(xy[,2], f = 0.16),
       xlab = sprintf("PC1 (%.2f%%)", pc$pct[1]), ylab = sprintf("PC2 (%.2f%%)", pc$pct[2]))
  for (grp in names(pal)) {
    v <- xy[g == grp, , drop = FALSE]
    polygon(v[chull(v), ], border = pal[grp], col = adjustcolor(pal[grp], alpha.f = 0.10))
  }
  points(xy, pch = sym[g], col = pal[g], cex = 1.1)
  legend(if (historical) "topleft" else "topright", legend = names(pal),
         pch = sym, col = pal, bty = "n", cex = 0.94, inset = 0.01)
  j <- which(rownames(xy) == "CTL1")
  text(xy[j,1], xy[j,2], "CTL1", pos = if (xy[j,2] < 0) 1 else 3, cex = 0.92)
  mtext("f", side = 3, adj = 0, line = 1.6, font = 2, cex = 12/9)
  mtext("GSE52314 and GSE196797", side = 3, line = 1.65)
  mtext(if (historical) "Uncentered PCA, 13 samples" else "Centered PCA, 13 samples",
        side = 3, line = 0.4)
  z <- x$samples[!historical | x$samples$sample != "CTL1", ]
  box_panel(z$adjusted_abundance, factor(z$group, levels = names(pal)), pal, sym,
            "ComBat-adjusted abundance", 42)
  mtext("Islet hsa-miR-502-3p", side = 3, line = 1.65)
  mtext(sprintf("%s, P = %.4f", if (historical) "Without CTL1" else "All samples",
                x$results$P_Student[if (historical) 2 else 1]), side = 3, line = 0.4)
}

blood <- read_blood()
islet <- read_islets()
print(blood$results)
print(islet$results)
plot_blood(blood)
plot_islet(islet, historical = FALSE)
plot_islet(islet, historical = TRUE)
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
