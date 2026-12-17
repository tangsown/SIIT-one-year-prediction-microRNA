# Fig. 2 | Count-based differential expression, quality control and expression profiles.
suppressPackageStartupMessages(library(DESeq2))

visits <- c("V1", "V2")

study_inputs <- function(directory) {
  paths <- file.path(directory, c("counts.csv", "metadata.csv"))
  if (!all(file.exists(paths))) stop("The input directory must contain counts.csv and metadata.csv.")
  counts <- read.csv(paths[1], row.names = 1,
                     check.names = FALSE, stringsAsFactors = FALSE)
  meta <- read.csv(paths[2], colClasses = "character")
  list(counts = as.matrix(counts), meta = meta, mode = "study")
}

validate_inputs <- function(counts, meta) {
  fields <- c("sample_id", "patient_id", "Visit", "Outcome", "SeqBatch")
  if (!all(fields %in% names(meta))) stop("Required metadata: ", paste(fields, collapse = ", "))
  meta <- as.data.frame(meta[, fields])
  stopifnot(is.numeric(counts), all(is.finite(counts)), all(counts >= 0),
            all(counts == floor(counts)), all(colSums(counts) > 0),
            !is.null(rownames(counts)), !anyDuplicated(rownames(counts)),
            !anyDuplicated(colnames(counts)), !anyDuplicated(meta$sample_id),
            setequal(meta$sample_id, colnames(counts)), !anyNA(meta),
            all(nzchar(trimws(unlist(meta)))), setequal(meta$Visit, visits),
            !anyDuplicated(meta[c("patient_id", "Visit")]))
  meta$Outcome <- factor(meta$Outcome, c("NR", "R"))
  meta$SeqBatch <- factor(meta$SeqBatch, c("I", "II"))
  first <- meta[meta$Visit == "V1", ]
  stopifnot(!anyNA(meta), all(meta$patient_id %in% first$patient_id),
            all(meta$Outcome == first$Outcome[match(meta$patient_id, first$patient_id)]),
            min(table(first$Outcome)) >= 4L)
  rownames(meta) <- meta$sample_id
  meta
}

differential <- function(counts, meta) {
  design <- model.matrix(~ SeqBatch + Outcome, meta)
  if (qr(design)$rank < ncol(design)) stop("Batch and outcome cannot be separated.")
  observed <- counts[rowSums(counts) > 0, , drop = FALSE]
  dge <- edgeR::calcNormFactors(edgeR::DGEList(observed), method = "TMM")
  dge <- edgeR::estimateDisp(dge, design, robust = TRUE)
  fit <- edgeR::glmQLFit(dge, design, robust = TRUE)
  test <- edgeR::glmQLFTest(fit, coef = "OutcomeR")
  tab <- edgeR::topTags(test, n = Inf, adjust.method = "BH", sort.by = "none")$table
  tab <- data.frame(Visit = meta$Visit[1], miRNA = rownames(tab), tab,
                    nominal = tab$PValue < .05 & abs(tab$logFC) >= log2(1.5),
                    fdr_hit = tab$FDR < .05 & abs(tab$logFC) >= log2(1.5), row.names = NULL)
  tab[order(tab$FDR, tab$PValue), ]
}

profile_qc <- function(expr, meta, state, index) {
  pc <- prcomp(t(expr), center = TRUE, scale. = FALSE)
  variance <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  scores <- as.data.frame(pc$x[, 1:2])
  set.seed(20261222L + index)
  perm <- vegan::adonis2(dist(t(expr)) ~ SeqBatch + Outcome, data = meta,
                         permutations = 9999, by = "margin")
  tests <- data.frame(Visit = visits[index], state = state, measure = c("Global", "PC1", "PC2"),
                      n = nrow(meta), n_R = sum(meta$Outcome == "R"),
                      R2 = c(perm["SeqBatch", "R2"], NA, NA),
                      F_stat = c(perm["SeqBatch", "F"], NA, NA),
                      P = c(perm["SeqBatch", "Pr(>F)"], NA, NA),
                      df1 = 1L, df2 = perm["Residual", "Df"])
  for (component in 1:2) {
    fit <- lm(scores[[component]] ~ SeqBatch + Outcome, data = meta)
    coef_batch <- coef(summary(fit))[2, ]
    tests$F_stat[component + 1] <- coef_batch["t value"]^2
    tests$P[component + 1] <- coef_batch["Pr(>|t|)"]
  }
  z_scores <- t(scale(t(expr)))
  z_scores[!is.finite(z_scores)] <- 0
  tree <- hclust(dist(t(z_scores)), method = "complete")
  list(batch = tests, variance = variance[1:2], scores = scores, z = z_scores, tree = tree)
}

sequencing <- function(input) {
  counts <- input$counts
  meta <- validate_inputs(counts, input$meta)
  counts <- counts[, meta$sample_id, drop = FALSE]
  dds <- DESeq2::DESeqDataSetFromMatrix(counts, data.frame(row.names = meta$sample_id), ~1)
  dds <- DESeq2::estimateSizeFactors(dds, type = "poscounts")
  vst <- SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(dds, blind = TRUE))
  profiles <- setNames(vector("list", 2), visits)
  for (index in seq_along(visits)) {
    visit <- visits[index]
    info <- meta[meta$Visit == visit, ]
    raw <- counts[, info$sample_id, drop = FALSE]
    de <- differential(raw, info)
    unadjusted <- vst[, info$sample_id, drop = FALSE]
    adjusted <- limma::removeBatchEffect(unadjusted, batch = info$SeqBatch)
    before <- profile_qc(unadjusted, info, "Before", index)
    after <- profile_qc(adjusted, info, "After", index)
    set.seed(20261202L + index)
    outcome <- vegan::adonis2(dist(t(adjusted)) ~ Outcome, data = info, permutations = 9999)
    summary <- data.frame(Visit = visit, n = nrow(info), tested = nrow(de),
                          up = sum(de$nominal & de$logFC > 0), down = sum(de$nominal & de$logFC < 0),
                          nominal = sum(de$nominal), FDR = sum(de$fdr_hit),
                          PC1_pct = after$variance[1], PC2_pct = after$variance[2],
                          outcome_R2 = outcome[1, "R2"], outcome_P = outcome[1, "Pr(>F)"],
                          balance_P = fisher.test(table(info$Outcome, info$SeqBatch))$p.value)
    dge <- edgeR::calcNormFactors(edgeR::DGEList(raw), method = "TMM")
    log_cpm <- edgeR::cpm(dge, log = TRUE, prior.count = 2)
    profiles[[visit]] <- list(meta = info, de = de, summary = summary, before = before, after = after,
                              ml = limma::removeBatchEffect(log_cpm, batch = info$SeqBatch))
  }
  combine <- function(field) do.call(rbind, lapply(profiles, "[[", field))
  batch <- do.call(rbind, lapply(c("before", "after"), function(state) {
    do.call(rbind, lapply(profiles, function(profile) profile[[state]]$batch))
  }))
  batch$BH <- p.adjust(batch$P, "BH")
  batch$R2[which(abs(batch$R2) < 1e-12)] <- 0
  batch$F_stat[abs(batch$F_stat) < 1e-12] <- 0
  de <- combine("de")
  list(mode = input$mode, profiles = profiles, summary = combine("summary"), batch = batch,
       de = de, nominal = de[de$nominal, ], session = sessionInfo())
}

sequence_plots <- function(result, visit, state = c("after", "before"), show_batch = FALSE) {
  state <- match.arg(state)
  profile <- result$profiles[[visit]]
  qc <- profile[[state]]
  meta <- profile$meta
  colors <- c(NR = "#5B4AA0", R = "#A60A4D")
  tracks <- data.frame(Outcome = meta$Outcome)
  palette <- list(Outcome = colors)
  if (show_batch) {
    tracks$Batch <- meta$SeqBatch
    palette$Batch <- c(I = "#D89B2B", II = "#2B7A8B")
  }
  heatmap <- ComplexHeatmap::Heatmap(qc$z, name = "Row Z",
    col = circlize::colorRamp2(c(-2, 0, 2), c("#4C5AA8", "#FFFFE0", "#B2182B")),
    top_annotation = ComplexHeatmap::HeatmapAnnotation(df = tracks, col = palette),
    cluster_columns = qc$tree, column_dend_reorder = FALSE,
    column_dend_height = grid::unit(6, "mm"), show_row_dend = show_batch,
    clustering_method_rows = "complete", show_column_names = FALSE, show_row_names = FALSE)
  scores <- cbind(qc$scores, meta)
  pca <- ggplot2::ggplot(scores, ggplot2::aes(PC1, PC2, colour = Outcome)) +
    ggplot2::stat_ellipse(ggplot2::aes(group = Outcome), type = "norm", level = .95) +
    ggplot2::scale_colour_manual(values = colors) + ggplot2::theme_classic(base_size = 9) +
    ggplot2::labs(x = sprintf("PC1 (%.2f%%)", qc$variance[1]),
                  y = sprintf("PC2 (%.2f%%)", qc$variance[2]),
                  subtitle = if (state == "after") sprintf("Global PERMANOVA P = %.4f", profile$summary$outcome_P))
  pca <- pca + if (show_batch) ggplot2::geom_point(ggplot2::aes(shape = SeqBatch)) else ggplot2::geom_point()
  de <- profile$de
  de$direction <- ifelse(!de$nominal, "NS", ifelse(de$logFC > 0, "Up in R", "Down in R"))
  volcano <- ggplot2::ggplot(de, ggplot2::aes(logFC, -log10(pmax(PValue, .Machine$double.xmin)))) +
    ggplot2::geom_vline(xintercept = c(-1, 1) * log2(1.5), linetype = 2) +
    ggplot2::geom_hline(yintercept = -log10(.05), linetype = 2) +
    ggplot2::geom_point(ggplot2::aes(fill = direction, shape = fdr_hit), colour = "grey35") +
    ggplot2::scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 24)) +
    ggplot2::scale_fill_manual(values = c("Down in R" = "#4C5AA8", "Up in R" = "#E6654A", NS = "grey85")) +
    ggrepel::geom_text_repel(data = de[de$miRNA == "hsa-miR-502-3p", ],
                            ggplot2::aes(label = sub("^hsa-", "", miRNA)), seed = 20261206, size = 3) +
    ggplot2::labs(x = "log2 FC (R vs NR)", y = "-log10 nominal P", shape = "FDR + FC") +
    ggplot2::theme_classic(base_size = 9)
  list(heatmap = heatmap, pca = pca, volcano = volcano)
}

if (sys.nframe() == 0L) {
  directory <- commandArgs(trailingOnly = TRUE)
  if (length(directory) != 1L) stop("Usage: Rscript 01_small_RNA_seq.R INPUT_DIRECTORY")
  result <- sequencing(study_inputs(directory[1]))
  message("Mode: ", result$mode)
  print(result$summary)
  print(result$session)
}
