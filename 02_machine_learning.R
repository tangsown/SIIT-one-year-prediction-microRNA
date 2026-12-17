# Inputs are visit-specific DE lists and expression profiles (revised DE for Elastic Net/RF, original DE for SVM-RFE), with R/NR outcomes.
feature_matrix <- function(profiles, pool) {
  if (!all(c("V1", "V2") %in% names(pool))) stop("Provide a DE list for each visit.")
  ids <- profiles$V1$meta$patient_id
  blocks <- lapply(c("V1", "V2"), function(visit) {
    profile <- profiles[[visit]]
    genes <- pool[[visit]]
    if (!length(genes)) return(matrix(numeric(0), nrow = length(ids), ncol = 0L))
    if (!all(genes %in% rownames(profile$ml))) stop("Missing features in ", visit)
    block <- t(profile$ml[genes, , drop = FALSE])
    colnames(block) <- gsub("-", ".", paste0(visit, ".", sub("^hsa-", "", genes)))
    block <- block[match(ids, profile$meta$patient_id), , drop = FALSE]
    rownames(block) <- ids
    for (column in seq_len(ncol(block))) {
      missing <- is.na(block[, column])
      block[missing, column] <- median(block[, column], na.rm = TRUE)
    }
    block
  })
  combined <- do.call(cbind, blocks)
  stopifnot(ncol(combined) > 0L, !anyDuplicated(colnames(combined)), all(is.finite(combined)))
  combined[, apply(combined, 2, sd) > 1e-8, drop = FALSE]
}

folds <- function(outcome, seed) {
  set.seed(seed)
  assignment <- integer(length(outcome))
  for (level in levels(outcome)) {
    rows <- which(outcome == level)
    assignment[sample(rows, length(rows))] <- rep(1:4, length.out = length(rows))
  }
  assignment
}

elastic_net <- function(features, outcome) {
  selected <- function(fit, rule) {
    beta <- as.matrix(coef(fit, s = rule))
    setdiff(rownames(beta)[beta[, 1] != 0], "(Intercept)")
  }
  seeds <- 20261204L + 0:99
  frequency <- matrix(0L, ncol(features), 3, dimnames = list(colnames(features), c("minimum", "one_se", "either")))
  for (seed in seeds) {
    fit <- glmnet::cv.glmnet(features, as.integer(outcome == "R"), family = "binomial",
                            alpha = .25, nlambda = 100L, standardize = TRUE,
                            foldid = folds(outcome, seed), type.measure = "deviance")
    minimum <- selected(fit, "lambda.min")
    one_se <- selected(fit, "lambda.1se")
    either <- union(minimum, one_se)
    frequency <- frequency + cbind(colnames(features) %in% minimum,
                                   colnames(features) %in% one_se, colnames(features) %in% either)
    if (seed == seeds[1]) primary <- list(fit = fit, minimum = minimum, one_se = one_se, selected = either)
  }
  primary$frequency <- data.frame(feature = colnames(features), frequency, repeats = length(seeds))
  primary
}

forest <- function(features, outcome) {
  seeds <- 20261204L + 0:299
  example_seed <- 20261231L
  hits <- setNames(integer(ncol(features)), colnames(features))
  for (seed in seeds) {
    set.seed(seed)
    fit <- randomForest::randomForest(features, outcome, ntree = 500L, mtry = floor(sqrt(ncol(features))),
                                      importance = TRUE, keep.forest = FALSE)
    importance <- randomForest::importance(fit, scale = TRUE)
    top <- function(metric) head(rownames(importance)[order(-importance[, metric], rownames(importance))], 15L)
    mda <- top("MeanDecreaseAccuracy")
    mdg <- top("MeanDecreaseGini")
    joint <- intersect(mda, mdg)
    hits[joint] <- hits[joint] + 1L
    if (seed == example_seed) {
      example <- list(post_hoc_seed = seed, MDA = mda, MDG = mdg, importance = importance)
    }
  }
  frequency <- data.frame(feature = names(hits), hits = unname(hits), runs = length(seeds),
                          percent = 100 * unname(hits) / length(seeds))
  frequency <- frequency[order(-frequency$hits, frequency$feature), ]
  list(selected = frequency$feature[frequency$hits > 0], frequency = frequency, illustration = example)
}

linear_svm <- function(features, outcome) {
  e1071::svm(x = features, y = outcome, kernel = "linear", type = "C-classification",
             cost = 10, scale = FALSE, cachesize = 500)
}

rank_rfe <- function(features, outcome) {
  variable <- apply(features, 2, sd) > 1e-10
  active <- colnames(features)[variable]
  eliminated <- character()
  while (length(active) > 1L) {
    model <- linear_svm(features[, active, drop = FALSE], outcome)
    weights <- drop(t(model$coefs) %*% model$SV)
    weakest <- which.min(weights^2)
    eliminated <- c(eliminated, active[weakest])
    active <- active[-weakest]
  }
  c(active, rev(eliminated), colnames(features)[!variable])
}

svm_rfe <- function(features, outcome) {
  seeds <- 20261202L + 0:19
  sizes <- seq_len(ncol(features))
  performance <- matrix(NA_real_, length(seeds), length(sizes))
  for (iteration in seq_along(seeds)) {
    fold_id <- folds(outcome, seeds[iteration])
    predicted <- matrix(NA_character_, nrow(features), length(sizes))
    for (fold in 1:4) {
      train <- fold_id != fold
      ranking <- rank_rfe(features[train, , drop = FALSE], outcome[train])
      for (size in sizes) {
        selected <- head(ranking, size)
        model <- linear_svm(features[train, selected, drop = FALSE], outcome[train])
        predicted[!train, size] <- as.character(predict(model, features[!train, selected, drop = FALSE]))
      }
    }
    stopifnot(!anyNA(predicted))
    for (size in sizes) {
      tab <- table(outcome, factor(predicted[, size], levels = levels(outcome)))
      performance[iteration, size] <- mean(diag(tab) / rowSums(tab))
    }
  }
  curve <- data.frame(size = sizes, accuracy = colMeans(performance), SD = apply(performance, 2, sd))
  curve$SE <- curve$SD / sqrt(length(seeds))
  best <- which.max(curve$accuracy)
  one_se <- min(which(curve$accuracy >= curve$accuracy[best] - curve$SE[best]))
  ranking <- rank_rfe(features, outcome)
  list(best = best, one_se = one_se, curve = curve, ranking = ranking, selected = head(ranking, one_se))
}

select_features <- function(profiles, revised_de, original_de) {
  outcome <- profiles$V1$meta$Outcome
  revised <- feature_matrix(profiles, revised_de)
  original <- feature_matrix(profiles, original_de)
  stopifnot(ncol(revised) >= 2L, ncol(original) >= 1L,
            identical(rownames(revised), rownames(original)),
            length(outcome) == nrow(revised))
  en <- elastic_net(revised, outcome)
  rf <- forest(scale(revised), outcome)
  svm <- svm_rfe(scale(original), outcome)
  sets <- list(ElasticNet = en$selected, RF = rf$selected, SVM_RFE = svm$selected)
  list(en = en, rf = rf, svm = svm, sets = sets, overlap = Reduce(intersect, sets),
       n_features = c(ElasticNet = ncol(revised), RF = ncol(revised), SVM_RFE = ncol(original)),
       session = sessionInfo())
}
