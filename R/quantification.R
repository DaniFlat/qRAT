#' @name qRAT - qPCR Relative Expression Analysis Tool
#' @title dCq per replicate, result tables with SD and SEM, and the statistics
#' @author Daniel Flatschacher

# unit of every result: the dCq value of one replicate
#   biological replicates (samples grouped): mean Cq of the target - mean Cq of the reference gene(s),
#       both of the same biological sample
#   technical replicates only: replicate j of the target with replicate j of the reference (order of the
#       valid wells), shifted so that the mean is the dCq of the sample (mean target - mean reference)
#   several reference genes: reference level = mean of their Cq values (= geometric mean of the quantities);
#       without a valid value for one of the reference genes there is no dCq


## valid Cq values as plain data.frame with character Sample and Gene
valid_cq <- function(data, na.value = 40) {
  d <- as.data.frame(data)
  d$Sample <- as.character(d$Sample)
  d$Gene <- as.character(d$Gene)
  d[!is.na(d$Ct) & d$Ct <= na.value & nzchar(d$Sample) & nzchar(d$Gene), , drop = FALSE]
}

## standard deviation that is NA for fewer than two values
sd_or_na <- function(x) if (length(x) >= 2) stats::sd(x) else NA_real_

## deviations of the reference gene to combine with k target replicates (technical replicates)
##   r: the m valid Cq values of one reference gene in a sample
## replicate j of the target gets reference value j (m < k: used again, m > k: only the first k), scaled so
## that the k dCq values imply the variance SD_ref^2 / m of the mean; a single reference value gives 0
paired_deviation <- function(r, k) {
  m <- length(r)
  if (k < 2 || m < 2) return(rep(0, k))
  idx <- (seq_len(k) - 1) %% m + 1
  used <- tabulate(idx, nbins = m)
  spread <- k - sum(used^2) / k                 # (k - 1) x expected variance of the sequence, in units of SD_ref^2
  scale <- sqrt((k / m) * (k - 1) / spread)
  scale * (r[idx] - mean(r[idx]))
}


## dCq of every replicate and its summary per sample and gene
##   data: Cq table the analysis is based on (Sample, Gene, Ct; BioSample if the samples are grouped)
##   refs: reference gene(s)
## returns list(
##   units   = data.frame(Sample, Gene, unit, dCq): one row per replicate of a target gene,
##   summary = data.frame(Sample, Gene, dCt, dCt.sd, dCt.sem, n): mean dCq, its standard deviation (spread
##             of the replicates), its standard error (uncertainty of the mean) and the number of replicates,
##   basis   = "biological" or "technical")
## technical replicates: SD = sqrt(SD_target^2 + SD_reference^2), SEM = sqrt(SEM_target^2 + SEM_reference^2);
## with k reference genes the reference terms are sum(SD_gene^2) / k^2
## biological replicates: SD and SEM (= SD / sqrt(n)) of the dCq values of the biological replicates
quantify <- function(data, refs, na.value = 40) {
  d <- valid_cq(data, na.value)
  grouped <- "BioSample" %in% names(d)
  targets <- setdiff(unique(d$Gene), refs)
  samples <- unique(d$Sample)
  empty_units <- data.frame(Sample = character(0), Gene = character(0), unit = character(0), dCq = numeric(0), stringsAsFactors = FALSE)
  empty_summary <- data.frame(Sample = character(0), Gene = character(0), dCt = numeric(0), dCt.sd = numeric(0),
                              dCt.sem = numeric(0), n = integer(0), stringsAsFactors = FALSE)
  units <- list(); summary <- list()

  if (grouped) {
    d$BioSample <- as.character(d$BioSample)
    for (s in samples) {
      ds <- d[d$Sample == s, , drop = FALSE]
      # reference level of every biological replicate; all reference genes are needed
      ref <- ds[ds$Gene %in% refs, , drop = FALSE]
      ref_by_gene <- tapply(ref$Ct, list(ref$BioSample, ref$Gene), mean)
      if (length(refs) == 0 || is.null(dim(ref_by_gene)) || !all(refs %in% colnames(ref_by_gene))) next
      level <- rowMeans(ref_by_gene[, refs, drop = FALSE])          # NA if a reference gene is missing
      level <- level[!is.na(level)]
      for (g in targets) {
        t <- ds[ds$Gene == g & ds$BioSample %in% names(level), , drop = FALSE]
        if (nrow(t) == 0) next
        t_mean <- tapply(t$Ct, t$BioSample, mean)
        dcq <- as.numeric(t_mean - level[names(t_mean)])
        units[[length(units) + 1]] <- data.frame(Sample = s, Gene = g, unit = names(t_mean), dCq = dcq, stringsAsFactors = FALSE)
        summary[[length(summary) + 1]] <- data.frame(Sample = s, Gene = g, dCt = mean(dcq), dCt.sd = sd_or_na(dcq),
                                                     dCt.sem = sd_or_na(dcq) / sqrt(length(dcq)), n = length(dcq), stringsAsFactors = FALSE)
      }
    }
  } else {
    for (s in samples) {
      ds <- d[d$Sample == s, , drop = FALSE]
      ref_values <- lapply(refs, function(g) ds$Ct[ds$Gene == g])
      if (length(refs) == 0 || any(lengths(ref_values) == 0)) next   # a reference gene has no valid value
      k_ref <- length(refs)
      ref_level <- mean(vapply(ref_values, mean, numeric(1)))
      ref_var_sd <- sum(vapply(ref_values, function(r) sd_or_na(r)^2, numeric(1))) / k_ref^2
      ref_var_sem <- sum(vapply(ref_values, function(r) sd_or_na(r)^2 / length(r), numeric(1))) / k_ref^2
      for (g in targets) {
        t <- ds$Ct[ds$Gene == g]
        k <- length(t)
        if (k == 0) next
        centre <- mean(t) - ref_level
        # replicate j of the target with replicate j of every reference gene (see paired_deviation())
        ref_dev <- Reduce(`+`, lapply(ref_values, paired_deviation, k = k)) / k_ref
        units[[length(units) + 1]] <- data.frame(Sample = s, Gene = g, unit = as.character(seq_len(k)),
                                                 dCq = centre + (t - mean(t)) - ref_dev, stringsAsFactors = FALSE)
        summary[[length(summary) + 1]] <- data.frame(
          Sample = s, Gene = g, dCt = centre,
          dCt.sd = sqrt(sd_or_na(t)^2 + ref_var_sd), dCt.sem = sqrt(sd_or_na(t)^2 / k + ref_var_sem),
          n = k, stringsAsFactors = FALSE)
      }
    }
  }
  list(units = if (length(units)) do.call(rbind, units) else empty_units,
       summary = if (length(summary)) do.call(rbind, summary) else empty_summary,
       basis = if (grouped) "biological" else "technical")
}


## dCq and ddCq result tables
##   ddct.raw:    InputFrame from read.qPCRtable() (ddCt package) or NULL
##   mock, refs:  calibrator sample and reference gene(s)
##   counts_data: Cq table the analysis is based on;  na.value: its upper Cq limit
## returns list(
##   absolute  = Sample, Gene, dCt, dCt.sd, dCt.sem, -dCq, expr (RQ = 2^-dCq), expr.sd, expr.sem, n,
##   relative  = Sample, Gene, FC (2^-ddCq), FC.sd, FC.sem, ddCt, ddCt.sd, ddCt.sem, n,
##   units_abs, units_rel = value of every replicate (Sample, Gene, unit, q) on the dCq and the ddCq scale,
##   basis     = "biological" or "technical",
##   elist     = complete result of the ddCt package (NULL if it was not used))
## technical replicates: mean dCq and its standard error from the ddCt package, standard deviation from
## quantify(); biological replicates: everything from quantify()
## ddCq = dCq - dCq of the calibrator, SD and SEM = sqrt(e_sample^2 + e_calibrator^2); the calibrator is the
## baseline (ddCq 0, fold change 1, no error); errors of RQ and fold change = value * ln 2 * error (first order)
ddct_tables <- function(ddct.raw, mock, refs, counts_data, na.value = 40) {
  q <- quantify(counts_data, refs, na.value)
  s <- q$summary
  pkg <- NULL
  if (q$basis == "technical" && !is.null(ddct.raw) && nrow(s) > 0) {
    # arguments stated explicitly, the manual and the code of the ddCt package disagree on the defaults;
    # toZero = FALSE: a single replicate has no error; warningStream: the warnings file goes to the temp folder
    pkg <- tryCatch(elist(ddCtExpression(ddct.raw, calibrationSample = mock, housekeepingGenes = refs,
                                         algorithm = "ddCt", type = "mean", toZero = FALSE,
                                         warningStream = file.path(tempdir(), "ddCt_warnings.txt"))),
                    error = function(e) NULL)
    if (!is.null(pkg)) {
      i <- match(paste(s$Sample, s$Gene, sep = "\r"), paste(pkg$Sample, pkg$Detector, sep = "\r"))
      found <- !is.na(i) & !is.na(pkg$dCt[i])
      s$dCt[found] <- pkg$dCt[i][found]
      s$dCt.sem[found] <- pkg$dCt.error[i][found]
    }
  }
  s <- s[!is.na(s$dCt), , drop = FALSE]
  s <- s[order(s$Sample), , drop = FALSE]            # samples in alphabetical order, genes in file order
  rownames(s) <- NULL

  absolute <- data.frame(Sample = s$Sample, Gene = s$Gene, dCt = s$dCt, dCt.sd = s$dCt.sd, dCt.sem = s$dCt.sem,
                         check.names = FALSE, stringsAsFactors = FALSE)
  absolute$"-dCq" <- -s$dCt
  absolute$expr <- 2^(-s$dCt)
  absolute$expr.sd <- absolute$expr * log(2) * s$dCt.sd
  absolute$expr.sem <- absolute$expr * log(2) * s$dCt.sem
  absolute$n <- s$n

  cal <- s[s$Sample == mock, , drop = FALSE]
  j <- match(s$Gene, cal$Gene)
  ddct <- s$dCt - cal$dCt[j]
  is_cal <- s$Sample == mock
  dd_sd <- ifelse(is_cal, 0, sqrt(s$dCt.sd^2 + cal$dCt.sd[j]^2))
  dd_sem <- ifelse(is_cal, 0, sqrt(s$dCt.sem^2 + cal$dCt.sem[j]^2))
  fc <- 2^(-ddct)
  relative <- data.frame(Sample = s$Sample, Gene = s$Gene, FC = fc, FC.sd = fc * log(2) * dd_sd, FC.sem = fc * log(2) * dd_sem,
                         ddCt = ddct, ddCt.sd = dd_sd, ddCt.sem = dd_sem, n = s$n, stringsAsFactors = FALSE)
  relative <- relative[!is.na(relative$FC), , drop = FALSE]
  rownames(relative) <- NULL

  u <- q$units
  units_abs <- data.frame(Sample = u$Sample, Gene = u$Gene, unit = u$unit, q = u$dCq, stringsAsFactors = FALSE)
  units_rel <- units_abs
  units_rel$q <- units_abs$q - cal$dCt[match(units_abs$Gene, cal$Gene)]
  units_rel <- units_rel[!is.na(units_rel$q), , drop = FALSE]

  list(absolute = absolute, relative = relative, units_abs = units_abs, units_rel = units_rel, basis = q$basis, elist = pkg)
}


## values of the single replicates for the points in a result plot
##   units:     units_abs or units_rel from ddct_tables() (q = dCq or ddCq of every replicate)
##   data_pick: "RQ" | "dCq" | "-dCq" | "Fold Change" | "ddCt"
## on the linear scale (RQ, fold change) the bar is 2^-mean(q), i.e. the geometric mean of the points
replicate_points <- function(units, data_pick) {
  value <- if (data_pick %in% c("RQ", "Fold Change")) 2^-units$q else if (data_pick == "-dCq") -units$q else units$q
  data.frame(Sample = units$Sample, Gene = units$Gene, value = value, stringsAsFactors = FALSE)
}


####
# Statistics
####

## sample name -> valid R name for the limma design/contrasts ("24h" -> "X24h", "WT T1" -> "WT.T1")
limma_name <- function(x) make.names(gsub("[^A-Za-z0-9_]", ".", x))

## dCq values of the replicates as matrix for limma: rows = target genes, columns = replicates
##   units: from quantify()
## returns list(X = matrix, samples = sample of every column); biological replicates share a column across
## the genes, technical replicates are numbered per gene (a column is then "replicate number j")
dcq_matrix <- function(units) {
  genes <- unique(units$Gene)
  column <- paste(units$Sample, units$unit, sep = "\r")
  columns <- unique(column)
  X <- matrix(NA_real_, nrow = length(genes), ncol = length(columns), dimnames = list(genes, NULL))
  X[cbind(match(units$Gene, genes), match(column, columns))] <- units$dCq
  list(X = X, samples = units$Sample[match(columns, column)])
}

## limma for the dCq matrix: linear model per gene, contrasts, empirical Bayes moderation of the variances
## across the target genes, one table per contrast (genes, t.test, p.value, adj.p.value, ddCt, FC)
## the p-values are adjusted over the target genes of each contrast
limma_qpcr <- function(X, design, contrasts, adjust.method) {
  fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(X, design = design), contrasts = contrasts))
  out <- lapply(colnames(contrasts), function(coef) {
    res <- limma::topTable(fit, coef = coef, number = nrow(X), sort.by = "none", adjust.method = adjust.method)
    data.frame(genes = rownames(X), t.test = res$t, p.value = res$P.Value, adj.p.value = res$adj.P.Val,
               ddCt = res$logFC, FC = 2^(-res$logFC), stringsAsFactors = FALSE)
  })
  names(out) <- colnames(contrasts)
  out
}

## statistics for the comparison(s) chosen in the app
##   units:        dCq of every replicate (quantify()$units);  basis: quantify()$basis
##   comp.strings: comp.type 1 = name of the control sample (every other sample against it),
##                 comp.type 2 = pairs "A:B,C:D" (sample names with "." instead of blanks)
##   test:         "limma" (moderated t-test), "welch" (Welch t-test per gene) or "wilcoxon" (rank-sum test per gene)
##   paired:       TRUE for matched samples: replicate j of one sample is paired with replicate j of the
##                 other, see pair_index()
## returns list(result = tables per comparison (NULL if there is nothing to test), groups = Label, group1,
## group2 (group1 is compared with group2), contrast = named contrast formulas, basis, note = why there are
## no statistics (or NULL), test, paired, statistic = "t", "W" or "V", pairs = replicates paired (paired test))
calHTqPCR <- function(units, comp.strings = NULL, comp.type, adjustMethod, basis = "technical", test = "limma", paired = FALSE) {
  test <- if (test %in% c("welch", "wilcoxon")) test else "limma"
  paired <- isTRUE(paired)
  results <- list(result = NULL, contrast = NULL, basis = basis, note = NULL, test = test, paired = paired,
                  statistic = if (test == "wilcoxon") (if (paired) "V" else "W") else "t")
  if (is.null(units)) return(results)
  if (nrow(units) == 0) {
    results$note <- "No statistics: there is no target gene with values (all genes are reference genes, or the reference gene has no valid Cq)."
    return(results)
  }
  m <- dcq_matrix(units)
  Samples <- m$samples
  if (ncol(m$X) <= length(unique(Samples))) {
    results$note <- if (basis == "biological") {
      "No statistics: every group has only one biological replicate. A test needs at least two replicates in at least one group."
    } else {
      "No statistics: every sample has only one replicate. A test needs at least two replicates in at least one sample."
    }
    return(results)
  }
  if (is.null(comp.strings)) return(results)
  if (paired && basis != "biological") {
    results$note <- "No statistics: a test for matched samples needs biological replicates. Group the samples first (tab Relative dCq, Group Biological Replicates)."
    return(results)
  }

  treatments <- limma_name(Samples)
  if (length(unique(treatments)) < 2) return(results)     # a comparison needs two samples
  design <- stats::model.matrix(~ 0 + treatments)
  colnames(design) <- gsub("treatments", "", colnames(design))

  vxx <- trimws(comp.strings)
  if (vxx == "") return(results)
  if (comp.type == 2) {
    if (!grepl(":", vxx)) return(results)
    pairs <- strsplit(vxx, "[ ,;]+")[[1]]
    vxx <- sapply(pairs, function(x) limma_name(strsplit(x, ":", fixed = TRUE)[[1]]))
    if (!all(vxx %in% treatments)) return(results)
    vss <- apply(vxx, 2, paste, collapse = " - ")
    # readable labels with the original sample names, e.g. "WT T1 vs WT C"
    orig <- unique(as.character(Samples))
    groups <- apply(vxx, 2, function(pair) orig[match(pair, limma_name(orig))])
    labels <- apply(groups, 2, paste, collapse = " vs ")
    results$groups <- data.frame(Label = labels, group1 = groups[1, ], group2 = groups[2, ], stringsAsFactors = FALSE)
  } else {
    all_samples <- unique(Samples)
    if (!vxx %in% all_samples) return(results)
    labels <- all_samples[all_samples != vxx]
    vss <- paste(limma_name(labels), limma_name(vxx), sep = " - ")
    results$groups <- data.frame(Label = as.character(labels), group1 = as.character(labels), group2 = as.character(vxx), stringsAsFactors = FALSE)
  }
  names(vss) <- labels
  results$contrast <- vss
  if (paired) {
    key <- unique(units[c("Sample", "unit")])
    key$pair <- pair_index(key)
    results$pairs <- key
  }

  if (test != "limma") {
    results$result <- classical_tests(units, results$groups, test, paired, adjustMethod)
    names(results$result) <- labels
  } else {
    if (paired) {
      # the pair as additional factor of the linear model: differences between the pairs do not count as noise
      pair <- factor(stats::ave(seq_along(Samples), Samples, FUN = seq_along))
      if (nlevels(pair) < 2) {
        results$note <- "No statistics: a test for matched samples needs at least two pairs."
        return(results)
      }
      design <- stats::model.matrix(~ 0 + treatments + pair)
      colnames(design) <- gsub("^treatments", "", colnames(design))
    }
    contrasts <- makeContrasts(contrasts = vss, levels = design)
    fit <- tryCatch(limma_qpcr(m$X, design = design, contrasts = contrasts, adjust.method = adjustMethod), error = function(e) NULL)
    if (is.null(fit)) {
      results$note <- "No statistics: the model could not be fitted (too few replicates for this design)."
      return(results)
    }
    results$result <- fit
  }
  results
}

## number of every replicate within its sample (1, 2, ...): with matched samples replicate j of one sample
## belongs to replicate j of the other (biological replicates: alphabetical order of the original sample names)
##   units: data.frame with Sample and unit
pair_index <- function(units) {
  key <- paste(units$Sample, units$unit, sep = "\r")
  first <- !duplicated(key)
  number <- stats::ave(seq_len(sum(first)), units$Sample[first], FUN = seq_along)
  number[match(key, key[first])]
}

## one classical test for two sets of dCq values; returns list(statistic, p), NA if there are too few values
## (Welch: two per sample; paired: two pairs) or the test cannot be calculated (e.g. no variation at all)
two_sample_test <- function(x, y, test = "welch", paired = FALSE) {
  none <- list(statistic = NA_real_, p = NA_real_)
  enough <- if (paired) length(x) >= 2 else if (test == "welch") length(x) >= 2 && length(y) >= 2 else length(x) >= 1 && length(y) >= 1
  if (!enough) return(none)
  res <- tryCatch(suppressWarnings(
    if (test == "welch") stats::t.test(x, y, paired = paired, var.equal = FALSE) else stats::wilcox.test(x, y, paired = paired)
  ), error = function(e) NULL)
  if (is.null(res) || !is.finite(res$p.value)) return(none)
  list(statistic = unname(res$statistic), p = res$p.value)
}

## classical tests per gene for every comparison, as alternative to limma: Welch t-test (unequal variances) or
## Wilcoxon rank-sum test (Mann-Whitney U); for matched samples the paired t-test or the signed-rank test
##   units:  dCq of every replicate;  groups: Label, group1, group2 (group1 is compared with group2)
## returns one table per comparison in the shape of limma_qpcr(); the p-values are adjusted over the target
## genes of a comparison; ddCt = mean dCq of group1 - mean dCq of group2 (of the pairs, if paired)
classical_tests <- function(units, groups, test = "welch", paired = FALSE, adjust.method = "BH") {
  units$pair <- pair_index(units)
  genes <- unique(units$Gene)
  lapply(seq_len(nrow(groups)), function(i) {
    rows <- lapply(genes, function(g) {
      x <- units[units$Gene == g & units$Sample == groups$group1[i], , drop = FALSE]
      y <- units[units$Gene == g & units$Sample == groups$group2[i], , drop = FALSE]
      if (paired) {
        common <- intersect(x$pair, y$pair)
        x <- x[match(common, x$pair), , drop = FALSE]
        y <- y[match(common, y$pair), , drop = FALSE]
      }
      res <- two_sample_test(x$dCq, y$dCq, test, paired)
      data.frame(genes = g, t.test = res$statistic, p.value = res$p,
                 ddCt = if (nrow(x) > 0 && nrow(y) > 0) mean(x$dCq) - mean(y$dCq) else NA_real_, stringsAsFactors = FALSE)
    })
    tab <- do.call(rbind, rows)
    tab$adj.p.value <- stats::p.adjust(tab$p.value, method = adjust.method)
    tab$FC <- 2^(-tab$ddCt)
    tab[, c("genes", "t.test", "p.value", "adj.p.value", "ddCt", "FC")]
  })
}

## global test per gene: is there any difference among all samples? (for three or more samples)
##   test: "limma" = moderated F-test, "welch" = Welch's one-way ANOVA, "wilcoxon" = Kruskal-Wallis test
## returns list(table = data.frame(Gene, Statistic, p.value, adj.p.value) or NULL, method = name of the test,
## statistic = "F" or "H", note = why there is no table)
global_test <- function(units, test = "limma", adjust.method = "BH") {
  test <- if (test %in% c("welch", "wilcoxon")) test else "limma"
  out <- list(table = NULL, method = c(limma = "limma F-test (moderated)", welch = "Welch's one-way ANOVA", wilcoxon = "Kruskal-Wallis test")[[test]],
              statistic = if (test == "wilcoxon") "H" else "F", note = NULL)
  if (is.null(units) || nrow(units) == 0) return(out)
  samples <- unique(units$Sample)
  if (length(samples) < 3) {
    out$note <- "The global test compares three or more samples at once. With two samples it is the same as their comparison above."
    return(out)
  }
  genes <- unique(units$Gene)
  if (test == "limma") {
    m <- dcq_matrix(units)
    if (ncol(m$X) <= length(samples)) { out$note <- "No global test: every sample has only one replicate."; return(out) }
    design <- stats::model.matrix(~ factor(limma_name(m$samples), levels = unique(limma_name(m$samples))))
    tt <- tryCatch({
      fit <- limma::eBayes(limma::lmFit(m$X, design = design))
      limma::topTable(fit, coef = 2:ncol(design), number = nrow(m$X), sort.by = "none", adjust.method = adjust.method)
    }, error = function(e) NULL)
    if (is.null(tt)) { out$note <- "No global test: the model could not be fitted."; return(out) }
    out$table <- data.frame(Gene = rownames(m$X), Statistic = tt$F, p.value = tt$P.Value, adj.p.value = tt$adj.P.Val, stringsAsFactors = FALSE)
    return(out)
  }
  rows <- lapply(genes, function(g) {
    d <- units[units$Gene == g, , drop = FALSE]
    n <- table(d$Sample)
    usable <- if (test == "welch") length(n) >= 2 && all(n >= 2) else length(n) >= 2
    res <- if (usable) tryCatch(suppressWarnings(
      if (test == "welch") stats::oneway.test(dCq ~ Sample, data = d, var.equal = FALSE) else stats::kruskal.test(dCq ~ factor(Sample), data = d)
    ), error = function(e) NULL)
    ok <- !is.null(res) && is.finite(res$p.value)
    data.frame(Gene = g, Statistic = if (ok) unname(res$statistic) else NA_real_, p.value = if (ok) res$p.value else NA_real_, stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, rows)
  tab$adj.p.value <- stats::p.adjust(tab$p.value, method = adjust.method)
  if (all(is.na(tab$p.value))) {
    too_few <- test == "welch" && any(table(units$Sample, units$Gene) < 2)
    out$note <- if (too_few) "No global test: too few replicates (Welch's ANOVA needs at least two per sample)."
                else "No global test: it could not be calculated for any gene (the replicates do not vary, or there are too few values)."
    return(out)
  }
  out$table <- tab
  out
}

## statistics for the comparison chosen in the UI
##   quant:     result of quantify()
##   comp_type: "Single Comparison" (all samples against `single`) or paired comparisons (`paired`, "A:B,C:D")
##   test, matched: test and matched samples, see calHTqPCR()
limma_results <- function(quant, comp_type, single, paired, adjust_choice, test = "limma", matched = FALSE) {
  test <- or_default(test, "limma")
  if (identical(comp_type, "Single Comparison")) {
    calHTqPCR(quant$units, single, 1, limma_adjust_method(adjust_choice), quant$basis, test = test, paired = matched)
  } else {
    calHTqPCR(quant$units, paired, 2, limma_adjust_method(adjust_choice), quant$basis, test = test, paired = matched)
  }
}

## one table from the limma results of all contrasts; Label = comparison as named in the app (the sample for
## a comparison against the control, "A vs B" for pairs), group1 and group2 = the two samples compared
limma_table <- function(info) {
  if (is.null(info) || is.null(info$result)) return(NULL)
  labels <- names(info$contrast)
  res <- do.call(rbind, lapply(seq_along(labels), function(i) {
    aa <- info$result[[i]]
    aa$Label <- rep(labels[i], nrow(aa))
    aa$group1 <- info$groups$group1[i]
    aa$group2 <- info$groups$group2[i]
    aa[, c("Label", "genes", "FC", "t.test", "p.value", "adj.p.value", "group1", "group2")]
  }))
  res <- res[order(res$Label, res$genes), ]
  attr(res, "statistic") <- info$statistic %||% "t"     # name of the column with the test statistic
  attr(res, "test") <- test_label(info$test, info$paired)
  res
}

## name of a test as shown in the app and the report
test_label <- function(test = "limma", paired = FALSE) {
  test <- or_default(test, "limma")
  if (isTRUE(paired)) {
    c(limma = "limma, matched samples", welch = "paired t-test", wilcoxon = "Wilcoxon signed-rank test")[[test]]
  } else {
    c(limma = "limma", welch = "Welch t-test", wilcoxon = "Wilcoxon rank-sum test")[[test]]
  }
}
