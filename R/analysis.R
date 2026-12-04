#' @name qRAT - qPCR Relative Expression Analysis Tool
#' @title Calculations shared by the single- and multi-plate workflow
#' @author Daniel Flatschacher

# the functions in this file take data and return data; server.R connects them to the inputs


## data for one of the four result plots
##   table:      dCq table (kind "absolute") or ddCq table (kind "relative") from ddct_tables()
##   samples, genes: selection of the pickers
##   data_pick:  "RQ" | "dCq" | "-dCq" (absolute) or "Fold Change" | "ddCt" (relative)
##   error_type: "sd" (spread of the replicates) or "sem" (uncertainty of the mean)
##   asymmetric: RQ and fold change get error bars from 2^-(q + e) to 2^-(q - e) instead of value +/- error
## returns list(plot_df with err_low and err_high, col_val = value column, err_col = error column, ylab)
plot_data <- function(table, kind = c("absolute", "relative"), samples, genes, data_pick, error_type = "sd",
                      asymmetric = FALSE) {
  kind <- match.arg(kind)
  df <- table %>%
    mutate(Sample = as.character(Sample)) %>%
    filter(Sample %in% samples, Gene %in% genes)

  if (kind == "absolute") {
    if (data_pick == "RQ") {
      col_val <- "expr"; col_sd <- "expr.sd"; ylab <- "Relative Quantity (2^-dCq)"
    } else if (data_pick == "dCq") {
      col_val <- "dCt"; col_sd <- "dCt.sd"; ylab <- "Delta Cq"
    } else {
      df$negdCq <- -as.numeric(df$dCt)
      col_val <- "negdCq"; col_sd <- "dCt.sd"; ylab <- "-Delta Cq"
    }
  } else {
    if (data_pick == "Fold Change") {
      col_val <- "FC"; col_sd <- "FC.sd"; ylab <- "Fold Change (2^-ddCq)"
    } else {
      col_val <- "ddCt"; col_sd <- "ddCt.sd"; ylab <- "Delta Delta Cq"
    }
  }
  df[[col_val]] <- as.numeric(df[[col_val]])
  df[[col_sd]] <- as.numeric(df[[col_sd]])

  err_col <- if (identical(error_type, "sem")) sub("[.]sd$", ".sem", col_sd) else col_sd
  df[[err_col]] <- as.numeric(df[[err_col]])
  df$err_low <- df[[col_val]] - df[[err_col]]
  df$err_high <- df[[col_val]] + df[[err_col]]
  if (isTRUE(asymmetric) && data_pick %in% c("RQ", "Fold Change")) {
    q_col <- if (kind == "absolute") "dCt" else "ddCt"
    q <- as.numeric(df[[q_col]])
    e <- as.numeric(df[[paste0(q_col, if (identical(error_type, "sem")) ".sem" else ".sd")]])
    df$err_low <- 2^-(q + e)
    df$err_high <- 2^-(q - e)
  }
  list(plot_df = df, col_val = col_val, err_col = err_col, ylab = ylab)
}


## number as shown in tables and tooltips: `digits` decimals, below 1 `digits` significant digits
## (a relative quantity of 0.00096 is then not shown as 0)
display_number <- function(x, digits = 3) {
  x <- as.numeric(x)
  ifelse(!is.na(x) & abs(x) < 1, signif(x, digits), round(x, digits))
}

## result table as shown in the app: two decimals; RQ and fold change with their errors keep three significant
## digits below 1, the SD and SEM of dCq and ddCq two significant digits below 0.1 (an SEM of 0.004 is not 0)
display_numbers <- function(df, ratios = c("expr", "expr.sd", "expr.sem", "FC", "FC.sd", "FC.sem"),
                            errors = c("dCt.sd", "dCt.sem", "ddCt.sd", "ddCt.sem")) {
  df %>%
    mutate(across(where(is.numeric) & !any_of(c(ratios, errors)), ~ round(.x, 2))) %>%
    mutate(across(any_of(ratios), ~ ifelse(!is.na(.x) & abs(.x) < 1, signif(.x, 3), round(.x, 2)))) %>%
    mutate(across(any_of(errors), ~ ifelse(!is.na(.x) & abs(.x) < 0.1, signif(.x, 2), round(.x, 2))))
}


## p-value adjustment: choice in the UI ("BH", "Holm", "Bonferroni") -> method name of limma, default BH
limma_adjust_method <- function(choice) {
  if (identical(choice, "Holm")) "holm" else if (identical(choice, "Bonferroni")) "bonferroni" else "BH"
}


## significance column of the statistics tables: the symbols of the plots; a row without a p-value (the gene has
## no valid value in one of the samples) says so instead of staying empty
signif_column <- function(p.value, adj.p.value) {
  ifelse(is.na(p.value), "not tested", signif_symbol(adj.p.value))
}

## statistics table as shown in the app (same significance symbols as in the plots)
## the column with the test statistic is named after the test: t (limma, t-tests), W or V (Wilcoxon tests)
limma_display <- function(dt) {
  limma_values(dt) %>%
    mutate(across(c("p.value", "adj.p.value"), label_pvalue(accuracy = 0.0001))) %>%
    mutate(across(where(is.numeric), ~ display_number(.x, 4)))
}

## the same table with the numbers as calculated (csv files of the ZIP download)
limma_values <- function(dt) {
  out <- dt %>%
    mutate(Comparison = paste(group1, "vs", group2)) %>%
    select(Comparison, genes, FC, t.test, p.value, adj.p.value) %>%
    rename(Gene = genes, `Fold Change` = FC) %>%
    mutate(significance = signif_column(p.value, adj.p.value))
  names(out)[names(out) == "t.test"] <- attr(dt, "statistic") %||% "t"
  out
}

## global test as shown in the app; statistic = "F" or "H" (see global_test() in quantification.R)
global_display <- function(tab, statistic = "F") {
  global_values(tab, statistic) %>%
    mutate(across(c("p.value", "adj.p.value"), label_pvalue(accuracy = 0.0001))) %>%
    mutate(across(where(is.numeric), ~ round(.x, 3)))
}

## the same table with the numbers as calculated (csv files of the ZIP download)
global_values <- function(tab, statistic = "F") {
  out <- tab %>% mutate(significance = signif_column(p.value, adj.p.value))
  names(out)[names(out) == "Statistic"] <- statistic
  out
}


## replace sample names by their group name (biological replicates)
##   groups: list of list(name, samples) as saved by the grouping dialog
## the original sample name is kept in BioSample; samples without a group keep their name
apply_grouping <- function(data, groups) {
  data$BioSample <- as.character(data$Sample)
  new_names <- as.character(data$Sample)
  for (g in groups) {
    if (!is.null(g$name) && nzchar(g$name) && !is.null(g$samples)) {
      new_names[new_names %in% g$samples] <- g$name
    }
  }
  data$Sample <- trimws(new_names)
  data[nzchar(data$Sample), , drop = FALSE]
}


## reference genes suggested after an upload: names that look like common housekeeping genes,
## otherwise the last gene of the file
suggest_reference_genes <- function(genes) {
  refs <- grep("^(ACT|UBQ|REF|RF|BACTIN|ACTIN|GAPDH|TUB|TUBULIN).*", genes, ignore.case = TRUE)
  if (length(refs) == 0) genes[length(genes)] else genes[refs]
}


## MIQE check: the groups of technical replicates with fewer than 2 valid wells
##   overview: result of replicate_overview() (one row per sample and gene, per plate for several plates)
## Groups that the filter left without a value belong to them: a count of the wells that are still valid
## would not find them.
low_replicates <- function(overview) {
  low <- as.data.frame(overview)[overview$Valid < 2, , drop = FALSE]
  low$Status <- as.character(low$Status)
  low[c("Mean", "SD")] <- NULL
  rownames(low) <- NULL
  low
}


## mean Cq per sample (rows) and candidate gene (columns) for the reference gene finder
candidate_matrix <- function(data, candidates) {
  wide <- data %>%
    filter(Gene %in% candidates) %>%
    group_by(Sample, Gene) %>%
    summarise(Ct = mean(Ct, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = Gene, values_from = Ct)
  mat <- as.matrix(wide[, -1])
  rownames(mat) <- wide$Sample
  mat
}


## geNorm (Vandesompele et al. 2002, implemented in ctrlGene)
##   ct_matrix: rows = samples, columns = candidate genes (mean Cq per sample)
## returns Gene, M (stability value, lower = more stable), Rank (the most stable pair shares rank 1)
run_genorm_logic <- function(ct_matrix) {
  # geNorm compares the genes pairwise over all samples and therefore needs complete samples
  ct_matrix <- ct_matrix[stats::complete.cases(ct_matrix), , drop = FALSE]
  validate(
    need(ncol(ct_matrix) >= 2, "geNorm needs at least two candidate genes."),
    need(nrow(ct_matrix) >= 2, "geNorm needs at least two samples with values for all candidate genes.")
  )
  res <- ctrlGene::geNorm(ct_matrix, ctVal = TRUE)
  # ctrlGene lists the genes excluded step by step (least stable first) and the most stable pair ("A-B") last;
  # the pair is taken from the column names so that gene names containing "-" are no problem
  singles <- as.character(res$Genes[-nrow(res)])
  pair <- setdiff(colnames(ct_matrix), singles)
  # M shown for every gene is its own M (Vandesompele et al. 2002: mean standard deviation of its log2 ratios
  # with the other genes) in the set from which it was excluded; ctrlGene's Avg.M is the mean M of that whole
  # set and is lower. The two genes left share the M of their pair.
  own_m <- function(gene, set) mean(vapply(setdiff(set, gene), function(h) stats::sd(ct_matrix[, gene] - ct_matrix[, h]), numeric(1)))
  remaining <- colnames(ct_matrix)
  m_singles <- numeric(length(singles))
  for (i in seq_along(singles)) {
    m_singles[i] <- own_m(singles[i], remaining)
    remaining <- setdiff(remaining, singles[i])
  }
  m_pair <- own_m(pair[1], pair)
  data.frame(
    Gene = c(pair, rev(singles)),
    M = c(rep(m_pair, length(pair)), rev(m_singles)),
    Rank = c(rep(1L, length(pair)), seq_along(singles) + 1L)
  )
}


## BestKeeper (Pfaffl et al. 2004): descriptive statistics of the Cq values of every candidate gene and
## its correlation with the BestKeeper index (geometric mean Cq of all candidates per sample)
##   ct_matrix: rows = samples, columns = candidate genes (mean Cq per sample)
## returns Gene, SD (mean absolute deviation of the Cq values, "SD [+/- CP]" in BestKeeper; lower = more
## stable, above 1 unstable), CV (% of the mean Cq), r (Pearson correlation with the index), Rank (by SD)
## calculated here: ctrlGene::bestKeeper() stops with an error for matrix input
run_bestkeeper <- function(ct_matrix) {
  ct_matrix <- ct_matrix[stats::complete.cases(ct_matrix), , drop = FALSE]
  validate(
    need(ncol(ct_matrix) >= 2, "BestKeeper needs at least two candidate genes."),
    need(nrow(ct_matrix) >= 3, "BestKeeper needs at least three samples with values for all candidate genes.")
  )
  index <- exp(rowMeans(log(ct_matrix)))
  avg <- colMeans(ct_matrix)
  sd_cp <- colMeans(abs(sweep(ct_matrix, 2, avg)))
  r <- apply(ct_matrix, 2, function(x) if (stats::sd(x) == 0) NA_real_ else stats::cor(x, index))
  res <- data.frame(Gene = colnames(ct_matrix), SD = unname(sd_cp), CV = unname(100 * sd_cp / avg), r = unname(r))
  res <- res[order(res$SD), ]
  res$Rank <- rank(res$SD, ties.method = "min")
  rownames(res) <- NULL
  res
}


## reference gene ranking with the chosen method ("geNorm", "NormFinder" or "BestKeeper"); groups: see run_normfinder()
stability_ranking <- function(ct_matrix, method = "geNorm", groups = NULL) {
  if (identical(method, "NormFinder")) return(run_normfinder(ct_matrix, groups))
  if (identical(method, "BestKeeper")) run_bestkeeper(ct_matrix) else run_genorm_logic(ct_matrix)
}


## efficiency-corrected Cq values: every Cq is multiplied by log2(E), E = 1 + efficiency/100
##   efficiency_percent: named vector gene -> amplification efficiency in % (100 = doubling per cycle);
##                       genes that are not named keep 100 %
##   na.value:           Cq values above this limit count as not detected (set to NA before the correction,
##                       corrected values are not on the cycle scale)
## dCq and ddCq calculated from these values with base 2 are efficiency-corrected:
##   2^-(Cq_t*log2(E_t) - Cq_r*log2(E_r)) = E_t^-Cq_t / E_r^-Cq_r   (Pfaffl 2001)
apply_efficiency <- function(data, efficiency_percent, na.value = 40) {
  data$Ct[!is.na(data$Ct) & data$Ct > na.value] <- NA
  factor <- log2(1 + efficiency_percent / 100)
  idx <- match(as.character(data$Gene), names(factor))
  data$Ct <- ifelse(is.na(idx), data$Ct, data$Ct * unname(factor)[idx])
  data
}


## inter-plate calibration: offset of every plate, estimated from the calibrator sample (IPC)
##   ipc: Cq values of the calibrator (PlateNumber, Gene, Ct)
## model: mean Cq (gene, plate) = gene level + plate offset, the offsets of all plates summing to zero
## returns PlateNumber, Plate_IPC_Mean (mean calibrator Cq on the plate), Mean (offset to subtract) and
## Genes (calibrator genes on the plate); plates that share no calibrator gene with the others are left out
ipc_offsets <- function(ipc) {
  cells <- as.data.frame(ipc) %>%
    filter(!is.na(Ct)) %>%
    group_by(PlateNumber, Gene) %>%
    summarise(m = mean(Ct), .groups = "drop")
  plate_means <- cells %>% group_by(PlateNumber) %>% summarise(Plate_IPC_Mean = mean(m), Genes = n(), .groups = "drop")
  plates <- sort(unique(cells$PlateNumber))
  if (length(plates) < 2) return(mutate(plate_means, Mean = 0)[, c("PlateNumber", "Plate_IPC_Mean", "Mean", "Genes")])

  # only genes measured on at least two plates say something about the difference between plates
  shared <- cells %>% group_by(Gene) %>% filter(n() >= 2) %>% ungroup()
  shared_plates <- sort(unique(shared$PlateNumber))
  if (length(shared_plates) < 2) return(plate_means[0, ] %>% mutate(Mean = numeric(0)) %>% select(PlateNumber, Plate_IPC_Mean, Mean, Genes))
  shared$plate <- factor(shared$PlateNumber, levels = shared_plates)
  stats::contrasts(shared$plate) <- stats::contr.sum(length(shared_plates))
  fit <- if (length(unique(shared$Gene)) > 1) stats::lm(m ~ Gene + plate, data = shared) else stats::lm(m ~ plate, data = shared)
  effects <- stats::coef(fit)[grepl("^plate", names(stats::coef(fit)))]
  offsets <- c(effects, -sum(effects))                  # sum-to-zero coding: the last plate is minus the sum
  estimated <- data.frame(PlateNumber = shared_plates, Mean = unname(offsets))
  estimated <- estimated[!is.na(estimated$Mean), ]      # plates not connected to the others via a common gene
  inner_join(plate_means, estimated, by = "PlateNumber")[, c("PlateNumber", "Plate_IPC_Mean", "Mean", "Genes")]
}

## filter reasons within a sentence: lower case, but "Cq" stays "Cq"
reason_words <- function(x) gsub("\\bcq\\b", "Cq", tolower(x), perl = TRUE)

## calibration factors as shown in the app and in the report (the same column names in both)
calibration_factor_table <- function(offsets) {
  as.data.frame(offsets) %>%
    rename(Plate = PlateNumber, `IPC Mean Cq` = Plate_IPC_Mean, `Calibration Factor` = Mean)
}

## values behind a result plot as table: one row per bar with the value, the error and the ends of the error bar
##   d: result of plot_data(); with d$box (box_summary(), plot type "Box Plot") also median, quartiles and whiskers
##      of the boxes, which are drawn without error bar
## column names as in the tables of the app (RQ, dCq, ddCq, FC)
plot_values <- function(d) {
  df <- as.data.frame(d$plot_df)
  friendly <- function(x) sub("^ddCt", "ddCq", sub("^dCt", "dCq", sub("^expr", "RQ", sub("^negdCq$", "minus_dCq", x))))
  out <- data.frame(Sample = as.character(df$Sample), Gene = as.character(df$Gene), stringsAsFactors = FALSE)
  out[[friendly(d$col_val)]] <- df[[d$col_val]]
  out[[friendly(d$err_col)]] <- df[[d$err_col]]
  out$error_bar_low <- df$err_low
  out$error_bar_high <- df$err_high
  # an error bar of length zero (the ddCq calibrator) is not drawn, so it is not exported either (as in render_qPCR_plot)
  no_spread <- !is.na(out$error_bar_low) & !is.na(out$error_bar_high) &
    out$error_bar_high - out$error_bar_low <= 1e-12 * pmax(abs(df[[d$col_val]]), 1, na.rm = TRUE)
  out$error_bar_low[no_spread] <- NA
  out$error_bar_high[no_spread] <- NA
  if (!is.null(df$n)) out$n <- df$n
  if (!is.null(d$box)) {
    i <- match(paste(out$Sample, out$Gene, sep = "\r"), paste(d$box$Sample, d$box$Gene, sep = "\r"))
    for (column in c("whisker_low", "q1", "median", "q3", "whisker_high")) out[[column]] <- d$box[[column]][i]
    out$error_bar_low[!is.na(out$q1)] <- NA
    out$error_bar_high[!is.na(out$q1)] <- NA
  }
  out
}


####
# Amplification efficiency from a dilution series (standard curve)
####

## table pasted into the efficiency dialog -> quantity and Cq of every well
##   text: one dilution step per line; first column the amount or dilution (25, 0.1, 1:10, 1/10, 1e-2),
##         then the Cq value(s). Columns separated by tab, semicolon or blanks (then a decimal comma is
##         allowed), otherwise by comma; lines without numbers (a header) are skipped
## returns data.frame(quantity, cq), one row per Cq value
parse_dilution_series <- function(text) {
  lines <- trimws(unlist(strsplit(as.character(text %||% ""), "\r?\n")))
  lines <- lines[nzchar(lines)]
  amount <- function(x) {
    x <- gsub(",", ".", trimws(x), fixed = TRUE)
    parts <- suppressWarnings(as.numeric(strsplit(x, "[:/]")[[1]]))
    if (length(parts) == 2) parts[1] / parts[2] else if (length(parts) == 1) parts else NA_real_
  }
  rows <- lapply(lines, function(line) {
    sep <- if (grepl("\t", line)) "\t" else if (grepl(";", line)) ";" else if (grepl("[[:space:]]", line)) "[[:space:]]+" else ","
    cells <- strsplit(line, sep)[[1]]
    cells <- cells[nzchar(trimws(cells))]
    if (length(cells) < 2) return(NULL)
    q <- amount(cells[1])
    cq <- as_number(cells[-1])
    cq <- cq[!is.na(cq)]
    if (is.na(q) || q <= 0 || length(cq) == 0) return(NULL)
    data.frame(quantity = q, cq = cq)
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (length(rows) == 0) return(data.frame(quantity = numeric(0), cq = numeric(0)))
  do.call(rbind, rows)
}

## standard curve: linear regression  Cq = intercept + slope * log10(quantity)
##   E = 10^(-1/slope) is the amplification factor per cycle (2 = doubling), efficiency = (E - 1) * 100 %;
##   a slope of -3.32 corresponds to 100 %
## returns list(slope, intercept, r2, E, efficiency, n = wells, levels = dilution steps, range = log10 span
## of the quantities, notes = remarks on the quality of the curve), or list(error = text)
standard_curve <- function(quantity, cq) {
  ok <- !is.na(quantity) & !is.na(cq) & quantity > 0
  x <- log10(quantity[ok]); y <- cq[ok]
  levels <- length(unique(signif(x, 8)))
  if (levels < 3) return(list(error = "A standard curve needs at least 3 dilution steps with a Cq value."))
  fit <- stats::lm(y ~ x)
  slope <- unname(stats::coef(fit)[2])
  if (!is.finite(slope) || slope >= 0) return(list(error = "The Cq values do not rise with the dilution: check the order of the columns (amount first, then Cq)."))
  E <- 10^(-1 / slope)
  r2 <- stats::cor(x, y)^2                                    # = R² of the regression with one predictor
  efficiency <- (E - 1) * 100
  range <- diff(range(x))
  notes <- c(
    if (efficiency < 90 || efficiency > 110) "Efficiency outside 90-110 %: check the primer design, the dilutions and for inhibition before using it.",
    if (r2 < 0.98) "R² below 0.98: the points scatter around the line (pipetting, or the lowest amounts are not measured reliably).",
    if (range < 3) "The dilutions cover less than 3 orders of magnitude; the slope is estimated more reliably over a wider range.",
    if (levels < 5) "Fewer than 5 dilution steps."
  )
  list(slope = slope, intercept = unname(stats::coef(fit)[1]), r2 = r2, E = E, efficiency = efficiency,
       n = length(x), levels = levels, range = range, notes = notes)
}


####
# NormFinder
####

## NormFinder (Andersen, Jensen & Orntoft 2004): model-based stability value of every candidate gene
##   ct_matrix: rows = samples, columns = candidate genes (mean Cq per sample; the sign does not matter)
##   groups:    group of every sample (row), or NULL. With groups: variation within the groups combined with
##              the difference between the groups; without: SD of the gene after removing the sample effect
## model: y(gene, sample) = gene level in the group + amount of the sample + error (variance per gene and group)
## calculation as in the R script of the authors (r.NormOldStab5, functions MakeStab and MakeStabOne)
## returns Gene, Stability (lower = more stable), Rank; attribute "grouped" says which variant was used
run_normfinder <- function(ct_matrix, groups = NULL) {
  complete <- stats::complete.cases(ct_matrix)
  x <- t(ct_matrix[complete, , drop = FALSE])                 # genes x samples
  if (!is.null(groups)) groups <- as.character(groups)[complete]
  k <- nrow(x)
  grouped <- !is.null(groups) && length(unique(groups)) > 1
  validate(
    need(k >= 3, "NormFinder needs at least three candidate genes."),
    need(ncol(x) >= 3, "NormFinder needs at least three samples with values for all candidate genes."),
    if (grouped) need(min(table(groups)) >= 2, "NormFinder with groups needs at least two biological samples with values for all candidate genes in every group.")
  )

  # variance of every gene within one set of samples (z: genes x samples)
  within_variance <- function(z) {
    residual <- z - rowMeans(z) - rep(colMeans(z), each = k) + mean(z)
    a <- rowSums(residual^2) / (ncol(z) - 1)
    v <- (a - sum(a) / (k * (k - 1))) / (1 - 2 / k)
    for (g in which(v < 0)) {
      v[g] <- min(vapply(setdiff(seq_len(k), g), function(h) stats::var(z[g, ] - z[h, ]), numeric(1))) / 4
    }
    v
  }

  if (!grouped) {
    stability <- sqrt(within_variance(x))
  } else {
    levels <- unique(groups)
    m <- length(levels)
    size <- vapply(levels, function(g) sum(groups == g), numeric(1))
    variance <- vapply(levels, function(g) within_variance(x[, groups == g, drop = FALSE]), numeric(k))   # genes x groups
    means <- vapply(levels, function(g) rowMeans(x[, groups == g, drop = FALSE]), numeric(k))
    difference <- means - rowMeans(means) - rep(colMeans(means), each = k) + mean(means)
    var_mean <- sweep(variance, 2, size, "/")
    gamma <- max(sum(difference^2) / ((m - 1) * (k - 1)) - sum(var_mean) / (k * m), 0)
    weight <- ifelse(gamma + var_mean > 0, gamma / (gamma + var_mean), 0)
    stability <- rowMeans(abs(difference * weight) + sqrt(var_mean + var_mean * weight))
  }
  res <- data.frame(Gene = rownames(x), Stability = unname(stability), stringsAsFactors = FALSE)
  res <- res[order(res$Stability), ]
  res$Rank <- rank(res$Stability, ties.method = "min")
  rownames(res) <- NULL
  attr(res, "grouped") <- grouped
  res
}

## samples and their groups for NormFinder: with grouped samples every biological sample is a row and the
## group names are the groups; otherwise the samples are the rows and there are no groups
##   data: Cq table (Sample, Gene, Ct; BioSample if the samples are grouped)
## returns list(matrix, groups)
normfinder_input <- function(data, candidates) {
  data <- as.data.frame(data)
  if (!"BioSample" %in% names(data)) return(list(matrix = candidate_matrix(data, candidates), groups = NULL))
  group_of <- data$Sample[match(unique(data$BioSample), data$BioSample)]
  names(group_of) <- unique(data$BioSample)
  data$Sample <- data$BioSample
  mat <- candidate_matrix(data, candidates)
  list(matrix = mat, groups = unname(group_of[rownames(mat)]))
}


####
# Quality view over all samples and target genes: heatmap and PCA
####

## expression matrix for heatmap and PCA: -dCq (log2 expression relative to the reference genes), rows =
## target genes, columns = biological replicates if the samples are grouped, otherwise samples (mean of the
## technical replicates, which are not matched across the genes)
##   units, basis: from quantify()
## returns list(matrix, group = sample (group) of every column, level = what a column is) or NULL
expression_matrix <- function(units, basis = "technical") {
  if (is.null(units) || nrow(units) == 0) return(NULL)
  biological <- identical(basis, "biological")
  column <- if (biological) paste(units$Sample, units$unit, sep = "\r") else as.character(units$Sample)
  columns <- unique(column)
  genes <- unique(as.character(units$Gene))
  value <- tapply(-units$dCq, list(factor(units$Gene, genes), factor(column, columns)), mean)
  group <- as.character(units$Sample[match(columns, column)])
  label <- if (biological) as.character(units$unit[match(columns, column)]) else columns
  if (anyDuplicated(label)) label <- paste(group, label)
  list(matrix = matrix(as.numeric(value), nrow = length(genes), dimnames = list(genes, label)), group = group,
       level = if (biological) "biological replicate" else "sample")
}

## order of the rows of x by hierarchical clustering (Euclidean distance, average linkage)
## returns list(order, tree = hclust object or NULL); fewer than three rows or rows that share no value
## keep their order
cluster_order <- function(x) {
  keep <- list(order = seq_len(nrow(x)), tree = NULL)
  if (nrow(x) < 3) return(keep)
  d <- stats::dist(x)
  if (anyNA(d)) return(keep)
  tree <- stats::hclust(d, method = "average")
  list(order = tree$order, tree = tree)
}

## principal component analysis of the columns (samples or biological replicates) of an expression matrix
## genes without a value in every column are left out; the genes are centred, not scaled (log2 scale)
## returns list(scores = data.frame(label, group, PC1, PC2), share = % of the variance of PC1 and PC2,
##   loadings = data.frame(Gene, PC1, PC2), genes = number of genes used, dropped = genes left out, note)
expression_pca <- function(em) {
  none <- function(note) list(scores = NULL, note = note)
  if (is.null(em)) return(none("No dCq values yet: choose the reference gene(s) first."))
  m <- em$matrix[stats::complete.cases(em$matrix), , drop = FALSE]
  if (ncol(m) < 3 || nrow(m) < 3) {
    return(none(paste0("A PCA needs at least three ", em$level, "s and three target genes with a value in all of them (here: ",
                       ncol(m), " ", em$level, "(s), ", nrow(m), " gene(s)).")))
  }
  fit <- stats::prcomp(t(m), center = TRUE, scale. = FALSE)
  variance <- fit$sdev^2
  if (sum(variance) <= 0) return(none("All columns have the same values: there is no variation to show."))
  list(scores = data.frame(label = colnames(m), group = em$group, PC1 = unname(fit$x[, 1]), PC2 = unname(fit$x[, 2]), stringsAsFactors = FALSE),
       share = 100 * variance[1:2] / sum(variance),
       loadings = data.frame(Gene = rownames(m), PC1 = unname(fit$rotation[, 1]), PC2 = unname(fit$rotation[, 2]), stringsAsFactors = FALSE),
       genes = nrow(m), dropped = nrow(em$matrix) - nrow(m), level = em$level, note = NULL)
}
