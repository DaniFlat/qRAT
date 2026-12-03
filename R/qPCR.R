#' read qPCR data with HTqPCR and calculate with ddCt packages

# keeps data.table semantics for `[` inside the namespace (qRAT imports only single functions of data.table)
.datatable.aware <- TRUE


## input helper: file path or data.frame
read_qPCR_input <- function(fname, ...) {
  if (!is.data.frame(fname)) {
    return(fread(fname, header = TRUE, ...))
  }
  dt.raw <- as.data.table(fname)
  # factors to character, missing strings to ""
  for (cc in colnames(dt.raw)) {
    dcc <- dt.raw[[cc]]
    if (is.factor(dcc)) dcc <- as.character(dcc)
    if (is.character(dcc)) {
      dcc[is.na(dcc)] <- ""
      set(dt.raw, j = cc, value = dcc)
    }
  }
  dt.raw
}


## build the analysis objects from the filtered Cq table
##   fname:    data.frame (or path of a tab/comma separated file) with the columns Sample, Gene, Ct and,
##             for single plates, rp.num (replicate number)
##   na.value: Cq values above this limit count as not detected (NA)
##   renumber_replicates: TRUE for several plates - replicates are numbered per Sample/Gene over all plates
## Returns list(data.ht = ExpressionSet (Cq matrix) for the limma statistics, data.ddct = InputFrame for the ddCt package,
##              design_issues = character vector describing an unbalanced plate design, empty if none)
read.qPCRtable <- function(fname, na.value = 40, renumber_replicates = FALSE, ...) {
  if (missing(fname)) stop("No input fname specified")
  dt.raw <- read_qPCR_input(fname, ...)
  for (cc in colnames(dt.raw)) {
    dcc <- dt.raw[[cc]]
    if (is.character(dcc)) {
      dcc[is.na(dcc)] <- "NA"
      set(dt.raw, j = cc, value = dcc)
    }
  }

  if (renumber_replicates) {
    dt.raw$rp.num <- ave(dt.raw$Sample, paste(dt.raw$Sample, dt.raw$Gene), FUN = seq_along)
  }

  ## samples and genes
  cnames <- colnames(dt.raw)
  if (!any(grepl("^Sample$", cnames))) {
    dt.raw$Sample <- apply(dt.raw[, grep("^ds[.]", cnames), with = FALSE], 1, paste, collapse = "@")
  }
  dt.raw$lb.Sample <- paste(dt.raw$Sample, dt.raw$rp.num, sep = "@")

  ## plate design: the same number of replicates and the same genes for every sample
  uneven <- function(x) { tbs <- table(x); length(tbs) > 0 && min(tbs) != max(tbs) }
  design_issues <- c(
    if (uneven(dt.raw$rp.num)) "The number of replicates is not the same for all samples.",
    if (uneven(dt.raw$lb.Sample)) "Not all samples have the same list of genes.",
    if (uneven(dt.raw$Gene)) "Not every gene was measured in all samples."
  )

  ## Cq values: decimal comma, "Undetermined"/"No Ct", upper limit
  xct <- gsub(",", ".", dt.raw$Ct, fixed = TRUE)
  xct <- gsub("(Undetermined)|(No Ct)", "60", xct, ignore.case = TRUE)
  xct <- as.numeric(xct)
  xct[xct > na.value] <- NA
  dt.raw$Ct <- xct

  Genes <- unique(dt.raw$Gene)
  dt.raw$Gene <- factor(dt.raw$Gene, levels = Genes)
  dx <- dcast(dt.raw, Gene ~ lb.Sample, value.var = "Ct")
  X <- as.matrix(dx[, -1])
  nspots <- nrow(X)
  nSamples <- ncol(X)

  # column names are "<sample>@<replicate>"; sample names may contain "@" themselves
  split_label <- function(x) strsplit(x, split = "@", fixed = TRUE)[[1]]
  Samples <- sapply(colnames(X), function(x) paste(rev(rev(split_label(x))[-1]), collapse = "@"))
  reps <- sapply(colnames(X), function(x) rev(split_label(x))[1])

  ## Cq matrix (genes x sample replicates) with the sample of every column, as Biobase ExpressionSet
  pdata <- data.frame(Sample = Samples, rep = reps, row.names = as.character(seq_len(nSamples)))
  dimnames(X) <- list(as.character(Genes), rownames(pdata))
  htset <- Biobase::ExpressionSet(assayData = X, phenoData = AnnotatedDataFrame(pdata))

  ## InputFrame object (ddCt)
  coreData <- data.frame(matrix(nrow = nrow(dt.raw), ncol = 4))
  colnames(coreData) <- c("Sample", "Detector", "Ct", "Platename")
  ddset <- new("InputFrame")
  ddset@coreData <- coreData
  ddset@coreData$Sample <- dt.raw$Sample
  ddset@coreData$Ct <- dt.raw$Ct
  ddset@coreData$Detector <- dt.raw$Gene
  ddset@coreData$Platename <- rep(1, nrow(dt.raw))
  ddset@files <- if (is.character(fname)) fname else "in-memory"

  list(data.ht = htset, data.ddct = ddset, design_issues = design_issues)
}

## several plates: same objects, replicates numbered over all plates
## an unbalanced design is normal here (samples are spread over the plates); design_issues is not reported
read.qPCRtableMulti <- function(fname, na.value = 40, ...) {
  read.qPCRtable(fname, na.value = na.value, renumber_replicates = TRUE, ...)
}


## replicate SD rule of the filter (user guide, "Filter Rules"): while the SD of the technical replicates exceeds
## max_sd, the value furthest from their mean is removed; min_n are kept (of two values neither is the outlier)
## Returns x with the removed values set to NA
filter_replicates_sd <- function(x, max_sd, min_n = 2) {
  y <- x
  repeat {
    ok <- which(!is.na(y))
    if (length(ok) <= min_n || sd(y[ok]) <= max_sd) break
    y[ok[which.max(abs(y[ok] - mean(y[ok])))]] <- NA
  }
  y
}

## biological grouping (user guide, "Biological Replicates and Grouping"): the technical replicates of each
## biological sample are averaged, so mean, SD/SEM and the statistics are based on the biological replicates
##   d: columns Sample (group name), BioSample (original sample name), Gene, Ct and Well
aggregate_biological <- function(d) {
  d %>%
    dplyr::filter(!is.na(Ct)) %>%
    dplyr::group_by(Sample, BioSample, Gene) %>%
    dplyr::summarise(Well = dplyr::first(Well), Ct = mean(Ct), .groups = "drop") %>%
    dplyr::group_by(Sample, Gene) %>%
    dplyr::mutate(rp.num = as.character(dplyr::row_number())) %>%
    dplyr::ungroup() %>%
    as.data.frame()
}


## significance symbols for adjusted p-values, shared by the statistics table and the plots:
## ns (> 0.05), * (<= 0.05), ** (<= 0.01), *** (<= 0.001), **** (<= 0.0001); NA -> ""
signif_symbol <- function(p) {
  out <- as.character(cut(p, breaks = c(-Inf, 0.0001, 0.001, 0.01, 0.05, Inf),
                          labels = c("****", "***", "**", "*", "ns"), right = TRUE))
  out[is.na(out)] <- ""
  out
}



####
# Quality filter of the wells (user guide, "Filtering and Quality")
####

## one filter for all wells; the rules are applied in this order, every well gets the first reason that
## applies (NA = the well is used):
##   1. "No Cq value"                   the file has no value for the well
##   2. "Excluded manually"             the well was excluded by hand
##   3. "Cq outside a-b"                rule "Cq range" (cq_range = c(a, b); NULL = rule off)
##   4. "Cq above 40"                   a value above not_detected counts as not detected, also without rule 3
##   5. "Replicate variability"         rule "Replicate SD" (max_sd; NULL = rule off), filter_replicates_sd()
##   6. "Fewer than n valid replicates" rule "Minimum valid replicates" (min_valid): a group of replicates with
##                                      fewer valid wells gets no value; n is at most the number of wells measured
##   d:        one row per well with the columns in `by` and Ct
##   by:       columns that define a group of technical replicates
##   excluded: TRUE for the wells excluded by hand
## Returns d as data.frame with Ct = NA for the wells that are not used and three more columns: Cq (value in the
## file), Reason, and sd_above_limit (TRUE for the wells of a group whose replicates differ by more than max_sd)
filter_wells <- function(d, by = c("Sample", "Gene"), cq_range = NULL, max_sd = NULL,
                         excluded = rep(FALSE, nrow(d)), min_valid = 1, not_detected = 40) {
  d <- as.data.frame(d, stringsAsFactors = FALSE)
  cq <- as.numeric(d$Ct)
  reason <- rep(NA_character_, nrow(d))
  reason[is.na(cq)] <- "No Cq value"
  reason[is.na(reason) & excluded] <- "Excluded manually"
  if (!is.null(cq_range)) {
    reason[is.na(reason) & (cq < cq_range[1] | cq > cq_range[2])] <- paste0("Cq outside ", cq_range[1], "-", cq_range[2])
  }
  reason[is.na(reason) & cq > not_detected] <- paste("Cq above", not_detected)
  ct <- ifelse(is.na(reason), cq, NA_real_)
  above <- rep(FALSE, nrow(d))
  min_valid <- max(1, as.integer(min_valid), na.rm = TRUE)
  groups <- split(seq_len(nrow(d)), do.call(paste, c(lapply(d[by], as.character), sep = "\r")))
  for (rows in groups) {
    if (!is.null(max_sd)) {
      kept <- filter_replicates_sd(ct[rows], max_sd)
      reason[rows][is.na(kept) & !is.na(ct[rows])] <- "Replicate variability"
      ct[rows] <- kept
      left <- kept[!is.na(kept)]
      if (length(left) >= 2 && stats::sd(left) > max_sd) above[rows[!is.na(kept)]] <- TRUE
    }
    valid <- !is.na(ct[rows])
    if (any(valid) && sum(valid) < min(min_valid, length(rows))) {
      reason[rows[valid]] <- paste0("Fewer than ", min_valid, " valid replicates")
      ct[rows] <- NA_real_
      above[rows] <- FALSE
    }
  }
  d$Cq <- cq
  d$Ct <- ct
  d$Reason <- reason
  d$sd_above_limit <- above
  d
}

## status of every group of technical replicates after the filter (table and heatmap "Replicate Overview")
##   checked: result of filter_wells();  by: as in filter_wells()
## Returns one row per group: the columns in `by`, Wells (measured), Valid (used), Mean and SD of the Cq
## values used, and Status:
##   "OK"              at least two valid replicates within the SD limit (or the only well of the design)
##   "SD above limit"  the valid replicates differ by more than the limit and were kept
##   "Single value"    one valid replicate left of several wells
##   "Not detected"    no well of the group has a Cq value (none in the file, or above the limit of detection)
##   "No value"        all wells were removed by the filter
replicate_status_levels <- c("OK", "SD above limit", "Single value", "Not detected", "No value")
replicate_overview <- function(checked, by = c("Sample", "Gene")) {
  checked <- as.data.frame(checked, stringsAsFactors = FALSE)
  if (nrow(checked) == 0) {
    return(data.frame(checked[by], Wells = integer(0), Valid = integer(0), Mean = numeric(0), SD = numeric(0),
                      Status = factor(character(0), levels = replicate_status_levels)))
  }
  key <- do.call(paste, c(lapply(checked[by], as.character), sep = "\r"))
  first <- !duplicated(key)
  rows <- split(seq_len(nrow(checked)), factor(key, levels = key[first]))
  out <- checked[first, by, drop = FALSE]
  rownames(out) <- NULL
  per_group <- function(f, type) vapply(rows, f, type, USE.NAMES = FALSE)
  out$Wells <- per_group(length, integer(1))
  out$Valid <- per_group(function(r) sum(!is.na(checked$Ct[r])), integer(1))
  out$Mean <- per_group(function(r) if (any(!is.na(checked$Ct[r]))) mean(checked$Ct[r], na.rm = TRUE) else NA_real_, numeric(1))
  out$SD <- per_group(function(r) { v <- checked$Ct[r][!is.na(checked$Ct[r])]; if (length(v) >= 2) stats::sd(v) else NA_real_ }, numeric(1))
  above <- per_group(function(r) any(checked$sd_above_limit[r]), logical(1))
  no_cq <- per_group(function(r) all(is.na(checked$Cq[r]) | grepl("^Cq above", checked$Reason[r])), logical(1))
  status <- ifelse(out$Valid == 0, ifelse(no_cq, "Not detected", "No value"),
                   ifelse(above, "SD above limit", ifelse(out$Valid == 1 & out$Wells > 1, "Single value", "OK")))
  out$Status <- factor(status, levels = replicate_status_levels)
  out
}
