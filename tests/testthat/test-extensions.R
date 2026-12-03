# Standard curve, NormFinder and the tests offered besides limma. Every result is compared with an
# independent calculation (base R functions or the formula written out).

# --- amplification efficiency from a dilution series ---

test_that("standard curve: slope, efficiency and R2 follow E = 10^(-1/slope)", {
  amount <- 10^(0:-4)
  perfect <- standard_curve(amount, 15 + log2(10) * (0:4))          # one doubling per cycle
  expect_equal(perfect$slope, -log2(10))
  expect_equal(perfect$efficiency, 100)
  expect_equal(perfect$E, 2)
  expect_equal(perfect$r2, 1)
  expect_equal(c(perfect$n, perfect$levels, perfect$range), c(5, 5, 4))
  expect_length(perfect$notes, 0)

  low <- standard_curve(amount, 15 + 3.6 * (0:4))                    # slope -3.6
  expect_equal(low$efficiency, (10^(1 / 3.6) - 1) * 100)
  expect_equal(round(low$efficiency, 1), 89.6)
  expect_match(paste(low$notes, collapse = " "), "outside 90-110")

  # replicates and noise: the same as lm()
  set.seed(4)
  q <- rep(c(100, 10, 1, 0.1), each = 3)
  cq <- 20 - 3.4 * log10(q) + rnorm(12, 0, 0.15)
  fit <- stats::lm(cq ~ log10(q))
  res <- standard_curve(q, cq)
  expect_equal(res$slope, unname(stats::coef(fit)[2]))
  expect_equal(res$intercept, unname(stats::coef(fit)[1]))
  expect_equal(res$r2, summary(fit)$r.squared)
  expect_match(paste(res$notes, collapse = " "), "Fewer than 5 dilution steps")

  expect_match(standard_curve(c(1, 10), c(25, 21.7))$error, "at least 3 dilution steps")
  expect_match(standard_curve(c(1, 10, 100), c(20, 23, 26))$error, "do not rise with the dilution")
})

test_that("a pasted dilution series is read with replicates, decimal comma, ratios and a header", {
  tab <- parse_dilution_series("amount\tCq1\tCq2\n100\t18.1\t18.2\n10\t21.5\t21.4\n1\t24.9\t\n")
  expect_equal(tab$quantity, c(100, 100, 10, 10, 1))
  expect_equal(tab$cq, c(18.1, 18.2, 21.5, 21.4, 24.9))
  expect_equal(parse_dilution_series("1;18,1;18,3\n0,1;21,5;21,4")$cq, c(18.1, 18.3, 21.5, 21.4))
  expect_equal(parse_dilution_series("1:10 21.5\n1/100 24.9\n1e-3 28.2")$quantity, c(0.1, 0.01, 0.001))
  expect_equal(parse_dilution_series("10,21.5\n1,24.9")$cq, c(21.5, 24.9))
  expect_equal(nrow(parse_dilution_series("")), 0)
  expect_equal(nrow(parse_dilution_series(NULL)), 0)
  expect_equal(nrow(parse_dilution_series("no numbers here\n0\t20")), 0)      # an amount of 0 has no logarithm
})


# --- NormFinder ---

nf_data <- function() {
  set.seed(1)
  amount <- rnorm(12)                                   # sample effect, shared by all genes
  x <- cbind(A = 20 + amount + rnorm(12, 0, 0.15), B = 22 + amount + rnorm(12, 0, 0.25), C = 25 + amount + rnorm(12, 0, 0.45),
             D = 21 + amount + rnorm(12, 0, 0.25) + rep(c(0, 1.5), each = 6),     # regulated between the groups
             E = 24 + amount + rnorm(12, 0, 0.30))
  rownames(x) <- paste0("s", 1:12)
  list(x = x, groups = rep(c("ctrl", "trt"), each = 6))
}

test_that("NormFinder without groups: SD of every gene after removing the sample effect", {
  d <- nf_data()
  x <- t(d$x); k <- nrow(x); n <- ncol(x)
  # independent: residuals of the additive model gene + sample, then the estimator of Andersen et al. (2004)
  long <- data.frame(y = as.vector(x), gene = factor(rep(rownames(x), n)), sample = factor(rep(colnames(x), each = k)))
  res2 <- tapply(stats::residuals(stats::lm(y ~ gene + sample, data = long))^2, long$gene, sum)[rownames(x)]
  s2 <- res2 / (n - 1)
  expected <- sqrt((s2 - sum(s2) / (k * (k - 1))) / (1 - 2 / k))
  res <- run_normfinder(d$x)
  expect_false(attr(res, "grouped"))
  expect_equal(res$Stability, as.vector(sort(expected)))
  expect_equal(res$Gene, names(sort(expected)))
  expect_equal(res$Rank, 1:5)
  expect_equal(res$Gene[1], "A")                         # the gene with the least noise
  expect_equal(res$Gene[5], "D")                         # without groups the group difference counts as variation
})

test_that("NormFinder with groups: variation within the groups plus the shrunken difference between them", {
  d <- nf_data()
  x <- t(d$x); k <- nrow(x); groups <- d$groups; lv <- unique(groups); m <- length(lv)
  # independent calculation, group by group
  v <- means <- matrix(NA, k, m, dimnames = list(rownames(x), lv))
  for (g in lv) {
    z <- x[, groups == g]
    long <- data.frame(y = as.vector(z), gene = factor(rep(rownames(z), ncol(z))), sample = factor(rep(colnames(z), each = k)))
    a <- tapply(stats::residuals(stats::lm(y ~ gene + sample, data = long))^2, long$gene, sum)[rownames(x)] / (ncol(z) - 1)
    v[, g] <- (a - sum(a) / (k * (k - 1))) / (1 - 2 / k)
    means[, g] <- rowMeans(z)
  }
  expect_true(all(v > 0))                                # no replacement of negative estimates in this example
  d_ig <- means - outer(rowMeans(means), rep(1, m)) - outer(rep(1, k), colMeans(means)) + mean(means)
  vm <- v / 6
  gamma <- max(sum(d_ig^2) / ((m - 1) * (k - 1)) - sum(vm) / (k * m), 0)
  expected <- rowMeans(abs(d_ig * gamma / (gamma + vm)) + sqrt(vm + gamma * vm / (gamma + vm)))

  res <- run_normfinder(d$x, groups)
  expect_true(attr(res, "grouped"))
  expect_equal(res$Stability, unname(sort(expected)))
  expect_equal(res$Gene, names(sort(expected)))
  expect_equal(res$Gene[5], "D")

  # neither the sign of the values, the amount of material per sample nor the order of the samples matters
  shifted <- -d$x + rnorm(12)
  expect_equal(run_normfinder(shifted, groups)$Stability, res$Stability)
  mixed <- sample(12)
  expect_equal(run_normfinder(d$x[mixed, ], groups[mixed]), res)
  # a sample without a value for one candidate is skipped
  incomplete <- rbind(d$x, s13 = c(20, NA, 25, 21, 24))
  expect_equal(run_normfinder(incomplete, c(groups, "trt")), res)
  # one group only = no groups
  expect_equal(run_normfinder(d$x, rep("all", 12))$Stability, run_normfinder(d$x)$Stability)
})

test_that("NormFinder: negative variance estimates are replaced, too little data is refused", {
  set.seed(1)
  amount <- rnorm(8)
  x <- cbind(A = 20 + amount, B = 21 + amount + rnorm(8, 0, 1e-3), C = 22 + amount + rnorm(8, 0, 1), D = 23 + amount + rnorm(8, 0, 1))
  res <- run_normfinder(x)                               # A and B are far less variable than the average gene
  expect_true(all(is.finite(res$Stability)) && all(res$Stability >= 0))
  expect_setequal(res$Gene[1:2], c("A", "B"))
  expect_equal(res$Stability[res$Gene == "A"], sqrt(stats::var(x[, "A"] - x[, "B"]) / 4))

  expect_error(run_normfinder(x[, 1:2]), "at least three candidate genes")
  expect_error(run_normfinder(x[1:2, ]), "at least three samples")
  expect_error(run_normfinder(x, c("a", rep("b", 7))), "at least two biological samples")
})

test_that("NormFinder in the app: biological samples and their groups, ranking table and plot", {
  wells <- data.frame(Sample = rep(c("ctrl", "trt"), each = 6), BioSample = rep(paste0("b", 1:4), each = 3),
                      Gene = rep(c("A", "B", "C"), 4), Ct = c(20, 22, 25, 20.4, 22.5, 25.1, 21, 23.1, 26.3, 21.2, 23, 26), stringsAsFactors = FALSE)
  inp <- normfinder_input(wells, c("A", "B", "C"))
  expect_equal(rownames(inp$matrix), paste0("b", 1:4))
  expect_equal(inp$groups, c("ctrl", "ctrl", "trt", "trt"))
  expect_null(normfinder_input(wells[names(wells) != "BioSample"], c("A", "B"))$groups)
  expect_equal(stability_ranking(inp$matrix, "NormFinder", groups = inp$groups), run_normfinder(inp$matrix, inp$groups))

  quietly(testServer(server, {
    setup_multi(session)
    session$setInputs(ref_candidates_multi = c("GOI 1", "GOI 2", "ref G"), ref_method_multi = "NormFinder", run_val_btn_multi = 1)
    res <- validationResultsMulti()
    expect_true(all(c("Gene", "Stability", "Rank", "Coverage") %in% names(res)))
    expect_equal(nrow(res), 3)
    expect_no_error(output$ref_stability_plot_multi)
    expect_no_error(output$ref_ranking_table_multi)
    expect_match(paste(as.character(output$algo_description_multi$html), collapse = ""), "NormFinder Algorithm")
  }))
})


# --- tests besides limma, matched samples, global test ---

stat_units <- function() {
  set.seed(8)
  u <- expand.grid(unit = paste0("b", 1:5), Sample = c("Ctrl", "TrtA", "TrtB"), Gene = c("G1", "G2", "G3"), stringsAsFactors = FALSE)
  subject <- rnorm(5, 0, 1.5)[match(u$unit, paste0("b", 1:5))]            # matched samples share a subject effect
  effect <- c(Ctrl = 0, TrtA = -1, TrtB = 0.2)[u$Sample] * c(G1 = 1, G2 = 0, G3 = 2)[u$Gene]
  u$dCq <- 5 + subject + effect + rnorm(nrow(u), 0, 0.3)
  u[, c("Sample", "Gene", "unit", "dCq")]
}
values <- function(u, sample, gene) u$dCq[u$Sample == sample & u$Gene == gene]

test_that("limma is the default test and gives the reference values", {
  u <- stat_units()
  default <- calHTqPCR(u, "Ctrl", 1, "BH", basis = "biological")
  expect_equal(default$test, "limma")
  expect_false(default$paired)
  expect_equal(calHTqPCR(u, "Ctrl", 1, "BH", basis = "biological", test = "limma", paired = FALSE)$result, default$result)
  expect_equal(calHTqPCR(u, "Ctrl", 1, "BH", basis = "biological", test = "something else")$result, default$result)
  tab <- limma_table(default)
  expect_equal(attr(tab, "statistic"), "t")
  expect_equal(attr(tab, "test"), "limma")
  expect_true("t" %in% names(limma_display(tab)))
})

test_that("Welch t-test and Wilcoxon test per gene equal t.test() and wilcox.test()", {
  u <- stat_units()
  welch <- calHTqPCR(u, "Ctrl", 1, "holm", basis = "biological", test = "welch")
  a <- welch$result[["TrtA"]]
  ref <- lapply(c("G1", "G2", "G3"), function(g) stats::t.test(values(u, "TrtA", g), values(u, "Ctrl", g)))
  expect_equal(a$genes, c("G1", "G2", "G3"))
  expect_equal(a$p.value, vapply(ref, function(r) r$p.value, numeric(1)))
  expect_equal(a$t.test, vapply(ref, function(r) unname(r$statistic), numeric(1)))
  expect_equal(a$adj.p.value, stats::p.adjust(a$p.value, "holm"))
  expect_equal(a$ddCt[1], mean(values(u, "TrtA", "G1")) - mean(values(u, "Ctrl", "G1")))
  expect_equal(a$FC, 2^-a$ddCt)
  expect_equal(attr(limma_table(welch), "test"), "Welch t-test")
  expect_equal(names(welch$result), c("TrtA", "TrtB"))

  wil <- calHTqPCR(u, "TrtA:Ctrl", 2, "BH", basis = "biological", test = "wilcoxon")
  w <- wil$result[[1]]
  refw <- lapply(c("G1", "G2", "G3"), function(g) stats::wilcox.test(values(u, "TrtA", g), values(u, "Ctrl", g)))
  expect_equal(w$p.value, vapply(refw, function(r) r$p.value, numeric(1)))
  expect_equal(w$t.test, vapply(refw, function(r) unname(r$statistic), numeric(1)))
  shown <- limma_display(limma_table(wil))
  expect_true("W" %in% names(shown) && !"t" %in% names(shown))
  # three against three: a rank test cannot give less than 0.1
  small <- u[u$unit %in% c("b1", "b2", "b3"), ]
  expect_true(all(calHTqPCR(small, "Ctrl", 1, "BH", basis = "biological", test = "wilcoxon")$result[[1]]$p.value >= 0.1))
  # too few values: no test, no error
  one <- u[!(u$Sample == "TrtA" & u$unit != "b1"), ]
  expect_true(all(is.na(calHTqPCR(one, "Ctrl", 1, "BH", basis = "biological", test = "welch")$result[["TrtA"]]$p.value)))
})

test_that("matched samples: replicate j is paired with replicate j; the pairing removes the subject effect", {
  u <- stat_units()
  expect_equal(pair_index(u[u$Gene == "G1", ]), rep(1:5, 3))
  paired <- calHTqPCR(u, "Ctrl", 1, "BH", basis = "biological", test = "welch", paired = TRUE)
  ref <- stats::t.test(values(u, "TrtA", "G1"), values(u, "Ctrl", "G1"), paired = TRUE)
  expect_equal(paired$result[["TrtA"]]$p.value[1], ref$p.value)
  expect_equal(paired$pairs$pair, rep(1:5, 3))
  expect_equal(attr(limma_table(paired), "test"), "paired t-test")
  unpaired <- calHTqPCR(u, "Ctrl", 1, "BH", basis = "biological", test = "welch")
  expect_lt(paired$result[["TrtA"]]$p.value[1], unpaired$result[["TrtA"]]$p.value[1])

  signed <- calHTqPCR(u, "Ctrl", 1, "BH", basis = "biological", test = "wilcoxon", paired = TRUE)
  expect_equal(signed$result[["TrtA"]]$p.value[3], stats::wilcox.test(values(u, "TrtA", "G3"), values(u, "Ctrl", "G3"), paired = TRUE)$p.value)
  expect_equal(signed$statistic, "V")

  # a replicate without a partner is left out
  gap <- u[!(u$Sample == "TrtA" & u$unit == "b5"), ]
  ref4 <- stats::t.test(values(u, "TrtA", "G1")[1:4], values(u, "Ctrl", "G1")[1:4], paired = TRUE)
  expect_equal(calHTqPCR(gap, "Ctrl", 1, "BH", basis = "biological", test = "welch", paired = TRUE)$result[["TrtA"]]$p.value[1], ref4$p.value)

  # limma with the pair as factor of the model
  lp <- calHTqPCR(u, "Ctrl", 1, "BH", basis = "biological", paired = TRUE)
  lu <- calHTqPCR(u, "Ctrl", 1, "BH", basis = "biological")
  expect_equal(lp$result[["TrtA"]]$ddCt, lu$result[["TrtA"]]$ddCt)           # same difference ...
  expect_lt(lp$result[["TrtA"]]$p.value[1], lu$result[["TrtA"]]$p.value[1])  # ... judged against less noise
  expect_equal(attr(limma_table(lp), "test"), "limma, matched samples")

  # technical replicates cannot be matched
  tech <- calHTqPCR(u, "Ctrl", 1, "BH", basis = "technical", test = "welch", paired = TRUE)
  expect_null(tech$result)
  expect_match(tech$note, "needs biological replicates")
})

test_that("global test over all samples: limma F-test, Welch's ANOVA, Kruskal-Wallis test", {
  u <- stat_units()
  welch <- global_test(u, "welch", "BH")
  one <- function(g) stats::oneway.test(dCq ~ Sample, data = u[u$Gene == g, ], var.equal = FALSE)
  expect_equal(welch$table$p.value, vapply(c("G1", "G2", "G3"), function(g) one(g)$p.value, numeric(1), USE.NAMES = FALSE))
  expect_equal(welch$table$Statistic[1], unname(one("G1")$statistic))
  expect_equal(welch$table$adj.p.value, stats::p.adjust(welch$table$p.value, "BH"))
  expect_equal(c(welch$statistic, welch$method), c("F", "Welch's one-way ANOVA"))

  kw <- global_test(u, "wilcoxon", "BH")
  expect_equal(kw$table$p.value[3], stats::kruskal.test(dCq ~ factor(Sample), data = u[u$Gene == "G3", ])$p.value)
  expect_equal(kw$statistic, "H")

  lim <- global_test(u, "limma", "BH")
  expect_equal(lim$table$Gene, c("G1", "G2", "G3"))
  expect_true(all(lim$table$p.value >= 0 & lim$table$p.value <= 1))
  expect_lt(lim$table$p.value[3], lim$table$p.value[2])                       # G3 is regulated, G2 is not
  # with equal variances the classical F-test is close to the moderated one
  classic <- stats::anova(stats::lm(dCq ~ Sample, data = u[u$Gene == "G3", ]))$`F value`[1]
  expect_equal(lim$table$Statistic[3], classic, tolerance = 0.5)
  expect_true("F" %in% names(global_display(lim$table, lim$statistic)))

  two <- global_test(u[u$Sample != "TrtB", ], "limma", "BH")
  expect_null(two$table)
  expect_match(two$note, "three or more samples")
  expect_null(global_test(NULL)$table)
})

test_that("the test chosen in the app reaches table, plot labels, report and settings", {
  quietly(testServer(server, {
    setup_multi(session)
    limma_p <- calLimmaMulti()$p.value
    session$setInputs(statTestMulti = "welch")
    tab <- calLimmaMulti()
    expect_equal(attr(tab, "test"), "Welch t-test")
    expect_false(isTRUE(all.equal(tab$p.value, limma_p)))
    expect_no_error(output$resultLimmaMulti)
    expect_no_error(output$statsBasisMulti)
    expect_false(is.null(globalTestMulti()$table))
    expect_no_error(output$resultGlobalMulti)
    expect_no_error(output$globalNoteMulti)

    # matched samples need grouped (biological) replicates: a note instead of an error
    session$setInputs(matchedSamplesMulti = TRUE)
    expect_null(calLimmaMulti())
    expect_match(resultHTqPCRMulti()$note, "needs biological replicates")
    session$setInputs(matchedSamplesMulti = FALSE)

    samples <- unique(as.character(resultDdctMulti()$multiRelative$Sample))
    genes <- unique(as.character(resultDdctMulti()$multiRelative$Gene))
    session$setInputs(SamplePickerMulti = samples, GenePickerMulti = genes, SamplePickerDDCtMulti = samples, GenePickerDDCtMulti = genes)
    report <- paste(readLines(output$download_reportMulti, warn = FALSE), collapse = " ")
    expect_match(report, "Statistics (Welch t-test)", fixed = TRUE)
    expect_match(report, "Global test over all samples (Welch's one-way ANOVA)", fixed = TRUE)
    kinds <- settings_inputs(workflow_ids$multi)
    expect_equal(unname(kinds[c("statTestMulti", "matchedSamplesMulti")]), c("select", "switch"))
  }))
  quietly(testServer(server, {
    setup_single(session)                                  # two samples: the global test explains why it is missing
    expect_null(globalTest()$table)
    expect_no_error(output$globalNote)
  }))
})


# --- heatmap and PCA over all samples and target genes ---

test_that("expression matrix: -dCq per sample, or per biological replicate if the samples are grouped", {
  tech <- data.frame(Sample = rep(c("C", "T"), each = 4), Gene = rep(rep(c("G1", "G2"), each = 2), 2), unit = rep(c("1", "2"), 4),
                     dCq = c(5, 5.2, 7, 7.2, 4, 4.2, 9, 9.4), stringsAsFactors = FALSE)
  em <- expression_matrix(tech, "technical")
  expect_equal(em$matrix, matrix(-c(5.1, 7.1, 4.1, 9.2), 2, dimnames = list(c("G1", "G2"), c("C", "T"))))
  expect_equal(em$group, c("C", "T"))
  expect_equal(em$level, "sample")

  u <- stat_units()
  bio <- expression_matrix(u, "biological")
  expect_equal(dim(bio$matrix), c(3, 15))
  expect_equal(bio$group, rep(c("Ctrl", "TrtA", "TrtB"), each = 5))
  expect_equal(colnames(bio$matrix)[1:2], c("Ctrl b1", "Ctrl b2"))       # names of the replicates repeat: the group is added
  expect_equal(bio$matrix["G3", 6], -u$dCq[u$Sample == "TrtA" & u$Gene == "G3" & u$unit == "b1"])
  expect_null(expression_matrix(NULL))
  expect_null(expression_matrix(u[0, ]))
})

test_that("PCA equals prcomp() on the centred genes; genes with gaps are left out; too little data gives a note", {
  u <- stat_units()
  em <- expression_matrix(u, "biological")
  pca <- expression_pca(em)
  ref <- stats::prcomp(t(em$matrix), center = TRUE, scale. = FALSE)
  expect_equal(pca$scores$PC1, unname(ref$x[, 1]))
  expect_equal(pca$scores$PC2, unname(ref$x[, 2]))
  expect_equal(pca$share, 100 * (ref$sdev^2 / sum(ref$sdev^2))[1:2])
  expect_equal(pca$loadings$Gene, c("G1", "G2", "G3"))
  expect_equal(c(pca$genes, pca$dropped), c(3, 0))
  expect_s3_class(pca_plot(pca), "girafe")

  wide <- em
  wide$matrix <- rbind(em$matrix, G4 = c(NA, seq_len(14)))
  expect_equal(expression_pca(wide)$scores, pca$scores)                     # the gene with a gap does not take part
  expect_equal(expression_pca(wide)$dropped, 1)

  two <- expression_matrix(u[u$Sample != "TrtB" & u$unit == "b1", ], "biological")
  expect_null(expression_pca(two)$scores)
  expect_match(expression_pca(two)$note, "at least three biological replicates and three target genes")
  expect_match(expression_pca(NULL)$note, "reference gene")
})

test_that("clustering puts similar columns next to each other; the heatmap is drawn with gaps and few columns", {
  x <- rbind(a = c(0, 0), b = c(5, 5), c = c(0.1, 0), d = c(5, 5.2), e = c(0.2, 0.1))
  ordered <- rownames(x)[cluster_order(x)$order]
  expect_true(abs(diff(match(c("b", "d"), ordered))) == 1)                 # the two distant rows are neighbours
  expect_equal(cluster_order(x[1:2, ])$order, 1:2)
  expect_null(cluster_order(x[1:2, ])$tree)
  gap <- rbind(c(1, NA), c(NA, 1), c(2, 2))
  expect_equal(cluster_order(gap)$order, 1:3)                              # rows without a common value keep their order

  tree <- cluster_order(x)$tree
  seg <- dendrogram_segments(tree)
  expect_equal(nrow(seg), 3 * (nrow(x) - 1))
  expect_equal(max(seg$yend), max(tree$height))
  expect_setequal(seg$x[seg$y == 0], 1:5)                                  # one vertical line per leaf

  em <- expression_matrix(stat_units(), "biological")
  expect_s3_class(expression_heatmap(em), "girafe")
  em$matrix[1, 1] <- NA
  expect_s3_class(expression_heatmap(em), "girafe")
  expect_s3_class(expression_heatmap(list(matrix = matrix(c(-5, -7), 1, dimnames = list("G1", c("C", "T"))), group = c("C", "T"), level = "sample")), "girafe")
})

test_that("heatmap and PCA in the app", {
  quietly(testServer(server, {
    setup_multi(session)
    em <- expressionMulti()
    expect_equal(em$level, "sample")
    expect_false("ref G" %in% rownames(em$matrix))
    expect_setequal(colnames(em$matrix), unique(as.character(resultDdctMulti()$multiAbsolute$Sample)))
    shown <- resultDdctMulti()$multiAbsolute
    first <- shown[shown$Sample == colnames(em$matrix)[1] & shown$Gene == rownames(em$matrix)[1], ]
    expect_equal(em$matrix[1, 1], -first$dCt, tolerance = 1e-8)             # the values of the dCq table
    expect_no_error(output$expressionHeatmapMulti)
    pca <- expression_pca(em)
    if (is.null(pca$scores)) expect_match(as.character(output$expressionPCANoteMulti$html), "A PCA needs") else expect_no_error(output$expressionPCAMulti)
  }))
  quietly(testServer(server, {
    setup_single(session)
    expect_no_error(output$expressionHeatmap)
    expect_match(as.character(output$expressionPCANote$html), "A PCA needs")   # two samples
  }))
})


# ---- notices (bslib toasts) -----------------------------------------------------------------------------

test_that("notify(): messages and warnings disappear, errors stay until they are closed", {
  shown <- list()
  local_mocked_bindings(show_toast = function(toast, ...) { shown[[length(shown) + 1]] <<- toast; invisible(toast$id) })
  notify("Grouping updated.", session = NULL)
  notify("Check the well column.", type = "warning", duration = 20, session = NULL)
  notify("Efficiencies must be between 50 and 120 %.", type = "error", id = "efficiency_note", session = NULL)

  expect_equal(vapply(shown, function(t) t$autohide, logical(1)), c(TRUE, TRUE, FALSE))
  expect_equal(shown[[1]]$duration, 5000)      # milliseconds
  expect_equal(shown[[2]]$duration, 20000)
  expect_equal(shown[[3]]$id, "efficiency_note")   # the next notice with this id replaces the error
  expect_equal(unique(vapply(shown, function(t) t$position, character(1))), "bottom-right")
  expect_equal(vapply(shown, function(t) t$attribs$class, character(1)),
               paste0("qrat-toast qrat-toast-", c("message", "warning", "error")))
  # the kind is named by the icon, not by the colour alone
  expect_match(vapply(shown, function(t) as.character(t$icon), character(1)), "<title>(Note|Warning|Error)</title>")
  expect_error(notify("x", type = "info", session = NULL))
})

test_that("with_tip(): the info icon has a name for screen readers and no second, native tooltip", {
  html <- as.character(with_tip("Error Type", "SD or SEM."))
  expect_match(html, "Error Type", fixed = TRUE)
  expect_match(html, "<template>SD or SEM.</template>", fixed = TRUE)      # the text of the bslib tooltip
  expect_match(html, 'aria-label="More information"', fixed = TRUE)
  expect_no_match(html, "aria-hidden", fixed = TRUE)
  expect_no_match(html, "<title>", fixed = TRUE)                           # browsers show <title> as a tooltip of their own
})


# ---- key figures (tiles) --------------------------------------------------------------------------------

test_that("data_summary() shows what is in the file, filter_summary() what the filter did with it", {
  raw <- data.frame(Sample = c("C", "C", "C", "T", "T", "T", ""), Gene = c(rep("ref G", 6), ""),
                    Ct = c(20, 20.1, 25, 21, NA, 21.1, NA))
  file <- as.character(data_summary(raw))
  expect_match(file, "Wells with Cq", fixed = TRUE)
  expect_no_match(file, "removed", fixed = TRUE)          # the filter is not a topic before its settings were seen
  expect_no_match(file, "summary-tile-warn", fixed = TRUE)
  expect_match(as.character(data_summary(cbind(raw, PlateNumber = 1), n_plates = 2)), "Plates", fixed = TRUE)

  wells <- raw[raw$Sample != "", ]
  checked <- filter_wells(wells, max_sd = 0.3, min_valid = 2)
  removed <- checked[!is.na(checked$Reason), ]
  figures <- function(html) {
    m <- regmatches(html, gregexpr('summary-value">[0-9]+</span>[[:space:]]*<span class="summary-label">[^<]+', html))[[1]]
    stats::setNames(as.integer(sub('summary-value">([0-9]+).*', "\\1", m)), sub('.*summary-label">', "", m))
  }
  html <- as.character(filter_summary(replicate_overview(checked), removed))
  n <- figures(html)
  expect_equal(n[["Wells with Cq"]], 5)                   # the empty well of T is not counted as removed
  expect_equal(n[["Wells removed by the filter"]], 1)
  expect_equal(n[["Wells used"]], 4)
  expect_equal(n[["Wells with Cq"]], n[["Wells used"]] + n[["Wells removed by the filter"]])
  expect_match(html, "1 x replicate variability", fixed = TRUE)
  expect_match(html, "summary-tile-warn", fixed = TRUE)
  expect_false("Wells of NTC/RT- samples" %in% names(n))
  expect_equal(figures(as.character(filter_summary(replicate_overview(checked), removed, n_controls = 3)))[["Wells of NTC/RT- samples"]], 3)

  # nothing removed: no highlight, no list of reasons
  all_used <- filter_wells(wells[!is.na(wells$Ct) & wells$Ct < 25, ])
  html <- as.character(filter_summary(replicate_overview(all_used), all_used[!is.na(all_used$Reason), ]))
  expect_equal(figures(html)[["Wells removed by the filter"]], 0)
  expect_no_match(html, "summary-tile-warn", fixed = TRUE)
  expect_no_match(html, " x ", fixed = TRUE)
})

test_that("app: the result of the filter is shown in Filtering & Quality, not above the raw data", {
  quietly(testServer(server, {
    setup_single(session)
    expect_no_match(as.character(output$summarySingle$html), "removed", fixed = TRUE)
    html <- as.character(output$filterSummarySingle$html)
    removed <- setData()$badReplicates
    expect_match(html, paste0(sum(removed$Reason != "No Cq value"), '</span>[[:space:]]*<span class="summary-label">Wells removed by the filter'))
    expect_match(html, "replicate variability", fixed = TRUE)
    # samples marked as controls are left out before the filter and named
    session$setInputs(NTC_Input = "T")
    expect_match(as.character(output$filterSummarySingle$html), "Wells of NTC/RT- samples", fixed = TRUE)
  }))
  quietly(testServer(server, {
    setup_multi(session)
    expect_no_match(as.character(output$summaryMulti$html), "removed", fixed = TRUE)
    expect_match(as.character(output$filterSummaryMulti$html), "Wells used", fixed = TRUE)
  }))
})

test_that("table_options(): one export menu and one switch between a page and all rows", {
  o <- table_options()
  expect_length(o$buttons, 2)
  expect_equal(o$buttons[[1]]$text, "Export")
  expect_setequal(o$buttons[[1]]$buttons, c("copy", "csv", "excel", "pdf"))
  expect_equal(o$buttons[[2]]$className, "show-all-rows")
  expect_match(as.character(o$buttons[[2]]$action), "Show fewer rows", fixed = TRUE)
  expect_equal(o$pageLength, table_page_length)
  # pager, row count and the switch are hidden for tables that fit on one page
  expect_match(as.character(o$drawCallback), ".dataTables_paginate", fixed = TRUE)
  expect_match(as.character(o$drawCallback), paste0("recordsDisplay > ", table_page_length), fixed = TRUE)
})

test_that("sidebar: explanations stand behind the info icons, the step tabs carry numbers instead of icons", {
  for (w in workflow_ids) {
    html <- htmltools::renderTags(layout_sidebar(sidebar = workflow_sidebar(w)))$html
    count <- function(text) lengths(regmatches(html, gregexpr(text, html, fixed = TRUE)))
    # one sentence stays in sight: the order of loading data and settings (it prevents an error)
    expect_equal(count('class="help-block"'), 1)
    expect_match(html, "Load the data first, then the settings file.", fixed = TRUE)
    expect_gt(count("<bslib-tooltip"), 30)
    # the explanations are in the page as tooltips
    for (text in c("their wells are left out of all calculations", "Values above 40 always count as not detected",
                   "the replicate furthest from the mean is removed", "click them in the Plate View",
                   "counts as one biological replicate", "its fold change is 1", "compared against this control",
                   "both result plots of this analysis in one file", "Drag and drop to reorder", "source data for a journal")) {
      expect_match(html, text, fixed = TRUE)
    }
  }
  page <- htmltools::renderTags(ui)$html
  steps <- regmatches(page, gregexpr('<a[^>]*data-value="(Raw Data|Filtering &amp; Quality|Inter-Plate Calibration|Reference Finder|Relative dCq|Relative ddCq|Statistics)"[^>]*>.*?</a>', page, perl = TRUE))[[1]]
  expect_length(steps, 13)                                  # 6 steps single, 7 steps multi
  expect_false(any(grepl("<i ", steps, fixed = TRUE)))      # no icon in a step tab
  expect_true(all(grepl(">[[:space:]]*[1-7]\\. ", steps)))
})

test_that("quality_card(): one card, the overview plot first, the tables one click away", {
  ids <- list(overview_plot = "op", overview_table = "ot", unused_table = "ut", unused_count = "uc",
              filter_plot = "fp", boxplot = "bp", miqe = "mq")
  html <- htmltools::renderTags(quality_card(ids))$html
  at <- function(text) regexpr(text, html, fixed = TRUE)[1]
  tabs <- c(at('data-value="Replicate Overview"'), at('data-value="Wells Not Used"'), at('data-value="Wells per Sample"'),
            at('data-value="Variation within Samples"'), at('data-value="MIQE Compliance"'))
  expect_true(all(tabs > 0))
  expect_false(is.unsorted(tabs, strictly = TRUE))
  expect_match(html, 'id="uc"', fixed = TRUE)                           # number of rows in the tab of the list
  # the table of the overview stands in a folded accordion panel below the plot
  expect_gt(at('id="ot"'), at('id="op"'))
  expect_gt(at('id="ot"'), at("Values as table"))
  expect_no_match(html, "accordion-collapse collapse show", fixed = TRUE)
  expect_equal(lengths(regmatches(html, gregexpr('class="card ', html, fixed = TRUE))), 1)
  expect_no_match(html, "all plates", fixed = TRUE)
  expect_match(htmltools::renderTags(quality_card(ids, all_plates = TRUE))$html, "(all plates)", fixed = TRUE)
})

test_that("app: the tab of the list of unused wells shows its number of rows", {
  quietly(testServer(server, {
    setup_single(session)
    expect_match(as.character(output$unusedCountSingle$html), paste0(">", nrow(setData()$badReplicates), "<"), fixed = TRUE)
  }))
  quietly(testServer(server, {
    setup_multi(session)
    expect_match(as.character(output$unusedCountMulti$html), paste0(">", nrow(multiData()$badReplicates), "<"), fixed = TRUE)
  }))
})

test_that("sidebar of the result tabs: calculation, plot settings, then report; the calibrator stands with the calculation", {
  for (w in workflow_ids) {
    html <- htmltools::renderTags(layout_sidebar(sidebar = workflow_sidebar(w)))$html
    at <- function(text) regexpr(text, html, fixed = TRUE)[1]
    order <- c(at("Normalization &amp; Grouping"), at(paste0('id="', w$ddcq$mock, '"')), at("Data Visualization"),
               at("Download Plot"), at("Report &amp; Settings"))
    expect_true(all(order > 0))
    expect_false(is.unsorted(order, strictly = TRUE))
    expect_equal(lengths(regmatches(html, gregexpr(paste0('id="', w$ddcq$mock, '"'), html, fixed = TRUE))), 1)
    # of the plot settings only one panel is open at the start (per result tab)
    expect_equal(lengths(regmatches(html, gregexpr("accordion-collapse collapse show", html, fixed = TRUE))), 2)
  }
})

test_that("result_card(): one card, the plot first, then the table; heatmap and PCA only where they are asked for", {
  count <- function(text, html) lengths(regmatches(html, gregexpr(text, html, fixed = TRUE)))
  overview <- list(heatmap = "hm", pca = "pc", note = "nt")
  html <- htmltools::renderTags(result_card("Gene Expression", "pl", "tb", overview = overview))$html
  at <- function(text) regexpr(text, html, fixed = TRUE)[1]
  tabs <- c(at('data-value="Plot"'), at('data-value="Table"'), at('data-value="Heatmap"'), at('data-value="PCA"'))
  expect_true(all(tabs > 0))
  expect_false(is.unsorted(tabs, strictly = TRUE))
  expect_equal(count('class="card ', html), 1)
  expect_match(html, "Gene Expression", fixed = TRUE)
  for (id in c("pl", "tb", "hm", "pc", "nt")) expect_equal(count(paste0('id="', id, '"'), html), 1)
  expect_gt(at('id="pc"'), at('id="nt"'))                               # the note stands above the PCA
  # ddCq: the same values minus a constant per gene would give the same heatmap and PCA, so there is none
  html <- htmltools::renderTags(result_card("Relative Expression", "pl", "tb"))$html
  expect_equal(count('data-bs-toggle="tab"', html), 2)
  expect_no_match(html, "Heatmap", fixed = TRUE)
  expect_no_match(html, "PCA", fixed = TRUE)
})

test_that("finder_cards(): ranking and plot are tabs of one card, the text about the algorithm is folded", {
  ids <- list(table = "rt", plot = "rp", hint_table = "ht", hint_plot = "hp", description = "ad")
  html <- htmltools::renderTags(finder_cards(ids))$html
  at <- function(text) regexpr(text, html, fixed = TRUE)[1]
  expect_equal(lengths(regmatches(html, gregexpr('class="card ', html, fixed = TRUE))), 1)
  expect_gt(at('data-value="Stability Plot"'), at('data-value="Ranking Table"'))
  expect_gt(at('id="rt"'), at('id="ht"'))                               # the hint stands where the result will be
  expect_gt(at('id="rp"'), at('id="hp"'))
  expect_gt(at('id="ad"'), at("About the algorithm"))
  expect_no_match(html, "accordion-collapse collapse show", fixed = TRUE)
})

test_that("app: the reference finder says what to do until there is a ranking or a message of the algorithm", {
  quietly(testServer(server, {
    setup_single(session)
    expect_match(as.character(output$ref_hint_table$html), "No ranking yet")
    expect_match(as.character(output$ref_hint_plot$html), "Run Validation")
    # two samples: BestKeeper refuses with a message, which the table shows; the hint would only repeat the sidebar
    session$setInputs(ref_candidates = c("ref G", "GOI 1", "GOI 2"), ref_method = "BestKeeper", run_val_btn = 1)
    expect_error(output$ref_ranking_table, "BestKeeper needs at least three samples")
    expect_null(output$ref_hint_table)
    session$setInputs(ref_method = "geNorm", run_val_btn = 2)
    expect_equal(nrow(validationResults()), 3)
    expect_no_error(output$ref_ranking_table)
    expect_null(output$ref_hint_table)
    expect_null(output$ref_hint_plot)
  }))
  quietly(testServer(server, {
    setup_multi(session)
    expect_match(as.character(output$ref_hint_table_multi$html), "No ranking yet")
    session$setInputs(ref_candidates_multi = c("GOI 1", "GOI 2", "ref G"), ref_method_multi = "geNorm", run_val_btn_multi = 1)
    expect_no_error(output$ref_ranking_table_multi)
    expect_null(output$ref_hint_table_multi)
    expect_null(output$ref_hint_plot_multi)
  }))
})

test_that("settings can be loaded at the start, below the import, as well as next to Save Settings", {
  for (w in workflow_ids) {
    html <- htmltools::renderTags(layout_sidebar(sidebar = workflow_sidebar(w)))$html
    at <- function(text) regexpr(text, html, fixed = TRUE)[1]
    count <- function(text) lengths(regmatches(html, gregexpr(text, html, fixed = TRUE)))
    start <- paste0('id="', w$load_settings_start, '"')
    expect_equal(count(start), 1)
    expect_equal(count(paste0('id="', w$load_settings, '"')), 1)         # the field next to Save Settings is there as well
    # in the Raw Data part of the sidebar, after the upload, and only once there is data the settings can be applied to
    expect_gt(at(start), at(paste0('id="', w$upload, '"')))
    expect_lt(at(start), at(paste0('id="', w$ntc, '"')))
    shown_with_data <- at(paste0('data-display-if="output.', w$uploaded, '"'))
    expect_gt(shown_with_data, at(paste0('id="', w$upload, '"')))
    expect_lt(shown_with_data, at(start))
  }
  quietly(testServer(server, {
    setup_single(session)
    excluded_rows(c(3, 9)); efficiencies(c(`GOI 1` = 92.5))
    tmp <- tempfile(fileext = ".json")
    file.copy(output$save_settings, tmp)
    excluded_rows(numeric(0)); efficiencies(numeric(0))
    session$setInputs(load_settings_start = data.frame(name = "s.json", datapath = tmp))
    expect_equal(as.integer(excluded_rows()), c(3L, 9L))
    expect_equal(efficiencies(), c(`GOI 1` = 92.5))
    # a file of the other workflow is refused here as well
    wrong <- tempfile(fileext = ".json")
    jsonlite::write_json(list(app = "qRAT", workflow = "multi"), wrong, auto_unbox = TRUE)
    excluded_rows(numeric(0))
    session$setInputs(load_settings_start = data.frame(name = "w.json", datapath = wrong))
    expect_length(excluded_rows(), 0)
  }))
  quietly(testServer(server, {
    setup_multi(session)
    excluded_rows_MP(c(2, 5)); efficienciesMulti(c(`GOI 1` = 95))
    tmp <- tempfile(fileext = ".json")
    file.copy(output$save_settingsMulti, tmp)
    excluded_rows_MP(numeric(0)); efficienciesMulti(numeric(0))
    session$setInputs(load_settings_startMulti = data.frame(name = "s.json", datapath = tmp))
    expect_equal(as.integer(excluded_rows_MP()), c(2L, 5L))
    expect_equal(efficienciesMulti(), c(`GOI 1` = 95))
  }))
})

test_that("the statistics tab says how the sign of t relates to the fold change", {
  quietly(testServer(server, {
    setup_multi(session)
    for (test in c("limma", "welch")) {
      session$setInputs(statTestMulti = test)
      tab <- calLimmaMulti()
      clear <- is.finite(tab$t.test) & tab$t.test != 0 & is.finite(tab$FC) & tab$FC != 1
      expect_gt(sum(clear), 0)
      expect_true(all((tab$t.test[clear] < 0) == (tab$FC[clear] > 1)))   # what the note says
      expect_match(as.character(output$statsBasisMulti$html), "negative where the fold change is above 1", fixed = TRUE)
    }
    # W of the rank test has no sign: no such note
    session$setInputs(statTestMulti = "wilcoxon")
    expect_no_match(as.character(output$statsBasisMulti$html), "negative where the fold change", fixed = TRUE)
  }))
})
