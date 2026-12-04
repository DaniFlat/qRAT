# Statistics helpers; the dCq values and limma itself are tested in test-quantification.R.

test_that("significance symbols use one scheme for table and plots", {
  p <- c(0, 0.00005, 0.0001, 0.0005, 0.001, 0.005, 0.01, 0.03, 0.05, 0.051, 1, NA)
  expect_equal(signif_symbol(p),
               c("****", "****", "****", "***", "***", "**", "**", "*", "*", "ns", "ns", ""))
})


test_that("statistics have results where a reference replicate was filtered out", {
  quietly(testServer(server, {
    setup_multi(session)
    d <- multiData2()$SamplesAnalysed
    d$Ct[which(d$Sample == "WT T1" & d$Gene == "ref G")[1]] <- NA
    u <- quantify(d, "ref G")$units
    # all three target replicates keep a dCq although the reference has only two valid values left
    expect_equal(sum(u$Sample == "WT T1" & u$Gene == "GOI 1"), 3)
    expect_false(anyNA(u$dCq))
  }))
})

test_that("replicate filter: furthest outlier first, iterative, at least two kept", {
  expect_equal(filter_replicates_sd(c(20, 25), 0.3), c(20, 25))                  # two values: undecidable, kept
  expect_equal(filter_replicates_sd(c(20, 20.1, 22), 0.3), c(20, 20.1, NA))
  expect_equal(filter_replicates_sd(c(21.08, 20.02, 19.11, 19.55), 0.3), c(NA, NA, 19.11, 19.55))
  expect_equal(filter_replicates_sd(c(20, 20.1, 20.2), 0.3), c(20, 20.1, 20.2))  # within threshold
  expect_equal(filter_replicates_sd(c(NA, 20, 23, 20.1), 0.3), c(NA, 20, NA, 20.1))
  expect_equal(filter_replicates_sd(c(NA, NA, NA), 0.3), c(NA, NA, NA))
})

test_that("biological aggregation: one mean value per biological sample", {
  d <- data.frame(Well = paste0("A", 1:7), Sample = "grp", BioSample = rep(c("s1", "s2", "s3"), c(3, 2, 2)),
                  Gene = "g", Ct = c(20, 21, NA, 22, 24, 25, 25))
  a <- aggregate_biological(d)
  expect_equal(nrow(a), 3)
  expect_equal(a$Ct, c(20.5, 23, 25))
  expect_equal(a$rp.num, c("1", "2", "3"))
})

test_that("limma works when a sample has a single value", {
  quietly(testServer(server, {
    setup_multi(session)
    u <- quantify(multiData2()$SamplesAnalysed, "ref G")$units
    u <- u[!(u$Sample == "WT T1" & u$unit != "1"), ]   # WT T1 with one replicate only
    res <- limma_table(calHTqPCR(u, "WT.T1:WT.C", 2, "BH"))
    expect_false(all(is.na(res$p.value)))
  }))
})

test_that("geNorm ranks the most stable pair together on rank 1", {
  quietly(testServer(server, {
    set.seed(2)
    base <- rnorm(6, 20)
    ct <- cbind(A = base + rnorm(6, 0, 0.05), B = base + 1 + rnorm(6, 0, 0.05), C = base + rnorm(6, 0, 0.5), D = rnorm(6, 25, 2))
    ct <- rbind(ct, c(NA, 20, 20, 20))   # incomplete sample is dropped
    res <- run_genorm_logic(ct)
    expect_setequal(res$Gene[res$Rank == 1], c("A", "B"))
    expect_equal(res$Gene[res$Rank == 3], "D")
    expect_true(all(diff(res$M) >= -1e-12))
    expect_error(run_genorm_logic(ct[, 1, drop = FALSE]))
  }))
})

test_that("paired comparisons are labelled with the original sample names", {
  quietly(testServer(server, {
    setup_multi(session, compTypeM = "Multiple paired Comparisons")
    session$setInputs(add_btnM = 1, CompsMultipleM1 = c("M T1", "M C"))
    expect_equal(unique(calLimmaMulti()$Label), "M T1 vs M C")
  }))
})

test_that("sample names that differ only in blanks or special characters give no statistics instead of pooled groups", {
  u <- data.frame(Sample = rep(c("Ctrl 1", "Ctrl-1", "Trt"), each = 3), Gene = "T", unit = as.character(1:9),
                  dCq = c(7, 7.1, 6.9, 5, 5.1, 4.9, 5, 5.2, 4.8), stringsAsFactors = FALSE)
  for (test in c("limma", "welch")) {
    res <- calHTqPCR(u, "Trt", 1, "BH", "biological", test = test)
    expect_null(res$result)
    expect_match(res$note, "'Ctrl 1', 'Ctrl-1'", fixed = TRUE)
  }
  u$Sample[u$Sample == "Ctrl-1"] <- "Ctrl 2"
  res <- calHTqPCR(u, "Trt", 1, "BH", "biological")
  expect_null(res$note)
  expect_length(res$result, 2)
})

test_that("matched samples are paired alphabetically, also if a gene lacks a replicate, in limma and the classical tests", {
  bio <- data.frame(
    Sample = rep(c("Control", "Treated"), each = 9), BioSample = rep(paste0("Animal", 1:6), each = 3),
    Gene = rep(c("T1", "T2", "Ref1"), 6),
    Ct = c(25.1, 24, 18.1,  NA, 24.3, 18.2,  24.8, 24.1, 18.0,  23.2, 22.0, 18.3,  23.3, 22.1, 18.1,  22.8, 21.9, 18.2),
    stringsAsFactors = FALSE)
  q <- quantify(bio, "Ref1")
  welch <- calHTqPCR(q$units, "Control", 1, "BH", "biological", test = "welch", paired = TRUE)
  pairs <- welch$pairs
  expect_equal(pairs$pair[match(paste0("Animal", 1:6), pairs$unit)], c(1, 2, 3, 1, 2, 3))
  x <- q$units[q$units$Gene == "T1", ]
  d <- x$dCq[match(c("Animal4", "Animal6"), x$unit)] - x$dCq[match(c("Animal1", "Animal3"), x$unit)]
  t1 <- welch$result[[1]][welch$result[[1]]$genes == "T1", ]
  expect_equal(t1$p.value, t.test(d)$p.value)
  # limma uses the same pairs: the result does not depend on the order of the rows
  limma1 <- calHTqPCR(q$units, "Control", 1, "BH", "biological", test = "limma", paired = TRUE)$result[[1]]
  sorted <- q$units[order(q$units$Sample, q$units$unit), ]
  limma2 <- calHTqPCR(sorted, "Control", 1, "BH", "biological", test = "limma", paired = TRUE)$result[[1]]
  expect_equal(limma1$p.value[match(c("T1", "T2"), limma1$genes)], limma2$p.value[match(c("T1", "T2"), limma2$genes)])
})

test_that("geNorm shows the own M of every gene in the set from which it was excluded", {
  cq <- cbind(A = c(20.0, 20.5, 21.0, 20.2, 20.8, 21.3), B = c(22.1, 22.4, 23.2, 22.3, 22.7, 23.5),
              C = c(25.0, 25.9, 25.8, 25.6, 26.5, 26.4), D = c(18.2, 18.4, 19.1, 19.3, 19.8, 20.4))
  own <- function(g, set) mean(sapply(setdiff(set, g), function(h) sd(cq[, g] - cq[, h])))
  res <- run_genorm_logic(cq)
  expect_equal(res$M[res$Gene == "D"], own("D", c("A", "B", "C", "D")))
  expect_equal(res$M[res$Gene == "C"], own("C", c("A", "B", "C")))
  expect_equal(res$M[res$Gene %in% c("A", "B")], rep(sd(cq[, "A"] - cq[, "B"]), 2))
})
