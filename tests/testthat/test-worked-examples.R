# The worked examples of the User Guide (section "Validation: Worked Examples"): every number printed there
# is checked with the functions of the app. If a calculation changes, the guide has to be updated with it.

example_plate <- function() data.frame(
  Sample = rep(c("Control", "Treated"), each = 9), Gene = rep(rep(c("Target", "Ref1", "Ref2"), each = 3), 2),
  Ct = c(25.0, 25.2, 25.4,  18.0, 18.1, 18.2,  20.0, 20.2, 20.4,
         23.0, 23.1, 23.2,  18.2, 18.3, 18.4,  20.1, 20.3, 20.5), stringsAsFactors = FALSE)
row_of <- function(tab, sample) tab[tab$Sample == sample & tab$Gene == "Target", ]

test_that("example 1: dCq, ddCq and fold change with one reference gene (technical replicates)", {
  d <- example_plate()
  tabs <- ddct_tables(NULL, "Control", "Ref1", d[d$Gene != "Ref2", ])
  ctrl <- row_of(tabs$absolute, "Control"); trt <- row_of(tabs$absolute, "Treated")
  expect_equal(c(ctrl$dCt, trt$dCt), c(7.1, 4.8))
  expect_equal(round(c(ctrl$dCt.sd, trt$dCt.sd), 3), c(0.224, 0.141))
  expect_equal(round(c(ctrl$dCt.sem, trt$dCt.sem), 3), c(0.129, 0.082))
  expect_equal(round(c(ctrl$expr, trt$expr), 4), c(0.0073, 0.0359))
  rel <- row_of(tabs$relative, "Treated")
  expect_equal(rel$ddCt, -2.3)
  expect_equal(round(rel$FC, 2), 4.92)
  expect_equal(round(c(rel$ddCt.sd, rel$ddCt.sem), 3), c(0.265, 0.153))
  expect_equal(round(c(rel$FC.sd, rel$FC.sem), 2), c(0.90, 0.52))
  # asymmetric error bar of the fold change with the SD: 2^-(ddCq + SD) to 2^-(ddCq - SD)
  expect_equal(round(2^-(rel$ddCt + c(1, -1) * rel$ddCt.sd), 2), c(4.10, 5.92))
  expect_equal(unlist(row_of(tabs$relative, "Control")[c("FC", "ddCt", "ddCt.sd")], use.names = FALSE), c(1, 0, 0))
})

test_that("example 1 in the app: the ddCt package gives the same dCq and SEM", {
  dir <- withr::local_tempdir()
  d <- example_plate()
  d <- d[d$Gene != "Ref2", ]
  file <- file.path(dir, "example.csv")
  utils::write.csv(data.frame(Well = paste0(rep(LETTERS[1:4], each = 3), 1:3), Sample = d$Sample, Gene = d$Gene, Cq = d$Ct), file, row.names = FALSE)
  quietly(testServer(server, {
    set_inputs(session, list(Sep = "auto", useCqRange = TRUE, useRepSD = TRUE, maxCt = c(5, 35), repDev = 0.3, NTC_Input = NULL,
                             groupSamples = FALSE, compType = "Single Comparison", limma_input = "dCq", adjustMethod = "BH"))
    session$setInputs(dtfile = upload(file))
    session$setInputs(Refs = "Ref1", Mock = "Control", Comps = "Control")
    res <- resultDdct()
    expect_false(is.null(res$elist) && is.null(setData()$data.ddct))
    expect_equal(row_of(res$absolute, "Control")$dCt, 7.1)
    expect_equal(round(row_of(res$absolute, "Control")$dCt.sem, 3), 0.129)
    expect_equal(round(row_of(res$relative, "Treated")$FC, 2), 4.92)
  }))
})

test_that("example 2: two reference genes", {
  tabs <- ddct_tables(NULL, "Control", c("Ref1", "Ref2"), example_plate())
  ctrl <- row_of(tabs$absolute, "Control"); trt <- row_of(tabs$absolute, "Treated")
  expect_equal(c(ctrl$dCt, trt$dCt), c(6.05, 3.80))
  expect_equal(round(c(ctrl$dCt.sd, trt$dCt.sd), 3), c(0.229, 0.150))
  rel <- row_of(tabs$relative, "Treated")
  expect_equal(rel$ddCt, -2.25)
  expect_equal(round(rel$FC, 2), 4.76)
  expect_equal(round(rel$ddCt.sd, 3), 0.274)
})

test_that("example 3: primer efficiency correction equals the Pfaffl ratio", {
  d <- example_plate()
  corrected <- apply_efficiency(d[d$Gene != "Ref2", ], c(Target = 90))
  expect_equal(round(log2(1.9), 4), 0.9260)
  expect_equal(round(mean(corrected$Ct[corrected$Sample == "Control" & corrected$Gene == "Target"]), 3), 23.335)
  tabs <- ddct_tables(NULL, "Control", "Ref1", corrected, na.value = Inf)
  expect_equal(round(c(row_of(tabs$absolute, "Control")$dCt, row_of(tabs$absolute, "Treated")$dCt), 3), c(5.235, 3.091))
  rel <- row_of(tabs$relative, "Treated")
  expect_equal(round(rel$ddCt, 3), -2.145)
  expect_equal(round(rel$FC, 2), 4.42)
  expect_equal(rel$FC, 1.9^(25.2 - 23.1) / 2^(18.1 - 18.3))
})

example_animals <- function() data.frame(
  Sample = rep(c("Control", "Treated"), each = 6), BioSample = rep(paste0("Animal", 1:6), each = 2), Gene = rep(c("Target", "Ref1"), 6),
  Ct = c(25.1, 18.1, 25.5, 18.2, 24.8, 18.0,  23.2, 18.3, 23.3, 18.1, 22.8, 18.2), stringsAsFactors = FALSE)

test_that("example 4: biological replicates and the tests on their dCq values", {
  bio <- example_animals()
  tabs <- ddct_tables(NULL, "Control", "Ref1", bio)
  expect_equal(tabs$basis, "biological")
  expect_equal(tabs$units_abs$q, c(7.0, 7.3, 6.8, 4.9, 5.2, 4.6))
  ctrl <- row_of(tabs$absolute, "Control"); trt <- row_of(tabs$absolute, "Treated")
  expect_equal(round(c(ctrl$dCt, trt$dCt), 3), c(7.033, 4.900))
  expect_equal(round(c(ctrl$dCt.sd, trt$dCt.sd), 3), c(0.252, 0.300))
  expect_equal(round(c(ctrl$dCt.sem, trt$dCt.sem), 3), c(0.145, 0.173))
  rel <- row_of(tabs$relative, "Treated")
  expect_equal(round(rel$ddCt, 3), -2.133)
  expect_equal(round(rel$FC, 2), 4.39)
  expect_equal(round(c(rel$ddCt.sd, rel$ddCt.sem), 3), c(0.392, 0.226))

  units <- quantify(bio, "Ref1")$units
  p <- function(...) calHTqPCR(units, "Control", 1, "BH", basis = "biological", ...)$result[["Treated"]]
  expect_equal(round(p()$t.test, 2), -9.44)                       # limma, one target gene = Student's t-test
  expect_equal(signif(p()$p.value, 2), 0.00070)
  expect_equal(p()$p.value, stats::t.test(c(4.9, 5.2, 4.6), c(7.0, 7.3, 6.8), var.equal = TRUE)$p.value)
  expect_equal(signif(p(test = "welch")$p.value, 2), 0.00081)
  expect_equal(p(test = "wilcoxon")$p.value, 0.1)
  expect_equal(p(test = "welch", paired = TRUE)$t.test, -64)      # differences -2.1, -2.1, -2.2
  expect_equal(signif(p(test = "welch", paired = TRUE)$p.value, 2), 0.00024)
  expect_equal(signif(p(paired = TRUE)$p.value, 2), 0.00024)      # limma with the pair in the model
})

test_that("example 5: inter-plate calibration", {
  ipc <- data.frame(PlateNumber = rep(1:2, each = 6), Gene = rep(rep(c("Target", "Ref1"), each = 3), 2),
                    Ct = c(24.4, 24.5, 24.6, 19.9, 20.0, 20.1,  25.0, 25.1, 25.2, 20.5, 20.6, 20.7))
  off <- ipc_offsets(ipc)
  expect_equal(off$Plate_IPC_Mean, c(22.25, 22.85))
  expect_equal(off$Mean, c(-0.3, 0.3))
  expect_equal(26.0 - off$Mean[2], 25.7)                          # a Cq of 26.0 on plate 2 after calibration
})

test_that("example 6: the filter rules, with and without the minimum of two valid replicates", {
  wells <- data.frame(Sample = rep(c("S1", "S2", "S3", "S4"), each = 3), Gene = "Target",
                      Ct = c(NA, NA, 29,  24.0, 24.1, 25.2,  24.0, 24.8, NA,  24.0, 24.1, 36.5))
  two <- filter_wells(wells, cq_range = c(5, 35), max_sd = 0.3, min_valid = 2)
  expect_equal(two$Reason, c("No Cq value", "No Cq value", "Fewer than 2 valid replicates", NA, NA, "Replicate variability",
                             NA, NA, "No Cq value", NA, NA, "Cq outside 5-35"))
  expect_equal(two$Ct, c(NA, NA, NA, 24.0, 24.1, NA, 24.0, 24.8, NA, 24.0, 24.1, NA))
  overview <- replicate_overview(two)
  expect_equal(as.character(overview$Status), c("No value", "OK", "SD above limit", "OK"))
  expect_equal(overview$Valid, c(0, 2, 2, 2))
  expect_equal(round(overview$SD[2:3], 2), c(0.07, 0.57))
  expect_equal(round(stats::sd(c(24.0, 24.1, 25.2)), 2), 0.67)    # S2 before the outlier is removed

  one <- filter_wells(wells, cq_range = c(5, 35), max_sd = 0.3, min_valid = 1)
  expect_equal(one$Ct[3], 29)                                     # the single value of S1 is kept
  expect_equal(as.character(replicate_overview(one)$Status), c("Single value", "OK", "SD above limit", "OK"))
  expect_equal(one$Reason[-3], two$Reason[-3])
})

test_that("example 7: efficiency from a standard curve", {
  curve <- standard_curve(10^(0:-4), c(15.0, 18.4, 21.8, 25.2, 28.6))
  expect_equal(curve$slope, -3.4)
  expect_equal(curve$intercept, 15)
  expect_equal(round(curve$E, 3), 1.968)
  expect_equal(round(curve$efficiency, 1), 96.8)
  expect_equal(curve$r2, 1)
  duplicates <- standard_curve(rep(10^(0:-4), each = 2), c(15.1, 15.0, 18.3, 18.5, 21.9, 21.7, 25.3, 25.1, 28.5, 28.8))
  expect_equal(round(duplicates$slope, 2), -3.40)
  expect_equal(round(duplicates$r2, 4), 0.9995)
  expect_equal(round(duplicates$efficiency, 1), 96.8)
  expect_equal(round((10^(1 / 3.32) - 1) * 100), 100)             # the slope that corresponds to 100 %
})

test_that("example 8: reference gene stability with geNorm, NormFinder and BestKeeper", {
  cq <- cbind(A = c(20.0, 20.5, 21.0, 20.2, 20.8, 21.3), B = c(22.1, 22.4, 23.2, 22.3, 22.7, 23.5),
              C = c(25.0, 25.9, 25.8, 25.6, 26.5, 26.4), D = c(18.2, 18.4, 19.1, 19.3, 19.8, 20.4))
  rownames(cq) <- paste0("S", 1:6)
  # NormFinder without groups, step by step: residuals after removing gene and sample means
  residual <- cq - outer(rowMeans(cq), rep(1, 4)) - outer(rep(1, 6), colMeans(cq)) + mean(cq)
  expect_equal(round(unname(residual[1, ]), 3), c(0.142, 0.175, -0.092, -0.225))
  a <- colSums(residual^2) / 5
  expect_equal(round(unname(a), 3), c(0.034, 0.056, 0.066, 0.144))
  variance <- (a - sum(a) / 12) / 0.5
  expect_equal(round(unname(variance), 3), c(0.018, 0.062, 0.082, 0.238))
  nf <- run_normfinder(cq)
  expect_equal(nf$Gene, c("A", "B", "C", "D"))
  expect_equal(round(nf$Stability, 3), c(0.133, 0.250, 0.286, 0.488))
  expect_equal(nf$Stability, unname(sqrt(variance)))

  grouped <- run_normfinder(cq, rep(c("ctrl", "trt"), each = 3))
  expect_equal(grouped$Gene, c("A", "C", "B", "D"))
  expect_equal(round(grouped$Stability, 3), c(0.208, 0.282, 0.298, 0.390))

  genorm <- run_genorm_logic(cq)
  expect_equal(genorm$Gene, c("A", "B", "C", "D"))
  expect_equal(round(genorm$M, 3), c(0.137, 0.137, 0.386, 0.540))   # own M of C (of A, B, C) and D (of all four)
  bk <- run_bestkeeper(cq)
  expect_equal(round(bk$SD[match(c("A", "B", "C", "D"), bk$Gene)], 3), c(0.400, 0.433, 0.400, 0.633))
})
