# dCq per replicate, SD and SEM of the result tables, and the statistics (R/quantification.R).

# technical replicates: unequal numbers, two reference genes, one missing reference value
tech_data <- function() {
  d <- data.frame(
    Sample = c(rep("Ctrl", 9), rep("Trt", 9)),
    Gene = rep(c("T", "T", "T", "R1", "R1", "R1", "R2", "R2", "R2"), 2),
    Ct = c(24.0, 24.3, 24.9,  18.0, 18.2, 18.7,  20.1, 20.0, NA,
           21.1, 20.6, 21.5,  18.5, 18.3, 18.9,  20.4, 20.9, 20.2),
    rp.num = as.character(rep(1:3, 6)), stringsAsFactors = FALSE)
  d$Well <- paste0("A", seq_len(nrow(d)))
  d
}
m_ <- function(d, s, g) mean(d$Ct[d$Sample == s & d$Gene == g], na.rm = TRUE)
s_ <- function(d, s, g) sd(d$Ct[d$Sample == s & d$Gene == g], na.rm = TRUE)
n_ <- function(d, s, g) sum(!is.na(d$Ct[d$Sample == s & d$Gene == g]))

test_that("technical replicates: dCq, SD and SEM follow the error propagation formulas", {
  d <- tech_data()
  q <- quantify(d, "R1")
  ctrl <- q$summary[q$summary$Sample == "Ctrl" & q$summary$Gene == "T", ]
  expect_equal(q$basis, "technical")
  expect_equal(ctrl$dCt, m_(d, "Ctrl", "T") - m_(d, "Ctrl", "R1"))
  expect_equal(ctrl$dCt.sd, sqrt(s_(d, "Ctrl", "T")^2 + s_(d, "Ctrl", "R1")^2))
  expect_equal(ctrl$dCt.sem, sqrt(s_(d, "Ctrl", "T")^2 / 3 + s_(d, "Ctrl", "R1")^2 / 3))
  expect_equal(ctrl$n, 3)
  expect_gt(ctrl$dCt.sd, ctrl$dCt.sem)

  # two reference genes: mean of the gene means; R2 has only two valid values in Ctrl
  q2 <- quantify(d, c("R1", "R2"))
  ctrl2 <- q2$summary[q2$summary$Sample == "Ctrl" & q2$summary$Gene == "T", ]
  expect_equal(ctrl2$dCt, m_(d, "Ctrl", "T") - mean(c(m_(d, "Ctrl", "R1"), m_(d, "Ctrl", "R2"))))
  expect_equal(ctrl2$dCt.sd, sqrt(s_(d, "Ctrl", "T")^2 + (s_(d, "Ctrl", "R1")^2 + s_(d, "Ctrl", "R2")^2) / 4))
  expect_equal(ctrl2$dCt.sem, sqrt(s_(d, "Ctrl", "T")^2 / 3 + (s_(d, "Ctrl", "R1")^2 / 3 + s_(d, "Ctrl", "R2")^2 / 2) / 4))
  # reference genes are not part of the result
  expect_false(any(c("R1", "R2") %in% q2$summary$Gene))
})

test_that("technical replicates: the replicate values average to the dCq and carry the noise of target and reference", {
  d <- tech_data()
  q <- quantify(d, c("R1", "R2"))
  for (smp in c("Ctrl", "Trt")) {
    u <- q$units$dCq[q$units$Sample == smp & q$units$Gene == "T"]
    expect_length(u, 3)
    expect_equal(mean(u), q$summary$dCt[q$summary$Sample == smp & q$summary$Gene == "T"])
  }
  # with as many reference as target values the replicate values have the SD of the table
  u <- quantify(d, "R1")$units
  ctrl <- u$dCq[u$Sample == "Ctrl" & u$Gene == "T"]
  target <- c(24.0, 24.3, 24.9); reference <- c(18.0, 18.2, 18.7)
  expect_equal(sd(ctrl), sqrt(sd(target)^2 + sd(reference)^2))
  expect_equal(ctrl, mean(target) - mean(reference) + (target - mean(target)) * sqrt(1 + var(reference) / var(target)))
  # the order of the wells does not matter (no pairing of target well j with reference well j)
  turned <- d
  i <- turned$Sample == "Ctrl" & turned$Gene == "R1"
  turned$Ct[i] <- rev(turned$Ct[i])
  expect_equal(quantify(turned, "R1")$units, u)
  # fewer reference values than target values: the values carry the uncertainty of a reference mean of two
  less <- d[!(d$Sample == "Ctrl" & d$Gene == "R1" & d$rp.num == "3"), ]
  ctrl <- quantify(less, "R1")$units
  ctrl <- ctrl$dCq[ctrl$Sample == "Ctrl" & ctrl$Gene == "T"]
  expect_equal(mean(ctrl), mean(target) - mean(c(18.0, 18.2)))
  expect_equal(var(ctrl) / 3, var(target) / 3 + var(c(18.0, 18.2)) / 2)
})

test_that("replicate_deviation(): spread of target and reference, independent of the order", {
  t <- c(24.0, 24.3, 24.9)
  expect_equal(replicate_deviation(t, 0.04 / 3), (t - mean(t)) * sqrt((var(t) + 0.04) / var(t)))
  expect_equal(replicate_deviation(rev(t), 0.04 / 3), rev(replicate_deviation(t, 0.04 / 3)))
  expect_equal(replicate_deviation(t, NA), t - mean(t))           # a single reference value: uncertainty unknown
  expect_equal(replicate_deviation(24.1, 0.01), 0)                 # one target value
  flat <- replicate_deviation(c(24, 24, 24), 0.01)                 # target without spread: the reference spread remains
  expect_equal(mean(flat), 0)
  expect_equal(var(flat), 3 * 0.01)
  expect_equal(replicate_deviation(c(24, 24), 0), c(0, 0))
})

test_that("the result tables agree with the ddCt package and label SD and SEM correctly", {
  d <- tech_data()
  x <- quietly(read.qPCRtable(d))
  for (refs in list("R1", c("R1", "R2"))) {
    tabs <- quietly(ddct_tables(x$data.ddct, "Ctrl", refs, d))
    pkg <- quietly(ddCt::elist(ddCt::ddCtExpression(x$data.ddct, calibrationSample = "Ctrl", housekeepingGenes = refs)))
    own <- quantify(d, refs)$summary
    for (smp in c("Ctrl", "Trt")) {
      a <- tabs$absolute[tabs$absolute$Sample == smp & tabs$absolute$Gene == "T", ]
      p <- pkg[pkg$Sample == smp & pkg$Detector == "T", ]
      o <- own[own$Sample == smp & own$Gene == "T", ]
      expect_equal(a$dCt, p$dCt)
      expect_equal(a$dCt.sem, p$dCt.error)      # the "error" of the ddCt package is a standard error
      expect_equal(o$dCt, p$dCt)                # ... and qRAT's own calculation gives the same numbers
      expect_equal(o$dCt.sem, p$dCt.error)
      expect_equal(a$dCt.sd, o$dCt.sd)
      expect_equal(a$expr, 2^-a$dCt)
      expect_equal(a$expr.sd, a$expr * log(2) * a$dCt.sd)
    }
    r <- tabs$relative[tabs$relative$Gene == "T", ]
    trt <- r[r$Sample == "Trt", ]; cal <- r[r$Sample == "Ctrl", ]
    p <- pkg[pkg$Sample == "Trt" & pkg$Detector == "T", ]
    expect_equal(trt$ddCt, p$ddCt)
    expect_equal(trt$FC, p$exprs)
    expect_equal(trt$ddCt.sem, p$ddCt.error)
    expect_equal(trt$FC.sem, p$level.err)
    a <- tabs$absolute[tabs$absolute$Gene == "T", ]
    expect_equal(trt$ddCt.sd, sqrt(a$dCt.sd[a$Sample == "Trt"]^2 + a$dCt.sd[a$Sample == "Ctrl"]^2))
    # the calibrator is the baseline
    expect_equal(c(cal$FC, cal$ddCt, cal$ddCt.sd, cal$ddCt.sem, cal$FC.sd), c(1, 0, 0, 0, 0))
    # replicate values on the ddCq scale
    expect_equal(mean(tabs$units_rel$q[tabs$units_rel$Sample == "Trt" & tabs$units_rel$Gene == "T"]), trt$ddCt)
  }
})

# three biological replicates per group with very different RNA input, technical triplicates
bio_data <- function() {
  set.seed(11)
  bio <- data.frame(Sample = rep(c("Control", "Treated"), each = 3), BioSample = paste0("animal", 1:6),
                    input = c(0, 1.5, -1.2, 0.8, -0.9, 2.0), effect = rep(c(0, -1), each = 3))
  rows <- lapply(seq_len(nrow(bio)), function(i) {
    data.frame(Sample = bio$Sample[i], BioSample = bio$BioSample[i], Gene = rep(c("REF", "GOI"), each = 3),
               Ct = c(18 + bio$input[i] + rnorm(3, 0, 0.05), 24 + bio$input[i] + bio$effect[i] + rnorm(1, 0, 0.1) + rnorm(3, 0, 0.05)))
  })
  d <- do.call(rbind, rows)
  d$Well <- paste0("A", seq_len(nrow(d)))
  d
}

test_that("biological replicates: every replicate is normalised with its own reference", {
  raw <- bio_data()
  agg <- aggregate_biological(raw)
  q <- quantify(agg, "REF")
  expect_equal(q$basis, "biological")
  expect_equal(nrow(q$units), 6)
  # dCq of animal1 = its mean target Cq minus its own mean reference Cq
  a1 <- raw[raw$BioSample == "animal1", ]
  expect_equal(q$units$dCq[q$units$unit == "animal1"], mean(a1$Ct[a1$Gene == "GOI"]) - mean(a1$Ct[a1$Gene == "REF"]))
  ctrl <- q$summary[q$summary$Sample == "Control", ]
  u <- q$units$dCq[q$units$Sample == "Control"]
  expect_equal(c(ctrl$dCt, ctrl$dCt.sd, ctrl$dCt.sem, ctrl$n), c(mean(u), sd(u), sd(u) / sqrt(3), 3))
  # the input differences between the animals (SD > 1 Cq) cancel out
  expect_lt(ctrl$dCt.sd, 0.3)
  expect_gt(sd(tapply(raw$Ct[raw$Gene == "GOI" & raw$Sample == "Control"], raw$BioSample[raw$Gene == "GOI" & raw$Sample == "Control"], mean)), 1)

  # a biological replicate without reference value has no dCq
  no_ref <- agg[!(agg$BioSample == "animal2" & agg$Gene == "REF"), ]
  q2 <- quantify(no_ref, "REF")
  expect_false("animal2" %in% q2$units$unit)
  expect_equal(q2$summary$n[q2$summary$Sample == "Control"], 2)
})

test_that("statistics: target genes only, on the replicate dCq values, same result as limma called directly", {
  raw <- bio_data()
  q <- quantify(aggregate_biological(raw), "REF")
  res <- calHTqPCR(q$units, "Control", 1, "BH", q$basis)
  expect_equal(res$basis, "biological")
  tab <- limma_table(res)
  expect_equal(tab$genes, "GOI")                 # the reference gene is not tested
  expect_equal(tab$Label, "Treated")
  # one target gene: limma cannot borrow variance from other genes, the test is the ordinary t-test
  u <- q$units
  tt <- t.test(u$dCq[u$Sample == "Treated"], u$dCq[u$Sample == "Control"], var.equal = TRUE)
  expect_equal(tab$t.test, unname(tt$statistic), tolerance = 1e-8)
  expect_equal(tab$p.value, tt$p.value, tolerance = 1e-8)
  expect_lt(tab$p.value, 0.05)                   # the two-fold difference is found despite the input differences
  expect_equal(tab$FC, 2^-(mean(u$dCq[u$Sample == "Treated"]) - mean(u$dCq[u$Sample == "Control"])))

  # paired comparison string and notes
  expect_equal(names(calHTqPCR(q$units, "Treated:Control", 2, "BH", q$basis)$contrast), "Treated vs Control")
  expect_match(calHTqPCR(q$units[!duplicated(q$units$Sample), ], "Control", 1, "BH", "biological")$note, "one biological replicate")
  expect_match(calHTqPCR(quantify(tech_data(), c("T", "R1", "R2"))$units, "Ctrl", 1, "BH")$note, "no target gene")
})

test_that("statistics keep the significance level when there is no difference (technical replicates)", {
  set.seed(5)
  runs <- 400
  hits <- 0
  for (i in seq_len(runs)) {
    d <- expand.grid(rp.num = as.character(1:3), Gene = c("ref", "g1", "g2", "g3"), Sample = c("A", "B"), stringsAsFactors = FALSE)
    noise <- c(ref = 0.3, g1 = 0.15, g2 = 0.3, g3 = 0.4)
    d$Ct <- 20 + rnorm(nrow(d), 0, noise[d$Gene])
    res <- limma_table(calHTqPCR(quantify(d, "ref")$units, "A", 1, "BH"))
    hits <- hits + (res$p.value[res$genes == "g1"] < 0.05)
  }
  # limma with three genes gives about 0.07 here
  expect_lt(hits / runs, 0.11)
})
