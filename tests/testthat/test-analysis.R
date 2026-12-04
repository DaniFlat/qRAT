# Calculation functions of R/analysis.R that do not need a running session.

small_plate <- function() {
  data.frame(
    Well = paste0("A", 1:8),
    Sample = rep(c("Ctrl", "Trt"), each = 4),
    Gene = rep(rep(c("T", "R"), each = 2), 2),
    Ct = c(24.0, 24.2, 18.0, 18.2,   21.1, 20.9, 18.5, 18.3),
    rp.num = rep(c("1", "2"), 4),
    stringsAsFactors = FALSE
  )
}

test_that("efficiency correction equals the Pfaffl ratio", {
  d <- small_plate()
  eff <- c(T = 90, R = 95)
  corrected <- apply_efficiency(d, eff)
  x <- quietly(read.qPCRtable(corrected, na.value = Inf))
  tabs <- quietly(ddct_tables(x$data.ddct, "Ctrl", "R", corrected, na.value = Inf))
  fc <- tabs$relative$FC[tabs$relative$Sample == "Trt" & tabs$relative$Gene == "T"]

  m <- function(s, g) mean(d$Ct[d$Sample == s & d$Gene == g])
  pfaffl <- 1.90^(m("Ctrl", "T") - m("Trt", "T")) / 1.95^(m("Ctrl", "R") - m("Trt", "R"))
  expect_equal(fc, pfaffl, tolerance = 1e-8)
  expect_equal(tabs$relative$n[tabs$relative$Sample == "Trt"], 2)
})

test_that("an efficiency of 100 % and unnamed genes leave the Cq values unchanged", {
  d <- small_plate()
  expect_equal(apply_efficiency(d, c(T = 100))$Ct, d$Ct)
  expect_equal(apply_efficiency(d, c(other = 80))$Ct, d$Ct)
  only_t <- apply_efficiency(d, c(T = 90))
  expect_equal(only_t$Ct[d$Gene == "R"], d$Ct[d$Gene == "R"])
  expect_equal(only_t$Ct[d$Gene == "T"], d$Ct[d$Gene == "T"] * log2(1.9))
})

test_that("values above the Cq limit are removed before the correction", {
  d <- small_plate()
  d$Ct[1] <- 41
  expect_true(is.na(apply_efficiency(d, c(T = 110))$Ct[1]))
})

test_that("BestKeeper ranks by the variation of the Cq values", {
  ct <- cbind(stable = c(20.0, 20.1, 19.9, 20.0, 20.1),
              medium = c(22.0, 22.6, 21.5, 22.3, 21.8),
              noisy  = c(25.0, 27.5, 23.0, 26.4, 24.1))
  rownames(ct) <- paste0("S", 1:5)
  res <- run_bestkeeper(ct)
  expect_equal(res$Gene, c("stable", "medium", "noisy"))
  expect_equal(res$Rank, 1:3)
  expect_equal(res$SD[1], mean(abs(ct[, "stable"] - mean(ct[, "stable"]))))
  expect_true(all(abs(res$r) <= 1))
  expect_error(run_bestkeeper(ct[1:2, ]))
  expect_identical(stability_ranking(ct, "BestKeeper"), res)
  expect_true("M" %in% names(stability_ranking(ct, "geNorm")))
})

test_that("plot data: SD or SEM column and the selection of samples and genes", {
  tab <- data.frame(Sample = c("A", "A", "B"), Gene = c("g1", "g2", "g1"), dCt = c(1, 2, 3), dCt.sd = c(0.2, 0.4, 0.6), dCt.sem = c(0.1, 0.2, 0.2),
                    `-dCq` = c(-1, -2, -3), expr = 2^-c(1, 2, 3), expr.sd = c(0.1, 0.1, 0.1), expr.sem = c(0.05, 0.05, 0.05), n = c(4, 4, 9), check.names = FALSE)
  d <- plot_data(tab, "absolute", samples = c("A", "B"), genes = "g1", data_pick = "dCq", error_type = "sem")
  expect_equal(d$plot_df$Sample, c("A", "B"))
  expect_equal(d$err_col, "dCt.sem")                       # the SEM column of the table, not SD / sqrt(n)
  expect_equal(d$plot_df[[d$err_col]], c(0.1, 0.2))
  expect_equal(d$plot_df$err_high, c(1.1, 3.2))
  expect_equal(plot_data(tab, "absolute", c("A", "B"), "g1", "RQ", "sem")$err_col, "expr.sem")
  expect_equal(plot_data(tab, "absolute", c("A", "B"), "g1", "dCq", "sd")$err_col, "dCt.sd")
  neg <- plot_data(tab, "absolute", samples = "A", genes = c("g1", "g2"), data_pick = "-dCq")
  expect_equal(neg$plot_df[[neg$col_val]], c(-1, -2))
})

test_that("instrument export layouts are recognised", {
  write <- function(lines) { f <- tempfile(fileext = ".txt"); writeLines(lines, f); f }

  # QuantStudio/StepOne layout: run information, "Well" is a running number, "Well Position" the well
  quantstudio <- write(c(
    "* Block Type = 96well", "* Experiment Name = test", "", "[Results]",
    "Well\tWell Position\tOmit\tSample Name\tTarget Name\tTask\tReporter\tQuencher\tCT\tCt Mean",
    "1\tA1\tfalse\tctrl\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.21\t18.25",
    "2\tA2\tfalse\tctrl\tGAPDH\tUNKNOWN\tSYBR\tNone\tUndetermined\t18.25"
  ))
  rd <- read_plate_file(quantstudio, "auto")
  expect_null(rd$error)
  expect_equal(rd$data$Well, c("A1", "A2"))
  expect_equal(rd$data$Sample, c("ctrl", "ctrl"))
  expect_equal(rd$data$Gene, c("GAPDH", "GAPDH"))
  expect_equal(as.character(rd$data$Ct), c("18.21", "Undetermined"))

  # Bio-Rad CFX layout: empty first column, zero-padded wells
  cfx <- write(c(",Well,Fluor,Target,Content,Sample,Cq,Cq Mean", ",A01,SYBR,ACT,Unkn,S1,21.5,21.4", ",A02,SYBR,ACT,Unkn,S1,21.3,21.4"))
  rd <- read_plate_file(cfx, "auto")
  expect_equal(rd$data$Well, c("A01", "A02"))
  expect_equal(rd$data$Gene, c("ACT", "ACT"))
  expect_equal(rd$data$Ct, c(21.5, 21.3))

  # semicolon separated with "Pos" and "Cp"
  other <- write(c("Run: 12", "Pos;Name;Gene Name;Cp", "B1;x;g1;25,1", "B2;y;g1;26,0"))
  rd <- read_plate_file(other, "auto")
  expect_equal(rd$data$Well, c("B1", "B2"))
  expect_equal(rd$data$Sample, c("x", "y"))

  # a required column is missing
  rd <- read_plate_file(write(c("Well,Sample,Cq", "A1,s,20")), "auto")
  expect_null(rd$data)
  expect_equal(rd$missing, "Gene")
})

test_that("asymmetric error bars and replicate points follow the dCq values", {
  tab <- data.frame(Sample = c("A", "B"), Gene = c("g", "g"), dCt = c(1, 3), dCt.sd = c(0.5, 0.2), dCt.sem = c(0.3, 0.1),
                    `-dCq` = c(-1, -3), expr = 2^-c(1, 3), expr.sd = c(0.1, 0.1), expr.sem = c(0.05, 0.05), n = c(2, 2), check.names = FALSE)
  sym <- plot_data(tab, "absolute", c("A", "B"), "g", "RQ")$plot_df
  expect_equal(sym$err_low, sym$expr - sym$expr.sd)
  asym <- plot_data(tab, "absolute", c("A", "B"), "g", "RQ", asymmetric = TRUE)$plot_df
  expect_equal(asym$err_low, 2^-(c(1, 3) + c(0.5, 0.2)))
  expect_equal(asym$err_high, 2^-(c(1, 3) - c(0.5, 0.2)))
  expect_equal(plot_data(tab, "absolute", c("A", "B"), "g", "RQ", "sem", asymmetric = TRUE)$plot_df$err_high, 2^-(c(1, 3) - c(0.3, 0.1)))
  # on the dCq scale the option has no effect
  dcq <- plot_data(tab, "absolute", c("A", "B"), "g", "dCq", asymmetric = TRUE)$plot_df
  expect_equal(dcq$err_high, c(1.5, 3.2))

  units <- data.frame(Sample = c("A", "A", "B", "B"), Gene = "g", unit = c("1", "2", "1", "2"), q = c(0.5, 1.5, 2.8, 3.2))
  expect_equal(replicate_points(units, "dCq")$value, c(0.5, 1.5, 2.8, 3.2))
  expect_equal(replicate_points(units, "-dCq")$value, -c(0.5, 1.5, 2.8, 3.2))
  # the bar (2^-dCq) is the geometric mean of the replicate values
  rq <- replicate_points(units, "RQ")
  expect_equal(exp(tapply(log(rq$value), rq$Sample, mean)), c(A = 2^-1, B = 2^-3), ignore_attr = TRUE)
  # ddCq: the calibrator is the baseline and gets no points
  expect_equal(replicate_points(units, "Fold Change", baseline = "A")$Sample, c("B", "B"))
  expect_equal(replicate_points(units, "ddCt", baseline = "A")$value, c(2.8, 3.2))
  expect_equal(nrow(replicate_points(units, "ddCt", baseline = NULL)), 4)
})

test_that("small relative quantities and fold changes are not shown as 0", {
  expect_equal(display_number(c(154.5218, 0.00095871, -0.012344, 0, NA, 1)), c(154.522, 0.000959, -0.0123, 0, NA, 1))
  expect_equal(display_number(c(11.84236, 0.0065432), 4), c(11.8424, 0.006543))

  tab <- data.frame(Sample = "s", Gene = "g", dCt = 10.0288, dCt.sd = 0.2204, expr = 0.00095871, expr.sd = 0.00014641, expr.sem = 0.0000845,
                    FC = 154.5218, FC.sd = 0.0043219, n = 3L)
  shown <- display_numbers(tab)
  expect_equal(shown$dCt, 10.03)                      # Cq scale: two decimals
  expect_equal(shown$dCt.sd, 0.22)
  expect_equal(shown$expr, 0.000959)                  # ratios below 1: three significant digits
  expect_equal(shown$expr.sd, 0.000146)
  expect_equal(shown$expr.sem, 0.0000845)
  expect_equal(shown$FC, 154.52)
  expect_equal(shown$FC.sd, 0.00432)
  expect_equal(shown$n, 3L)

  html <- as.character(report_table(data.frame(RQ = c(0.00095871, 12.34567, NA))))
  expect_match(html, "<td>0.000959</td>", fixed = TRUE)
  expect_match(html, "<td>12.346</td>", fixed = TRUE)
})

test_that("a comparison that cannot be tested says so instead of leaving an empty row", {
  expect_equal(signif_column(c(0.00001, 0.2, NA), c(0.00002, 0.3, NA)), c("****", "ns", "not tested"))
  tab <- data.frame(group1 = "T", group2 = "C", genes = c("g1", "g2"), FC = c(2, NA), t.test = c(-3, NA),
                    p.value = c(0.01, NA), adj.p.value = c(0.02, NA))
  expect_equal(limma_display(tab)$significance, c("*", "not tested"))
  global <- data.frame(Gene = c("g1", "g2"), Statistic = c(8, NA), p.value = c(0.004, NA), adj.p.value = c(0.008, NA))
  expect_equal(global_display(global)$significance, c("**", "not tested"))
})

test_that("filter reasons within a sentence keep the spelling 'Cq'", {
  expect_equal(reason_words(c("Cq outside 5-30", "No Cq value", "Replicate variability")),
               c("Cq outside 5-30", "no Cq value", "replicate variability"))
})

test_that("the calibration factors have the same column names in the app and in the report", {
  offsets <- data.frame(PlateNumber = 1:2, Plate_IPC_Mean = c(19.48, 20.06), Mean = c(-0.29, 0.29), Genes = 1L)
  shown <- calibration_factor_table(offsets)
  expect_equal(names(shown), c("Plate", "IPC Mean Cq", "Calibration Factor", "Genes"))
  expect_equal(shown$`Calibration Factor`, offsets$Mean)
})

test_that("the comparison reference follows the calibrator as long as both were the same sample", {
  expect_true(follows_calibrator("con", "BaSu", last = "BaSu"))
  expect_true(follows_calibrator("con", "", last = NULL))
  expect_true(follows_calibrator("con", NULL))
  expect_false(follows_calibrator("con", "PsPut", last = "BaSu"))      # another comparison reference was chosen
  expect_false(follows_calibrator("con", "con", last = "BaSu"))
  expect_false(follows_calibrator("", "BaSu", last = "BaSu"))
  # a settings file is loaded as saved, also with two different samples; later changes are followed again
  expect_false(follows_calibrator("con", "BaSu", last = "BaSu", saved_mock = "con", saved_comps = "BaSu"))
  expect_true(follows_calibrator("PsPut", "con", last = "con", saved_mock = "con", saved_comps = "con"))
})
