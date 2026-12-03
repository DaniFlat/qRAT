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
})
