# What the quality views, the report, the ZIP download and the settings file say has to agree with what the
# analysis does (points from the review of version 0.8.1).

above_40 <- data.frame(Sample = "s", Gene = rep(c("a", "b", "c"), each = 2), Ct = c(30, 41, 41, 42, 30, 30.1))

test_that("a Cq above 40 counts as not detected, also when the Cq range rule is off", {
  off <- filter_wells(above_40, min_valid = 2)
  expect_equal(off$Reason, c("Fewer than 2 valid replicates", "Cq above 40", "Cq above 40", "Cq above 40", NA, NA))
  expect_true(all(is.na(off$Ct[1:4])))
  expect_equal(off$Cq, above_40$Ct)                       # the value of the file stays visible

  one <- filter_wells(above_40, min_valid = 1)
  expect_equal(one$Ct[1:2], c(30, NA))
  # with the rule switched on nothing changes: the value is outside the range
  expect_equal(filter_wells(above_40, cq_range = c(5, 35))$Reason[2], "Cq outside 5-35")

  # a group in which no well reached the limit of detection is "Not detected", not "removed"
  expect_equal(as.character(replicate_overview(off)$Status), c("No value", "Not detected", "OK"))
  expect_equal(reason_words("Cq above 40"), "Cq above 40")
})

test_that("the MIQE check lists the groups that the filter left with fewer than two valid wells", {
  low <- low_replicates(replicate_overview(filter_wells(above_40, min_valid = 2)))
  expect_equal(low$Gene, c("a", "b"))
  expect_equal(low$Valid, c(0L, 0L))
  expect_equal(low$Status, c("No value", "Not detected"))
  expect_named(low, c("Sample", "Gene", "Wells", "Valid", "Status"))
  expect_equal(nrow(low_replicates(replicate_overview(filter_wells(above_40[5:6, ])))), 0)

  expect_match(as.character(miqe_ui(low, "t")), "2 combination(s) of sample and gene have fewer than two valid", fixed = TRUE)
  expect_match(as.character(miqe_ui(low[0, ], "t")), "at least two valid technical replicates", fixed = TRUE)

  quietly(testServer(server, {
    # four wells per group, two of them removed in four groups: with "minimum 4" these groups have no value
    setup_single(session, minReps = "4")
    low <- lowReplicatesSP()
    expect_equal(nrow(low), 4)
    expect_true(all(low$Valid == 0 & low$Wells == 4))
    expect_match(as.character(output$SinglePlateMIQEcheck$html), "Fewer than 2 valid technical replicates", fixed = TRUE)
    session$setInputs(minReps = "2")
    expect_equal(nrow(lowReplicatesSP()), 0)
  }))
})

test_that("small SD and SEM values of dCq and ddCq are not shown as 0", {
  tab <- data.frame(dCt = 1.234, dCt.sd = 0.00412, dCt.sem = 0.1234, ddCt.sd = 0, ddCt.sem = 0.0456)
  shown <- display_numbers(tab)
  expect_equal(shown$dCt, 1.23)
  expect_equal(shown$dCt.sd, 0.0041)
  expect_equal(shown$dCt.sem, 0.12)
  expect_equal(shown$ddCt.sd, 0)
  expect_equal(shown$ddCt.sem, 0.046)
})

test_that("the report shows a missing value as an empty cell and names pairs by their samples", {
  html <- as.character(report_table(data.frame(Sample = c("a", NA), `Mean Cq` = c(NA, 21.456), check.names = FALSE)))
  expect_match(html, "<th>Mean Cq</th>", fixed = TRUE)
  expect_match(html, "<td>21.456</td>", fixed = TRUE)
  expect_no_match(html, ">NA<", fixed = TRUE)
  expect_equal(describe_pairs(list(c("WT T1", "WT C"), "WT T2", c("M T1", "M C"))), "WT T1 vs WT C; M T1 vs M C")
  expect_equal(describe_pairs(list()), "none")
})

test_that("the settings file keeps the pairs of Multiple paired Comparisons", {
  quietly(testServer(server, {
    setup_multi(session, compTypeM = "Multiple paired Comparisons")
    session$setInputs(RefsM = "ref G", MockM = "WT C")
    session$setInputs(add_btnM = 1, CompsMultipleM1 = c("WT T1", "WT C"))
    session$setInputs(add_btnM = 2, CompsMultipleM2 = c("WT T2", "WT C"))
    expect_equal(listOfCompsMultipleM(), "WT.T1:WT.C,WT.T2:WT.C")
    samples <- unique(as.character(resultDdctMulti()$multiRelative$Sample))
    genes <- unique(as.character(resultDdctMulti()$multiRelative$Gene))
    session$setInputs(SamplePickerMulti = samples, GenePickerMulti = genes, SamplePickerDDCtMulti = samples, GenePickerDDCtMulti = genes)
    saved <- jsonlite::read_json(output$save_settingsMulti)
    expect_equal(lapply(saved$paired_comparisons, unlist), list(c("WT T1", "WT C"), c("WT T2", "WT C")))
    report <- paste(readLines(output$download_reportMulti, warn = FALSE), collapse = " ")
    expect_match(report, "paired: WT T1 vs WT C; WT T2 vs WT C", fixed = TRUE)
    tmp <- tempfile(fileext = ".json")
    file.copy(output$save_settingsMulti, tmp)
    without <- tempfile(fileext = ".json")
    saved$paired_comparisons <- NULL
    jsonlite::write_json(saved, without, auto_unbox = TRUE, null = "null")

    # other boxes on screen, then the file is loaded: the saved pairs count at once
    session$setInputs(rm_btnM = 1, CompsMultipleM1 = "WT T3", CompsMultipleM2 = NULL)
    expect_null(listOfCompsMultipleM())
    session$setInputs(load_settingsMulti = data.frame(name = "s.json", datapath = tmp))
    expect_equal(listOfCompsMultipleM(), "WT.T1:WT.C,WT.T2:WT.C")
    # the browser reports the restored selection; from then on a box follows the user again
    session$setInputs(CompsMultipleM1 = c("WT T1", "WT C"), CompsMultipleM2 = c("WT T2", "WT C"))
    session$setInputs(CompsMultipleM1 = c("WT T3", "WT C"))
    expect_equal(listOfCompsMultipleM(), "WT.T3:WT.C,WT.T2:WT.C")

    # a settings file saved before 0.8.1 has no pairs: the boxes on screen stay
    session$setInputs(load_settingsMulti = data.frame(name = "old.json", datapath = without))
    expect_equal(listOfCompsMultipleM(), "WT.T3:WT.C,WT.T2:WT.C")
  }))
})

test_that("a reference gene ranking is dropped when the data behind it changes", {
  quietly(testServer(server, {
    setup_single(session)
    expect_error(validationResults())                         # nothing run yet
    session$setInputs(ref_candidates = c("ref G", "GOI 1", "GOI 2"), ref_method = "geNorm", run_val_btn = 1)
    expect_equal(nrow(validationResults()), 3)
    session$setInputs(axis_text_size = 14, Refs = "GOI 1")    # settings that leave the data alone
    expect_equal(nrow(validationResults()), 3)
    session$setInputs(repDev = 2)                             # another filter: other wells are used
    expect_error(validationResults(), "click Run Validation again")
    session$setInputs(run_val_btn = 2)
    expect_equal(nrow(validationResults()), 3)
  }))
})

test_that("report and ZIP: numbers as in the app, all digits in the csv files", {
  skip_if_not_installed("zip")
  quietly(testServer(server, {
    setup_single(session)
    genes <- unique(as.character(resultDdct()$relative$Gene))
    session$setInputs(SamplePicker = c("C", "T"), GenePicker = genes, SamplePickerDDCt = c("C", "T"), GenePickerDDCt = genes,
                      PlotDataDDCt = "Fold Change", ShowErrorBarDDCt = TRUE, error_typeDDCt = "sem", scaleDDCt = "log2")
    report <- paste(readLines(output$download_report, warn = FALSE), collapse = " ")
    expect_match(report, "RQ; no error bars", fixed = TRUE)
    expect_match(report, "Fold Change; error bars: SEM of the ddCq value, carried over to the ratio (asymmetric); log2 axis", fixed = TRUE)
    expect_match(report, "<th>Wells measured</th>", fixed = TRUE)
    # the result tables of the report are rounded as in the app
    shown <- display_numbers(resultDdct()$relative)
    expect_match(report, paste0("<td>", format(shown$ddCt[shown$Sample == "T"][1], scientific = FALSE), "</td>"), fixed = TRUE)

    out <- file.path(tempdir(), "qrat_zip_values")
    unlink(out, recursive = TRUE)
    zip::unzip(output$download_all, exdir = out)
    stats <- utils::read.csv(file.path(out, "table_statistics_limma.csv"))
    expect_type(stats$p.value, "double")
    expect_equal(sort(stats$p.value), sort(calLimma()$p.value), tolerance = 1e-12)
    expect_named(utils::read.csv(file.path(out, "table_replicate_values.csv")), c("Scale", "Sample", "Gene", "Replicate", "Value"))
    expect_equal(utils::read.csv(file.path(out, "table_dcq_and_relative_quantity.csv"))$RQ, resultDdct()$absolute$expr, tolerance = 1e-12)
  }))
})

test_that("the reference line is inside the plot when all values lie on one side of it", {
  layer_of <- function(p, geom) ggplot2::ggplot_build(p)$data[[which(vapply(p$layers, function(l) inherits(l$geom, geom), logical(1)))[1]]]
  quietly(testServer(server, {
    setup_single(session)
    session$setInputs(SamplePickerDDCt = "T", GenePickerDDCt = "GOI 1", PlotDataDDCt = "Fold Change",
                      scaleDDCt = "normal", PlotTypeDDCt = "Dot Plot", show_ref_lineDDCt = TRUE)
    d <- prepared_ddCq_data()
    expect_gt(min(d$plot_df$FC), 100)
    y_range <- function() {
      p <- render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = "ddCq", export_mode = TRUE)
      list(range = ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y.range, line = layer_of(p, "GeomHline")$yintercept)
    }
    linear <- y_range()
    expect_equal(linear$line, 1)
    expect_lt(linear$range[1], 1)
    # logarithmic axis with bars: they start below the line
    session$setInputs(scaleDDCt = "log2", PlotTypeDDCt = "Bar Chart")
    log_axis <- y_range()
    expect_gt(log_axis$line, log_axis$range[1])
    expect_lt(log_axis$line, log_axis$range[2])
  }))
})
