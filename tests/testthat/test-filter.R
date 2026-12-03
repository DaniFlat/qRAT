# The quality filter: one set of rules plus the wells excluded by hand, and the status of every replicate group.

wells <- function(ct, sample = "S", gene = "G") {
  data.frame(Well = paste0("A", seq_along(ct)), Sample = sample, Gene = gene, Ct = ct, stringsAsFactors = FALSE)
}

test_that("two of three replicates without Cq: the remaining well gives no value unless single values are allowed", {
  d <- wells(c(NA, NA, 29))
  strict <- filter_wells(d, cq_range = c(5, 35), max_sd = 0.3, min_valid = 2)
  expect_true(all(is.na(strict$Ct)))
  expect_equal(strict$Reason, c("No Cq value", "No Cq value", "Fewer than 2 valid replicates"))
  expect_equal(strict$Cq, c(NA, NA, 29))                       # the value of the file is kept for the table

  lenient <- filter_wells(d, cq_range = c(5, 35), max_sd = 0.3, min_valid = 1)
  expect_equal(lenient$Ct, c(NA, NA, 29))
  expect_equal(lenient$Reason, c("No Cq value", "No Cq value", NA))
  # the wells without Cq are not removed by a rule: with all rules off the result is the same
  expect_equal(filter_wells(d)$Ct, lenient$Ct)

  # a design with one well per sample is not affected by the minimum
  single <- filter_wells(wells(27.5), min_valid = 3)
  expect_equal(single$Ct, 27.5)
  expect_true(is.na(single$Reason))
})

test_that("every well gets the first reason that applies; rules and manual exclusions work together", {
  d <- wells(c(NA, 20.0, 20.1, 20.2, 24.0, 38))
  out <- filter_wells(d, cq_range = c(5, 35), max_sd = 0.3, excluded = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE), min_valid = 2)
  expect_equal(out$Reason, c("No Cq value", "Excluded manually", NA, NA, "Replicate variability", "Cq outside 5-35"))
  expect_equal(out$Ct, c(NA, NA, 20.1, 20.2, NA, NA))
  expect_false(any(out$sd_above_limit))

  # a rule that is switched off removes nothing
  expect_equal(filter_wells(d, max_sd = 0.3)$Reason[6], "Replicate variability")
  expect_true(is.na(filter_wells(d, cq_range = c(5, 35))$Reason[5]))
  # the manual exclusion can leave too few replicates
  few <- filter_wells(wells(c(20, 20.1, 20.2)), excluded = c(TRUE, TRUE, FALSE), min_valid = 2)
  expect_equal(few$Reason, c("Excluded manually", "Excluded manually", "Fewer than 2 valid replicates"))

  # groups are filtered separately
  two <- rbind(wells(c(20, 20.1, 25)), wells(c(25, 25.1, 25.2), gene = "H"))
  expect_equal(which(!is.na(filter_wells(two, max_sd = 0.3)$Reason)), 3L)
})

test_that("two discordant replicates are kept and marked; the overview names the status of every group", {
  d <- rbind(wells(c(24, 29, NA), "kept"), wells(c(20, 20.1, 20.2), "ok"), wells(c(NA, NA, NA), "none"),
             wells(c(NA, NA, 29), "few"), wells(c(NA, 21, 36), "one"), wells(22, "single well"))
  checked <- filter_wells(d, cq_range = c(5, 35), max_sd = 0.3, min_valid = 1)
  expect_equal(checked$sd_above_limit[1:3], c(TRUE, TRUE, FALSE))
  o <- replicate_overview(checked)
  expect_equal(o$Sample, c("kept", "ok", "none", "few", "one", "single well"))
  expect_equal(as.character(o$Status), c("SD above limit", "OK", "Not detected", "Single value", "Single value", "OK"))
  expect_equal(o$Wells, c(3L, 3L, 3L, 3L, 3L, 1L))
  expect_equal(o$Valid, c(2L, 3L, 0L, 1L, 1L, 1L))
  expect_equal(o$Mean[1:2], c(26.5, 20.1))
  expect_equal(o$SD[2], 0.1)

  strict <- replicate_overview(filter_wells(d, cq_range = c(5, 35), max_sd = 0.3, min_valid = 2))
  expect_equal(as.character(strict$Status), c("SD above limit", "OK", "Not detected", "No value", "No value", "OK"))
  expect_s3_class(replicate_overview_plot(strict), "girafe")
  # the legend explains all five states with their colour, also the one that does not occur here ("Single value")
  svg <- toupper(replicate_overview_plot(strict)$x$html)
  for (colour in c("#CFE8D5", "#F6D28B", "#F3B48A", "#D9D9D9", "#E08A8A")) expect_match(svg, colour, fixed = TRUE)
  expect_equal(nrow(replicate_overview(checked[0, ])), 0)
})

test_that("app: rules and manual exclusions are combined, the minimum of valid replicates removes single values", {
  quietly(testServer(server, {
    setup_single(session)
    automatic <- setData()
    expect_setequal(unique(automatic$badReplicates$Reason), "Replicate variability")
    n_auto <- nrow(automatic$badReplicates)

    # a well excluded by hand is removed in addition to the wells removed by the rules
    kept <- which(!is.na(automatic$data$Ct))[1]
    session$setInputs(plotCtCard_selected = as.character(kept), apply_plate_selection = 1)
    both <- setData()
    expect_true("Excluded manually" %in% both$badReplicates$Reason)
    expect_true(all(c("Excluded manually", "Replicate variability") %in% both$badReplicates$Reason))
    session$setInputs(SamplePicker = c("C", "T"), GenePicker = "GOI 1", SamplePickerDDCt = c("C", "T"), GenePickerDDCt = "GOI 1")
    report <- paste(readLines(output$download_report, warn = FALSE), collapse = " ")
    expect_match(report, "Cq 5 to 35; replicate SD up to 0.3; at least 1 valid replicate(s) per sample and gene; 1 well(s) excluded by hand", fixed = TRUE)
    expect_match(report, "Replicate groups that need a look", fixed = TRUE)
    expect_equal(nrow(both$overview), nrow(unique(both$data[c("Sample", "Gene")])))
    for (o in c("SinglePlateOverviewPlot", "SinglePlateOverviewTable", "dataSinglePlateBadRep", "summarySingle")) {
      expect_no_error(output[[o]], message = o)
    }

    # C / ref G: three of four wells excluded by hand -> one value left
    session$setInputs(useCqRange = FALSE, useRepSD = FALSE, plotCtCard_selected = c("1", "2", "3"), apply_plate_selection = 2, minReps = "1")
    expect_equal(sum(!is.na(setData()$data$Ct[1:4])), 1)
    expect_true(any(resultDdct()$absolute$Sample == "C"))
    session$setInputs(minReps = "2")
    d <- setData()
    expect_true(all(is.na(d$data$Ct[1:4])))
    expect_equal(d$badReplicates$Reason[d$badReplicates$Well == "A4"], "Fewer than 2 valid replicates")
    expect_equal(as.character(d$overview$Status[d$overview$Sample == "C" & d$overview$Gene == "ref G"]), "No value")
    expect_false(any(resultDdct()$absolute$Sample == "C"))       # no reference value, no dCq for this sample
  }))
  quietly(testServer(server, {
    setup_multi(session)
    d <- multiData()
    expect_true("PlateNumber" %in% names(d$overview))             # replicates are compared within a plate
    expect_no_error(output$MultiplePlatesOverviewPlot)
    expect_no_error(output$MultiplePlatesOverviewTable)
  }))
})

test_that("a settings file with the filter modes auto/manual gives the analysis of these modes", {
  old_file <- function(mode, excluded) {
    f <- tempfile(fileext = ".json")
    jsonlite::write_json(list(app = "qRAT", format = 1, workflow = "single", files = list("single_plate.csv"),
                              inputs = list(filterMode = mode, maxCt = c(5, 35), repDev = 0.3),
                              excluded_rows = as.list(excluded), grouping = NULL, efficiencies = list()),
                         f, auto_unbox = TRUE, null = "null")
    data.frame(name = "old.json", datapath = f)
  }
  quietly(testServer(server, {
    setup_single(session)
    kinds <- settings_inputs(workflow_ids$single)
    expect_equal(unname(kinds[c("useCqRange", "useRepSD", "minReps")]), c("switch", "switch", "select"))
    expect_false("filterMode" %in% names(kinds))

    # "manual": only the exclusions, no rules, single values allowed
    session$setInputs(load_settings = old_file("manual", c(3L, 9L)))
    expect_equal(as.integer(excluded_rows()), c(3L, 9L))
    expect_equal(restored("useCqRange", "not set", "FALSE"), "FALSE")   # restored() reads the loaded values
    expect_equal(restored("minReps", "not set", c("1", "2", "3")), "1")
    # "auto": the rules; the exclusions stored in the file are not applied
    session$setInputs(load_settings = old_file("auto", c(3L, 9L)))
    expect_length(excluded_rows(), 0)
    expect_equal(restored("useRepSD", "not set", "TRUE"), "TRUE")
    expect_equal(jsonlite::read_json(output$save_settings)$format, 2)
  }))
})
