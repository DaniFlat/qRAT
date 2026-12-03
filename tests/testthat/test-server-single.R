# Single plate workflow against the real server function (shiny::testServer).

test_that("results are complete: values without SD are kept, column n, SEM from real n", {
  quietly(testServer(server, {
    setup_single(session)
    # exclude 3 of the 4 ref G replicates of sample C (wells A1-A3) -> only 1 valid replicate, no SD
    session$setInputs(plotCtCard_selected = c("1", "2", "3"), apply_plate_selection = 1, useCqRange = FALSE, useRepSD = FALSE)
    d <- resultDdct()
    abs <- d$absolute
    rel <- d$relative

    # sample C: values are shown although the reference has no SD
    expect_equal(sum(abs$Sample == "C"), 7)
    expect_true(all(is.na(abs$dCt.sd[abs$Sample == "C"])))
    expect_true(any(rel$Sample == "T" & rel$Gene == "GOI 2"))

    valid <- setData()$data %>% dplyr::filter(!is.na(Ct)) %>% dplyr::count(Sample, Gene)
    chk <- merge(abs[, c("Sample", "Gene", "n")], valid, by = c("Sample", "Gene"), suffixes = c("", ".expected"))
    expect_equal(nrow(chk), nrow(abs))
    expect_equal(chk$n, chk$n.expected)

    session$setInputs(SamplePicker = unique(as.character(abs$Sample)), GenePicker = unique(as.character(abs$Gene)),
                      PlotData = "RQ", error_type = "sem")
    pd <- prepared_dCq_data()
    expect_equal(pd$err_col, "expr.sem")
    expect_true(all(pd$plot_df$expr.sem < pd$plot_df$expr.sd, na.rm = TRUE))   # SEM is smaller than SD
  }))
})

test_that("automatic filter removes the replicate furthest from the mean and keeps at least two", {
  quietly(testServer(server, {
    setup_single(session)
    # C / ref G: 21.08, 20.02, 19.11, 19.55 -> 21.08 removed, then 20.02 -> 19.11 and 19.55 remain
    ct <- setData()$data %>% dplyr::filter(Sample == "C", Gene == "ref G") %>% dplyr::pull(Ct)
    expect_equal(sort(ct[!is.na(ct)]), c(19.11, 19.55))
  }))
})

test_that("user selections survive a filter change (no re-sent input updates)", {
  quietly(testServer(server, {
    # record which input updates are actually sent; testServer only sees a snapshot of server
    # variables, so wrap send_if_changed in the live server environment
    srv_env <- environment(send_if_changed)
    orig_send <- srv_env$send_if_changed
    updates <- character(0)
    assign("send_if_changed", function(key, choices, update) {
      if (isTRUE(orig_send(key, choices, update))) updates <<- c(updates, key)
    }, envir = srv_env)

    setup_single(session)
    invisible(resultDdct())
    expect_true(all(c("Refs", "Mock_Comps", "SamplePickerDDCt") %in% updates))

    session$setInputs(Refs = c("ref G", "GOI 7"), SamplePickerDDCt = "T")
    invisible(resultDdct())
    updates <- character(0)
    session$setInputs(repDev = 0.5)
    invisible(resultDdct())
    expect_false(any(c("Refs", "Mock_Comps", "SamplePickerDDCt") %in% updates))
  }))
})

test_that("p-value adjustment uses the selected method", {
  quietly(testServer(server, {
    setup_single(session)
    expect_equal(limma_adjust_method("BH"), "BH")
    expect_equal(limma_adjust_method("Holm"), "holm")
    expect_equal(limma_adjust_method("Bonferroni"), "bonferroni")
    expect_equal(limma_adjust_method(""), "BH")

    adj <- sapply(c("BH", "Holm", "Bonferroni"), function(m) {
      session$setInputs(adjustMethod = m)
      calLimma()$adj.p.value
    })
    expect_false(identical(adj[, "BH"], adj[, "Holm"]))
    expect_true(all(adj[, "BH"] <= adj[, "Holm"] + 1e-12 & adj[, "Holm"] <= adj[, "Bonferroni"] + 1e-12, na.rm = TRUE))
  }))
})

test_that("limma runs for the plots only when significance labels are shown", {
  quietly(testServer(server, {
    setup_single(session, show_significanceDDCt = FALSE)
    session$setInputs(SamplePickerDDCt = c("C", "T"), GenePickerDDCt = unique(as.character(resultDdct()$relative$Gene)))
    expect_null(prepared_ddCq_data()$stats)
    session$setInputs(show_significanceDDCt = TRUE, ShowErrorBarDDCt = TRUE)
    expect_false(is.null(prepared_ddCq_data()$stats))
    expect_match(paste(output$ddctRelGraph2, collapse = ""), "\\*\\*\\*")
  }))
})

test_that("all single-plate outputs render", {
  quietly(testServer(server, {
    setup_single(session)
    session$setInputs(SamplePicker = "T", GenePicker = unique(as.character(resultDdct()$absolute$Gene)),
                      SamplePickerDDCt = c("C", "T"), GenePickerDDCt = unique(as.character(resultDdct()$relative$Gene)))
    for (o in c("dataSinglePlate", "plotCtCard", "plotCtDistrib", "dataSinglePlateBadRep", "SinglePlateFilterPlot",
                "SinglePlateBoxplot", "SinglePlateMIQEcheck", "countTable", "ddctAbsolute", "ddctRelative",
                "dcqPlot", "ddctRelGraph2", "resultLimma")) {
      expect_no_error(output[[o]], message = o)
    }
    expect_equal(nrow(lowReplicatesSP()), 0)   # the SD filter always keeps at least two replicates
    session$setInputs(plotCtCard_selected = c("1", "2", "3"), apply_plate_selection = 1, useCqRange = FALSE, useRepSD = FALSE)
    expect_equal(nrow(lowReplicatesSP()), 1)   # C / ref G with one replicate left
    expect_no_error(output$SinglePlateMIQEcheck)
  }))
})

test_that("plate view: clicked wells become manual exclusions", {
  quietly(testServer(server, {
    setup_single(session)
    session$setInputs(plotCtCard_selected = c("3", "9"), apply_plate_selection = 1)
    expect_equal(as.integer(excluded_rows()), c(3L, 9L))

    session$setInputs(useCqRange = FALSE, useRepSD = FALSE)
    ct <- setData()$data$Ct
    expect_true(all(is.na(ct[c(3, 9)])))
    expect_equal(sum(is.na(ct)), 2)
    expect_match(paste(output$plotCtCard, collapse = ""), '"selected":\\["3","9"\\]')
  }))
})

test_that("removing a sample group removes exactly that group", {
  quietly(testServer(server, {
    setup_single(session)
    session$setInputs(open_grouping_modal = 1)
    for (i in 1:3) session$setInputs(add_manual_group_btn = i)
    session$setInputs(remove_grp_btn_2 = 1)
    expect_equal(active_group_ids(), c("1", "3"))
  }))
})

test_that("report and settings file: content and round trip", {
  quietly(testServer(server, {
    setup_single(session)
    session$setInputs(SamplePicker = c("C", "T"), GenePicker = "GOI 1", SamplePickerDDCt = c("C", "T"), GenePickerDDCt = "GOI 1",
                      plotCtCard_selected = c("3", "9"), apply_plate_selection = 1, useCqRange = FALSE, useRepSD = FALSE)

    # report: one html file with parameters, tables and plots
    report <- paste(readLines(output$download_report, warn = FALSE), collapse = "\n")
    expect_match(report, "qRAT analysis report", fixed = TRUE)
    expect_match(report, "Cq range: off; replicate SD: off; at least 1 valid replicate(s) per sample and gene; 2 well(s) excluded by hand", fixed = TRUE)
    expect_match(report, "ddCq and fold change", fixed = TRUE)
    expect_match(report, "<svg", fixed = TRUE)

    # settings: saved state comes back after it was changed
    confirmedGrouping(list(`1` = list(name = "Pool", samples = c("C", "T"))))
    efficiencies(c(`GOI 1` = 92.5))
    saved <- jsonlite::read_json(output$save_settings)
    expect_equal(saved$workflow, "single")
    expect_equal(unlist(saved$excluded_rows), c(3L, 9L))
    expect_equal(saved$inputs$Refs, "ref G")

    tmp <- tempfile(fileext = ".json")
    file.copy(output$save_settings, tmp)
    excluded_rows(numeric(0)); confirmedGrouping(NULL); efficiencies(numeric(0))
    session$setInputs(load_settings = data.frame(name = "s.json", datapath = tmp))
    expect_equal(as.integer(excluded_rows()), c(3L, 9L))
    expect_equal(confirmedGrouping()[["1"]]$samples, c("C", "T"))
    expect_equal(efficiencies(), c(`GOI 1` = 92.5))

    # a file of the other workflow is refused
    wrong <- tempfile(fileext = ".json")
    jsonlite::write_json(list(app = "qRAT", workflow = "multi"), wrong, auto_unbox = TRUE)
    excluded_rows(numeric(0))
    session$setInputs(load_settings = data.frame(name = "w.json", datapath = wrong))
    expect_length(excluded_rows(), 0)
  }))
})

test_that("efficiency correction changes the fold change, 100 % does not", {
  quietly(testServer(server, {
    setup_single(session)
    base <- resultDdct()$relative
    efficiencies(c(`GOI 1` = 100))
    expect_equal(resultDdct()$relative$FC, base$FC)
    efficiencies(c(`GOI 1` = 90))
    corrected <- resultDdct()$relative
    expect_false(isTRUE(all.equal(corrected$FC[corrected$Gene == "GOI 1"], base$FC[base$Gene == "GOI 1"])))
    expect_equal(corrected$FC[corrected$Gene == "GOI 2"], base$FC[base$Gene == "GOI 2"])
  }))
})

test_that("replicate points and asymmetric error bars reach the plot", {
  quietly(testServer(server, {
    setup_single(session)
    session$setInputs(SamplePicker = c("C", "T"), GenePicker = c("GOI 1", "GOI 2"), PlotData = "RQ", error_type = "sd",
                      show_points = TRUE, asym_error = TRUE, ShowErrorBar = TRUE)
    d <- prepared_dCq_data()
    expect_equal(nrow(d$points), sum(d$plot_df$n))          # one point per valid replicate
    expect_setequal(unique(d$points$Gene), c("GOI 1", "GOI 2"))
    expect_true(all(d$plot_df$err_high - d$plot_df$expr > d$plot_df$expr - d$plot_df$err_low))
    p <- render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = "dCq", export_mode = TRUE, points = d$points)
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
  }))
})
