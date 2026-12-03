# Publication figures: significance brackets, the values behind a plot, figure sizes and the ZIP export.

bars <- function() {
  d <- expand.grid(Gene = c("G1", "G2"), Sample = c("C", "T1", "T2"), stringsAsFactors = FALSE)
  d$value <- c(1, 1, 4, 0.5, 8, 1.1)
  d$top <- d$value * 1.1
  d$Sample <- factor(d$Sample, levels = c("C", "T1", "T2"))
  d
}
tests_against_control <- function(adj) {
  data.frame(genes = rep(c("G1", "G2"), 2), group1 = rep(c("T1", "T2"), each = 2), group2 = "C", adj.p.value = adj, stringsAsFactors = FALSE)
}

test_that("brackets connect the bars of the two samples compared, per gene, and only if significant", {
  b <- significance_brackets(bars(), tests_against_control(c(0.001, 0.03, 0.00001, 0.6)))
  expect_equal(b$labels$label, c("***", "*", "****"))            # G2 in T2 (0.6) is not drawn
  expect_setequal(b$labels$Gene, c("G1", "G2"))
  # two genes share the dodge width of 0.9: G1 at -0.225, G2 at +0.225 around the sample
  g1_t1 <- b$segments[b$segments$Gene == "G1" & b$segments$xend - b$segments$x != 0, ][1, ]
  expect_equal(sort(c(g1_t1$x, g1_t1$xend)), c(1 - 0.225, 2 - 0.225))
  g2_t1 <- b$segments[b$segments$Gene == "G2" & b$segments$xend - b$segments$x != 0, ][1, ]
  expect_equal(sort(c(g2_t1$x, g2_t1$xend)), c(1 + 0.225, 2 + 0.225))
  # every bracket lies above the highest bar and no two brackets share a height
  expect_true(all(b$labels$y > max(bars()$top)))
  expect_equal(anyDuplicated(b$labels$y), 0L)
  expect_true(all(b$labels$room > b$labels$y))
  # three segments per bracket: foot, line, foot
  expect_equal(nrow(b$segments), 9)
})

test_that("brackets: one panel per gene, logarithmic axis, nothing to draw", {
  facet <- significance_brackets(bars(), tests_against_control(c(0.001, 0.03, 0.00001, 0.6)), faceted = TRUE)
  horizontal <- facet$segments[facet$segments$x != facet$segments$xend, ]
  expect_true(all(horizontal$x %in% 1:3 & horizontal$xend %in% 1:3))   # bars are centred on the sample
  # G2 has its own panel: its bracket starts above the highest G2 bar, not above the highest bar of the plot
  expect_lt(facet$labels$y[facet$labels$Gene == "G2"], 2)

  log_b <- significance_brackets(bars(), tests_against_control(c(0.001, 0.03, 0.00001, 0.6)), log_axis = TRUE)
  ratios <- sort(log_b$labels$y) / max(bars()$top)
  expect_equal(ratios[2] / ratios[1], ratios[3] / ratios[2])            # equal steps on the log axis
  expect_true(all(log_b$segments$y > 0))

  expect_null(significance_brackets(bars(), tests_against_control(c(0.2, 0.3, 0.4, 0.6))))
  expect_null(significance_brackets(bars(), NULL))
  hidden <- bars()[bars()$Sample != "T1", ]                              # a compared sample is not shown in the plot
  expect_equal(nrow(significance_brackets(hidden, tests_against_control(c(0.001, 0.03, 0.00001, 0.01)))$labels), 2)
})

test_that("the statistics table names both samples of a comparison", {
  quietly(testServer(server, {
    setup_single(session)
    tab <- calLimma()
    expect_equal(unique(tab$group1), "T")
    expect_equal(unique(tab$group2), "C")
    shown <- limma_display(tab)
    expect_equal(names(shown), c("Comparison", "Gene", "Fold Change", "t", "p.value", "adj.p.value", "significance"))
    expect_equal(unique(shown$Comparison), "T vs C")

    # the plot shows brackets instead of stars
    session$setInputs(SamplePickerDDCt = c("C", "T"), GenePickerDDCt = unique(as.character(resultDdct()$relative$Gene)),
                      show_significanceDDCt = TRUE, signif_styleDDCt = "brackets", scaleDDCt = "log2")
    d <- prepared_ddCq_data()
    p <- render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = "ddCq", export_mode = TRUE)
    layers <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
    expect_true("GeomSegment" %in% layers)
    expect_no_error(ggplot2::ggplot_build(p))
    session$setInputs(signif_styleDDCt = "stars")
    p <- render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = "ddCq", export_mode = TRUE)
    expect_false("GeomSegment" %in% vapply(p$layers, function(l) class(l$geom)[1], character(1)))
  }))
  quietly(testServer(server, {
    setup_multi(session, compTypeM = "Multiple paired Comparisons")
    session$setInputs(add_btnM = 1, CompsMultipleM1 = c("WT T1", "WT C"))
    tab <- calLimmaMulti()
    expect_equal(unique(tab$group1), "WT T1")
    expect_equal(unique(tab$group2), "WT C")
    expect_equal(unique(limma_display(tab)$Comparison), "WT T1 vs WT C")
  }))
})

test_that("significance labels have room above them, also in the small panels of 'Facet by Gene'", {
  # one line of text takes a larger share of a small panel than of a large one
  expect_lt(label_share(10, plot_height = 5), 0.1)
  expect_gt(label_share(10, plot_height = 5, panel_rows = 3, faceted = TRUE), 2 * label_share(10, plot_height = 5))
  expect_lte(label_share(40, plot_height = 1, panel_rows = 4, faceted = TRUE), 0.6)
  # headroom(): the label gets its share of the axis (which adds 5 % at both ends)
  up <- headroom(10, 0, share = 0.2)
  expect_equal((up - 10) / (1.1 * up), 0.2)
  up <- headroom(8, 1, share = 0.2, log_axis = TRUE)
  expect_equal(log(up / 8) / (1.1 * log(up)), 0.2)

  # free space above the highest label of every panel, as share of the panel height
  free_space <- function(p) {
    built <- ggplot2::ggplot_build(p)
    text <- built$data[[which(vapply(p$layers, function(l) inherits(l$geom, "GeomText"), logical(1)))[1]]]
    text <- text[nzchar(text$label), ]
    vapply(unique(text$PANEL), function(panel) {
      range <- built$layout$panel_params[[as.integer(panel)]]$y.range
      (range[2] - max(text$y[text$PANEL == panel])) / diff(range)
    }, numeric(1))
  }
  quietly(testServer(server, {
    setup_single(session)
    genes <- unique(as.character(resultDdct()$relative$Gene))
    session$setInputs(SamplePickerDDCt = c("C", "T"), GenePickerDDCt = genes, show_significanceDDCt = TRUE,
                      ShowErrorBarDDCt = TRUE, facet_by_geneDDCt = TRUE)
    needed <- label_share(10, plot_height = 5, panel_rows = 3, faceted = TRUE)   # 7 genes: 3 rows of panels
    for (style in c("stars", "brackets")) for (axis in c("log2", "normal")) {
      session$setInputs(signif_styleDDCt = style, scaleDDCt = axis)
      d <- prepared_ddCq_data()
      p <- render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = "ddCq", export_mode = TRUE)
      free <- free_space(p)
      expect_length(free, 7)
      expect_true(all(free >= needed), info = paste(style, axis))
    }
    # a smaller figure needs more room for the same text
    small <- render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = "ddCq", export_mode = TRUE, plot_height = 2.5)
    expect_true(all(free_space(small) > free))
  }))
})

test_that("the gene order of a plot can be set: panels of 'Facet by Gene', bars, legend and brackets follow it", {
  expect_equal(gene_levels(c("b", "a", "c")), c("a", "b", "c"))                        # default: alphabetical
  expect_equal(gene_levels(c("b", "a", "c"), c("c", "x", "b")), c("c", "b", "a"))      # the rest follows
  expect_equal(carry_gene_order(c("b", "a", "c")), c("a", "b", "c"))
  expect_equal(carry_gene_order(c("a", "b", "d"), c("a", "b", "c")), c("a", "b", "d")) # untouched list stays alphabetical
  expect_equal(carry_gene_order(c("a", "b", "d"), c("b", "a", "c")), c("b", "a", "d")) # an arranged list is kept
  expect_true(all(c("gene_order", "gene_orderDDCt") %in% names(settings_inputs(workflow_ids$single))))
  expect_true(all(c("gene_orderMulti", "gene_orderDDCtMulti") %in% names(settings_inputs(workflow_ids$multi))))

  # brackets: with G2 before G1 the G1 bars are the right-hand ones
  tests <- tests_against_control(c(0.001, 0.03, 0.00001, 0.6))
  swapped <- bars()
  swapped$Gene <- factor(swapped$Gene, levels = c("G2", "G1"))
  b <- significance_brackets(swapped, tests)
  g1_t1 <- b$segments[b$segments$Gene == "G1" & b$segments$xend - b$segments$x != 0, ][1, ]
  expect_equal(sort(c(g1_t1$x, g1_t1$xend)), c(1 + 0.225, 2 + 0.225))
  # genes as text are placed as ggplot2 draws them (sorted), whatever the order of the rows
  expect_equal(significance_brackets(bars()[6:1, ], tests)$segments[, c("Gene", "x", "xend")] %>% dplyr::arrange(Gene, x, xend),
               significance_brackets(bars(), tests)$segments[, c("Gene", "x", "xend")] %>% dplyr::arrange(Gene, x, xend))

  quietly(testServer(server, {
    setup_single(session)
    genes <- sort(unique(as.character(resultDdct()$relative$Gene)))
    session$setInputs(SamplePickerDDCt = c("C", "T"), GenePickerDDCt = genes, show_significanceDDCt = TRUE,
                      ShowErrorBarDDCt = TRUE, show_pointsDDCt = TRUE, facet_by_geneDDCt = TRUE)
    figure <- function() {
      d <- prepared_ddCq_data()
      render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = "ddCq", export_mode = TRUE, points = d$points)
    }
    panels <- function(p) as.character(ggplot2::ggplot_build(p)$layout$layout$Gene)
    expect_equal(panels(figure()), genes)
    for (style in c("stars", "brackets")) {
      session$setInputs(signif_styleDDCt = style, gene_orderDDCt = rev(genes))
      expect_equal(panels(figure()), rev(genes), info = style)
    }
    # without facets: order of the bars within a sample, of the legend and of the colours
    session$setInputs(facet_by_geneDDCt = FALSE, gene_orderDDCt = genes[c(3, 1)])
    p <- figure()
    built <- ggplot2::ggplot_build(p)
    expect_equal(levels(p$data$Gene), c(genes[c(3, 1)], genes[-c(3, 1)]))
    fill <- p$scales$get_scales("fill")$palette(length(genes))
    first_sample <- built$data[[1]][round(built$data[[1]]$x) == 1, ]
    expect_equal(first_sample$fill[order(first_sample$x)], unname(fill[levels(p$data$Gene)]))
    # the replicate points sit on the bars of their gene
    bars_x <- tapply(built$data[[1]]$x, built$data[[1]]$group, unique)
    points_layer <- built$data[[which(vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1)))[1]]]
    expect_true(all(abs(points_layer$x - round(points_layer$x) - (bars_x[[1]][1] - round(bars_x[[1]][1]))) < 1e-8 |
                      points_layer$group != 1))
  }))
})

test_that("dCq and ddCq are always drawn on a linear axis", {
  # they are log2 values, zero for the calibrator and negative for up-regulated genes: a log axis cannot show them
  y_transform <- function(p) { s <- p$scales$get_scales("y"); if (is.null(s)) "identity" else s$get_transformation()$name }
  quietly(testServer(server, {
    setup_single(session)
    genes <- unique(as.character(resultDdct()$relative$Gene))
    session$setInputs(SamplePickerDDCt = c("C", "T"), GenePickerDDCt = genes, SamplePicker = c("C", "T"), GenePicker = genes,
                      scaleDDCt = "log2", scale = "log10")
    plot_of <- function(prepared, type) {
      d <- prepared()
      render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = type, export_mode = TRUE)
    }
    expect_equal(y_transform(plot_of(prepared_ddCq_data, "ddCq")), "log-2")        # fold change
    expect_equal(y_transform(plot_of(prepared_dCq_data, "dCq")), "log-10")         # relative quantity
    session$setInputs(PlotDataDDCt = "ddCt")
    p <- plot_of(prepared_ddCq_data, "ddCq")
    expect_equal(y_transform(p), "identity")
    bars <- ggplot2::ggplot_build(p)$data[[1]]
    expect_equal(nrow(bars), 14)
    expect_true(all(is.finite(bars$y)) && any(bars$y < 0))
    for (pick in c("dCq", "-dCq")) {
      session$setInputs(PlotData = pick)
      expect_equal(y_transform(plot_of(prepared_dCq_data, "dCq")), "identity")
    }
  }))
})

test_that("the values behind a plot are exported with readable column names", {
  quietly(testServer(server, {
    setup_single(session)
    genes <- unique(as.character(resultDdct()$relative$Gene))
    session$setInputs(SamplePicker = c("C", "T"), GenePicker = genes, SamplePickerDDCt = c("C", "T"), GenePickerDDCt = genes, error_typeDDCt = "sem")
    v <- plot_values(prepared_ddCq_data())
    expect_equal(names(v), c("Sample", "Gene", "FC", "FC.sem", "error_bar_low", "error_bar_high", "n"))
    expect_equal(v$FC, resultDdct()$relative$FC)
    expect_equal(v$error_bar_high - v$FC, v$FC.sem)
    expect_equal(names(plot_values(prepared_dCq_data()))[3:4], c("RQ", "RQ.sd"))
    session$setInputs(PlotData = "-dCq")
    expect_equal(names(plot_values(prepared_dCq_data()))[3:4], c("minus_dCq", "dCq.sd"))

    csv <- utils::read.csv(output$download_plot_ddCq_data)
    expect_equal(csv$FC, v$FC, tolerance = 1e-9)
  }))
})

test_that("a journal figure size sets width and height; the plot is saved in that size", {
  skip_if_not_installed("png")
  expect_true(all(vapply(figure_sizes, function(s) length(s) == 2 && s[1] > s[2], logical(1))))
  quietly(testServer(server, {
    setup_single(session)
    genes <- unique(as.character(resultDdct()$relative$Gene))
    session$setInputs(SamplePickerDDCt = c("C", "T"), GenePickerDDCt = genes, plot_format_ddCq = "png",
                      plot_w_ddCq = 85 / 25.4, plot_h_ddCq = 65 / 25.4, plot_res_ddCq = 3)
    file <- output$download_plot_ddCq
    expect_match(file, "[.]png$")
    size <- dim(png::readPNG(file))
    expect_equal(size[2:1], round(c(85, 65) / 25.4 * 300), tolerance = 2)
    # an empty size field falls back to the default instead of an error
    session$setInputs(plot_w_ddCq = NA)
    expect_no_error(output$download_plot_ddCq)
  }))
})

test_that("the ZIP file contains report, settings, tables, plots and their data", {
  skip_if_not_installed("zip")
  quietly(testServer(server, {
    setup_single(session)
    genes <- unique(as.character(resultDdct()$relative$Gene))
    session$setInputs(SamplePicker = c("C", "T"), GenePicker = genes, SamplePickerDDCt = c("C", "T"), GenePickerDDCt = genes)
    files <- zip::zip_list(output$download_all)$filename
    expect_true(all(c("report.html", "settings.json", "table_raw_data.csv", "table_dcq_and_relative_quantity.csv",
                      "table_ddcq_and_fold_change.csv", "table_statistics_limma.csv", "table_wells_not_used.csv",
                      "table_replicate_values.csv", "plot_dcq.pdf", "plot_dcq.png", "plot_dcq_data.csv",
                      "plot_ddcq.pdf", "plot_ddcq.png", "plot_ddcq_data.csv") %in% files))
    out <- file.path(tempdir(), "qrat_zip_check")
    unlink(out, recursive = TRUE)
    zip::unzip(output$download_all, exdir = out)
    expect_equal(utils::read.csv(file.path(out, "table_ddcq_and_fold_change.csv"))$FC, resultDdct()$relative$FC, tolerance = 1e-9)
    expect_equal(nrow(utils::read.csv(file.path(out, "table_raw_data.csv"))), 64)
    expect_equal(jsonlite::read_json(file.path(out, "settings.json"))$app, "qRAT")
    expect_gt(file.size(file.path(out, "plot_ddcq.pdf")), 1000)
  }))
  quietly(testServer(server, {
    setup_multi(session)
    genes <- unique(as.character(resultDdctMulti()$multiRelative$Gene))
    samples <- unique(as.character(resultDdctMulti()$multiRelative$Sample))
    session$setInputs(SamplePickerMulti = samples, GenePickerMulti = genes, SamplePickerDDCtMulti = samples, GenePickerDDCtMulti = genes)
    files <- zip::zip_list(output$download_allMulti)$filename
    expect_true(all(c("report.html", "settings.json", "table_raw_data.csv", "plot_dcq.pdf", "plot_ddcq.png", "plot_ddcq_data.csv") %in% files))
  }))
})
