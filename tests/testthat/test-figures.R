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
  # two genes share the width of 0.8 that the bars of a sample take: G1 at -0.2, G2 at +0.2 around the sample
  g1_t1 <- b$segments[b$segments$Gene == "G1" & b$segments$xend - b$segments$x != 0, ][1, ]
  expect_equal(sort(c(g1_t1$x, g1_t1$xend)), c(1 - 0.2, 2 - 0.2))
  g2_t1 <- b$segments[b$segments$Gene == "G2" & b$segments$xend - b$segments$x != 0, ][1, ]
  expect_equal(sort(c(g2_t1$x, g2_t1$xend)), c(1 + 0.2, 2 + 0.2))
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
  expect_equal(sort(c(g1_t1$x, g1_t1$xend)), c(1 + 0.2, 2 + 0.2))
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
    # the replicate points sit on the bar of their gene: side by side, centred on the bar and within its width
    bar_layer <- built$data[[1]]
    points_layer <- built$data[[which(vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1)))[1]]]
    nearest <- vapply(points_layer$x, function(x) which.min(abs(bar_layer$x - x)), integer(1))
    expect_true(all(points_layer$x > bar_layer$xmin[nearest] & points_layer$x < bar_layer$xmax[nearest]))
    expect_equal(as.numeric(tapply(points_layer$x, nearest, mean)), bar_layer$x[sort(unique(nearest))])
    expect_gt(length(unique(round(points_layer$x[nearest == nearest[1]], 6))), 1)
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
    expect_match(y_transform(plot_of(prepared_ddCq_data, "ddCq")), "^log2")        # fold change
    expect_match(y_transform(plot_of(prepared_dCq_data, "dCq")), "^log10")         # relative quantity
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

test_that("on a logarithmic axis the bars start below all values and every error bar is drawn", {
  # log_baseline(): a tenth of the shown range below the lowest value, at least a tenth of one step of the axis
  expect_equal(log_baseline(c(0.25, 1, 64), "log2"), 0.25 / 2^0.8)
  expect_equal(log_baseline(c(1, 1.2), "log2"), 2^-0.1)
  expect_equal(log_baseline(c(0.01, 10, NA, -3, 0), "log10"), 0.01 / 10^0.3)
  expect_equal(log_baseline(numeric(0)), 1)

  layer_of <- function(p, geom) ggplot2::ggplot_build(p)$data[[which(vapply(p$layers, function(l) inherits(l$geom, geom), logical(1)))[1]]]
  quietly(testServer(server, {
    setup_single(session)
    genes <- unique(as.character(resultDdct()$relative$Gene))
    session$setInputs(SamplePickerDDCt = c("C", "T"), GenePickerDDCt = genes, ShowErrorBarDDCt = TRUE, error_typeDDCt = "sd",
                      scaleDDCt = "log2")
    rel <- resultDdct()$relative
    d <- prepared_ddCq_data()
    # the error bars are those of the ddCq value, with or without the option "Asymmetric Error"
    expect_equal(d$plot_df$err_low, 2^-(rel$ddCt + rel$ddCt.sd))
    expect_equal(d$plot_df$err_high, 2^-(rel$ddCt - rel$ddCt.sd))
    # the csv has the error bars that are drawn: none for the calibrator (error zero)
    calibrator <- d$plot_df$Sample == input$Mock
    expect_equal(plot_values(d)$error_bar_low[!calibrator], d$plot_df$err_low[!calibrator])
    expect_true(all(is.na(plot_values(d)$error_bar_low[calibrator])))

    # a spread of two cycles: fold change - SD is negative, which a logarithmic axis cannot show
    wide <- rel
    wide$ddCt.sd[wide$Sample == "T"] <- 2
    wide$FC.sd <- wide$FC * log(2) * wide$ddCt.sd
    expect_true(all((wide$FC - wide$FC.sd)[wide$Sample == "T"] < 0))
    w <- plot_data(wide, "relative", c("C", "T"), genes, "Fold Change", asymmetric = TRUE)
    for (axis in c("log2", "log10")) {
      session$setInputs(scaleDDCt = axis)
      p <- render_qPCR_plot(w$plot_df, NULL, w$col_val, w$err_col, w$ylab, input_type = "ddCq", export_mode = TRUE)
      bars <- layer_of(p, "GeomBar")
      errors <- layer_of(p, "GeomErrorbar")
      expect_equal(nrow(errors), nrow(w$plot_df), info = axis)
      # the calibrator (error zero) has no error bar, every other value has one
      drawn <- !is.na(errors$ymin)
      expect_equal(drawn, round(errors$x) != match("C", levels(p$data$Sample)), info = axis)
      expect_true(all(is.finite(errors$ymin[drawn]) & is.finite(errors$ymax[drawn])), info = axis)
      # the bars rise from the lower end of the axis; bars and error bars lie above it
      expect_true(all(bars$ymin == 0 & bars$ymax > 0), info = axis)
      expect_true(all(errors$ymin[drawn] > 0), info = axis)
      expect_equal(ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y.range[1], 0, info = axis)
      # every error bar is symmetric around the end of its bar on this axis
      expect_equal((errors$ymax - bars$ymax)[drawn], (bars$ymax - errors$ymin)[drawn], info = axis)
    }

    # dot plot: no bars, the axis has room at both ends
    session$setInputs(PlotTypeDDCt = "Dot Plot")
    p <- render_qPCR_plot(w$plot_df, NULL, w$col_val, w$err_col, w$ylab, input_type = "ddCq", export_mode = TRUE)
    built <- ggplot2::ggplot_build(p)
    expect_lt(built$layout$panel_params[[1]]$y.range[1], min(layer_of(p, "GeomErrorbar")$ymin, na.rm = TRUE))

    # linear axis: value +/- error, unless "Asymmetric Error" is switched on
    session$setInputs(PlotTypeDDCt = "Bar Chart", scaleDDCt = "normal")
    d <- prepared_ddCq_data()
    expect_equal(d$plot_df$err_low, rel$FC - rel$FC.sd)
    session$setInputs(asym_errorDDCt = TRUE)
    expect_equal(prepared_ddCq_data()$plot_df$err_low, 2^-(rel$ddCt + rel$ddCt.sd))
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
    shown <- v$Sample != input$Mock     # the calibrator has no error bar
    expect_equal((v$error_bar_high - v$FC)[shown], v$FC.sem[shown])
    expect_true(all(is.na(v$error_bar_high[!shown]) & v$FC.sem[!shown] == 0))
    expect_equal(names(plot_values(prepared_dCq_data()))[3:4], c("RQ", "RQ.sem"))         # SEM is the default error type
    session$setInputs(PlotData = "-dCq")
    expect_equal(names(plot_values(prepared_dCq_data()))[3:4], c("minus_dCq", "dCq.sem"))
    session$setInputs(error_type = "sd")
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
                      plot_w_ddCq = 88 / 25.4, plot_h_ddCq = 65 / 25.4, plot_res_ddCq = 3)
    file <- output$download_plot_ddCq
    expect_match(file, "[.]png$")
    size <- dim(png::readPNG(file))
    expect_equal(size[2:1], round(c(88, 65) / 25.4 * 300), tolerance = 2)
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

test_that("quality plots: the replicate points sit on the box of their gene, also where a sample lacks a gene", {
  sample <- factor(c("A", "A", "A", "A", "B", "B"))
  gene <- factor(c("g1", "g1", "g2", "g3", "g1", "g3"))
  # sample A has three genes (slots of 0.3), sample B two (slots of 0.45)
  expect_equal(dodged_positions(sample, gene, dodge = 0.9, spread = 0), c(0.7, 0.7, 1, 1.3, 1.775, 2.225))
  spread <- dodged_positions(sample, gene, dodge = 0.9, spread = 0.5)
  expect_equal(mean(spread[1:2]), 0.7)                 # the values of one gene lie around the centre of its slot
  expect_lt(diff(spread[1:2]), 0.3)

  # the same positions as the boxes drawn by ggplot2
  d <- data.frame(Sample = factor(rep(c("A", "A", "A", "B", "B"), each = 3)), Gene = factor(rep(c("g1", "g2", "g3", "g1", "g3"), each = 3)),
                  Ct = 20 + seq_len(15) / 10)
  d$point_x <- dodged_positions(d$Sample, d$Gene, dodge = 0.8)
  boxes <- ggplot2::ggplot_build(ggplot2::ggplot(d, ggplot2::aes(Sample, Ct, fill = Gene)) +
                                   ggplot2::geom_boxplot(position = ggplot2::position_dodge(0.8)))$data[[1]]
  centres <- tapply(d$point_x, paste(d$Sample, d$Gene), mean)
  expect_equal(sort(as.numeric(centres)), sort(as.numeric(boxes$x)))
  expect_match(replicate_boxplot(transform(d, Well = "A1"))$x$html, "<svg")
})

test_that("quality plots: wells without a Cq value are not counted as removed by the filter", {
  bad <- data.frame(Sample = c("A", "A", "B"), Reason = c("No Cq value", "Cq outside 5-30", "No Cq value"))
  data <- data.frame(Sample = c("A", "A", "A", "B"), Ct = c(20, 21, NA, NA))
  html <- replicate_status_plot(bad, data)$x$html
  expect_match(html, "used: 2", fixed = TRUE)
  expect_match(html, "removed by the filter: 1", fixed = TRUE)
  expect_match(html, "no Cq value: 1", fixed = TRUE)
  expect_false(grepl("removed by the filter: 2", html, fixed = TRUE))

  # grouped samples: the used wells are counted under the name of the biological sample, like the wells not used
  grouped <- data.frame(Sample = "GRP1", BioSample = c("A", "A", "B"), Ct = c(20, 21, 22))
  html <- replicate_status_plot(bad, grouped)$x$html
  expect_false(grepl("GRP1", html, fixed = TRUE))
  expect_match(html, "used: 2", fixed = TRUE)
})

test_that("significance stars sit above what is drawn for the bar", {
  quietly(testServer(server, {
    setup_single(session)
    session$setInputs(SamplePickerDDCt = c("C", "T"), GenePickerDDCt = unique(as.character(resultDdct()$relative$Gene)),
                      show_significanceDDCt = TRUE, signif_styleDDCt = "stars", PlotDataDDCt = "ddCt", ShowErrorBarDDCt = FALSE)
    stars_and_bars <- function() {
      d <- prepared_ddCq_data()
      p <- render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = "ddCq", export_mode = TRUE)
      built <- ggplot2::ggplot_build(p)
      geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
      labels <- built$data[[which(geoms == "GeomText")[1]]]
      labels <- labels[nzchar(labels$label), ]
      bars <- built$data[[1]]
      errors <- if ("GeomErrorbar" %in% geoms) built$data[[which(geoms == "GeomErrorbar")[1]]]
      at <- match(round(labels$x, 5), round(bars$x, 5))
      list(y = labels$y, bar_top = pmax(bars$ymin, bars$ymax)[at], value = d$plot_df$ddCt,
           error_top = if (!is.null(errors)) errors$ymax[match(round(labels$x, 5), round(errors$x, 5))])
    }
    off <- stars_and_bars()
    expect_gt(length(off$y), 0)
    expect_true(any(off$value < 0))                        # bars that point downwards end at zero
    expect_equal(off$y, off$bar_top)                       # error bars are off: not at the end of the hidden error bar
    session$setInputs(ShowErrorBarDDCt = TRUE)
    on <- stars_and_bars()
    expect_equal(on$y, pmax(on$bar_top, on$error_top))     # never inside the bar
  }))
})

test_that("Cq distribution: one smoothing width for all samples, so that a calibrator does not flatten the other curves", {
  cq <- c(19.47, 19.48, 19.48, 18.2, 22.5, 27.9, 24.1, 29.3, 21.0)
  bw <- density_bandwidth(cq)
  expect_equal(bw, stats::bw.nrd0(cq))
  expect_gt(bw, 10 * stats::bw.nrd0(cq[1:3]))           # width of the calibrator alone: the former peak
  expect_equal(density_bandwidth(c(20, 20, 20)), 1)     # no spread, no value: a fixed width
  expect_equal(density_bandwidth(c(20, NA)), 1)
  d <- data.frame(Sample = rep(c("IPC", "A", "B"), each = 3), Ct = cq)
  expect_match(cq_density_plot(d)$x$html, "<svg")
})
