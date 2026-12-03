# Result plots in the style of journal figures: one text size, line widths in points, every gene with its own
# place in every sample, bars on the axis, and the same figure on screen, in the download and in the report.

layer_of <- function(p, geom) ggplot2::ggplot_build(p)$data[[which(vapply(p$layers, function(l) inherits(l$geom, geom), logical(1)))[1]]]
has_layer <- function(p, geom) any(vapply(p$layers, function(l) inherits(l$geom, geom), logical(1)))

test_that("theme: all text has the chosen size, lines the chosen width in points, no boxes", {
  expect_equal(line_width(1) * 72.27 / 25.4 * 0.75, 1)            # ggplot2 draws linewidth 1 as 2.13 pt
  th <- theme_qrat(7, "sans", 0.5)
  size_of <- function(element) ggplot2::calc_element(element, th)$size
  for (element in c("axis.text.x", "axis.text.y", "axis.title.x", "axis.title.y", "legend.text", "legend.title",
                    "strip.text.x", "plot.title")) expect_equal(size_of(element), 7, info = element)
  expect_equal(ggplot2::calc_element("axis.line.x", th)$linewidth, line_width(0.5))
  expect_equal(ggplot2::calc_element("axis.ticks.x", th)$linewidth, line_width(0.5))
  expect_equal(ggplot2::calc_element("axis.title.y", th)$face, "plain")
  expect_equal(ggplot2::calc_element("axis.text.x", th)$colour, "black")
  expect_true(inherits(th$strip.background, "element_blank") || inherits(th$strip.background, "ggplot2::element_blank"))
  expect_true(inherits(th$panel.grid, "element_blank") || inherits(th$panel.grid, "ggplot2::element_blank"))
  expect_equal(ggplot2::calc_element("axis.text.x", theme_qrat(12))$size, 12)
})

test_that("the y axis shows the formula of its value; a title typed by the user stays as typed", {
  defaults <- c("Relative Quantity (2^-dCq)", "Fold Change (2^-ddCq)", "Delta Cq", "-Delta Cq", "Delta Delta Cq")
  for (label in defaults) expect_true(is.call(axis_title(label)), info = label)
  expect_match(paste(deparse(axis_title("Fold Change (2^-ddCq)")), collapse = ""), "Delta * Delta", fixed = TRUE)
  expect_equal(axis_title("Expression relative to WT"), "Expression relative to WT")
  # every default title of plot_data() has its formula
  table <- data.frame(Sample = "s", Gene = "g", dCt = 1, dCt.sd = 0.1, dCt.sem = 0.05, expr = 0.5, expr.sd = 0.03, expr.sem = 0.02,
                      ddCt = 0, ddCt.sd = 0.1, ddCt.sem = 0.05, FC = 1, FC.sd = 0.07, FC.sem = 0.03)
  for (pick in c("RQ", "dCq", "-dCq")) expect_true(is.call(axis_title(plot_data(table, "absolute", "s", "g", pick)$ylab)), info = pick)
  for (pick in c("Fold Change", "ddCt")) expect_true(is.call(axis_title(plot_data(table, "relative", "s", "g", pick)$ylab)), info = pick)
})

test_that("places on the x axis: one per gene in every sample; replicates side by side on their bar", {
  expect_equal(slot_position(c(1, 1, 2), c(1, 2, 2), n_genes = 2), c(0.8, 1.2, 2.2))
  expect_equal(slot_position(3, 1, n_genes = 1), 3)                                    # one gene, or one panel per gene
  expect_equal(slot_position(1, 1:4, n_genes = 4, dodge = 0.8), 1 + c(-0.3, -0.1, 0.1, 0.3))
  # three replicates take half of the width, five or more all of it; a single value stays in the centre
  expect_equal(spread_points(c(1, 1, 1, 2), c("a", "a", "a", "b"), 0.4), c(0.9, 1, 1.1, 2))
  expect_equal(range(spread_points(rep(1, 6), rep("a", 6), 0.4)), c(0.8, 1.2))
  expect_equal(mean(spread_points(rep(5, 4), rep("a", 4), 0.3)), 5)
})

test_that("a sample that lacks a gene keeps the place empty: all bars have one width and stay on their place", {
  quietly(testServer(server, {
    setup_multi(session)
    samples <- c("WT C", "WT T1", "WT T2", "WT T3")
    genes <- sort(unique(as.character(resultDdctMulti()$multiRelative$Gene)))
    expect_length(genes, 2)
    session$setInputs(SamplePickerDDCtMulti = samples, GenePickerDDCtMulti = genes, ShowErrorBarDDCtMulti = TRUE,
                      show_pointsDDCtMulti = TRUE, show_significanceDDCtMulti = TRUE, scaleDDCtMulti = "log2")
    d <- prepared_MultiRel_data()
    draw <- function(d) render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = "DDCtMulti",
                                         export_mode = TRUE, points = d$points)
    complete <- layer_of(draw(d), "GeomBar")
    gap <- d
    gap$plot_df <- gap$plot_df[!(gap$plot_df$Sample == "WT T2" & gap$plot_df$Gene == genes[1]), ]
    gap$points <- gap$points[!(gap$points$Sample == "WT T2" & gap$points$Gene == genes[1]), ]
    p <- draw(gap)
    bars <- layer_of(p, "GeomBar")
    bars <- bars[!is.na(bars$y), ]
    expect_equal(nrow(bars), 7)
    expect_equal(bars$xmax - bars$xmin, rep(bar_dodge * bar_fill / 2, 7))            # one width for all bars
    # the remaining bar of the sample stands where it stands in the other samples: right of the centre
    alone <- bars[round(bars$x) == 3, ]
    expect_equal(alone$x, 3 + 0.2)
    expect_equal(sort(bars$x), sort(complete$x[!(round(complete$x) == 3 & complete$x < 3)]))
    # error bars, stars and replicate points belong to the same places
    errors <- layer_of(p, "GeomErrorbar")
    expect_equal(sort(errors$x[!is.na(errors$ymin)]), sort(bars$x[bars$x %in% errors$x[!is.na(errors$ymin)]]))
    expect_true(all(round(errors$x[!is.na(errors$ymin)], 6) %in% round(bars$x, 6)))
    stars <- layer_of(p, "GeomText")
    stars <- stars[nzchar(stars$label) & !is.na(stars$y), ]
    expect_gt(nrow(stars), 0)
    expect_true(all(round(stars$x, 6) %in% round(bars$x, 6)))
    points <- layer_of(p, "GeomPoint")
    nearest <- vapply(points$x, function(x) which.min(abs(bars$x - x)), integer(1))
    expect_true(all(points$x > bars$xmin[nearest] & points$x < bars$xmax[nearest]))
    expect_false(any(points$x > 2.6 & points$x < 3))                                 # nothing on the empty place
    # brackets end on the bars as well
    session$setInputs(signif_styleDDCtMulti = "brackets")
    feet <- layer_of(draw(gap), "GeomSegment")
    expect_true(all(round(c(feet$x, feet$xend), 6) %in% round(bars$x, 6)))
  }))
})

test_that("linear axis: the bars stand on the axis; with values on both sides of zero a line marks zero", {
  quietly(testServer(server, {
    setup_single(session)
    genes <- unique(as.character(resultDdct()$relative$Gene))
    session$setInputs(SamplePickerDDCt = c("C", "T"), GenePickerDDCt = genes, scaleDDCt = "normal", ShowErrorBarDDCt = TRUE,
                      asym_errorDDCt = TRUE)
    draw <- function() {
      d <- prepared_ddCq_data()
      render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = "ddCq", export_mode = TRUE)
    }
    p <- draw()                                                # fold changes: nothing below zero
    expect_equal(ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y.range[1], 0)
    expect_false(has_layer(p, "GeomHline"))
    session$setInputs(PlotDataDDCt = "ddCt")                   # ddCq: negative for up-regulated genes
    p <- draw()
    expect_true(any(layer_of(p, "GeomBar")$y < 0, na.rm = TRUE))
    expect_lt(ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y.range[1], min(layer_of(p, "GeomBar")$y, na.rm = TRUE))
    expect_true(has_layer(p, "GeomHline"))
    expect_equal(layer_of(p, "GeomHline")$yintercept, 0)
    # a dot plot has no bars to stand on the axis
    session$setInputs(PlotDataDDCt = "Fold Change", PlotTypeDDCt = "Dot Plot")
    expect_lt(ggplot2::ggplot_build(draw())$layout$panel_params[[1]]$y.range[1], 0.999 * min(layer_of(draw(), "GeomPoint")$y, na.rm = TRUE))
  }))
})

test_that("font size and line width of the plot are those of the inputs; legend and title take no room when not needed", {
  quietly(testServer(server, {
    setup_single(session)
    genes <- unique(as.character(resultDdct()$relative$Gene))
    session$setInputs(SamplePickerDDCt = c("C", "T"), GenePickerDDCt = genes, ShowErrorBarDDCt = TRUE,
                      axis_text_sizeDDCt = 6, line_widthDDCt = 0.75)
    draw <- function() {
      d <- prepared_ddCq_data()
      render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = "ddCq", export_mode = TRUE)
    }
    p <- draw()
    expect_equal(ggplot2::calc_element("axis.text.x", p$theme)$size, 6)
    expect_equal(ggplot2::calc_element("axis.title.y", p$theme)$size, 6)
    expect_equal(ggplot2::calc_element("axis.line.x", p$theme)$linewidth, line_width(0.75))
    expect_equal(unique(layer_of(p, "GeomErrorbar")$linewidth), line_width(0.75))
    expect_true(all(is.na(layer_of(p, "GeomBar")$colour)))                      # bars without an outline
    built <- ggplot2::ggplot_build(p)
    expect_null(built$plot$labels$title)
    expect_true(is.call(built$plot$labels$y))
    expect_equal(as.character(p$theme$legend.position), "right")
    # the user's own titles are shown as typed
    session$setInputs(plotTitleDDCt = "My title", ylab_customDDCt = "Expression", legendTitleDDCt = "Target")
    labels <- ggplot2::ggplot_build(draw())$plot$labels
    expect_equal(c(labels$title, labels$y, labels$fill), c("My title", "Expression", "Target"))
    # one panel per gene: the panel names the gene, the legend is left out
    session$setInputs(facet_by_geneDDCt = TRUE)
    expect_equal(as.character(draw()$theme$legend.position), "none")
  }))
  expect_true(all(c("line_width", "line_widthDDCt", "axis_text_size") %in% names(settings_inputs(workflow_ids$single))))
  expect_true(all(c("line_widthMulti", "line_widthDDCtMulti") %in% names(settings_inputs(workflow_ids$multi))))
})

test_that("sample names that do not fit side by side are turned, unless an angle is set", {
  many <- paste("WT", paste0("T", 1:18))
  expect_true(labels_overlap(many, font_pt = 7, plot_width = 120 / 25.4, legend = c("GOI 1", "GOI 2")))
  expect_false(labels_overlap(many[1:4], font_pt = 7, plot_width = 120 / 25.4, legend = c("GOI 1", "GOI 2")))
  expect_false(labels_overlap(many, font_pt = 7, plot_width = 400 / 25.4))
  expect_true(labels_overlap(many[1:6], font_pt = 7, plot_width = 120 / 25.4, columns = 3))     # narrow panels
  expect_false(labels_overlap("one", font_pt = 20, plot_width = 1))
  quietly(testServer(server, {
    setup_multi(session)
    samples <- unique(as.character(resultDdctMulti()$multiRelative$Sample))
    genes <- unique(as.character(resultDdctMulti()$multiRelative$Gene))
    expect_gt(length(samples), 10)
    session$setInputs(SamplePickerDDCtMulti = samples, GenePickerDDCtMulti = genes, axis_text_sizeDDCtMulti = 7)
    angle <- function(width) {
      d <- prepared_MultiRel_data()
      p <- render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = "DDCtMulti", export_mode = TRUE,
                            plot_width = width)
      ggplot2::calc_element("axis.text.x.bottom", p$theme)$angle
    }
    expect_equal(angle(120 / 25.4), 45)
    expect_equal(angle(15), 0)                                   # a wide figure has room
    session$setInputs(xTextAngleDDCtMulti = 90)
    expect_equal(angle(120 / 25.4), 90)
    session$setInputs(xTextAngleDDCtMulti = 0, SamplePickerDDCtMulti = samples[1:4])
    expect_equal(angle(120 / 25.4), 0)
  }))
})

test_that("figure sizes fit the columns of the Nature journals; the default is one of them", {
  widths <- vapply(figure_sizes, function(s) s[1], numeric(1))
  expect_equal(unname(widths), c(88, 120, 180))
  expect_true(all(vapply(figure_sizes, function(s) s[2] <= 170, logical(1))))        # highest figure of a Nature page
  expect_equal(default_figure, round(c(120, 85) / 25.4, 2))
})

test_that("the report shows a plot in its figure size", {
  p <- ggplot2::ggplot(data.frame(x = 1:2, y = 1:2), ggplot2::aes(x, y)) + ggplot2::geom_point()
  attr(p, "size") <- c(4.72, 3.35)
  html <- as.character(report_plot(p))
  expect_match(html, "max-width: 906px", fixed = TRUE)
  expect_match(html, "width='339.84pt'", fixed = TRUE)
  attr(p, "size") <- NULL
  expect_match(as.character(report_plot(p)), "width='576.00pt'", fixed = TRUE)       # without a size: 8 x 4.5 inches
  quietly(testServer(server, {
    setup_single(session)
    genes <- unique(as.character(resultDdct()$relative$Gene))
    session$setInputs(SamplePickerDDCt = c("C", "T"), GenePickerDDCt = genes, plot_w_ddCq = 3.46, plot_h_ddCq = 2.56)
    expect_equal(attr(export_plot(prepared_ddCq_data, "ddCq"), "size"), c(3.46, 2.56))
    # a width typed in millimetres is not drawn as 88 inches
    session$setInputs(plot_w_ddCq = 88)
    expect_equal(figure_size("ddCq"), c(30, 2.56))
    session$setInputs(plot_w_ddCq = NA)
    expect_equal(figure_size("ddCq"), c(default_figure[1], 2.56))
  }))
})

test_that("pdf export: names with characters beyond Latin-1 are written, text stays text", {
  expect_true(beyond_latin1(c("WT", "Δtmk1")))
  expect_false(beyond_latin1(c("WT", "5 µM", "café", NA)))
  skip_if_not(isTRUE(capabilities("cairo")))
  # the pdf device names Helvetica without embedding it; the cairo device embeds the font it used
  producer <- function(file) {
    raw <- readBin(file, "raw", file.size(file))
    text <- rawToChar(raw[raw != as.raw(0)], multiple = FALSE)
    Encoding(text) <- "bytes"
    if (grepl("/BaseFont /Helvetica", text, fixed = TRUE, useBytes = TRUE)) "pdf" else "cairo"
  }
  quietly(testServer(server, {
    setup_single(session)
    genes <- unique(as.character(resultDdct()$relative$Gene))
    session$setInputs(SamplePickerDDCt = c("C", "T"), GenePickerDDCt = genes)
    d <- prepared_ddCq_data()
    plain <- tempfile(fileext = ".pdf")
    save_result_plot(plain, d, "ddCq", "pdf")
    expect_equal(producer(plain), "pdf")
    greek <- d
    greek$plot_df$Sample[greek$plot_df$Sample == "T"] <- "Δtmk1"
    # a title typed by the user decides as well
    session$setInputs(ylab_customDDCt = "ΔΔCq of the target")
    titled <- tempfile(fileext = ".pdf")
    expect_no_warning(save_result_plot(titled, d, "ddCq", "pdf"))
    expect_equal(producer(titled), "cairo")
    session$setInputs(ylab_customDDCt = "")
    file <- tempfile(fileext = ".pdf")
    expect_no_warning(save_result_plot(file, greek, "ddCq", "pdf"))
    expect_gt(file.size(file), 1000)
    expect_equal(producer(file), "cairo")
  }))
})
