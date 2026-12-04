# Plot type "Box Plot": a box for every sample and gene with at least box_min_n replicates, calculated from the dCq
# or ddCq values; mean, error bar and replicates for values with fewer replicates; a line for the calibrator.

layer_of <- function(p, geom) ggplot2::ggplot_build(p)$data[[which(vapply(p$layers, function(l) inherits(l$geom, geom), logical(1)))[1]]]
layers_of <- function(p, geom) ggplot2::ggplot_build(p)$data[vapply(p$layers, function(l) inherits(l$geom, geom), logical(1))]
has_layer <- function(p, geom) any(vapply(p$layers, function(l) inherits(l$geom, geom), logical(1)))

# a plate with six replicates of the samples C, T1 and T2 and three of T3; one replicate of T1 / GOI 1 lies far off
box_plate <- function() {
  set.seed(11)
  rows <- do.call(rbind, lapply(c("C", "T1", "T2", "T3"), function(s) do.call(rbind, lapply(c("ref G", "GOI 1", "GOI 2"), function(g) {
    n <- if (s == "T3") 3 else 6
    shift <- c(C = 0, T1 = -1.5, T2 = 1, T3 = -3)[[s]] * c("ref G" = 0, "GOI 1" = 1, "GOI 2" = 0.5)[[g]]
    cq <- c("ref G" = 20, "GOI 1" = 26, "GOI 2" = 24)[[g]] + shift + stats::rnorm(n, 0, 0.25)
    if (s == "T1" && g == "GOI 1") cq[2] <- cq[2] + 1.8
    data.frame(Sample = s, Gene = g, Cq = round(cq, 2))
  }))))
  plate <- data.frame(Well = paste0(rep(LETTERS[1:8], each = 12), 1:12)[seq_len(nrow(rows))], `Sample Name` = rows$Sample,
                      `Target Name` = rows$Gene, Cq = rows$Cq, check.names = FALSE)
  file <- tempfile(fileext = ".csv")
  utils::write.csv(plate, file, row.names = FALSE, quote = FALSE)
  file
}
setup_box <- function(session, file) {
  set_inputs(session, list(Sep = "auto", useCqRange = TRUE, useRepSD = FALSE, maxCt = c(5, 35), repDev = 0.3, NTC_Input = NULL,
                           groupSamples = FALSE, compType = "Single Comparison", limma_input = "dCq", adjustMethod = "BH"))
  session$setInputs(dtfile = upload(file))
  session$setInputs(Refs = "ref G", Mock = "C", Comps = "C")
}

test_that("box_summary: median, quartiles and Tukey whiskers of the dCq values, from five replicates", {
  units <- data.frame(Sample = rep(c("A", "B", "C"), c(5, 6, 4)), Gene = "g", unit = as.character(c(1:5, 1:6, 1:4)),
                      q = c(1, 2, 3, 4, 5,   1, 2, 3, 4, 5, 20,   1, 2, 3, 4))
  box <- box_summary(units, "dCq")
  expect_equal(box$Sample, c("A", "B", "C"))
  expect_equal(box$n, c(5L, 6L, 4L))
  expect_equal(unlist(box[1, 4:8], use.names = FALSE), c(1, 2, 3, 4, 5))
  # the value 20 lies more than 1.5 x the interquartile range above the box: the whisker ends at 5
  expect_equal(unlist(box[2, 4:8], use.names = FALSE), c(1, 2.25, 3.5, 4.75, 5))
  expect_true(all(is.na(box[3, 4:8])))                    # four replicates: no box
  expect_equal(box_min_n, 5)
  expect_false(anyNA(box_summary(units, "dCq", min_n = 4)$median))

  # the same boxes as ggplot2 draws from the values
  drawn <- ggplot2::layer_data(ggplot2::ggplot(units[units$Sample != "C", ], ggplot2::aes(Sample, q)) + ggplot2::geom_boxplot())
  expect_equal(as.matrix(box[1:2, 4:8]), as.matrix(drawn[, c("ymin", "lower", "middle", "upper", "ymax")]), ignore_attr = TRUE)

  # other scales: the box of the dCq values carried over, in the order of the values shown
  expect_equal(unlist(box_summary(units, "-dCq")[1, 4:8], use.names = FALSE), -c(5, 4, 3, 2, 1))
  expect_equal(unlist(box_summary(units, "RQ")[2, 4:8], use.names = FALSE), 2^-c(5, 4.75, 3.5, 2.25, 1))
  expect_equal(unlist(box_summary(units, "Fold Change")[1, 4:8], use.names = FALSE), 2^-(5:1))
  expect_equal(unlist(box_summary(units, "ddCt")[1, 4:8], use.names = FALSE), c(1, 2, 3, 4, 5))

  # the calibrator of a ddCq plot gets no box; replicates without a value do not count
  expect_equal(box_summary(units, "ddCt", baseline = "A")$Sample, c("B", "C"))
  units$q[1] <- NA
  expect_equal(box_summary(units, "dCq")$n[1], 4L)
  expect_true(is.na(box_summary(units, "dCq")$median[1]))
  expect_equal(nrow(box_summary(units[0, ], "dCq")), 0)
})

test_that("box plot: boxes on the places of the bars, mean and error bar below five replicates, a line for the calibrator", {
  file <- box_plate()
  quietly(testServer(server, {
    setup_box(session, file)
    samples <- c("C", "T1", "T2", "T3"); genes <- c("GOI 1", "GOI 2")
    session$setInputs(SamplePickerDDCt = samples, GenePickerDDCt = genes, PlotDataDDCt = "ddCt", PlotTypeDDCt = "Bar Chart",
                      ShowErrorBarDDCt = TRUE, show_pointsDDCt = TRUE, error_typeDDCt = "sd")
    figure <- function(d = prepared_ddCq_data()) {
      render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = "ddCq", export_mode = TRUE,
                       points = d$points, box = d$box)
    }
    expect_null(prepared_ddCq_data()$box)                 # other plot types carry no boxes
    bars <- layer_of(figure(), "GeomBar")

    session$setInputs(PlotTypeDDCt = "Box Plot")
    d <- prepared_ddCq_data()
    expect_setequal(d$box$Sample, c("T1", "T2", "T3"))    # not the calibrator
    expect_equal(d$box$n, c(6L, 6L, 6L, 6L, 3L, 3L))
    expect_equal(is.na(d$box$median), d$box$Sample == "T3")
    # the box is that of the ddCq values of the replicates
    q <- resultDdct()$units_rel
    q <- q$q[q$Sample == "T1" & q$Gene == "GOI 1"]
    expect_equal(unlist(d$box[1, c("q1", "median", "q3")], use.names = FALSE), stats::quantile(q, c(0.25, 0.5, 0.75), names = FALSE))
    expect_equal(d$box$whisker_high[1], sort(q)[5])       # the replicate that lies far off is an outlier
    expect_gt(max(q), d$box$whisker_high[1])

    p <- figure(d)
    expect_no_error(ggplot2::ggplot_build(p))
    expect_false(has_layer(p, "GeomBar"))
    rect <- layer_of(p, "GeomRect")
    expect_equal(nrow(rect), 4)
    on_bar <- function(x) vapply(x, function(v) which.min(abs(bars$x - v)), integer(1))
    i <- on_bar((rect$xmin + rect$xmax) / 2)
    expect_equal(rect$xmin, bars$xmin[i])
    expect_equal(rect$xmax, bars$xmax[i])
    expect_equal(sort(rect$ymin), sort(d$box$q1[!is.na(d$box$q1)]))
    expect_equal(sort(rect$ymax), sort(d$box$q3[!is.na(d$box$q3)]))
    # whiskers, median line and the mean lines of the values without a box
    lines <- do.call(rbind, lapply(layers_of(p, "GeomSegment"), function(l) l[, c("x", "xend", "y", "yend")]))
    vertical <- lines[lines$x == lines$xend, ]
    expect_equal(nrow(vertical), 8)
    expect_setequal(round(c(vertical$y, vertical$yend), 8), round(unlist(d$box[1:4, c("whisker_low", "q1", "q3", "whisker_high")]), 8))
    level <- lines[lines$y == lines$yend & lines$x != lines$xend, ]
    expect_true(all(round(d$box$median[1:4], 8) %in% round(level$y, 8)))
    means <- d$plot_df[d$plot_df$Sample %in% c("C", "T3"), ]
    expect_true(all(round(means$ddCt, 8) %in% round(level$y, 8)))
    expect_equal(nrow(level), 8)                           # four medians, two calibrator lines, two means
    expect_equal(unique(round(level$xend - level$x, 8)), unique(round(bars$xmax - bars$xmin, 8)))   # as wide as a bar
    # error bars only where no box is drawn, and none for the calibrator
    errors <- layer_of(p, "GeomErrorbar")
    expect_equal(sum(!is.na(errors$ymin)), 2)
    expect_true(all(round(errors$x[!is.na(errors$ymin)]) == 4))
    # all replicates but those of the calibrator
    points <- layer_of(p, "GeomPoint")
    expect_equal(nrow(points), 4 * 6 + 2 * 3)
    expect_false(any(round(points$x) == 1))

    # replicates switched off: only the outliers of the boxes and the values without a box keep their points
    session$setInputs(show_pointsDDCt = FALSE)
    d <- prepared_ddCq_data()
    expect_equal(nrow(d$points), 4 * 6 + 2 * 3)
    points <- layer_of(figure(d), "GeomPoint")
    outliers <- vapply(1:4, function(i) {
      v <- d$points$value[d$points$Sample == d$box$Sample[i] & d$points$Gene == d$box$Gene[i]]
      sum(v < d$box$whisker_low[i] | v > d$box$whisker_high[i])
    }, numeric(1))
    expect_gt(outliers[1], 0)
    expect_equal(nrow(points), sum(outliers) + 2 * 3)
    expect_equal(sum(round(points$x) == 4), 6)

    # fold change on a logarithmic axis: the same boxes, carried over
    session$setInputs(show_pointsDDCt = TRUE, PlotDataDDCt = "Fold Change", scaleDDCt = "log2", show_significanceDDCt = TRUE)
    fc <- prepared_ddCq_data()
    expect_equal(fc$box$median, 2^-d$box$median)
    expect_equal(fc$box$q1, 2^-d$box$q3)
    expect_equal(fc$box$whisker_low, 2^-d$box$whisker_high)
    p <- figure(fc)
    expect_no_error(ggplot2::ggplot_build(p))
    expect_equal(sort(layer_of(p, "GeomRect")$ymax), sort(log2(fc$box$q3[1:4])))
    # the significance labels stand above everything drawn for their value, outliers included
    labels <- layer_of(p, "GeomText")
    labels <- labels[nzchar(labels$label), ]
    highest <- vapply(seq_len(nrow(labels)), function(i) {
      at <- fc$plot_df[which.min(abs(bars$x[match(paste(fc$plot_df$Sample, fc$plot_df$Gene), paste(rep(samples, each = 2), genes))] - labels$x[i])), ]
      max(fc$points$value[fc$points$Sample == at$Sample & fc$points$Gene == at$Gene])
    }, numeric(1))
    expect_equal(nrow(labels), 6)
    expect_true(all(labels$y >= log2(highest) - 1e-9))
    for (style in c("brackets", "stars")) {
      session$setInputs(signif_styleDDCt = style, facet_by_geneDDCt = style == "brackets")
      expect_no_error(ggplot2::ggplot_build(figure(prepared_ddCq_data())))
    }

    # values behind the plot: the boxes, and no error bar where a box is drawn
    v <- plot_values(fc)
    expect_true(all(c("whisker_low", "q1", "median", "q3", "whisker_high") %in% names(v)))
    expect_equal(v$median[v$Sample == "T1"], fc$box$median[fc$box$Sample == "T1"])
    expect_true(all(is.na(v$error_bar_low[v$Sample %in% c("T1", "T2")])))
    expect_false(anyNA(v$error_bar_low[v$Sample == "T3"]))
    expect_true(all(is.na(v$median[v$Sample %in% c("C", "T3")])))
    expect_match(describe_plot("DDCt", "ddCq"), "Fold Change; box plot of the ddCq values", fixed = TRUE)
    expect_match(describe_plot("DDCt", "ddCq"), "at least 5 replicates, mean for the others; error bars: SD", fixed = TRUE)

    # the dCq plot of the same data: a box for the calibrator sample as well, which is a sample like the others there
    session$setInputs(SamplePicker = samples, GenePicker = genes, PlotData = "dCq", PlotType = "Box Plot", show_points = TRUE,
                      ShowErrorBar = TRUE)
    a <- prepared_dCq_data()
    expect_true("C" %in% a$box$Sample[!is.na(a$box$median)])
    p <- render_qPCR_plot(a$plot_df, a$stats, a$col_val, a$err_col, a$ylab, input_type = "dCq", export_mode = TRUE,
                          points = a$points, box = a$box)
    expect_equal(nrow(layer_of(p, "GeomRect")), 6)
  }))
})

test_that("box plot with three replicates: no boxes, the mean of every value with error bar and replicates", {
  quietly(testServer(server, {
    setup_single(session)
    session$setInputs(SamplePickerDDCt = c("C", "T"), GenePickerDDCt = c("GOI 1", "GOI 2"), PlotDataDDCt = "Fold Change",
                      PlotTypeDDCt = "Box Plot", ShowErrorBarDDCt = TRUE, show_pointsDDCt = FALSE, scaleDDCt = "normal")
    d <- prepared_ddCq_data()
    expect_true(all(is.na(d$box$median)))
    expect_true(all(d$box$n < box_min_n))
    p <- render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = "ddCq", export_mode = TRUE,
                          points = d$points, box = d$box)
    expect_no_error(ggplot2::ggplot_build(p))
    expect_false(has_layer(p, "GeomRect"))
    lines <- layer_of(p, "GeomSegment")
    expect_equal(sort(lines$y), sort(d$plot_df$FC))        # one line per value, at the mean
    expect_equal(lines$y, lines$yend)
    # the replicates are shown although the switch is off: without a box they are all that shows the spread
    points <- layer_of(p, "GeomPoint")
    expect_equal(nrow(points), sum(d$plot_df$n[d$plot_df$Sample == "T"]))
    expect_equal(sum(!is.na(layer_of(p, "GeomErrorbar")$ymin)), 2)
    # the legend names the genes by the colour of their lines
    expect_equal(sort(unique(lines$colour)), sort(unname(p$scales$get_scales("colour")$palette(2))))
    # the same plot is drawn when the boxes are not passed on
    q <- render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = "ddCq", export_mode = TRUE, points = d$points)
    expect_equal(layer_of(q, "GeomSegment")$y, lines$y)
  }))
})
