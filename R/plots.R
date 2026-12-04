#' @name qRAT - qPCR Relative Expression Analysis Tool
#' @title Table options and the plots of the raw data, quality and reference finder tabs
#' @author Daniel Flatschacher

# the functions in this file take data and return a table option list, a ggiraph widget or UI;
# the result plots (dCq/ddCq) are built in server.R (render_qPCR_plot)


## table options
# tables are sent to the browser completely (renderDT(server = FALSE)), so that Copy/Export contain all rows
# the button "Show all rows", the pager and the info line only appear when the table has more rows than one page
table_page_length <- 10
table_options <- function() {
  list(
    dom = "Brtip",
    pageLength = table_page_length,
    autoWidth = FALSE,
    buttons = list(
      list(extend = "collection", buttons = c("copy", "csv", "excel", "pdf"), text = "Export"),
      # extend = "": DT needs the field for every button, an empty value means a plain button
      list(extend = "", text = "Show all rows", className = "show-all-rows",
           action = JS(sprintf(
             "function (e, dt) { var all = dt.page.len() === -1; dt.page.len(all ? %d : -1).draw(); this.text(all ? 'Show all rows' : 'Show fewer rows'); }",
             table_page_length)))
    ),
    drawCallback = JS(sprintf(
      "function () { var api = this.api(), box = $(api.table().container()), info = api.page.info(), more = info.recordsDisplay > %d;
         box.find('.dataTables_paginate').toggle(info.pages > 1);
         box.find('.dataTables_info').toggle(more);
         box.find('.show-all-rows').toggle(more); }",
      table_page_length))
  )
}


## output of an interactive plot (ui.R): width of its card, height from its aspect ratio (.girafe in the styles)
## fill role removed: girafeOutput() (ggiraph >= 0.9.7) would take the height of the bslib card, which has none
qrat_plot_output <- function(outputId, ...) {
  # girafeOutput() returns a list of tags; the fill role is the class "html-fill-item" of the widget
  htmltools::tagQuery(girafeOutput(outputId, ...))$removeClass("html-fill-item")$allTags()
}

## common ggiraph settings: tooltip, hover highlight, zoom, responsive width
## selection by click only where it is used (Plate View), switched off elsewhere
##   max_width: NULL or the largest width on the page in pixels (a small figure is then not blown up to the width of
##              the card); in full screen the plot takes the room it gets (styles in ui.R)
qrat_girafe <- function(p, width_svg, height_svg, selection = opts_selection(type = "none"), max_width = NULL) {
  widget <- girafe(
    ggobj = p, width_svg = width_svg, height_svg = height_svg,
    options = list(
      opts_sizing(rescale = TRUE),
      opts_tooltip(css = "background:#ffffff;color:#212529;border:1px solid #ced4da;border-radius:6px;padding:6px 10px;font-size:12px;box-shadow:0 2px 6px rgba(0,0,0,0.15);",
                   opacity = 1, use_fill = FALSE),
      opts_hover(css = "opacity:0.7;cursor:pointer;"),
      selection,
      opts_zoom(min = 1, max = 5),
      opts_toolbar(saveaspng = TRUE, pngname = "qRAT_plot")
    )
  )
  if (is.null(max_width)) return(widget)
  htmlwidgets::onRender(widget, sprintf(
    "function(el) { el.style.maxWidth = '%dpx'; el.style.marginLeft = 'auto'; el.style.marginRight = 'auto'; }", round(max_width)))
}


####
# Plots for raw data and quality (ggiraph; single and multi plate use the same functions)
####

qc_theme <- function() {
  theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          axis.text.x = element_text(angle = 45, hjust = 1),
          legend.title = element_text(face = "bold"))
}

## Plate View: heatmap of the Cq values per well; data_id = row number in the raw data, so that
## the wells selected by click can be taken over as wells excluded by hand
plate_view_plot <- function(pv, row_id, selected = character(0)) {
  pv <- as.data.frame(pv)
  pv$row_id <- as.character(row_id)
  pv$col <- as.integer(pv$num)
  pv$row_letter <- factor(pv$text, levels = rev(sort(unique(pv$text))))
  pv$tooltip <- paste0("<b>Well ", pv$text, pv$num, "</b><br>Sample: ", html_text(pv$Sample), "<br>Gene: ", html_text(pv$Gene),
                       "<br>Cq: ", ifelse(is.na(pv$Ct), "NA", round(pv$Ct, 2)))
  p <- ggplot(pv, aes(x = col, y = row_letter, fill = Ct, tooltip = tooltip, data_id = row_id)) +
    geom_tile_interactive(color = "white", linewidth = 0.6) +
    scale_fill_distiller(palette = "RdYlBu", direction = 1, name = "Cq", na.value = "grey85") +
    scale_x_continuous(position = "top", breaks = sort(unique(pv$col)), expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    coord_fixed() +
    labs(x = NULL, y = NULL, title = "Plate View") +
    theme_minimal(base_size = 14) +
    theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", hjust = 0.5),
          axis.text = element_text(size = 12, colour = "grey20"))
  ratio <- length(unique(pv$text)) / length(unique(pv$col))
  qrat_girafe(p, width_svg = 6, height_svg = 6 * ratio + 1.2,
              selection = opts_selection(type = "multiple", selected = selected,
                                         css = "stroke:#000000;stroke-width:3px;opacity:0.55;"))
}

## smoothing width of the Cq distribution, the same for every sample: with a width per sample, a sample whose
## values are almost identical (an inter-plate calibrator) gets a peak that flattens all other curves
density_bandwidth <- function(cq) {
  cq <- cq[is.finite(cq)]
  bw <- if (length(unique(cq)) >= 2) stats::bw.nrd0(cq) else NA_real_
  if (is.finite(bw) && bw > 0) bw else 1
}

## Cq distribution per sample; hovering highlights the curve of a sample
cq_density_plot <- function(df) {
  df <- as.data.frame(df) %>% filter(!is.na(Ct))
  n <- length(unique(df$Sample))
  # Set1 has only 9 colours; with more samples they are interpolated
  cols <- if (n <= 9) RColorBrewer::brewer.pal(max(3, n), "Set1")[seq_len(n)] else colorRampPalette(RColorBrewer::brewer.pal(9, "Set1"))(n)
  p <- ggplot(df, aes(x = Ct, colour = Sample)) +
    geom_density_interactive(aes(tooltip = Sample, data_id = Sample), linewidth = 0.8, bw = density_bandwidth(df$Ct)) +
    geom_rug() +
    scale_colour_manual(values = cols) +
    labs(title = "Cq Distribution", x = "Cq", y = "Density", colour = "Samples") +
    qc_theme() + theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
  qrat_girafe(p, width_svg = 6, height_svg = 4.5)
}

## number of wells per sample that are used in the analysis, that were removed by the filter and that have no Cq value
## (the three numbers of the key figures above the plot)
replicate_status_plot <- function(bad, data) {
  not_used <- as.data.frame(bad) %>%
    mutate(status = ifelse(Reason == "No Cq value", "no Cq value", "removed by the filter")) %>%
    count(Sample, status)
  # with grouped samples the wells are counted per biological sample (original name), like the wells not used
  data <- as.data.frame(data)
  if ("BioSample" %in% names(data)) data$Sample <- data$BioSample
  used <- data %>% filter(!is.na(Ct)) %>% count(Sample) %>% mutate(status = "used")
  colours <- c("used" = "#A6CEE3", "removed by the filter" = "#1F78B4", "no Cq value" = "grey80")
  together <- bind_rows(used, not_used) %>% mutate(status = factor(status, levels = names(colours)))
  p <- ggplot(together, aes(x = Sample, y = n, fill = status,
                            tooltip = paste0("<b>", html_text(Sample), "</b><br>", status, ": ", n), data_id = paste(Sample, status))) +
    geom_col_interactive(position = position_stack(reverse = TRUE), color = "black", linewidth = 0.5) +
    scale_fill_manual(values = colours, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(title = "Wells per Sample: Used and Not Used", x = NULL, y = "Number of wells") +
    qc_theme()
  qrat_girafe(p, width_svg = 6, height_svg = 4.5)
}

## x positions of single values on the boxes or bars that ggplot2 dodges within a sample: the genes present in a
## sample share the dodge width in the order of the legend, the values of one gene are spread within its slot
##   sample, gene: factors (levels = order on the axis and in the legend)
##   spread:       share of the slot over which the values of one gene are spread
dodged_positions <- function(sample, gene, dodge = 0.8, spread = 0.5) {
  x <- rep(NA_real_, length(sample))
  for (s in unique(as.character(sample))) {
    rows <- which(sample == s)
    present <- sort(unique(as.integer(gene[rows])))
    slot <- dodge / length(present)
    for (g in present) {
      i <- rows[as.integer(gene[rows]) == g]
      centre <- match(s, levels(sample)) + (match(g, present) - (length(present) + 1) / 2) * slot
      x[i] <- centre + (seq_along(i) - (length(i) + 1) / 2) / length(i) * slot * spread
    }
  }
  x
}

## Cq values per sample and gene (box and single replicates)
replicate_boxplot <- function(data) {
  df <- as.data.frame(data) %>% filter(!is.na(Ct))
  plate <- if ("PlateNumber" %in% names(df)) paste0("Plate ", df$PlateNumber, ", ") else ""
  df$tooltip <- paste0("<b>", html_text(df$Sample), " / ", html_text(df$Gene), "</b><br>", plate, "Well ", df$Well, "<br>Cq: ", round(df$Ct, 2))
  df$point_id <- paste0("pt", seq_len(nrow(df)))
  df$Sample <- factor(as.character(df$Sample))
  df$Gene <- factor(as.character(df$Gene))
  genes <- levels(df$Gene)
  cols <- colorRampPalette(RColorBrewer::brewer.pal(11, "Spectral"))(max(length(genes), 2))[seq_along(genes)]
  # the points sit on the box of their gene, also in samples in which not every gene was measured
  df$point_x <- dodged_positions(df$Sample, df$Gene, dodge = 0.8)
  p <- ggplot(df, aes(x = Sample, y = Ct, fill = Gene)) +
    geom_boxplot(position = position_dodge(0.8), outlier.shape = NA, alpha = 0.6, color = "grey25") +
    geom_point_interactive(aes(x = point_x, tooltip = tooltip, data_id = point_id),
                           shape = 21, size = 1.8, color = "black") +
    scale_fill_manual(values = setNames(cols, genes)) +
    labs(title = "Variation within Samples", x = NULL, y = "Cq", fill = "Genes") +
    qc_theme()
  qrat_girafe(p, width_svg = 6, height_svg = 4.5)
}


## explanation of geNorm in the reference finder (single and multi plate)
genorm_description <- function() {
  tagList(
    tags$h5("geNorm Algorithm", style = "color: #2c3e50;"),
    tags$p("geNorm ranks candidate reference genes by their expression stability across all samples."),

    tags$div(
      style = "background-color: #f8f9fa; border-left: 5px solid #2ecc71; padding: 15px; margin: 10px 0;",
      tags$b("Interpretation:"),
      tags$ul(
        tags$li(tags$b("M value:"), " average pairwise variation of a gene with the other candidate genes, in the set from which it was excluded (the two most stable genes share the M of their pair)."),
        tags$li(tags$b("Rule of Thumb:"), " A lower M value indicates higher expression stability."),
        tags$li("Values ", tags$b("< 0.5"), " are generally considered stable in homogeneous samples (up to 1 in heterogeneous samples).")
      )
    ),

    tags$h6("How it works:"),
    tags$p("For every candidate, geNorm computes the standard deviation of its log-ratios with each other candidate across the samples; the mean of these values is the M value. The least stable gene is removed step by step and M is recalculated, until the two most stable genes remain (shared rank 1). The calculation uses the mean Cq per sample and gene; samples without a value for all candidate genes are skipped."),

    tags$hr(),

    tags$div(
      style = "font-size: 0.85rem; color: #7f8c8d;",
      tags$p(tags$i("Reference: Vandesompele J, De Preter K, Pattyn F, et al. Accurate normalization of real-time quantitative RT-PCR data by geometric averaging of multiple internal control genes. Genome Biol. 2002;3(7):research0034."))
    )
  )
}



## explanation of BestKeeper in the reference finder
bestkeeper_description <- function() {
  tagList(
    tags$h5("BestKeeper Algorithm", style = "color: #2c3e50;"),
    tags$p("BestKeeper judges every candidate reference gene by the variation of its own Cq values and by how well it follows all candidates together."),
    tags$div(
      style = "background-color: #f8f9fa; border-left: 5px solid #2ecc71; padding: 15px; margin: 10px 0;",
      tags$b("Interpretation:"),
      tags$ul(
        tags$li(tags$b("SD:"), " mean absolute deviation of the Cq values of a gene across the samples. Lower = more stable; genes with ", tags$b("SD > 1"), " are considered unstable."),
        tags$li(tags$b("CV:"), " the same variation in percent of the mean Cq."),
        tags$li(tags$b("r:"), " correlation of the gene with the BestKeeper index (geometric mean Cq of all candidates per sample). A high r means the gene behaves like the group.")
      )
    ),
    tags$h6("How it works:"),
    tags$p("The genes are ranked by SD. The calculation uses the mean Cq per sample and gene; samples without a value for all candidate genes are skipped. Unlike geNorm, BestKeeper looks at each gene on its own, so two co-regulated genes do not support each other."),
    tags$hr(),
    tags$div(
      style = "font-size: 0.85rem; color: #7f8c8d;",
      tags$p(tags$i("Reference: Pfaffl MW, Tichopad A, Prgomet C, Neuvians TP. Determination of stable housekeeping genes, differentially regulated target genes and sample integrity: BestKeeper - Excel-based tool using pair-wise correlations. Biotechnol Lett. 2004;26(6):509-515."))
    )
  )
}

## reference gene ranking as bar chart, most stable gene first (green = stable, red = unstable)
##   res:   Gene, Rank, the stability value (column `value`: "M" for geNorm, "Stability" for NormFinder,
##          "SD" for BestKeeper) and, for several plates, Coverage (share of plates the gene was measured on)
stability_plot <- function(res, title, value = "M") {
  label <- switch(value, M = "geNorm M value", Stability = "NormFinder stability value", "BestKeeper SD [± Cq]")
  res$stability <- res[[value]]
  res$tooltip <- paste0("<b>", html_text(res$Gene), "</b><br>", label, ": ", round(res$stability, 4), "<br>Rank: ", res$Rank,
                        if (!is.null(res$Coverage)) paste0("<br>Plate Coverage: ", res$Coverage) else "")
  p <- ggplot(res, aes(x = reorder(Gene, stability), y = stability, fill = stability, tooltip = tooltip, data_id = Gene)) +
    geom_bar_interactive(stat = "identity", alpha = 0.8) +
    scale_fill_gradient(low = "#2ecc71", high = "#e74c3c") +
    theme_minimal(base_size = 14) +
    labs(x = "Candidate Genes", y = paste(label, "(lower = more stable)"), title = title) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
  qrat_girafe(p, width_svg = 7, height_svg = 5)
}

## width of a line in the units of ggplot2 (linewidth) for a width in points, the unit of the journals
## (ggplot2 draws linewidth 1 as 72.27 / 25.4 * 0.75 = 2.13 pt)
line_width <- function(pt) pt / (72.27 / 25.4 * 0.75)

## theme of the result plots in the style of journal figures: axis lines only, no grid, no boxes; all text in one
## size and black (journals ask for 5-7 pt), lines in one width; margins, ticks and legend keys follow the font size
##   font_pt: size of all text in points;  family: font family;  line_pt: width of axis lines and ticks in points
theme_qrat <- function(font_pt = 7, family = "", line_pt = 0.5) {
  line <- line_width(line_pt)
  pt <- function(share) grid::unit(share * font_pt, "pt")
  theme_classic(base_size = font_pt, base_family = family, base_line_size = line, base_rect_size = line) +
    theme(
      text = element_text(colour = "black"),
      axis.text = element_text(colour = "black", size = font_pt),
      axis.title = element_text(size = font_pt),
      axis.line = element_line(colour = "black", linewidth = line, lineend = "square"),
      axis.ticks = element_line(colour = "black", linewidth = line),
      axis.ticks.length = pt(0.35),
      plot.title = element_text(size = font_pt, face = "bold", hjust = 0.5),
      legend.title = element_text(size = font_pt), legend.text = element_text(size = font_pt),
      legend.key = element_blank(), legend.key.size = pt(1), legend.background = element_blank(),
      legend.key.spacing.y = pt(0.3), legend.box.spacing = pt(1), legend.margin = margin(0, 0, 0, 0),
      strip.background = element_blank(), strip.text = element_text(size = font_pt, colour = "black"),
      panel.border = element_blank(), panel.grid = element_blank(), panel.spacing = pt(1.2),
      plot.margin = margin(0.6 * font_pt, 0.6 * font_pt, 0.6 * font_pt, 0.6 * font_pt)
    )
}

## titles of the y axis with their symbols: the result plots name their values in plain text ("Fold Change
## (2^-ddCq)"), the figure shows the formula (plotmath: also drawn by the pdf device, which has no Greek letters)
##   label: default title from plot_data(); any other text (a title typed by the user) is returned as it is
axis_title <- function(label) {
  switch(as.character(label),
    "Relative Quantity (2^-dCq)" = quote("Relative quantity (" * 2^{-Delta * "Cq"} * ")"),
    "Fold Change (2^-ddCq)" = quote("Fold change (" * 2^{-Delta * Delta * "Cq"} * ")"),
    "Delta Cq" = quote(Delta * "Cq"),
    "-Delta Cq" = quote(-Delta * "Cq"),
    "Delta Delta Cq" = quote(Delta * Delta * "Cq"),
    label
  )
}

## place of a gene within a sample on the x axis: every gene of the plot has its own place in every sample, also
## where a sample lacks a gene (the bars then keep their width and their position, the place stays empty)
##   sample, gene: position of the sample on the axis and of the gene in the legend (integers)
##   n_genes: number of genes that share a sample (1 if every gene has its own panel);  dodge: width they share
slot_position <- function(sample, gene, n_genes, dodge = bar_dodge) {
  sample + (gene - (n_genes + 1) / 2) * dodge / n_genes
}
## share of the distance between two samples that the bars of one sample take, and the share of its place a bar fills
bar_dodge <- 0.8
bar_fill <- 0.9
## plot type "Box Plot": replicates per sample and gene from which a box is drawn (see box_summary()); with fewer
## the single values are shown (Krzywinski & Altman 2014, Nat Methods 11:119)
box_min_n <- 5

## names from the data file as text in the HTML tooltips of ggiraph ("<", "&" and quotes would be read as markup)
html_text <- function(x) htmltools::htmlEscape(as.character(x))

## TRUE if the sample names do not fit side by side below the x axis: estimated from the size of the figure, with
## 0.56 of the font size as width of a character (Arial/Helvetica)
##   samples: names on the x axis;  font_pt: font size in points;  plot_width: width of the figure in inches
##   columns: number of panels side by side;  legend: names in a legend to the right of the panels, or NULL
labels_overlap <- function(samples, font_pt, plot_width, columns = 1, legend = NULL) {
  samples <- unique(as.character(samples))
  if (length(samples) < 2) return(FALSE)
  text <- function(x) 0.56 * font_pt * max(nchar(as.character(x)), 1)
  beside <- 6.5 * font_pt + if (length(legend) > 0) text(legend) + 3 * font_pt else 0   # axis, margins, legend
  panel <- (plot_width * 72 - beside) / columns - if (columns > 1) 3 * font_pt else 0
  text(samples) + 0.4 * font_pt > panel / length(samples)
}

## x positions of the single replicates of a bar: side by side around the centre of the bar instead of on top of
## each other, in the order of the replicates
##   centre: centre of the bar of every point;  key: bar a point belongs to;  width: width the points may take
spread_points <- function(centre, key, width) {
  k <- stats::ave(seq_along(centre), key, FUN = seq_along)
  n <- stats::ave(seq_along(centre), key, FUN = length)
  centre + ifelse(n > 1, ((k - 1) / pmax(n - 1, 1) - 0.5) * width * pmin(1, (n - 1) / 4), 0)
}

## value at which the bars start on a logarithmic axis, which has no zero: a tenth of the shown range below the
## lowest value (at least a tenth of one step of the axis)
##   values: everything drawn for the bars (values, ends of the error bars, replicate points)
log_baseline <- function(values, base_name = "log2") {
  base <- if (base_name == "log2") 2 else 10
  v <- values[is.finite(values) & values > 0]
  if (length(v) == 0) return(1)
  min(v) / base^(0.1 * max(log(max(v) / min(v), base), 1))
}

## ticks of a log2 axis: powers of two, every k-th power for a wide range (at most about n ticks), always counted from
## 1 = 2^0, so that 1 (no change, the level of the calibrator) is labelled whenever it lies within the axis
log2_breaks <- function(limits, n = 6) {
  limits <- range(limits[is.finite(limits) & limits > 0])
  if (!all(is.finite(limits))) return(numeric(0))
  powers <- seq(floor(log2(limits[1])), ceiling(log2(limits[2])))
  step <- max(1, round((length(powers) - 1) / (n - 1)))
  powers <- powers[powers %% step == 0]
  2^powers[2^powers >= limits[1] * (1 - 1e-9) & 2^powers <= limits[2] * (1 + 1e-9)]
}

## logarithmic y axis; "log2": ticks at the powers of two, labelled with the value itself (0.25, 0.5, 1, 2, 4),
## "log10": tick labels written as powers (10^-1, 10^2)
##   baseline: value at which bars start and the axis begins (see log_baseline()); NULL for plots without bars
log_y_scale <- function(base_name, baseline = NULL) {
  base <- if (base_name == "log2") 2 else 10
  .x <- NULL
  # ggplot2 draws a bar from zero of the transformed values: the transformation is zero at the baseline
  from <- baseline %||% 1
  trans <- scales::new_transform(
    paste0(base_name, "-from-", format(from)),
    transform = function(x) log(x / from, base), inverse = function(x) from * base^x, domain = c(1e-300, Inf)
  )
  expand <- if (is.null(baseline)) waiver() else expansion(mult = c(0, 0.05))
  if (base == 2) {
    return(scale_y_continuous(
      trans = trans, breaks = log2_breaks, expand = expand,
      labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE, digits = 3)
    ))
  }
  scale_y_continuous(
    trans = trans, expand = expand,
    breaks = scales::trans_breaks(base_name, function(x) base^x),
    labels = function(x) scales::math_format(10^.x)(round(log10(x), 6))   # rounded: 10^0 instead of 10^-9.6e-17
  )
}

## one key figure as a small tile, and a row of them (styles: .summary-tile in ui.R)
summary_tile <- function(label, value, highlight = FALSE) {
  div(class = if (highlight) "summary-tile summary-tile-warn" else "summary-tile",
      span(class = "summary-value", value), span(class = "summary-label", label))
}
summary_row <- function(...) div(class = "d-flex flex-wrap align-items-center gap-2 mb-3", ...)

## key figures of the loaded data (Raw Data tab): only what is in the file (filter result: filter_summary())
##   raw:      raw data, one row per well
##   n_plates: number of plates (NULL for a single plate)
data_summary <- function(raw, n_plates = NULL) {
  summary_row(
    if (!is.null(n_plates)) summary_tile("Plates", n_plates),
    summary_tile("Samples", length(unique(raw$Sample[raw$Sample != ""]))),
    summary_tile("Genes", length(unique(raw$Gene[raw$Gene != ""]))),
    summary_tile("Wells with Cq", sum(!is.na(raw$Ct))),
    summary_tile("Wells without Cq", sum(is.na(raw$Ct) & raw$Sample != ""))
  )
}

## result of the quality filter (Filtering & Quality tab, next to its settings)
##   overview:   status per group of replicates, from replicate_overview() (Wells = measured, Valid = used)
##   removed:    wells that are not used, with the column Reason ("No Cq value": nothing was removed there)
##   n_controls: wells of the samples marked as NTC/RT-, which are left out before the filter
filter_summary <- function(overview, removed, n_controls = 0) {
  filtered <- removed$Reason[removed$Reason != "No Cq value"]
  reasons <- sort(table(filtered), decreasing = TRUE)
  summary_row(
    summary_tile("Wells with Cq", sum(overview$Wells) - sum(removed$Reason == "No Cq value")),
    summary_tile("Wells used", sum(overview$Valid)),
    summary_tile("Wells removed by the filter", length(filtered), highlight = length(filtered) > 0),
    if (n_controls > 0) summary_tile("Wells of NTC/RT- samples", n_controls),
    if (length(filtered) > 0) span(class = "summary-label", paste0(reasons, " x ", reason_words(names(reasons)), collapse = ", "))
  )
}


## significance brackets for a result plot: one bracket per significant comparison (adjusted p <= 0.05), from
## the bar of a gene in one sample to the bar of the same gene in the other, stacked above the highest value
##   df:       plot data with Sample (factor, levels = order on the x axis), Gene, `value` and `top`
##             (upper end of bar, error bar and replicate points)
##   stats:    statistics table (genes, group1, group2, adj.p.value), see limma_table()
##   faceted:  TRUE if every gene has its own panel (brackets are then stacked per gene)
##   log_axis: TRUE for a logarithmic y axis (equal steps are then equal ratios)
##   dodge:    width the bars of one sample share (see slot_position())
##   label_height: share of the panel height that a label needs, see label_share()
##   axis_low: value at which a logarithmic axis begins if that is below the values (see log_baseline())
## returns list(segments = data.frame(Gene, x, xend, y, yend), labels = data.frame(Gene, x, y, room, label))
## or NULL if there is nothing to draw; room = height the axis has to reach for the highest label of the panel
significance_brackets <- function(df, stats, faceted = FALSE, log_axis = FALSE, dodge = bar_dodge, label_height = 0.05,
                                  axis_low = NULL) {
  if (is.null(stats) || nrow(stats) == 0 || !all(c("group1", "group2") %in% names(stats))) return(NULL)
  df <- as.data.frame(df)
  df$Sample <- droplevels(as.factor(df$Sample))
  # genes in the order of the plot: the factor levels set by the caller, otherwise sorted as ggplot2 does
  gene_order <- levels(droplevels(as.factor(df$Gene)))
  df$Gene <- as.character(df$Gene)
  # x position of every bar: every gene of the plot has its place in every sample, in the order of the legend
  df$x <- slot_position(as.integer(df$Sample), if (faceted) 1 else match(df$Gene, gene_order),
                        if (faceted) 1 else length(gene_order), dodge)
  df <- df[!is.na(df$value) & !is.na(df$Sample) & (!log_axis | df$value > 0), ]
  stats <- stats[!is.na(stats$adj.p.value) & stats$adj.p.value <= 0.05, ]
  key <- paste(df$Sample, df$Gene, sep = "\r")
  stats$x1 <- df$x[match(paste(stats$group1, stats$genes, sep = "\r"), key)]
  stats$x2 <- df$x[match(paste(stats$group2, stats$genes, sep = "\r"), key)]
  stats <- stats[!is.na(stats$x1) & !is.na(stats$x2), ]
  if (nrow(stats) == 0) return(NULL)
  stats$label <- signif_symbol(stats$adj.p.value)
  stats$panel <- if (faceted) as.character(stats$genes) else "all"
  df$panel <- if (faceted) df$Gene else "all"

  segments <- list(); labels <- list()
  for (panel in unique(stats$panel)) {
    d <- df[df$panel == panel, ]
    st <- stats[stats$panel == panel, ]
    st <- st[order(abs(st$x2 - st$x1), pmin(st$x1, st$x2)), ]   # short brackets below long ones
    top <- max(d$top, na.rm = TRUE)
    low <- if (log_axis) min(d$value, axis_low, na.rm = TRUE) else min(d$value, 0, na.rm = TRUE)
    first <- length(labels) + 1
    for (k in seq_len(nrow(st))) {
      if (log_axis) {
        factor <- max(top / low, 2)^0.07
        y <- top * factor^k
        foot <- y / factor^0.3
      } else {
        step <- 0.07 * max(top - low, abs(top) * 0.1, 1e-9)
        y <- top + k * step
        foot <- y - 0.3 * step
      }
      gene <- st$genes[k]
      segments[[length(segments) + 1]] <- data.frame(Gene = gene, x = c(st$x1[k], st$x1[k], st$x2[k]), xend = c(st$x1[k], st$x2[k], st$x2[k]),
                                                     y = c(foot, y, y), yend = c(y, y, foot), stringsAsFactors = FALSE)
      labels[[length(labels) + 1]] <- data.frame(Gene = gene, x = (st$x1[k] + st$x2[k]) / 2, y = y, room = NA_real_, label = st$label[k], stringsAsFactors = FALSE)
    }
    # the label of the highest bracket of the panel needs room above it
    room <- headroom(y, low, label_height, log_axis)
    for (i in first:length(labels)) labels[[i]]$room <- room
  }
  list(segments = do.call(rbind, segments), labels = do.call(rbind, labels))
}

## share of the panel height that one line of text needs, estimated from the size of the figure
## (text has a fixed size, the y axis is in data units: the axis has to reach far enough for a label on top)
##   font_pt:       font size of the label in points
##   plot_height:   height of the whole figure in inches
##   panel_rows:    number of panel rows (facets), 1 without facets
##   faceted:       TRUE if the panels have a title strip
##   legend_on_top: TRUE if the legend is above or below the panels
label_share <- function(font_pt, plot_height = 5, panel_rows = 1, faceted = FALSE, legend_on_top = FALSE) {
  around <- 5 * font_pt + if (legend_on_top) 3 * font_pt else 0          # axis title, axis text, margins, legend
  panel <- (plot_height * 72 - around) / panel_rows - if (faceted) 2.5 * font_pt else 0
  min(1.6 * font_pt / max(panel, font_pt), 0.6)
}

## value the y axis has to reach so that a label of `share` (of the panel height) fits above `top`
##   low: lowest value shown in the panel (the axis adds 5 % on both ends, hence the factor 1.1)
headroom <- function(top, low, share = 0.05, log_axis = FALSE) {
  share <- min(max(1.1 * share, 0.01), 0.7)
  if (log_axis) {
    span <- max(log(top / low), log(2))
    return(exp(log(top) + span * share / (1 - share)))
  }
  span <- max(top - low, abs(top) * 0.1, 1e-9)
  top + span * share / (1 - share)
}

## figure sizes of journals (width x height in mm) offered for the plot export. The widths fit the Nature Portfolio
## journals: single column 88 mm (Nature 89), double column 180 mm (Nature 183), in between 120-136 mm
figure_sizes <- list("Single column (88 x 65 mm)" = c(88, 65), "1.5 columns (120 x 85 mm)" = c(120, 85),
                     "Double column (180 x 110 mm)" = c(180, 110))
## size of the result plots as long as nothing else is chosen (inches, as in the inputs of the export)
default_figure <- round(figure_sizes[["1.5 columns (120 x 85 mm)"]] / 25.4, 2)

## TRUE if a text has characters that the pdf device cannot write (it knows Latin-1 only, no Greek letters)
beyond_latin1 <- function(text) {
  text <- as.character(unlist(text))
  text <- text[!is.na(text)]
  any(is.na(iconv(enc2utf8(text), "UTF-8", "latin1")))
}


####
# Order of the genes in a plot
####

## genes in the order of the plot: bars within a sample, legend, colours and the panels of "Facet by Gene"
##   genes: genes of the plot;  order: the user's order (input "Gene Ordering") or NULL
## genes named in `order` come first in that order, all others follow alphabetically (the default order)
gene_levels <- function(genes, order = NULL) {
  genes <- unique(as.character(genes))
  c(intersect(as.character(order), genes), sort(setdiff(genes, as.character(order))))
}

## items of "Gene Ordering" for a new set of genes (other reference gene, other data)
##   current: the items shown in the input
## an order the user arranged is kept, new genes are added at the end; an alphabetical list stays alphabetical
carry_gene_order <- function(genes, current = NULL) {
  current <- as.character(current)
  if (length(current) == 0 || identical(current, sort(current))) sort(unique(as.character(genes))) else gene_levels(genes, current)
}


####
# Replicate overview (Filtering & Quality)
####

## heatmap sample x gene of the replicate status after the filter; every tile shows "valid / measured" wells
##   overview: result of replicate_overview() (with PlateNumber for several plates: one panel per plate)
replicate_overview_plot <- function(overview) {
  df <- as.data.frame(overview)
  df$Sample <- factor(df$Sample, levels = rev(unique(as.character(df$Sample))))
  df$Gene <- factor(df$Gene, levels = unique(as.character(df$Gene)))
  plate <- if ("PlateNumber" %in% names(df)) paste0("Plate ", df$PlateNumber, "<br>") else ""
  df$tooltip <- paste0("<b>", html_text(df$Sample), " / ", html_text(df$Gene), "</b><br>", plate, df$Status, "<br>Valid wells: ", df$Valid, " of ", df$Wells,
                       ifelse(is.na(df$Mean), "", paste0("<br>Mean Cq: ", round(df$Mean, 2))),
                       ifelse(is.na(df$SD), "", paste0("<br>SD: ", round(df$SD, 2))))
  df$tile_id <- paste0("tile", seq_len(nrow(df)))
  colours <- c("OK" = "#cfe8d5", "SD above limit" = "#f6d28b", "Single value" = "#f3b48a", "Not detected" = "#d9d9d9", "No value" = "#e08a8a")
  p <- ggplot(df, aes(x = Gene, y = Sample, fill = Status)) +
    # show.legend = TRUE: a level that does not occur gets its label but no colour key otherwise (ggplot2 >= 3.5)
    geom_tile_interactive(aes(tooltip = tooltip, data_id = tile_id), color = "white", linewidth = 0.8, show.legend = TRUE) +
    geom_text(aes(label = paste0(Valid, "/", Wells)), size = 3, color = "grey20") +
    scale_fill_manual(values = colours, drop = FALSE, name = NULL) +
    scale_x_discrete(position = "top") +
    labs(title = "Valid Replicates per Sample and Gene", x = NULL, y = NULL) +
    qc_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 0), panel.grid = element_blank(), legend.position = "bottom")
  if ("PlateNumber" %in% names(df)) p <- p + facet_wrap(~ paste("Plate", PlateNumber), scales = "free")
  height <- max(4.5, 1.6 + 0.28 * nlevels(df$Sample) * (if ("PlateNumber" %in% names(df)) ceiling(length(unique(df$PlateNumber)) / 2) else 1))
  qrat_girafe(p, width_svg = 7, height_svg = min(height, 14))
}


## explanation of NormFinder in the reference finder
normfinder_description <- function() {
  tagList(
    tags$h5("NormFinder Algorithm", style = "color: #2c3e50;"),
    tags$p("NormFinder estimates for every candidate gene how much its expression varies once the differences in the amount of material between the samples are removed. It looks at every gene on its own, so two co-regulated genes do not support each other as they do in geNorm."),
    tags$div(
      style = "background-color: #f8f9fa; border-left: 5px solid #2ecc71; padding: 15px; margin: 10px 0;",
      tags$b("Interpretation:"),
      tags$ul(
        tags$li(tags$b("Stability value:"), " lower = more stable. It is on the Cq scale: 0.25 means a typical deviation of a quarter of a cycle."),
        tags$li(tags$b("Without groups"), " (samples not grouped): the standard deviation of the gene across the samples."),
        tags$li(tags$b("With groups"), " (biological replicates grouped in the analysis settings): the variation within the groups combined with the systematic difference between the groups. A gene that is regulated by the treatment gets a high value even if its replicates agree well.")
      )
    ),
    tags$h6("How it works:"),
    tags$p("The calculation uses the mean Cq per sample and gene; with grouped samples every biological replicate is one sample and the group names are the groups. Samples without a value for all candidate genes are skipped. NormFinder needs at least three candidate genes; the authors recommend five to ten candidates and at least eight samples per group. With few samples the ranking is uncertain."),
    tags$hr(),
    tags$div(
      style = "font-size: 0.85rem; color: #7f8c8d;",
      tags$p(tags$i("Reference: Andersen CL, Jensen JL, Ørntoft TF. Normalization of real-time quantitative reverse transcription-PCR data: a model-based variance estimation approach to identify genes suited for normalization, applied to bladder and colon cancer data sets. Cancer Res. 2004;64(15):5245-5250."))
    )
  )
}


## line segments of a dendrogram for a tree from hclust(): leaves at x = 1..n in the order of the tree,
## heights as in the tree; returns data.frame(x, xend, y, yend)
dendrogram_segments <- function(tree) {
  n <- length(tree$order)
  leaf_x <- numeric(n); leaf_x[tree$order] <- seq_len(n)
  node_x <- numeric(nrow(tree$merge))
  position <- function(i) if (i < 0) c(leaf_x[-i], 0) else c(node_x[i], tree$height[i])
  seg <- vector("list", nrow(tree$merge))
  for (j in seq_len(nrow(tree$merge))) {
    a <- position(tree$merge[j, 1]); b <- position(tree$merge[j, 2]); h <- tree$height[j]
    node_x[j] <- (a[1] + b[1]) / 2
    seg[[j]] <- data.frame(x = c(a[1], b[1], a[1]), xend = c(a[1], b[1], b[1]), y = c(a[2], b[2], h), yend = c(h, h, h))
  }
  do.call(rbind, seg)
}

## heatmap of the expression matrix: every gene centred on its mean (colour = log2 difference to the gene mean);
## genes and columns ordered by hierarchical clustering, column tree and group of every column above the tiles
##   em: from expression_matrix()
expression_heatmap <- function(em) {
  m <- em$matrix
  centred <- m - rowMeans(m, na.rm = TRUE)
  cols <- cluster_order(t(centred)); rows <- cluster_order(centred)
  n <- ncol(m); G <- nrow(m)
  df <- data.frame(Gene = rep(rownames(m), n), label = rep(colnames(m), each = G), group = rep(em$group, each = G),
                   raw = as.vector(m), value = as.vector(centred), stringsAsFactors = FALSE)
  df$x <- match(df$label, colnames(m)[cols$order])
  df$y <- G + 1 - match(df$Gene, rownames(m)[rows$order])
  df$tooltip <- paste0("<b>", html_text(df$Gene), "</b><br>", html_text(df$label), ifelse(df$group == df$label, "", paste0(" (", html_text(df$group), ")")),
                       ifelse(is.na(df$raw), "<br>no value",
                              paste0("<br>-dCq: ", round(df$raw, 2), "<br>Difference to the gene mean: ", sprintf("%+.2f", df$value),
                                     " (", signif(2^df$value, 3), "-fold)")))
  df$tile_id <- paste0("heat", seq_len(nrow(df)))
  limit <- max(abs(df$value), 0.5, na.rm = TRUE)
  p <- ggplot(df) +
    geom_tile_interactive(aes(x = x, y = y, fill = value, tooltip = tooltip, data_id = tile_id), color = "white", linewidth = 0.6) +
    scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", midpoint = 0, limits = c(-limit, limit), na.value = "grey85",
                         name = "log2 difference\nto the gene mean") +
    scale_x_continuous(breaks = seq_len(n), labels = colnames(m)[cols$order], expand = expansion(add = 0.1)) +
    scale_y_continuous(breaks = seq_len(G), labels = rev(rownames(m)[rows$order]), expand = expansion(add = 0.1)) +
    labs(title = paste0("Expression of the Target Genes per ", tools::toTitleCase(em$level)), x = NULL, y = NULL) +
    qc_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(), legend.position = "right")
  top <- G + 0.5
  if (any(em$group != colnames(m))) {                       # columns are replicates: show their group
    strip <- data.frame(x = seq_len(n), y = top + 0.3, group = em$group[cols$order])
    # Dark2 has 8 colours; with more groups they are interpolated (otherwise the strip loses its marks)
    groups <- sort(unique(as.character(strip$group)))
    dark2 <- RColorBrewer::brewer.pal(8, "Dark2")
    group_colours <- if (length(groups) <= 8) scales::brewer_pal(palette = "Dark2")(length(groups)) else colorRampPalette(dark2)(length(groups))
    p <- p + geom_point(data = strip, aes(x = x, y = y, colour = group), shape = 15, size = 3) +
      scale_colour_manual(values = setNames(group_colours, groups), name = "Sample")
    top <- top + 0.6
  }
  if (!is.null(cols$tree) && max(cols$tree$height) > 0) {
    seg <- dendrogram_segments(cols$tree)
    room <- max(1, 0.25 * G)
    seg$y <- top + seg$y / max(cols$tree$height) * room; seg$yend <- top + seg$yend / max(cols$tree$height) * room
    p <- p + geom_segment(data = seg, aes(x = x, xend = xend, y = y, yend = yend), colour = "grey35", linewidth = 0.4)
  }
  qrat_girafe(p, width_svg = min(max(7, 2.5 + 0.35 * n), 14), height_svg = min(max(4.5, 2.5 + 0.3 * G), 12))
}

## PCA plot: one point per sample or biological replicate
##   pca: from expression_pca() (with scores)
pca_plot <- function(pca) {
  df <- pca$scores
  df$tooltip <- paste0("<b>", html_text(df$label), "</b>", ifelse(df$group == df$label, "", paste0("<br>", html_text(df$group))),
                       "<br>PC1: ", round(df$PC1, 2), "<br>PC2: ", round(df$PC2, 2))
  df$point_id <- paste0("pc", seq_len(nrow(df)))
  left_out <- if (pca$dropped > 0) paste0("; ", pca$dropped, " gene(s) without a value in every ", pca$level, " left out") else ""
  p <- ggplot(df, aes(x = PC1, y = PC2, colour = group)) +
    geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
    geom_point_interactive(aes(tooltip = tooltip, data_id = point_id), size = 3.5, alpha = 0.9) +
    geom_text(aes(label = label), vjust = -1.1, size = 3, colour = "grey25", check_overlap = TRUE) +
    scale_x_continuous(expand = expansion(mult = 0.12)) + scale_y_continuous(expand = expansion(mult = 0.15)) +
    labs(title = "Principal Component Analysis", subtitle = paste0("-dCq of ", pca$genes, " target genes", left_out),
         x = sprintf("PC1 (%.0f %% of the variance)", pca$share[1]), y = sprintf("PC2 (%.0f %% of the variance)", pca$share[2]), colour = "Sample") +
    # numbers on the x axis are not turned (qc_theme() turns the sample names of the other quality plots)
    qc_theme() + theme(legend.position = if (all(df$group == df$label)) "none" else "right",
                       axis.text.x = element_text(angle = 0, hjust = 0.5))
  if (length(unique(df$group)) <= 8) p <- p + scale_colour_brewer(palette = "Dark2")
  qrat_girafe(p, width_svg = 7, height_svg = 5)
}
