#' @name qRAT - qPCR Relative Expression Analysis Tool
#' @title Analysis report and saved settings
#' @author Daniel Flatschacher

####
# Report: one self-contained HTML file with the parameters, result tables and plots of an analysis
####

## data.frame as plain HTML table (numbers as in display_number(): `digits` decimals, below 1 significant digits;
## the result tables arrive rounded as in the app, see display_numbers()); a missing value is an empty cell
report_table <- function(df, digits = 3) {
  df <- as.data.frame(df, check.names = FALSE)
  if (nrow(df) == 0) return(tags$p(class = "muted", "No rows."))
  df[] <- lapply(df, function(x) {
    shown <- if (is.numeric(x)) vapply(display_number(x, digits), format, "", scientific = FALSE, trim = TRUE) else as.character(x)
    ifelse(is.na(x), "", shown)
  })
  tags$table(
    tags$thead(tags$tr(lapply(names(df), tags$th))),
    tags$tbody(lapply(seq_len(nrow(df)), function(i) tags$tr(lapply(df[i, , drop = TRUE], tags$td))))
  )
}

## ggplot as inline SVG, drawn in its figure size (attribute "size" in inches, see export_plot() in server.R) and
## shown up to twice that size, as in the app
report_plot <- function(p, width = 8, height = 4.5) {
  size <- attr(p, "size") %||% c(width, height)
  svg <- svglite::svgstring(width = size[1], height = size[2], standalone = FALSE)
  on.exit(grDevices::dev.off(), add = TRUE)
  print(p)
  tags$div(class = "figure", style = sprintf("max-width: %dpx;", round(2 * 96 * size[1])), HTML(as.character(svg())))
}

## versions of R and of the packages that do the calculations
report_versions <- function() {
  pk <- c("ddCt", "limma", "ctrlGene", "data.table", "dplyr", "ggplot2", "shiny")
  data.frame(Package = c("R", pk),
             Version = c(paste(R.version$major, R.version$minor, sep = "."),
                         vapply(pk, function(p) as.character(utils::packageVersion(p)), character(1))))
}

## build the report page
##   title:      heading, e.g. "Single Plate Analysis"
##   parameters: named character vector/list (label -> value); NULL or empty values are shown as "-"
##   tables:     named list of data.frames, with the numbers as they are shown
##   plots:      named list of ggplot objects (NULL entries are skipped)
##   app_version: version of qRAT
## Returns an htmltools tag (complete html document) for htmltools::save_html()
report_page <- function(title, parameters, tables = list(), plots = list(), app_version = "") {
  show <- function(v) {
    v <- unlist(v)
    if (length(v) == 0 || all(is.na(v)) || !any(nzchar(as.character(v)))) "-" else paste(v, collapse = ", ")
  }
  plots <- Filter(Negate(is.null), plots)
  tags$html(
    lang = "en",
    tags$head(
      tags$meta(charset = "utf-8"),
      tags$title(paste("qRAT report -", title)),
      tags$style(HTML("
        body { font-family: system-ui, -apple-system, 'Segoe UI', Roboto, Arial, sans-serif; color: #212529;
               max-width: 1000px; margin: 2rem auto; padding: 0 1rem; line-height: 1.45; }
        h1 { color: #325d88; margin-bottom: 0.2rem; }
        h2 { color: #325d88; border-bottom: 2px solid #e2e8f0; padding-bottom: 0.3rem; margin-top: 2.2rem; }
        h3 { margin-top: 1.5rem; }
        table { border-collapse: collapse; width: 100%; font-size: 0.9rem; margin: 0.5rem 0 1rem; }
        th { background: #325d88; color: #ffffff; text-align: left; padding: 6px 10px; }
        td { padding: 5px 10px; border-bottom: 1px solid #e2e8f0; }
        tr:nth-child(even) td { background: #f8f9fa; }
        table.params td:first-child { font-weight: 600; width: 34%; }
        .muted { color: #6c757d; font-size: 0.9rem; }
        svg { max-width: 100%; height: auto; }
        .figure svg { width: 100%; }
        @media print { h2 { page-break-after: avoid; } table, svg { page-break-inside: avoid; } }
      "))
    ),
    tags$body(
      tags$h1("qRAT analysis report"),
      tags$p(class = "muted", paste0(title, " · created ", format(Sys.time(), "%Y-%m-%d %H:%M"),
                                     if (nzchar(app_version)) paste0(" · qRAT ", app_version) else "")),
      tags$h2("Analysis parameters"),
      tags$table(class = "params", tags$tbody(lapply(names(parameters), function(n) {
        tags$tr(tags$td(n), tags$td(show(parameters[[n]])))
      }))),
      if (length(plots) > 0) tagList(
        tags$h2("Plots"),
        lapply(names(plots), function(n) tagList(tags$h3(n), report_plot(plots[[n]])))
      ),
      tags$h2("Tables"),
      lapply(names(tables), function(n) tagList(tags$h3(n), report_table(tables[[n]]))),
      tags$h2("Software"),
      report_table(report_versions()),
      tags$p(class = "muted",
             "Relative quantification with the ddCt package, statistics on the dCq values with the test named in the ",
             "parameters (limma, moderated t-test, unless another test was chosen), reference gene ranking with geNorm ",
             "(ctrlGene), BestKeeper or NormFinder. Please cite: Flatschacher D, Speckbacher V, ",
             "Zeilinger S. qRAT: an R-based stand-alone application for relative expression analysis of RT-qPCR data. ",
             "BMC Bioinformatics 23, 286 (2022).")
    )
  )
}


####
# Settings: which inputs are saved and how each one is set again
####

## inputs of one workflow (w = entry of workflow_ids in ui.R) as named vector id -> kind
##   kinds: select, vselect (virtual-select), radio, radiogroup, switch (input_switch), slider, text, num, order
settings_inputs <- function(w) {
  plot_inputs <- function(p) {
    ids <- c(
      stats::setNames(rep("select", 8), paste0(c("PlotData", "PlotType", "scale", "error_type", "colorpicker", "plotFont", "legendPosition", "signif_style"), p$sfx)),
      stats::setNames(rep("switch", 6), paste0(c("ShowErrorBar", "show_ref_line", "show_significance", "facet_by_gene", "asym_error", "show_points"), p$sfx)),
      stats::setNames(rep("text", 4), paste0(c("plotTitle", "xlab_custom", "ylab_custom", "legendTitle"), p$sfx)),
      stats::setNames(rep("slider", 3), paste0(c("axis_text_size", "xTextAngle", "line_width"), p$sfx)),
      stats::setNames(rep("vselect", 2), paste0(c("SamplePicker", "GenePicker"), p$sfx)),
      stats::setNames(rep("order", 2), paste0(c("x_order", "gene_order"), p$sfx)),
      stats::setNames(rep("num", 3), paste0(c("plot_w_", "plot_h_", "plot_res_"), p$exp)),
      stats::setNames("select", paste0("plot_format_", p$exp))
    )
    ids
  }
  c(
    stats::setNames(c("radiogroup", "vselect", "switch", "switch", "select", "slider", "slider"), c(w$sep, w$ntc, w$use_cq, w$use_sd, w$min_reps, w$max_ct, w$rep_dev)),
    if (w$multi) c(Id027 = "switch", IPC = "select", SamplePickerIPCcomparison = "vselect", PlateSelect = "select"),
    stats::setNames(c("vselect", "select"), c(w$candidates, w$method)),
    stats::setNames(c("vselect", "switch"), c(w$refs, w$group)),
    plot_inputs(w$dcq), plot_inputs(w$ddcq),
    stats::setNames("select", w$ddcq$mock),
    stats::setNames(c("select", "radio", "select", "select", "switch"), c(w$adjust, w$comp_type, w$comps, w$test, w$matched))
  )
}

## set one input to a saved value
apply_setting <- function(session, id, kind, value) {
  value <- unlist(value)
  switch(kind,
    select = if (length(value) > 0) updateSelectInput(session, id, selected = as.character(value)),
    vselect = updateVirtualSelect(id, selected = as.character(value), session = session),
    radio = if (length(value) > 0) updateRadioButtons(session, id, selected = as.character(value)),
    radiogroup = if (length(value) > 0) shinyWidgets::updateRadioGroupButtons(session, id, selected = as.character(value)),
    switch = update_switch(id, value = isTRUE(as.logical(value)), session = session),
    slider = if (length(value) > 0) updateSliderInput(session, id, value = as.numeric(value)),
    text = updateTextInput(session, id, value = if (length(value) > 0) as.character(value) else ""),
    num = if (length(value) > 0) updateNumericInput(session, id, value = as.numeric(value)),
    order = if (length(value) > 0) updateOrderInput(session, id, items = as.character(value))
  )
  invisible(NULL)
}
