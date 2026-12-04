#' @name qRAT - qPCR Relative Expression Analysis Tool
#' @title UI for the qRAT Shiny app
#' @author Daniel Flatschacher


####
# Configuration & Design Tokens
####
accent_blue <- "#325d88"
primary_col <- "#5a7d9a" 
success_col <- "#4e9a5a"
warning_col <- "#f47c3c"
info_col    <- "#29abe0"
page_bg_col  <- "#ffffff" 
card_header_bg <- "#ecf0f1" 
card_bg_col  <- "#ffffff" 

colorlist <- c("Okabe-Ito", "Paired", "Spectral", "Blues", "Greens", "Greys", "Oranges", "Purples", "Reds", "BrBG", "PiYG", "PRGn", "PuOr", "RdBu", "RdYlBu", "RdYlGn", "viridis")


####
# Bar below the Plate View: wells clicked in the heatmap are applied as manual exclusions
####
plate_selection_bar <- function(button_id, note = NULL) {
  div(
    class = "d-flex flex-wrap align-items-center gap-2 mt-2",
    actionButton(button_id, "Exclude selected wells", icon = icon("ban"), class = "btn-outline-danger btn-sm"),
    span(class = "text-muted small",
         "Click wells to select them (outlined). The selected wells are excluded in addition to the filter rules; an empty selection removes the exclusions.",
         note)
  )
}


####
# Card of the Statistics tab with the global test over all samples (note_id: which test and why it may be missing)
####
global_test_card <- function(note_id, table_id) {
  card(full_screen = TRUE,
       card_header(tagList(icon("layer-group"), "Global Test: Any Difference Among the Samples")),
       card_body(uiOutput(note_id), DTOutput(table_id, fill = FALSE)))
}


####
# Quality views of a workflow (Filtering & Quality) as one card with tabs, the overview plot first
#   ids:        output ids: overview_plot, overview_table, unused_table, unused_count, filter_plot, boxplot, miqe
#   all_plates: TRUE for the multi plate workflow (wording of the note)
####
quality_card <- function(ids, all_plates = FALSE) {
  navset_card_underline(
    full_screen = TRUE,
    nav_panel("Replicate Overview",
              qrat_plot_output(ids$overview_plot, height = "500px"),
              accordion(open = FALSE, class = "accordion-flush",
                        accordion_panel("Values as table", icon = bsicons::bs_icon("table"),
                                        DTOutput(ids$overview_table, fill = FALSE)))),
    nav_panel(title = tagList("Wells Not Used", uiOutput(ids$unused_count, inline = TRUE)), value = "Wells Not Used",
              p(class = "text-muted small mb-2",
                paste0("Wells that are not part of the analysis", if (all_plates) " (all plates)", ", with the reason. "),
                "\"No Cq value\" means the file has no value for the well; nothing was removed there."),
              DTOutput(ids$unused_table, fill = FALSE)),
    nav_panel("Wells per Sample", qrat_plot_output(ids$filter_plot, height = "500px")),
    nav_panel("Variation within Samples", qrat_plot_output(ids$boxplot, height = "500px")),
    nav_panel("MIQE Compliance", uiOutput(ids$miqe))
  )
}

####
# Result of a step (Relative dCq, Relative ddCq) as one card: plot, table and, for dCq, heatmap and PCA
# (ddCq differs from dCq by a constant per gene, so its heatmap and PCA would show the same picture)
#   title:    heading of the card
#   plot_id, table_id: outputs of the result plot and of the table with its values
#   overview: NULL or list(heatmap, pca, note) with the output ids of the sample overview
####
result_card <- function(title, plot_id, table_id, overview = NULL) {
  panels <- list(
    # the plot is drawn in its figure size and shown up to twice as large; the height given here is the largest
    # height on screen, and the styles (.result-plot) keep the whole plot within the window
    nav_panel("Plot", div(class = "result-plot", qrat_plot_output(plot_id, height = "760px"))),
    nav_panel("Table", DTOutput(table_id, fill = FALSE))
  )
  if (!is.null(overview)) {
    panels <- c(panels, list(
      nav_panel("Heatmap",
                p(class = "text-muted small mb-2", "All samples and target genes at a glance, as a check before the comparisons: -dCq (log2 expression relative to the reference genes), every gene centred on its mean. Rows and columns are ordered by similarity. With grouped samples every biological replicate is a column; replicates of one group should lie next to each other."),
                qrat_plot_output(overview$heatmap, height = "500px")),
      nav_panel("PCA",
                p(class = "text-muted small mb-2", "Principal component analysis of the same values: samples with a similar expression pattern lie close together. A replicate far from its group is worth a look in the raw data."),
                uiOutput(overview$note), qrat_plot_output(overview$pca, height = "450px"))
    ))
  }
  do.call(navset_card_underline, c(list(full_screen = TRUE, title = title), panels))
}

####
# Reference Finder: the result over the full width, the description of the algorithm folded below it
#   ids: output ids: table, plot, hint_table, hint_plot (what to do while there is no result), description
####
finder_cards <- function(ids) {
  tagList(
    navset_card_underline(
      full_screen = TRUE,
      title = tagList(icon("list-check"), "Reference Gene Stability"),
      nav_panel("Ranking Table", uiOutput(ids$hint_table), DTOutput(ids$table, fill = FALSE)),
      nav_panel("Stability Plot", uiOutput(ids$hint_plot), qrat_plot_output(ids$plot, height = "500px"))
    ),
    accordion(open = FALSE, class = "mb-3",
              accordion_panel("About the algorithm and how to read the result", icon = bsicons::bs_icon("info-circle"),
                              uiOutput(ids$description)))
  )
}


####
# Two cards side by side (table and plots of a step); below each other when a card would be narrower than 400 px
# heights_equal = "row": side by side the cards are equally high, below each other each has its own height
####
card_pair <- function(...) {
  layout_column_wrap(width = "400px", heights_equal = "row", ...)
}


####
# Hint shown in the main area until a file has been read successfully (instead of empty cards)
####
upload_hint <- function(flag, what) {
  conditionalPanel(
    condition = paste0("!output.", flag),
    div(
      class = "alert alert-info d-flex align-items-center gap-3 mb-3", role = "status",
      icon("upload", class = "fa-lg"),
      div(
        tags$b("No data loaded yet. "), what, " in the sidebar to start (.csv, .txt or Excel). ",
        "To try qRAT, click ", tags$b("Example data"), " there or download the ",
        tags$a(href = "https://github.com/DaniFlat/qRAT/raw/main/example_data/qRAT_example_data.zip",
               target = "_blank", rel = "noopener", "example files"), "."
      )
    )
  )
}


####
# Label with an info icon; the explanation appears when the pointer rests on the icon (or on focus)
####
with_tip <- function(label, text) {
  span(label, " ", tooltip(info_icon(), text, placement = "right"))
}

## info icon with a name for screen readers (aria-label "More information"); the <title> element of
## bs_icon() is removed, browsers would show it as a second tooltip
info_icon <- function() {
  icon <- bsicons::bs_icon("info-circle", class = "text-muted", title = "More information")
  HTML(sub("<title>[^<]*</title>", "", as.character(icon)))
}


####
# Sidebar settings of the four plot tabs (dCq/ddCq, Single/Multi Plate) as an accordion
#   sfx:           suffix of the plot inputs ("", "DDCt", "Multi", "DDCtMulti")
#   exp:            suffix of the export inputs ("dCq", "ddCq", "Multi", "DDCtMulti")
#   download_id:    ID of the download button
#   data_choices:   choices for the data type (RQ/dCq or Fold Change/ddCt)
#   format_choices: export formats (first entry is the default)
#   scale_default:  y-axis at the start ("normal" = linear, "log2", "log10")
####
plot_settings_sidebar <- function(sfx, exp, download_id, data_choices, format_choices, scale_default = "normal") {
  accordion(
    multiple = TRUE,
    open = "Data Visualization",
    class = "mb-3",
    accordion_panel(
      "Data Selection", icon = bsicons::bs_icon("funnel"),
      qrat_multiselect(paste0("SamplePicker", sfx), "Filter Samples"),
      qrat_multiselect(paste0("GenePicker", sfx), "Filter Genes")
    ),
    accordion_panel(
      "Data Visualization", icon = bsicons::bs_icon("bar-chart"),
      layout_column_wrap(
        width = 1/2,
        qrat_select(paste0("PlotData", sfx), "Data Type", choices = data_choices),
        qrat_select(paste0("PlotType", sfx), with_tip("Plot Type", "Bar Chart and Dot Plot show the mean. Box Plot shows the distribution of the replicates: centre line = median, box = first to third quartile, whiskers = most extreme replicate within 1.5 x the interquartile range, points beyond the whiskers = outliers; calculated from the dCq or ddCq values. A box needs at least 5 replicates of a sample and gene: with fewer, the mean (a line), its error bar (if Error Bars is on) and the replicates are shown instead. Meant for 5 or more biological replicates per group (Group Biological Replicates)."), choices = c("Bar Chart", "Dot Plot", "Box Plot"))
      ),
      layout_column_wrap(
        width = 1/2,
        qrat_select(paste0("scale", sfx), with_tip("Y-Axis", "Linear or logarithmic axis. Fold changes and relative quantities are ratios, so a log axis shows up- and down-regulation symmetrically. It has no zero: in a bar chart the bars start at the lower end of the axis, and the error bars are those of the dCq or ddCq value. dCq, -dCq and ddCq are log2 values already and are always shown on a linear axis."), choices = c("linear" = "normal", "log10", "log2"), selected = scale_default),
        qrat_select(paste0("error_type", sfx), with_tip("Error Type", "SD: spread of the replicates. SEM: uncertainty of the mean. Both include the reference gene. With grouped samples they describe the biological replicates, otherwise the technical replicates. In a Box Plot only for the values drawn as a mean."), choices = c("SD" = "sd", "SEM" = "sem"), selected = "sem")
      ),
      # one switch per line: side by side their labels wrap in the narrow sidebar (.switch-list in the styles)
      div(
        class = "switch-list",
        # error bars and single values are on from the start: journals ask for both in a bar chart
        input_switch(paste0("ShowErrorBar", sfx), with_tip("Error Bars", "Mean plus/minus SD or SEM (see Error Type); values with fewer than 2 replicates have none. In a Box Plot only for the values drawn as a mean (fewer than 5 replicates); boxes have no error bars."), TRUE),
        input_switch(paste0("asym_error", sfx), with_tip("Asymmetric Error", "For relative quantity and fold change: error bars from the error of the dCq or ddCq value, carried over to the linear scale. The upper bar is then longer than the lower one. On a logarithmic axis the error bars are always drawn this way. In a Box Plot only for the values drawn as a mean."), FALSE),
        input_switch(paste0("show_points", sfx), with_tip("Replicates", "Shows the single replicates as points (biological replicates if samples are grouped). For relative quantity and fold change the bar is the geometric mean of the points (the mean of their dCq or ddCq values), so on a linear axis it can lie below their arithmetic mean. The calibrator of the tab Relative ddCq is the baseline and has neither points nor an error bar. In a Box Plot with this switch off, only the outliers and the replicates of values without a box are drawn."), TRUE),
        input_switch(paste0("show_ref_line", sfx), with_tip("Ref. Line", "Dashed line at 1 for fold change and relative quantity, at 0 for dCq, -dCq and ddCq. In the tab Relative ddCq this is the level of the calibrator, in the tab Relative dCq the point where target and reference gene(s) have the same Cq (dCq 0, RQ 1). The axis is extended to the line if necessary."), FALSE),
        input_switch(paste0("facet_by_gene", sfx), "Facet by Gene", FALSE),
        input_switch(paste0("show_significance", sfx), with_tip("Significance (*)", "Labels from the Statistics tab (adjusted p-value): ns > 0.05, * <= 0.05, ** <= 0.01, *** <= 0.001, **** <= 0.0001. Set the comparison there; it follows the calibrator until another comparison reference is chosen."), FALSE)
      ),
      conditionalPanel(
        paste0("input.show_significance", sfx),
        qrat_select(paste0("signif_style", sfx),
                    with_tip("Significance Shown As", "Stars: above the bar, dot or box of the sample that was compared. Brackets: a line between the two samples compared, per gene; comparisons that are not significant are not drawn. With many genes, brackets are easier to read with Facet by Gene."),
                    choices = c("Stars above the bars" = "stars", "Brackets between samples" = "brackets"))
      )
    ),
    accordion_panel(
      "Plot Appearance", icon = bsicons::bs_icon("palette"),
      textInput(paste0("plotTitle", sfx), "Plot Title"),
      layout_column_wrap(
        width = 1/2,
        textInput(paste0("xlab_custom", sfx), "X-Axis Label"),
        textInput(paste0("ylab_custom", sfx), "Y-Axis Label")
      ),
      layout_column_wrap(
        width = 1/2,
        qrat_select(paste0("colorpicker", sfx), "Color Palette", choices = colorlist),
        qrat_select(paste0("plotFont", sfx), "Font", choices = c("Sans-serif" = "sans", "Serif" = "serif", "Monospace" = "mono"))
      ),
      layout_column_wrap(
        width = 1/2,
        sliderInput(paste0("axis_text_size", sfx), with_tip("Font Size (pt)", "Size of all text of the figure in points, at the size set under Download Plot. Journals usually ask for 5 to 7 pt."), min = 5, max = 20, value = 7),
        sliderInput(paste0("line_width", sfx), with_tip("Line Width (pt)", "Width of axis lines, ticks, error bars and brackets in points. Journals usually ask for 0.25 to 1 pt."), min = 0.25, max = 2, value = 0.5, step = 0.25)
      ),
      sliderInput(paste0("xTextAngle", sfx), with_tip("X-Angle", "Angle of the sample names. At 0 they are turned by 45 degrees if they do not fit side by side."), min = 0, max = 90, value = 0),
      layout_column_wrap(
        width = 1/2,
        textInput(paste0("legendTitle", sfx), "Legend Title", placeholder = "none"),
        qrat_select(paste0("legendPosition", sfx), "Legend Position", choices = c("Right" = "right", "None" = "none"))
      ),
      orderInput(paste0("x_order", sfx), with_tip("Sample Ordering", "Drag and drop to reorder."), items = NULL, width = "100%"),
      orderInput(paste0("gene_order", sfx), with_tip("Gene Ordering", "Drag and drop to reorder. The gene order sets the bars within a sample, the legend and the panels of Facet by Gene."), items = NULL, width = "100%")
    ),
    accordion_panel(
      "Download Plot", icon = bsicons::bs_icon("download"),
      qrat_select(paste0("plot_preset_", exp), with_tip("Figure Size", "Size of the finished figure; the plot on screen is drawn in this size, so font size and line width are those of the download. The widths fit the columns of the Nature Portfolio journals (single column 88-89 mm, double column 180-183 mm); check the author guidelines of your journal."),
                  choices = c("Custom" = "", stats::setNames(names(figure_sizes), names(figure_sizes))),
                  selected = "1.5 columns (120 x 85 mm)"),
      layout_column_wrap(
        width = 1/2,
        numericInput(paste0("plot_w_", exp), with_tip("Width (in)", "In inches (1 in = 25.4 mm). Choose a Figure Size above for the journal widths in mm."), value = default_figure[1], min = 1, max = 30, step = 0.1),
        numericInput(paste0("plot_h_", exp), "Height (in)", value = default_figure[2], min = 1, max = 30, step = 0.1)
      ),
      layout_column_wrap(
        width = 1/2,
        qrat_select(paste0("plot_format_", exp), "Format", choices = format_choices),
        numericInput(paste0("plot_res_", exp), with_tip("Resolution (x 100 dpi)", "For png: 3 = 300 dpi, 6 = 600 dpi. pdf and svg are vector formats and always sharp."), value = 3, min = 1, max = 12)
      ),
      downloadButton(download_id, "Download Plot", class = "btn-primary w-100"),
      tooltip(downloadButton(paste0(download_id, "_data"), "Plot Data (.csv)", class = "btn-outline-primary btn-sm w-100 mt-2"),
              "The values behind the plot, e.g. as source data for a journal.", placement = "right")
    )
  )
}

####
# Sidebar of a workflow page, shared by Single Plate and Multiple Plates; the panel shown follows the active main tab
#   w: input ids and the texts that differ (workflow_ids)
####
workflow_ids <- list(
  single = list(
    multi = FALSE, tabs = "tabsSingle",
    sep = "Sep", upload = "dtfile", example = "example_single", assign = "assign_single", upload_label = "Upload (.csv, .txt, .xlsx, .rdml)",
    sep_help = "Only for text files that are not read correctly with 'auto'.",
    upload_help = "The export of your instrument or your own table.",
    ntc = "NTC_Input", old_filter_mode = "filterMode", use_cq = "useCqRange", use_sd = "useRepSD", min_reps = "minReps",
    max_ct = "maxCt", rep_dev = "repDev",
    open_filter = "open_manual_filter", filter_status = "manual_filter_status",
    candidates = "ref_candidates", run_val = "run_val_btn", apply_ref = "apply_best_ref",
    finder_title = "Stability Analysis",
    finder_help = "After Run Validation: sets the two top-ranked genes as Reference Gene(s) of the tabs Relative dCq and Relative ddCq.",
    refs = "Refs", group = "groupSamples", open_group = "open_grouping_modal",
    open_eff = "open_efficiency", eff_status = "efficiency_status", method = "ref_method",
    report = "download_report", bundle = "download_all", save_settings = "save_settings", load_settings = "load_settings",
    uploaded = "fileUploadedSingle", load_settings_start = "load_settings_start",
    dcq = list(sfx = "", exp = "dCq", download = "download_plot_dCq"),
    ddcq = list(sfx = "DDCt", exp = "ddCq", download = "download_plot_ddCq", mock = "Mock"),
    adjust = "adjustMethod", test = "statTest", matched = "matchedSamples", comp_type = "compType", comps = "Comps",
    add = "add_btn", rm = "rm_btn", boxes = "comparisonBoxes_ui"
  ),
  multi = list(
    multi = TRUE, tabs = "tabsMulti",
    sep = "SepM", upload = "plates", example = "example_multi", assign = "assign_multi", upload_label = "Upload all plates (.csv, .txt, .xlsx, .rdml)",
    sep_help = "Only for text files that are not read correctly with 'auto'.",
    upload_help = "One file per plate. Hold [Ctrl] or [Cmd] to select several files.",
    ntc = "NTC_Input_MP", old_filter_mode = "filterModeMP", use_cq = "useCqRangeMP", use_sd = "useRepSDMP", min_reps = "minRepsMP",
    max_ct = "maxCtMulti", rep_dev = "repDevMulti",
    open_filter = "open_manual_filter_MP", filter_status = "manual_filter_status_MP",
    candidates = "ref_candidates_multi", run_val = "run_val_btn_multi", apply_ref = "apply_best_ref_multi",
    finder_title = "Stability Analysis (Multi-Plate)",
    finder_help = "After Run Validation: sets the two top-ranked genes as Reference Gene(s) of the tabs Relative dCq and Relative ddCq.",
    refs = "RefsM", group = "groupSamplesMulti", open_group = "open_grouping_modalMulti",
    open_eff = "open_efficiencyMulti", eff_status = "efficiency_statusMulti", method = "ref_method_multi",
    report = "download_reportMulti", bundle = "download_allMulti", save_settings = "save_settingsMulti", load_settings = "load_settingsMulti",
    uploaded = "fileUploadedMulti", load_settings_start = "load_settings_startMulti",
    dcq = list(sfx = "Multi", exp = "Multi", download = "download_plot_MultiAbs"),
    ddcq = list(sfx = "DDCtMulti", exp = "DDCtMulti", download = "download_plot_MultiRel", mock = "MockM"),
    adjust = "adjustMethodMulti", test = "statTestMulti", matched = "matchedSamplesMulti", comp_type = "compTypeM", comps = "CompsM",
    add = "add_btnM", rm = "rm_btnM", boxes = "comparisonBoxesM_ui"
  )
)

# The tabs of a workflow in the order of the analysis (values of the tab inputs; the titles carry the step number)
workflow_steps <- list(
  single = c("Raw Data", "Filtering & Quality", "Reference Finder", "Relative dCq", "Relative ddCq", "Statistics"),
  multi = c("Raw Data", "Filtering & Quality", "Inter-Plate Calibration", "Reference Finder", "Relative dCq", "Relative ddCq", "Statistics")
)
step_title <- function(steps, name) paste0(match(name, steps), ". ", name)

# What a file has to look like, shown below the upload: a small example and the template to download
format_help <- function() {
  cell <- function(...) lapply(list(...), tags$td)
  tags$details(
    class = "mt-2",
    tags$summary(class = "small", style = paste0("color: ", accent_blue, ";"), "Which format do I need?"),
    div(class = "small mt-2",
        "One row per well with the sample, the gene and the Cq value. The names of the columns do not matter much - ",
        "qRAT recognises the exports of common instruments, and asks you if it does not.",
        tags$table(class = "table table-sm table-bordered my-2", style = "font-size: 0.75rem;",
                   tags$thead(tags$tr(lapply(c("Well", "Sample", "Gene", "Cq"), tags$th))),
                   tags$tbody(tags$tr(cell("A1", "Control", "GAPDH", "18.2")), tags$tr(cell("A2", "Control", "GAPDH", "18.3")),
                              tags$tr(cell("A3", "Control", "TP53", "24.6")), tags$tr(cell("...", "", "", "")))),
        "The well column is optional. A table with one row per sample and one column per gene works as well.",
        tags$br(),
        tags$a(href = "www/example_data/qRAT_template.csv", download = "qRAT_template.csv", icon("download"), " Download template (.csv)"))
  )
}

sidebar_section <- function(title, ...) tags$div(class = "sidebar-section", tags$h6(title), ...)
help_text <- function(...) span(class = "help-block", ...)

workflow_sidebar <- function(w) {
  # panel shown while one of the given main tabs is active
  on_tab <- function(tabs, ...) {
    conditionalPanel(condition = paste0("input.", w$tabs, " == '", tabs, "'", collapse = " || "), ...)
  }
  when <- function(id, value, ...) conditionalPanel(condition = paste0("input.", id, " == ", value), ...)

  sidebar(
    # a quarter of the window, between 260 and 350 px; calc() because sidebar() accepts no bare clamp()
    width = "calc(clamp(260px, 26vw, 350px))",
    title = "Analysis Parameters",

    # --- Raw Data ---
    on_tab("Raw Data",
      sidebar_section("Data Import",
        fileInput(w$upload, with_tip(w$upload_label, w$upload_help), multiple = w$multi, width = "100%", accept = paste0(".", supported_extensions)),
        layout_column_wrap(
          width = 1/2, gap = "0.5rem",
          actionButton(w$example, "Example data", icon = icon("flask"), class = "btn-outline-primary btn-sm w-100"),
          if (!w$multi) actionButton("paste_single", "Paste data", icon = icon("paste"), class = "btn-outline-primary btn-sm w-100")
        ),
        format_help(),
        tags$details(
          class = "mt-2",
          tags$summary(class = "small text-muted", "Advanced"),
          div(class = "mt-2",
              radioGroupButtons(w$sep, with_tip("Data separator", w$sep_help), choices = c("auto", "comma", "tab", "semicolon"),
                                status = "primary", size = "sm"),
              actionLink(w$assign, "Assign columns by hand", icon = icon("table-columns")))
        )
      ),
      # continuing an earlier analysis starts here: the settings need the data, so the field appears with them
      conditionalPanel(
        condition = paste0("output.", w$uploaded),
        sidebar_section("Saved Settings",
          fileInput(w$load_settings_start,
                    with_tip("Load Settings (.json)", "Continue an earlier analysis: a file written with Save Settings (at the end of the sidebar of the result tabs) restores all choices incl. manual exclusions, groups and efficiencies."),
                    accept = ".json", width = "100%"))
      )
    ),

    # --- Filtering & Quality ---
    on_tab("Filtering & Quality",
      sidebar_section("Experimental Controls",
        qrat_multiselect(w$ntc, with_tip("NTC/RT- Samples", "Samples chosen here are controls: their wells are left out of all calculations."), search = FALSE)
      ),
      sidebar_section(with_tip("Quality Filter", "One filter: every rule can be switched off, and wells excluded by hand are always removed in addition."),
        input_switch(w$use_cq, with_tip(tags$b("Cq range"), "Cq values outside this range are not used. Values above 40 always count as not detected, also when this rule is switched off."), TRUE),
        when(w$use_cq, "true",
          tagAppendAttributes(sliderInput(w$max_ct, NULL, min = 0, max = 40, value = c(5, 35)), `aria-label` = "Cq range")
        ),
        input_switch(w$use_sd, with_tip(tags$b("Replicate variability (SD)"), "Highest SD of the technical replicates. Above it, the replicate furthest from the mean is removed; the last two are kept and marked in the Replicate Overview."), TRUE),
        when(w$use_sd, "true",
          tagAppendAttributes(sliderInput(w$rep_dev, NULL, min = 0, max = 2, value = 0.3, step = 0.01), `aria-label` = "Highest replicate SD")
        ),
        qrat_select(w$min_reps,
                    with_tip("Minimum valid replicates", "A sample/gene with fewer valid wells gets no value: if two of three replicates show no amplification, the gene is at the detection limit and the remaining well overestimates its expression. Never more than the wells measured, so designs with one well per sample are not affected. Choose 1 to keep single values."),
                    choices = c("1 (keep single values)" = "1", "2" = "2", "3" = "3"), selected = "2"),
        tags$label(with_tip("Wells excluded by hand", "Choose the wells in a list, or click them in the Plate View of the Raw Data tab."), style = "font-weight:500; font-size: 0.9rem;"),
        actionButton(w$open_filter, "Select Wells", icon = icon("list"), class = "btn-primary btn-sm w-100"),
        div(class = "mt-2", uiOutput(w$filter_status))
      )
    ),

    # --- Inter-Plate Calibration (multiple plates only) ---
    if (w$multi) on_tab("Inter-Plate Calibration",
      sidebar_section("Calibration Calculation",
        input_switch("Id027", "Use Inter-Plate Calibration"),
        qrat_select("IPC", with_tip("Select IPC Sample", "The inter-plate calibrator: the sample that is present on all plates."), choices = c("Select..." = ""))
      ),
      sidebar_section("Calibration Check",
        qrat_multiselect("SamplePickerIPCcomparison", with_tip("Samples to Plot", "Shows the Cq values of these samples on every plate, before and after calibration."))
      )
    ),

    # --- Reference Finder ---
    on_tab("Reference Finder",
      sidebar_section(w$finder_title,
        qrat_multiselect(w$candidates, "Select Candidate Genes", placeholder = "Select 3 or more genes..."),
        hr(),
        qrat_select(w$method, "Algorithm", choices = c("geNorm", "NormFinder", "BestKeeper")),
        actionButton(w$run_val, "Run Validation", class = "btn-primary w-100", icon = icon("play")),
        hr(),
        tooltip(actionButton(w$apply_ref, "Apply Top Genes as Refs", class = "btn-outline-success btn-sm w-100"),
                w$finder_help, placement = "right")
      )
    ),

    # --- Relative dCq and ddCq: normalisation and grouping ---
    on_tab(c("Relative dCq", "Relative ddCq"),
      sidebar_section("Normalization & Grouping",
        qrat_multiselect(w$refs, "Reference Gene(s)"),
        actionButton(w$open_eff, "Primer Efficiencies", icon = icon("percent"), class = "btn-outline-primary btn-sm w-100"),
        uiOutput(w$eff_status),
        hr(),
        input_switch(w$group, with_tip("Group Biological Replicates", "Define groups and assign samples. Each sample then counts as one biological replicate (mean of its technical replicates)."), FALSE),
        when(w$group, "true",
          actionButton(w$open_group, "Configure Groups", class = "btn-primary btn-sm w-100")
        ),
        # calibrator of ddCq: below the grouping, because with grouped samples the groups are its choices
        on_tab("Relative ddCq",
          hr(),
          qrat_select(w$ddcq$mock, with_tip("Calibrator (Control)", "The baseline sample for ddCq: its fold change is 1."), choices = character(0))
        )
      )
    ),

    # --- Statistics ---
    on_tab("Statistics",
      sidebar_section("Parameters",
        qrat_select(w$test,
                    with_tip("Test", "All tests use the dCq values of the replicates. limma: moderated t-test that shares the variance estimate across the target genes (default, as in the qRAT publication). Welch t-test: classical test per gene, no assumption of equal variances. Wilcoxon: rank test without the assumption of normally distributed values; with 3 replicates per sample its smallest possible p-value is 0.1."),
                    choices = c("limma (moderated t-test)" = "limma", "Welch t-test" = "welch", "Wilcoxon rank-sum test" = "wilcoxon")),
        input_switch(w$matched,
                      with_tip("Matched samples (paired test)", "For designs in which the biological replicates of the samples compared belong together, e.g. the same patient, culture or litter before and after treatment. Needs grouped samples (Group Biological Replicates, sidebar of the tab Relative dCq). Replicate 1 of one group is paired with replicate 1 of the other, in the alphabetical order of the original sample names; the pairs are listed above the results."),
                      FALSE),
        qrat_select(w$adjust, with_tip("P-Value Adjustment", "Correction for testing several target genes. It runs over the target genes of one comparison: every comparison is adjusted on its own, and with a single target gene the adjusted p-value equals the raw one."), choices = c("Benjamini-Hochberg (FDR)" = "BH", "Holm" = "Holm", "Bonferroni" = "Bonferroni")),
        br(),
        radioButtons(w$comp_type, "Comparison Type", choices = c("Single Comparison", "Multiple paired Comparisons")),
        hr(),
        when(w$comp_type, "'Single Comparison'",
          qrat_select(w$comps, with_tip("Comparison Reference", "All other samples are compared against this control."), choices = character(0))
        ),
        when(w$comp_type, "'Multiple paired Comparisons'",
          tags$label("Paired Comparisons", style = "font-weight:bold;"),
          layout_column_wrap(
            width = 1/2,
            actionButton(w$add, "Add", class = "btn-primary btn-sm w-100"),
            actionButton(w$rm, "Remove", class = "btn-outline-danger btn-sm w-100")
          ),
          uiOutput(w$boxes)
        )
      )
    ),

    # --- plot settings of the two result tabs ---
    on_tab("Relative dCq",
      plot_settings_sidebar(w$dcq$sfx, w$dcq$exp, w$dcq$download, c("RQ", "dCq", "-dCq"), c("png", "svg", "pdf"))
    ),
    on_tab("Relative ddCq",
      plot_settings_sidebar(
        w$ddcq$sfx, w$ddcq$exp, w$ddcq$download, c("Fold Change", "ddCq" = "ddCt"), c("png", "svg", "pdf"), scale_default = "log2"
      )
    ),

    # --- report and settings (result tabs): last, after everything has been set ---
    on_tab(c("Relative dCq", "Relative ddCq", "Statistics"),
      sidebar_section("Report & Settings",
        tooltip(downloadButton(w$report, "Download Report (HTML)", class = "btn-primary btn-sm w-100"),
                "Parameters, tables and both result plots of this analysis in one file.", placement = "right"),
        tooltip(downloadButton(w$bundle, "Download Everything (.zip)", class = "btn-outline-primary btn-sm w-100 mt-2"),
                "Report, settings, all tables (csv), both plots (pdf, png) and the values behind them.", placement = "right"),
        tags$details(
          tags$summary(class = "small text-muted", "Save or load the settings"),
          div(class = "mt-2",
              tooltip(downloadButton(w$save_settings, "Save Settings", class = "btn-outline-primary btn-sm w-100 mb-3"),
                      "All choices of this workflow incl. manual exclusions, groups and efficiencies.", placement = "right"),
              fileInput(w$load_settings, "Load Settings (.json)", accept = ".json", width = "100%"),
              help_text("Load the data first, then the settings file."))
        )
      )
    )
  )
}

# One of the three steps on the home page
home_step <- function(number, title, text) {
  div(class = "col-md-4",
      div(class = "d-flex gap-3",
          span(class = "home-step-number", number),
          div(tags$b(title), tags$br(), span(class = "text-muted small", text))))
}

####
# User Interface
####
ui <- page_navbar(
  title = "qRAT",
  id = "tabs",
  lang = "en",   # language of the page: screen readers choose the pronunciation, browsers the translation offer
  navbar_options = navbar_options(
    collapsible = TRUE),
  theme = bs_theme(
    bootswatch = "flatly",
    version = 5,
    primary = primary_col, 
    success = success_col,
    warning = warning_col,
    info = info_col,
    # Inter is served from www/fonts/inter (see header); no download from Google at startup
    base_font = font_collection("Inter", "system-ui", "-apple-system", "Segoe UI", "Roboto", "Helvetica Neue", "Arial", "sans-serif"),
    "navbar-bg" = primary_col,
    # Flatly uses its green for links and pagination; qRAT uses the blue accent throughout
    "link-color" = accent_blue,
    "pagination-bg" = primary_col,
    "pagination-hover-bg" = accent_blue,
    "pagination-active-bg" = accent_blue,
    "pagination-disabled-bg" = "#a9bccb",
    "body-bg" = page_bg_col
  ),
  
  header = tagList(
    # self-hosted Inter font (SIL Open Font License, see www/fonts/inter/OFL.txt)
    tags$link(rel = "stylesheet", href = "www/fonts/inter/font.css"),
    # spinners on outputs that are being recalculated and a thin bar at the top while the server is busy
    useBusyIndicators(spinners = TRUE, pulse = TRUE),
    
    
    
    
    tags$style(HTML(paste0("
      /* General Layout */
      body { background-color: ", page_bg_col, "; }
      .help-block { color: ", accent_blue, " !important; font-size: 0.75rem; margin-top: 4px; margin-bottom: 15px; line-height: 1.2; display: block; }
      
      /* Card Design & Interactive Feedback */
      .card { 
        margin-bottom: 24px; 
        border-radius: 12px; 
        box-shadow: 0 4px 12px rgba(0,0,0,0.06); 
        border: 1px solid #dee2e6; 
        background-color: ", card_bg_col, " !important;
        transition: box-shadow 0.2s ease;
      }

      /* auto height only outside full-screen mode (full screen needs the card to fill the viewport) */
      .card:not([data-full-screen='true']) { height: auto !important; }

      /* no translate on hover: it would shift plots under the cursor and break full-screen positioning */
      .card:hover {
        box-shadow: 0 6px 18px rgba(0,0,0,0.1);
      }
      
      .card-header { 
        font-weight: 600; 
        background-color: ", card_header_bg, " !important;
        border-bottom: 1px solid #dcdfe3 !important;
        padding: 0.85rem 1.25rem;
        color: #2c3e50;
        display: flex;
        align-items: center;
        gap: 10px;
      }
      
      .card-body {
        padding: 1.25rem;
      }
      .card:not([data-full-screen='true']) .card-body {
        height: auto !important;
        overflow: visible !important;
      }

      /* top navbar: Flatly colours the active/hovered link green, hard to read on the blue bar */
      .navbar .nav-link.active, .navbar .nav-link:hover, .navbar .nav-link:focus { color: #ffffff !important; }
      .navbar .nav-link.active { box-shadow: inset 0 -3px 0 #ffffff; }

      /* ggiraph SVGs keep their aspect ratio: the container follows the SVG height; in full screen limit it to the viewport */
      .girafe.html-widget { height: auto !important; }
      .result-plot .girafe svg { max-height: max(380px, calc(100vh - 300px)) !important; }
      .bslib-card[data-full-screen='true'] .girafe svg { max-height: calc(100vh - 160px) !important; }
      /* a result plot is shown up to twice its figure size (qrat_girafe()); in full screen it takes the room */
      .bslib-card[data-full-screen='true'] .girafe.html-widget { max-width: none !important; }

      /* main tab bar (Raw Data, Filtering, ...) */
      .nav-pills { margin-bottom: 1rem; row-gap: 0.25rem; }

      /* accordion in the sidebar: compact headers */
      .sidebar .accordion-button { font-weight: 600; font-size: 0.9rem; padding: 0.6rem 0.9rem; }
      
      /* spacing below the interactive plots */
      .girafe.html-widget {
        margin-bottom: 10px;
      }

      /* Sidebar Elements */
      .sidebar hr { margin: 15px 0; opacity: 0.1; }
      
      /* Button Styling */
      .btn-primary { 
        background-color: ", primary_col, "; 
        border-color: ", primary_col, "; 
        border-radius: 8px;
        font-weight: 500;
      }
      
      /* Navigation Tabs & Pills */
      .nav-pills .nav-link {
        border-radius: 8px;
        color: ", primary_col, ";
        font-weight: 500;
        margin-right: 5px;
      }
      
      .nav-pills .nav-link.active {
        background-color: ", accent_blue, " !important;
        color: white !important;
        box-shadow: 0 2px 6px rgba(50, 93, 136, 0.3);
      }
      

      /* Table header: Bootstrap 5.3 paints every cell itself (--bs-table-bg), so the colours are set per cell */
      table.dataTable > thead > tr:first-child > th {
        --bs-table-bg: ", accent_blue, ";
        --bs-table-color: #ffffff;
        background-color: ", accent_blue, ";
        color: #ffffff;
      }
      /* column filter row: fields keep a readable width, the table scrolls sideways if it gets too wide;
         number columns open a slider and show only a short range, so they need less room than text columns */
      table.dataTable > thead > tr:nth-child(2) > td { min-width: 4.5rem; padding-left: 0.25rem; padding-right: 0.25rem; }
      table.dataTable > thead > tr:nth-child(2) > td[data-type='number'],
      table.dataTable > thead > tr:nth-child(2) > td[data-type='integer'] { min-width: 3.5rem; }
      .dataTables_wrapper { overflow-x: auto; }

      /* switches listed below each other (plot options): close together, a little room after the last one */
      .switch-list { margin-bottom: 0.75rem; }
      .switch-list .shiny-input-container { margin-bottom: 0.3rem; }

      /* notices (notify() in server_components.R): dark text on white, the kind shown by icon and left edge.
         The filled toast colours of the theme carry white text on orange or green, which is hard to read. */
      .qrat-toast { --bs-toast-bg: var(--bs-body-bg); border-left: 0.3rem solid var(--qrat-toast-colour); }
      .qrat-toast .toast-body-icon { color: var(--qrat-toast-colour); font-size: 1.1rem; }
      .qrat-toast-message { --qrat-toast-colour: var(--bs-success); }
      .qrat-toast-warning { --qrat-toast-colour: #c85a1e; }   /* the orange of the theme, darkened for contrast */
      .qrat-toast-error { --qrat-toast-colour: var(--bs-danger); }

      /* native single-choice dropdowns: same compact look as the other sidebar inputs */
      select.shiny-input-select { font-size: 0.875rem; }

      /* --- small screens (laptops with 125-150 % display scaling) --- */
      /* sidebar: a quarter of the window, between 260 and 350 px - set as `width` of sidebar() (workflow_sidebar),
         not here: bslib writes the width inline when the user drags the edge of the sidebar */
      /* main tab bar: Flatly pads the pills with 2rem; compact pills fit on one line on a desktop and on
         two lines on a scaled laptop (no hidden tabs, no three rows) */
      .nav-pills .nav-link { padding: 0.5rem 0.9rem; white-space: nowrap; }
      /* segmented buttons (data separator) fit into the narrow sidebar */
      .sidebar .btn-group-container-sw .btn { padding-left: 0.45rem; padding-right: 0.45rem; font-size: 0.8rem; }
      @media (max-width: 1199.98px) {
        .nav-pills .nav-link { padding: 0.4rem 0.7rem; font-size: 0.9rem; }
        .card-body { padding: 0.9rem; }
      }
      /* the seven steps of the multi plate workflow: set a little tighter up to a window of 1520 px,
         so that they fit on one line from 1366 px on */
      @media (max-width: 1519.98px) {
        #tabsMulti .nav-link { padding: 0.4rem 0.6rem; font-size: 0.9rem; margin-right: 4px; }
      }
      /* top navbar: bslib switches to the hamburger menu below 992 px; qRAT has four short links, so the bar
         stays expanded down to 576 px (e.g. 1366 px laptops at 150 % scaling = 911 px) */
      @media (min-width: 576px) {
        .navbar > .container-fluid { flex-wrap: nowrap; }
        .navbar .navbar-toggle, .navbar .navbar-toggler { display: none; }
        .navbar .navbar-header { width: auto; flex: 0 0 auto; }   /* no gap between the name and the links */
        .navbar .navbar-collapse { display: flex !important; flex-basis: auto; flex-grow: 1; justify-content: flex-start; }
        .navbar .navbar-nav { flex-direction: row; flex-wrap: nowrap; }
        .navbar .navbar-nav .nav-link { padding-left: 0.6rem; padding-right: 0.6rem; white-space: nowrap; }
      }
      /* key figures above the raw data */
      .summary-tile { display: flex; align-items: baseline; gap: 0.5rem; padding: 0.35rem 0.9rem;
                      background: #ffffff; border: 1px solid #dee2e6; border-radius: 10px; }
      .summary-value { font-size: 1.3rem; font-weight: 700; color: ", accent_blue, "; }
      .summary-label { font-size: 0.85rem; color: #6c757d; }
      .summary-tile-warn { border-color: ", warning_col, "; }
      .summary-tile-warn .summary-value { color: ", warning_col, "; }
      /* number of rows behind a tab (Wells Not Used) */
      /* card with a title and tabs: a line sets the title apart from the tabs */
      .card-header.bslib-navs-card-title > span:first-child { padding-right: 1rem; margin-right: 0.4rem; border-right: 1px solid #c5cbd1; white-space: nowrap; }
      .tab-count { margin-left: 0.35rem; padding: 0.05rem 0.45rem; border-radius: 10px; background: #ffffff; border: 1px solid #ced4da;
                   color: #495057; font-size: 0.75rem; font-weight: 600; }
      .home-step-number { flex: 0 0 2.2rem; height: 2.2rem; border-radius: 50%; background: ", accent_blue, "; color: #ffffff;
                          font-weight: 700; display: flex; align-items: center; justify-content: center; }
      details > summary { cursor: pointer; }
      .jumbotron-card { 
        background-color: #f8f9fa; 
        border-radius: 30px; 
        padding: 50px 40px; 
        border: 1px solid #e9ecef;
        margin-top: 20px; 
      }
    "))),
  
  
  # CSS for the sidebar
  tags$head(
    tags$style(HTML("
      .sidebar-section {
        background-color: #fcfcfc;
        border: 1px solid #e2e8f0;
        border-radius: 10px;
        padding: 16px;
        margin-bottom: 20px;
        box-shadow: 0 2px 4px rgba(0,0,0,0.02);
      }
      .sidebar-section h6 {
        margin-top: 0;
        margin-bottom: 12px;
        font-size: 0.85rem;
        font-weight: 700;
        text-transform: uppercase;
        color: #475569;
        border-bottom: 1.5px solid #f1f5f9;
        padding-bottom: 8px;
      }
    "))
    )
  ),
  

  # --- HOME PAGE ---
  nav_panel(
    title = "Home",
    icon = icon("house"),
    div(class = "container py-5",
        # Jumbotron / Hero Section
        div(class = "jumbotron-card text-center mb-5",
            h1("qRAT", class = "display-3 fw-bold mb-3", style = paste0("color: ", accent_blue, ";")),
            p(class = "lead text-secondary mb-4", "qPCR Relative Expression Analysis Tool"),
            hr(class = "my-4", style = paste0("max-width: 100px; margin: auto; border-top: 4px solid ", primary_col, "; opacity: 1;")),
            p(class = "mx-auto mb-5", style = "max-width: 650px; font-size: 1.15rem; color: #666; line-height: 1.6;",
              "Analyze your qPCR data with precision and ease. qRAT provides an intuitive interface for both single and multi-plate workflows."
            ),
            div(class = "row justify-content-center g-3 mb-5 text-start", style = "max-width: 900px; margin: auto;",
                home_step(1, "Upload", "The export of your qPCR instrument or your own table (.csv, .txt, .xlsx, RDML) - or paste it from Excel."),
                home_step(2, "Check", "Plate view, replicate filter and reference gene stability show whether the data can be trusted."),
                home_step(3, "Analyse", "dCq, ddCq and statistics with publication-ready plots, tables and a report of all settings.")
            ),
            div(class = "d-flex flex-wrap justify-content-center gap-3",
                actionButton("link_to_tab_single", "Single Plate Workflow", class = "btn btn-primary btn-lg px-5"),
                actionButton("link_to_tab_multi", "Multi Plate Workflow", class = "btn btn-outline-primary btn-lg px-5")
            ),
            p(class = "text-muted mt-3 mb-0", "One plate, or several plates of the same experiment. New here? ",
              # no space between the link and the full stop
              local({ link <- actionLink("try_example", "Try qRAT with example data"); link$.noWS <- c("inside", "after"); link }), ".")
        ),
        
        # Citation Section
        div(class = "row justify-content-center",
            div(class = "col-lg-10",
                div(class = "card border-0 shadow-sm", style = "background-color: #fcfcfc; border-radius: 15px;",
                    div(class = "card-body p-4",
                        div(class = "d-flex align-items-center mb-3",
                            icon("quote-left", class = "me-3", style = paste0("color: ", primary_col, "; font-size: 1.5rem;")),
                            h4("How to Cite", class = "mb-0", style = "font-weight: 700; color: #34495e;")
                        ),
                        p("If you use qRAT in published research, please support the developers by citing the following publications:", 
                          class = "text-muted mb-4"),
                        
                        div(class = "row g-4",
                            # Main Citation
                            div(class = "col-md-4",
                                div(style = "border-left: 3px solid #325d88; padding-left: 15px;",
                                    strong("for qRAT", style = "display: block; margin-bottom: 5px;"),
                                    tags$a(href = "https://doi.org/10.1186/s12859-022-04823-7", 
                                           "doi.org/10.1186/s12859-022-04823-7", 
                                           target = "_blank",
                                           style = "text-decoration: none; color: #325d88; font-size: 0.9rem;")
                                )
                            ),
                            # ddCt Citation
                            div(class = "col-md-4",
                                div(style = "border-left: 3px solid #5a7d9a; padding-left: 15px;",
                                    strong("for ddCq", style = "display: block; margin-bottom: 5px;"),
                                    tags$a(href = "https://doi.org/doi:10.18129/B9.bioc.ddCt", 
                                           "Bioconductor: ddCt", 
                                           target = "_blank",
                                           style = "text-decoration: none; color: #5a7d9a; font-size: 0.9rem;")
                                )
                            ),
                            # Limma Citation
                            div(class = "col-md-4",
                                div(style = "border-left: 3px solid #5a7d9a; padding-left: 15px;",
                                    strong("for statistics", style = "display: block; margin-bottom: 5px;"),
                                    tags$a(href = "https://doi.org/doi:10.18129/B9.bioc.limma", 
                                           "Bioconductor: limma", 
                                           target = "_blank",
                                           style = "text-decoration: none; color: #5a7d9a; font-size: 0.9rem;")
                                )
                            )
                        )
                    )
                )
            )
        )
        )
    ),
  
  
  # --- SINGLE PLATE ANALYSIS ---
  nav_panel(
    title = "Single Plate Analysis",
    icon = icon("stop"),
    layout_sidebar(
      fillable = FALSE, border = FALSE, border_radius = FALSE,
      sidebar = workflow_sidebar(workflow_ids$single),
      
      
        # main area of the single plate analysis with its tabs
        upload_hint("fileUploadedSingle", "Upload a Cq file"),
        navset_pill(
          id = "tabsSingle",
          # as in the multiple plate analysis the cards of the first two steps appear with the data: before the upload
          # there is the hint above, not a row of empty cards
          nav_panel(step_title(workflow_steps$single, "Raw Data"), value = "Raw Data",
                    conditionalPanel(
                      condition = "output.fileUploadedSingle",
                      uiOutput("summarySingle"),
                      card_pair(
                        card(full_screen = TRUE, card_header(tagList(icon("table"), "Imported Data Overview")), card_body(DTOutput("dataSinglePlate", fill = FALSE))),
                        navset_card_underline(
                          full_screen = TRUE,
                          nav_panel("Plate View", icon = icon("eye"), qrat_plot_output("plotCtCard", height = "500px"), plate_selection_bar("apply_plate_selection")),
                          nav_panel("Global Distribution", icon = icon("chart-area"), qrat_plot_output("plotCtDistrib", height = "500px"))
                        )
                      )
                    )
          ),
          nav_panel(step_title(workflow_steps$single, "Filtering & Quality"), value = "Filtering & Quality",
                    conditionalPanel(
                      condition = "output.fileUploadedSingle",
                      uiOutput("filterSummarySingle"),
                      quality_card(list(overview_plot = "SinglePlateOverviewPlot", overview_table = "SinglePlateOverviewTable",
                                        unused_table = "dataSinglePlateBadRep", unused_count = "unusedCountSingle",
                                        filter_plot = "SinglePlateFilterPlot", boxplot = "SinglePlateBoxplot", miqe = "SinglePlateMIQEcheck"))
                    )
          ),
          nav_panel(step_title(workflow_steps$single, "Reference Finder"), value = "Reference Finder",
                    finder_cards(list(table = "ref_ranking_table", plot = "ref_stability_plot", hint_table = "ref_hint_table",
                                      hint_plot = "ref_hint_plot", description = "algo_description"))
          ),

          nav_panel(step_title(workflow_steps$single, "Relative dCq"), value = "Relative dCq",
                    uiOutput("filterNote_dCq"),
                    result_card(tagList(icon("chart-bar"), "Gene Expression (dCq)"), "dcqPlot", "ddctAbsolute",
                                overview = list(heatmap = "expressionHeatmap", pca = "expressionPCA", note = "expressionPCANote"))
          ),
          nav_panel(step_title(workflow_steps$single, "Relative ddCq"), value = "Relative ddCq",
                    uiOutput("filterNote_ddCq"),
                    result_card(tagList(icon("chart-line"), "Relative Expression (Fold Change)"), "ddctRelGraph2", "ddctRelative")
          ),


          nav_panel(step_title(workflow_steps$single, "Statistics"), value = "Statistics",
                    card(full_screen = TRUE, card_header(tagList(icon("calculator"), "Statistics Results")), card_body(uiOutput("statsBasis"), DTOutput("resultLimma", fill = FALSE))),
                    global_test_card("globalNote", "resultGlobal")
          )
        ),
        uiOutput("tabsSingle_steps")

        )# end layout_sidebar
      ), # end Single Plate Analysis nav_panel
  
  
  # --- MULTIPLE PLATE ANALYSIS ---
  nav_panel(
    title = "Multiple Plate Analysis",
    icon = icon("table-cells-large"),
    layout_sidebar(
      fillable = FALSE, border = FALSE, border_radius = FALSE,
      sidebar = workflow_sidebar(workflow_ids$multi),
      
      # main area of the multiple plate analysis with its tabs
      upload_hint("fileUploadedMulti", "Upload the Cq files of all plates"),
      navset_pill(
        id = "tabsMulti",

        # --- TAB 1: RAW DATA ---
        nav_panel(
          title = step_title(workflow_steps$multi, "Raw Data"), value = "Raw Data",
          conditionalPanel(
            condition = "output.fileUploadedMulti",
            uiOutput("summaryMulti"),
            card_pair(
              card(
                full_screen = TRUE,
                card_header(tagList(icon("table"), "Imported Multi-Plate Data")),
                card_body(DTOutput("multiplePlatesData", fill = FALSE))
              ),
              navset_card_underline(
                full_screen = TRUE,
                nav_panel(
                  title = "Plate View",
                  icon = icon("eye"),
                  # which plate the plate view shows: toolbar with a label tied to the select (for = its id);
                  # toolbar_input_select() of bslib 0.12.0 gives its wrapper and its <select> the same id
                  toolbar(
                    align = "right", gap = "0.5rem",
                    tags$label("Plate", `for` = "PlateSelect", class = "fw-semibold mb-0"),
                    qrat_select("PlateSelect", label = NULL, choices = character(0), width = "110px")
                  ),
                  qrat_plot_output("MultiplotCtCard", height = "500px"),
                  plate_selection_bar("apply_plate_selection_MP", "Selection applies to the plate shown; exclusions on other plates are kept.")
                ),
                nav_panel(
                  title = "Global Distribution",
                  icon = icon("chart-area"),
                  qrat_plot_output("MultiplotCtDistrib", height = "500px")
                )
              )
            )
          )
        ),

        # --- TAB 2: FILTERING & QUALITY ---
        nav_panel(
          title = step_title(workflow_steps$multi, "Filtering & Quality"), value = "Filtering & Quality",
          conditionalPanel(
            condition = "output.fileUploadedMulti",
            uiOutput("filterSummaryMulti"),
            quality_card(list(overview_plot = "MultiplePlatesOverviewPlot", overview_table = "MultiplePlatesOverviewTable",
                              unused_table = "dataMultiplePlatesBadRep", unused_count = "unusedCountMulti",
                              filter_plot = "MultiplePlatesFilterPlot", boxplot = "MultiplePlatesBoxplot", miqe = "MultiplePlateMIQEcheck"),
                         all_plates = TRUE)
          )
        ),

        # --- TAB 3: INTER-PLATE CALIBRATION ---
        nav_panel(
          title = step_title(workflow_steps$multi, "Inter-Plate Calibration"), value = "Inter-Plate Calibration",
          conditionalPanel(
            condition = "output.fileUploadedMulti",

            # 2:1 - analysis on the left, method on the right; below each other in windows under 1200 px
            layout_columns(
              col_widths = breakpoints(md = 12, xl = c(8, 4)),
              navset_card_underline(
                full_screen = TRUE,
                # Tab 1: the raw IPC values
                nav_panel(
                  title = "Inter-Plate Calibrators",
                  DTOutput("extractedIPCsTable", fill = FALSE)
                ),
                # Tab 2: the visual check
                nav_panel(
                  title = "Calibration Check Plot",
                  qrat_plot_output("plotIPCcomparison", height = "550px")
                ),
                # Tab 3: the calculated factors
                nav_panel(
                  title = "Calibration Factors",
                  DTOutput("tableCalibrationFactors", fill = FALSE)
                )
              ),
              card(
                card_header(tagList(icon("info-circle"), "Methodology")),
                card_body(
                  uiOutput("ipc_info_text")
                )
              )
            ),

            # LOWER PART: the resulting data
            card(
              full_screen = TRUE,
              card_header(tagList(icon("table"), "Full Calibrated Data Table")),
              card_body(
                DTOutput("interPlateCalibration", fill = FALSE)
              )
            )
          )
        ),


        # --- REFERENCE FINDER MAIN MULTI ---
        nav_panel(step_title(workflow_steps$multi, "Reference Finder"), value = "Reference Finder",
                  finder_cards(list(table = "ref_ranking_table_multi", plot = "ref_stability_plot_multi",
                                    hint_table = "ref_hint_table_multi", hint_plot = "ref_hint_plot_multi",
                                    description = "algo_description_multi"))
        ),


        # --- TAB 5: RELATIVE dCq ---
        nav_panel(
          title = step_title(workflow_steps$multi, "Relative dCq"), value = "Relative dCq",
            uiOutput("filterNote_dCqMulti"),
            result_card(tagList(icon("chart-bar"), "Gene Expression (dCq)"), "ddctMultiAbsGraph", "ddctAbsoluteMulti",
                        overview = list(heatmap = "expressionHeatmapMulti", pca = "expressionPCAMulti", note = "expressionPCANoteMulti"))
        ),

        # --- TAB 6: RELATIVE ddCq ---
        nav_panel(
          title = step_title(workflow_steps$multi, "Relative ddCq"), value = "Relative ddCq",
            uiOutput("filterNote_ddCqMulti"),
            result_card(tagList(icon("chart-line"), "Relative Expression (Fold Change)"), "ddctRelGraphMulti", "ddctRelativeMulti")
        ),

        # --- TAB 7: STATISTICAL ANALYSIS ---
        nav_panel(
          title = step_title(workflow_steps$multi, "Statistics"), value = "Statistics",
          card(
            full_screen = TRUE,
            card_header(tagList(icon("calculator"), "Statistics Results")),
            card_body(
              uiOutput("statsBasisMulti"),
              DTOutput("resultLimmaMulti", fill = FALSE)
            )
          ),
          global_test_card("globalNoteMulti", "resultGlobalMulti")
        )
      ),
      uiOutput("tabsMulti_steps")
    )
  ),
    
    # --- GLOBAL HELP (In the Header) ---
    nav_panel(
      title = "Help & About", 
      icon = icon("circle-question"), 
      includeHTML("help.html")
    )
    ) # end page_navbar
