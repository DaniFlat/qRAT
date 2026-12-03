# Browser smoke test (shinytest2, headless Chrome or Edge): loads the real app at several window sizes and
# checks what the server tests cannot see (readable table headers, dropdowns with a value, outputs without error)

skip_if_not_installed("shinytest2")
# shinytest2 skips itself "on CRAN", i.e. whenever NOT_CRAN is unset (plain Rscript, test_dir()).
# qRAT is not a CRAN package, so the browser tests always run where a browser is available.
Sys.setenv(NOT_CRAN = "true")

# chromote only looks for Google Chrome; on Windows fall back to Microsoft Edge
browser_available <- function() {
  if (nzchar(Sys.getenv("CHROMOTE_CHROME"))) return(TRUE)
  if (!is.null(tryCatch(suppressMessages(chromote::find_chrome()), error = function(e) NULL))) return(TRUE)
  edge <- c("C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe",
            "C:/Program Files/Microsoft/Edge/Application/msedge.exe")
  edge <- edge[file.exists(edge)]
  if (length(edge) == 0) return(FALSE)
  Sys.setenv(CHROMOTE_CHROME = edge[1])
  TRUE
}
skip_if_not(browser_available(), "no Chromium-based browser found")

# the app runs once in a background R process; every test opens its own browser session on it
# (started by shinytest2 itself, every warning would be an error, e.g. "package was built under R version x.y.z")
app_port <- httpuv::randomPort()
# the output of the app goes to a file, shown by start_app() when a browser session cannot be started;
# the environment variable QRAT_APP_LOG names a file to keep it
app_log <- Sys.getenv("QRAT_APP_LOG", tempfile("qRAT_app_", fileext = ".log"))
app_process <- callr::r_bg(
  function(dir, port) shiny::runApp(dir, port = port, launch.browser = FALSE, test.mode = TRUE),
  args = list(dir = normalizePath(test_path("..", "..")), port = app_port), supervise = TRUE,
  stdout = app_log, stderr = "2>&1"
)
withr::defer(app_process$kill(), teardown_env())
app_url <- paste0("http://127.0.0.1:", app_port)
for (i in 1:120) {   # wait up to 60 s until the app answers
  up <- tryCatch(length(suppressWarnings(readLines(app_url, n = 1, warn = FALSE))) > 0, error = function(e) FALSE)
  if (isTRUE(up) || !app_process$is_alive()) break
  Sys.sleep(0.5)
}
skip_if_not(app_process$is_alive(), "the app did not start")

start_app <- function(width, height) {
  tryCatch(
    shinytest2::AppDriver$new(app_url, width = width, height = height, load_timeout = 120000, timeout = 30000),
    error = function(e) {
      # say what the app is doing: process alive, and the last lines of its output
      output <- tryCatch(utils::tail(readLines(app_log, warn = FALSE), 20), error = function(e) "(no output file)")
      stop("The browser session could not be started: ", conditionMessage(e),
           "\nApp process alive: ", app_process$is_alive(),
           "\nLast output of the app:\n", paste(output, collapse = "\n"), call. = FALSE)
    }
  )
}

# ids of all outputs that currently show an error message
output_errors <- function(app) {
  unlist(app$get_js(
    "Array.from(document.querySelectorAll('.shiny-output-error')).filter(e => e.textContent.trim()).map(e => e.id + ': ' + e.textContent.trim())"
  ))
}

# text and background colour of the first header cell of a table
header_colours <- function(app, id) {
  app$get_js(sprintf(
    "(function () { var th = document.querySelector('#%s thead tr:first-child th'); if (!th) return null;
       var cs = getComputedStyle(th); return {color: cs.color, background: cs.backgroundColor}; })()", id))
}

# height in pixels at which a plot is drawn (0 if there is no plot); a plot can be in the page without an
# error and be invisible with a height of 0 (qrat_plot_output())
plot_height <- function(app, id) {
  app$get_js(sprintf(
    "(function () { var s = document.querySelector('#%s svg'); return s ? s.getBoundingClientRect().height : 0; })()", id))
}

# layout of the two cards of a step (card_pair()): number of columns, and whether the table in the first card
# fits without scrolling sideways. id: the table output in the first card.
card_layout <- function(app, id) {
  app$get_js(sprintf(
    "(function () { var t = document.getElementById('%s'); var g = t.closest('.bslib-grid'); var w = t.querySelector('.dataTables_wrapper');
       return {columns: getComputedStyle(g).gridTemplateColumns.split(' ').length, table_fits: w.scrollWidth <= w.clientWidth}; })()", id))
}

single_selects <- c("PlotData", "PlotType", "scale", "error_type", "colorpicker", "legendPosition",
                    "plot_format_dCq", "PlotDataDDCt", "colorpickerDDCt", "adjustMethod")

sizes <- list(desktop = c(1366, 768), scaled_laptop = c(911, 512), narrow = c(560, 800))

for (size in names(sizes)) {
  test_that(paste("single plate workflow in the browser:", size), {
    app <- start_app(sizes[[size]][1], sizes[[size]][2])
    on.exit(app$stop(), add = TRUE)

    # every single-choice dropdown has a value before any data is loaded
    values <- app$get_values(input = single_selects)$input
    expect_setequal(names(values), single_selects)
    expect_true(all(nzchar(unlist(values))))

    app$set_inputs(tabs = "Single Plate Analysis")   # tables on hidden tabs are not rendered
    app$upload_file(dtfile = testdata("single_plate.csv"))
    app$wait_for_idle()
    app$run_js("var b = document.querySelector('.modal [data-bs-dismiss=modal]'); if (b) b.click();")

    # header of the raw data table: white text on the blue header
    hc <- header_colours(app, "dataSinglePlate")
    expect_false(is.null(hc))
    expect_equal(hc$color, "rgb(255, 255, 255)")
    expect_false(hc$background %in% c("rgb(255, 255, 255)", "rgba(0, 0, 0, 0)"))

    # table and plate view side by side on a desktop; below each other where a card would be under 400 px
    # wide, and the table then has room for all its columns
    layout <- card_layout(app, "dataSinglePlate")
    expect_equal(layout$columns, if (size == "desktop") 2 else 1)
    # the five columns also fit the half card of a desktop (narrow filter fields for number columns)
    if (size != "narrow") expect_true(layout$table_fits)

    for (tab in c("Filtering & Quality", "Reference Finder", "Relative dCq", "Relative ddCq", "Statistics")) {
      app$set_inputs(tabsSingle = tab)
      app$wait_for_idle()
      expect_length(output_errors(app), 0)
    }

    after <- app$get_values(input = c(single_selects, "Mock", "Comps", "Refs"))$input
    expect_true(all(nzchar(unlist(after[single_selects]))))
    expect_equal(after$Mock, "C")
    expect_equal(after$Comps, "C")
    expect_equal(after$Refs, "ref G")
  })
}

test_that("multi plate workflow in the browser", {
  app <- start_app(1366, 768)
  on.exit(app$stop(), add = TRUE)

  app$set_inputs(tabs = "Multiple Plate Analysis")
  app$upload_file(plates = c(testdata("plate_1.csv"), testdata("plate_2.csv")))
  app$wait_for_idle()
  app$run_js("var b = document.querySelector('.modal [data-bs-dismiss=modal]'); if (b) b.click();")

  # plate select in the toolbar above the plate view: filled with the plates, and it switches the plate shown
  first_well <- "(function () { var r = document.querySelector('#MultiplotCtCard svg rect[data-id]'); return r ? r.getAttribute('data-id') : ''; })()"
  expect_equal(unlist(app$get_js("Array.from(document.querySelector('select#PlateSelect').options).map(function (o) { return o.value; })")), c("1", "2"))
  plate_1 <- app$get_js(first_well)
  app$set_inputs(PlateSelect = "2")
  app$wait_for_idle()
  expect_true(nzchar(app$get_js(first_well)))
  expect_false(identical(app$get_js(first_well), plate_1))
  app$set_inputs(PlateSelect = "1")
  app$wait_for_idle()

  for (tab in c("Filtering & Quality", "Inter-Plate Calibration", "Reference Finder", "Relative dCq",
                "Relative ddCq", "Statistics")) {
    app$set_inputs(tabsMulti = tab)
    app$wait_for_idle()
    # the calibration is off by default: its views say so instead of staying empty (a hint, not an error)
    hints <- grepl("Inter-plate calibration is switched off", output_errors(app), fixed = TRUE)
    if (tab == "Inter-Plate Calibration") expect_true(any(hints))
    expect_length(output_errors(app)[!hints], 0)
  }

  v <- app$get_values(input = c("PlateSelect", "MockM", "CompsM", "IPC", "RefsM", "colorpickerMulti"))$input
  expect_equal(v$PlateSelect, "1")
  expect_equal(v$IPC, "")                 # the inter-plate calibrator is chosen by the user ...
  expect_false(v$MockM == "IPC")          # ... and never suggested as the control
  expect_false(v$CompsM == "IPC")
  expect_equal(v$RefsM, "ref G")
  expect_equal(v$colorpickerMulti, "Okabe-Ito")
})

test_that("example data, plot options and reference finder methods in the browser", {
  app <- start_app(1366, 768)
  on.exit(app$stop(), add = TRUE)

  # for screen readers: language of the page, and a name for every info icon (the trigger of a tooltip)
  expect_equal(app$get_js("document.documentElement.lang"), "en")
  icons <- app$get_js(
    "(function () { var s = Array.from(document.querySelectorAll('bslib-tooltip svg.bi-info-circle'));
       return {n: s.length, named: s.filter(function (e) { return e.getAttribute('aria-label') === 'More information' && !e.hasAttribute('aria-hidden'); }).length}; })()")
  expect_gt(icons$n, 0)
  expect_equal(icons$named, icons$n)

  app$set_inputs(tabs = "Single Plate Analysis")
  app$wait_for_idle()
  # settings of an earlier analysis are loaded below the import, once there is data they can be applied to
  settings_field <- "document.getElementById('load_settings_start').closest('.shiny-input-container').offsetParent !== null"
  expect_false(app$get_js(settings_field))
  app$click("example_single")
  app$wait_for_idle()
  expect_true(app$get_js(settings_field))
  # the notice about the import (a bslib toast, notify()) is on screen for 8 s
  expect_match(app$get_js("(function () { var t = document.querySelector('#import_note.toast'); return t ? t.textContent : ''; })()"),
               "64 wells")
  app$run_js("var b = document.querySelector('.modal [data-bs-dismiss=modal]'); if (b) b.click();")
  expect_gt(app$get_js("document.querySelectorAll('#dataSinglePlate tbody tr').length"), 0)
  expect_match(app$get_js("document.getElementById('summarySingle').textContent"), "Samples")
  # the raw data say nothing about the filter yet; its result stands next to its settings
  expect_no_match(app$get_js("document.getElementById('summarySingle').textContent"), "removed")
  expect_gt(plot_height(app, "plotCtCard"), 150)        # the plate view is drawn at a visible size

  app$set_inputs(tabsSingle = "Filtering & Quality")
  app$wait_for_idle()
  expect_match(app$get_js("document.getElementById('filterSummarySingle').textContent"), "8[[:space:]]*Wells removed by the filter")
  # one card with one view at a time: the overview plot over the full width, no table until it is asked for
  quality <- function() app$get_js(
    "(function () { var vis = function (e) { return e.offsetParent !== null; };
       var main = document.querySelector('.tab-pane.active .bslib-sidebar-layout > .main');
       var plot = document.querySelector('#SinglePlateOverviewPlot svg');
       return {cards: Array.from(main.querySelectorAll('.card')).filter(vis).length,
               tables: Array.from(main.querySelectorAll('table.dataTable')).filter(vis).length,
               plot_width: plot && vis(plot) ? plot.getBoundingClientRect().width : 0,
               tab_rows: new Set(Array.from(main.querySelectorAll('.card-header .nav-link')).filter(vis).map(function (a) { return Math.round(a.getBoundingClientRect().top); })).size,
               count: document.getElementById('unusedCountSingle').textContent.trim()}; })()")
  q <- quality()
  expect_equal(q$cards, 1)
  expect_equal(q$tables, 0)
  expect_gt(q$plot_width, 600)
  expect_equal(q$tab_rows, 1)                             # the five views fit into one line of tabs
  expect_equal(q$count, "8")                              # rows of the list, shown in its tab
  # the values behind the overview are folded below the plot
  app$run_js("document.getElementById('SinglePlateOverviewTable').closest('.accordion-item').querySelector('.accordion-button').click();")
  app$wait_for_js("document.querySelectorAll('#SinglePlateOverviewTable tbody tr').length > 0", timeout = 15000)
  expect_equal(quality()$tables, 1)
  # the list of wells that are not used is a tab of the same card
  app$run_js("Array.from(document.querySelectorAll('a.nav-link[data-value=\"Wells Not Used\"]')).filter(function (a) { return a.offsetParent !== null; })[0].click();")
  app$wait_for_js("document.querySelectorAll('#dataSinglePlateBadRep tbody tr').length > 0", timeout = 15000)
  expect_equal(app$get_js("document.querySelectorAll('#dataSinglePlateBadRep tbody tr').length"), 8)
  expect_equal(quality()$plot_width, 0)
  expect_length(output_errors(app), 0)

  # quiet tables: what is on screen around a table (buttons, pager, line with the number of rows, filter row)
  table_chrome <- function(id) app$get_js(sprintf(
    "(function () { var w = document.querySelector('#%s .dataTables_wrapper'); var vis = function (e) { return e && e.offsetParent !== null; };
       return {buttons: Array.from(w.querySelectorAll('.dt-buttons .btn, .dt-buttons button')).filter(vis).map(function (b) { return b.textContent.trim(); }).join('|'),
               pager: vis(w.querySelector('.dataTables_paginate')), info: vis(w.querySelector('.dataTables_info')),
               filter_row: w.querySelectorAll('thead tr').length > 1, rows: w.querySelectorAll('tbody tr').length}; })()", id))
  small <- table_chrome("dataSinglePlateBadRep")           # 8 rows: nothing to page through, nothing to filter
  expect_equal(small$buttons, "Export")
  expect_false(small$pager)
  expect_false(small$info)
  expect_false(small$filter_row)
  # no explanation is printed in the sidebar of this step; they stand behind the info icons
  expect_equal(app$get_js("Array.from(document.querySelectorAll('.tab-pane.active .sidebar .help-block')).filter(function (e) { return e.offsetParent !== null && e.textContent.trim(); }).length"), 0)

  app$set_inputs(tabsSingle = "Relative dCq")
  app$wait_for_idle()
  app$set_inputs(ShowErrorBar = TRUE, asym_error = TRUE, show_points = TRUE, plotFont = "serif", colorpicker = "viridis")
  app$wait_for_idle()
  expect_length(output_errors(app), 0)
  expect_gt(app$get_js("document.querySelectorAll('#dcqPlot svg circle').length"), 0)   # replicate points
  # one result card: the plot first, the table and the sample overview (heatmap, PCA) are its other tabs
  result <- function() app$get_js(
    "(function () { var vis = function (e) { return e && e.offsetParent !== null; };
       var main = Array.from(document.querySelectorAll('.bslib-sidebar-layout')).filter(vis)[0].querySelector(':scope > .main');
       var cards = Array.from(main.querySelectorAll('.card')).filter(vis);
       var plot = Array.from(cards[0].querySelectorAll('.girafe svg')).filter(function (s) { return s.getBoundingClientRect().width > 0; })[0];
       return {cards: cards.length, tables: Array.from(main.querySelectorAll('table.dataTable')).filter(vis).length,
               tabs: Array.from(cards[0].querySelectorAll('.card-header .nav-link')).map(function (a) { return a.textContent.trim(); }).join('|'),
               tab_rows: new Set(Array.from(cards[0].querySelectorAll('.card-header .nav-link')).map(function (a) { return Math.round(a.getBoundingClientRect().top); })).size,
               plot_width: plot ? plot.getBoundingClientRect().width : 0}; })()")
  card_tab <- function(name) {
    app$run_js(sprintf("(function () { var vis = function (e) { return e.offsetParent !== null; };
       var lay = Array.from(document.querySelectorAll('.bslib-sidebar-layout')).filter(vis)[0];
       Array.from(lay.querySelectorAll('.main .card .card-header .nav-link')).filter(function (a) { return vis(a) && a.textContent.trim() === '%s'; })[0].click(); })()", name))
    app$wait_for_idle()
  }
  r <- result()
  expect_equal(r$cards, 1)
  expect_equal(r$tabs, "Plot|Table|Heatmap|PCA")
  expect_equal(r$tab_rows, 1)
  expect_equal(r$tables, 0)                               # no table until its tab is opened
  expect_gt(r$plot_width, 600)                            # the plot uses the full width
  expect_gt(plot_height(app, "dcqPlot"), 150)
  card_tab("Heatmap")
  app$wait_for_js("document.querySelector('#expressionHeatmap svg') !== null", timeout = 15000)
  expect_gt(plot_height(app, "expressionHeatmap"), 150)
  expect_equal(plot_height(app, "dcqPlot"), 0)            # one view at a time
  card_tab("PCA")
  app$wait_for_js("document.getElementById('expressionPCANote').textContent.trim().length > 0", timeout = 15000)
  expect_match(app$get_js("document.getElementById('expressionPCANote').textContent"), "A PCA needs")   # two samples
  expect_length(output_errors(app), 0)
  card_tab("Table")
  app$wait_for_js("document.querySelectorAll('#ddctAbsolute tbody tr').length > 0", timeout = 15000)
  expect_equal(result()$tables, 1)
  # a table with more rows than one page keeps the column filters and gets one switch for all rows
  large <- table_chrome("ddctAbsolute")
  expect_equal(large$buttons, "Export|Show all rows")
  expect_true(large$pager)
  expect_true(large$filter_row)
  expect_equal(large$rows, 10)
  # its ten columns fit the card without scrolling sideways
  table_fits <- function(id) app$get_js(sprintf(
    "(function () { var w = document.querySelector('#%s .dataTables_wrapper'); return w.scrollWidth <= w.clientWidth; })()", id))
  expect_true(table_fits("ddctAbsolute"))
  app$run_js("document.querySelector('#ddctAbsolute .show-all-rows').click();")
  all_rows <- table_chrome("ddctAbsolute")
  expect_equal(all_rows$rows, 14)
  expect_equal(all_rows$buttons, "Export|Show fewer rows")
  expect_false(all_rows$pager)
  card_tab("Plot")
  # the steps of the workflow fit on one line
  step_rows <- "(function () { var p = Array.from(document.querySelectorAll('#%s .nav-link')); return new Set(p.map(function (a) { return Math.round(a.getBoundingClientRect().top); })).size; })()"
  expect_equal(app$get_js(sprintf(step_rows, "tabsSingle")), 1)

  app$set_inputs(tabsSingle = "Relative ddCq")
  app$set_inputs(scaleDDCt = "log2", show_pointsDDCt = TRUE)
  app$wait_for_idle()
  expect_length(output_errors(app), 0)
  expect_gt(plot_height(app, "ddctRelGraph2"), 150)
  r <- result()
  expect_equal(r$cards, 1)
  expect_equal(r$tabs, "Plot|Table")                      # the sample overview is shown once, in dCq
  card_tab("Table")
  app$wait_for_js("document.querySelectorAll('#ddctRelative tbody tr').length > 0", timeout = 15000)
  expect_true(table_fits("ddctRelative"))
  expect_length(output_errors(app), 0)
  card_tab("Plot")
  # the sidebar in working order: calculation (with the calibrator), plot settings, the report last
  visible <- app$get_js(
    "(function () { var s = document.querySelector('.tab-pane.active .sidebar');
       return Array.from(s.querySelectorAll('.sidebar-section > h6, .accordion-button, #Mock'))
         .filter(function (e) { return e.offsetParent !== null; })
         .map(function (e) { return e.id === 'Mock' ? 'Calibrator' : e.textContent.trim(); }); })()")
  expect_equal(unlist(visible), c("Normalization & Grouping", "Calibrator", "Data Selection", "Data Visualization",
                                  "Plot Appearance", "Download Plot", "Report & Settings"))

  app$set_inputs(tabsSingle = "Reference Finder")
  app$wait_for_idle()
  # before the first run: one card that says what to do, the explanation of the algorithm folded below it
  r <- result()
  expect_equal(r$cards, 1)
  expect_equal(r$tabs, "Ranking Table|Stability Plot")
  expect_match(app$get_js("document.getElementById('ref_hint_table').textContent"), "No ranking yet")
  expect_false(app$get_js("document.getElementById('algo_description').offsetParent !== null"))
  expect_length(output_errors(app), 0)
  app$set_inputs(ref_method = "BestKeeper", ref_candidates = c("ref G", "GOI 1", "GOI 2"))
  app$click("run_val_btn")
  app$wait_for_idle()
  # a message of the algorithm is not a missing ranking: the hint goes, the message stays
  expect_equal(trimws(app$get_js("document.getElementById('ref_hint_table').textContent")), "")
  # the example plate has two samples; BestKeeper asks for three and says so instead of failing
  expect_match(paste(c(output_errors(app), app$get_js("document.getElementById('ref_ranking_table').textContent")), collapse = " "),
               "BestKeeper needs at least three samples")
  app$set_inputs(ref_method = "geNorm")
  app$click("run_val_btn")
  app$wait_for_idle()
  expect_equal(app$get_js("document.querySelectorAll('#ref_ranking_table tbody tr').length"), 3)
  expect_equal(trimws(app$get_js("document.getElementById('ref_hint_table').textContent")), "")
  card_tab("Stability Plot")
  app$wait_for_js("document.querySelector('#ref_stability_plot svg') !== null", timeout = 15000)
  height <- plot_height(app, "ref_stability_plot")
  expect_gt(height, 150)
  expect_lte(height, 510)                                 # not stretched with the width of the card
  app$run_js("document.getElementById('algo_description').closest('.accordion-item').querySelector('.accordion-button').click();")
  app$wait_for_js("document.getElementById('algo_description').textContent.indexOf('geNorm') >= 0", timeout = 15000)

  # multi plate example
  app$set_inputs(tabs = "Multiple Plate Analysis")
  app$click("example_multi")
  app$wait_for_idle()
  app$run_js("var b = document.querySelector('.modal [data-bs-dismiss=modal]'); if (b) b.click();")
  expect_match(app$get_js("document.getElementById('summaryMulti').textContent"), "Plates")
  expect_equal(app$get_js(sprintf(step_rows, "tabsMulti")), 1)     # seven steps, set a little tighter
  app$set_inputs(tabsMulti = "Relative ddCq")
  app$wait_for_idle()
  expect_length(output_errors(app), 0)
})
