#' @name qRAT - qPCR Relative Expression Analysis Tool
#' @title Server building blocks used by both workflows (single plate and multiple plates)
#' @author Daniel Flatschacher

# Each function sets up one piece of server logic for the input/output ids it is given;
# server.R calls it once with the ids of the single-plate tabs and once with those of the multi-plate tabs


## value of a reactive inside an observer: an error gives NULL (unhandled it would end the session),
## req() aborts are passed on
safely <- function(expr) {
  tryCatch(expr, error = function(e) if (inherits(e, "shiny.silent.error")) stop(e) else NULL)
}


## short notice in the lower right corner of the window (bslib toast)
##   type "message": confirms what the user did; disappears after 5 s
##   type "warning": the analysis goes on; disappears after 5 s unless duration says more
##   type "error":   something was not done or the data has a problem; stays until closed
##   text:     string or tags
##   duration: seconds until the notice disappears (NA: stays)
##   id:       replaces a notice with the same id that is on screen
notify <- function(text, type = c("message", "warning", "error"), duration = NULL, id = NULL,
                   session = getDefaultReactiveDomain()) {
  type <- match.arg(type)
  if (is.null(duration)) duration <- if (type == "error") NA else 5
  icon <- switch(type,
    message = bsicons::bs_icon("check-circle-fill", title = "Note"),
    warning = bsicons::bs_icon("exclamation-triangle-fill", title = "Warning"),
    error = bsicons::bs_icon("x-octagon-fill", title = "Error")
  )
  show_toast(
    toast(text, icon = icon, id = id, class = paste0("qrat-toast qrat-toast-", type),
          duration_s = duration, position = "bottom-right"),
    session = session
  )
}


## paired comparisons from the comparison boxes: list(c("A", "B"), c("C", "D")) -> "A:B,C:D" (spaces -> ".");
## only complete pairs count
build_paired_comparisons <- function(pairs) {
  pairs <- Filter(function(x) length(x) == 2, pairs)
  if (length(pairs) == 0) return(NULL)
  gsub(" ", ".", paste(vapply(pairs, paste, character(1), collapse = ":"), collapse = ","))
}


## "Multiple paired Comparisons" in the statistics sidebar: Add/Remove buttons and one two-sample picker per comparison
##   add_id, rm_id: ids of the Add and Remove buttons
##   prefix:        id prefix of the pickers (prefix1, prefix2, ...)
##   ui_id:         id of the uiOutput that holds the pickers
##   samples:       function returning the sample names to choose from
##   returns list(comparisons = reactive with the comparison string for calHTqPCR() (NULL without a complete pair),
##                pairs = function returning the samples chosen in every box (for the settings file and the report),
##                restore = function(pairs) that builds the boxes of a settings file,
##                clear = function() that forgets pairs that were restored but could not be shown)
comparison_controller <- function(input, output, session, add_id, rm_id, prefix, ui_id, samples) {
  n_boxes <- reactiveVal(0)
  # pairs of a loaded settings file, by box: a box shows its pair until the browser has reported that selection,
  # from then on the box belongs to the user again
  pending <- reactiveVal(list())
  box_id <- function(i) paste0(prefix, i)
  waiting <- function(i) if (i <= length(pending())) pending()[[i]]
  chosen <- function(i) {
    saved <- waiting(i)
    if (length(saved) > 0 && all(saved %in% unlist(samples()))) saved else input[[box_id(i)]]
  }

  observeEvent(input[[add_id]], n_boxes(n_boxes() + 1))
  observeEvent(input[[rm_id]], {
    if (n_boxes() == 0) return()
    n_boxes(n_boxes() - 1)
    pending(utils::head(pending(), n_boxes()))
  })
  observe({
    left <- pending()
    for (i in seq_along(left)) if (length(left[[i]]) > 0 && setequal(left[[i]], input[[box_id(i)]])) left[i] <- list(NULL)
    if (!identical(left, pending())) pending(left)
  })

  output[[ui_id]] <- renderUI({
    n <- n_boxes()
    choices <- samples()
    saved <- pending()
    if (n == 0) return(NULL)
    # isolate(): choosing samples in a box must not rebuild the boxes
    isolate(lapply(seq_len(n), function(i) {
      virtualSelectInput(
        inputId = box_id(i), label = paste0("Comparison ", i), choices = choices,
        selected = if (i <= length(saved) && length(saved[[i]]) > 0) saved[[i]] else input[[box_id(i)]],
        multiple = TRUE, maxValues = 2, disableAllOptionsSelectedText = TRUE, showValueAsTags = TRUE,
        dropboxWrapper = "body", zIndex = 2000, popupDropboxBreakpoint = "0px"
      )
    }))
  })

  pairs <- function() lapply(seq_len(n_boxes()), function(i) as.character(chosen(i)))
  list(
    comparisons = reactive(build_paired_comparisons(pairs())),
    pairs = pairs,
    restore = function(saved) {
      saved <- lapply(saved, function(p) as.character(unlist(p)))
      pending(saved)
      n_boxes(length(saved))
    },
    clear = function() pending(list())
  )
}

## paired comparisons as text for the report: list(c("A", "B"), c("C")) -> "A vs B" (complete pairs only)
describe_pairs <- function(pairs) {
  pairs <- Filter(function(x) length(x) == 2, pairs)
  if (length(pairs) == 0) "none" else paste(vapply(pairs, paste, character(1), collapse = " vs "), collapse = "; ")
}


## manual filtering: dialog with the raw data table in which the wells to exclude are marked
##   sfx:       id suffix ("" single plate, "_MP" multiple plates) of open_manual_filter, manual_filter_table,
##              save_manual_filter and manual_filter_status
##   source:    reactive with the files being analysed; new files clear the exclusions
##   raw_data:  function returning the raw data (one row per well) or NULL
##   returns:   reactiveVal with the excluded row numbers of the raw data
manual_filter_controller <- function(input, output, session, sfx, source, raw_data, title) {
  id <- function(x) paste0(x, sfx)
  excluded <- reactiveVal(numeric(0))

  observeEvent(source(), excluded(numeric(0)))

  observeEvent(input[[id("open_manual_filter")]], {
    req(source())
    if (is.null(raw_data())) return()
    showModal(modalDialog(
      title = title, size = "l",
      h5("Click on rows to exclude these wells. They are removed in addition to the filter rules."),
      DTOutput(id("manual_filter_table")),
      footer = tagList(
        modalButton("Cancel"),
        actionButton(id("save_manual_filter"), "Apply Exclusions", class = "btn-success")
      )
    ))
  })

  output[[id("manual_filter_table")]] <- renderDT({
    df <- raw_data()
    req(df)
    datatable(df %>% select(any_of(c("PlateNumber", "Sample", "Gene", "Ct", "Well"))) %>% rename(any_of(c(Plate = "PlateNumber", Cq = "Ct"))),
              selection = list(mode = "multiple", selected = excluded()),
              options = list(pageLength = 10, scrollX = TRUE))
  })

  observeEvent(input[[id("save_manual_filter")]], {
    selected <- input[[paste0(id("manual_filter_table"), "_rows_selected")]]
    excluded(selected)
    removeModal()
    notify(paste(length(selected), "wells excluded by hand."), type = "message")
  })

  output[[id("manual_filter_status")]] <- renderUI({
    count <- length(excluded())
    if (count > 0) {
      tags$div(style = "color: red; font-weight: bold;", paste(count, "well(s) excluded by hand."))
    } else {
      tags$div(class = "text-muted small", "No wells excluded by hand.")
    }
  })

  excluded
}


## grouping of biological replicates: dialog in which groups are named and samples assigned
##   open_id: id of the button that opens the dialog
##   end:     suffix of the dialog-level ids ("" or "_multi"): manual_groups_wrapper, add_manual_group_btn,
##            save_grouping_btn
##   mid:     infix of the per-group ids ("" or "multi_"): man_group_name_, man_group_samples_,
##            remove_grp_btn_, group_container_
##   samples: function returning the sample names that can be assigned
##   returns: list(confirmed = reactiveVal with the saved groups (named list of list(name, samples)) or NULL,
##                 active_ids = reactiveVal with the ids of the groups shown in the dialog)
grouping_controller <- function(input, output, session, open_id, end, mid, samples, title, placeholder) {
  dialog_id <- function(x) paste0(x, end)
  group_id <- function(x, id) paste0(x, mid, id)
  wrapper <- paste0("#", dialog_id("manual_groups_wrapper"))

  group_count <- reactiveVal(0)
  active_ids <- reactiveVal(c())
  confirmed <- reactiveVal(NULL)

  group_ui <- function(id, name = "", selected = NULL) {
    tags$div(
      id = group_id("group_container_", id),
      style = "border: 1px solid #dee2e6; padding: 15px; margin-bottom: 10px; border-radius: 8px; background: #fdfdfd;",
      layout_column_wrap(
        width = 1/2,
        textInput(group_id("man_group_name_", id), "Group Name", value = name, placeholder = placeholder),
        qrat_multiselect(group_id("man_group_samples_", id), "Assign Samples", choices = samples(), selected = selected)
      ),
      tags$div(style = "text-align: right;",
               actionButton(group_id("remove_grp_btn_", id), "Remove Group",
                            icon = icon("trash-can"), class = "btn-link text-danger btn-sm"))
    )
  }

  observeEvent(input[[open_id]], {
    showModal(modalDialog(
      title = title, size = "l", easyClose = FALSE,
      footer = tagList(modalButton("Cancel"),
                       actionButton(dialog_id("save_grouping_btn"), "Apply & Save", class = "btn-success")),
      tags$div(id = dialog_id("manual_groups_wrapper"), style = "min-height: 100px;"),
      hr(),
      actionButton(dialog_id("add_manual_group_btn"), "Add New Group", icon = icon("plus-circle"),
                   class = "btn-outline-primary")
    ))
    # show the groups saved earlier
    saved <- confirmed()
    active_ids(names(saved))
    for (id in names(saved)) {
      insertUI(selector = wrapper, where = "beforeEnd",
               ui = group_ui(id, saved[[id]]$name, saved[[id]]$samples))
    }
  })

  observeEvent(input[[dialog_id("add_manual_group_btn")]], {
    new_id <- as.character(group_count() + 1)
    group_count(as.numeric(new_id))
    active_ids(c(active_ids(), new_id))
    insertUI(selector = wrapper, where = "beforeEnd", ui = group_ui(new_id))
  })

  observeEvent(input[[dialog_id("save_grouping_btn")]], {
    groups <- list()
    for (id in active_ids()) {
      name <- input[[group_id("man_group_name_", id)]]
      members <- input[[group_id("man_group_samples_", id)]]
      if (!is.null(name) && name != "" && length(members) > 0) {
        groups[[id]] <- list(name = name, samples = members)
      }
    }
    confirmed(groups)
    removeModal()
    notify("Grouping updated.", type = "message")
  })

  # exactly one Remove observer per group id (ids are never reused within a session)
  observed_ids <- character(0)
  observe({
    new_ids <- setdiff(active_ids(), observed_ids)
    observed_ids <<- c(observed_ids, new_ids)
    for (new_id in new_ids) {
      local({
        id <- new_id
        observeEvent(input[[group_id("remove_grp_btn_", id)]], {
          removeUI(selector = paste0("#", group_id("group_container_", id)))
          active_ids(active_ids()[active_ids() != id])
        }, ignoreInit = TRUE)
      })
    }
  })

  list(confirmed = confirmed, active_ids = active_ids)
}


## MIQE check of the technical replicates: green box if every sample has at least 2 valid replicates of every
## gene, otherwise a warning with the table (output id table_id) of the groups below that
##   low: result of low_replicates()
miqe_ui <- function(low, table_id) {
  if (nrow(low) == 0) {
    div(class = "alert alert-success",
        div(class = "float-end", icon("check", "fa-3x")),
        h4(class = "alert-heading", "Number of technical replicates >=2"),
        p(class = "mb-0", "Every sample has at least two valid technical replicates of every gene."))
  } else {
    tagList(
      div(class = "alert alert-warning",
          div(class = "float-end", icon("xmark", "fa-3x")),
          h4(class = "alert-heading", "Fewer than 2 valid technical replicates"),
          p(class = "mb-0", sprintf("%d combination(s) of sample and gene have fewer than two valid technical replicates after the filter.", nrow(low)),
            "The MIQE guidelines recommend at least two.")),
      div(class = "border border-warning p-2", DTOutput(table_id))
    )
  }
}


## primer efficiencies: dialog with one field per gene (amplification efficiency in %)
##   open_id: id of the button that opens the dialog
##   sfx:     id suffix ("" or "Multi") of eff_gene_<n>, save_efficiency and efficiency_status
##   genes:   function returning the gene names of the loaded data
##   returns: reactiveVal, named vector gene -> efficiency in %, only for genes that differ from 100 %
efficiency_controller <- function(input, output, session, open_id, sfx, genes) {
  saved <- reactiveVal(numeric(0))
  field <- function(i) paste0("eff_gene_", sfx, i)
  curve_id <- function(x) paste0("eff_curve_", x, sfx)

  observeEvent(input[[open_id]], {
    g <- genes()
    if (length(g) == 0) {
      notify("Load data first: the efficiencies are entered per gene.", type = "warning")
      return()
    }
    current <- saved()
    showModal(modalDialog(
      title = "Primer Efficiencies", size = "m", easyClose = FALSE,
      p(class = "text-muted small",
        "Amplification efficiency of each primer pair in percent (100 % = the product doubles every cycle, E = 2).",
        " For genes with another value the analysis is efficiency-corrected: every Cq is multiplied by log2(E)",
        " before dCq, ddCq and the statistics are calculated. This is equivalent to the Pfaffl method.",
        " The reference gene finder always uses the measured Cq values."),
      layout_column_wrap(
        width = 1/2,
        !!!lapply(seq_along(g), function(i) {
          numericInput(field(i), g[i], value = if (g[i] %in% names(current)) current[[g[i]]] else 100,
                       min = 50, max = 120, step = 0.1)
        })
      ),
      tags$details(
        class = "mt-3",
        tags$summary(style = "font-weight: 600; cursor: pointer;", "Calculate an efficiency from a dilution series (standard curve)"),
        div(
          class = "mt-2",
          p(class = "text-muted small",
            "Paste one dilution step per line: the amount or dilution first (e.g. 100, 10, 1 or 1:10, 1:100),",
            " then the Cq value(s) of that step. qRAT fits Cq against log10(amount):",
            " E = 10^(-1/slope), efficiency = (E - 1) x 100 %. A slope of -3.32 is 100 %."),
          qrat_select(curve_id("gene"), "Gene", choices = g),
          textAreaInput(curve_id("data"), NULL, rows = 6, width = "100%",
                        placeholder = "100\t18.1\t18.2\t18.0\n10\t21.5\t21.4\t21.6\n1\t24.9\t24.8\t25.0\n0.1\t28.3\t28.2\t28.4"),
          actionButton(curve_id("run"), "Calculate", icon = icon("calculator"), class = "btn-outline-primary btn-sm"),
          uiOutput(curve_id("result"))
        )
      ),
      footer = tagList(modalButton("Cancel"),
                       actionButton(paste0("save_efficiency", sfx), "Apply", class = "btn-success"))
    ))
  })

  # standard curve inside the dialog (standard_curve() in analysis.R); "Use" writes the result into the
  # field of the gene, it takes effect with "Apply" like a value typed by hand
  curve <- reactiveVal(NULL)
  observeEvent(input[[open_id]], curve(NULL))
  observeEvent(input[[curve_id("run")]], {
    points <- parse_dilution_series(input[[curve_id("data")]])
    curve(c(standard_curve(points$quantity, points$cq), list(points = points, gene = input[[curve_id("gene")]])))
  })
  output[[curve_id("result")]] <- renderUI({
    res <- curve()
    req(res)
    if (!is.null(res$error)) return(div(class = "alert alert-warning small mt-2 mb-0", res$error))
    usable <- res$efficiency >= 50 && res$efficiency <= 120
    div(
      class = "mt-2",
      tags$table(
        class = "table table-sm small mb-2", style = "max-width: 26rem;",
        tags$tbody(
          tags$tr(tags$td("Efficiency"), tags$td(tags$b(sprintf("%.1f %%", res$efficiency)), sprintf(" (E = %.3f)", res$E))),
          tags$tr(tags$td("Slope"), tags$td(sprintf("%.3f", res$slope))),
          tags$tr(tags$td("Intercept"), tags$td(sprintf("%.2f", res$intercept))),
          tags$tr(tags$td(HTML("R&sup2;")), tags$td(sprintf("%.4f", res$r2))),
          tags$tr(tags$td("Wells / dilution steps"), tags$td(paste(res$n, "/", res$levels)))
        )
      ),
      plotOutput(curve_id("plot"), height = "220px"),
      if (length(res$notes) > 0) tags$ul(class = "small text-muted mt-2 mb-2", lapply(res$notes, tags$li)),
      if (usable) {
        actionButton(curve_id("use"), paste0("Use ", sprintf("%.1f %%", res$efficiency), " for ", res$gene), class = "btn-primary btn-sm")
      } else {
        div(class = "small text-danger", "Outside 50-120 %: this value cannot be used for a correction.")
      }
    )
  })
  output[[curve_id("plot")]] <- renderPlot({
    res <- curve()
    req(res, is.null(res$error))
    ggplot(res$points, aes(x = log10(quantity), y = cq)) +
      geom_abline(intercept = res$intercept, slope = res$slope, colour = "#325d88", linewidth = 0.8) +
      geom_point(shape = 21, size = 2.5, fill = "white", colour = "black") +
      labs(x = "log10(amount)", y = "Cq") +
      theme_bw(base_size = 12) + theme(panel.grid.minor = element_blank())
  }, res = 96)
  observeEvent(input[[curve_id("use")]], {
    res <- curve()
    req(res, is.null(res$error))
    i <- match(res$gene, genes())
    req(!is.na(i))
    updateNumericInput(session, field(i), value = round(res$efficiency, 1))
    notify(paste0(res$gene, ": ", round(res$efficiency, 1), " % entered. Press Apply to use it."), type = "message")
  })

  observeEvent(input[[paste0("save_efficiency", sfx)]], {
    g <- genes()
    values <- vapply(seq_along(g), function(i) {
      v <- input[[field(i)]]
      if (is.null(v) || is.na(v)) 100 else as.numeric(v)
    }, numeric(1))
    names(values) <- g
    if (any(values < 50 | values > 120)) {
      notify("Efficiencies must be between 50 and 120 %.", type = "error", id = paste0("efficiency_note", sfx))
      return()
    }
    saved(values[values != 100])
    removeModal()
    notify("Primer efficiencies updated.", type = "message", id = paste0("efficiency_note", sfx))
  })

  output[[paste0("efficiency_status", sfx)]] <- renderUI({
    eff <- saved()
    if (length(eff) == 0) {
      span(class = "help-block", "All genes: 100 % (no efficiency correction).")
    } else {
      span(class = "help-block", style = "font-weight: 600;",
           paste0("Efficiency-corrected analysis: ", paste0(names(eff), " ", eff, " %", collapse = ", "), "."))
    }
  })

  saved
}
