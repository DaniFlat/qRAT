#' @name qRAT - qPCR Relative Expression Analysis Tool
#' @title Main functions for the qRAT Shiny app
#' @author Daniel Flatschacher
####


server <- function(input, output, session) {
  
  ## send an input update only when the choices changed (keeps the user's selection)
  last_sent_choices <- list()
  send_if_changed <- function(key, choices, update) {
    if (identical(last_sent_choices[[key]], choices)) return(invisible(FALSE))
    last_sent_choices[[key]] <<- choices
    update()
    invisible(TRUE)
  }

  ## selection from a loaded settings file if it fits the choices of the input, otherwise the default
  restored_values <- list()
  restored <- function(id, default, choices) {
    v <- restored_values[[id]]
    if (length(v) > 0 && all(v %in% choices)) v else default
  }

  ## the comparison reference of the statistics follows the calibrator (see follows_calibrator() in inputs.R)
  follow_calibrator <- function(mock_id, comps_id) {
    last <- NULL
    observeEvent(input[[mock_id]], {
      mock <- input[[mock_id]]
      if (follows_calibrator(mock, input[[comps_id]], last, restored_values[[mock_id]], restored_values[[comps_id]])) {
        updateSelectInput(session, comps_id, selected = mock)
      }
      last <<- mock
    })
  }
  follow_calibrator("Mock", "Comps")
  follow_calibrator("MockM", "CompsM")


  ## files to analyse (upload, pasted data or example data), shaped like a fileInput value (name, datapath)
  example_files <- function(names) {
    data.frame(name = names, datapath = file.path("www", "example_data", names), stringsAsFactors = FALSE)
  }
  single_file <- reactiveVal(NULL)
  multi_files <- reactiveVal(NULL)
  # column assignment chosen by the user for files whose columns are not recognised (list(cols, wide))
  single_mapping <- reactiveVal(NULL)
  multi_mapping <- reactiveVal(NULL)
  set_single <- function(f) { single_mapping(NULL); single_file(f) }
  set_multi <- function(f) { multi_mapping(NULL); multi_files(f) }
  observeEvent(input$dtfile, set_single(input$dtfile))
  observeEvent(input$plates, set_multi(input$plates))
  observeEvent(input$example_single, set_single(example_files("single_plate.csv")))
  observeEvent(input$example_multi, set_multi(example_files(c("plate_1.csv", "plate_2.csv"))))

  # data pasted from a spreadsheet: saved as a text file and read like an upload
  observeEvent(input$paste_single, {
    showModal(modalDialog(
      title = tagList(icon("paste"), " Paste Data"), size = "l", easyClose = TRUE,
      p("Copy the table in Excel or in the software of your instrument (including the column headers) and paste it here."),
      textAreaInput("paste_text", NULL, rows = 12, width = "100%",
                    placeholder = "Well\tSample\tGene\tCq\nA1\tControl\tGAPDH\t18.2\nA2\tControl\tGAPDH\t18.3\n..."),
      footer = tagList(modalButton("Cancel"), actionButton("paste_apply", "Use this data", class = "btn-primary", icon = icon("check")))
    ))
  })
  observeEvent(input$paste_apply, {
    text <- input$paste_text %||% ""
    if (!nzchar(trimws(text))) {
      notify("Nothing was pasted.", type = "warning")
      return()
    }
    path <- tempfile("qRAT_pasted_", fileext = ".txt")
    writeLines(enc2utf8(text), path, useBytes = TRUE)
    removeModal()
    set_single(data.frame(name = "pasted data.txt", datapath = path, stringsAsFactors = FALSE))
  })


  ####
  # Data: upload -> filtering -> grouping -> analysis objects
  ####
  # the reactives of this section only compute; dialogs, notifications and input updates: section "Reactions to the data"

  separator <- function(choice) switch(choice %||% "auto", tab = "\t", comma = ",", semicolon = ";", "auto")
  supported_file <- function(name) tolower(file_ext(name)) %in% supported_extensions

  # replicate number per Sample/Gene (in file order) for the data view
  add_replicate_number <- function(d) {
    d$rp.num <- ave(d$Sample, paste(d$Sample, d$Gene, sep = "\r"), FUN = seq_along)
    d
  }

  # Cq as number (decimal comma allowed); wells without a name are dropped
  clean_plate_data <- function(d, cols) {
    d <- subset(d, select = cols) %>% filter(Well != "")
    d$Ct <- as.numeric(gsub(",", ".", as.character(d$Ct)))
    d
  }

  # well "B12" -> row letter "B" (text) and column "12" (num) for the plate view; NULL if that fails
  split_wells <- function(d) {
    tryCatch(d %>% separate(Well, into = c("text", "num"), sep = "(?<=[A-Za-z])(?=[0-9])"),
             error = function(e) NULL)
  }

  # The quality filter of a workflow (w = entry of workflow_ids in ui.R): a rule that is switched off is NULL.
  # Wells excluded by hand are always removed in addition (filter_wells() in qPCR.R).
  filter_settings <- function(w) {
    list(cq_range = if (isTRUE(input[[w$use_cq]])) input[[w$max_ct]],
         max_sd = if (isTRUE(input[[w$use_sd]])) input[[w$rep_dev]],
         min_valid = as.integer(or_default(input[[w$min_reps]], 1)))
  }
  # Applies the filter to the wells (with OriginalRowID = row number in the raw data).
  # Returns list(data = wells with Ct = NA where a well is not used and Cq_backup = value in the file,
  #              removed = wells that are not used, with Cq and Reason,
  #              overview = status of every group of replicates, see replicate_overview())
  apply_filter <- function(wells, by, rules, excluded) {
    checked <- filter_wells(wells, by = by, cq_range = rules$cq_range, max_sd = rules$max_sd,
                            excluded = wells$OriginalRowID %in% excluded, min_valid = rules$min_valid)
    checked$OriginalRowID <- NULL
    data <- checked
    data$Cq_backup <- data$Cq
    data[c("Cq", "Reason", "sd_above_limit")] <- NULL
    removed <- checked[!is.na(checked$Reason), , drop = FALSE]
    removed$sd_above_limit <- NULL
    list(data = dplyr::as_tibble(data), removed = dplyr::as_tibble(removed), overview = replicate_overview(checked, by))
  }



  # Efficiency correction only if an efficiency other than 100 % was entered for a gene of the data
  # (dialog "Primer Efficiencies"); otherwise data and the upper Cq limit of 40 pass through unchanged.
  efficiency_corrected <- function(data, efficiency_percent) {
    eff <- efficiency_percent[names(efficiency_percent) %in% as.character(data$Gene)]
    if (length(eff) == 0) return(list(data = data, na.value = 40))
    list(data = apply_efficiency(data, eff), na.value = Inf)
  }

  # --- Single plate ---

  # the uploaded file as read: list(type_ok, read = result of read_plate_file() or NULL)
  singlePlateUpload <- reactive({
    req(single_file())
    f <- single_file()
    if (!supported_file(f$name)) return(list(type_ok = FALSE, read = NULL))
    list(type_ok = TRUE, read = read_plate_file(f$datapath, separator(input$Sep), mapping_for_file(single_mapping(), 1)))
  })

  # raw data of the plate: list(data = one row per well, PV = same with the well split for the plate view);
  # NULL if the file type is wrong, a required column is missing or the wells cannot be read
  readSinglePlateData <- reactive({
    up <- safely(singlePlateUpload())
    req(up)
    if (is.null(up$read) || is.null(up$read$data)) return(NULL)
    SP_data <- clean_plate_data(add_replicate_number(up$read$data), c("Well", "Sample", "Gene", "Ct", "rp.num"))
    plateView <- split_wells(SP_data)
    if (is.null(plateView)) return(NULL)
    list(data = SP_data, PV = plateView)
  })

  # filtered (and grouped) data with the analysis objects
  setData <- reactive({
    req(single_file())
    xx <- readSinglePlateData()$data
    if (is.null(xx)) return(NULL)

    # --- Step 1: quality ---
    xx$OriginalRowID <- seq_len(nrow(xx))   # row number in the raw data (manual exclusions refer to it)
    wells <- xx %>%
      filter(Sample != "" & Gene != "") %>%
      filter(!Sample %in% input$NTC_Input)
    filtered <- apply_filter(wells, c("Sample", "Gene"), filter_settings(workflow_ids$single), excluded_rows())
    processed <- filtered$data
    badRep <- filtered$removed    # wells that are not part of the analysis, with the reason (original names)

    # --- Step 2: grouping of biological replicates ---
    grouping_active <- isTRUE(input$groupSamples) && !is.null(confirmedGrouping())
    if (grouping_active) processed <- apply_grouping(processed, confirmedGrouping())

    # with grouping every biological sample enters with the mean of its technical replicates
    # (qPCR.R, aggregate_biological); otherwise the technical replicates themselves
    analysis <- if (grouping_active) aggregate_biological(processed) else processed

    corrected <- efficiency_corrected(analysis, efficiencies())
    analysis <- corrected$data
    xdata <- read.qPCRtable(analysis, na.value = corrected$na.value)
    list(
      data = processed,        # technical replicates (quality control, filter plots)
      analysis = analysis,     # basis of dCq/ddCq and statistics (efficiency-corrected if efficiencies were entered)
      na.value = corrected$na.value,
      data.ht = xdata$data.ht,
      data.ddct = xdata$data.ddct,
      badReplicates = badRep,
      overview = filtered$overview,
      CompSamples = unique(as.character(pData(xdata$data.ht)$Sample)),
      design_issues = xdata$design_issues
    )
  })


  # --- Multiple plates ---

  # the uploaded files as read: list(bad_type = names of files with an unsupported type,
  # filelist = data per plate (name = position of the file in the upload), skipped = plates left out and why)
  multiPlateUpload <- reactive({
    req(multi_files())
    ff <- multi_files()
    bad_type <- ff$name[!supported_file(ff$name)]
    if (length(bad_type) > 0) return(list(bad_type = bad_type, filelist = list(), skipped = character(0), reads = list()))

    # plates without the required columns (or unreadable ones) are left out
    filelist <- list()
    skipped <- character(0)
    reads <- list()
    plate_names <- character(0)          # what plate 1, 2, ... is: a file, or one run of an RDML file
    for (i in seq_len(nrow(ff))) {
      rd <- read_plate_file(ff$datapath[i], separator(input$SepM), mapping_for_file(multi_mapping(), i))
      reads[[i]] <- rd
      if (is.null(rd$data)) {
        reason <- if (!is.null(rd$error)) "not readable" else paste("missing column(s):", paste(sub("^Ct$", "Cq", rd$missing), collapse = ", "))
        skipped <- c(skipped, paste0(ff$name[i], " (", reason, ")"))
        plate_names <- c(plate_names, ff$name[i])              # a skipped file keeps its plate number
      } else {
        several <- length(rd$plates) > 1
        plates <- if (several) rd$plates else list(rd$data)
        labels <- if (several) paste0(ff$name[i], " [", names(rd$plates), "]") else ff$name[i]
        for (j in seq_along(plates)) {
          plate_names <- c(plate_names, labels[j])
          filelist[[as.character(length(plate_names))]] <- plates[[j]]
        }
      }
    }
    # reads: result of read_plate_file() per file, in upload order
    list(bad_type = character(0), filelist = filelist, skipped = skipped, reads = reads, plate_names = plate_names)
  })

  # raw data of all plates: list(data, MPV = with the well split for the plate view, all_raw_list)
  readMPData <- reactive({
    up <- multiPlateUpload()
    if (is.null(up) || length(up$filelist) == 0) return(NULL)

    multiplePlates <- rbindlist(up$filelist, use.names = TRUE, fill = TRUE, idcol = "PlateNumber")
    multiplePlates$PlateNumber <- as.integer(multiplePlates$PlateNumber)
    multiplePlates <- clean_plate_data(add_replicate_number(multiplePlates),
                                       c("PlateNumber", "Well", "Sample", "Gene", "Ct", "rp.num"))
    MultiplePlatesView <- split_wells(multiplePlates)
    if (is.null(MultiplePlatesView)) return(NULL)
    list(data = multiplePlates, MPV = MultiplePlatesView, all_raw_list = up$filelist)
  })

  # filtered (and grouped) data of all plates, including the inter-plate calibrator
  multiData <- reactive({
    req(multi_files())
    multiplePlates <- readMPData()$data
    if (is.null(multiplePlates)) return(NULL)

    multiplePlates$OriginalRowID <- seq_len(nrow(multiplePlates))
    wells <- multiplePlates %>%
      filter(Sample != "" & Gene != "") %>%
      filter(!Sample %in% input$NTC_Input_MP)
    # the technical replicates of a sample are compared within a plate
    filtered <- apply_filter(wells, c("PlateNumber", "Sample", "Gene"), filter_settings(workflow_ids$multi), excluded_rows_MP())
    correctRep <- filtered$data
    badRep <- filtered$removed

    if (isTRUE(input$groupSamplesMulti) && !is.null(confirmedGroupingMulti())) {
      correctRep <- apply_grouping(correctRep, confirmedGroupingMulti())
    }
    list(data = correctRep, badReplicates = badRep, overview = filtered$overview)
  })

  # the same without the inter-plate calibrator sample (uncalibrated Cq values)
  multiDataNoIPCs <- reactive({
    req(multi_files())
    info2 <- multiData()$data
    if (is.null(info2)) return(NULL)
    if (isTRUE(input$Id027)) {
      # a hint in the result views instead of empty cards
      validate(need(nzchar(or_default(input$IPC, "")), paste(
        "Inter-plate calibration is switched on, but no calibrator is chosen:",
        "select the IPC sample in the tab Inter-Plate Calibration or switch the calibration off.")))
      info2 <- info2[!(info2$Sample %in% input$IPC), ]
    }
    info2
  })

  # analysis objects for dCq/ddCq and limma
  multiData2 <- reactive({
    info2 <- multiDataNoIPCs()
    if (is.null(info2)) return(NULL)

    # with inter-plate calibration the calibrated Cq values are analysed
    calibrated <- if (isTRUE(input$Id027)) interPlateCalibration() else info2
    # with grouping every biological sample counts once (mean of its technical replicates, over all plates)
    analysis_data <- if ("BioSample" %in% names(calibrated)) aggregate_biological(calibrated) else calibrated

    corrected <- efficiency_corrected(analysis_data, efficienciesMulti())
    analysis_data <- corrected$data
    xdata <- read.qPCRtableMulti(analysis_data, na.value = corrected$na.value)
    list(
      SamplesNoIPCs = info2,
      SamplesCalibrated = calibrated,   # per well (with plate number), e.g. for the reference finder
      SamplesAnalysed = analysis_data,
      na.value = corrected$na.value,
      xdata = xdata,
      data.ht = xdata$data.ht,
      data.ddct = xdata$data.ddct,
      CompSamples = unique(as.character(pData(xdata$data.ht)$Sample))
    )
  })


  ####
  # Statistics (limma) and dCq/ddCq tables
  ####

  resultHTqPCR <- reactive({
    info <- setData()
    if (is.null(info)) return(NULL)
    if (length(input$Refs) == 0) return(NULL)
    limma_results(quantify(info$analysis, input$Refs, info$na.value), input$compType, input$Comps, listOfCompsMultiple(), input$adjustMethod,
                  test = input$statTest, matched = input$matchedSamples)
  })
  resultHTqPCRMulti <- reactive({
    info <- multiData2()
    if (is.null(info)) return(NULL)
    if (length(input$RefsM) == 0) return(NULL)
    limma_results(quantify(info$SamplesAnalysed, input$RefsM, info$na.value), input$compTypeM, input$CompsM, listOfCompsMultipleM(), input$adjustMethodMulti,
                  test = input$statTestMulti, matched = input$matchedSamplesMulti)
  })

  calLimma <- reactive(limma_table(resultHTqPCR()))
  calLimmaMulti <- reactive(limma_table(resultHTqPCRMulti()))

  # global test over all samples (three or more), with the test chosen for the comparisons
  globalTest <- reactive({
    info <- setData()
    if (is.null(info) || length(input$Refs) == 0) return(NULL)
    global_test(quantify(info$analysis, input$Refs, info$na.value)$units, or_default(input$statTest, "limma"), limma_adjust_method(input$adjustMethod))
  })
  globalTestMulti <- reactive({
    info <- multiData2()
    if (is.null(info) || length(input$RefsM) == 0) return(NULL)
    global_test(quantify(info$SamplesAnalysed, input$RefsM, info$na.value)$units, or_default(input$statTestMulti, "limma"), limma_adjust_method(input$adjustMethodMulti))
  })

  # ddCq needs a calibrator among the current samples and a reference gene; empty result otherwise
  valid_choice <- function(mock, refs, samples) {
    length(mock) == 1 && isTRUE(mock %in% samples) && length(refs) > 0
  }
  # the result tables and plots say what is missing instead of staying empty
  need_result <- function(info, refs) {
    validate(need(length(refs) > 0, "No results yet: choose the reference gene(s) in the sidebar."))
    validate(need(!is.null(info), "No results yet: choose the calibrator (control) in the sidebar of the tab Relative ddCq."))
  }

  # list(relative, absolute, units_abs, units_rel, basis, calibrator) - see ddct_tables() in quantification.R
  resultDdct <- reactive({
    info <- setData()
    if (is.null(info) || is.null(info$data.ddct)) return(NULL)
    if (!valid_choice(input$Mock, input$Refs, info$CompSamples)) return(NULL)
    tabs <- ddct_tables(info$data.ddct, input$Mock, input$Refs, info$analysis, info$na.value)
    list(relative = tabs$relative, absolute = tabs$absolute, units_abs = tabs$units_abs, units_rel = tabs$units_rel, basis = tabs$basis,
         calibrator = input$Mock)
  })

  # list(multiRelative, multiAbsolute, elist); n counts the valid replicates over all plates
  # (with inter-plate calibration: of the calibrated data)
  resultDdctMulti <- reactive({
    req(multi_files())
    info <- multiData2()
    if (is.null(info) || is.null(info$data.ddct)) return(NULL)
    if (!valid_choice(input$MockM, input$RefsM, info$CompSamples)) return(NULL)
    tabs <- ddct_tables(info$data.ddct, input$MockM, input$RefsM, info$SamplesAnalysed, info$na.value)
    list(multiRelative = tabs$relative, multiAbsolute = tabs$absolute, units_abs = tabs$units_abs, units_rel = tabs$units_rel,
         basis = tabs$basis, elist = tabs$elist, calibrator = input$MockM)
  })


  ####
  # Inter-plate calibration
  ####

  
  extractIPCs <- reactive({
    req(input$Id027, input$IPC)
    if (input$IPC == "") return(NULL)
    
    info <- multiData()
    req(info$data)
    info2 <- info$data
    ipcs <- input$IPC
    
    # 1. extract the IPCs
    extractedIPCs <- info2[info2$Sample %in% ipcs, ]
    extractedIPCs <- na.omit(extractedIPCs)
    req(nrow(extractedIPCs) > 0)
    
    # 2. offset of every plate (gene by gene, see ipc_offsets() in analysis.R)
    global_ipc_mean <- mean(extractedIPCs$Ct, na.rm = TRUE)
    CalibrationFactors <- ipc_offsets(extractedIPCs)
    
    return(list(
      extrIPCs = extractedIPCs, 
      CalibrationFactors = CalibrationFactors,
      GlobalMean = global_ipc_mean
    ))
  })
  
  
  
  
  
  # Cq values after inter-plate calibration (uncalibrated data if the calibration is switched off)
  interPlateCalibration <- reactive({
    # based on the uncalibrated data (not on multiData2, which itself uses the calibrated values)
    x <- multiDataNoIPCs()
    req(x)
    if (!isTRUE(input$Id027)) return(x)
    calF <- extractIPCs()
    req(calF$CalibrationFactors)
    # corrected Cq = Cq - offset of the plate; plates without IPC values have no offset -> NA
    x %>%
      left_join(calF$CalibrationFactors, by = "PlateNumber") %>%
      mutate(Ct = Ct - Mean) %>%
      select(-Mean, -Plate_IPC_Mean, -Genes)
  })

  # calibrated and uncalibrated data with the helper column Sample_Gene for the comparison plot
  interPlateCalibration_Plot <- reactive({
    calibrated_df <- interPlateCalibration()
    req(calibrated_df)
    noncalibrated_df <- multiDataNoIPCs()
    req(noncalibrated_df)
    list(calibrated = calibrated_df %>% unite("Sample_Gene", Sample:Gene, remove = FALSE),
         noncalibrated = noncalibrated_df %>% unite("Sample_Gene", Sample:Gene, remove = FALSE))
  })


  ####
  # Reactions to the data: dialogs, notifications and the choices of the input widgets
  ####
  # Every observer reads the reactives through safely(): an error in the data must not end the session.

  # after an upload: a short confirmation if the file was read; a dialog if columns must be assigned or the file cannot be used
  import_note <- function(text) notify(text, type = "message", duration = 8, id = "import_note")
  observe({
    up <- safely(singlePlateUpload())
    req(up)
    name <- isolate(single_file())$name
    if (!up$type_ok) {
      showModal(check_filetype())
    } else if (!is.null(up$read$error)) {
      showModal(upload_error_dialog(tagList(tags$b(name), ": ", up$read$error)))
    } else if (is.null(up$read$data)) {
      showModal(column_mapping_dialog("map_single", name, up$read))
    } else {
      import_note(import_summary(name, up$read))
    }
  })

  # column assignment by hand: confirmed in the dialog, or opened from the sidebar for a file that was read
  #   n_files: function giving the number of files of the upload (a file without gene column has one gene name per file)
  apply_mapping <- function(id, target, n_files) {
    observeEvent(input[[paste0(id, "_apply")]], {
      mapping <- chosen_mapping(input, id, n_files())
      if (is.character(mapping)) {
        notify(mapping, type = "warning", id = "mapping_incomplete")
        return()
      }
      hide_toast("mapping_incomplete")
      removeModal()
      target(mapping)
    })
  }
  apply_mapping("map_single", single_mapping, function() 1)
  apply_mapping("map_multi", multi_mapping, function() NROW(multi_files()))
  observeEvent(input$assign_single, {
    up <- safely(singlePlateUpload())
    if (is.null(up) || is.null(up$read$raw)) {
      notify("Upload a file first.", type = "warning")
    } else {
      showModal(column_mapping_dialog("map_single", single_file()$name, up$read, forced = FALSE, genes = single_mapping()$gene))
    }
  })
  observeEvent(input$assign_multi, {
    reads <- Filter(function(r) !is.null(r$raw), safely(multiPlateUpload())$reads)
    if (length(reads) == 0) {
      notify("Upload the files first.", type = "warning")
    } else {
      showModal(column_mapping_dialog("map_multi", "the first plate", reads[[1]], forced = FALSE, files = multi_files()$name,
                                      genes = multi_mapping()$gene))
    }
  })

  # wells that occur more than once in a file usually mean a copy-paste mistake in the plate layout
  warn_duplicate_wells <- function(key, data, by_plate = FALSE) {
    id <- if (by_plate) paste0("plate ", data$PlateNumber, ": ", data$Well) else data$Well
    dup <- unique(id[duplicated(id)])
    send_if_changed(key, dup, function() {
      if (length(dup) > 0) {
        shown <- if (length(dup) > 8) c(utils::head(dup, 8), "...") else dup
        notify(
          tagList(tags$b(paste0(length(dup), " well position(s) occur more than once: ")), paste(shown, collapse = ", "), tags$br(),
                  "All rows are analysed, but please check the well column of the file. The plate view shows such wells on top of each other."),
          type = "warning", duration = 20
        )
      }
    })
  }

  observe({
    info <- safely(readSinglePlateData())
    req(info)
    updateVirtualSelect("NTC_Input", choices = unique(as.character(info$data$Sample)))
    warn_duplicate_wells("duplicate_wells_single", info$data)
  })

  observe({
    info <- safely(setData())
    req(info)
    genes <- unique(info$data$Gene)
    send_if_changed("Refs", genes, function() {
      updateVirtualSelect("Refs", choices = genes, selected = restored("Refs", suggest_reference_genes(genes), genes))
    })
    samples <- info$CompSamples
    send_if_changed("Mock_Comps", samples, function() {
      updateSelectInput(session, "Mock", choices = samples, selected = restored("Mock", default_control(samples), samples))
      updateSelectInput(session, "Comps", choices = samples, selected = restored("Comps", default_control(samples), samples))
    })
    issues <- info$design_issues
    # one notice for all design problems; it stays until it is closed or the next data set has none
    send_if_changed("design_single", issues, function() {
      if (length(issues) > 0) {
        # a remark on the layout, not an error: the analysis runs with what was measured
        notify(tagList(tags$b("Plate design: "), paste(issues, collapse = " ")), type = "warning", duration = NA, id = "design_single")
      } else {
        hide_toast("design_single")
      }
    })
  })

  observe({
    up <- safely(multiPlateUpload())
    req(up)
    if (length(up$bad_type) > 0) {
      showModal(upload_error_dialog(paste("Not a supported format (.csv, .txt, .tsv, .xlsx, .xls, .rdml):", paste(up$bad_type, collapse = ", ")),
                                    title = "Invalid File Type"))
      return()
    }
    names <- isolate(multi_files())$name
    usable <- vapply(up$reads, function(r) !is.null(r$data), logical(1))
    # readable plates whose columns were not recognised: assign them by hand (one assignment for all plates)
    unmapped <- which(vapply(up$reads, function(r) is.null(r$data) && is.null(r$error) && !is.null(r$raw), logical(1)))
    if (all(usable)) {
      wells <- sum(vapply(up$filelist, nrow, numeric(1)))
      runs <- if (length(up$filelist) > length(names)) paste0(" (", length(names), " file(s); every run of an RDML file is a plate)") else ""
      notes <- unique(unlist(lapply(up$reads, function(r) if (length(r$plates) > 1) NULL else r$note)))
      genes <- unlist(lapply(up$reads, function(r) r$gene))        # names entered for files without gene column
      import_note(paste0(length(up$filelist), " plates read", runs, ": ", wells, " wells.",
                         if (length(notes)) paste0(" ", paste(notes, collapse = " ")),
                         if (length(genes)) paste0(" ", one_gene_note(genes)),
                         if (!all(vapply(up$reads, function(r) isTRUE(r$wells_known), logical(1))))
                           " No well column: the plate view follows the order of the rows in the files."))
    } else if (length(unmapped) > 0 && is.null(isolate(multi_mapping()))) {
      showModal(column_mapping_dialog("map_multi", names[unmapped[1]], up$reads[[unmapped[1]]], files = names))
    } else {
      showModal(MP_validateAllFiles(lapply(seq_along(names), function(i) {
        list(plateName = names[i], error = !is.null(up$reads[[i]]$error), errorMessage = up$reads[[i]]$error, missing = up$reads[[i]]$missing)
      })))
    }
  })

  observe({
    info <- safely(readMPData())
    req(info)
    plates <- unique(as.character(info$data$PlateNumber))
    updateSelectInput(session, "PlateSelect", choices = plates, selected = plates[1])
    updateVirtualSelect("NTC_Input_MP", choices = sort(unique(as.character(info$data$Sample))))
    warn_duplicate_wells("duplicate_wells_multi", info$data, by_plate = TRUE)
  })

  observe({
    info <- safely(multiData())
    req(info)
    samples <- sort(unique(as.character(info$data$Sample)))
    # isolate(): the user's choice of the calibrator stays when the list is sent again
    send_if_changed("IPC", samples, function() {
      updateSelectInput(session, "IPC", choices = c("Select..." = "", samples), selected = restored("IPC", isolate(input$IPC), samples))
    })
  })

  observe({
    info <- safely(multiData2())
    req(info)
    genes <- unique(info$SamplesNoIPCs$Gene)
    send_if_changed("RefsM", genes, function() {
      updateVirtualSelect("RefsM", choices = genes, selected = restored("RefsM", suggest_reference_genes(genes), genes))
    })
    samples <- info$CompSamples
    send_if_changed("MockM_CompsM", samples, function() {
      updateSelectInput(session, "MockM", choices = samples, selected = restored("MockM", default_control(samples), samples))
      updateSelectInput(session, "CompsM", choices = samples, selected = restored("CompsM", default_control(samples), samples))
    })
  })

  # plates without IPC values cannot be calibrated
  observe({
    req(isTRUE(input$Id027))
    x <- safely(multiDataNoIPCs())
    calF <- safely(extractIPCs())
    req(x, calF)
    missing_plates <- setdiff(unique(x$PlateNumber), calF$CalibrationFactors$PlateNumber)
    send_if_changed("IPC_missing_plates", missing_plates, function() {
      if (length(missing_plates) > 0) {
        notify(
          paste0("No IPC values found on plate(s) ", paste(missing_plates, collapse = ", "),
                 ": these plates cannot be calibrated, their Cq values are set to NA."),
          type = "warning", duration = 15
        )
      }
    })
  })

  observe({
    info <- safely(interPlateCalibration_Plot())
    req(info)
    updateVirtualSelect("SamplePickerIPCcomparison", choices = unique(info$calibrated$Sample_Gene))
  })

  ## notice about values without SD (fewer than 2 valid replicates); the rows stay in table and plot, without error bars
  notify_missing_sd <- function(key, expr.abs, expr.rel) {
    missing <- unique(c(
      paste(expr.abs$Sample, expr.abs$Gene, sep = " / ")[is.na(expr.abs$dCt.sd)],
      paste(expr.rel$Sample, expr.rel$Gene, sep = " / ")[is.na(expr.rel$ddCt.sd)]
    ))
    send_if_changed(key, missing, function() {
      if (length(missing) > 0) {
        shown <- if (length(missing) > 10) c(head(missing, 10), "...") else missing
        notify(
          tagList(
            tags$b(paste0("No standard deviation for ", length(missing), " sample/gene combination(s):")),
            tags$br(), paste(shown, collapse = ", "), tags$br(),
            "The target or reference gene has fewer than 2 valid replicates. These values are shown without error bars."
          ),
          type = "warning", duration = 20
        )
      }
    })
  }

  ## sample and gene pickers (and the sample and gene order) of the plot tabs follow the result tables
  ##   tables: c(<element of the result list> = <suffix of the plot inputs>), dCq table first
  sync_plot_pickers <- function(result, tables, sd_key) {
    observe({
      info <- safely(result())
      req(info)
      notify_missing_sd(sd_key, info[[names(tables)[1]]], info[[names(tables)[2]]])
      for (element in names(tables)) local({
        sfx <- tables[[element]]
        samples <- unique(as.character(info[[element]]$Sample))
        genes <- unique(as.character(info[[element]]$Gene))
        send_if_changed(paste0("SamplePicker", sfx), samples, function() {
          updateVirtualSelect(paste0("SamplePicker", sfx), choices = samples, selected = restored(paste0("SamplePicker", sfx), samples, samples))
          order <- restored(paste0("x_order", sfx), samples, samples)
          updateOrderInput(session, paste0("x_order", sfx), items = if (setequal(order, samples)) order else samples)
        })
        send_if_changed(paste0("GenePicker", sfx), genes, function() {
          updateVirtualSelect(paste0("GenePicker", sfx), choices = genes, selected = restored(paste0("GenePicker", sfx), genes, genes))
          # gene order of the plot: alphabetical until the user arranges it (carry_gene_order() in plots.R)
          order_id <- paste0("gene_order", sfx)
          order <- restored(order_id, carry_gene_order(genes, isolate(input[[order_id]])), genes)
          updateOrderInput(session, order_id, items = if (setequal(order, genes)) order else sort(genes))
        })
      })
    })
  }
  sync_plot_pickers(resultDdct, c(absolute = "", relative = "DDCt"), "missing_sd_single")
  sync_plot_pickers(resultDdctMulti, c(multiAbsolute = "Multi", multiRelative = "DDCtMulti"), "missing_sd_multi")



  
  
  
  
  ## Results Output
  
  ## SINGLE PLATE OUTPUT
  
  ## Raw Data Table Single Plate Original Data
  
  
  output$dataSinglePlate <- renderDT(server = FALSE, extensions = c("Buttons"), options = table_options(), rownames = FALSE, filter = "top", {
    info <- readSinglePlateData()
    req(info)
    
    info$data  %>% rename(Replicate = rp.num, Cq = Ct)
    
  })
  

  ## Raw Data Table Plate Plot Spatial Original Data

  output$plotCtCard <- renderGirafe({
    info <- readSinglePlateData()
    req(info)
    # the wells excluded by hand are preselected
    plate_view_plot(info$PV, row_id = seq_len(nrow(info$PV)), selected = as.character(excluded_rows()))
  })

  # take the selected wells over as wells excluded by hand
  observeEvent(input$apply_plate_selection, {
    selected <- sort(as.integer(input$plotCtCard_selected))
    excluded_rows(selected)
    notify(paste(length(selected), "wells excluded by hand."), type = "message")
  })

  ## Raw Data Table Cq distribution Original Data

  output$plotCtDistrib <- renderGirafe({
    info <- readSinglePlateData()
    req(info)
    cq_density_plot(info$PV)
  })
  
  
  ## Single Plate Show bad replicates Table
  
  output$dataSinglePlateBadRep <- renderDT(server = FALSE, extensions = c("Buttons"), options = table_options(), rownames = FALSE, {
    info <- setData()
    req(info)
    data <- info$badReplicates %>%
      select(Well, Sample, Gene, rp.num, Cq, Reason) %>%
      rename(Replicate = rp.num)
    
    if (is.null(info)) NULL else data
  })
  
  
  ## Replicate overview: status of every sample/gene after the filter (heatmap and table; Single and Multi)
  overview_table <- function(overview) {
    overview %>%
      mutate(Status = as.character(Status), across(c(Mean, SD), ~ round(.x, 2))) %>%
      rename(any_of(c(Plate = "PlateNumber", "Wells measured" = "Wells", "Wells valid" = "Valid", "Mean Cq" = "Mean")))
  }
  replicate_overview_outputs <- function(plot_id, table_id, data) {
    output[[plot_id]] <- renderGirafe({
      info <- data()
      req(info, nrow(info$overview) > 0)
      replicate_overview_plot(info$overview)
    })
    output[[table_id]] <- renderDT(server = FALSE, extensions = c("Buttons"), options = table_options(), rownames = FALSE, {
      info <- data()
      req(info)
      overview_table(info$overview)
    })
  }
  replicate_overview_outputs("SinglePlateOverviewPlot", "SinglePlateOverviewTable", setData)
  replicate_overview_outputs("MultiplePlatesOverviewPlot", "MultiplePlatesOverviewTable", multiData)

  ## Sample overview in the dCq tab: heatmap and PCA of -dCq over all samples and target genes
  expressionSingle <- reactive({
    info <- setData()
    if (is.null(info) || length(input$Refs) == 0) return(NULL)
    q <- quantify(info$analysis, input$Refs, info$na.value)
    expression_matrix(q$units, q$basis)
  })
  expressionMulti <- reactive({
    info <- multiData2()
    if (is.null(info) || length(input$RefsM) == 0) return(NULL)
    q <- quantify(info$SamplesAnalysed, input$RefsM, info$na.value)
    expression_matrix(q$units, q$basis)
  })
  sample_overview_outputs <- function(heat_id, pca_id, note_id, data) {
    output[[heat_id]] <- renderGirafe({
      em <- data()
      validate(need(!is.null(em), "No dCq values yet: choose the reference gene(s) first."))
      expression_heatmap(em)
    })
    pca <- reactive(expression_pca(data()))
    output[[note_id]] <- renderUI(if (!is.null(pca()$note)) div(class = "alert alert-info py-2", icon("circle-info"), pca()$note))
    output[[pca_id]] <- renderGirafe({
      req(pca()$scores)
      pca_plot(pca())
    })
  }
  sample_overview_outputs("expressionHeatmap", "expressionPCA", "expressionPCANote", expressionSingle)
  sample_overview_outputs("expressionHeatmapMulti", "expressionPCAMulti", "expressionPCANoteMulti", expressionMulti)

  ## Single Plate Filter Plot (how many replicates are neglected per sample)
  
  output$SinglePlateFilterPlot <- renderGirafe({
    info <- setData()
    req(info)
    replicate_status_plot(info$badReplicates, info$data)
  })



  ## Single Plate Boxplot after filtering

  output$SinglePlateBoxplot <- renderGirafe({
    info <- setData()
    req(info)
    replicate_boxplot(info$data)
  })
  
  ## dCt Expression Data Table Single Plate
  
  output$ddctAbsolute <- renderDT(server = FALSE, extensions = c("Buttons"), options = table_options(), rownames = FALSE, filter = "top", {
    info <- resultDdct()
    need_result(info, input$Refs)
    
    info$absolute %>%
      display_numbers() %>%
      rename(dCq = dCt, dCq.sd = dCt.sd, dCq.sem = dCt.sem, RQ = expr, RQ.sd = expr.sd, RQ.sem = expr.sem)
  })
  

  
  # --- Central qPCR plot function ---
  
  # plot_width, plot_height: size of the figure in inches. The plot on screen is drawn in the size of the export and
  # scaled to the page, so both show the same figure; the height decides how much room the significance labels need
  # points: values of the single replicates (replicate_points());  box: their boxes for the plot type "Box Plot"
  # (box_summary())
  render_qPCR_plot <- function(df, stats_df, PlotDataCol, PlotDataError, yTitle, input_type = "dCq", export_mode = FALSE,
                               points = NULL, plot_height = 5, plot_width = 7, box = NULL) {
    
    # helper for the different UI suffixes
    get_input <- function(id) {
      # mapping of the types to the UI suffixes
      suffix <- switch(input_type,
                       "dCq"      = "",
                       "ddCq"     = "DDCt",
                       "MultiAbs" = "Multi",
                       "MultiRel" = "DDCtMulti",
                       # suffixes under which the download handler exports the multi-plate plots
                       "Multi"     = "Multi",
                       "DDCtMulti" = "DDCtMulti",
                       "" # Default
      )
      
      # look up with the suffix first, then without
      val <- input[[paste0(id, suffix)]]
      if (is.null(val)) val <- input[[id]]
      return(val)
    }
    
    # 1. Parameters
    PlotType       <- or_default(get_input("PlotType"), "Bar Chart")
    colorPick      <- or_default(get_input("colorpicker"), "Okabe-Ito")
    fontFamily     <- or_default(get_input("plotFont"), "sans")
    axis_text_size <- get_input("axis_text_size") %||% 10     # size of all text in points
    line_pt        <- get_input("line_width") %||% 0.5          # width of axis lines, error bars and brackets in points
    line           <- line_width(line_pt)
    faceted        <- isTRUE(get_input("facet_by_gene"))
    xTextAngle     <- get_input("xTextAngle") %||% 0
    plotTitle      <- get_input("plotTitle") %||% ""
    legendTitle    <- get_input("legendTitle") %||% ""   # empty field: the legend has no title
    legendPosition <- or_default(get_input("legendPosition"), "right")
    scalePick      <- or_default(get_input("scale"), "normal")
    # dCq and ddCq are log2 values already and can be zero or negative: a log axis is only for RQ and fold change
    if (!PlotDataCol %in% c("expr", "FC")) scalePick <- "normal"
    # (the download handler reads format and size of the export from plot_format_*/plot_w_*/plot_h_*/plot_res_*)

    # 2. Axis titles
    xTitle <- if(nzchar(get_input("xlab_custom") %||% "")) get_input("xlab_custom") else "Sample"
    final_yTitle <- if(nzchar(get_input("ylab_custom") %||% "")) get_input("ylab_custom") else axis_title(yTitle)
    
    # 3. Sample Ordering
    # always a factor; samples not (yet) in the order list come last: the list is updated one step after the
    # data, e.g. after grouping or a new file, and the plot must not fail or lose samples in between
    x_order <- get_input("x_order")
    samples_now <- unique(as.character(df$Sample))
    existing_samples <- intersect(as.character(x_order), samples_now)
    df$Sample <- factor(as.character(df$Sample), levels = c(existing_samples, sort(setdiff(samples_now, existing_samples))))
    
    # 3b. Gene order ("Gene Ordering"): bars within a sample, legend, colours and the panels of "Facet by Gene"
    gene_order <- gene_levels(df$Gene, get_input("gene_order"))
    as_gene <- function(x) factor(as.character(x), levels = gene_order)
    df$Gene <- as_gene(df$Gene)

    # 3c. every gene has its place in every sample: where a sample lacks a gene the place stays empty, the other
    # bars keep their width and position (rows without a value are not drawn)
    df <- as.data.frame(tidyr::complete(df, Sample, Gene))
    n_slots <- if (faceted) 1 else length(gene_order)
    dodge <- position_dodge(bar_dodge)

    # 4. Colours
    numberOfGenes <- n_distinct(df$Gene)
    GeneNames     <- gene_order
    
    if (colorPick == "viridis") {
      colourpalette <- viridisLite::viridis(numberOfGenes)
    } else if (colorPick == "Okabe-Ito") {
      # colour-blind safe palette (Okabe & Ito); more than 8 genes are interpolated
      okabe_ito <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#000000")
      colourpalette <- if (numberOfGenes <= 8) okabe_ito[seq_len(numberOfGenes)] else colorRampPalette(okabe_ito)(numberOfGenes)
    } else {
      min_colors <- 3
      max_colors <- RColorBrewer::brewer.pal.info[colorPick, "maxcolors"] %||% 8
      pal_func <- colorRampPalette(RColorBrewer::brewer.pal(min(max(min_colors, numberOfGenes), max_colors), colorPick))
      colourpalette <- pal_func(numberOfGenes)
    }
    names(colourpalette) <- GeneNames
    
    # 5. Tooltips
    val_vec <- as.numeric(df[[PlotDataCol]])
    err_vec <- as.numeric(df[[PlotDataError]])
    # ends of the error bars (plot_data() provides them; symmetric if they are missing)
    if (!all(c("err_low", "err_high") %in% names(df))) {
      df$err_low <- val_vec - err_vec
      df$err_high <- val_vec + err_vec
    }
    
    # error bars that are not symmetric around the value are named by their ends
    asymmetric <- isTRUE(any(abs(df$err_low + df$err_high - 2 * val_vec) > 1e-9 * pmax(abs(val_vec), 1), na.rm = TRUE))
    error_name <- if (identical(get_input("error_type"), "sem")) "SEM" else "SD"   # named in the tooltip, as in a figure legend
    error_text <- if (asymmetric) {
      paste0("<br><b>Error bar (", error_name, "):</b> ", ifelse(is.na(df$err_low), "&ndash; (no SD)", paste0(display_number(df$err_low), " &ndash; ", display_number(df$err_high))))
    } else {
      paste0("<br><b>", error_name, ":</b> ", ifelse(is.na(err_vec), "&ndash; (no SD)", display_number(err_vec)))
    }

    df$tooltip_text <- paste0(
      "<b>Sample:</b> ", html_text(df$Sample),
      "<br><b>Gene:</b> ", html_text(df$Gene),
      "<br><b>Value:</b> ", display_number(val_vec),
      error_text,
      if (!is.null(df$n)) paste0("<br><b>n:</b> ", df$n) else ""
    )
    df$hover_id <- paste(df$Sample, df$Gene, sep = " / ")

    # an error of zero (the calibrator of a ddCq plot) is not drawn: it would be a cap line lying on the bar
    no_spread <- !is.na(df$err_low) & !is.na(df$err_high) & df$err_high - df$err_low <= 1e-12 * pmax(abs(val_vec), 1)
    df$err_low[no_spread] <- NA
    df$err_high[no_spread] <- NA

    # box plot: a box for every sample and gene with at least box_min_n replicates (see box_summary()). A box takes
    # the place of mean and error bar; values with fewer replicates are drawn as their mean (a line) with error bar
    # and replicates, the calibrator of a ddCq plot as a line
    box_plot <- PlotType == "Box Plot"
    box_cols <- c("whisker_low", "q1", "median", "q3", "whisker_high")
    df[box_cols] <- NA_real_
    if (box_plot && !is.null(box) && nrow(box) > 0) {
      df[box_cols] <- box[match(paste(df$Sample, df$Gene, sep = "\r"), paste(box$Sample, box$Gene, sep = "\r")), box_cols]
    }
    boxed <- box_plot & !is.na(df$q1) & !is.na(val_vec)
    df$err_low[boxed] <- NA
    df$err_high[boxed] <- NA
    df$tooltip_text[boxed] <- paste0(
      "<b>Sample:</b> ", html_text(df$Sample), "<br><b>Gene:</b> ", html_text(df$Gene),
      "<br><b>Median:</b> ", display_number(df$median),
      "<br><b>Quartiles:</b> ", display_number(df$q1), " &ndash; ", display_number(df$q3),
      "<br><b>Whiskers:</b> ", display_number(df$whisker_low), " &ndash; ", display_number(df$whisker_high),
      "<br><b>Mean:</b> ", display_number(val_vec),
      if (!is.null(df$n)) paste0("<br><b>n:</b> ", df$n) else ""
    )[boxed]
    if (box_plot) {
      # the same places as the bars of a bar chart
      df$x_mid <- slot_position(as.integer(df$Sample), if (faceted) 1 else as.integer(df$Gene), n_slots)
      df$x_low <- df$x_mid - bar_dodge * bar_fill / n_slots / 2
      df$x_high <- df$x_mid + bar_dodge * bar_fill / n_slots / 2
    }

    # 6. Base plot (interactive ggiraph geoms; in the export they are drawn like ordinary geoms)
    p <- ggplot(df, aes(x = Sample, y = !!sym(PlotDataCol), fill = Gene, group = Gene,
                        tooltip = tooltip_text, data_id = hover_id))

    if (PlotType == "Bar Chart") {
      # no outline: the bar ends exactly at its value
      p <- p + geom_bar_interactive(stat = "identity", position = dodge, width = bar_dodge * bar_fill, colour = NA, na.rm = TRUE)
    } else if (box_plot) {
      boxes <- df[boxed, , drop = FALSE]
      means <- df[!boxed & !is.na(val_vec), , drop = FALSE]
      p <- p + geom_blank(na.rm = TRUE)          # the samples on the x axis; everything else is placed by numbers
      if (nrow(means) > 0) {
        p <- p + geom_segment_interactive(
          data = means, aes(x = x_low, xend = x_high, y = !!sym(PlotDataCol), yend = !!sym(PlotDataCol), colour = Gene,
                            tooltip = tooltip_text, data_id = hover_id),
          inherit.aes = FALSE, linewidth = 2 * line, lineend = "butt"
        )
      }
      if (nrow(boxes) > 0) {
        p <- p +
          geom_segment(data = boxes, aes(x = x_mid, xend = x_mid, y = whisker_low, yend = q1), inherit.aes = FALSE,
                       colour = "black", linewidth = line) +
          geom_segment(data = boxes, aes(x = x_mid, xend = x_mid, y = q3, yend = whisker_high), inherit.aes = FALSE,
                       colour = "black", linewidth = line) +
          geom_rect_interactive(data = boxes, aes(xmin = x_low, xmax = x_high, ymin = q1, ymax = q3, fill = Gene,
                                                  tooltip = tooltip_text, data_id = hover_id),
                                inherit.aes = FALSE, colour = "black", linewidth = line) +
          geom_segment(data = boxes, aes(x = x_low, xend = x_high, y = median, yend = median), inherit.aes = FALSE,
                       colour = "black", linewidth = 2 * line, lineend = "butt")
      }
    } else {
      p <- p + geom_point_interactive(aes(color = Gene), position = dodge, size = 0.25 * axis_text_size, na.rm = TRUE)
    }
    
    # 7. Error Bars
    if (isTRUE(get_input("ShowErrorBar"))) {
      p <- p + geom_errorbar(
        aes(
          ymin = err_low,
          ymax = err_high
        ),
        width = 0.3,
        linewidth = line,
        color = "black",
        position = dodge,
        show.legend = FALSE,
        na.rm = TRUE # values without SD (n < 2) get no error bar
      )
    }

    # 7b. single replicates on top of the bars (see replicate_points() in analysis.R)
    # box plot with "Replicates" switched off: a box stands for its replicates, only its outliers are drawn; values
    # without a box keep their points, which are all that is known about their spread
    if (box_plot && !is.null(points) && nrow(points) > 0 && !isTRUE(get_input("show_points"))) {
      i <- match(paste(points$Sample, points$Gene, sep = "\r"), paste(df$Sample, df$Gene, sep = "\r"))
      in_box <- boxed[i] %in% TRUE
      outlier <- in_box & (points$value < df$whisker_low[i] | points$value > df$whisker_high[i])
      points <- points[!in_box | outlier, , drop = FALSE]
    }
    if (!is.null(points) && nrow(points) > 0) {
      points$Sample <- factor(points$Sample, levels = levels(df$Sample))
      points$Gene <- as_gene(points$Gene)
      points <- points[!is.na(points$Gene) & !is.na(points$Sample) & !is.na(points$value), , drop = FALSE]
    }
    if (!is.null(points) && nrow(points) > 0) {
      # side by side on the bar of their gene, so that replicates with nearly the same value stay visible
      centre <- slot_position(as.integer(points$Sample), if (faceted) 1 else as.integer(points$Gene), n_slots)
      points$x <- spread_points(centre, paste(points$Sample, points$Gene, sep = "\r"), 0.7 * bar_dodge * bar_fill / n_slots)
      p <- p + geom_point(
        data = points, aes(x = x, y = value), inherit.aes = FALSE,
        shape = 21, size = 0.17 * axis_text_size, stroke = line_pt / (96 / 25.4 / 2 * 0.75), fill = "white", color = "black",
        show.legend = FALSE, na.rm = TRUE
      )
    }
    
    # 7c. reference line: 1 for ratios (RQ, fold change), 0 for dCq and ddCq
    ref_line <- if (isTRUE(get_input("show_ref_line"))) { if (PlotDataCol %in% c("expr", "FC")) 1 else 0 }

    # 7d. logarithmic axis: the bars start below everything that is drawn for them
    log_axis <- scalePick != "normal"
    baseline <- if (log_axis && PlotType == "Bar Chart") {
      log_baseline(c(val_vec, if (isTRUE(get_input("ShowErrorBar"))) c(df$err_low, df$err_high), points$value, ref_line), scalePick)
    }

    # 7e. linear axis: the bars stand on the axis if nothing is drawn below zero; otherwise (dCq and ddCq values
    # can be negative) a line marks zero, from which the bars rise or hang
    if (!log_axis && PlotType == "Bar Chart") {
      drawn <- c(val_vec, if (isTRUE(get_input("ShowErrorBar"))) c(df$err_low, df$err_high), points$value, ref_line)
      drawn <- drawn[is.finite(drawn)]
      if (length(drawn) > 0 && all(drawn >= 0)) {
        p <- p + scale_y_continuous(expand = expansion(mult = c(0, 0.05)))
      } else {
        p <- p + geom_hline(yintercept = 0, colour = "black", linewidth = line)
      }
    }

    # 8. Colours
    p <- p + scale_fill_manual(values = colourpalette)
    if (PlotType != "Bar Chart") p <- p + scale_color_manual(values = colourpalette)
    
    if (!is.null(ref_line)) {
      # the axis is extended to the line: with all values on one side of it the line would lie outside the plot
      p <- p + geom_hline(yintercept = ref_line, linetype = "dashed", color = "grey40", linewidth = line) + expand_limits(y = ref_line)
    }
    
    # 9. Significance labels
    if (isTRUE(get_input("show_significance")) && !is.null(stats_df)) {
      stats_df$signif <- signif_symbol(stats_df$adj.p.value) # same symbols as in the statistics table
      text_size <- axis_text_size * 0.35
      # share of the panel height a label needs: without this room the labels are cut off in small panels
      label_height <- label_share(axis_text_size, plot_height, faceted = faceted,
                                  panel_rows = if (faceted) ggplot2::wrap_dims(n_distinct(df$Gene))[1] else 1,
                                  legend_on_top = legendPosition %in% c("top", "bottom"))
      brackets <- NULL
      # upper end of everything drawn for a value: the bar (on a linear axis it starts at zero, so a negative bar
      # ends at zero), the error bar if it is shown and the replicate points
      tops <- df
      tops$value <- val_vec
      tops$top <- pmax(val_vec, if (isTRUE(get_input("ShowErrorBar"))) df$err_high else NA,
                       if (PlotType == "Bar Chart" && !log_axis) 0 else NA, df$whisker_high, na.rm = TRUE)
      tops$top[is.na(val_vec)] <- NA
      if (!is.null(points) && nrow(points) > 0) {
        highest <- tapply(points$value, paste(points$Sample, points$Gene, sep = "\r"), max, na.rm = TRUE)
        tops$top <- pmax(tops$top, highest[paste(tops$Sample, tops$Gene, sep = "\r")], na.rm = TRUE)
      }
      if (identical(get_input("signif_style"), "brackets")) {
        brackets <- significance_brackets(tops, stats_df, faceted = faceted, log_axis = log_axis, label_height = label_height,
                                          axis_low = baseline)
      }
      if (!is.null(brackets)) {
        brackets$segments$Gene <- as_gene(brackets$segments$Gene)
        brackets$labels$Gene <- as_gene(brackets$labels$Gene)
        p <- p +
          geom_segment(data = brackets$segments, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE,
                       colour = "black", linewidth = line) +
          geom_text(data = brackets$labels, aes(x = x, y = y, label = label), inherit.aes = FALSE, vjust = -0.15,
                    size = text_size, family = fontFamily, colour = "black") +
          geom_blank(data = brackets$labels, aes(x = x, y = room), inherit.aes = FALSE)   # room for the label of the highest bracket
      }

      # stars above the bar of the sample that was compared (with its control or its partner)
      stars <- stats::aggregate(signif ~ genes + group1, data = stats_df, FUN = paste, collapse = " ")
      with_top <- df
      with_top$label_y <- as.numeric(tops$top)
      df_merged <- merge(with_top, stars, by.x = c("Gene", "Sample"), by.y = c("genes", "group1"), all.x = TRUE)
      df_merged$signif[is.na(df_merged$signif)] <- "" # e.g. the calibrator/control has no test result
      df_merged$Gene <- as_gene(df_merged$Gene)

      if (!identical(get_input("signif_style"), "brackets")) {
        # the label sits above what is drawn for its bar (label_y): not at the end of an error bar that is switched
        # off, and not inside a bar that points downwards
        p <- p + geom_text(
          data = df_merged,
          aes(x = Sample, y = label_y, label = signif, group = Gene),
          vjust = -0.5,
          position = dodge,
          size = text_size,
          family = fontFamily,
          color = "black",
          show.legend = FALSE,
          inherit.aes = FALSE,
          na.rm = TRUE
        )
        # room above the highest label of every panel
        labelled <- df_merged[nzchar(df_merged$signif) & !is.na(df_merged$label_y) & (!log_axis | df_merged$label_y > 0), ]
        if (nrow(labelled) > 0) {
          shown <- val_vec[!is.na(val_vec) & (!log_axis | val_vec > 0)]
          panel_of <- function(gene) if (faceted) as.character(gene) else rep("all", length(gene))
          lows <- tapply(shown, panel_of(df$Gene[!is.na(val_vec) & (!log_axis | val_vec > 0)]), min)
          tops <- tapply(labelled$label_y, panel_of(labelled$Gene), max)
          room <- data.frame(Gene = labelled$Gene[match(names(tops), panel_of(labelled$Gene))], Sample = labelled$Sample[1])
          room$y <- mapply(function(top, low) headroom(top, if (log_axis) min(low, baseline) else min(low, 0), label_height, log_axis),
                           tops, lows[names(tops)])
          p <- p + geom_blank(data = room, aes(x = Sample, y = y), inherit.aes = FALSE)
        }
      }
    }
    
    # 10. Theme (see theme_qrat()): an empty title takes no room; with one panel per gene the panel names the gene
    # and the legend would repeat it
    legend_title <- if (nzchar(legendTitle)) legendTitle
    legend_shown <- !faceted && legendPosition != "none"
    # sample names that do not fit side by side are turned, unless the user has set an angle
    if (xTextAngle == 0 && labels_overlap(levels(droplevels(df$Sample)), axis_text_size, plot_width,
                                          columns = if (faceted) ggplot2::wrap_dims(length(gene_order))[2] else 1,
                                          legend = if (legend_shown) gene_order)) xTextAngle <- 45
    p <- p + labs(x = xTitle, y = final_yTitle, title = if (nzchar(plotTitle)) plotTitle, fill = legend_title, color = legend_title) +
      theme_qrat(axis_text_size, fontFamily, line_pt) +
      theme(
        axis.text.x = element_text(
          angle = xTextAngle,
          vjust = if (xTextAngle >= 90) 0.5 else 1,
          hjust = if (xTextAngle > 0) 1 else 0.5
        ),
        legend.position = if (legend_shown) legendPosition else "none"
      )

    if (faceted) {
      p <- p + facet_wrap(~Gene, scales = "free_y")
    }
    
    if (log_axis) {
      p <- p + log_y_scale(scalePick, baseline)
    }
    
    # 11. Result: the ggplot object for the export, otherwise the same object interactive as SVG (ggiraph)
    if (isTRUE(export_mode)) {
      return(p) # returns the ggplot object
    } else {
      return(qrat_girafe(p, width_svg = plot_width, height_svg = plot_height, max_width = 2 * 96 * plot_width))
    }
  }

  ## data and settings of the four result plots (see plot_data() and replicate_points() in analysis.R)
  ##   result, element: reactive with the result tables and the table to plot
  ##   sfx:             suffix of the plot inputs of that tab
  ##   limma:           reactive with the statistics (only evaluated when significance labels are shown)
  prepared_plot <- function(result, element, kind, sfx, limma, refs) {
    reactive({
      info <- result()
      need_result(info, refs())
      req(info[[element]])
      setting <- function(id) input[[paste0(id, sfx)]]
      data_pick <- or_default(setting("PlotData"), if (kind == "absolute") "RQ" else "Fold Change")
      # on a logarithmic axis value - error can be zero or negative and cannot be drawn: the error bars are then
      # always those of the dCq or ddCq value (as with "Asymmetric Error"), which are symmetric on that axis
      log_axis <- or_default(setting("scale"), "normal") != "normal"
      d <- plot_data(
        info[[element]], kind, samples = setting("SamplePicker"), genes = setting("GenePicker"), data_pick = data_pick,
        error_type = or_default(setting("error_type"), "sd"), asymmetric = isTRUE(setting("asym_error")) || log_axis
      )
      validate(need(nrow(d$plot_df) > 0, "No data selected: choose at least one sample and one gene."))
      d$stats <- if (isTRUE(setting("show_significance"))) safely(limma()) else NULL
      selected_samples <- setting("SamplePicker")
      selected_genes <- setting("GenePicker")
      units <- if (kind == "absolute") info$units_abs else info$units_rel
      # ddCq: no points and no box for the calibrator, which has no error bar either
      baseline <- if (kind == "relative") info$calibrator
      # a box plot needs the replicates also with "Replicates" switched off (values without a box, outliers)
      box_plot <- identical(setting("PlotType"), "Box Plot")
      d$points <- if (isTRUE(setting("show_points")) || box_plot) {
        replicate_points(units, data_pick, baseline = baseline) %>%
          filter(Sample %in% selected_samples, Gene %in% selected_genes)
      }
      d$box <- if (box_plot) {
        box_summary(units, data_pick, baseline = baseline) %>%
          filter(Sample %in% selected_samples, Gene %in% selected_genes)
      }
      d
    })
  }
  ## notice if the plot type "Box Plot" finds values with fewer than box_min_n replicates, which get no box
  notify_small_boxes <- function(prepared, sfx) {
    key <- paste0("small_boxes", sfx)
    observe({
      if (!identical(input[[paste0("PlotType", sfx)]], "Box Plot")) {
        last_sent_choices[[key]] <<- NULL      # the notice is shown again when the box plot is chosen again
        return()
      }
      d <- safely(prepared())
      req(d, !is.null(d$box))
      few <- paste(d$box$Sample, d$box$Gene, sep = " / ")[is.na(d$box$q1)]
      send_if_changed(key, few, function() {
        if (length(few) > 0) {
          notify(
            tagList(
              tags$b(paste0("Box Plot: fewer than ", box_min_n, " replicates for ", length(few), " of ", nrow(d$box),
                            " sample/gene combination(s).")),
              tags$br(), "A box is drawn from ", box_min_n, " replicates. These values are shown as mean with their replicates."
            ),
            type = "warning", duration = 15
          )
        }
      })
    })
  }
  prepared_dCq_data      <- prepared_plot(resultDdct, "absolute", "absolute", "", calLimma, function() input$Refs)
  prepared_ddCq_data     <- prepared_plot(resultDdct, "relative", "relative", "DDCt", calLimma, function() input$Refs)
  prepared_MultiAbs_data <- prepared_plot(resultDdctMulti, "multiAbsolute", "absolute", "Multi", calLimmaMulti, function() input$RefsM)
  prepared_MultiRel_data <- prepared_plot(resultDdctMulti, "multiRelative", "relative", "DDCtMulti", calLimmaMulti, function() input$RefsM)
  notify_small_boxes(prepared_dCq_data, "")
  notify_small_boxes(prepared_ddCq_data, "DDCt")
  notify_small_boxes(prepared_MultiAbs_data, "Multi")
  notify_small_boxes(prepared_MultiRel_data, "DDCtMulti")

  # size of a result plot in inches: the size set for its export (type_suffix = suffix of the export inputs), kept
  # within what a figure can be (a width typed in millimetres would otherwise be drawn as 85 inches)
  figure_size <- function(type_suffix) {
    pmin(pmax(c(export_number(paste0("plot_w_", type_suffix), default_figure[1]),
                export_number(paste0("plot_h_", type_suffix), default_figure[2])), 1), 30)
  }
  # input_type selects the plot inputs of the tab (see get_input() in render_qPCR_plot)
  result_plot <- function(prepared, input_type, type_suffix) {
    renderGirafe({
      d <- prepared()
      size <- figure_size(type_suffix)
      render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = input_type, points = d$points,
                       box = d$box, plot_width = size[1], plot_height = size[2])
    })
  }
  output$dcqPlot           <- result_plot(prepared_dCq_data, "dCq", "dCq")
  output$ddctRelGraph2     <- result_plot(prepared_ddCq_data, "ddCq", "ddCq")
  output$ddctMultiAbsGraph <- result_plot(prepared_MultiAbs_data, "MultiAbs", "Multi")
  output$ddctRelGraphMulti <- result_plot(prepared_MultiRel_data, "MultiRel", "DDCtMulti")



  
  ## ddCt Expression Data Table Single Plate
  
  output$ddctRelative <- renderDT(server = FALSE, extensions = c("Buttons"), options = table_options(), rownames = FALSE, filter = "top", {
    info <- resultDdct()
    need_result(info, input$Refs)
    info$relative %>%
      display_numbers() %>%
      rename(ddCq = ddCt, ddCq.sd = ddCt.sd, ddCq.sem = ddCt.sem)
  })
  
  
  
  
  
  ## MULTIPLE PLATES OUTPUT
  
  
  ## Raw Data Table Multiple Plates
  
  output$multiplePlatesData <- renderDT(server = FALSE, extensions = c("Buttons"), options = table_options(), rownames = FALSE, filter = "top", {
    info <- readMPData()
    if (is.null(info)) NULL else info$data %>% rename(Plate = PlateNumber, Replicate = rp.num, Cq = Ct)
  })
  
  
  ## Raw Data Table Plate Plot Spatial Original Data Multiple Plates
  
  output$MultiplotCtCard <- renderGirafe({
    info <- readMPData()
    req(info, input$PlateSelect)

    # row numbers refer to all plates (like excluded_rows_MP)
    mpv <- info$MPV
    mpv$row_id <- seq_len(nrow(mpv))
    plateData <- mpv %>% filter(PlateNumber == input$PlateSelect)
    req(nrow(plateData) > 0)

    selected <- intersect(excluded_rows_MP(), plateData$row_id)
    plate_view_plot(plateData, row_id = plateData$row_id, selected = as.character(selected))
  })

  # take the selected wells of the plate shown over as wells excluded by hand
  # (exclusions on other plates are kept)
  observeEvent(input$apply_plate_selection_MP, {
    info <- safely(readMPData())
    req(info, input$PlateSelect)
    plate_rows <- which(info$MPV$PlateNumber == input$PlateSelect)
    selected <- intersect(as.integer(input$MultiplotCtCard_selected), plate_rows)
    excluded_rows_MP(sort(union(setdiff(excluded_rows_MP(), plate_rows), selected)))
    notify(paste0(length(selected), " wells on plate ", input$PlateSelect, " excluded by hand (",
                            length(excluded_rows_MP()), " in total)."), type = "message")
  })

  ## Raw Data Table Cq distribution Original Data Multiple Plates

  output$MultiplotCtDistrib <- renderGirafe({
    info <- readMPData()
    req(info)
    cq_density_plot(info$MPV)
  })
  
  
  
  ## Data Table Multiple Plates Show bad replicates
  
  output$dataMultiplePlatesBadRep <- renderDT(server = FALSE, extensions = c("Buttons"), options = table_options(), rownames = FALSE, {
    info <- multiData()
    req(info)
    data <- info$badReplicates %>%
      select(PlateNumber, Well, Sample, Gene, rp.num, Cq, Reason) %>%
      rename(Plate = PlateNumber, Replicate = rp.num)
    if (is.null(info)) NULL else data
  })
  
  
  
  ## Multiple Plates Filter Plot (how many replicates are neglected per sample)
  
  output$MultiplePlatesFilterPlot <- renderGirafe({
    info <- multiData()
    req(info)
    replicate_status_plot(info$badReplicates, info$data)
  })
  
  ## Multiple Plate Boxplot after filtering
  
  output$MultiplePlatesBoxplot <- renderGirafe({
    info <- multiData()
    req(info)
    replicate_boxplot(info$data)
  })
  
  
  
  ## Extracted IPCs Multiple Plates
  
  # the views of the inter-plate calibration say why they are empty
  need_calibration <- function() {
    validate(need(isTRUE(input$Id027), "Inter-plate calibration is switched off. Switch on 'Use Inter-Plate Calibration' in the sidebar to see this view."))
    validate(need(nzchar(or_default(input$IPC, "")), "Choose the inter-plate calibrator under 'Select IPC Sample' in the sidebar."))
  }

  output$extractedIPCsTable <- renderDT(server = FALSE, extensions = c("Buttons"), options = table_options(), rownames = FALSE, {
    need_calibration()
    if (input$Id027 == TRUE) {
      info <- extractIPCs()
      data <- info$extrIPCs %>% select(PlateNumber, Well, Sample, Gene, Ct, rp.num) %>%
        rename(Plate = PlateNumber, Cq = Ct, Replicate = rp.num)
      if (is.null(info)) NULL else data
    } else {}
  })
  
  
  
  ## Calibration Factors Table
  
  output$tableCalibrationFactors <- renderDT(server = FALSE, extensions = c("Buttons"), options = table_options(), rownames = FALSE, {
    need_calibration()
    if (input$Id027 == TRUE) {
      info <- extractIPCs()
      data <- calibration_factor_table(info$CalibrationFactors) %>% mutate(across(where(is.numeric), ~ round(.x, 4)))
      if (is.null(info)) NULL else data
    } else {}
  })
  
  ## Inter-Plate Ct values, calibrated with calibration factor
  
  output$interPlateCalibration <- renderDT(server = FALSE, extensions = c("Buttons"), options = table_options(), rownames = FALSE, filter = "top", {
    need_calibration()
    if (input$Id027 == TRUE) {
      info <- interPlateCalibration()
      data <- info %>%
        select(PlateNumber, Well, Sample, Gene, Ct, rp.num) %>%
        mutate(across(where(is.numeric), ~ round(.x, 2))) %>%
        rename(Plate = PlateNumber, Cq = Ct, Replicate = rp.num)
      if (is.null(info)) NULL else data
    } else {}
  })
  
  
  
  
  
  
  #IPC Comparison Plot
  output$plotIPCcomparison <- renderGirafe({
    need_calibration()
    validate(need(length(input$SamplePickerIPCcomparison) > 0, "Choose one or more samples under 'Samples to Plot' in the sidebar."))
    info <- interPlateCalibration_Plot()
    req(info)
    
    # filter the data by the selection
    cal <- info$calibrated %>% 
      filter(Sample_Gene %in% input$SamplePickerIPCcomparison) %>% 
      mutate(Status = "Calibrated")
    
    non <- info$noncalibrated %>% 
      filter(Sample_Gene %in% input$SamplePickerIPCcomparison) %>% 
      mutate(Status = "Raw")
    
    plot_df <- bind_rows(cal, non)
    
    # factor levels: "Raw" always on the left, "Calibrated" on the right
    plot_df$Status <- factor(plot_df$Status, levels = c("Raw", "Calibrated"))
    
    # build the plot
    p <- ggplot(plot_df, aes(x = Status, y = Ct, color = as.factor(PlateNumber))) +
      # box plot for the spread
      # (no legend of its own: Raw/Calibrated is on the x axis already)
      geom_boxplot(aes(fill = Status), alpha = 0.1, outlier.shape = NA, color = "grey70", show.legend = FALSE) +
      # single points (replicates); hovering highlights all points of the same plate
      geom_jitter_interactive(width = 0.15, size = 2, alpha = 0.8,
                  aes(tooltip = paste0("<b>", Status, "</b><br>Plate: ", PlateNumber, "<br>Well: ", Well,
                                       "<br>Cq: ", round(Ct, 2), "<br>Gene: ", html_text(Gene)),
                      data_id = paste("Plate", PlateNumber))) +
      
      # scales = "free_y" gives every gene its own y axis
      facet_wrap(~Sample_Gene, scales = "free_y") +
      theme_minimal() +
      scale_color_brewer(palette = "Set1") + # distinct colours for the plates
      labs(title = "Effect of Inter-Plate Calibration",
           x = "", y = "Cq", color = "Plate") +
      theme(strip.background = element_rect(fill = "#f8f9fa"),
            legend.position = "bottom")
    
    # convert to an interactive plot
    qrat_girafe(p, width_svg = 9, height_svg = 6)
  })
  
  
  
  
  
  ## dCt Gene Expression Table Multiple Plates
  
  output$ddctAbsoluteMulti <- renderDT(server = FALSE, extensions = c("Buttons"), options = table_options(), rownames = FALSE, filter = "top", {
    info <- resultDdctMulti()
    need_result(info, input$RefsM)
    info$multiAbsolute %>%
      display_numbers() %>%
      rename(dCq = dCt, dCq.sd = dCt.sd, dCq.sem = dCt.sem, RQ = expr, RQ.sd = expr.sd, RQ.sem = expr.sem)
  })
  
  
  
  ## ddCq Gene Expression Table Multiple Plates
  
  output$ddctRelativeMulti <- renderDT(server = FALSE, extensions = c("Buttons"), options = table_options(), rownames = FALSE, filter = "top", {
    info <- resultDdctMulti()
    need_result(info, input$RefsM)
    info$multiRelative %>%
      display_numbers() %>%
      rename(ddCq = ddCt, ddCq.sd = ddCt.sd, ddCq.sem = ddCt.sem)
  })
  
  
  
  
  
  
  
  ## MIQE check: groups of technical replicates with fewer than 2 valid wells (per plate for several plates)
  lowReplicatesSP <- reactive({
    info <- setData()
    req(info)
    low_replicates(info$overview)
  })
  lowReplicatesMP <- reactive({
    info <- multiData()
    req(info)
    low_replicates(info$overview)
  })
  # separate table ids, so single and multi plate do not overwrite each other's table
  miqe_table <- function(low) renderDT(low() %>% rename(any_of(c(Plate = "PlateNumber", "Wells measured" = "Wells", "Wells valid" = "Valid"))),
                                       rownames = FALSE, options = list(dom = "tp", pageLength = 10))
  output$countTable <- miqe_table(lowReplicatesSP)
  output$countTableMulti <- miqe_table(lowReplicatesMP)
  output$SinglePlateMIQEcheck <- renderUI(miqe_ui(lowReplicatesSP(), "countTable"))
  output$MultiplePlateMIQEcheck <- renderUI(miqe_ui(lowReplicatesMP(), "countTableMulti"))


  ## Statistics tables
  limma_output <- function(result, fit) {
    renderDT(server = FALSE, extensions = c("Buttons"), options = table_options(), rownames = FALSE, {
      dt <- result()
      # a note instead of an empty table (e.g. one sample only, no comparison chosen, no reference gene)
      validate(need(!is.null(dt), safely(fit())$note %||% "No statistics available: select reference gene(s) and a comparison between at least two samples."))
      limma_display(dt)
    })
  }
  output$resultLimma <- limma_output(calLimma, resultHTqPCR)

  # What the p-values stand for: biological or only technical replicates
  statistics_basis <- function(fit) {
    renderUI({
      info <- safely(fit())
      req(info, !is.null(info$result))
      # matched samples: show which biological replicates were paired, so that a wrong pairing is noticed
      pairs <- if (isTRUE(info$paired) && !is.null(info$pairs)) {
        by_pair <- split(paste0(info$pairs$unit, " (", info$pairs$Sample, ")"), info$pairs$pair)
        div(class = "small mt-1", tags$b("Pairs: "),
            paste(vapply(names(by_pair), function(i) paste0(i, ": ", paste(by_pair[[i]], collapse = " – ")), character(1)), collapse = "; "),
            ". Replicates without a partner are not used by the paired t-test and the signed-rank test.")
      }
      test_line <- div(class = "small mt-1", tags$b("Test: "), test_label(info$test, info$paired),
                       if (identical(info$test, "wilcoxon")) " (with few replicates the p-values of a rank test cannot become small: 3 against 3 gives at least 0.1)",
                       # t is calculated on the Cq scale, where a lower value means more transcript
                       if (identical(info$statistic, "t")) " (t has the sign of the ddCq value: it is negative where the fold change is above 1)")
      if (identical(info$basis, "biological")) {
        div(class = "alert alert-info py-2 small", icon("circle-check"), tags$b(" Tested on biological replicates. "),
            "The dCq of every biological replicate (target minus the reference of the same sample) enters the test; ",
            "the p-values refer to the variation between biological samples.", test_line, pairs)
      } else {
        div(class = "alert alert-warning py-2 small", icon("triangle-exclamation"), tags$b(" Tested on technical replicates only. "),
            "The p-values show whether a difference exceeds the measurement noise of this experiment. They say nothing about ",
            "the variation between biological samples. For a biological conclusion, measure several biological replicates ",
            "and group them (tab Relative dCq, ", tags$i("Group Biological Replicates"), ").", test_line)
      }
    })
  }
  # Global test over all samples: which test it is, or why there is none; and its table
  global_outputs <- function(note_id, table_id, result) {
    output[[note_id]] <- renderUI({
      res <- safely(result())
      req(res)
      p(class = "text-muted small mb-2",
        if (!is.null(res$table)) {
          tagList(tags$b(res$method), ": one test per gene over all samples (", res$statistic, " statistic). A small p-value says that at least ",
                  "one sample differs; the pairwise comparisons above say which. It is not affected by the choice of comparisons",
                  " and does not take matched samples into account.")
        } else res$note)
    })
    output[[table_id]] <- renderDT(server = FALSE, extensions = c("Buttons"), options = table_options(), rownames = FALSE, {
      res <- result()
      req(res, !is.null(res$table))
      global_display(res$table, res$statistic)
    })
  }
  global_outputs("globalNote", "resultGlobal", globalTest)
  global_outputs("globalNoteMulti", "resultGlobalMulti", globalTestMulti)

  output$statsBasis <- statistics_basis(resultHTqPCR)
  output$statsBasisMulti <- statistics_basis(resultHTqPCRMulti)
  output$resultLimmaMulti <- limma_output(calLimmaMulti, resultHTqPCRMulti)

  
  ## Key figures above the raw data: what is in the file
  output$summarySingle <- renderUI({
    raw <- readSinglePlateData()
    req(raw)
    data_summary(raw$data)
  })
  output$summaryMulti <- renderUI({
    raw <- readMPData()
    req(raw)
    data_summary(raw$data, n_plates = length(unique(raw$data$PlateNumber)))
  })
  ## Result of the filter above the quality views, next to the filter settings
  filter_result <- function(filtered, raw, controls) {
    renderUI({
      res <- safely(filtered())
      req(res, !is.null(res$overview))
      d <- raw()
      filter_summary(res$overview, res$badReplicates,
                     n_controls = sum(d$Sample %in% controls() & d$Gene != ""))
    })
  }
  # number of rows of the list "Wells Not Used", shown in its tab
  unused_count <- function(filtered) {
    renderUI({
      res <- safely(filtered())
      req(res, !is.null(res$badReplicates))
      span(class = "tab-count", nrow(res$badReplicates))
    })
  }
  output$unusedCountSingle <- unused_count(setData)
  output$unusedCountMulti <- unused_count(multiData)
  output$filterSummarySingle <- filter_result(setData, function() readSinglePlateData()$data, function() input$NTC_Input)
  output$filterSummaryMulti <- filter_result(multiData, function() readMPData()$data, function() input[[workflow_ids$multi$ntc]])

  ## conditions for conditionalpanel Single Plate & Multiple Plate Upload
  output$fileUploadedSingle <- reactive({
    return(!is.null(readSinglePlateData()))
  })
  output$fileUploadedMulti <- reactive({
    return(!is.null(multiData()))
  })
  
  lapply(c("fileUploadedMulti", "fileUploadedSingle"), function(x) outputOptions(output, x, suspendWhenHidden = FALSE))
  
  
  
  
  ### Paired comparisons for the statistics (see comparison_controller() in server_components.R)
  paired_single <- comparison_controller(
    input, output, session, add_id = "add_btn", rm_id = "rm_btn", prefix = "CompsMultiple",
    ui_id = "comparisonBoxes_ui", samples = function() safely(setData())$CompSamples
  )
  paired_multi <- comparison_controller(
    input, output, session, add_id = "add_btnM", rm_id = "rm_btnM", prefix = "CompsMultipleM",
    ui_id = "comparisonBoxesM_ui", samples = function() safely(multiData2())$CompSamples
  )
  listOfCompsMultiple <- paired_single$comparisons
  listOfCompsMultipleM <- paired_multi$comparisons

  
  # --- 5. NAVIGATION & UI-HELPER ---
  
  observeEvent(input$link_to_tab_single, {
    nav_select("tabs", "Single Plate Analysis")
  })

  observeEvent(input$link_to_tab_multi, {
    nav_select("tabs", "Multiple Plate Analysis")
  })

  # "Try the example" on the home page: open the single plate workflow with the example data
  observeEvent(input$try_example, {
    nav_select("tabs", "Single Plate Analysis")
    set_single(example_files("single_plate.csv"))
  })

  # Back/Next below the tabs of a workflow: the tabs are the steps of the analysis, in this order
  step_navigation <- function(tabs_id, steps, ready) {
    position <- function() match(input[[tabs_id]], steps)
    output[[paste0(tabs_id, "_steps")]] <- renderUI({
      req(isTRUE(safely(ready())))
      i <- position()
      req(i)
      div(class = "d-flex justify-content-between align-items-center mt-2 mb-4",
          if (i > 1) actionButton(paste0(tabs_id, "_back"), tagList(icon("arrow-left"), " ", steps[i - 1]), class = "btn-outline-primary btn-sm") else span(),
          if (i < length(steps)) actionButton(paste0(tabs_id, "_next"), tagList("Next: ", steps[i + 1], " ", icon("arrow-right")), class = "btn-primary") else span())
    })
    observeEvent(input[[paste0(tabs_id, "_next")]], nav_select(tabs_id, steps[min(position() + 1, length(steps))]))
    observeEvent(input[[paste0(tabs_id, "_back")]], nav_select(tabs_id, steps[max(position() - 1, 1)]))
  }
  step_navigation("tabsSingle", workflow_steps$single, function() !is.null(readSinglePlateData()))
  step_navigation("tabsMulti", workflow_steps$multi, function() !is.null(multiData()))

  # Notice in the result tabs if wells were removed: the filter also works when its tab was never opened
  filter_notice <- function(id, tabs_id, removed) {
    output[[id]] <- renderUI({
      bad <- safely(removed())
      req(!is.null(bad), nrow(bad) > 0)
      reasons <- table(bad$Reason)
      div(class = "small mb-3 px-3 py-2 rounded", style = "background: #fff6ee; border-left: 4px solid #f47c3c; color: #5c4634;", icon("filter"), " ",
          tags$b(paste0(nrow(bad), " well(s) are not part of this analysis")),
          paste0(" (", paste0(reasons, " x ", reason_words(names(reasons)), collapse = ", "), "). "),
          actionLink(paste0(id, "_review"), "Review in Filtering & Quality"))
    })
    observeEvent(input[[paste0(id, "_review")]], nav_select(tabs_id, "Filtering & Quality"))
  }
  for (id in c("filterNote_dCq", "filterNote_ddCq")) local({
    this <- id
    filter_notice(this, "tabsSingle", function() setData()$badReplicates)
    filter_notice(paste0(this, "Multi"), "tabsMulti", function() multiData()$badReplicates)
  })
  
  
  
  
  
  
  
  
  # --- Manual filtering (see manual_filter_controller() in server_components.R) ---
  # excluded row numbers of the raw data (multi plate: over all plates)
  excluded_rows <- manual_filter_controller(
    input, output, session, sfx = "", source = single_file,
    raw_data = function() safely(readSinglePlateData())$data, title = "Manual Outlier Selection"
  )
  excluded_rows_MP <- manual_filter_controller(
    input, output, session, sfx = "_MP", source = multi_files,
    raw_data = function() safely(readMPData())$data, title = "Manual Outlier Selection (Multiple Plates)"
  )


  # --- Primer efficiencies (see efficiency_controller() in server_components.R) ---
  gene_names <- function(data) if (is.null(data)) character(0) else unique(as.character(data$Gene))
  efficiencies <- efficiency_controller(
    input, output, session, open_id = "open_efficiency", sfx = "",
    genes = function() gene_names(safely(readSinglePlateData())$data)
  )
  efficienciesMulti <- efficiency_controller(
    input, output, session, open_id = "open_efficiencyMulti", sfx = "Multi",
    genes = function() gene_names(safely(readMPData())$data)
  )


  # --- Grouping of biological replicates (see grouping_controller() in server_components.R) ---
  sample_names <- function(data) if (is.null(data)) character(0) else sort(unique(as.character(data$Sample)))

  grouping_single <- grouping_controller(
    input, output, session, open_id = "open_grouping_modal", end = "", mid = "",
    samples = function() sample_names(safely(readSinglePlateData())$data),
    title = "Configure Biological Replicates (Single Plate)", placeholder = "e.g. Treatment-A"
  )
  confirmedGrouping <- grouping_single$confirmed
  active_group_ids <- grouping_single$active_ids

  grouping_multi <- grouping_controller(
    input, output, session, open_id = "open_grouping_modalMulti", end = "_multi", mid = "multi_",
    samples = function() sample_names(safely(readMPData())$data),
    title = "Configure Biological Replicates (Multiple Plates)", placeholder = "e.g. Wildtype-Group"
  )
  confirmedGroupingMulti <- grouping_multi$confirmed
  active_group_ids_multi <- grouping_multi$active_ids


  
  # --- Reference gene finder (geNorm, NormFinder or BestKeeper; calculation in analysis.R) ---

  # candidate genes = genes left after filtering
  observe({
    info <- safely(setData())
    req(info)
    updateVirtualSelect("ref_candidates", choices = sort(unique(as.character(info$data$Gene))))
  })
  observe({
    info <- safely(multiData2())
    req(info)
    updateVirtualSelect("ref_candidates_multi", choices = sort(unique(as.character(info$SamplesNoIPCs$Gene))))
  })

  run_stability <- function(data, candidates, method, message) {
    method <- or_default(method, "geNorm")
    # NormFinder looks at the single biological samples and their groups (normfinder_input() in analysis.R)
    nf <- if (identical(method, "NormFinder")) normfinder_input(data, candidates)
    ct_mat <- if (is.null(nf)) candidate_matrix(data, candidates) else nf$matrix
    withProgress(message = message, value = 0.5, {
      res <- stability_ranking(ct_mat, method, groups = nf$groups)
      setProgress(1)
    })
    res
  }

  # A ranking belongs to the data it was calculated from: after new files, another filter, other groups or
  # another calibration it is dropped, so that "Apply Top Genes as Refs" cannot apply the genes of an older
  # analysis.
  #   run_id: id of the button "Run Validation";  calculate: function returning the ranking
  #   data:   function returning the data the ranking is calculated from
  # Returns a reactive with the ranking; it stops without a message before the first run and with a hint
  # after the data changed.
  stability_result <- function(run_id, calculate, data) {
    state <- reactiveVal(NULL)
    used <- NULL
    available <- function() tryCatch(data(), error = function(e) NULL)   # NULL also while a choice is missing
    observeEvent(input[[run_id]], {
      used <<- available()
      state(tryCatch(list(value = calculate()), error = function(e) list(error = e)))
    })
    observe({
      current <- available()
      ranked <- isolate(state())
      if (!is.null(ranked) && !isTRUE(ranked$outdated) && !identical(current, used)) state(list(outdated = TRUE))
    })
    reactive({
      ranked <- state()
      req(ranked)
      validate(need(!isTRUE(ranked$outdated), "The data changed since the ranking was calculated (files, filter, groups or calibration): click Run Validation again."))
      if (!is.null(ranked$error)) stop(ranked$error)
      ranked$value
    })
  }

  validationResults <- stability_result("run_val_btn", function() {
    req(input$ref_candidates)
    run_stability(setData()$data, input$ref_candidates, input$ref_method, "Calculating Stability...")
  }, data = function() setData()$data)

  validationResultsMulti <- stability_result("run_val_btn_multi", function() {
    req(multiData2())
    candidates <- input$ref_candidates_multi
    req(candidates)

    # with inter-plate calibration the calibrated Cq values (as in ddCq/limma), otherwise the uncalibrated
    raw_df <- multiData2()$SamplesCalibrated
    num_plates <- length(unique(raw_df$PlateNumber))

    # genes that were not measured on every plate
    gene_presence <- raw_df %>%
      filter(Gene %in% candidates) %>%
      group_by(Gene) %>%
      summarise(n_plates = n_distinct(PlateNumber))
    incomplete_genes <- gene_presence %>% filter(n_plates < num_plates) %>% pull(Gene)
    if (length(incomplete_genes) > 0 && length(incomplete_genes) == nrow(gene_presence)) {
      # a layout with other genes on every plate: no candidate can be on all plates, nothing to choose instead
      notify(paste("No candidate gene was measured on all plates (column Coverage): differences between the plates",
                   "are part of the stability values unless the plates are calibrated."), type = "warning", duration = 12, id = "finder_coverage")
    } else if (length(incomplete_genes) > 0) {
      showModal(modalDialog(
        title = "Warning: Incomplete Gene Data",
        tags$p("The following genes are not present on all plates:"),
        tags$ul(lapply(incomplete_genes, tags$li)),
        tags$p("This can lead to biased stability values. We recommend using genes that were measured across all plates."),
        footer = modalButton("I understand")
      ))
    }

    res <- run_stability(raw_df, candidates, input$ref_method_multi, "Calculating Multi-Plate Stability...")
    coverage <- gene_presence %>%
      mutate(Coverage = paste0(round((n_plates / num_plates) * 100), "%")) %>%
      select(Gene, Coverage)
    res %>% left_join(coverage, by = "Gene")
  }, data = function() multiData2()$SamplesCalibrated)

  # column with the stability value: M (geNorm), Stability (NormFinder) or SD (BestKeeper)
  stability_column <- function(res) intersect(c("M", "Stability", "SD"), names(res))[1]

  output$ref_stability_plot <- renderGirafe({
    res <- validationResults()
    req(res)
    stability_plot(res, "Reference Gene Ranking", value = stability_column(res))
  })
  output$ref_stability_plot_multi <- renderGirafe({
    res <- validationResultsMulti()
    req(res)
    stability_plot(res, "Multi-Plate Reference Gene Ranking", value = stability_column(res))
  })

  # the ranking: a short table (one row per candidate), shown completely, with the export menu of all tables
  ranking_table <- function(res) {
    datatable(res, extensions = c("Buttons"), rownames = FALSE,
              options = list(dom = "Bt", paging = FALSE, buttons = table_options()$buttons[1])) %>%
      formatRound(intersect(c("M", "Stability", "SD", "CV", "r"), names(res)), 3)
  }
  output$ref_ranking_table <- renderDT(server = FALSE, {
    res <- validationResults()
    req(res)
    ranking_table(res)
  })
  output$ref_ranking_table_multi <- renderDT(server = FALSE, {
    res <- validationResultsMulti()
    req(res)
    ranking_table(res) %>%
      formatStyle("Coverage", color = styleEqual("100%", "green", "red"),
                  fontWeight = styleEqual("100%", "normal", "bold"))
  })

  ## hint what to do while there is no ranking; hidden when a ranking or a message of the algorithm is shown
  finder_hint <- function(result) {
    renderUI({
      # req() stops without a message (nothing run yet, no candidates); validate() carries the message of
      # the algorithm, which the table shows
      waiting <- tryCatch({ result(); FALSE },
                          error = function(e) inherits(e, "shiny.silent.error") && !nzchar(conditionMessage(e)))
      if (!waiting) return(NULL)
      div(class = "text-muted text-center py-4", bsicons::bs_icon("list-check"), tags$b(" No ranking yet. "),
          "Select the candidate genes in the sidebar (three or more for a meaningful ranking) and click ", tags$i("Run Validation"), ".")
    })
  }
  output$ref_hint_table <- finder_hint(validationResults)
  output$ref_hint_plot <- finder_hint(validationResults)
  output$ref_hint_table_multi <- finder_hint(validationResultsMulti)
  output$ref_hint_plot_multi <- finder_hint(validationResultsMulti)


  
  #Reference Gene Finder Apply Button Single Plate
  observeEvent(input$apply_best_ref, {
    res <- tryCatch(validationResults(), error = function(e) NULL)   # NULL: nothing run yet, or the data changed since
    if (is.null(res)) return(notify("There is no ranking for the data on screen: click Run Validation first.", type = "warning", id = "finder_apply"))
    
    # the two most stable genes
    best_genes <- res$Gene[1:2]
    
    # update the input for the reference genes (analysis tabs)
    updateVirtualSelect("Refs", selected = best_genes)
    
    notify(paste("Applied", paste(best_genes, collapse = ", "), "as reference genes."), type = "message")
  }) 
  
  #Reference Gene Finder Apply Button Multi Plate
  observeEvent(input$apply_best_ref_multi, {
    res <- tryCatch(validationResultsMulti(), error = function(e) NULL)
    if (is.null(res)) return(notify("There is no ranking for the data on screen: click Run Validation first.", type = "warning", id = "finder_apply"))
    
    # the two most stable genes
    best_genes <- res$Gene[1:2]
    
    # update the select input of the multi-plate workflow
    updateVirtualSelect("RefsM", selected = best_genes)
    
    notify(
      paste("Multi-Plate: Applied", paste(best_genes, collapse = ", "), "as reference genes."), 
      type = "message"
    )
  })
  
  
  

  method_description <- function(method) {
    switch(or_default(method, "geNorm"), BestKeeper = bestkeeper_description(), NormFinder = normfinder_description(), genorm_description())
  }
  output$algo_description <- renderUI(method_description(input$ref_method))

  output$algo_description_multi <- renderUI(method_description(input$ref_method_multi))
  
  
  
  
  
  #Info box for IPC
  output$ipc_info_text <- renderUI({
    tagList(
      tags$h6("The Cq-Shift Principle"),
      tags$p("Since Cq values are logarithmic (log2), technical differences between plates manifest as a ", 
             tags$b("constant numerical offset"), " rather than a ratio."),
      
      tags$div(
        style = "background-color: #e9f7ef; border-left: 4px solid #2ecc71; padding: 10px; margin-bottom: 10px;",
        tags$p(style = "margin-bottom: 5px;", tags$b("Calculation:")),
        tags$code("Cq(corrected) = Cq(raw) - (IPC mean Cq of the plate - IPC mean Cq of all plates)")
      ),

      tags$p("By subtracting the plate-specific deviation (column Calibration Factor), we align the baseline of all plates without distorting the biological fold-change between samples."),
      tags$p("If the calibrator was measured with several genes, the deviation of a plate is estimated gene by gene: every gene is compared with the same gene on the other plates, so plates that carry different genes are not shifted by the expression level of these genes."),
      
      tags$h6("Calibration Check Plot"),
      tags$p("The plot shows the distribution of Cq values for selected samples across all plates. In an ideal calibration, the 'Calibrated' points should cluster much tighter than the 'Raw' points.")
    )
  })
  
  
  
  
  ####
  # Report and saved settings (builders in report.R)
  ####

  app_version <- tryCatch(as.character(utils::packageVersion("qRAT")), error = function(e) "")
  text_or_none <- function(x) if (length(x) == 0) "none" else paste(x, collapse = ", ")
  describe_groups <- function(groups) {
    if (length(groups) == 0) return("none")
    paste(vapply(groups, function(g) paste0(g$name, " = ", paste(g$samples, collapse = " + ")), character(1)), collapse = "; ")
  }
  describe_efficiencies <- function(eff) if (length(eff) == 0) "100 % for all genes" else paste0(names(eff), " ", eff, " %", collapse = ", ")
  describe_filter <- function(rules, excluded) {
    paste(c(
      if (is.null(rules$cq_range)) "Cq range: off" else sprintf("Cq %s to %s", rules$cq_range[1], rules$cq_range[2]),
      if (is.null(rules$max_sd)) "replicate SD: off" else sprintf("replicate SD up to %s", rules$max_sd),
      sprintf("at least %d valid replicate(s) per sample and gene", rules$min_valid),
      sprintf("%d well(s) excluded by hand", length(excluded))
    ), collapse = "; ")
  }
  # wells with a Cq value that the filter removed ("No Cq value" is not a removal)
  removed_count <- function(removed) if (is.null(removed)) 0 else sum(removed$Reason != "No Cq value")
  # groups of replicates that need a look, for the report (columns as in the table of the Replicate Overview)
  flagged_groups <- function(overview) overview_table(overview[overview$Status != "OK", , drop = FALSE])
  describe_statistics <- function(comp_type, single, paired, adjust, test = "limma", matched = FALSE) {
    comparison <- if (identical(comp_type, "Single Comparison")) paste("all samples against", single) else paste("paired:", describe_pairs(paired))
    paste0(test_label(test, matched), "; ", comparison, "; p-value adjustment: ", or_default(adjust, "BH"))
  }
  # result tables with the column names of the app
  dcq_table <- function(x) x %>% rename(dCq = dCt, dCq.sd = dCt.sd, dCq.sem = dCt.sem, RQ = expr, RQ.sd = expr.sd, RQ.sem = expr.sem)
  ddcq_table <- function(x) x %>% rename(ddCq = ddCt, ddCq.sd = ddCt.sd, ddCq.sem = ddCt.sem)
  # what a result plot shows (sfx = id suffix of its settings; q = "dCq" or "ddCq")
  describe_plot <- function(sfx, q) {
    setting <- function(id) input[[paste0(id, sfx)]]
    shown <- or_default(setting("PlotData"), if (q == "dCq") "RQ" else "Fold Change")
    shown <- if (identical(shown, "ddCt")) "ddCq" else shown
    if (identical(setting("PlotType"), "Box Plot")) {
      shown <- paste0(shown, "; box plot of the ", q, " values (median, quartiles, whiskers to the most extreme replicate within 1.5 x IQR) for samples with at least ", box_min_n, " replicates, mean for the others")
    }
    if (!isTRUE(setting("ShowErrorBar"))) return(paste0(shown, "; no error bars"))
    error <- if (identical(setting("error_type"), "sem")) "SEM" else "SD"
    ratio <- shown %in% c("RQ", "Fold Change")
    log_axis <- ratio && !identical(or_default(setting("scale"), "normal"), "normal")
    paste0(shown, "; error bars: ", error,
           if (ratio && (isTRUE(setting("asym_error")) || log_axis)) paste0(" of the ", q, " value, carried over to the ratio (asymmetric)")
           else if (ratio) " of the ratio (symmetric)" else "",
           if (log_axis) paste0("; ", setting("scale"), " axis") else "")
  }
  describe_basis <- function(basis) {
    if (identical(basis, "biological")) {
      "biological replicates: dCq of every biological replicate (target minus the reference of the same sample); SD, SEM and statistics describe the variation between them"
    } else {
      "technical replicates only: SD, SEM and statistics describe the measurement precision of this experiment, not the variation between biological samples"
    }
  }
  # the plot as in the download: in the figure size set for the export (attribute "size", inches)
  export_plot <- function(prepared, input_type) {
    d <- tryCatch(prepared(), error = function(e) NULL)   # a tab without selection is left out of report and ZIP
    if (is.null(d)) return(NULL)
    size <- figure_size(input_type)   # here input_type is the suffix of the export inputs
    p <- safely(render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = input_type,
                                 export_mode = TRUE, points = d$points, box = d$box, plot_width = size[1], plot_height = size[2]))
    if (!is.null(p)) attr(p, "size") <- size
    p
  }

  # content: function returning the arguments of report_page() (title, parameters, tables, plots, app_version)
  #          and csv, the tables that the ZIP download writes with all digits
  report_html <- function(info) do.call(report_page, info[names(info) != "csv"])
  report_handler <- function(name, content) {
    downloadHandler(
      filename = function() paste0("qRAT_report_", name, "_", Sys.Date(), ".html"),
      content = function(file) htmltools::save_html(report_html(content()), file)
    )
  }

  report_single <- function() {
    info <- setData()
    res <- resultDdct()
    validate(need(!is.null(info) && !is.null(res), "No results yet: load data and choose reference gene(s) and a calibrator."))
    stats <- safely(calLimma())
    global <- safely(globalTest())
    list(
      title = "Single Plate Analysis",
      parameters = list(
        "File" = single_file()$name,
        "Samples excluded as controls (NTC/RT-)" = text_or_none(input$NTC_Input),
        "Filtering" = describe_filter(filter_settings(workflow_ids$single), excluded_rows()),
        "Wells removed by the filter" = removed_count(info$badReplicates),
        "Wells without a Cq value" = sum(info$badReplicates$Reason == "No Cq value"),
        "Biological replicate groups" = if (isTRUE(input$groupSamples)) describe_groups(confirmedGrouping()) else "none",
        "Replicates" = describe_basis(res$basis),
        "Primer efficiencies" = describe_efficiencies(efficiencies()),
        "Reference gene(s)" = input$Refs,
        "Calibrator (control)" = input$Mock,
        "Statistics" = describe_statistics(input$compType, input$Comps, paired_single$pairs(), input$adjustMethod, input$statTest, input$matchedSamples),
        "Plot Relative dCq" = describe_plot("", "dCq"),
        "Plot Relative ddCq" = describe_plot("DDCt", "ddCq")
      ),
      # csv: the tables of the ZIP download that keep all digits; the report shows the numbers as the app does
      csv = c(
        list("dCq and relative quantity" = dcq_table(res$absolute), "ddCq and fold change" = ddcq_table(res$relative)),
        if (!is.null(stats)) stats::setNames(list(limma_values(stats)), paste0("Statistics (", attr(stats, "test") %||% "limma", ")")),
        if (!is.null(global$table)) stats::setNames(list(global_values(global$table, global$statistic)), paste0("Global test over all samples (", global$method, ")"))
      ),
      tables = c(
        list("dCq and relative quantity" = dcq_table(display_numbers(res$absolute)), "ddCq and fold change" = ddcq_table(display_numbers(res$relative))),
        if (!is.null(stats)) stats::setNames(list(limma_display(stats)), paste0("Statistics (", attr(stats, "test") %||% "limma", ")")),
        if (!is.null(global$table)) stats::setNames(list(global_display(global$table, global$statistic)), paste0("Global test over all samples (", global$method, ")")),
        list("Wells not used" = info$badReplicates %>% select(Well, Sample, Gene, Cq, Reason),
             "Replicate groups that need a look" = flagged_groups(info$overview))
      ),
      plots = list("Relative dCq" = export_plot(prepared_dCq_data, "dCq"), "Relative ddCq" = export_plot(prepared_ddCq_data, "ddCq")),
      app_version = app_version
    )
  }
  output$download_report <- report_handler("single_plate", report_single)

  report_multi <- function() {
    info <- multiData()
    res <- resultDdctMulti()
    validate(need(!is.null(info) && !is.null(res), "No results yet: load data and choose reference gene(s) and a calibrator."))
    stats <- safely(calLimmaMulti())
    global <- safely(globalTestMulti())
    factors <- if (isTRUE(input$Id027)) safely(extractIPCs())$CalibrationFactors
    list(
      title = "Multiple Plate Analysis",
      parameters = list(
        "Files (plate 1, 2, ...)" = multiPlateUpload()$plate_names %||% multi_files()$name,
        "Samples excluded as controls (NTC/RT-)" = text_or_none(input$NTC_Input_MP),
        "Filtering" = describe_filter(filter_settings(workflow_ids$multi), excluded_rows_MP()),
        "Wells removed by the filter" = removed_count(info$badReplicates),
        "Wells without a Cq value" = sum(info$badReplicates$Reason == "No Cq value"),
        "Inter-plate calibration" = if (isTRUE(input$Id027)) paste("calibrator sample", input$IPC) else "not used",
        "Biological replicate groups" = if (isTRUE(input$groupSamplesMulti)) describe_groups(confirmedGroupingMulti()) else "none",
        "Replicates" = describe_basis(res$basis),
        "Primer efficiencies" = describe_efficiencies(efficienciesMulti()),
        "Reference gene(s)" = input$RefsM,
        "Calibrator (control)" = input$MockM,
        "Statistics" = describe_statistics(input$compTypeM, input$CompsM, paired_multi$pairs(), input$adjustMethodMulti, input$statTestMulti, input$matchedSamplesMulti),
        "Plot Relative dCq" = describe_plot("Multi", "dCq"),
        "Plot Relative ddCq" = describe_plot("DDCtMulti", "ddCq")
      ),
      csv = c(
        list("dCq and relative quantity" = dcq_table(res$multiAbsolute), "ddCq and fold change" = ddcq_table(res$multiRelative)),
        if (!is.null(stats)) stats::setNames(list(limma_values(stats)), paste0("Statistics (", attr(stats, "test") %||% "limma", ")")),
        if (!is.null(global$table)) stats::setNames(list(global_values(global$table, global$statistic)), paste0("Global test over all samples (", global$method, ")")),
        if (!is.null(factors)) list("Inter-plate calibration factors" = calibration_factor_table(factors))
      ),
      tables = c(
        list("dCq and relative quantity" = dcq_table(display_numbers(res$multiAbsolute)), "ddCq and fold change" = ddcq_table(display_numbers(res$multiRelative))),
        if (!is.null(stats)) stats::setNames(list(limma_display(stats)), paste0("Statistics (", attr(stats, "test") %||% "limma", ")")),
        if (!is.null(global$table)) stats::setNames(list(global_display(global$table, global$statistic)), paste0("Global test over all samples (", global$method, ")")),
        if (!is.null(factors)) list("Inter-plate calibration factors" = calibration_factor_table(factors)),
        list("Wells not used" = info$badReplicates %>% select(PlateNumber, Well, Sample, Gene, Cq, Reason) %>% rename(Plate = PlateNumber),
             "Replicate groups that need a look" = flagged_groups(info$overview))
      ),
      plots = list("Relative dCq" = export_plot(prepared_MultiAbs_data, "Multi"), "Relative ddCq" = export_plot(prepared_MultiRel_data, "DDCtMulti")),
      app_version = app_version
    )
  }
  output$download_reportMulti <- report_handler("multi_plate", report_multi)

  # Settings file (JSON): the inputs of the workflow plus manual exclusions, groups and efficiencies.
  #   w:     entry of workflow_ids (ui.R);  sfx: id suffix of save_settings / load_settings / load_settings_start
  #   files: reactive with the files being analysed
  #   state: reactiveVals excluded, grouping, efficiencies; paired = comparison_controller() of the workflow
  # Returns the function that writes the settings file.
  settings_controller <- function(w, sfx, files, state) {
    kinds <- settings_inputs(w)
    workflow <- if (w$multi) "multi" else "single"

    write_settings <- function(file) {
      values <- lapply(stats::setNames(names(kinds), names(kinds)), function(id) {
        v <- input[[id]]
        if (is.null(v)) character(0) else v
      })
      jsonlite::write_json(list(
        app = "qRAT", format = 2, workflow = workflow, saved = format(Sys.time(), "%Y-%m-%d %H:%M"),
        files = as.list(files()$name), inputs = values,
        excluded_rows = as.list(as.integer(state$excluded())),
        grouping = state$grouping(), efficiencies = as.list(state$efficiencies()),
        paired_comparisons = lapply(state$paired$pairs(), as.list)
      ), file, auto_unbox = TRUE, pretty = TRUE, null = "null")
    }
    output[[paste0("save_settings", sfx)]] <- downloadHandler(
      filename = function() paste0("qRAT_settings_", workflow, "_", Sys.Date(), ".json"),
      content = write_settings
    )

    # one notice at a time about loading settings: the next one replaces the one on screen
    settings_note <- paste0("settings_note", sfx)
    load_settings <- function(path) {
      saved <- tryCatch(jsonlite::read_json(path, simplifyVector = FALSE), error = function(e) NULL)
      if (is.null(saved) || !identical(saved$app, "qRAT") || !identical(saved$workflow, workflow)) {
        notify(paste0("This is not a qRAT settings file for the ", workflow, " plate workflow."), type = "error", id = settings_note)
        return()
      }
      if (is.null(files())) {
        notify("Load the data first, then the settings.", type = "warning", id = settings_note)
        return()
      }

      # settings files with the old filter modes are translated to the filter rules:
      # "auto" = both rules without the wells excluded by hand, "manual" = the excluded wells only
      old_mode <- unlist(saved$inputs[[w$old_filter_mode]])
      if (length(old_mode) == 1 && is.null(saved$inputs[[w$use_cq]])) {
        saved$inputs[[w$use_cq]] <- saved$inputs[[w$use_sd]] <- identical(old_mode, "auto")
        saved$inputs[[w$min_reps]] <- "1"
        if (identical(old_mode, "auto")) saved$excluded_rows <- list()
      }

      # 1. state that changes the data: exclusions, groups, efficiencies
      state$excluded(as.numeric(unlist(saved$excluded_rows)))
      groups <- lapply(saved$grouping, function(g) list(name = g$name, samples = as.character(unlist(g$samples))))
      state$grouping(if (length(groups) > 0) groups else NULL)
      state$efficiencies(unlist(saved$efficiencies) %||% numeric(0))
      # the boxes of "Multiple paired Comparisons" (settings files saved before 0.8.1 do not contain them)
      if (!is.null(saved$paired_comparisons)) state$paired$restore(saved$paired_comparisons)

      # 2. inputs: set and remembered, so that choices sent again (e.g. sample names after grouping) keep the saved selection
      values <- saved$inputs[intersect(names(saved$inputs), names(kinds))]
      for (id in names(values)) {
        restored_values[[id]] <<- as.character(unlist(values[[id]]))
        apply_setting(session, id, kinds[[id]], values[[id]])
      }

      same_files <- identical(as.character(unlist(saved$files)), as.character(files()$name))
      notify(
        if (same_files) "Settings loaded." else
          paste0("Settings loaded. They were saved for other file(s) (", paste(unlist(saved$files), collapse = ", "),
                 "): manual exclusions refer to row numbers and may not fit this data."),
        type = if (same_files) "message" else "warning", duration = if (same_files) 5 else 15, id = settings_note
      )
    }
    # two places to load from: at the start, below the import (Raw Data), and next to Save Settings (result tabs)
    lapply(paste0(c("load_settings", "load_settings_start"), sfx), function(id) {
      observeEvent(input[[id]], load_settings(input[[id]]$datapath))
    })

    # new data: the selections of a loaded settings file are dropped
    observeEvent(files(), {
      for (id in names(kinds)) restored_values[[id]] <<- NULL
      state$paired$clear()
    }, priority = 10)

    write_settings
  }
  write_settings_single <- settings_controller(workflow_ids$single, "", single_file,
                      list(excluded = excluded_rows, grouping = confirmedGrouping, efficiencies = efficiencies, paired = paired_single))
  write_settings_multi <- settings_controller(workflow_ids$multi, "Multi", multi_files,
                      list(excluded = excluded_rows_MP, grouping = confirmedGroupingMulti, efficiencies = efficienciesMulti, paired = paired_multi))


  # --- Export of the result plots ---
  # type_suffix = suffix of the export inputs in the sidebar (plot_format_*, plot_w_*, plot_h_*, plot_res_*, plot_preset_*)
  export_number <- function(id, default) { v <- input[[id]]; if (is.null(v) || is.na(v) || v <= 0) default else v }
  save_result_plot <- function(file, d, type_suffix, fmt) {
    size <- figure_size(type_suffix)
    p <- render_qPCR_plot(d$plot_df, d$stats, d$col_val, d$err_col, d$ylab, input_type = type_suffix, export_mode = TRUE,
                          points = d$points, box = d$box, plot_width = size[1], plot_height = size[2])
    # pdf: the pdf device writes the text as text in Helvetica, which journals ask for, but knows no characters
    # beyond Latin-1; names with such characters (a deletion mutant written with a Greek delta) are written by the
    # cairo device, which embeds the font
    titles <- lapply(c("title", "x", "y", "fill", "colour"), function(name) p$labels[[name]])
    names_and_titles <- c(as.character(p$data$Sample), as.character(p$data$Gene), unlist(Filter(is.character, titles)))
    device <- if (fmt == "pdf" && beyond_latin1(names_and_titles) && isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else fmt
    # resolution as in the sidebar (1-12 x 100 dpi, also if the browser sent more), and at most 50 million pixels:
    # a 30 x 30 in figure at 1200 dpi would need several GB of memory on the shared server
    dpi <- 100 * min(max(export_number(paste0("plot_res_", type_suffix), 3), 1), 12)
    dpi <- min(dpi, floor(sqrt(5e7 / (size[1] * size[2]))))
    ggsave(filename = file, plot = p, device = device, units = "in", width = size[1], height = size[2], dpi = dpi)
  }
  # file names of the downloads: qRAT_plot_<dCq|ddCq>[_multi_plate]_<date>
  plot_file_name <- function(type_suffix) {
    paste0("qRAT_plot_", c(dCq = "dCq", ddCq = "ddCq", Multi = "dCq_multi_plate", DDCtMulti = "ddCq_multi_plate")[[type_suffix]])
  }
  create_qPCR_downloadHandler <- function(data_reactive, type_suffix) {
    downloadHandler(
      filename = function() paste0(plot_file_name(type_suffix), "_", Sys.Date(), ".", or_default(input[[paste0("plot_format_", type_suffix)]], "png")),
      content = function(file) {
        req(data_reactive())
        save_result_plot(file, data_reactive(), type_suffix, or_default(input[[paste0("plot_format_", type_suffix)]], "png"))
      }
    )
  }
  # the values behind a plot (see plot_values() in analysis.R)
  plot_data_handler <- function(data_reactive, type_suffix) {
    downloadHandler(
      filename = function() paste0(plot_file_name(type_suffix), "_data_", Sys.Date(), ".csv"),
      content = function(file) {
        req(data_reactive())
        utils::write.csv(plot_values(data_reactive()), file, row.names = FALSE)
      }
    )
  }
  # a journal figure size sets width and height (inches); the list shows the size that is set, "Custom" for any other
  # (width and height typed by hand or loaded from a settings file)
  lapply(c("dCq", "ddCq", "Multi", "DDCtMulti"), function(type_suffix) {
    observeEvent(input[[paste0("plot_preset_", type_suffix)]], {
      size <- figure_sizes[[input[[paste0("plot_preset_", type_suffix)]]]]
      if (is.null(size)) return()
      updateNumericInput(session, paste0("plot_w_", type_suffix), value = round(size[1] / 25.4, 2))
      updateNumericInput(session, paste0("plot_h_", type_suffix), value = round(size[2] / 25.4, 2))
    }, ignoreInit = TRUE)
    observeEvent(list(input[[paste0("plot_w_", type_suffix)]], input[[paste0("plot_h_", type_suffix)]]), {
      set <- c(input[[paste0("plot_w_", type_suffix)]], input[[paste0("plot_h_", type_suffix)]])
      if (length(set) != 2 || anyNA(set)) return()
      match <- names(figure_sizes)[vapply(figure_sizes, function(s) all(abs(round(s / 25.4, 2) - set) < 0.006), logical(1))]
      preset <- if (length(match) > 0) match[1] else ""
      if (!identical(preset, input[[paste0("plot_preset_", type_suffix)]] %||% "")) {
        updateSelectInput(session, paste0("plot_preset_", type_suffix), selected = preset)
      }
    }, ignoreInit = TRUE)
  })

  output$download_plot_dCq      <- create_qPCR_downloadHandler(prepared_dCq_data, "dCq")
  output$download_plot_ddCq     <- create_qPCR_downloadHandler(prepared_ddCq_data, "ddCq")
  output$download_plot_MultiAbs <- create_qPCR_downloadHandler(prepared_MultiAbs_data, "Multi")
  output$download_plot_MultiRel <- create_qPCR_downloadHandler(prepared_MultiRel_data, "DDCtMulti")
  output$download_plot_dCq_data      <- plot_data_handler(prepared_dCq_data, "dCq")
  output$download_plot_ddCq_data     <- plot_data_handler(prepared_ddCq_data, "ddCq")
  output$download_plot_MultiAbs_data <- plot_data_handler(prepared_MultiAbs_data, "Multi")
  output$download_plot_MultiRel_data <- plot_data_handler(prepared_MultiRel_data, "DDCtMulti")

  # --- Everything in one ZIP file: report, settings, tables (csv), both result plots (pdf, png) and their data ---
  #   content:  function returning the report content (see report_single());  settings: writer of the settings file
  #   plots:    list(<file name> = list(data = prepared plot data, suffix = suffix of the export inputs))
  #   extra:    function returning further tables (name = data.frame), e.g. the raw data
  results_bundle <- function(dir, content, settings, plots, extra) {
    file_name <- function(title) gsub("^_|_$", "", gsub("[^a-z0-9]+", "_", tolower(title)))
    info <- content()
    htmltools::save_html(report_html(info), file.path(dir, "report.html"))
    settings(file.path(dir, "settings.json"))
    tables <- c(utils::modifyList(info$tables, info$csv %||% list()), extra())
    for (title in names(tables)) utils::write.csv(tables[[title]], file.path(dir, paste0("table_", file_name(title), ".csv")), row.names = FALSE)
    for (name in names(plots)) {
      d <- tryCatch(plots[[name]]$data(), error = function(e) NULL)   # a tab without selection is left out
      if (is.null(d)) next
      for (fmt in c("pdf", "png")) safely(save_result_plot(file.path(dir, paste0("plot_", name, ".", fmt)), d, plots[[name]]$suffix, fmt))
      utils::write.csv(plot_values(d), file.path(dir, paste0("plot_", name, "_data.csv")), row.names = FALSE)
    }
    list.files(dir, recursive = TRUE)
  }
  bundle_handler <- function(name, ...) {
    downloadHandler(
      filename = function() paste0("qRAT_results_", name, "_", Sys.Date(), ".zip"),
      content = function(file) {
        dir <- tempfile("qRAT_results_")
        dir.create(dir)
        on.exit(unlink(dir, recursive = TRUE), add = TRUE)
        files <- results_bundle(dir, ...)
        zip::zip(file, files = files, root = dir)
      }
    )
  }
  # value of every replicate behind the result tables (biological replicate if samples are grouped)
  replicate_table <- function(res) {
    rbind(data.frame(Scale = "dCq", res$units_abs, stringsAsFactors = FALSE), data.frame(Scale = "ddCq", res$units_rel, stringsAsFactors = FALSE)) %>%
      rename(Replicate = unit, Value = q)
  }
  output$download_all <- bundle_handler(
    "single_plate", report_single, write_settings_single,
    list(dcq = list(data = prepared_dCq_data, suffix = "dCq"), ddcq = list(data = prepared_ddCq_data, suffix = "ddCq")),
    function() list("Raw data" = readSinglePlateData()$data %>% rename(Replicate = rp.num, Cq = Ct), "Replicate values" = replicate_table(resultDdct()))
  )
  output$download_allMulti <- bundle_handler(
    "multi_plate", report_multi, write_settings_multi,
    list(dcq = list(data = prepared_MultiAbs_data, suffix = "Multi"), ddcq = list(data = prepared_MultiRel_data, suffix = "DDCtMulti")),
    function() c(
      list("Raw data" = readMPData()$data %>% rename(Plate = PlateNumber, Replicate = rp.num, Cq = Ct), "Replicate values" = replicate_table(resultDdctMulti())),
      # the table "Full Calibrated Data Table" of the tab Inter-Plate Calibration
      if (isTRUE(input$Id027) && !is.null(calibrated <- safely(interPlateCalibration()))) {
        list("Calibrated data" = calibrated %>% select(PlateNumber, Well, Sample, Gene, Ct, rp.num) %>%
               rename(Plate = PlateNumber, Cq = Ct, Replicate = rp.num))
      }
    )
  )
  
  
  
}
