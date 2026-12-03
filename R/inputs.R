#' @name qRAT - qPCR Relative Expression Analysis Tool
#' @title Shared input helpers
#' @author Daniel Flatschacher

## single-choice dropdown: native browser <select>, always has a value and is not clipped by sidebar or modal
qrat_select <- function(inputId, label, choices, selected = NULL, width = NULL) {
  shiny::selectInput(inputId, label, choices = choices, selected = selected, selectize = FALSE, width = width)
}

## multi-choice dropdown with search (virtual-select)
##   dropboxWrapper = "body": the list is attached to the page, not to the scrolling sidebar/modal
##   zIndex:                  above Bootstrap modals (1055)
##   popupDropboxBreakpoint:  "0px" = never switch to the full-screen popup mode of narrow windows
qrat_multiselect <- function(inputId, label, choices = NULL, selected = NULL, search = TRUE,
                             placeholder = "Select...", ...) {
  shinyWidgets::virtualSelectInput(
    inputId, label, choices = choices, selected = selected, multiple = TRUE, search = search,
    placeholder = placeholder, dropboxWrapper = "body", zIndex = 2000, popupDropboxBreakpoint = "0px", ...
  )
}

## value of a single-choice input, or default when it is missing or empty ("" is not covered by %||%)
or_default <- function(x, default) {
  if (is.null(x) || length(x) == 0 || is.na(x[1]) || !nzchar(x[1])) default else x
}

## calibrator/control suggested after an upload: the first sample that is not an inter-plate calibrator
default_control <- function(samples) {
  candidates <- samples[!grepl("^(ipc|inter[ ._-]?plate)", samples, ignore.case = TRUE)]
  if (length(candidates) > 0) candidates[1] else samples[1]
}

## TRUE if the comparison reference of the statistics is to be set to a newly chosen calibrator: as long as both
## were the same sample, so that the significance labels in the ddCq plot refer to the calibrator of that plot
##   mock, comps: calibrator just chosen and current comparison reference
##   last:        calibrator before the change
##   saved_mock, saved_comps: pair of values from a settings file (kept as loaded, also if they differ)
follows_calibrator <- function(mock, comps, last = NULL, saved_mock = NULL, saved_comps = NULL) {
  comps <- or_default(comps, "")
  if (!nzchar(or_default(mock, "")) || identical(comps, mock)) return(FALSE)
  loading <- identical(saved_mock, mock) && identical(saved_comps, comps)
  (identical(comps, last) || !nzchar(comps)) && !loading
}

# File types qRAT reads (lower case, without dot); see upload.R
supported_extensions <- c("csv", "txt", "tsv", "xlsx", "xls", "rdml", "rdm", "xml")
rdml_extensions <- c("rdml", "rdm", "xml")
excel_extensions <- c("xlsx", "xls")
