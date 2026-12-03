#' qRAT - qPCR Relative Expression Analysis Tool
#'
#' All packages the app code uses are imported here; the files in R/ contain no library() calls.
#' Whole packages are imported only where qRAT uses many of their functions and no names collide;
#' everything else is imported function by function, so that loading qRAT prints no
#' "replacing previous import" warnings. ddCt is attached via Depends in DESCRIPTION (its classes).
#' Packages used in a few places only are called with `pkg::` (bsicons, ctrlGene, RColorBrewer, scales,
#' viridisLite, limma in qPCR.R).
#'
#' @rawNamespace import(shiny, except = c(dataTableOutput, renderDataTable))
#' @import bslib
#' @import dplyr
#' @import ggiraph
#' @import ggplot2
#' @importFrom Biobase AnnotatedDataFrame pData
#' @importFrom data.table as.data.table dcast fread rbindlist set setnames
#' @importFrom ddCt ddCtExpression elist
#' @importFrom DT datatable DTOutput formatRound formatStyle JS renderDT styleEqual
#' @importFrom limma makeContrasts
#' @importFrom methods new
#' @importFrom rlang %||%
#' @importFrom scales label_pvalue
#' @importFrom shinyjqui orderInput updateOrderInput
#' @importFrom shinyWidgets radioGroupButtons updateVirtualSelect virtualSelectInput
#' @importFrom tidyr pivot_wider separate unite
#' @importFrom tools file_ext
#' @keywords internal
"_PACKAGE"
