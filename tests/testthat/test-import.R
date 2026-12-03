# Flexible import: files without a well column, one column per gene, Excel files, pasted data and the
# column assignment by hand. Results are compared with a calculation that uses no qRAT code.

import_dir <- file.path(tempdir(), "qrat_import")
dir.create(import_dir, showWarnings = FALSE)

# 2 samples x 3 genes x 3 replicates, reference gene ACT, as long table (Sample, Gene, rep, Cq)
import_plate <- function() {
  set.seed(4)
  d <- expand.grid(rep = 1:3, Gene = c("ACT", "GOI1", "GOI2"), Sample = c("Ctrl", "Trt"), stringsAsFactors = FALSE)
  d$Cq <- round(c(ACT = 18, GOI1 = 24, GOI2 = 27)[d$Gene] - ifelse(d$Gene != "ACT" & d$Sample == "Trt", 1.5, 0) + rnorm(nrow(d), 0, 0.1), 2)
  d
}
# one row per sample replicate, one column per gene
as_wide <- function(d) {
  w <- reshape(d, idvar = c("Sample", "rep"), timevar = "Gene", direction = "wide")
  names(w) <- sub("^Cq[.]", "", names(w))
  w[, c("Sample", "ACT", "GOI1", "GOI2")]
}
table_lines <- function(d, sep = ",") c(paste(names(d), collapse = sep), apply(d, 1, function(r) paste(trimws(r), collapse = sep)))
write_lines <- function(name, lines) { f <- file.path(import_dir, name); writeLines(lines, f); f }

true_fold_change <- function(d) {
  m <- tapply(d$Cq, list(d$Sample, d$Gene), mean)
  dcq <- m - m[, "ACT"]
  2^-(sweep(dcq, 2, dcq["Ctrl", ]))
}
expect_true_fold_change <- function(got, d) {
  truth <- true_fold_change(d)
  expect_equal(nrow(got), 4)   # 2 samples x 2 target genes
  for (i in seq_len(nrow(got))) expect_equal(got$FC[i], truth[as.character(got$Sample[i]), as.character(got$Gene[i])], tolerance = 1e-9)
}
# fold change table of the app; `after_upload` runs in the server after the file was set (e.g. to assign columns)
import_fold_change <- function(set_file, after_upload = function(session) NULL) {
  result <- NULL
  quietly(testServer(server, {
    session$setInputs(Sep = "auto", useCqRange = FALSE, useRepSD = FALSE, maxCt = c(5, 35), repDev = 0.3, NTC_Input = NULL, groupSamples = FALSE,
                      compType = "Single Comparison", adjustMethod = "BH")
    set_file(session)
    after_upload(session)
    session$setInputs(Refs = "ACT", Mock = "Ctrl", Comps = "Ctrl")
    result <<- resultDdct()$relative
  }))
  result
}

# A minimal .xlsx file (text as inline strings, numbers as numbers) without a spreadsheet package.
#   sheets: named list of character matrices; cells that look like numbers are written as numbers
write_test_xlsx <- function(name, sheets) {
  root <- file.path(import_dir, paste0(name, "_parts"))
  unlink(root, recursive = TRUE)
  dir.create(file.path(root, "_rels"), recursive = TRUE)
  dir.create(file.path(root, "xl", "_rels"), recursive = TRUE)
  dir.create(file.path(root, "xl", "worksheets"), recursive = TRUE)
  ns <- "http://schemas.openxmlformats.org/"
  n <- seq_along(sheets)
  writeLines(c('<?xml version="1.0" encoding="UTF-8"?>',
               paste0('<Types xmlns="', ns, 'package/2006/content-types">'),
               '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>',
               '<Default Extension="xml" ContentType="application/xml"/>',
               '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>',
               sprintf('<Override PartName="/xl/worksheets/sheet%d.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>', n),
               '</Types>'), file.path(root, "[Content_Types].xml"))
  writeLines(c(paste0('<Relationships xmlns="', ns, 'package/2006/relationships">'),
               paste0('<Relationship Id="rId1" Type="', ns, 'officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'),
               '</Relationships>'), file.path(root, "_rels", ".rels"))
  writeLines(c(paste0('<workbook xmlns="', ns, 'spreadsheetml/2006/main" xmlns:r="', ns, 'officeDocument/2006/relationships"><sheets>'),
               sprintf('<sheet name="%s" sheetId="%d" r:id="rId%d"/>', names(sheets), n, n),
               '</sheets></workbook>'), file.path(root, "xl", "workbook.xml"))
  writeLines(c(paste0('<Relationships xmlns="', ns, 'package/2006/relationships">'),
               sprintf(paste0('<Relationship Id="rId%d" Type="', ns, 'officeDocument/2006/relationships/worksheet" Target="worksheets/sheet%d.xml"/>'), n, n),
               '</Relationships>'), file.path(root, "xl", "_rels", "workbook.xml.rels"))
  for (k in n) {
    m <- sheets[[k]]
    rows <- vapply(seq_len(nrow(m)), function(i) {
      cells <- vapply(seq_len(ncol(m)), function(j) {
        v <- m[i, j]
        if (is.na(v) || v == "") return("")
        ref <- paste0(LETTERS[j], i)
        if (grepl("^-?[0-9]+([.][0-9]+)?$", v)) sprintf('<c r="%s"><v>%s</v></c>', ref, v)
        else sprintf('<c r="%s" t="inlineStr"><is><t>%s</t></is></c>', ref, v)
      }, character(1))
      sprintf('<row r="%d">%s</row>', i, paste(cells, collapse = ""))
    }, character(1))
    writeLines(c(paste0('<worksheet xmlns="', ns, 'spreadsheetml/2006/main"><sheetData>'), rows, '</sheetData></worksheet>'),
               file.path(root, "xl", "worksheets", sprintf("sheet%d.xml", k)))
  }
  out <- file.path(import_dir, name)
  unlink(out)
  zip::zip(out, files = list.files(root, recursive = TRUE, all.files = TRUE), root = root)
  out
}
as_cells <- function(d) { m <- rbind(names(d), as.matrix(d)); m[] <- trimws(m); unname(m) }

# A worksheet in the record format of Excel 2, written the way the Excel export of qPCRsoft does it: a BOF
# record, one record per filled cell (text or number) and an EOF record.
#   m: character matrix; cells that look like numbers are written as numbers
write_test_biff2 <- function(name, m) {
  u16 <- function(x) as.raw(c(x %% 256, x %/% 256))
  record <- function(id, content) c(u16(id), u16(length(content)), content)
  cells <- lapply(seq_len(nrow(m)), function(i) lapply(seq_len(ncol(m)), function(j) {
    v <- m[i, j]
    if (is.na(v) || v == "") return(raw(0))
    position <- c(u16(i - 1), u16(j - 1), as.raw(c(0, 0, 0)))
    if (grepl("^-?[0-9]+([.][0-9]+)?$", v)) return(record(3, c(position, writeBin(as.numeric(v), raw(), size = 8, endian = "little"))))
    chars <- iconv(v, "UTF-8", "windows-1252", toRaw = TRUE)[[1]]
    record(4, c(position, as.raw(length(chars)), chars))
  }))
  out <- file.path(import_dir, name)
  writeBin(c(record(0x0809, as.raw(c(1, 0, 0x10, 0, 1, 0, 0, 0))), do.call(c, unlist(cells, recursive = FALSE)), record(0x000A, raw(0))), out)
  out
}


test_that("a file without a well column is analysed; the wells follow the row order", {
  d <- import_plate()
  f <- write_lines("no_well.csv", table_lines(d[, c("Sample", "Gene", "Cq")]))
  rd <- read_plate_file(f)
  expect_null(rd$error)
  expect_false(rd$wells_known)
  expect_equal(rd$data$Well[c(1, 2, 13, 18)], c("A1", "A2", "B1", "B6"))
  expect_match(import_summary("no_well.csv", rd), "18 wells, 2 samples, 3 genes.*No well column")
  expect_true_fold_change(import_fold_change(function(session) session$setInputs(dtfile = upload(f))), d)

  expect_equal(synthetic_wells(97)[c(24, 25, 97)], c("A24", "B1", "E1"))        # 384-well layout
  expect_equal(length(unique(synthetic_wells(1000))), 1000)
  expect_true(all(grepl("^[A-Z][0-9]+$", synthetic_wells(1000))))
})

test_that("one row per sample with one column per gene is recognised and read after confirmation", {
  d <- import_plate()
  f <- write_lines("wide.csv", table_lines(as_wide(d)))
  rd <- read_plate_file(f)
  expect_null(rd$data)
  expect_equal(rd$missing, c("Gene", "Ct"))
  expect_true(rd$wide_candidate)

  long <- read_plate_file(f, mapping = list(cols = c(Well = NA, Sample = "Sample", Gene = NA, Ct = NA), wide = TRUE))$data
  expect_equal(nrow(long), 18)
  expect_setequal(unique(long$Gene), c("ACT", "GOI1", "GOI2"))
  expect_equal(sum(long$Sample == "Trt" & long$Gene == "GOI2"), 3)

  got <- import_fold_change(function(session) session$setInputs(dtfile = upload(f)),
                            function(session) session$setInputs(map_single_layout = "wide", map_single_Sample = "Sample", map_single_apply = 1))
  expect_true_fold_change(got, d)

  # a sample column with an unknown name is suggested if it is the only column with text
  w <- as_wide(d); names(w)[1] <- "Probe"
  rd <- read_plate_file(write_lines("wide_unknown.csv", table_lines(w)))
  expect_true(rd$wide_candidate)
  expect_equal(rd$guess[["Sample"]], "Probe")

  # empty cells are missing wells; text such as "Undetermined" stays a well without a Cq value
  w <- as_wide(d); w$GOI1[2] <- ""; w$GOI2[5] <- "Undetermined"
  long <- read_plate_file(write_lines("wide_gaps.csv", table_lines(w)), mapping = list(cols = c(Well = NA, Sample = "Sample", Gene = NA, Ct = NA), wide = TRUE))$data
  expect_equal(nrow(long), 17)
  expect_equal(sum(long$Ct == "Undetermined"), 1)
})

test_that("columns with unknown names are assigned by hand", {
  d <- import_plate()
  odd <- data.frame(Probe = d$Sample, Primer = d$Gene, Zyklus = d$Cq, Kommentar = "x")
  f <- write_lines("unknown_names.csv", table_lines(odd, ";"))
  rd <- read_plate_file(f)
  expect_null(rd$data)
  expect_equal(rd$missing, c("Sample", "Gene", "Ct"))
  expect_equal(names(rd$raw), c("Probe", "Primer", "Zyklus", "Kommentar"))

  got <- import_fold_change(function(session) session$setInputs(dtfile = upload(f)), function(session) {
    session$setInputs(map_single_layout = "long", map_single_Sample = "Probe", map_single_Gene = "Primer", map_single_Ct = "Zyklus",
                      map_single_Well = "", map_single_apply = 1)
  })
  expect_true_fold_change(got, d)

  # an incomplete or doubled choice is refused with a message
  expect_match(chosen_mapping(list(m_layout = "long", m_Sample = "Probe", m_Gene = "", m_Ct = "Zyklus"), "m"), "choose a column")
  expect_match(chosen_mapping(list(m_layout = "long", m_Sample = "Probe", m_Gene = "Probe", m_Ct = "Zyklus"), "m"), "only once")
  # a new file starts without the assignment of the previous one
  quietly(testServer(server, {
    session$setInputs(Sep = "auto", useCqRange = FALSE, useRepSD = FALSE, NTC_Input = NULL, groupSamples = FALSE)
    session$setInputs(dtfile = upload(f))
    session$setInputs(map_single_layout = "long", map_single_Sample = "Probe", map_single_Gene = "Primer", map_single_Ct = "Zyklus", map_single_Well = "", map_single_apply = 1)
    expect_equal(nrow(readSinglePlateData()$data), 18)
    expect_false(is.null(single_mapping()))
    session$setInputs(dtfile = upload(write_lines("standard.csv", table_lines(d[1:6, c("Sample", "Gene", "Cq")]))))
    expect_null(single_mapping())
    expect_equal(nrow(readSinglePlateData()$data), 6)
  }))
})

test_that("Excel files are read: header below run information, the sheet with the data, long decimals", {
  skip_if_not_installed("readxl")
  skip_if_not_installed("zip")
  d <- import_plate()
  d$Well <- synthetic_wells(nrow(d))
  results <- rbind(c("Experiment", "demo", "", ""), c("", "", "", ""), as_cells(d[, c("Well", "Sample", "Gene", "Cq")]))
  results[4, 4] <- "18.129999999999999"   # the way Excel stores 18.13
  d$Cq[1] <- 18.13
  f <- write_test_xlsx("export.xlsx", list(Info = matrix(c("Run", "Operator", "12", "x"), 2), Results = results))

  rd <- read_plate_file(f)
  expect_null(rd$error)
  expect_equal(rd$sheet, "Results")
  expect_equal(nrow(rd$data), 18)
  expect_equal(rd$data$Well[1:2], c("A1", "A2"))
  expect_equal(as.character(rd$data$Ct[1]), "18.13")
  expect_match(import_summary("export.xlsx", rd), "Sheet \"Results\" was used")
  expect_true_fold_change(import_fold_change(function(session) session$setInputs(dtfile = upload(f))), d)

  # a single sheet with one column per gene
  wide <- write_test_xlsx("wide.xlsx", list(Sheet1 = as_cells(as_wide(import_plate()))))
  rd <- read_plate_file(wide)
  expect_true(rd$wide_candidate)
  expect_null(rd$sheet)
  expect_equal(read_plate_file(write_test_xlsx("empty.xlsx", list(Sheet1 = matrix("", 1, 1))))$error, "The file is empty.")

  # a text export that Excel did not split: every line in one cell of column A
  lines <- table_lines(d[, c("Well", "Sample", "Gene", "Cq")])
  one_column <- write_test_xlsx("one_column.xlsx", list(Sheet1 = matrix(c("Run 12", lines), ncol = 1)))
  rd <- read_plate_file(one_column)
  expect_null(rd$error)
  expect_equal(nrow(rd$data), 18)
  expect_equal(rd$data$Sample[c(1, 18)], c("Ctrl", "Trt"))
  expect_equal(as.numeric(rd$data$Ct), d$Cq)
  # a single column of plain text is not a table
  notes <- write_test_xlsx("notes.xlsx", list(Sheet1 = matrix(c("my notes", "second line"), ncol = 1)))
  expect_equal(read_plate_file(notes)$error, "The file is empty.")
})

test_that("the Excel export of qPCRsoft is read: record format of Excel 2, run information above the table", {
  d <- import_plate()
  d$Well <- synthetic_wells(nrow(d))
  table <- as_cells(data.frame(Well = d$Well, `Sample name` = d$Sample, `Sample type` = "Unknown", Dye = "FAM", Gene = d$Gene, Ct = d$Cq,
                               check.names = FALSE))
  info <- rbind(c("Title:", ""), c("Device:", "qTOWER³/G"), c("Heated Lid:", "100°C"), c("TC Protocol:", "steps"), c("", "1"), c("", ""))
  m <- rbind(cbind(info, matrix("", nrow(info), 4)), table)
  f <- write_test_biff2("qpcrsoft.xls", m)

  cells <- read_biff2_cells(f)
  expect_equal(dim(cells), dim(m))
  expect_equal(cells[1:7, ], m[1:7, ])                         # run information and column header; text in the Windows code page
  expect_equal(cells[-(1:7), 1:5], m[-(1:7), 1:5])
  expect_equal(as.numeric(cells[-(1:7), 6]), d$Cq)
  rd <- read_plate_file(f)
  expect_null(rd$error)
  expect_equal(nrow(rd$data), 18)
  expect_equal(rd$guess[["Sample"]], "Sample name")
  expect_equal(rd$data$Well, d$Well)
  expect_equal(as.numeric(rd$data$Ct), d$Cq)
  expect_true_fold_change(import_fold_change(function(session) session$setInputs(dtfile = upload(f))), d)

  # other content with the file name of an Excel file is refused
  junk <- file.path(import_dir, "junk.xls")
  writeBin(as.raw(c(9, 8, 8, 0, 1, 2, 3, 4, 5)), junk)
  expect_null(read_biff2_cells(junk))
  expect_equal(read_plate_file(junk)$error, "The Excel file could not be opened.")
  expect_null(read_biff2_cells(write_lines("text.xls", "Well,Sample,Gene,Cq")))
})

test_that("a table with separate columns for the gene of interest and the reference gene is read (analysis table of qPCRsoft)", {
  d <- import_plate()
  d$Well <- synthetic_wells(nrow(d))
  ref <- d$Gene == "ACT"
  paired <- data.frame(Well = d$Well, `Sample name` = d$Sample, `Sample type` = "Unknown", GOI = ifelse(ref, "", d$Gene),
                       `Reference gene` = ifelse(ref, d$Gene, ""), `Ct GOI` = ifelse(ref, "", d$Cq), `Ct Ref. gene` = ifelse(ref, d$Cq, ""),
                       `Mean Ct GOI` = "20", check.names = FALSE, stringsAsFactors = FALSE)
  paired <- rbind(paired, list("H12", "", "Empty", "", "", "", "", ""))
  f <- write_lines("ddct_table.csv", c("Title:;demo", "Colors+Dyes:;Pos;Dye", "", table_lines(paired, ";")))

  rd <- read_plate_file(f)
  expect_null(rd$error)
  expect_equal(nrow(rd$data), 18)                               # the empty well is left out
  expect_equal(rd$data$Well, d$Well)
  expect_equal(rd$data$Gene, d$Gene)
  expect_equal(as.numeric(rd$data$Ct), d$Cq)
  expect_match(import_summary("ddct_table.csv", rd), "separate columns")
  expect_true_fold_change(import_fold_change(function(session) session$setInputs(dtfile = upload(f))), d)

  # a well measured for both genes gives two rows; other tables are left as they are
  both <- data.table::data.table(Well = c("A1", "A2"), Sample = "s", GOI = c("g", "g"), `Reference gene` = c("r", ""),
                                 `Ct GOI` = c("25", "25.2"), `Ct Ref. gene` = c("18", ""))
  out <- unpair_gene_columns(both)
  expect_equal(out$Well, c("A1", "A1", "A2"))
  expect_equal(out$Gene, c("g", "r", "g"))
  expect_equal(out$Ct, c("25", "18", "25.2"))
  expect_equal(names(both), c("Well", "Sample", "GOI", "Reference gene", "Ct GOI", "Ct Ref. gene"))   # the table read from the file is not changed
  expect_null(unpair_gene_columns(data.table::as.data.table(d)))
})

test_that("a text file saved by Excel is read completely: later rows without their empty cells at the end", {
  d <- import_plate()
  d$Well <- synthetic_wells(nrow(d))
  d$Sample <- paste("Sample", d$Sample)                          # blanks in the names must not be taken for the separator
  excel_lines <- function(sep) {
    rows <- apply(d[, c("Well", "Sample", "Gene", "Cq")], 1, function(r) paste(trimws(r), collapse = sep))
    complete <- seq_along(rows) <= 5                             # Excel keeps the empty cells only in the first rows
    c(paste(c("Run", "demo", "", "", "", ""), collapse = sep),
      paste(c("Well", "Sample Name", "Target Name", "CT", "Comment", "Flag"), collapse = sep),
      paste0(rows, ifelse(complete, paste0(sep, sep), "")),
      "", paste(c("Summary", "not part of the table"), collapse = sep))
  }
  for (sep in c("\t", ",", ";")) {
    rd <- read_plate_file(write_lines("excel_saved.txt", excel_lines(sep)))
    expect_null(rd$error)
    expect_equal(nrow(rd$data), 18)
    expect_equal(rd$data$Well, d$Well)
    expect_equal(rd$data$Sample, d$Sample)
    expect_equal(as.numeric(rd$data$Ct), d$Cq)
  }

  # the same file with the line ends of old Mac programs (carriage return only)
  mac <- file.path(import_dir, "excel_mac.txt")
  writeBin(charToRaw(paste0(paste(excel_lines("\t"), collapse = "\r"), "\r")), mac)
  rd <- read_plate_file(mac)
  expect_equal(nrow(rd$data), 18)
  expect_equal(as.numeric(rd$data$Ct), d$Cq)

  expect_equal(header_separator("Well;Sample Name;Target Name;CT"), ";")
  expect_equal(header_separator("Include\tColor\tPos\tName\tCp"), "\t")
  expect_equal(header_separator("A1,Sample 1,ACT,20.1"), "auto")

  # a table without a gene column (LightCycler 480, one gene per file) is shown completely for the column assignment
  lc <- c("Experiment: demo  Selected Filter: SYBR Green\t\t\t\t", "Include\tColor\tPos\tName\tCp",
          paste0("True\t255\t", d$Well, "\t", d$Sample, "\t", d$Cq, ifelse(seq_len(nrow(d)) <= 5, "\t", "")))
  rd <- read_plate_file(write_lines("lightcycler.txt", sub("\tCp$", "\tCp\tStatus", lc)))
  expect_null(rd$data)
  expect_equal(rd$missing, "Gene")
  expect_equal(nrow(rd$raw), 18)
  expect_equal(rd$guess[["Well"]], "Pos")
})

test_that("layouts built after real exports: QuantStudio with plate setup before the results, StepOne, Bio-Rad CFX", {
  d <- import_plate()
  d$Well <- synthetic_wells(nrow(d))

  # QuantStudio / ViiA 7 text export: run information, the plate setup of all wells, then the results and a trailer
  setup <- sprintf("%d\tA%d\tS%d\t\"RGB(176,23,31)\"\tT1\tUNKNOWN\tSYBR\tNone", 1:150, 1:150, 1:150)
  results <- paste(seq_len(nrow(d)), d$Well, "false", d$Sample, d$Gene, "UNKNOWN", "SYBR", "None", d$Cq, "20.000", sep = "\t")
  qs <- c("* Block Type = 384-Well Block", "* Experiment Type = Comparative Cт (ΔΔCт)", "* Instrument Type = ViiA 7", "",
          "[Sample Setup]", "Well\tWell Position\tSample Name\tSample Color\tTarget Name\tTask\tReporter\tQuencher", setup, "",
          "[Results]", "Well\tWell Position\tOmit\tSample Name\tTarget Name\tTask\tReporter\tQuencher\tCT\tCt Mean", results, "",
          "Analysis Type = Singleplex", "Endogenous Control = ACT")
  f <- write_lines("quantstudio.txt", enc2utf8(qs))
  rd <- read_plate_file(f)
  expect_null(rd$error)
  expect_equal(nrow(rd$data), 18)                                # the results, not the 150 rows of the plate setup
  expect_equal(rd$data$Well, d$Well)                             # "Well Position", not the running number
  expect_equal(as.numeric(rd$data$Ct), d$Cq)
  expect_true_fold_change(import_fold_change(function(session) session$setInputs(dtfile = upload(f))), d)

  # StepOne / 7500: the t of "Ct" is a Cyrillic letter
  stepone <- c("Experiment Name\tdemo", "", "Well\tSample Name\tTarget Name\tTask\tReporter\tQuencher\tCт\tCт Mean",
               paste(d$Well, d$Sample, d$Gene, "UNKNOWN", "SYBR", "None", d$Cq, "20", sep = "\t"))
  rd <- read_plate_file(write_lines("stepone.txt", enc2utf8(stepone)))
  expect_equal(rd$guess[["Ct"]], "Cт")
  expect_equal(nrow(rd$data), 18)
  expect_equal(as.numeric(rd$data$Ct), d$Cq)
  expect_equal(column_key(c(" Cт ", "\"Sample Name\"", "CТ")), c("ct", "sample name", "ct"))

  # Bio-Rad CFX: empty first column, wells as A01, NaN for a well without Cq
  cfx <- c(",Well,Fluor,Target,Content,Sample,Biological Set Name,Cq,Cq Mean,Cq Std. Dev",
           paste0(",", sub("^([A-Z])([0-9])$", "\\10\\2", d$Well), ",SYBR,", d$Gene, ",Unkn-01,", d$Sample, ",,", d$Cq, ",20.1,0.05"),
           ",H11,SYBR,GOI1,Unkn-02,Ctrl,,NaN,0,0", ",H12,SYBR,ACT,NTC-01,,,NaN,0,0")
  f <- write_lines("cfx.csv", cfx)
  rd <- read_plate_file(f)
  expect_equal(nrow(rd$data), 20)
  expect_equal(rd$data$Well[1:2], c("A01", "A02"))
  expect_equal(sum(is.na(as_number(rd$data$Ct))), 2)
  expect_true_fold_change(import_fold_change(function(session) session$setInputs(dtfile = upload(f))), d)   # NaN is a well without value
})

test_that("files without a gene column: one gene per file, named in the column assignment (LightCycler 480)", {
  d <- import_plate()
  d$Well <- synthetic_wells(nrow(d))
  # text export of a LightCycler 480: title line, no gene column, one file per gene; the last well is empty
  lc_file <- function(gene) {
    x <- d[d$Gene == gene, ]
    write_lines(paste0(gene, ".txt"), c("Experiment: demo  Selected Filter: SYBR Green (483-533)",
                                        "Include\tColor\tPos\tName\tCp\tConcentration\tStandard\tStatus",
                                        paste("True", "255", x$Well, x$Sample, x$Cq, "", "0", "", sep = "\t"), "True\t65280\tH12\t\t\t\t0\t"))
  }
  f <- lc_file("ACT")
  rd <- read_plate_file(f)
  expect_null(rd$data)
  expect_equal(rd$missing, "Gene")
  named <- read_plate_file(f, mapping = list(cols = c(Well = "Pos", Sample = "Name", Gene = NA, Ct = "Cp"), wide = FALSE, gene = "ACT"))
  expect_equal(named$data$Gene, c(rep("ACT", 6), ""))            # the well without a sample name stays an empty well
  expect_equal(named$data$Well[1:2], c("A1", "A2"))
  expect_equal(as.numeric(named$data$Ct[1:6]), d$Cq[d$Gene == "ACT"])
  expect_match(import_summary("ACT.txt", named), "all wells were read as gene \"ACT\"", fixed = TRUE)
  expect_equal(one_gene_note(c("ACT", "GOI1")), "No gene column: the wells of each file were read as one gene (ACT, GOI1).")
  expect_null(one_gene_note(NULL))

  # the dialog suggests "no gene column" and has one name field per file, named after the file
  html <- as.character(column_mapping_dialog("map_multi", "ACT.txt", rd, files = c("ACT.txt", "GOI1.txt")))
  expect_match(html, paste0('<option value="', one_gene_choice, '" selected>No gene column: one gene per file</option>'), fixed = TRUE)
  expect_match(html, 'id="map_multi_GeneName_2"[^>]*value="GOI1"')
  expect_match(html, "found no column with gene names", fixed = TRUE)
  # opened again, the fields show the names that were entered
  again <- as.character(column_mapping_dialog("map_multi", "ACT.txt", rd, forced = FALSE, files = c("ACT.txt", "GOI1.txt"), genes = c("actin", "sidA")))
  expect_match(again, 'id="map_multi_GeneName_2"[^>]*value="sidA"')
  expect_false(grepl("GeneName_2", as.character(column_mapping_dialog("map_single", "ACT.txt", rd)), fixed = TRUE))

  input <- list(m_layout = "long", m_Sample = "Name", m_Gene = one_gene_choice, m_Ct = "Cp", m_Well = "Pos",
                m_GeneName_1 = " ACT ", m_GeneName_2 = "GOI1", m_GeneName_3 = "")
  expect_equal(chosen_mapping(input, "m")$gene, "ACT")
  expect_equal(chosen_mapping(input, "m", 2)$gene, c("ACT", "GOI1"))
  expect_true(is.na(chosen_mapping(input, "m", 2)$cols[["Gene"]]))
  expect_match(chosen_mapping(input, "m", 3), "for every file")
  expect_null(chosen_mapping(utils::modifyList(input, list(m_Gene = "Color")), "m")$gene)
  expect_equal(mapping_for_file(list(gene = c("a", "b")), 2)$gene, "b")
  expect_null(mapping_for_file(NULL, 2))

  # Single Plate: the file is read with the name entered
  quietly(testServer(server, {
    session$setInputs(Sep = "auto", useCqRange = FALSE, useRepSD = FALSE, NTC_Input = NULL, groupSamples = FALSE)
    session$setInputs(dtfile = upload(f))
    expect_null(readSinglePlateData())
    session$setInputs(map_single_layout = "long", map_single_Sample = "Name", map_single_Gene = one_gene_choice, map_single_Ct = "Cp",
                      map_single_Well = "Pos", map_single_GeneName_1 = "actin", map_single_apply = 1)
    read <- readSinglePlateData()$data
    expect_equal(unique(read$Gene[nzchar(read$Sample)]), "actin")
    expect_equal(sum(nzchar(read$Sample)), 6)
  }))

  # Multiple Plates: the files of three genes give the fold changes of the plate
  files <- vapply(c("ACT", "GOI1", "GOI2"), lc_file, character(1))
  result <- NULL
  quietly(testServer(server, {
    session$setInputs(SepM = "auto", useCqRangeMP = FALSE, useRepSDMP = FALSE, NTC_Input_MP = NULL, groupSamplesMulti = FALSE, Id027 = FALSE,
                      compTypeM = "Single Comparison", limma_inputMulti = "dCq", adjustMethodMulti = "BH")
    session$setInputs(plates = upload(unname(files)))
    expect_length(multiPlateUpload()$filelist, 0)
    session$setInputs(map_multi_layout = "long", map_multi_Sample = "Name", map_multi_Gene = one_gene_choice, map_multi_Ct = "Cp", map_multi_Well = "Pos",
                      map_multi_GeneName_1 = "ACT", map_multi_GeneName_2 = "GOI1", map_multi_GeneName_3 = "GOI2", map_multi_apply = 1)
    expect_length(multiPlateUpload()$filelist, 3)
    read <- readMPData()$data
    expect_equal(as.character(read$Gene[nzchar(read$Sample)]), d$Gene[order(match(d$Gene, c("ACT", "GOI1", "GOI2")))])
    session$setInputs(RefsM = "ACT", MockM = "Ctrl", CompsM = "Ctrl")
    result <<- resultDdctMulti()$multiRelative
  }))
  expect_true_fold_change(result, d)
})

test_that("RDML: a generated key as id is replaced by the description, the table of a file ends at the next section", {
  rdml <- c('<rdml version="1.1" xmlns="http://www.rdml.org">',
            '<sample id="9c93d5da-1797-44c1-b46c-05d501af4e22"><description>Sample 39</description><type>unkn</type></sample>',
            '<sample id="4b691c97-a0cc-4948-8e9c-cacad929b502"><description/><type>ntc</type></sample>',
            '<sample id="plain name"><description>not used</description><type>unkn</type></sample>',
            '<target id="FAM@30116ec1-44f6-4c9c-9c69-5d6f00226d4e"><description>ACT</description><type>ref</type></target>',
            '<target id="Hex@69b0b5cd-591c-4012-a995-7a8b53861548"><type>toi</type></target>',
            '<experiment id="e"><run id="r"><pcrFormat><rows>8</rows><columns>12</columns></pcrFormat>',
            '<react id="1"><sample id="9c93d5da-1797-44c1-b46c-05d501af4e22"/><data><tar id="FAM@30116ec1-44f6-4c9c-9c69-5d6f00226d4e"/><cq>20.5</cq></data></react>',
            '<react id="2"><sample id="4b691c97-a0cc-4948-8e9c-cacad929b502"/><data><tar id="Hex@69b0b5cd-591c-4012-a995-7a8b53861548"/><cq>-1</cq></data></react>',
            '<react id="3"><sample id="plain name"/><data><tar id="FAM@30116ec1-44f6-4c9c-9c69-5d6f00226d4e"/><cq>21</cq></data></react>',
            '</run></experiment></rdml>')
  rd <- read_plate_file(write_lines("keys.xml", rdml))
  expect_null(rd$error)
  expect_equal(rd$data$Sample, c("Sample 39", "4b691c97-a0cc-4948-8e9c-cacad929b502", "plain name"))   # no description: the id stays
  expect_equal(rd$data$Gene, c("ACT", "Hex@69b0b5cd-591c-4012-a995-7a8b53861548", "ACT"))

  # QuantStudio: sections that follow each other without an empty line
  d <- import_plate()
  d$Well <- synthetic_wells(nrow(d))
  qs <- c("* Instrument Type = ViiA 7", "", "[Multicomponent Data]", "Well\tWell Position\tCycle\tROX\tSYBR",
          "[Results]", "Well\tWell Position\tOmit\tSample Name\tTarget Name\tCT",
          paste(seq_len(nrow(d)), d$Well, "false", d$Sample, d$Gene, d$Cq, sep = "\t"),
          "[Melt Curve Raw Data]", "Well\tWell Position\tReading\tTemperature\tFluorescence\tDerivative", "1\tA1\t1\t60.0\t1.5\t0.1")
  rd <- read_plate_file(write_lines("sections.txt", qs))
  expect_equal(nrow(rd$data), 18)
  expect_equal(rd$data$Well, d$Well)
  expect_equal(as.numeric(rd$data$Ct), d$Cq)
})

test_that("pasted data is read like an uploaded file", {
  d <- import_plate()
  text <- paste(table_lines(d[, c("Sample", "Gene", "Cq")], "\t"), collapse = "\n")
  got <- import_fold_change(function(session) session$setInputs(paste_text = text, paste_apply = 1))
  expect_true_fold_change(got, d)
})

test_that("several plates share one column assignment", {
  d <- import_plate()
  odd <- data.frame(Probe = d$Sample, Primer = d$Gene, Zyklus = d$Cq)
  f1 <- write_lines("p1.csv", table_lines(odd[odd$Probe == "Ctrl", ]))
  f2 <- write_lines("p2.csv", table_lines(odd[odd$Probe == "Trt", ]))
  quietly(testServer(server, {
    session$setInputs(SepM = "auto", useCqRangeMP = FALSE, useRepSDMP = FALSE, NTC_Input_MP = NULL, groupSamplesMulti = FALSE, Id027 = FALSE)
    session$setInputs(plates = upload(c(f1, f2)))
    expect_length(multiPlateUpload()$filelist, 0)
    session$setInputs(map_multi_layout = "long", map_multi_Sample = "Probe", map_multi_Gene = "Primer", map_multi_Ct = "Zyklus", map_multi_Well = "", map_multi_apply = 1)
    expect_length(multiPlateUpload()$filelist, 2)
    expect_equal(nrow(readMPData()$data), 18)
    expect_setequal(unique(readMPData()$data$PlateNumber), 1:2)
  }))
})

test_that("removed wells carry the reason", {
  d <- import_plate()
  d$Cq[1] <- 37.5          # outside the Cq range
  d$Cq[4] <- d$Cq[4] + 3   # far from the other two replicates
  f <- write_lines("reasons.csv", table_lines(d[, c("Sample", "Gene", "Cq")]))
  quietly(testServer(server, {
    session$setInputs(Sep = "auto", useCqRange = TRUE, useRepSD = TRUE, maxCt = c(5, 35), repDev = 0.3, NTC_Input = NULL, groupSamples = FALSE)
    session$setInputs(dtfile = upload(f))
    bad <- setData()$badReplicates
    expect_equal(nrow(bad), 2)
    expect_equal(bad$Reason[order(bad$Cq)], c("Replicate variability", "Cq outside 5-35"))
    session$setInputs(useCqRange = FALSE, useRepSD = FALSE)
    expect_equal(nrow(setData()$badReplicates), 0)
  }))
})

test_that("the header row is found below run information, also without a well column", {
  expect_equal(header_offset(c("Run 12", "", "Sample;Target;Cq", "a;g;20")), 2)
  expect_equal(header_offset(c("Well,Sample Name,Target Name,CT", "A1,a,g,20")), 0)
  expect_equal(header_offset(c("some text", "more text")), 0)
  # no Cq column with a known name: the row that names well and sample is the header, not the run information
  expect_equal(header_offset(c("Title:;x", "Colors+Dyes:;Pos;Dye", "Well;Sample name;GOI;Ct GOI", "A1;a;g;20")), 2)
  expect_equal(unname(guess_columns(c("Well", "Well Position", "Sample Name", "Target Name", "CT"))),
               c("Well Position", "Sample Name", "Target Name", "CT"))
})
