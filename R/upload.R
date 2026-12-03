#' @name qRAT - qPCR Relative Expression Analysis Tool
#' @title Reading uploaded plate files and the import dialogs
#' @author Daniel Flatschacher

# column names used by the export files of common qPCR instruments (compared in lower case); the first entry of a
# list wins: "well position" ("A1") before "well" (running number) in QuantStudio/StepOne, "sample" before "sample name"
wellColumnList <- c("well position", "well", "pos", "position")
sampleColumnList <- c("sample", "sample name", "name", "sample id")
geneColumnList <- c("gene", "target", "target name", "detector", "primer/probe", "gene name", "assay")
cqColumnList <- c("ct", "cq", "cp")
plate_roles <- list(Well = wellColumnList, Sample = sampleColumnList, Gene = geneColumnList, Ct = cqColumnList)

## column name as it is compared with the lists: lower case, without quotes and blanks around it
## StepOne and 7500 software writes the t of "Ct" as a Cyrillic letter (U+0442, U+0422)
column_key <- function(x) trimws(gsub('"', "", tolower(gsub("[тТ]", "t", x)), fixed = TRUE))


####
# Finding the table inside a file
####

## index of the column header row: the first row with a Cq column and a well, sample or gene column (NA if none)
##   rows: list with one character vector of fields per row of the file
header_row <- function(rows) {
  roles <- list(wellColumnList, sampleColumnList, geneColumnList)
  found <- lapply(rows, function(fields) {
    fields <- column_key(fields[!is.na(fields)])
    list(cq = any(fields %in% cqColumnList), other = sum(vapply(roles, function(r) any(fields %in% r), logical(1))))
  })
  hit <- vapply(found, function(f) f$cq && f$other > 0, logical(1))
  # no known Cq column (e.g. "Ct GOI" in an analysis export): the first row that names two of well, sample and gene
  if (!any(hit)) hit <- vapply(found, function(f) f$other >= 2, logical(1))
  if (any(hit)) which(hit)[1] else NA_integer_
}

## number of lines before the column header of a text file (exports often start with run information)
header_offset <- function(lines) {
  row <- header_row(strsplit(lines, "[,;\t]"))
  if (!is.na(row)) return(row - 1)
  old_rule <- grep("^Well", lines) - 1   # header line starting with "Well"
  if (length(old_rule) > 0) old_rule[1] else 0
}

## separator that splits a header line into the known column names; "auto" if the line is not a recognised header
## fread() guesses from the rows and can be misled by rows of unequal length, e.g. to the blank in "Sample 1"
header_separator <- function(line) {
  for (s in c("\t", ";", ",")) {
    if (!is.na(header_row(strsplit(line, s, fixed = TRUE)))) return(s)
  }
  "auto"
}

## columns of a table for the four roles: named character vector (Well, Sample, Gene, Ct) with the column
## name as written in the file, NA where no column is recognised
guess_columns <- function(names) {
  lc <- column_key(names)
  vapply(plate_roles, function(cands) {
    hit <- match(cands, lc)
    hit <- hit[!is.na(hit)]
    if (length(hit)) names[hit[1]] else NA_character_
  }, character(1))
}

## text as number; a decimal comma is accepted, everything else becomes NA
as_number <- function(x) suppressWarnings(as.numeric(gsub(",", ".", trimws(as.character(x)), fixed = TRUE)))

## columns holding Cq values in a table with one column per gene: at least one number, and numbers in at
## least half of the filled cells (the rest may be "Undetermined", "N/A", ...)
value_columns <- function(dt, exclude = character(0)) {
  keep <- vapply(names(dt), function(nm) {
    if (nm %in% exclude) return(FALSE)
    x <- as.character(dt[[match(nm, names(dt))]])
    filled <- !is.na(x) & nzchar(trimws(x))
    numbers <- sum(!is.na(as_number(x[filled])))
    numbers >= 1 && numbers >= sum(filled) / 2
  }, logical(1))
  names(dt)[keep]
}

## well positions for files without a well column: row by row in file order on a 96-well layout (12 columns),
## on a 384-well layout (24 columns) or, for longer files, on as many columns as 26 rows need
synthetic_wells <- function(n) {
  if (n == 0) return(character(0))
  columns <- if (n <= 96) 12 else if (n <= 384) 24 else ceiling(n / 26)
  i <- seq_len(n) - 1
  paste0(LETTERS[i %/% columns + 1], i %% columns + 1)
}


####
# Reading
####

## text file (.csv, .txt, .tsv) as table; returns list(table, sheet = NULL, error)
read_text_table <- function(path, sep) {
  failed <- function(msg) list(table = NULL, sheet = NULL, error = msg)
  lines <- tryCatch(readLines(con = path, warn = FALSE), error = function(e) NULL)
  if (is.null(lines)) return(failed("The file could not be opened."))
  # files saved by Excel on Windows are often Windows-1252 and not UTF-8 (umlauts, degree sign)
  encoding <- if (all(validUTF8(lines))) "UTF-8" else "Latin-1"
  if (encoding == "Latin-1") lines <- iconv(lines, "windows-1252", "UTF-8", sub = "?")
  if (!any(nzchar(trimws(lines)))) return(failed("The file is empty."))
  lines[1] <- sub(paste0("^", intToUtf8(0xFEFF)), "", lines[1])   # byte order mark

  # the whole file is searched: a QuantStudio export can list the plate setup of all wells before its results
  skip <- header_offset(lines)
  if (identical(sep, "auto") && skip < length(lines)) sep <- header_separator(lines[skip + 1])
  # a file with several tables (QuantStudio: "[Results]", "[Melt Curve Raw Data]", ...): the table ends before
  # the next section marker, with or without an empty line between the sections
  marker <- grep("^\\[[^]]+\\][,;\t ]*$", lines)
  marker <- marker[marker > skip + 1]
  rows <- if (length(marker) > 0) marker[1] - skip - 2 else Inf
  # fread() ends a table at the first row with fewer fields than the header ("Stopped early ... Expected 30 fields
  # but found 16"); Excel saves text files like that: only the first 16 rows keep their empty cells at the end
  short_rows <- FALSE
  dt <- tryCatch(withCallingHandlers(
    fread(path, header = TRUE, sep = sep, skip = skip, nrows = rows, encoding = encoding),
    warning = function(w) {
      counts <- as.integer(regmatches(conditionMessage(w), regexec("Expected ([0-9]+) fields but found ([0-9]+)", conditionMessage(w)))[[1]][-1])
      if (length(counts) == 2 && counts[2] < counts[1]) {
        short_rows <<- counts[2] > 0             # 0 fields: an empty line, the text after it is not part of the table
        invokeRestart("muffleWarning")
      }
    }), error = function(e) e)
  if (short_rows) {
    # the lines from the header to the next empty line (text after it is not part of the table), short rows filled
    body <- lines[seq_along(lines) > skip & seq_along(lines) <= skip + 1 + rows]
    end <- which(!nzchar(gsub("[,;\t ]", "", body)))[1]
    if (!is.na(end)) body <- body[seq_len(end - 1)]
    dt <- tryCatch(fread(text = enc2utf8(body), header = TRUE, sep = sep, fill = TRUE, encoding = "UTF-8"), error = function(e) e)
  }
  if (inherits(dt, "error")) return(failed(paste0("The file could not be read as a table (", conditionMessage(dt), ").")))
  setnames(dt, enc2utf8(names(dt)))
  list(table = dt, sheet = NULL, error = NULL)
}

## cells of an Excel sheet (all text, no header) as table: header row as in text files, otherwise the
## first row with at least two filled cells; NULL for a sheet without such a row
cells_to_table <- function(cells) {
  m <- as.matrix(cells)
  m[is.na(m)] <- ""
  rows <- lapply(seq_len(nrow(m)), function(i) m[i, ])
  header <- header_row(rows)
  if (is.na(header)) header <- which(vapply(rows, function(r) sum(nzchar(trimws(r))) >= 2, logical(1)))[1]
  if (is.na(header)) return(NULL)
  names <- trimws(m[header, ])
  body <- m[seq_len(nrow(m)) > header, , drop = FALSE]
  filled <- matrix(nzchar(trimws(body)), nrow(body), ncol(body))
  used <- nzchar(names) | colSums(filled) > 0
  names[!nzchar(names)] <- paste0("V", which(!nzchar(names)))
  body <- body[rowSums(filled) > 0, used, drop = FALSE]
  # Excel stores 21.08 as 21.079999999999998: numbers with such a tail are rounded to 10 digits
  long_number <- grepl("^-?[0-9]+[.][0-9]{10,}$", body)
  body[long_number] <- as.character(signif(as.numeric(body[long_number]), 10))
  out <- as.data.table(body)
  setnames(out, names[used])
  out
}

## sheet with a text export that Excel did not split into columns (every line in one cell of a single column),
## read like a text file; NULL if the sheet does not look like that
one_column_table <- function(cells) {
  m <- as.matrix(cells)
  m[is.na(m)] <- ""
  filled <- matrix(nzchar(trimws(m)), nrow(m), ncol(m))
  used <- which(colSums(filled) > 0)
  if (length(used) != 1) return(NULL)
  lines <- m[filled[, used], used]
  if (length(lines) < 2 || mean(grepl("[,;\t]", lines)) < 0.5) return(NULL)
  file <- tempfile(fileext = ".csv")
  on.exit(unlink(file))
  writeLines(enc2utf8(lines), file, useBytes = TRUE)
  read_text_table(file, "auto")$table
}

## cells of a worksheet in the Excel 2 format (BIFF2), which readxl does not read; written by the Excel export of
## qPCRsoft (qTOWER). Returns a character matrix, or NULL if the file is not such a sheet
##   file:  sequence of records (id: 2 bytes, length: 2 bytes, content) that starts with a BOF record
##   cell:  row (2 bytes), column (2 bytes), format (3 bytes) and the value
##   value: whole number (id 2), number (id 3) or text (id 4: one length byte, characters in the Windows code page)
read_biff2_cells <- function(path) {
  size <- file.size(path)
  if (is.na(size) || size < 8 || size > 30 * 1024^2) return(NULL)
  raw <- tryCatch(readBin(path, "raw", size), error = function(e) raw(0))
  if (length(raw) < 8) return(NULL)
  bytes <- as.integer(raw)
  u16 <- function(i) bytes[i] + 256L * bytes[i + 1L]
  if (!u16(1L) %in% c(0x0009L, 0x0209L, 0x0409L, 0x0809L)) return(NULL)      # BOF of Excel 2, 3, 4 and 5

  n <- 0L
  pos <- 1L
  id <- start <- len <- integer(length(bytes) %/% 4L + 1L)
  while (pos + 3L <= length(bytes)) {
    n <- n + 1L
    id[n] <- u16(pos)
    len[n] <- u16(pos + 2L)
    start[n] <- pos + 4L
    pos <- pos + 4L + len[n]
  }
  if (pos - 1L != length(bytes)) return(NULL)                                 # the records do not add up: another format
  records <- seq_len(n)
  kind <- function(k, min_length) records[id[records] == k & len[records] >= min_length]
  whole <- kind(2L, 9L)
  number <- kind(3L, 15L)
  text <- kind(4L, 8L)
  text <- text[len[text] >= 8L + bytes[start[text] + 7L]]
  cells <- c(whole, number, text)
  if (length(cells) == 0) return(NULL)

  value <- c(
    as.character(u16(start[whole] + 7L)),
    as.character(readBin(raw[as.vector(t(outer(start[number] + 7L, 0:7, "+")))], "double", n = length(number), size = 8, endian = "little")),
    vapply(text, function(k) {
      chars <- raw[start[k] + 7L + seq_len(bytes[start[k] + 7L])]
      rawToChar(chars[chars != as.raw(0)])
    }, character(1))
  )
  text_cell <- seq_along(cells) > length(whole) + length(number)
  value[text_cell] <- iconv(value[text_cell], "windows-1252", "UTF-8", sub = "?")
  row <- u16(start[cells]) + 1L
  column <- u16(start[cells] + 2L) + 1L
  if (max(column) > 256 || max(row) * max(column) > 2e6) return(NULL)
  m <- matrix("", max(row), max(column))
  m[cbind(row, column)] <- value
  m
}

## Excel file as table: the first sheet in which sample, gene and Cq columns are recognised, otherwise the
## first sheet with content; returns list(table, sheet = name of the sheet used, error)
read_excel_table <- function(path) {
  failed <- function(msg) list(table = NULL, sheet = NULL, error = msg)
  if (!requireNamespace("readxl", quietly = TRUE)) return(failed("Excel files need the R package 'readxl' on the server."))
  sheets <- tryCatch(readxl::excel_sheets(path), error = function(e) NULL)
  if (is.null(sheets)) {
    old_sheet <- read_biff2_cells(path)
    if (is.null(old_sheet)) return(failed("The Excel file could not be opened."))
    tab <- cells_to_table(old_sheet)
    return(if (is.null(tab)) failed("The file is empty.") else list(table = tab, sheet = NULL, error = NULL))
  }
  best <- NULL
  for (s in sheets) {
    cells <- tryCatch(suppressMessages(readxl::read_excel(path, sheet = s, col_names = FALSE, col_types = "text", .name_repair = "minimal")),
                      error = function(e) NULL)
    if (is.null(cells) || nrow(cells) == 0) next
    tab <- cells_to_table(cells) %||% one_column_table(cells)
    if (is.null(tab)) next
    complete <- !anyNA(guess_columns(names(tab))[c("Sample", "Gene", "Ct")])
    if (is.null(best) || complete) best <- list(table = tab, sheet = if (length(sheets) > 1) s else NULL, error = NULL)
    if (complete) break
  }
  if (is.null(best)) failed("The file is empty.") else best
}

## well names ("A1") for the reactions of an RDML run, numbered row by row: id = (row - 1) * columns + column
## ids that are well names are kept; without a usable plate format the wells follow the order in the file
rdml_well <- function(id, columns) {
  if (all(grepl("^[A-Za-z]{1,2}[0-9]+$", id))) return(toupper(id))
  n <- suppressWarnings(as.integer(id))
  if (anyNA(n) || any(n < 1) || is.na(columns) || columns < 1) return(synthetic_wells(length(id)))
  row <- (n - 1) %/% columns + 1
  column <- (n - 1) %% columns + 1
  letters <- ifelse(row <= 26, LETTERS[pmin(row, 26)], paste0(LETTERS[pmin((row - 1) %/% 26, 26)], LETTERS[(row - 1) %% 26 + 1]))
  paste0(letters, column)
}

## RDML file (www.rdml.org) as table: a zip archive with one XML document (.rdml, .rdm) or the XML document (.xml)
##   every run is one plate: rdml > experiment > run > react (id = position, sample) > data (tar = target, cq, excl)
##   cq = -1 or missing means "no value"; reactions marked as excluded (excl) are read without a Cq
## Returns list(table = Well, Sample, Gene, Cq of the first run with reactions, tables = the tables of all
## runs (named "experiment / run"), sheet = NULL, note = remarks for the import message, error)
read_rdml_table <- function(path) {
  failed <- function(msg) list(table = NULL, sheet = NULL, error = msg)
  if (!requireNamespace("xml2", quietly = TRUE)) return(failed("RDML files need the R package 'xml2' on the server."))
  xml_file <- path
  magic <- tryCatch(readBin(path, "raw", 2), error = function(e) raw(0))
  if (identical(magic, as.raw(c(0x50, 0x4b)))) {                       # zip archive
    content <- tryCatch(utils::unzip(path, list = TRUE), error = function(e) NULL)
    inside <- content$Name[grepl("[.]xml$", content$Name, ignore.case = TRUE)]
    if (length(inside) == 0) return(failed("The RDML file holds no XML document."))
    pick <- if ("rdml_data.xml" %in% basename(inside)) inside[basename(inside) == "rdml_data.xml"][1] else inside[1]
    if (content$Length[content$Name == pick][1] > 300 * 1024^2) return(failed("The RDML file is too large (more than 300 MB unpacked)."))
    dir <- tempfile("rdml")
    dir.create(dir)
    on.exit(unlink(dir, recursive = TRUE), add = TRUE)
    out <- tryCatch(utils::unzip(path, files = pick, exdir = dir, junkpaths = TRUE), error = function(e) NULL, warning = function(w) NULL)
    if (length(out) == 0) return(failed("The RDML file could not be unpacked."))
    xml_file <- out[1]
  }
  doc <- tryCatch(xml2::read_xml(xml_file), error = function(e) NULL)
  if (is.null(doc)) return(failed("The file is not a readable XML document."))
  xml2::xml_ns_strip(doc)
  if (!identical(xml2::xml_name(doc), "rdml")) return(failed("The XML file is not an RDML file (no 'rdml' element at the top)."))

  first <- function(nodes, xpath) xml2::xml_find_first(nodes, xpath)
  # names of samples and targets: the id, or the description where the id is a generated key
  # (LightCycler 96: "9c93d5da-1797-44c1-b46c-05d501af4e22", "FAM@30116ec1-...")
  labels <- function(nodes) {
    id <- xml2::xml_attr(nodes, "id")
    description <- trimws(xml2::xml_text(first(nodes, "./description")))
    key <- grepl("[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$", id, ignore.case = TRUE)
    stats::setNames(ifelse(key & !is.na(description) & nzchar(description), description, id), id)
  }
  sample_name <- labels(xml2::xml_find_all(doc, "/rdml/sample"))
  target_name <- labels(xml2::xml_find_all(doc, "/rdml/target"))
  named <- function(id, names) { hit <- unname(names[id]); ifelse(is.na(hit), id, hit) }
  runs <- xml2::xml_find_all(doc, "/rdml/experiment/run")
  tables <- list()
  excluded <- 0
  for (i in seq_along(runs)) {
    run <- runs[[i]]
    data <- xml2::xml_find_all(run, "./react/data")
    if (length(data) == 0) next
    react <- first(data, "..")
    cq <- suppressWarnings(as.numeric(xml2::xml_text(first(data, "./cq"))))
    cq[!is.finite(cq) | cq < 0] <- NA
    excl <- !is.na(xml2::xml_text(first(data, "./excl")))
    excluded <- excluded + sum(excl & !is.na(cq))
    cq[excl] <- NA
    columns <- suppressWarnings(as.integer(xml2::xml_text(first(run, "./pcrFormat/columns"))))
    tab <- data.frame(Well = rdml_well(xml2::xml_attr(react, "id"), columns),
                      Sample = named(xml2::xml_attr(first(react, "./sample"), "id"), sample_name),
                      Gene = named(xml2::xml_attr(first(data, "./tar"), "id"), target_name), Cq = cq, stringsAsFactors = FALSE)
    label <- paste(c(xml2::xml_attr(first(run, ".."), "id"), xml2::xml_attr(run, "id")), collapse = " / ")
    tables[[if (label %in% names(tables)) paste0(label, " (", i, ")") else label]] <- as.data.table(tab)
  }
  if (length(tables) == 0) return(failed("The RDML file holds no run with reactions."))

  samples <- xml2::xml_find_all(doc, "/rdml/sample")
  ntc <- named(xml2::xml_attr(samples, "id"), sample_name)[xml2::xml_text(first(samples, "./type")) %in% "ntc"]
  note <- c(
    if (length(tables) > 1) paste0("The RDML file holds ", length(tables), " runs; \"", names(tables)[1], "\" is used here. Under Multiple Plates every run is a plate."),
    if (excluded > 0) paste0(excluded, " reaction(s) are marked as excluded in the file and were read without a Cq value."),
    if (length(ntc) > 0) paste0("Marked as no-template control in the file: ", paste(ntc, collapse = ", "), ".")
  )
  list(table = tables[[1]], tables = tables, sheet = NULL, note = if (length(note)) paste(note, collapse = " "), error = NULL)
}

read_raw_table <- function(path, sep = "auto") {
  ext <- tolower(file_ext(path))
  if (ext %in% excel_extensions) read_excel_table(path) else if (ext %in% rdml_extensions) read_rdml_table(path) else read_text_table(path, sep)
}

## table with the columns Well, Sample, Gene and Ct from the table of a file
##   cols: named vector/list with the column names for Well (NA = no well column), Sample, Gene and Ct
##   wide: TRUE for one row per sample and one column per gene (all columns with numbers are genes,
##         repeated rows of a sample are its replicates)
##   gene: name of the gene for a file without gene column (one gene per file, e.g. LightCycler 480);
##         every row with a sample name gets this gene
## Returns list(data, wells_known = FALSE if the well positions follow the row order)
plate_table <- function(dt, cols, wide = FALSE, gene = NULL) {
  column <- function(name) as.character(dt[[match(name, names(dt))]])
  tidy <- function(x) { x <- trimws(enc2utf8(x)); x[is.na(x)] <- ""; x }
  has_well <- !is.na(cols[["Well"]])
  if (wide) {
    genes <- value_columns(dt, exclude = c(if (has_well) cols[["Well"]], cols[["Sample"]]))
    out <- rbindlist(lapply(genes, function(g) {
      data.frame(row = seq_len(nrow(dt)), Sample = tidy(column(cols[["Sample"]])), Gene = trimws(g), Ct = tidy(column(g)), stringsAsFactors = FALSE)
    }))
    out <- as.data.frame(out)
    out <- out[order(out$row), ]
    out <- out[nzchar(out$Ct) & nzchar(out$Sample), c("Sample", "Gene", "Ct")]
    has_well <- FALSE
  } else {
    # Cq keeps the type it has in the file (number, or text such as "21,3" and "Undetermined")
    sample <- tidy(column(cols[["Sample"]]))
    out <- data.frame(Sample = sample, Gene = if (is.null(gene)) tidy(column(cols[["Gene"]])) else ifelse(nzchar(sample), gene, ""),
                      Ct = dt[[match(cols[["Ct"]], names(dt))]], stringsAsFactors = FALSE)
    if (has_well) out$Well <- tidy(column(cols[["Well"]])) else out <- out[nzchar(out$Sample) | nzchar(out$Gene), ]
  }
  if (!has_well) out$Well <- synthetic_wells(nrow(out))
  list(data = as.data.table(out[, c("Well", "Sample", "Gene", "Ct")]), wells_known = has_well)
}

## analysis table of qPCRsoft (ddCt method): the column pairs "GOI"/"Ct GOI" and "Reference gene"/"Ct Ref. gene"
## become one "Gene" and one "Ct" column (a well with both genes gives two rows); NULL for any other table
paired_gene_columns <- list(gene = c("goi", "reference gene"), cq = c("ct goi", "ct ref. gene"))
unpair_gene_columns <- function(dt) {
  lc <- trimws(tolower(names(dt)))
  gene <- match(paired_gene_columns$gene, lc)
  cq <- match(paired_gene_columns$cq, lc)
  if (anyNA(c(gene, cq)) || any(c("gene", "ct") %in% lc)) return(NULL)
  text <- function(j) { x <- trimws(as.character(dt[[j]])); x[is.na(x)] <- ""; x }
  rows <- seq_len(nrow(dt))
  parts <- lapply(1:2, function(k) data.frame(row = rows, Gene = text(gene[k]), Ct = text(cq[k]), stringsAsFactors = FALSE))
  long <- rbind(parts[[1]], parts[[2]])
  long <- long[nzchar(long$Gene), ]
  long <- long[order(long$row), ]
  out <- dt[long$row, ]
  out[, c("Gene", "Ct") := list(long$Gene, long$Ct)]
  out
}

## TRUE if a column assignment chosen by the user (list(cols, wide, gene)) can be used for a table
##   gene: the gene name of a file without gene column, otherwise NULL
mapping_fits <- function(mapping, dt) {
  if (is.null(mapping)) return(FALSE)
  needed <- if (isTRUE(mapping$wide)) "Sample" else c("Sample", if (is.null(mapping$gene)) "Gene", "Ct")
  cols <- unlist(mapping$cols)
  !anyNA(cols[needed]) && all(cols[!is.na(cols)] %in% names(dt))
}

## read one plate file and map its columns to Well, Sample, Gene and Ct
##   mapping: column assignment chosen by the user (list(cols, wide, gene)), used instead of the recognised columns
## Errors are returned, not thrown: a faulty upload does not end the session
## Returns list(
##   data           data.table(Well, Sample, Gene, Ct), or NULL
##   missing        roles (Sample, Gene, Ct) without a column; the well column is optional
##   error          message of a read error, or NULL
##   raw            the table as it is in the file (for the preview of the column assignment), or NULL
##   guess          recognised columns, guess_columns()
##   wide_candidate TRUE if the file looks like one row per sample with one column per gene
##   wells_known    FALSE if the file has no well column (positions follow the row order)
##   sheet          name of the Excel sheet used if the file has several, otherwise NULL
##   plates         RDML file with several runs: data of every run (named "experiment / run"), otherwise NULL
##   note           remark of the reader for the import message (RDML), or NULL)
read_plate_file <- function(path, sep = "auto", mapping = NULL) {
  result <- function(...) utils::modifyList(
    list(data = NULL, missing = character(0), error = NULL, raw = NULL, guess = NULL, wide_candidate = FALSE,
         wells_known = TRUE, sheet = NULL, plates = NULL, note = NULL, gene = NULL), list(...))
  rt <- read_raw_table(path, sep)
  if (!is.null(rt$error)) return(result(error = rt$error))
  dt <- rt$table
  unpaired <- unpair_gene_columns(dt)
  if (!is.null(unpaired)) {
    dt <- unpaired
    rt$note <- paste(c(rt$note, "The file names the gene of interest and the reference gene in separate columns; they were read as one gene and one Cq column."), collapse = " ")
  }
  if (nrow(dt) == 0) return(result(error = "The file has a column header but no data rows."))

  guess <- guess_columns(names(dt))
  required <- c("Sample", "Gene", "Ct")
  # one row per sample, one column per gene: no gene and Cq column, but columns with numbers next to the
  # sample column - or, if the sample column has an unknown name, next to the only column with text
  wide_candidate <- FALSE
  if (is.na(guess[["Gene"]]) && is.na(guess[["Ct"]])) {
    values <- value_columns(dt, exclude = guess[!is.na(guess)])
    text <- setdiff(names(dt), c(values, guess[!is.na(guess)]))
    if (is.na(guess[["Sample"]]) && length(text) == 1 && length(values) >= 2) guess[["Sample"]] <- text
    wide_candidate <- !is.na(guess[["Sample"]]) && length(values) >= 1
  }
  use <- if (mapping_fits(mapping, dt)) mapping else if (!anyNA(guess[required])) list(cols = guess, wide = FALSE)
  if (is.null(use)) {
    return(result(missing = required[is.na(guess[required])], raw = dt, guess = guess, wide_candidate = wide_candidate, sheet = rt$sheet))
  }
  gene <- if (!isTRUE(use$wide)) use$gene
  tab <- plate_table(dt, use$cols, isTRUE(use$wide), gene)
  if (nrow(tab$data) == 0) return(result(error = "No data rows were found with the chosen columns.", raw = dt, guess = guess, sheet = rt$sheet))
  plates <- if (length(rt$tables) > 1) lapply(rt$tables, function(t) plate_table(t, use$cols, isTRUE(use$wide), gene)$data)
  # gene: the name all wells were read as, for a file without gene column
  result(data = tab$data, raw = dt, guess = guess, wide_candidate = wide_candidate, wells_known = tab$wells_known, sheet = rt$sheet,
         plates = plates, note = rt$note, gene = gene)
}

## sentence of the import message about files without gene column; genes: the name entered per file
one_gene_note <- function(genes) {
  if (length(genes) == 0) return(NULL)
  if (length(genes) == 1) return(paste0("No gene column: all wells were read as gene \"", genes, "\"."))
  paste0("No gene column: the wells of each file were read as one gene (", paste(genes, collapse = ", "), ").")
}


####
# Dialogs and messages
####

## dialog for a file that qRAT cannot use: wrong type or unreadable content
upload_error_dialog <- function(message, title = "File Upload") {
  modalDialog(
    title = tagList(icon("circle-exclamation"), " ", title),
    div(class = "alert alert-danger mb-0", message),
    p(class = "text-muted small mt-3 mb-0", "qRAT reads .csv, .txt, .tsv and Excel files (.xlsx, .xls) with one row per well, or one row per sample with one column per gene, and RDML files (.rdml, .rdm, .xml)."),
    easyClose = TRUE, footer = modalButton("Close")
  )
}

check_filetype <- function() upload_error_dialog(tagList(tags$b("Invalid file type"), " - please upload a .csv, .txt, .tsv, .xlsx, .xls or RDML (.rdml) file."))

## one line about a file that was read: "plate.csv: 96 wells, 8 samples, 4 genes"
import_summary <- function(name, read) {
  d <- read$data
  parts <- c(
    paste0(name, ": ", nrow(d), " wells, ", length(unique(d$Sample[nzchar(d$Sample)])), " samples, ",
           length(unique(d$Gene[nzchar(d$Gene)])), " genes."),
    if (!is.null(read$sheet)) paste0("Sheet \"", read$sheet, "\" was used."),
    read$note,
    one_gene_note(read$gene),
    if (!isTRUE(read$wells_known)) "No well column: the plate view follows the order of the rows in the file."
  )
  paste(parts, collapse = " ")
}

## dialog to assign the columns of a file by hand
##   id:   prefix of the inputs (<id>_layout, <id>_Sample, <id>_Gene, <id>_Ct, <id>_Well, <id>_apply)
##   read: result of read_plate_file() (needs raw and guess)
##   forced: TRUE if qRAT could not recognise the columns itself (explains why the dialog appears)
##   files: names of all files the assignment is used for (several plates share one assignment); a file without
##          gene column gets one field for the name of its gene per file
##   genes: gene names entered before (one per file); without them the fields show the file names
column_mapping_dialog <- function(id, file_name, read, forced = TRUE, files = file_name, genes = NULL) {
  if (length(genes) != length(files)) genes <- tools::file_path_sans_ext(basename(files))
  raw <- read$raw
  columns <- names(raw)
  preview <- utils::head(as.data.frame(raw, stringsAsFactors = FALSE, check.names = FALSE), 6)
  guess <- read$guess
  # sample and Cq column are known, a gene column is not: probably an export with one gene per file
  no_gene_column <- is.na(guess[["Gene"]]) && !anyNA(guess[c("Sample", "Ct")])
  pick <- function(role, label, optional = FALSE, extra = NULL, selected = if (is.na(guess[[role]])) "" else guess[[role]]) {
    selectInput(paste0(id, "_", role), label, selectize = FALSE, width = "100%",
                choices = c(if (optional) c("(none)" = "") else c("Select a column..." = ""), extra, stats::setNames(columns, columns)),
                selected = selected)
  }
  long <- paste0("input.", id, "_layout == 'long'")
  several <- length(files) > 1
  modalDialog(
    title = tagList(icon("table-columns"), " Assign Columns"), size = "l", easyClose = FALSE,
    if (forced) div(class = "mb-3 px-3 py-2 rounded", style = "background: #fff6ee; border-left: 4px solid #f47c3c; color: #5c4634;",
                    tags$b(file_name), ": ",
                    if (no_gene_column) "qRAT found no column with gene names. Choose the gene column below - or, if the file holds one gene only, keep \"No gene column\" and enter the name of the gene."
                    else "qRAT could not tell which columns hold the samples, genes and Cq values. ",
                    if (no_gene_column) NULL
                    else if (isTRUE(read$wide_candidate)) "It looks like a table with one column per gene - please check the choice below."
                    else "Please choose them below."),
    tags$label(class = "fw-semibold", paste0("First rows of ", file_name, if (!is.null(read$sheet)) paste0(" (sheet \"", read$sheet, "\")"))),
    div(style = "overflow-x: auto; max-height: 230px;",
        tags$table(class = "table table-sm table-bordered small mb-3",
                   tags$thead(tags$tr(lapply(columns, tags$th))),
                   tags$tbody(lapply(seq_len(nrow(preview)), function(i) tags$tr(lapply(preview[i, , drop = TRUE], function(v) tags$td(as.character(v)))))))),
    radioButtons(paste0(id, "_layout"), "Layout of the table", inline = TRUE,
                 choices = c("One row per well" = "long", "One row per sample, one column per gene" = "wide"),
                 selected = if (isTRUE(read$wide_candidate)) "wide" else "long"),
    layout_column_wrap(
      width = 1/2,
      pick("Sample", "Sample names"),
      conditionalPanel(long, pick("Gene", "Gene / target names", extra = c("No gene column: one gene per file" = one_gene_choice),
                                  selected = if (no_gene_column) one_gene_choice else if (is.na(guess[["Gene"]])) "" else guess[["Gene"]])),
      conditionalPanel(long, pick("Ct", "Cq values")),
      conditionalPanel(long, pick("Well", "Well position (optional)", optional = TRUE))
    ),
    conditionalPanel(
      paste0(long, " && input.", id, "_Gene == '", one_gene_choice, "'"),
      div(class = "mb-3 px-3 pt-2 pb-1 rounded border",
          p(class = "small text-muted mb-2",
            if (several) "Every file holds the wells of one gene (e.g. the text exports of a LightCycler 480). Enter the name of the gene for each file; the same name in several files means the same gene."
            else "All wells of the file are read as this gene. To calculate dCq and ddCq, the reference gene is needed as well: upload the files of all genes together under Multiple Plates."),
          div(style = "max-height: 220px; overflow-y: auto;",
              lapply(seq_along(files), function(i) {
                textInput(paste0(id, "_GeneName_", i), if (several) paste0("Gene in ", files[i]) else "Name of the gene",
                          value = genes[i], width = "100%")
              })))
    ),
    conditionalPanel(paste0("input.", id, "_layout == 'wide'"),
                     p(class = "text-muted small", "Every column with numbers is read as one gene; several rows of the same sample are its replicates.")),
    footer = tagList(modalButton("Cancel"), actionButton(paste0(id, "_apply"), "Use these columns", class = "btn-primary", icon = icon("check")))
  )
}

## assignment chosen in column_mapping_dialog(): list(cols, wide, gene), or a message (character) if incomplete
##   gene:    the gene names entered for files without gene column (one per file), otherwise NULL
##   n_files: number of files the dialog was opened for
chosen_mapping <- function(input, id, n_files = 1) {
  value <- function(role) { v <- input[[paste0(id, "_", role)]]; if (is.null(v) || !nzchar(v)) NA_character_ else v }
  wide <- identical(input[[paste0(id, "_layout")]], "wide")
  one_gene <- !wide && identical(value("Gene"), one_gene_choice)
  cols <- c(Well = if (wide) NA_character_ else value("Well"), Sample = value("Sample"),
            Gene = if (wide || one_gene) NA_character_ else value("Gene"), Ct = if (wide) NA_character_ else value("Ct"))
  needed <- if (wide) "Sample" else c("Sample", if (!one_gene) "Gene", "Ct")
  if (anyNA(cols[needed])) return("Please choose a column for sample, gene and Cq.")
  chosen <- cols[!is.na(cols)]
  if (anyDuplicated(chosen)) return("Every column can be used only once.")
  gene <- NULL
  if (one_gene) {
    gene <- vapply(seq_len(n_files), function(i) trimws(input[[paste0(id, "_GeneName_", i)]] %||% ""), character(1))
    if (!all(nzchar(gene))) return(if (n_files > 1) "Please enter the name of the gene for every file." else "Please enter the name of the gene.")
  }
  list(cols = cols, wide = wide, gene = gene)
}

## value of the choice "No gene column: one gene per file" in the gene field of column_mapping_dialog()
one_gene_choice <- "__one_gene_per_file__"

## assignment for file number i of an upload: of the gene names entered per file, the one of this file
mapping_for_file <- function(mapping, i) {
  if (length(mapping$gene) > 0) mapping$gene <- mapping$gene[min(i, length(mapping$gene))]
  mapping
}


## summary dialog for several plates of which at least one cannot be used
##   results: list per file of list(plateName, error (logical), errorMessage, missing)
MP_validateAllFiles <- function(results) {
  file_box <- function(res) {
    ok <- !isTRUE(res$error) && length(res$missing) == 0
    div(class = paste("alert py-2 mb-2", if (ok) "alert-success" else if (isTRUE(res$error)) "alert-danger" else "alert-warning"),
        icon(if (ok) "circle-check" else "triangle-exclamation"), " ", tags$b(res$plateName), ": ",
        if (ok) "ready"
        else if (isTRUE(res$error)) res$errorMessage
        else paste0("column(s) not found: ", paste(sub("^Ct$", "Cq", res$missing), collapse = ", ")))
  }
  modalDialog(
    title = tagList(icon("layer-group"), " Plates That Need Attention"), size = "m", easyClose = TRUE,
    div(style = "max-height: 400px; overflow-y: auto;", lapply(results, file_box)),
    p(class = "text-muted small mt-2 mb-0", "Plates that cannot be read are left out of the analysis."),
    footer = modalButton("Close")
  )
}
