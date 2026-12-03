# RDML import. The files are written here from the published structure of the format (www.rdml.org):
# rdml > experiment > run > react (id = position, row by row) > data (tar, cq, excl).

rdml_run <- function(id, reactions, rows = 8, columns = 12) {
  react <- vapply(seq_len(nrow(reactions)), function(i) {
    r <- reactions[i, ]
    paste0("<react id='", r$id, "'><sample id='", r$sample, "'/><data><tar id='", r$target, "'/>",
           if (!is.na(r$excl)) paste0("<excl>", r$excl, "</excl>"),
           if (!is.na(r$cq)) paste0("<cq>", r$cq, "</cq>"),
           "<adp><cyc>1</cyc><fluor>0.01</fluor></adp></data></react>")
  }, character(1))
  paste0("<run id='", id, "'><pcrFormat><rows>", rows, "</rows><columns>", columns, "</columns><rowLabel>ABC</rowLabel><columnLabel>123</columnLabel></pcrFormat>",
         paste(react, collapse = ""), "</run>")
}
rdml_document <- function(runs) {
  paste0("<?xml version='1.0' encoding='UTF-8'?><rdml version='1.2' xmlns:rdml='http://www.rdml.org' xmlns='http://www.rdml.org'>",
         "<dateMade>2026-12-02T10:00:00</dateMade>",
         "<sample id='ctrl'><type>unkn</type></sample><sample id='trt'><type>unkn</type></sample><sample id='water'><type>ntc</type></sample>",
         "<target id='GAPDH'><type>ref</type></target><target id='IL6'><type>toi</type></target>",
         "<experiment id='exp1'>", paste(runs, collapse = ""), "</experiment></rdml>")
}
plate_reactions <- function(shift = 0) {
  data.frame(id = c(1:6, 13:18, 25, 26), sample = c(rep("ctrl", 6), rep("trt", 6), "water", "water"),
             target = c(rep(c("GAPDH", "IL6"), each = 3), rep(c("GAPDH", "IL6"), each = 3), "GAPDH", "IL6"),
             cq = c(18.1, 18.2, 18.3, 25.0, 25.1, 25.2, 18.0, 18.1, 18.2, 23.0 + shift, 23.1 + shift, -1, NA, 38.5),
             excl = c(rep(NA, 13), "contamination"), stringsAsFactors = FALSE)
}
# writes the document as zipped .rdml (as the instruments do) or as plain .xml
write_rdml <- function(document, zipped = TRUE, env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  xml <- file.path(dir, "rdml_data.xml")
  writeLines(document, xml, useBytes = TRUE)
  if (!zipped) return(xml)
  out <- file.path(dir, "run.rdml")
  zip::zipr(out, xml)
  out
}

test_that("an RDML file is read: wells from the reaction ids, missing and excluded reactions without Cq", {
  for (zipped in c(TRUE, FALSE)) {
    rd <- read_plate_file(write_rdml(rdml_document(rdml_run("run1", plate_reactions())), zipped))
    expect_null(rd$error)
    expect_equal(rd$data$Well, c(paste0("A", 1:6), paste0("B", 1:6), "C1", "C2"))
    expect_equal(rd$data$Sample, c(rep("ctrl", 6), rep("trt", 6), "water", "water"))
    expect_equal(rd$data$Gene[c(1, 4, 14)], c("GAPDH", "IL6", "IL6"))
    expect_equal(rd$data$Ct, c(18.1, 18.2, 18.3, 25.0, 25.1, 25.2, 18.0, 18.1, 18.2, 23.0, 23.1, NA, NA, NA))
    expect_true(rd$wells_known)
    expect_null(rd$plates)
    expect_match(rd$note, "1 reaction(s) are marked as excluded", fixed = TRUE)
    expect_match(rd$note, "no-template control in the file: water", fixed = TRUE)
    expect_match(import_summary("run.rdml", rd), "14 wells, 3 samples, 2 genes")
  }
})

test_that("reaction ids follow the plate format; without one the wells follow the file order", {
  expect_equal(rdml_well(c("1", "12", "13", "96"), 12), c("A1", "A12", "B1", "H12"))
  expect_equal(rdml_well(c("1", "25", "384"), 24), c("A1", "B1", "P24"))
  expect_equal(rdml_well(c("a1", "H12"), 12), c("A1", "H12"))                  # ids that are well names already
  expect_equal(rdml_well(c("1", "2", "3"), NA), c("A1", "A2", "A3"))
  expect_equal(rdml_well(c("x", "y"), 12), c("A1", "A2"))
  expect_equal(rdml_well("650", 24), "AB2")                                    # row 28 of a 1536-well plate
  rotor <- read_plate_file(write_rdml(rdml_document(rdml_run("run1", plate_reactions(), rows = 1, columns = 72))))
  expect_equal(rotor$data$Well[c(1, 7, 14)], c("A1", "A13", "A26"))
})

test_that("files that are not RDML give a message instead of an error", {
  dir <- withr::local_tempdir()
  other <- file.path(dir, "other.xml")
  writeLines("<?xml version='1.0'?><plate><well id='A1'/></plate>", other)
  expect_match(read_plate_file(other)$error, "not an RDML file")
  broken <- file.path(dir, "broken.rdml")
  writeLines("Well,Sample,Gene,Cq", broken)
  expect_match(read_plate_file(broken)$error, "not a readable XML document")
  empty <- file.path(dir, "empty.xml")
  writeLines(rdml_document(character(0)), empty)
  expect_match(read_plate_file(empty)$error, "no run with reactions")
  notes <- file.path(dir, "notes.txt")
  writeLines("no xml inside", notes)
  archive <- file.path(dir, "archive.rdml")
  zip::zipr(archive, notes)
  expect_match(read_plate_file(archive)$error, "holds no XML document")
})

test_that("an RDML plate is analysed like any other file", {
  path <- write_rdml(rdml_document(rdml_run("run1", plate_reactions())))
  quietly(testServer(server, {
    set_inputs(session, list(Sep = "auto", useCqRange = TRUE, useRepSD = TRUE, maxCt = c(5, 35), repDev = 0.3, NTC_Input = "water",
                             groupSamples = FALSE, compType = "Single Comparison", limma_input = "dCq", adjustMethod = "BH"))
    session$setInputs(dtfile = upload(path))
    session$setInputs(Refs = "GAPDH", Mock = "ctrl", Comps = "ctrl")
    expect_true(singlePlateUpload()$type_ok)
    rel <- resultDdct()$relative
    ddcq <- (mean(c(23.0, 23.1)) - mean(c(18.0, 18.1, 18.2))) - (mean(c(25.0, 25.1, 25.2)) - mean(c(18.1, 18.2, 18.3)))
    expect_equal(rel$ddCt[rel$Sample == "trt" & rel$Gene == "IL6"], ddcq, tolerance = 1e-8)
    expect_equal(rel$FC[rel$Sample == "trt" & rel$Gene == "IL6"], 2^-ddcq, tolerance = 1e-8)
    removed <- setData()$badReplicates
    expect_true(all(removed$Reason[removed$Sample == "trt"] == "No Cq value"))
  }))
})

test_that("an RDML file with several runs: the first run alone, every run a plate under Multiple Plates", {
  path <- write_rdml(rdml_document(c(rdml_run("run1", plate_reactions()), rdml_run("run2", plate_reactions(shift = 1)))))
  rd <- read_plate_file(path)
  expect_equal(names(rd$plates), c("exp1 / run1", "exp1 / run2"))
  expect_equal(rd$data, rd$plates[[1]])
  expect_equal(rd$plates[[2]]$Ct[10:11], c(24.0, 24.1))
  expect_match(rd$note, "holds 2 runs")

  quietly(testServer(server, {
    set_inputs(session, list(SepM = "auto", useCqRangeMP = TRUE, useRepSDMP = TRUE, maxCtMulti = c(5, 35), repDevMulti = 0.3, NTC_Input_MP = "water",
                             groupSamplesMulti = FALSE, compTypeM = "Single Comparison", limma_inputMulti = "dCq", adjustMethodMulti = "BH", Id027 = FALSE))
    session$setInputs(plates = upload(path, testdata("plate_1.csv")))
    up <- multiPlateUpload()
    expect_equal(up$plate_names, c("run.rdml [exp1 / run1]", "run.rdml [exp1 / run2]", "plate_1.csv"))
    expect_equal(names(up$filelist), c("1", "2", "3"))
    data <- readMPData()$data
    expect_equal(sort(unique(data$PlateNumber)), 1:3)
    expect_equal(sum(data$PlateNumber == 2), 14)
    expect_equal(as.numeric(data$Ct[data$PlateNumber == 2 & data$Well == "B4"]), 24.0)
  }))
})

test_that("the upload accepts RDML extensions", {
  expect_true(all(c("rdml", "rdm", "xml") %in% supported_extensions))
  expect_match(as.character(check_filetype()), "RDML")
})
