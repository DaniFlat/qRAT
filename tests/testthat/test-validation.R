# Differently shaped input files through the real server, compared with a calculation that uses no qRAT code.

variant_dir <- file.path(tempdir(), "qrat_variants")
dir.create(variant_dir, showWarnings = FALSE)

# a small experiment as long table: reference gene first, the other genes shifted per sample
make_plate <- function(samples = c("Ctrl", "Trt"), genes = c("ACT", "GOI1", "GOI2"), reps = 3, seed = 1) {
  set.seed(seed)
  d <- expand.grid(rep = seq_len(reps), Gene = genes, Sample = samples, stringsAsFactors = FALSE)
  base <- setNames(18 + 3 * seq_along(genes), genes)
  shift <- setNames(seq(0, by = -1.5, length.out = length(samples)), samples)
  d$Cq <- round(base[d$Gene] + ifelse(d$Gene == genes[1], 0, shift[d$Sample]) + rnorm(nrow(d), 0, 0.12), 2)
  idx <- seq_len(nrow(d)) - 1
  d$Well <- paste0(LETTERS[idx %/% 12 + 1], idx %% 12 + 1)
  d[, c("Well", "Sample", "Gene", "Cq")]
}
as_lines <- function(d, sep = ",", dec = ".") {
  d[] <- lapply(d, function(x) if (is.numeric(x)) sub(".", dec, format(x, nsmall = 2), fixed = TRUE) else as.character(x))
  c(paste(names(d), collapse = sep), apply(d, 1, paste, collapse = sep))
}
write_variant <- function(name, lines, encoding = "UTF-8") {
  f <- file.path(variant_dir, name)
  con <- file(f, open = "wb")
  writeBin(charToRaw(paste0(paste(if (encoding == "UTF-8") enc2utf8(lines) else iconv(lines, "UTF-8", encoding), collapse = "\r\n"), "\r\n")), con)
  close(con)
  f
}
# fold change from the long table: mean Cq per sample and gene, minus the reference, minus the control
independent_fold_change <- function(d, ref, control) {
  d <- d[!is.na(d$Cq) & d$Cq <= 40, ]
  m <- tapply(d$Cq, list(d$Sample, d$Gene), mean)
  dcq <- m - rowMeans(m[, ref, drop = FALSE])
  2^-(sweep(dcq, 2, dcq[control, ]))
}
# fold change table of the app for one uploaded file
app_fold_change <- function(file, ref, control, sep = "auto") {
  result <- NULL
  quietly(testServer(server, {
    session$setInputs(Sep = sep, useCqRange = FALSE, useRepSD = FALSE, maxCt = c(5, 35), repDev = 0.3, NTC_Input = NULL, groupSamples = FALSE,
                      compType = "Single Comparison", limma_input = "dCq", adjustMethod = "BH")
    session$setInputs(dtfile = upload(file))
    session$setInputs(Refs = ref, Mock = control, Comps = control)
    result <<- resultDdct()$relative
  }))
  result
}
expect_same_fold_change <- function(file, truth, ref = "ACT", control = "Ctrl", ...) {
  got <- app_fold_change(file, ref, control, ...)
  expected <- independent_fold_change(truth, ref, control)
  expect_gt(nrow(got), 0)
  for (i in seq_len(nrow(got))) {
    expect_equal(got$FC[i], expected[as.character(got$Sample[i]), as.character(got$Gene[i])], tolerance = 1e-9)
  }
}

test_that("separators, decimal comma and instrument layouts give the same fold changes as an independent calculation", {
  d <- make_plate()
  expect_same_fold_change(write_variant("comma.csv", as_lines(d)), d)
  expect_same_fold_change(write_variant("semicolon.csv", as_lines(d, ";", ",")), d)
  expect_same_fold_change(write_variant("tab.txt", as_lines(d, "\t")), d)

  quantstudio <- c("* Block Type = 96well", "* Experiment Name = x", "", "[Results]",
                   "Well\tWell Position\tOmit\tSample Name\tTarget Name\tTask\tCT\tCt Mean",
                   sprintf("%d\t%s\tfalse\t%s\t%s\tUNKNOWN\t%s\t20", seq_len(nrow(d)), d$Well, d$Sample, d$Gene, format(d$Cq, nsmall = 2)),
                   "", "Analysis Type = Singleplex")
  expect_same_fold_change(write_variant("quantstudio.txt", quantstudio), d)

  cfx <- c(",Well,Fluor,Target,Content,Sample,Cq,Cq Mean",
           sprintf(",%s,SYBR,%s,Unkn,%s,%s,20", sub("^([A-H])([0-9])$", "\\10\\2", d$Well), d$Gene, d$Sample, format(d$Cq, nsmall = 2)))
  expect_same_fold_change(write_variant("cfx.csv", cfx), d)
})

test_that("missing values, unequal replicates and unusual names are handled", {
  d <- make_plate()
  lines <- as_lines(d)
  lines[c(3, 9)] <- sub(",[0-9.]+$", ",Undetermined", lines[c(3, 9)])
  truth <- d; truth$Cq[c(2, 8)] <- NA
  expect_same_fold_change(write_variant("undetermined.csv", c(lines, "", ",,,")), truth)

  expect_same_fold_change(write_variant("unequal.csv", as_lines(d[-c(2, 3, 12), ])), d[-c(2, 3, 12), ])
  expect_same_fold_change(write_variant("single_rep.csv", as_lines(make_plate(reps = 1))), make_plate(reps = 1))

  special <- make_plate(samples = c("0h/ctrl", "24h + drug (5 µM)", "Δmutant #2 & co"), genes = c("ref-1", "IL-6", "TNF α"))
  expect_same_fold_change(write_variant("special.csv", as_lines(special)), special, ref = "ref-1", control = "0h/ctrl")

  numeric_names <- make_plate(samples = c("1", "2", "10"), genes = c("18S", "7", "42"))
  expect_same_fold_change(write_variant("numeric.csv", as_lines(numeric_names)), numeric_names, ref = "18S", control = "1")

  big <- make_plate(samples = paste0("S", 1:8), genes = c("GAPDH", paste0("G", 1:15)))
  big$Well <- paste0(LETTERS[(seq_len(nrow(big)) - 1) %/% 24 + 1], (seq_len(nrow(big)) - 1) %% 24 + 1)   # 384-well plate
  expect_same_fold_change(write_variant("plate384.csv", as_lines(big)), big, ref = "GAPDH", control = "S1")
})

test_that("files in Windows encoding are read, names keep their special characters", {
  d <- make_plate(samples = c("Kontrolle", "Hitzestress 37°C"), genes = c("Aktin", "Gen_Ä"))
  f <- write_variant("latin1.csv", as_lines(d), encoding = "windows-1252")
  rd <- read_plate_file(f, "auto")
  expect_null(rd$error)
  expect_setequal(unique(rd$data$Sample), c("Kontrolle", "Hitzestress 37°C"))
  expect_setequal(unique(rd$data$Gene), c("Aktin", "Gen_Ä"))
  expect_same_fold_change(f, d, ref = "Aktin", control = "Kontrolle")
})

test_that("unusable files are refused with a reason instead of an error", {
  expect_equal(read_plate_file(write_variant("empty.csv", character(0)), "auto")$error, "The file is empty.")
  expect_match(read_plate_file(write_variant("header_only.csv", "Well,Sample,Gene,Cq"), "auto")$error, "no data rows")
  expect_equal(read_plate_file(write_variant("wide.csv", c("Sample,ACT,GOI1", "Ctrl,18.1,21.2")), "auto")$missing, c("Gene", "Ct"))
  expect_equal(read_plate_file(write_variant("no_gene.txt", c("Experiment: x", "Include\tPos\tName\tCp", "True\tA1\tCtrl\t18.1")), "auto")$missing, "Gene")
  # names with surrounding blanks are the same sample
  d <- make_plate(); d$Sample[c(1, 5)] <- paste0(d$Sample[c(1, 5)], " ")
  expect_setequal(unique(read_plate_file(write_variant("blanks.csv", as_lines(d)), "auto")$data$Sample), c("Ctrl", "Trt"))
})

test_that("statistics explain why they are missing", {
  as_cq <- function(d) { d$Ct <- d$Cq; d }
  expect_match(calHTqPCR(quantify(as_cq(make_plate(reps = 1)), "ACT")$units, "Ctrl", 1, "BH")$note, "only one replicate")
  expect_match(calHTqPCR(quantify(as_cq(make_plate(genes = "ACT")), "ACT")$units, "Ctrl", 1, "BH")$note, "no target gene")
  # a normal data set has results for the target genes and no note
  res <- calHTqPCR(quantify(as_cq(make_plate()), "ACT")$units, "Ctrl", 1, "BH")
  expect_null(res$note)
  expect_setequal(limma_table(res)$genes, c("GOI1", "GOI2"))
})

test_that("inter-plate offsets compare the calibrator gene by gene", {
  ipc <- function(plate, genes, shift) data.frame(PlateNumber = plate, Gene = rep(genes, each = 3),
                                                    Ct = rep(c(ACT = 20, G1 = 24, G2 = 28)[genes], each = 3) + shift + c(-0.1, 0, 0.1))
  # same genes on both plates: plate mean minus overall mean
  balanced <- rbind(ipc(1, c("ACT", "G1", "G2"), 0), ipc(2, c("ACT", "G1", "G2"), 0.8))
  off <- ipc_offsets(balanced)
  expect_equal(off$Mean, c(-0.4, 0.4))
  expect_equal(off$Mean, as.numeric(tapply(balanced$Ct, balanced$PlateNumber, mean) - mean(balanced$Ct)))
  # calibrator measured for one gene only on plate 2: -0.4 / +0.4 as well (the plain plate means would differ by 3.2)
  partial <- rbind(ipc(1, c("ACT", "G1", "G2"), 0), ipc(2, "ACT", 0.8))
  expect_equal(ipc_offsets(partial)$Mean, c(-0.4, 0.4))
  # different numbers of replicates do not shift the offsets
  uneven <- rbind(balanced, ipc(2, "ACT", 0.8))
  expect_equal(ipc_offsets(uneven)$Mean, c(-0.4, 0.4))
  # three plates, the third shares no gene with the others: no offset for it
  third <- rbind(balanced, data.frame(PlateNumber = 3, Gene = "other", Ct = c(30, 30.1, 29.9)))
  expect_equal(ipc_offsets(third)$PlateNumber, c(1, 2))
  # a single plate needs no calibration
  expect_equal(ipc_offsets(ipc(1, c("ACT", "G1"), 0))$Mean, 0)
})
