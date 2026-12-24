library(testthat)
source("../../R/data.R")

test_that("parse_ct handles decimal commas and undetermined tokens", {
  expect_equal(parse_ct(c("25.3", "25,3", " 24 ")), c(25.3, 25.3, 24))
  expect_true(all(is.na(parse_ct(c("Undetermined", "N/A", "", "NA", "abc")))))
})

test_that("to_wide_df keeps technical replicate rows separate", {
  long <- data.frame(Sample = rep("s1", 6), Group = "C",
                     Gene = rep(c("A", "B"), each = 3),
                     Ct_target = 1:6, Ct_reference = c(10, 11, 12, 10, 11, 12),
                     stringsAsFactors = FALSE)
  wide <- to_wide_df(long)
  expect_equal(nrow(wide), 3)
  expect_equal(wide$Ct_reference, c(10, 11, 12))
  expect_equal(wide$A, c(1, 2, 3))
  expect_equal(wide$B, c(4, 5, 6))
})

test_that("to_wide_df / to_long_df round trip preserves order and Subgroup", {
  wide <- data.frame(Sample = c("a", "b", "c"), Group = c("Y", "Y", "A"),
                     Subgroup = c("Ctl", "Trt", "Ctl"), Ct_reference = c(13, 13.5, 14),
                     G1 = c(20, 21, 22), G2 = c(25, NA, 27), stringsAsFactors = FALSE)
  long <- to_long_df(wide)
  expect_equal(nrow(long), 6)
  expect_equal(long$Gene[1:2], c("G1", "G2"))
  expect_true(is.na(long$Ct_target[long$Sample == "b" & long$Gene == "G2"]))
  back <- to_wide_df(long)
  expect_equal(back$Sample, wide$Sample)
  expect_equal(back$Subgroup, wide$Subgroup)
  expect_equal(back$G1, wide$G1)
  expect_equal(back$G2, wide$G2)
})

test_that("parse_pasted_text reads tab separated Excel data", {
  txt <- "Sample\tGroup\tCt_ref\tG1\tG2\nm1\tC\t13,5\t20.1\tUndetermined\nm2\tC\t13.6\t20.2\t25\nm3\tT\t13.4\t18\t23\n"
  res <- parse_pasted_text(txt)
  expect_true(res$ok)
  expect_equal(names(res$wide), c("Sample", "Group", "Ct_reference", "G1", "G2"))
  expect_equal(res$wide$Ct_reference, c(13.5, 13.6, 13.4))
  expect_true(is.na(res$wide$G2[1]))
  expect_true(length(res$warnings) == 1)
  expect_false(res$has_subgroup)
})

test_that("parse_pasted_text recognises Subgroup aliases and comma separation", {
  txt <- "Sample,Group,Treatment,Reference gene,G1\nm1,Y,Ctl,13.5,20\nm2,Y,Trt,13.5,19\n"
  res <- parse_pasted_text(txt)
  expect_true(res$ok)
  expect_true(res$has_subgroup)
  expect_equal(names(res$wide), c("Sample", "Group", "Subgroup", "Ct_reference", "G1"))
  expect_equal(res$wide$Subgroup, c("Ctl", "Trt"))
})

test_that("parse_pasted_text rejects data without a header row", {
  res <- parse_pasted_text("m1\tA\t13\t20\nm2\tA\t13\t21\n")
  expect_false(res$ok)
  expect_match(res$error, "header")
})

test_that("parse_pasted_text rejects too few columns and duplicate genes", {
  expect_false(parse_pasted_text("Sample\tGroup\tCt\nm1\tA\t13\n")$ok)
  expect_false(parse_pasted_text("Sample\tGroup\tCt\tG\tG\nm1\tA\t13\t1\t2\n")$ok)
})

test_that("missing_ct_cells lists the sample and gene", {
  long <- data.frame(Sample = c("a", "b"), Group = "C", Gene = "G1",
                     Ct_target = c(NA, 20), Ct_reference = c(13, NA), stringsAsFactors = FALSE)
  m <- missing_ct_cells(long)
  expect_equal(length(m), 2)
  expect_true(any(grepl("reference", m)))
})

# Layout pasted straight from Excel: row numbers with no header, so every data
# row has one more field than the header.
user_paste <- paste0(
  "Sample ID\tGroup\tHPTRT1\tMXD1\tTSPYL2\tCDK2AP2\n",
  paste(sprintf("%d\t%s\t%s\t%.3f\t%.3f\t%.3f\t%.3f", 1:18,
                rep(c("C-TM_1", "T-TM_1", "C-TM_2", "T-TM_2", "C-TM_3", "T-TM_3"), each = 3),
                rep(c("control", "treated"), each = 3, times = 3),
                21 + (1:18) / 10, 28 + (1:18) / 10, 22 + (1:18) / 10, 25 + (1:18) / 10),
        collapse = "\n"), "\n")

test_that("a leading unheaded row-number column is ignored", {
  res <- parse_pasted_text(user_paste)
  expect_true(res$ok)
  expect_equal(nrow(res$wide), 18)
  expect_equal(names(res$wide), c("Sample", "Group", "Ct_reference", "MXD1", "TSPYL2", "CDK2AP2"))
  expect_equal(unique(res$wide$Group), c("control", "treated"))
  expect_equal(res$wide$Sample[1:3], rep("C-TM_1", 3))
  expect_equal(res$wide$Ct_reference[1], 21.1)
  expect_false(anyNA(res$wide[, -(1:2)]))
  expect_true(any(grepl("row numbers", res$warnings)))
  expect_true(any(grepl("HPTRT1", res$warnings)))   # reference was guessed
})

test_that("row numbers under a blank or named first header are ignored too", {
  a <- parse_pasted_text("\tSample\tGroup\tCt_ref\tG1\n1\tm1\tC\t13\t20\n2\tm2\tT\t13\t19\n")
  b <- parse_pasted_text("#\tSample\tGroup\tCt_ref\tG1\n1\tm1\tC\t13\t20\n2\tm2\tT\t13\t19\n")
  for (res in list(a, b)) {
    expect_true(res$ok)
    expect_equal(res$wide$Sample, c("m1", "m2"))
    expect_equal(res$wide$G1, c(20, 19))
  }
})

test_that("integer sample IDs are not mistaken for row numbers", {
  res <- parse_pasted_text("Sample\tGroup\tCt_ref\tG1\n1\tC\t13\t20\n2\tT\t13\t19\n")
  expect_true(res$ok)
  expect_equal(res$wide$Sample, c("1", "2"))
  expect_false(any(grepl("row numbers", res$warnings)))
})

test_that("a missing Group column is derived from the sample names", {
  txt <- sub("\tGroup", "", gsub("\t(control|treated)\t", "\t", user_paste))
  res <- parse_pasted_text(txt)
  expect_true(res$ok)
  expect_equal(unique(res$wide$Group), c("C-TM", "T-TM"))
  expect_equal(nrow(res$wide), 18)
  expect_true(any(grepl("No Group column", res$warnings)))
})

test_that("no Group column and no usable sample pattern gives a clear error", {
  res <- parse_pasted_text(paste0("Sample\tCt_ref\tG1\tG2\n",
                           paste(sprintf("%s\t%.2f\t%.2f\t%.2f", c("a", "b", "c", "d"),
                                         c(13.1, 13.4, 12.9, 13.7), c(20.1, 19.2, 21.3, 18.8),
                                         c(21.5, 22.1, 20.7, 23.0)), collapse = "\n"), "\n"))
  expect_false(res$ok)
  expect_match(res$error, "Group")
})

test_that("numeric group labels (dose, time) are kept as the Group column", {
  # Regression: these used to be rejected ("no Group column") or silently
  # replaced by groups derived from the sample names.
  dose <- parse_pasted_text("Sample\tDose\tCt_ref\tG1\nm1\t0\t13\t20\nm2\t0\t13\t21\nm3\t10\t13\t19\nm4\t10\t13\t18\n")
  expect_true(dose$ok)
  expect_equal(unique(dose$wide$Group), c("0", "10"))
  tm <- parse_pasted_text("Sample\tTime\tCt_ref\tG1\nctrl_1\t24\t13\t20\nctrl_2\t24\t13\t21\ntrt_1\t48\t13\t19\ntrt_2\t48\t13\t18\n")
  expect_true(tm$ok)
  expect_equal(unique(tm$wide$Group), c("24", "48"))
  expect_false(any(grepl("No Group column", c(dose$warnings, tm$warnings))))
})

test_that("sample column holding repeating group labels (SC, ST, AC, AT) loads", {
  # Excel paste: row numbers with no header, no Group column, sample names are
  # group labels repeated on 3 rows each.
  g  <- rep(c("SC", "ST", "AC", "AT"), each = 3)
  ct <- function(base) sprintf("%.4f", base + seq_along(g) / 100)
  txt <- paste0("Sample ID\tHPRTR1\tATF6\tMXD1\n",
                paste(sprintf("%d\t%s\t%s\t%s\t%s", seq_along(g), g, ct(22), ct(21), ct(26)),
                      collapse = "\n"), "\n")
  res <- parse_pasted_text(txt)
  expect_true(res$ok)
  expect_equal(nrow(res$wide), 12)
  expect_equal(names(res$wide), c("Sample", "Group", "Ct_reference", "ATF6", "MXD1"))
  expect_equal(unique(res$wide$Group), c("SC", "ST", "AC", "AT"))
  expect_equal(unique(res$wide$Sample), paste0(rep(c("SC", "ST", "AC", "AT"), each = 3), "_", 1:3)[1:12] |> unique())
  expect_equal(length(unique(res$wide$Sample)), 12)
  expect_true(any(grepl("repeat", res$warnings)))
  expect_false(anyNA(res$wide[, -(1:2)]))
})
