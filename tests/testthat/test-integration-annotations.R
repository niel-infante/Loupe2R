# Opt-in: Loupe Browser annotations against Loupe Browser's own CSV export.
#
# The directory holds a .cloupe saved by Loupe Browser with user cell tracks
# (and renamed clusters), plus Loupe Browser's export of each track as
# "<track>.csv" (Barcode,<track>). Used with the public Mouse Ovary
# cell-segmentation file annotated in Loupe Browser 9.1.0 (paper Table 1b;
# labels with commas, quotes, back quotes, leading/trailing spaces, "NA",
# "TRUE", a track named '"', Unicode). Run:
#   LOUPE2R_ANNOTATED_TEST_DIR=<data>/annotated Rscript -e "devtools::test()"

annot_dir <- Sys.getenv("LOUPE2R_ANNOTATED_TEST_DIR", unset = "")
skip_if_not(nzchar(annot_dir), "Set LOUPE2R_ANNOTATED_TEST_DIR to run the Loupe Browser annotation test")
cloupes <- list.files(annot_dir, pattern = "\\.cloupe$", full.names = TRUE)
skip_if_not(length(cloupes) == 1, paste("expected exactly one .cloupe in", annot_dir))

srt <- suppressMessages(cloupe_to_seurat(cloupes, include_image = FALSE))
md <- srt[[]]
original <- unlist(Seurat::Misc(srt, "cloupe_column_names"))   # sanitised column -> track name

test_that("every exported track arrives exactly, labels and unlabelled cells", {
  exports <- list.files(annot_dir, pattern = "\\.csv$", full.names = TRUE)
  expect_gt(length(exports), 0)
  for (f in exports) {
    # Plain text: no NA strings, no type conversion, spaces kept.
    e <- read.csv(f, colClasses = "character", na.strings = character(0),
                  check.names = FALSE, encoding = "UTF-8", strip.white = FALSE)
    track <- names(e)[2]
    # Renamed clusters are Loupe Browser's "<clustering> (Override)" track.
    col <- names(original)[match(c(paste0(track, " (Override)"), track), original)]
    col <- col[!is.na(col)][1]
    expect_false(is.na(col), label = basename(f))
    ours <- setNames(as.character(md[[col]]), rownames(md))
    lab <- setNames(e[[2]], e$Barcode)
    labelled <- lab[lab != ""]
    expect_identical(unname(ours[names(labelled)]), unname(labelled), label = basename(f))
    expected_missing <- if (any(lab == "")) names(lab)[lab == ""] else setdiff(rownames(md), names(labelled))
    expect_setequal(names(ours)[is.na(ours)], expected_missing)
  }
})
