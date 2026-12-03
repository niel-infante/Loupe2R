# Opt-in: 55 um Visium (v1, CytAssist 6.5 mm and 11 mm) .cloupe files against Space Ranger's
# own output, read with Seurat's own Load10X_Spatial(), on six public 10x
# samples. Get the data with Loupe2Py's paper/00_download.sh tableS1, then:
#   LOUPE2R_SPOTS_TEST_DIR=<data>/phase4 Rscript -e "devtools::test()"
#
# Grid indices come from cloupe_extract's per-slide-type tables, each built
# from ONE of these samples; the other sample of each type is held out.

spots_dir <- Sys.getenv("LOUPE2R_SPOTS_TEST_DIR", unset = "")
skip_if_not(nzchar(spots_dir), "Set LOUPE2R_SPOTS_TEST_DIR to run the 55 um test")
skip_if_not_installed("hdf5r")

samples <- c("V1_Adult_Mouse_Brain", "Visium_FFPE_Mouse_Brain_IF",
             "CytAssist_FFPE_Human_Breast_Cancer", "CytAssist_FFPE_Protein_Expression_Human_Breast_Cancer",
             "CytAssist_11mm_FFPE_Human_Kidney", "CytAssist_11mm_FFPE_Human_Lung_Cancer")

for (s in samples) {
  cloupe <- file.path(spots_dir, s, paste0(s, "_cloupe.cloupe"))
  if (!file.exists(cloupe)) next
  test_that(paste(s, "reads by default and matches Seurat's reading of Space Ranger's output"), {
    srt <- suppressWarnings(suppressMessages(cloupe_to_seurat(cloupe)))
    off <- suppressWarnings(suppressMessages(Seurat::Load10X_Spatial(file.path(spots_dir, s, "official"))))
    md <- srt[[]]
    # Grid and positions: Seurat keeps the grid in its image's coordinates
    pos <- off[["slice1"]]
    co <- Seurat::GetTissueCoordinates(pos)
    ca <- Seurat::GetTissueCoordinates(srt[["slice1"]])
    co <- co[match(ca$cell, co$cell), ]
    expect_identical(ca$x, co$x)
    expect_identical(ca$y, co$y)
    f <- Sys.glob(file.path(spots_dir, s, "official", "spatial", "tissue_positions*.csv"))[1]
    tp <- read.csv(f, header = !grepl("_list.csv$", f))
    names(tp) <- c("barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col")
    tp <- tp[match(rownames(md), tp$barcode), ]
    expect_identical(md$array_row, as.integer(tp$array_row))
    expect_identical(md$array_col, as.integer(tp$array_col))
    # Image built as Seurat builds it, with the same full-resolution spot size
    expect_s4_class(srt[["slice1"]], "VisiumV2")
    expect_equal(srt[["slice1"]]@scale.factors$spot, pos@scale.factors$spot)
    # Counts. Load10X_Spatial() keeps only gene expression; ours also holds
    # antibody capture features (gene + protein files), so compare Seurat's rows.
    # identical() rather than expect_identical(): on a mismatch, testthat's
    # diff of two multi-million-element vectors takes many minutes.
    B <- SeuratObject::LayerData(off, layer = "counts")
    A <- SeuratObject::LayerData(srt, layer = "counts")
    rownames(A) <- rownames(srt)
    expect_true(all(rownames(B) %in% rownames(A)))
    A <- A[rownames(B), colnames(A)]
    B <- B[, colnames(A)]
    expect_true(identical(A@i, B@i) && identical(A@p, B@p) && identical(A@x, B@x))
  })
}
