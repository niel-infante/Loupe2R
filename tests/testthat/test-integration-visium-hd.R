# Opt-in: cloupe_to_seurat() against the official Space Ranger output for the
# public 10x Visium HD Human Colorectal Cancer sample (8 um bins, Space Ranger
# 4.0.1). Not run by default (the .cloupe is 7.7 GB). Get the data with
# Loupe2Py's paper/00_download.sh table1, then:
#   LOUPE2R_TEST_DIR=<data>/crc_dataset Rscript -e "devtools::test()"
# <data>/crc_dataset holds cloupe_008um.cloupe and binned_outputs/square_008um/.
#
# Every comparison is exact: the .cloupe holds the same counts, positions and
# analysis Space Ranger wrote, so anything short of equality is a bug. The
# expected values in fixtures/crc_008um_expected.json come from Space
# Ranger's own output (Loupe2Py/tests/fixtures/make_fixtures.py).

test_dir <- Sys.getenv("LOUPE2R_TEST_DIR", unset = "")
skip_if_not(nzchar(test_dir), "Set LOUPE2R_TEST_DIR to run the Visium HD integration test")

cloupe_file  <- file.path(test_dir, "cloupe_008um.cloupe")
official_dir <- file.path(test_dir, "binned_outputs", "square_008um")
skip_if_not(file.exists(cloupe_file), paste("cloupe_008um.cloupe not found in", test_dir))
skip_if_not(dir.exists(official_dir), paste("binned_outputs/square_008um not found in", test_dir))
skip_if_not_installed("arrow")
skip_if_not_installed("digest")
skip_if_not_installed("hdf5r")

fx <- jsonlite::read_json(test_path("fixtures", "crc_008um_expected.json"), simplifyVector = TRUE)
srt <- suppressMessages(cloupe_to_seurat(cloupe_file, include_image = FALSE))
md <- srt[[]]

test_that("cloupe_to_seurat matches the public fixture", {
  counts <- SeuratObject::LayerData(srt, layer = "counts")
  expect_equal(ncol(srt), fx$n_barcodes)
  expect_equal(nrow(srt), fx$n_features)
  expect_equal(length(counts@x), fx$nnz)
  expect_equal(sum(counts@x), fx$total_counts)
  expect_equal(sum(md$nCount_Spatial), fx$total_counts)
  # radix = byte order, as Python's sorted(); locale collation would differ
  digest_bc <- digest::digest(paste(sort(colnames(srt), method = "radix"), collapse = "\n"),
                              algo = "sha256", serialize = FALSE)
  expect_identical(digest_bc, fx$barcode_set_sha256)
  expect_identical(Seurat::Misc(srt, "bin_size_um"), fx$bin_size_um)
  expect_equal(sum(!md$sr_in_secondary_analysis), fx$n_excluded_from_analysis)
  fmt <- Seurat::Misc(srt, "cloupe_format_info")
  expect_identical(fmt$container, fx$cloupe_format_info$container)
  expect_identical(fmt$matrix, fx$cloupe_format_info$matrix)
})

test_that("counts are identical to the official filtered matrix", {
  off <- Seurat::Read10X_h5(file.path(official_dir, "filtered_feature_bc_matrix.h5"))
  # Seurat turns "_" into "-" in feature names
  expect_identical(rownames(srt), gsub("_", "-", rownames(off)))
  expect_setequal(colnames(off), colnames(srt))
  B <- off[, colnames(srt)]
  A <- SeuratObject::LayerData(srt, layer = "counts")
  expect_identical(A@p, B@p)
  expect_identical(A@i, B@i)
  expect_identical(A@x, B@x)
})

test_that("positions and grid indices are identical to the official ones", {
  pos <- as.data.frame(arrow::read_parquet(file.path(official_dir, "spatial", "tissue_positions.parquet")))
  pos <- pos[match(rownames(md), pos$barcode), ]
  expect_false(anyNA(pos$barcode))
  expect_identical(md$pxl_row_in_fullres, as.numeric(pos$pxl_row_in_fullres))
  expect_identical(md$pxl_col_in_fullres, as.numeric(pos$pxl_col_in_fullres))
  expect_identical(md$array_row, as.integer(pos$array_row))
  expect_identical(md$array_col, as.integer(pos$array_col))
})

test_that("clusterings and UMAP match Space Ranger's analysis", {
  analysis <- file.path(official_dir, "analysis")
  colmap <- unlist(Seurat::Misc(srt, "cloupe_column_names"))
  for (name in fx$clusterings) {
    off <- read.csv(file.path(analysis, "clustering", name, "clusters.csv"), stringsAsFactors = FALSE)
    want <- if (endsWith(name, "graphclust")) "Graph-based" else
      sprintf("(K=%s)", sub("^gene_expression_kmeans_(\\d+)_clusters$", "\\1", name))
    col <- names(colmap)[if (want == "Graph-based") colmap == want else endsWith(colmap, want)][1]
    lab <- md[[col]]
    names(lab) <- rownames(md)
    expect_setequal(names(lab)[is.na(lab)], setdiff(rownames(md), off$Barcode))
    ours <- as.integer(sub("^Cluster ", "", as.character(lab[off$Barcode])))
    expect_identical(ours, as.integer(off$Cluster), label = name)
  }
  u <- read.csv(file.path(analysis, "umap", "gene_expression_2_components", "projection.csv"))
  e <- SeuratObject::Embeddings(srt, "umap")
  expect_equal(nrow(u), fx$n_umap_rows)
  expect_setequal(rownames(e)[apply(is.na(e), 1, all)], setdiff(rownames(e), u$Barcode))
  expect_lt(max(abs(e[u$Barcode, ] - as.matrix(u[, 2:3]))), 1e-12)   # CSV text round-off only
})
