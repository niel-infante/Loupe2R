# Opt-in: cloupe_to_seurat() against the official Space Ranger output for the
# public 10x Visium HD Human Kidney FFPE cell-segmentation sample (Space
# Ranger 4.0.1). Not run by default (the .cloupe is 3.3 GB). Get the data
# with Loupe2Py's paper/00_download.sh table1, then:
#   LOUPE2R_CELLSEG_TEST_DIR=<data>/kidney_cellseg Rscript -e "devtools::test()"
# The directory holds cloupe_cell.cloupe and segmented_outputs/ (or
# official/segmented_outputs/) with cell_segmentations.geojson and
# filtered_feature_cell_matrix.h5 (or the filtered_feature_cell_matrix/ MTX
# directory). Every comparison is exact.

test_dir <- Sys.getenv("LOUPE2R_CELLSEG_TEST_DIR", unset = "")
skip_if_not(nzchar(test_dir), "Set LOUPE2R_CELLSEG_TEST_DIR to run the cell-segmentation integration test")

cloupe_file <- file.path(test_dir, "cloupe_cell.cloupe")
seg_dirs <- c(file.path(test_dir, "segmented_outputs"), file.path(test_dir, "official", "segmented_outputs"))
seg_dir <- seg_dirs[file.exists(file.path(seg_dirs, "cell_segmentations.geojson"))][1]
skip_if_not(file.exists(cloupe_file), paste("cloupe_cell.cloupe not found in", test_dir))
skip_if(is.na(seg_dir), paste("no segmented_outputs/cell_segmentations.geojson under", test_dir))
skip_if_not_installed("sf")
skip_if_not_installed("digest")

fx <- jsonlite::read_json(test_path("fixtures", "kidney_cell_expected.json"), simplifyVector = TRUE)
srt <- suppressMessages(cloupe_to_seurat(cloupe_file, include_image = FALSE))
md <- srt[[]]

# Official polygons, planar (GeoJSON pixel coordinates are not lon/lat).
old_s2 <- suppressMessages(sf::sf_use_s2(FALSE))
geo <- sf::st_read(file.path(seg_dir, "cell_segmentations.geojson"), quiet = TRUE)
geo$barcode <- sprintf("cellid_%09d-1", as.integer(geo$cell_id))

test_that("cloupe_to_seurat matches the public fixture", {
  counts <- SeuratObject::LayerData(srt, layer = "counts")
  expect_equal(ncol(srt), fx$n_barcodes)
  expect_equal(nrow(srt), fx$n_features)
  expect_equal(length(counts@x), fx$nnz)
  expect_equal(sum(counts@x), fx$total_counts)
  digest_bc <- digest::digest(paste(sort(colnames(srt), method = "radix"), collapse = "\n"),
                              algo = "sha256", serialize = FALSE)
  expect_identical(digest_bc, fx$barcode_set_sha256)
  expect_equal(sum(!md$sr_in_secondary_analysis), fx$n_excluded_from_analysis)
})

test_that("counts are identical to the official filtered matrix", {
  h5 <- file.path(seg_dir, "filtered_feature_cell_matrix.h5")
  off <- if (file.exists(h5) && requireNamespace("hdf5r", quietly = TRUE)) {
    Seurat::Read10X_h5(h5)
  } else {
    m <- file.path(seg_dir, "filtered_feature_cell_matrix")
    Seurat::ReadMtx(mtx = file.path(m, "matrix.mtx.gz"), cells = file.path(m, "barcodes.tsv.gz"),
                    features = file.path(m, "features.tsv.gz"))
  }
  expect_setequal(colnames(off), colnames(srt))
  B <- off[, colnames(srt)]
  A <- SeuratObject::LayerData(srt, layer = "counts")
  expect_identical(A@p, B@p)
  expect_identical(A@i, B@i)
  expect_identical(A@x, as.numeric(B@x))
})

test_that("cell positions are the centroids of the official polygons", {
  cen <- suppressWarnings(sf::st_coordinates(sf::st_centroid(sf::st_geometry(geo))))
  i <- match(rownames(md), geo$barcode)
  expect_false(anyNA(i))
  expect_lt(max(abs(md$pxl_col_in_fullres - cen[i, "X"])), 1e-9)
  expect_lt(max(abs(md$pxl_row_in_fullres - cen[i, "Y"])), 1e-9)
})

test_that("cell polygons are vertex-for-vertex the official ones", {
  seg <- srt[["slice1"]][["segmentations"]]
  mine <- SeuratObject::GetTissueCoordinates(seg)              # x, y, cell; polygon by polygon
  ref <- sf::st_coordinates(sf::st_geometry(geo))
  ref <- data.frame(x = ref[, "X"], y = ref[, "Y"], cell = geo$barcode[ref[, "L2"]])
  mc <- factor(mine$cell, levels = unique(mine$cell))
  expect_false(is.unsorted(as.integer(mc)))
  expect_setequal(levels(mc), colnames(srt))
  ref <- ref[ref$cell %in% levels(mc), ]
  rf <- factor(ref$cell, levels = levels(mc))
  o <- order(as.integer(rf), seq_len(nrow(ref)))
  ref <- ref[o, ]
  expect_identical(tabulate(as.integer(mc), nlevels(mc)), tabulate(as.integer(rf[o]), nlevels(mc)))
  expect_identical(mine$x, ref$x)
  expect_identical(mine$y, ref$y)
})

suppressMessages(sf::sf_use_s2(old_s2))
