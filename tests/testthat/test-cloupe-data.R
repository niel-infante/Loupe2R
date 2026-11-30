# .seurat_from_cloupe_data() and its conversion helpers, on a synthetic
# cloupe_extract CloupeData built in Python -- no real .cloupe file needed,
# only a Python environment with cloupe_extract (skipped otherwise).
#
# Labels are deliberately hostile to CSV and type inference: up to 0.7.0
# they went through an unquoted CSV and read.csv() type inference (a comma
# split a column, "01" became 1). They must now arrive exactly as stored.

skip_if_no_cloupe_extract <- function() {
  skip_if_not(reticulate::py_available(initialize = TRUE) &&
                reticulate::py_module_available("cloupe_extract"),
              "Python with cloupe_extract not available")
}

hostile <- c("01", "Tumor, invasive", "He said \"hi\"", "multi\nline",
             "Ünïcødé ✓", "NA", "TRUE")

make_synthetic_cloupe_data <- function() {
  reticulate::py_run_string('
import numpy as np, scipy.sparse
from cloupe_extract.model import CloupeData, Labels
HOSTILE = ["01", "Tumor, invasive", "He said \\"hi\\"", "multi\\nline",
           "\\u00dcn\\u00efc\\u00f8d\\u00e9 \\u2713", "NA", "TRUE"]
img = np.zeros((5, 4, 3), dtype=np.uint8)
img[:, :, 0] = np.arange(5)[:, None] * 50          # row gradient in red
img[:, :, 2] = 255
_cloupe_test_data = CloupeData(
    counts=scipy.sparse.csc_matrix(np.array([[1, 0, 2], [0, 3, 0], [4, 0, 5]], dtype=np.int32)),
    barcodes=["bc1", "bc2", "bc3"],
    feature_ids=["G1", "G2", "G3"],
    feature_names=["Gene1", "Gene1", "MT-CO1"],
    feature_types=["Gene Expression"] * 3,
    pxl_row=np.array([100.0, 200.0, 300.0]),
    pxl_col=np.array([10.123456789, 20.5, 30.25]),
    array_row=np.array([1, 3, 5], dtype=np.int32),
    array_col=np.array([2, 4, 6], dtype=np.int32),
    has_spatial=True,
    scalefactors={"tissue_hires_scalef": 0.01, "tissue_lowres_scalef": 0.01,
                  "fiducial_diameter_fullres": 32.0, "spot_diameter_fullres": 32.0,
                  "microns_per_pixel": 0.25, "bin_size_um": 8.0},
    image=img,
    embeddings={"UMAP": np.array([[1.0, 2.0], [3.0, 4.0], [np.nan, np.nan]])},
    in_secondary_analysis=np.array([True, True, False]),
    clusterings={"Graph-based": Labels(np.array([1, 0, -1], dtype=np.int32),
                                       ["Cluster 1", "Cluster 2", "Cluster 10"])},
    celltracks={"Pathologist, v2": Labels(np.array([0, 1, 6], dtype=np.int32), HOSTILE),
                "Region": Labels(np.array([3, -1, 4], dtype=np.int32), HOSTILE)},
    format_info={"versions": {"container": "9.0.0"}, "warnings": [],
                 "provenance": {"sample_name": "S1", "pipeline_version": None}},
)
', convert = FALSE)
  reticulate::import_main(convert = FALSE)$`_cloupe_test_data`
}

test_that("count matrix arrives exactly as a dgCMatrix", {
  skip_if_no_cloupe_extract()
  srt <- .seurat_from_cloupe_data(make_synthetic_cloupe_data(), "S1")
  m <- SeuratObject::LayerData(srt, assay = "Spatial", layer = "counts")
  expect_s4_class(m, "dgCMatrix")
  expect_equal(unname(as.matrix(m)), matrix(c(1, 0, 4, 0, 3, 0, 2, 0, 5), 3))
  expect_equal(colnames(m), c("bc1", "bc2", "bc3"))
  expect_equal(rownames(m), c("Gene1", "Gene1.1", "MT-CO1"))  # make.unique, as ReadMtx did
  expect_equal(unname(srt$percent.mt), c(80, 0, 500 / 7))
})

test_that("nCount/nFeature are exactly what Seurat's own CalcN() gives, without its copy", {
  skip_if_no_cloupe_extract()
  srt <- .seurat_from_cloupe_data(make_synthetic_cloupe_data(), "S1")
  m <- SeuratObject::LayerData(srt, assay = "Spatial", layer = "counts")
  ref <- SeuratObject::CreateSeuratObject(m, assay = "Spatial")[[]]
  expect_identical(srt[[]][, c("orig.ident", "nCount_Spatial", "nFeature_Spatial")][, -1],
                   ref[, c("nCount_Spatial", "nFeature_Spatial")])
  expect_identical(colnames(srt[[]])[1:3], c("orig.ident", "nCount_Spatial", "nFeature_Spatial"))
  # the option is restored afterwards
  expect_null(getOption("Seurat.object.assay.calcn"))
})

test_that(".create_seurat_no_copy is identical to CreateSeuratObject, and shares the matrix", {
  set.seed(1)
  m <- Matrix::rsparsematrix(50, 40, 0.2, rand.x = function(n) as.double(sample(1:5, n, TRUE)))
  dimnames(m) <- list(paste0("g", 1:50), paste0("c", 1:40))
  meta <- data.frame(nCount_Spatial = Matrix::colSums(m), nFeature_Spatial = diff(m@p),
                     x = 1:40, row.names = colnames(m))
  op <- options(Seurat.object.assay.calcn = FALSE)
  ref <- Seurat::CreateSeuratObject(counts = m, assay = "Spatial", meta.data = meta)
  options(op)
  got <- .create_seurat_no_copy(m, "Spatial", meta)
  expect_identical(got, ref)
  expect_identical(.Internal(address(got@assays$Spatial@layers$counts@x)),
                   .Internal(address(m@x)))  # no copy
  expect_null(getOption("Seurat.object.assay.calcn"))
})

test_that("percent.mt is exactly Seurat's PercentageFeatureSet()", {
  skip_if_no_cloupe_extract()
  srt <- .seurat_from_cloupe_data(make_synthetic_cloupe_data(), "S1")
  ref <- Seurat::PercentageFeatureSet(srt, pattern = "^MT-", assay = "Spatial")
  ref[is.na(ref)] <- 0
  expect_identical(srt$percent.mt, ref)
})

test_that("positions are exact (no 4-decimal rounding)", {
  skip_if_no_cloupe_extract()
  srt <- .seurat_from_cloupe_data(make_synthetic_cloupe_data(), "S1")
  expect_identical(unname(srt$pxl_col_in_fullres), c(10.123456789, 20.5, 30.25))
  expect_identical(unname(srt$array_row), c(1L, 3L, 5L))
})

test_that("cell-track labels arrive exactly, as factors in file order", {
  skip_if_no_cloupe_extract()
  srt <- .seurat_from_cloupe_data(make_synthetic_cloupe_data(), "S1")
  path <- srt$Pathologist..v2
  expect_s3_class(path, "factor")
  expect_identical(as.character(unname(path)), c("01", "Tumor, invasive", "TRUE"))
  expect_identical(levels(path), hostile)            # "NA" is a level, not missing
  region <- unname(srt$Region)
  expect_identical(as.character(region[c(1, 3)]), c("multi\nline", hostile[5]))
  expect_true(is.na(region[2]))
  expect_identical(Seurat::Misc(srt, "cloupe_column_names")$Pathologist..v2,
                   "Pathologist, v2")
})

test_that("clusterings keep file order and NA for excluded barcodes", {
  skip_if_no_cloupe_extract()
  srt <- .seurat_from_cloupe_data(make_synthetic_cloupe_data(), "S1")
  cl <- srt$sr_Graph.based
  expect_identical(levels(cl), c("Cluster 1", "Cluster 2", "Cluster 10"))
  expect_identical(as.character(unname(cl[1:2])), c("Cluster 2", "Cluster 1"))
  expect_true(is.na(cl[3]))
  expect_identical(unname(srt$sr_in_secondary_analysis), c(TRUE, TRUE, FALSE))
  emb <- Seurat::Embeddings(srt, "umap")
  expect_true(all(is.na(emb[3, ])))
  expect_equal(unname(emb[1, ]), c(1, 2))
})

test_that("tissue image converts blockwise to the readPNG layout", {
  skip_if_no_cloupe_extract()
  d <- make_synthetic_cloupe_data()
  img <- .image_from_py(d$image, rows_per_block = 2L)   # forces 3 blocks
  expect_identical(dim(img), c(5L, 4L, 3L))
  expect_equal(img[, 1, 1], (0:4) * 50 / 255)
  expect_true(all(img[, , 3] == 1))
  srt <- .seurat_from_cloupe_data(d, "S1")
  expect_true("slice1" %in% Seurat::Images(srt))
  expect_equal(Seurat::Misc(srt, "cloupe_provenance"), list(sample_name = "S1"))
  expect_equal(Seurat::Misc(srt, "bin_size_um"), 8)
})

test_that(".factor_from_labels falls back to character for duplicate categories", {
  skip_if_no_cloupe_extract()
  model <- reticulate::import("cloupe_extract.model", convert = FALSE)
  np <- reticulate::import("numpy", convert = FALSE)
  lab <- model$Labels(np$array(c(0L, 1L, -1L), dtype = "int32"), list("a", "a"))
  expect_identical(.factor_from_labels(lab), c("a", "a", NA))
})

add_synthetic_boundaries <- function() {
  reticulate::py_run_string('
import numpy as np
from cloupe_extract.model import CellBoundaries
_cloupe_test_data.cell_boundaries = CellBoundaries(
    barcode_index=np.array([0, 1], dtype=np.int32),        # bc1, bc2 (bc3 has none)
    offsets=np.array([0, 4, 9], dtype=np.int64),
    x=np.array([8, 12, 10, 8, 18, 22, 22, 18, 18], dtype=float),
    y=np.array([98, 98, 102, 98, 198, 198, 202, 202, 198], dtype=float))
', convert = FALSE)
}

check_polygons <- function(seg) {
  seg <- as.data.frame(seg)
  expect_setequal(unique(seg$cell), c("bc1", "bc2"))
  # Same polygon; SeuratObject/sp may reverse the ring's winding direction
  # (its own orientation convention), so compare vertex sets, not order.
  bc2 <- seg[seg$cell == "bc2", ]
  expect_setequal(paste(bc2$x, bc2$y), c("18 198", "22 198", "22 202", "18 202"))
}

test_that("cell-segmentation polygons go into the image, as Seurat's own loader does", {
  skip_if_no_cloupe_extract()
  skip_if_not_installed("sf")
  d <- make_synthetic_cloupe_data()
  add_synthetic_boundaries()
  srt <- .seurat_from_cloupe_data(d, "S1")
  expect_identical(Seurat::Images(srt), "slice1")
  img <- srt[["slice1"]]
  expect_s4_class(img, "VisiumV2")
  expect_setequal(SeuratObject::Boundaries(img), c("segmentations", "centroids"))
  check_polygons(SeuratObject::GetTissueCoordinates(img, which = "segmentations"))
  cen <- SeuratObject::GetTissueCoordinates(img, which = "centroids")
  expect_equal(nrow(cen), 3)                                  # every cell with a position
  p <- Seurat::SpatialDimPlot(srt, group.by = "sr_Graph.based", plot_segmentations = TRUE)
  expect_no_error(ggplot2::ggplot_build(p))
  expect_false(reticulate::py_to_r(d$has_cell_boundaries))  # Python copy released
})

test_that("without an image, cell-segmentation polygons go into an FOV", {
  skip_if_no_cloupe_extract()
  skip_if_not_installed("sf")
  d <- make_synthetic_cloupe_data()
  add_synthetic_boundaries()
  reticulate::py_set_attr(d, "image", NULL)
  srt <- .seurat_from_cloupe_data(d, "S1")
  fov <- srt[["slice1"]]
  expect_s4_class(fov, "FOV")
  check_polygons(SeuratObject::GetTissueCoordinates(fov, which = "segmentations"))
  p <- Seurat::ImageDimPlot(srt, fov = "slice1", boundaries = "segmentations")
  expect_no_error(ggplot2::ggplot_build(p))
})
