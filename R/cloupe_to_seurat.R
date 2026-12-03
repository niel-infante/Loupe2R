#' Import a 10x Genomics .cloupe file into a Seurat object
#'
#' Calls the Python package \href{https://github.com/niel-infante/Loupe2Py/tree/main/cloupe_extract}{cloupe_extract}
#' (the shared .cloupe extraction core also used by loupe2py, this package's
#' Python/AnnData sibling) via reticulate to read the .cloupe binary, then
#' assembles a Seurat object with the count matrix, spatial coordinates,
#' tissue image, UMAP embedding, and Spaceranger cluster labels.
#'
#' @param cloupe_path   Path to the .cloupe file.
#' @param sample_name   Sample name stored in \code{orig.ident}. NULL (default)
#'                      derives the name from the .cloupe filename.
#' @param assay_name    Name for the Seurat assay (default "Spatial").
#' @param slice_name    Name for the image slot (default "slice1").
#' @param include_image Whether to extract and embed the tissue image.
#' @param outdir        If given, also write the extracted data to this
#'                      directory as Space Ranger-convention files (see
#'                      \code{cloupe_extract.write_cloupe_data()}). Not needed
#'                      to build the object, which is assembled entirely in
#'                      memory; useful for interchange or debugging.
#' @param keep_files    If TRUE and outdir is NULL, write those files to a new
#'                      temporary directory and keep it (its path is
#'                      reported).
#' @param condaenv      Name of conda environment to activate before extraction
#'                      (NULL = use current reticulate Python). Set this to
#'                      whichever environment has \code{cloupe_extract} installed
#'                      if you have not otherwise configured reticulate.
#' @param version_check If TRUE (default), abort with an error when the file's
#'                      internal .cloupe format version(s) haven't been
#'                      validated against real paired SpaceRanger output.
#'                      Set to FALSE to proceed anyway (a warning is still
#'                      raised and the detected versions are still stashed via
#'                      \code{Seurat::Misc(srt, "cloupe_format_info")}) -- you
#'                      are then responsible for independently verifying the
#'                      result before trusting it.
#' @param px_per_bin    Target tissue-image resolution, as output pixels per
#'                      finest-grid bin (or per nominal 10um cell for
#'                      cell-segmentation-mode files). Default 4 keeps the
#'                      reconstructed image well clear of both a Python-side
#'                      crash (Pillow's decompression-bomb guard tripping on
#'                      reload) and an R-side one (the image is held in R as
#'                      a double-precision array, and a very large one hits
#'                      R's vector memory limit) -- full
#'                      native-resolution reconstruction can be several
#'                      billion pixels for a large capture area and is a real
#'                      crash risk on both sides. Pass NULL for the old,
#'                      only-ever behavior: full native resolution, no
#'                      resize. Ignored when \code{include_image = FALSE}.
#'
#' @param include_segmentation For cell-segmentation \code{.cloupe} files:
#'                      also import the exact cell outlines -- coordinate-for-
#'                      coordinate Space Ranger's own cell_segmentations.geojson
#'                      -- stored the way Seurat's own Visium HD loader
#'                      (\code{Load10X_Spatial(bin.size = "polygons")}) stores
#'                      them: as boundary \code{"segmentations"} of the image,
#'                      for \code{SpatialDimPlot(srt, plot_segmentations =
#'                      TRUE)}. With \code{include_image = FALSE} they go into an
#'                      FOV of the same name instead, for \code{ImageDimPlot()}.
#'                      Needs the \pkg{sf} package (as Seurat's loader does);
#'                      about 10 s and 90 MB per 150,000 cells. Ignored for
#'                      binned files. Default TRUE.
#'
#' @param layout_check  If TRUE (default), abort for data layouts not handled
#'                      correctly yet: several libraries in one file
#'                      (\code{spaceranger aggr}), and standard 55 um Visium
#'                      spots on a slide type without a grid table (grid
#'                      indices \code{array_row}/\code{array_col} can't be
#'                      recovered; Visium v1 and CytAssist 6.5 mm and 11 mm slides are
#'                      supported). FALSE reads them anyway, at your own
#'                      risk; the error message says what is wrong.
#'
#' @return A Seurat object with metadata columns \code{orig.ident},
#'   \code{percent.mt}, \code{in_tissue}, \code{array_row},
#'   \code{array_col}, \code{pxl_row_in_fullres}, \code{pxl_col_in_fullres}
#'   in addition to the standard \code{nFeature_Spatial} and
#'   \code{nCount_Spatial} fields; Space Ranger clusterings as factors
#'   (prefix \code{sr_}, levels in the file's own order);
#'   \code{sr_in_secondary_analysis}; and any Loupe Browser cell tracks as
#'   factors with every label exactly as stored. Barcodes Space Ranger
#'   excluded from secondary analysis keep their counts and positions but have
#'   \code{NA} embeddings and cluster labels. \code{Misc()} holds
#'   \code{cloupe_format_info}, \code{cloupe_provenance},
#'   \code{bin_size_um} and \code{cloupe_column_names} (original names of
#'   the clustering and cell-track columns).
#'
#' @details The \code{.cloupe} file is read entirely in memory by
#'   \code{cloupe_extract}'s \code{read_cloupe()} and converted directly;
#'   nothing goes through intermediate text files. Up to Loupe2R 0.7.0 the
#'   data went through CSV and MTX text files, which took minutes on a large
#'   file, rounded positions to 4 decimals, and mangled labels (a comma
#'   split a column; \code{"01"} became 1).
#'
#' @examples
#' \dontrun{
#' library(reticulate)
#' use_condaenv("loupe2py", required = TRUE)  # any env with `cloupe_extract` installed
#'
#' srt <- cloupe_to_seurat("path/to/sample.cloupe")
#' SpatialFeaturePlot(srt, features = "nCount_Spatial")
#' }
#'
#' @export
#' @importFrom methods new
#' @importClassesFrom Matrix dgCMatrix
cloupe_to_seurat <- function(
  cloupe_path,
  sample_name   = NULL,
  assay_name    = "Spatial",
  slice_name    = "slice1",
  include_image = TRUE,
  outdir        = NULL,
  keep_files    = FALSE,
  condaenv      = NULL,
  version_check = TRUE,
  px_per_bin    = 4,
  include_segmentation = TRUE,
  layout_check  = TRUE
) {
  if (!is.null(condaenv))
    reticulate::use_condaenv(condaenv, required = TRUE)

  cloupe_path <- normalizePath(path.expand(cloupe_path), mustWork = TRUE)
  cloupe_extract <- .import_cloupe_extract()

  # Read the whole file in memory (cloupe_extract prints an up-front time
  # and memory estimate, and per-step progress; extra_bytes_per_nonzero = 8
  # makes the memory estimate include R's own copy of the counts, whose
  # values are double, and extra_bytes_per_cell what Seurat's segmentation
  # objects and their validation cost: ~8 GB transient for the 1.3M cells of
  # the 11 mm Visium HD file). version_check = TRUE (default) raises
  # a Python UnvalidatedFormatVersionError -- propagated by reticulate as an
  # R error -- if the file reports a .cloupe format version outside the
  # validated set. px_per_bin = NULL becomes Python None: native resolution.
  d <- cloupe_extract$read_cloupe(
    cloupe_path, include_image = include_image, version_check = version_check,
    px_per_bin = px_per_bin, include_boundaries = include_segmentation,
    layout_check = layout_check, extra_bytes_per_nonzero = 8L,
    extra_bytes_per_cell = if (include_segmentation) 6000L else 0L
  )

  if (is.null(outdir) && keep_files) outdir <- tempfile(pattern = "cloupe_")
  if (!is.null(outdir)) {
    cloupe_extract$write_cloupe_data(d, outdir)
    message("Wrote extracted files to ", outdir)
  }

  message("Building Seurat object...")
  if (include_image && !reticulate::py_to_r(d$has_image))
    warning("No tissue image found in this .cloupe file ",
            "(or Pillow is not installed: pip install Pillow)", call. = FALSE)
  sname <- if (!is.null(sample_name)) sample_name else .derive_sample_name(cloupe_path)
  srt <- .seurat_from_cloupe_data(d, sname, assay_name = assay_name,
                                  slice_name = slice_name)

  message(sprintf(
    "Done!  %d genes x %d spots  |  assay: %s  |  image: %s",
    nrow(srt), ncol(srt), assay_name,
    if (slice_name %in% Seurat::Images(srt)) slice_name else "none"
  ))
  srt
}
