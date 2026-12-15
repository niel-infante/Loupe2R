# Conversion of cloupe_extract's in-memory CloupeData (Python, via
# reticulate) into a Seurat object. Split out of cloupe_to_seurat() so it can
# be tested on synthetic CloupeData without a real .cloupe file.
#
# Every Python value is converted explicitly (the module is imported with
# convert = FALSE): automatic conversion would copy whole large arrays at
# once, and reticulate's own scipy -> dgCMatrix conversion rejects int32
# count data outright ("'x' slot is not of type double").

.py <- function(x) reticulate::py_to_r(x)

#' Import cloupe_extract without automatic conversion of results
#' @noRd
.import_cloupe_extract <- function() {
  tryCatch(
    reticulate::import("cloupe_extract", convert = FALSE),
    error = function(e) stop(
      "Failed to import cloupe_extract. Install it with:\n",
      "  pip install \"cloupe_extract @ git+https://github.com/niel-infante/Loupe2Py.git#subdirectory=cloupe_extract\"\n",
      "into the Python environment reticulate will use (numpy, scipy, and\n",
      "Pillow are pulled in automatically as cloupe_extract dependencies; no\n",
      "separate cloupe-parser install or path configuration is needed). This\n",
      "is also installed automatically if you instead `pip install loupe2py`\n",
      "(the Python/AnnData sibling package, which depends on cloupe_extract).\n\n",
      "Original error: ", conditionMessage(e),
      call. = FALSE
    )
  )
}

#' CloupeData's count matrix (scipy CSC, features x barcodes) -> dgCMatrix
#'
#' Built from its three arrays rather than by reticulate's conversion, which
#' requires float64 data. Indices are 0-based in both scipy and dgCMatrix.
#'
#' Memory: the arrays come across one at a time, and every Python reference
#' to each is dropped (and R's gc() run, which fires reticulate's finalizers)
#' as soon as R has its own copy -- including the CloupeData's own `counts`
#' attribute, which is set to None. So the Python and R copies of the
#' matrix never coexist in full; on a 216M-nonzero matrix that is the
#' difference between a ~2 GB and a ~4 GB overlap.
#' @noRd
.dgc_from_py_csc <- function(d, rownames, colnames) {
  csc <- d$counts
  dims <- as.integer(unlist(.py(csc$shape)))
  i_py <- csc$indices
  p_py <- csc$indptr
  x_py <- csc$data
  reticulate::py_set_attr(d, "counts", NULL)
  rm(csc)
  # 1-D numpy arrays arrive as 1-D R arrays (with a dim attribute), which
  # dgCMatrix slots reject; drop it in place rather than copying.
  i <- .py(i_py); rm(i_py); dim(i) <- NULL
  p <- .py(p_py); rm(p_py); dim(p) <- NULL
  invisible(gc())
  x <- .py(x_py); rm(x_py); dim(x) <- NULL
  invisible(gc())
  storage.mode(x) <- "double"
  storage.mode(i) <- "integer"
  storage.mode(p) <- "integer"
  methods::new("dgCMatrix", i = i, p = p, x = x, Dim = dims,
               Dimnames = list(rownames, colnames))
}

#' CreateSeuratObject(counts = mat, meta.data = meta), without copying mat
#'
#' CreateSeuratObject() copies the whole count matrix: SeuratObject's
#' LayerData<- always subsets a new layer (value[fmatch, cmatch]), even by
#' identity indices, so the input and its copy coexist -- 18.6 GB on the
#' 773M-nonzero 11 mm Visium HD file (SeuratObject 5.4.0). Instead the object
#' is created around an empty matrix with the same dimensions and names
#' (cheap to subset), and the counts go into the layer directly, without
#' dimnames, which is exactly how LayerData<- stores them. The result is
#' identical() to the plain call (tested in test-cloupe-data.R), and
#' CreateSeuratObject()'s own nCount/nFeature step is skipped as in the
#' plain path (`meta` carries them). Falls back to the plain call if this
#' SeuratObject builds something other than an Assay5 with a single
#' "counts" layer.
#' @noRd
.create_seurat_no_copy <- function(mat, assay, meta) {
  op <- options(Seurat.object.assay.calcn = FALSE)
  on.exit(options(op))
  empty <- methods::new("dgCMatrix", i = integer(0), p = integer(ncol(mat) + 1L),
                        x = numeric(0), Dim = dim(mat), Dimnames = dimnames(mat))
  srt <- Seurat::CreateSeuratObject(counts = empty, assay = assay, meta.data = meta)
  a <- srt@assays[[assay]]
  if (!methods::is(a, "Assay5") || !identical(names(a@layers), "counts") ||
      !identical(dim(a@layers$counts), dim(mat))) {
    return(Seurat::CreateSeuratObject(counts = mat, assay = assay, meta.data = meta))
  }
  stored <- mat
  stored@Dimnames <- list(NULL, NULL)
  srt@assays[[assay]]@layers$counts <- stored
  methods::validObject(srt@assays[[assay]])
  srt
}

#' Python uint8 image (height, width, 3) -> R double array in [0, 1]
#'
#' Converted in blocks of rows, so R's peak is the final double array plus
#' one small block, matching what estimate_image_memory()'s
#' r_reload_peak_gb models -- not that plus a full-size integer copy.
#' Same layout and value range png::readPNG() produced before.
#' @noRd
.image_from_py <- function(img, rows_per_block = 512L) {
  shape <- as.integer(unlist(.py(img$shape)))
  builtins <- reticulate::import_builtins(convert = FALSE)
  out <- array(0, dim = shape)
  for (r0 in seq(0L, shape[1] - 1L, by = rows_per_block)) {
    r1 <- min(r0 + rows_per_block, shape[1])
    block <- .py(img$`__getitem__`(builtins$slice(r0, r1)))
    out[(r0 + 1L):r1, , ] <- block / 255
  }
  out
}

#' cloupe_extract Labels (codes + categories) -> factor
#'
#' Labels are kept exactly as stored ("01" stays "01", commas and quotes
#' intact), levels in the file's own order, code -1 -> NA.
#' @noRd
.factor_from_labels <- function(labels) {
  codes <- as.integer(.py(labels$codes))
  cats <- as.character(unlist(.py(labels$categories)))
  idx <- codes + 1L
  idx[idx == 0L] <- NA_integer_
  if (anyDuplicated(cats)) {
    # Can't be factor levels; fall back to a plain character column.
    return(cats[idx])
  }
  structure(idx, levels = cats, class = "factor")
}

#' Cell-segmentation polygons (CloupeData$cell_boundaries) -> Segmentation
#'
#' The same object Seurat's own Visium HD loader builds
#' (Load10X_Spatial(bin.size = "polygons") -> Read10X_Segmentations() ->
#' CreateSegmentation(<sf>, compact = TRUE)), built without going through sf.
#' With compact = TRUE, SeuratObject's sf method only flattens the polygons
#' back to a data.frame(x, y, cell) -- one row per vertex, cell = the
#' polygon's barcode -- and passes that to the data.frame method, which
#' stores it as-is. We already hold exactly those vertex arrays, so we build
#' that data.frame directly: same columns, order and types, so the result is
#' identical() to the sf route (checked on the public Kidney sample), about
#' 1 s instead of ~5 s for ~150k cells (one sf polygon per cell, then
#' st_coordinates() to undo them).
#'
#' Coordinates are native full-resolution image pixels (x = column,
#' y = row), the frame of Space Ranger's cell_segmentations.geojson and of
#' pxl_col_in_fullres/pxl_row_in_fullres. Rings are closed (last vertex =
#' first), as in the GeoJSON.
#'
#' Not the same as a hand-built data.frame of another shape:
#' CreateSegmentation(<data.frame>, compact = TRUE) with other columns,
#' column order or a factor cell column could not be plotted --
#' SpatialDimPlot() and ImageDimPlot() failed ("non-numeric argument to
#' binary operator", "replacement has 1 row, data has 0"; SeuratObject
#' 5.4.0, Seurat 5.6.0) -- and compact = FALSE took ~20 s and ~0.8 GB.
#' @noRd
.segmentation_from_py <- function(d, barcodes) {
  b <- d$cell_boundaries
  bidx <- .py(b$barcode_index); dim(bidx) <- NULL
  offs <- .py(b$offsets); dim(offs) <- NULL
  x <- .py(b$x); dim(x) <- NULL
  y <- .py(b$y); dim(y) <- NULL
  n_vertices <- diff(offs)
  stopifnot(length(n_vertices) == length(bidx), sum(n_vertices) == length(x))
  coords <- data.frame(x = as.double(x), y = as.double(y),
                       cell = rep(barcodes[bidx + 1L], times = n_vertices),
                       stringsAsFactors = FALSE)
  SeuratObject::CreateSegmentation(coords, compact = TRUE)
}

#' Build the Seurat object from a (Python) CloupeData
#'
#' @param d             A cloupe_extract CloupeData Python object.
#' @param sample_name   Value for orig.ident.
#' @param assay_name    Assay name.
#' @param slice_name    Image slot name. Cell-segmentation polygons, if any,
#'                      go into this image (boundary "segmentations"), or,
#'                      without an image, into an FOV of this name.
#' @noRd
.seurat_from_cloupe_data <- function(d, sample_name, assay_name = "Spatial",
                                     slice_name = "slice1") {
  barcodes <- as.character(unlist(.py(d$barcodes)))
  feature_names <- as.character(unlist(.py(d$feature_names)))

  # Count matrix. Feature names made unique the same way Seurat::ReadMtx()
  # (unique.features = TRUE) did before.
  # (also frees the Python copy of the matrix as it goes; d$counts is None after)
  mat <- .dgc_from_py_csc(d, make.unique(feature_names), barcodes)

  pxl_row <- as.numeric(.py(d$pxl_row))
  pxl_col <- as.numeric(.py(d$pxl_col))
  # nCount/nFeature computed here, not by CreateSeuratObject(): its CalcN()
  # builds `counts > 0`, a logical copy of the whole matrix (8 bytes per
  # nonzero), just to count features -- on the 773M-nonzero 11 mm Visium HD
  # file that was the step that failed. The values, types and
  # column order are identical to Seurat's own; diff(p) counts nonzeros per
  # cell, which equals features detected because cloupe_extract stores no
  # explicit zeros.
  meta <- data.frame(
    nCount   = Matrix::colSums(mat),
    nFeature = diff(mat@p),
    in_tissue          = rep(1L, length(barcodes)),
    array_row          = as.integer(.py(d$array_row)),
    array_col          = as.integer(.py(d$array_col)),
    pxl_row_in_fullres = pxl_row,
    pxl_col_in_fullres = pxl_col,
    row.names          = barcodes
  )
  names(meta)[1:2] <- paste0(c("nCount_", "nFeature_"), assay_name)
  # percent.mt exactly as Seurat::PercentageFeatureSet() computes it
  # (colSums of the matching features / nCount * 100), but on `mat` itself:
  # PercentageFeatureSet() reads the counts through LayerData(), which
  # copies the whole matrix (a 9.3 GB transient on the 11 mm file).
  mt_features <- grep(pattern = .detect_mt_pattern(rownames(mat)), x = rownames(mat), value = TRUE)
  percent_mt <- Matrix::colSums(mat[mt_features, , drop = FALSE]) / meta[[1]] * 100
  srt <- .create_seurat_no_copy(mat, assay_name, meta)
  rm(mat)

  srt$orig.ident <- sample_name
  Seurat::Idents(srt) <- "orig.ident"
  srt[["percent.mt"]] <- percent_mt
  srt$percent.mt[is.na(srt$percent.mt)] <- 0

  # ------------------------------------------------------------------
  # Format-version provenance. With version_check = TRUE (default),
  # read_cloupe() already aborted if anything was unvalidated -- so warnings
  # here only appear when the caller explicitly passed version_check =
  # FALSE and accepted that risk.
  # ------------------------------------------------------------------
  fmt_info <- .py(d$format_info)
  if (length(fmt_info$warnings) > 0) {
    warning(
      "Unvalidated .cloupe format version(s) detected (proceeding because ",
      "version_check = FALSE):\n  ",
      paste(unlist(fmt_info$warnings), collapse = "\n  "),
      "\nExtraction proceeded, but you are responsible for independently ",
      "verifying results with extra scrutiny. See the package README for ",
      "the list of validated format versions.",
      call. = FALSE
    )
  }
  Seurat::Misc(srt, "cloupe_format_info") <- fmt_info$versions
  # What the file records about its own origin (sample name, pipeline,
  # image source). Space Ranger's version is NOT recorded in .cloupe files,
  # so pipeline_version is normally absent.
  if (!is.null(fmt_info$provenance)) {
    Seurat::Misc(srt, "cloupe_provenance") <- Filter(Negate(is.null), fmt_info$provenance)
  }
  # Multichannel fluorescence: the image is the colour composite; record
  # which channel got which colour.
  if (length(fmt_info$image_channels) > 1)
    Seurat::Misc(srt, "image_channels") <- fmt_info$image_channels
  sf <- .py(d$scalefactors)
  if (!is.null(sf[["bin_size_um"]])) {
    Seurat::Misc(srt, "bin_size_um") <- sf[["bin_size_um"]]
  }
  # 55 um Visium: which slide type's barcode -> grid table gave array_row/col.
  if (!is.null(fmt_info$spot_slide))
    Seurat::Misc(srt, "cloupe_spot_slide") <- fmt_info$spot_slide

  # ------------------------------------------------------------------
  # Cell-segmentation polygons (cell-segmentation files read with
  # include_boundaries). Stored the way Seurat's own Visium HD loader
  # stores them: as boundary "segmentations" of the image, next to
  # "centroids", for SpatialDimPlot(plot_segmentations = TRUE).
  # ------------------------------------------------------------------
  seg <- NULL
  if (.py(d$has_cell_boundaries)) {
    if (requireNamespace("sf", quietly = TRUE)) {
      t0 <- Sys.time()
      seg <- .segmentation_from_py(d, barcodes)
      reticulate::py_set_attr(d, "cell_boundaries", NULL)
      seg_secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    } else {
      warning("Package 'sf' is needed to import cell-segmentation polygons ",
              "(as for Seurat's own Load10X_Spatial()); install.packages(\"sf\"). ",
              "Continuing with cell centroids only.", call. = FALSE)
    }
  }
  has_pos <- is.finite(pxl_row) & is.finite(pxl_col)
  centroids_from_positions <- function() SeuratObject::CreateCentroids(
    data.frame(x = pxl_col[has_pos], y = pxl_row[has_pos], cell = barcodes[has_pos])
  )

  # ------------------------------------------------------------------
  # Tissue image
  # ------------------------------------------------------------------
  if (.py(d$has_spatial) && .py(d$has_image)) {
    img_arr  <- .image_from_py(d$image)
    reticulate::py_set_attr(d, "image", NULL)
    hires_sf <- sf[["tissue_hires_scalef"]]
    spot_d   <- sf[["spot_diameter_fullres"]]

    # Built exactly as Seurat's own loaders build them (Read10X_Image(image.type
    # = "VisiumV2") for bins and 55 um spots, Read10X_Segmentations() for
    # cells), so plotting behaves the same:
    #  - coordinates: raw full-resolution pixels, x = column, y = row;
    #  - scale factors in Read10X_ScaleFactors()' convention: spot (and
    #    fiducial) = the FULL-RESOLUTION diameter, hires/lowres = the embedded
    #    raster's scale. Seurat scales both at plot time.
    # Up to the JBT revision this used spot_d * hires_sf and fell back to a
    # VisiumV1 without spot.radius, which drew 55 um spots almost invisibly.
    scale_facs <- Seurat::scalefactors(
      spot     = spot_d,
      fiducial = spot_d,
      hires    = hires_sf,
      lowres   = sf[["tissue_lowres_scalef"]]
    )
    key <- paste0(slice_name, "_")
    image_obj <- if (!is.null(seg)) {
      # As Read10X_Segmentations() builds it
      methods::new("VisiumV2",
                   boundaries = list(segmentations = seg, centroids = centroids_from_positions()),
                   image = img_arr, scale.factors = scale_facs, assay = assay_name,
                   key = key, coords_x_orientation = "horizontal")
    } else {
      # As Read10X_Image(image.type = "VisiumV2") builds it
      coords <- data.frame(imagecol = pxl_col[has_pos], imagerow = pxl_row[has_pos],
                           row.names = barcodes[has_pos])
      fov <- SeuratObject::CreateFOV(coords, type = "centroids", radius = spot_d,
                                     assay = assay_name, key = key)
      methods::new("VisiumV2", boundaries = fov@boundaries, molecules = fov@molecules,
                   assay = fov@assay, key = fov@key, image = img_arr,
                   scale.factors = scale_facs, coords_x_orientation = "horizontal")
    }
    # Modern Seurat/SeuratObject (>= 5.4) resolves which image(s) to plot
    # per-assay automatically; no "default image" to set.
    srt[[slice_name]] <- image_obj
    rm(img_arr)
    if (!is.null(seg))
      message(sprintf(paste0(
        "Added %d cell-segmentation polygons to image '%s' (%.0f s): ",
        "SpatialDimPlot(srt, plot_segmentations = TRUE)"),
        length(SeuratObject::Cells(seg)), slice_name, seg_secs))
  } else if (!is.null(seg)) {
    # No image: keep the polygons in an FOV of the same name instead.
    srt[[slice_name]] <- SeuratObject::CreateFOV(
      list(centroids = centroids_from_positions(), segmentations = seg),
      assay = assay_name, key = paste0(gsub("[^A-Za-z0-9]", "", slice_name), "_")
    )
    message(sprintf(paste0(
      "Added %d cell-segmentation polygons as FOV '%s' (no image; %.0f s): ",
      "ImageDimPlot(srt, fov = \"%s\", boundaries = \"segmentations\")"),
      length(SeuratObject::Cells(seg)), slice_name, seg_secs, slice_name))
  }

  # ------------------------------------------------------------------
  # Non-spatial embeddings (UMAP, ...) as DimReduc objects
  # ------------------------------------------------------------------
  emb <- .py(d$embeddings)
  for (pn in names(emb)) {
    embed <- as.matrix(emb[[pn]])
    key <- paste0(tolower(pn), "_")
    colnames(embed) <- paste0(key, seq_len(ncol(embed)))
    rownames(embed) <- barcodes
    srt[[tolower(pn)]] <- Seurat::CreateDimReducObject(
      embeddings = embed, key = key, assay = assay_name
    )
  }
  if (length(emb) > 0) {
    message(sprintf("Added reductions: %s", paste(tolower(names(emb)), collapse = ", ")))
    # Barcodes Space Ranger excluded from secondary analysis have NA
    # embeddings and no cluster label (they are absent from its own
    # analysis/ outputs); flag them rather than drop them, since their
    # counts and positions are still real.
    in_sec <- as.logical(.py(d$in_secondary_analysis))
    srt$sr_in_secondary_analysis <- in_sec
    if (any(!in_sec))
      message(sprintf(paste0(
        "%d barcode(s) were excluded from Space Ranger's secondary analysis: ",
        "NA embeddings, no cluster label (see sr_in_secondary_analysis)"),
        sum(!in_sec)))
  }

  # ------------------------------------------------------------------
  # Space Ranger clusterings and user cell tracks (Loupe Browser
  # annotations) as factors, labels exactly as stored. Column names are
  # sanitised with make.names() as before; the original names are kept in
  # Misc(srt, "cloupe_column_names").
  # ------------------------------------------------------------------
  column_names <- character(0)
  clusterings <- .py(d$clusterings)
  for (cn in names(clusterings)) {
    col <- paste0("sr_", make.names(cn))
    srt[[col]] <- .factor_from_labels(clusterings[[cn]])
    column_names[col] <- cn
  }
  if (length(clusterings) > 0)
    message(sprintf("Added %d Spaceranger clustering(s) (prefix 'sr_')", length(clusterings)))

  celltracks <- .py(d$celltracks)
  for (cn in names(celltracks)) {
    col <- make.names(cn)
    if (col %in% colnames(srt[[]]))
      warning(sprintf("Cell track '%s' overwrites existing metadata column '%s'", cn, col),
              call. = FALSE)
    srt[[col]] <- .factor_from_labels(celltracks[[cn]])
    column_names[col] <- cn
  }
  if (length(celltracks) > 0)
    message(sprintf("Added %d user cell track(s)", length(celltracks)))
  if (length(column_names) > 0)
    Seurat::Misc(srt, "cloupe_column_names") <- as.list(column_names)

  srt
}
