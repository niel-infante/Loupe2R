# Loupe2R function reference

Every function in the package, public and internal. If you're calling something from outside the package, use only the **Public API** section — everything under **Internal** can change or disappear without notice and isn't part of any compatibility guarantee.

## Public API

Exported (`NAMESPACE`), documented (`?function_name` works), stable.

### `cloupe_to_seurat()`

```r
cloupe_to_seurat(
  cloupe_path,
  sample_name   = NULL,
  assay_name    = "Spatial",
  slice_name    = "slice1",
  include_image = TRUE,
  outdir        = NULL,
  keep_files    = FALSE,
  condaenv      = NULL,
  version_check = TRUE,
  um_per_px     = 2,
  include_segmentation = TRUE,
  layout_check  = TRUE
)
```

Imports one `.cloupe` file — Visium HD, in either binned or cell-segmentation mode — into a `Seurat` object. Calls [`cloupe_extract`](https://github.com/niel-infante/Loupe2Py/tree/main/cloupe_extract)'s `read_cloupe()` via `reticulate`, which parses the `.cloupe` file entirely in memory; nothing goes through intermediate text files. It then converts the result directly into the returned object:
- the count matrix, as a `dgCMatrix`;
- spatial coordinates at full precision, and the tissue image, as a `VisiumV2` image built the way Seurat's own `Load10X_Spatial()` builds it: spot or bin centres in full-resolution pixels, and `scale.factors$spot` the full-resolution spot (or bin) diameter, as in Space Ranger's `scalefactors_json.json`. Before the JBT revision, bins and spots got a `VisiumV1` image with `spot` pre-multiplied by the image scale;
- UMAP and other embeddings;
- Space Ranger graph/k-means clusterings, as `sr_`-prefixed factor columns with levels in the file's own order;
- `sr_in_secondary_analysis`;
- any user-created Loupe Browser cell tracks, as factors with labels exactly as stored. Column names are made syntactic with `make.names()` (a track `TRUE` becomes `TRUE.`); the original names are in `Misc(srt, "cloupe_column_names")`. Clusters renamed in Loupe Browser come as Loupe Browser stores them: a separate track `<clustering> (Override)`, next to the `sr_` column, which keeps Space Ranger's names.

It also computes `nCount_<assay>`, `nFeature_<assay>` and `percent.mt`, identical to what `CreateSeuratObject()` and `PercentageFeatureSet()` give but computed without their copies of the whole matrix, and stashes `bin_size_um`, `cloupe_format_info`, `cloupe_provenance` and `cloupe_column_names` via `Seurat::Misc()` for provenance. Barcodes Space Ranger excluded from secondary analysis have `NA` embeddings and cluster labels.

- `cloupe_path` — path to the `.cloupe` file.
- `sample_name` — stored in `orig.ident`; defaults to the `.cloupe` filename with its extension stripped.
- `assay_name`, `slice_name` — names for the Seurat assay and image slot.
- `include_image` — whether to reconstruct and embed the tissue image.
- `outdir`, `keep_files` — optionally also write the extracted data as Space Ranger-convention files. `outdir` writes them there. `keep_files = TRUE` with no `outdir` writes them to a new temporary directory and keeps it. Neither is needed to build the object.
- `condaenv` — reticulate conda environment to activate first, if not already configured.
- `layout_check` — if `TRUE` (default), abort for layouts not handled correctly yet: spaceranger aggr (several libraries in one file) and 55 µm Visium spots on a slide type without a grid table (Visium v1, CytAssist 6.5 mm V4 and 11 mm V5 slides have one: every standard Visium slide type), whose grid indices can't be recovered. `FALSE` reads them anyway.
- `include_segmentation` — for cell-segmentation files, also import the exact cell polygons. They are stored as Seurat's own `Load10X_Spatial(bin.size = "polygons")` stores them: boundary `"segmentations"` of the image, for `SpatialDimPlot(plot_segmentations = TRUE)`; without an image, in an FOV of the same name. Needs `sf`. Default `TRUE`.
- `version_check` — if `TRUE` (default), abort with an error when the file reports a `.cloupe` internal format version outside the validated set, before extracting anything. `FALSE` proceeds anyway (an R `warning()` is raised instead); you're then responsible for independently verifying the result.
- `um_per_px` — target tissue-image resolution in microns per pixel, the same for every data layout (Visium HD bins and cells, 55 µm spots). Default `2` keeps the reconstructed image well clear of both a Python-side crash (Pillow's decompression-bomb guard) and an R-side one (the image is held as a double-precision R array, and a very large one hits R's vector memory limit) on large capture areas. Pass `NULL` for full native resolution, no resize. Ignored when `include_image = FALSE`. Before 1.0.0 this was `px_per_bin` (pixels per bin; default 4, which on 8 µm bins is the same 2 µm per pixel).

Before reading, it prints an estimate of the time and memory the whole import needs. It counts R's own copy of the counts (double values; while converting, about 16 bytes per nonzero count, half of it Python's) and, with `include_segmentation`, what Seurat's polygon objects cost (~6 KB per cell at the peak). A warning is printed when the estimate exceeds 75% of the machine's RAM. Per-step timings follow.

Returns a `Seurat` object.

### `combine_cloupe_bins()`

```r
combine_cloupe_bins(...)
```

Takes two or more `Seurat` objects, each returned by `cloupe_to_seurat()` on a different bin-resolution `.cloupe` file for the *same* tissue section, and merges them into one object with one assay and one image per resolution (`Spatial.008um`, `Spatial.016um`, ...), mirroring the structure `Seurat::Load10X_Spatial(bin.size = c(8, 16))` produces from a full SpaceRanger output directory. Errors if two inputs resolve to the same bin size; warns if bin counts across resolutions look inconsistent for the same tissue area (a guard against accidentally combining different samples — nothing in a single `.cloupe` file identifies which capture area it came from). The combined object's own cell identity (`Cells()`/`ncol()`, `meta.data`, idents) stays pinned to whichever object is passed first; index into a specific assay for resolution-specific work.

Returns a `Seurat` object.

## Internal

Not exported, not documented with a `?` help page, no compatibility guarantee — listed here for completeness and because reading the source is easier when you know what's already been built.

| Function | File | What it does |
|---|---|---|
| `.detect_mt_pattern(gene_names)` | `R/utils.R` | Returns `"^MT-"` if any gene name starts with `MT-` (human convention), else `"^mt-"` (mouse convention) — even if nothing actually matches, in which case `percent.mt` ends up 0. Used by `cloupe_to_seurat()`. |
| `.derive_sample_name(cloupe_path)` | `R/utils.R` | Strips the directory and final extension from a `.cloupe` path to derive the default `sample_name`. |
| `.seurat_from_cloupe_data(d, sample_name, assay_name, slice_name)` | `R/cloupe_data.R` | Builds the `Seurat` object from a Python `CloupeData`; `cloupe_to_seurat()` minus the file reading, so it can be tested on synthetic data. |
| `.dgc_from_py_csc(d, rownames, colnames)` | `R/cloupe_data.R` | Builds a `dgCMatrix` from the CloupeData's scipy CSC arrays, one at a time, freeing each Python copy as it goes (reticulate's own conversion rejects int32 counts). |
| `.image_from_py(img, rows_per_block)` | `R/cloupe_data.R` | Converts the uint8 numpy image to the `[0, 1]` double array Seurat expects, in row blocks so the final array is the peak. |
| `.factor_from_labels(labels)` | `R/cloupe_data.R` | `cloupe_extract` `Labels` (codes + categories) → factor; code −1 → `NA`; character fallback if categories repeat. |
| `.segmentation_from_py(d, barcodes)` | `R/cloupe_data.R` | Cell polygons → `sf` → `CreateSegmentation(compact = TRUE)`, exactly as `Read10X_Segmentations()` builds them. Data-frame-built compact segmentations can't be plotted, and `compact = FALSE` costs ~20 s and 0.8 GB per 150k cells. |
| `.import_cloupe_extract()` | `R/cloupe_data.R` | Imports `cloupe_extract` with automatic conversion off, with an install hint on failure. |
| `.warn_if_bin_counts_inconsistent(objs, bin_um)` | `R/combine_cloupe_bins.R` | Called by `combine_cloupe_bins()`; warns if the bin-count ratio between two resolutions doesn't match what's expected for the same tissue area. |
| `.onAttach(libname, pkgname)` | `R/zzz.R` | R package lifecycle hook, run automatically once when the package is loaded via `library(Loupe2R)` — prints the startup caution about the reverse-engineered `.cloupe` format. Not something you call directly. |
