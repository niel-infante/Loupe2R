# Loupe2R (development version)

Work for the JBT manuscript revision; see Loupe2Py's `improvements/paper-revision-roadmap.md`. The release number is decided at release time.

## Cell-segmentation polygons built without sf (2026-12-15)

- **Cell-segmentation files import ~4 s faster.** The polygons were built as one `sf` polygon per cell, which SeuratObject's `CreateSegmentation(compact = TRUE)` then flattened straight back to a vertex table. They are now built directly as that vertex table. The `Segmentation` object is `identical()` to before (checked on the public Kidney sample: 148,056 cells, 3.2 M vertices). On the Kidney sample, `cloupe_to_seurat(include_image = FALSE)` takes ~12.7 s instead of ~16.7 s, and building the polygons takes 0.1 s instead of 5–8 s (timings on a busy machine; Table 2 to be re-run).

## Image resolution in microns per pixel (breaking; 2026-12-10)

- **`cloupe_to_seurat()`'s `px_per_bin` is replaced by `um_per_px` (default 2), and `estimate_image_memory()` takes and reports `um_per_px`**: the embedded image is 2 µm per pixel for every layout. Unchanged for Visium HD bins; finer for cell segmentation (2.5 → 2.0 µm/px) and for 55 µm spots (~16 → 2.0 µm/px, previously coarser than Space Ranger's own hires image). See `cloupe_extract`'s NEWS.

## Standard Visium (55 µm spots) supported, and images built as Seurat builds them (2026-12-03)

- **Visium v1 and CytAssist 6.5 mm and 11 mm 55 µm files now import by default, exactly**, grid indices included (see `cloupe_extract`'s NEWS). On the four public samples, `cloupe_to_seurat()` matches `Seurat::Load10X_Spatial()` on Space Ranger's output: counts, grid, coordinates and spot size. New opt-in test: `LOUPE2R_SPOTS_TEST_DIR`.
- **Fix: the tissue image of binned and 55 µm files is now a `VisiumV2` built as `Read10X_Image()` builds it.** The old code tried a `VisiumV2` with a `coordinates` slot, which `VisiumV2` does not have, and silently fell back to a `VisiumV1` whose `spot.radius` was never set. 55 µm spots were drawn almost invisibly by `SpatialDimPlot()`; Visium HD bins took the same path. `scale.factors$spot` (and `$fiducial`) now follow Seurat's convention, the full-resolution diameter; before, they were pre-multiplied by the image scale. Plots now match `Load10X_Spatial()`'s.

## Validation on public data (Loupe2Py roadmap Phase 5)

- **The integration tests use public data and check equality, not correlation.** The private sample's fixture is replaced by copies of Loupe2Py's `crc_008um_expected.json` and `kidney_cell_expected.json`. Their values come from Space Ranger's own output for the public 10x Visium HD CRC and Kidney samples. Both tests require exact agreement with Space Ranger:
  - **`test-integration-visium-hd.R` (CRC):** the count matrix slot by slot, pixel positions, grid indices, all 10 clusterings, and the UMAP with its missing set.
  - **`test-integration-cellseg.R` (Kidney):** the counts, the cell centroids against sf's centroids of the official polygons, and every polygon vertex. It accepts the paper's data layout (`official/segmented_outputs/`) and the HDF5 matrix.
- **Loupe Browser annotations checked against Loupe Browser's own export** (paper Table 1b). The public Mouse Ovary cell-segmentation file was annotated in Loupe Browser 9.1.0 with labels chosen to break CSV round-trips and type inference: a comma, quotes, back quotes, leading and trailing spaces, `NA`, `TRUE`, a track named `"`, Unicode, two renamed clusters, and a group made from a filter. All 7 of Loupe Browser's CSV exports match `cloupe_to_seurat()` for every cell, including which cells are unlabelled. Renamed clusters are Loupe Browser's separate track `<clustering> (Override)`, imported as is. New opt-in test: `LOUPE2R_ANNOTATED_TEST_DIR` (`test-integration-annotations.R`). Loupe Browser also saves filters, gene lists and image settings into the file; these are not imported.
- `Misc(srt, "bin_size_um")` is now exactly 8 for 8 µm bins (was 7.999999999999999); downsampled tissue images are no longer stretched by part of a pyramid pixel. See `cloupe_extract`'s NEWS.

## Large files (Loupe2Py roadmap Phase 4 stress test)

- **Reviewer 1's 11 mm Visium HD file now imports.** It failed after 96 min.
  - **`cloupe_extract`'s matrix read swapped.** It peaked at ~3× the matrix's own size; the matrix is now streamed straight into its final form, at about its own size (see `cloupe_extract`'s NEWS).
  - **`CreateSeuratObject()` made a second copy.** Its `CalcN()` builds `counts > 0`, a logical copy of the whole matrix, just to count features, and that is where the import failed. `nCount_<assay>` and `nFeature_<assay>` are now computed directly. Values, types and column order are identical to Seurat's own.
  - **`CreateSeuratObject()` also copied the whole matrix.** SeuratObject's `LayerData<-` always subsets a new layer, even by identity indices, so the input and its copy briefly coexist: 18.6 GB on this file (SeuratObject 5.4.0). The object is now created around an empty matrix of the same shape and names, and the counts go into the layer directly, without dimnames, exactly as `LayerData<-` stores them. The result is `identical()` to `CreateSeuratObject()`'s (tested). If SeuratObject ever builds something other than an Assay5 with a single "counts" layer, the code falls back to the plain call.
  - **`PercentageFeatureSet()` copied it again**, because it reads the counts through `LayerData()`, which copies the whole matrix. `percent.mt` is now computed on the matrix before it goes into the object, with Seurat's exact arithmetic (`colSums` of the matching features / nCount × 100). The result is `identical()` to `PercentageFeatureSet()`'s; checked on Kidney.
  - Result: `cloupe_to_seurat()` now imports the file, all 1.3 M cell polygons included, in 4–5 min with a 21 GB peak memory footprint (estimate: ~25 GB). The polygons take ~75 s, and most of the remaining peak is Seurat's own validation of them.
- **The up-front estimate now includes memory**, counting R's own copy of the counts (double values), and warns when it exceeds 75% of RAM.

## Fixes and checks from testing more data types (Loupe2Py roadmap Phase 4)

- **Fluorescence images:** multichannel IF images were cut to their first channel, and 16-bit channels clipped at 255. Fixed in `cloupe_extract`. The embedded image is now the colour composite that Space Ranger's own hires image shows (r ≥ 0.998 on a 16-bit HD sample), and `Misc(srt, "image_channels")` records the channel names and colours.
- **Feature types** now come from the file. A third kind of synthetic total row (`normalized_sum_*`, Space Ranger 2.1.0 antibody files) is no longer kept as fake features.
- **New `layout_check` argument** (default `TRUE`): refuses spaceranger-aggr (multi-library) and standard 55 µm Visium files, which are not handled correctly yet; `FALSE` overrides. Space Ranger 3.1.2 and Visium HD 3′ files are validated exact.

## New: cell-segmentation polygons

- **`cloupe_to_seurat()` imports the exact cell outlines of cell-segmentation files** (`include_segmentation = TRUE`, the default; JBT reviewer 2, comment 7). They are stored the way Seurat's own Visium HD loader (`Load10X_Spatial(bin.size = "polygons")`) stores them: boundary `"segmentations"` of the image, next to `"centroids"`, for `SpatialDimPlot(srt, plot_segmentations = TRUE)`. Without an image they go into an FOV, for `ImageDimPlot()`. On the public Kidney sample, a random 2,000 of the 148,056 polygons checked are vertex-identical to Space Ranger's `cell_segmentations.geojson`. The import takes 28.6 s / 4.1 GB in total, of which the polygons are 7 s. Needs `sf` (Suggests), as Seurat's loader does; without it, a warning and centroids only.

## Major change: no more intermediate files

- **`cloupe_to_seurat()` builds the object in memory from `cloupe_extract`'s `read_cloupe()`.** It no longer writes and re-reads MTX/CSV text (`Seurat::ReadMtx()`, `read.csv()`, `png::readPNG()`). On the public CRC sample (217 M nonzero counts, 516,880 bins), without the image, on an M1 Pro: **664 s / 10.4 GB max RSS (24.3 GB peak footprint) before; 33 s / 7.2 GB (10.7 GB) now**. With the image: 45 s / 7.5 GB. The Kidney sample takes 16 s. Checked against the official `filtered_feature_bc_matrix` in R: 0 differing entries on both samples, and identical nnz and total UMI.
- **Labels arrive exactly as stored.** Cell tracks (Loupe Browser annotations) and Space Ranger clusterings are factors with levels in the file's own order (`Cluster 1, Cluster 2, ..., Cluster 10`). Labels with commas no longer split columns, and `"01"` no longer becomes `1`. Both had happened through the unquoted CSV and `read.csv()` type inference; reported by a JBT reviewer. Column names are still sanitised with `make.names()`; `Misc(srt, "cloupe_column_names")` maps them back to the originals.
- **Positions are full double precision**, identical to Space Ranger's `tissue_positions.parquet`; they were previously rounded to 4 decimals.
- The count matrix is built from the three scipy CSC arrays, freeing each Python copy as R takes it; reticulate's own conversion rejects int32 counts. The tissue image is converted in row blocks, so the final double array is the R-side peak.
- `outdir` / `keep_files` now only mean "also write the extracted files"; they're not needed to build the object. Up-front run-time estimate and per-step timings, from `cloupe_extract`, replace "(may take several minutes)".
- Imports: `png`, `jsonlite` (now only in Suggests) and `utils` dropped; `Matrix` added.

## Bug fixes

- **The tissue image was misplaced relative to the spots by up to ~4 bins** (cloupe_extract's tile-stitching fix; see its `NEWS.md`). Spot coordinates were always correct; the embedded image was not. Re-extract any object made with an earlier version if you overlay spots on the image.
- **Barcodes excluded from Space Ranger's secondary analysis no longer sit at UMAP (0, 0) in an "Unassigned" cluster.** Their `umap` embeddings are `NA` and their `sr_*` cluster labels are `NA`, matching Space Ranger's own `analysis/` outputs, which omit them. New logical metadata column `sr_in_secondary_analysis` marks them; their counts and positions are kept. `DimPlot()` drops `NA` rows with a ggplot2 warning.

## New features

- `Misc(srt, "cloupe_provenance")`: sample name, description, pipeline name, library types and source image file, as recorded in the `.cloupe` file. The Space Ranger version is not recorded in `.cloupe` files.

# Loupe2R 0.7.0

## New features

- **`estimate_image_memory(cloupe_path, px_per_bin = list(NULL, 16, 8, 4, 2, 1))`**: scopes tissue-image memory cost across candidate `px_per_bin` resolutions before committing to a real `cloupe_to_seurat()` call. Calls `cloupe_extract`'s own `estimate_image_memory()` (0.4.0) via reticulate -- a cheap read that skips the count matrix entirely and never decodes tile pixel bytes, confirmed directly against the real CRC validation file at ~4.6s vs. `cloupe_to_seurat()`'s measured 667.7s. Returns a data.frame with `image_width`/`image_height`, `clamped_to_native`, and two memory estimates per resolution: `python_peak_gb` (the Pillow-side stitching peak) and `r_reload_peak_gb` (this package's own `png::readPNG()` reload peak -- the tighter constraint in practice, and the one that actually crashed on a real oversized image; see `cloupe_to_seurat()`'s `px_per_bin` documentation).

# Loupe2R 0.6.0

## Breaking changes

- **Tissue image reconstruction no longer defaults to native resolution.** `cloupe_to_seurat()` gained `px_per_bin` (default `4`, passed straight through to `cloupe_extract$extract_cloupe()`): the target tissue-image resolution, expressed as output pixels per finest-grid bin, rather than always reconstructing at full native resolution. On a real large Visium HD sample, unconditional native-resolution reconstruction was a confirmed crash: `png::readPNG()` expands the image to double precision and hit R's 30 GB vector memory limit outright. Pass `px_per_bin = NULL` to opt back into the old, only-ever behavior. `scale.factors$hires`/`$lowres` on the embedded `VisiumV2`/`VisiumV1` image are no longer always `1.0` -- they now reflect the real resize ratio; this package's coordinate handling already stored raw fullres coordinates and passed the scale factor through generically, so no other logic changed. See `cloupe_extract`'s own `NEWS.md` for the underlying fix.

## Testing

- New opt-in integration test, `test-integration-large-image.R` (gated by `LOUPE2R_LARGE_IMAGE_TEST_DIR`), is a direct regression test for the R-side crash above: runs `cloupe_to_seurat()` with the new default `px_per_bin` against the same large real sample that used to crash, and confirms the embedded image is genuinely smaller than native with a non-`1.0` scale factor.

# Loupe2R 0.5.0

## Breaking changes

- **An unrecognized `.cloupe` format version now aborts `cloupe_to_seurat()` with an error by default, instead of just warning.** Previously, a file reporting a format version outside the validated set emitted an R `warning()` and extraction proceeded anyway. `cloupe_to_seurat()` now stops before extracting anything unless called with the new `version_check = FALSE`, which restores the previous warn-and-proceed behavior (an R `warning()` is still raised) and puts the responsibility for verifying the result on you. This is driven by the same change in `cloupe_extract` 0.2.0 (raises `UnvalidatedFormatVersionError` in Python, which reticulate propagates as an R error) — upgrade `cloupe_extract` to pick it up.

## Testing

- New opt-in integration test, `test-integration-cellseg.R` (gated by `LOUPE2R_CELLSEG_TEST_DIR`), cross-validates `cloupe_to_seurat()` against real official SpaceRanger cell-segmentation output — barcode overlap, count concordance, and polygon-centroid position, the same methodology `test-integration-visium-hd.R` already applies to binned mode. Previously, cell-segmentation correctness for `Loupe2R` specifically was inferred from sharing `cloupe_extract` with `loupe2py` (which does have its own cell-segmentation test data), not independently confirmed. Run against the Human Kidney FFPE dataset used in the JBT paper draft: 100.0000% barcode overlap, 100.0000% count exact match, centroid distance 0.0000 px mean/median (148,056 cells) — matching the paper's reported numbers. Adds `sf` to `Suggests` (used for official polygon centroids; the test is skipped if not installed).

# Loupe2R 0.4.0

## Breaking changes

- `Loupe2R` now calls out to [`cloupe_extract`](https://github.com/niel-infante/Loupe2Py/tree/main/cloupe_extract) instead of `loupe2py`. The extraction core previously lived inside the `loupe2py` package itself — confusingly, since `loupe2py` also names the separate Python/AnnData sibling tool. It's now split out into its own, independently pip-installable package (still inside the `Loupe2Py` repo, under `cloupe_extract/`), which `Loupe2R` depends on directly and `loupe2py` depends on transitively.
- Install it with `pip install "cloupe_extract @ git+https://github.com/niel-infante/Loupe2Py.git#subdirectory=cloupe_extract"`. If you already have `loupe2py` installed from before this change, reinstall/upgrade it (`pip install --upgrade loupe2py`) to pick up the new `cloupe_extract` dependency, or install `cloupe_extract` directly — an old `loupe2py` install predating this split won't have it.

# Loupe2R 0.3.0

## License change

- `Loupe2R` is now licensed **AGPL-3.0-or-later** (previously MIT). It depends at runtime on `loupe2py`, which vendors AGPL-3.0-licensed code from [`cellgeni/cloupe`](https://github.com/cellgeni/cloupe); this release adopts that same license rather than drawing a technical line around the reticulate call. See the README's [AGPL dependency](https://github.com/niel-infante/Loupe2R#agpl-dependency) section for the reasoning.

# Loupe2R 0.2.0

## Breaking changes

- `Loupe2R` no longer bundles its own `.cloupe` extraction logic. It now depends on [`loupe2py`](https://github.com/niel-infante/Loupe2Py), a separate pip-installable Python package shared with the new squidpy/AnnData sibling tool. Install it with `pip install git+https://github.com/niel-infante/Loupe2Py.git` — no separate `cellgeni/cloupe` install or path configuration is needed anymore.
- `set_cloupe_path()` is removed, along with the `LOUPE2R_CLOUPE_PATH` env var and `options(loupe2r.cloupe_pkg = ...)`. There is no external path to configure now that `loupe2py` vendors its own pinned copy of the `.cloupe` parser.

## Other changes

- `cloupe_to_seurat()` now calls `reticulate::import("loupe2py")` directly instead of building a Python call via string interpolation, closing a latent string-injection risk from unescaped `.cloupe` file paths.

# Loupe2R 0.1.0

Initial release: `cloupe_to_seurat()` and `combine_cloupe_bins()`.
