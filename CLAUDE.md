# Loupe2R - Claude Code Guide

## Project Overview

Loupe2R imports 10x Genomics `.cloupe` files (Visium HD, binned and cell-segmentation modes) into Seurat objects. All `.cloupe`-format parsing lives in [`cloupe_extract`](https://github.com/niel-infante/Loupe2Py/tree/main/cloupe_extract), a separate Python package that lives inside the `Loupe2Py` repo (this R repo's sibling) but is independently pip-installable — called via `reticulate`. `loupe2py` (the Python/AnnData tool) also depends on `cloupe_extract`, but Loupe2R does not depend on or import `loupe2py` itself, only `cloupe_extract` directly. Loupe2R has no format-specific parsing code of its own; it assembles a `Seurat` object from the generic files `cloupe_extract::extract_cloupe()` writes.

## Key Files

| File | Purpose |
|---|---|
| `R/cloupe_to_seurat.R` | Main entry point — calls `cloupe_extract` via reticulate, assembles the `Seurat` object |
| `R/cloupe_data.R` | Converts `cloupe_extract`'s in-memory `CloupeData` (reticulate, `convert = FALSE`) into the `Seurat` object. **Memory rules, measured on the 773M-nonzero 11 mm file:** the matrix comes across one array at a time and Python's copy is dropped as it goes (`.dgc_from_py_csc()`); never let Seurat copy the count matrix. `CreateSeuratObject()` copies it twice, once in `CalcN()` (`counts > 0`) and once in `LayerData<-` (identity subset), and `PercentageFeatureSet()` once more (through `LayerData()`). So nCount/nFeature/percent.mt are computed on the matrix itself, and `.create_seurat_no_copy()` builds the object around an empty matrix and puts the counts in the layer directly. Both are tested `identical()` to Seurat's own results; keep those tests when touching this. |
| `R/combine_cloupe_bins.R` | Merges multiple single-resolution `cloupe_to_seurat()` outputs into one multi-assay object |
| `R/estimate_image_memory.R` | Calls `cloupe_extract`'s `estimate_image_memory()` via reticulate — scopes tissue-image memory cost across `px_per_bin` choices before committing to a real `cloupe_to_seurat()` call; see that package's own `CLAUDE.md` for the cheap-read mechanism |
| `R/utils.R` | `.detect_mt_pattern()`, `.derive_sample_name()`, `.image_memory_table()` (reshapes `estimate_image_memory()`'s raw Python result into a data.frame) |
| `tests/testthat/test-integration-visium-hd.R` / `test-integration-cellseg.R` | Opt-in exact comparisons with Space Ranger's own output on the public CRC (8 µm bins, `LOUPE2R_TEST_DIR=<data>/crc_dataset`) and Kidney (cell segmentation, `LOUPE2R_CELLSEG_TEST_DIR=<data>/kidney_cellseg`) samples; data from Loupe2Py's `paper/00_download.sh table1`. Expected values in `fixtures/*_expected.json` come from Space Ranger's files (made by Loupe2Py `tests/fixtures/make_fixtures.py`, copied here). `test-integration-annotations.R` (`LOUPE2R_ANNOTATED_TEST_DIR=<data>/annotated`) checks Loupe Browser cell tracks against Loupe Browser's own CSV export. |
| `tests/testthat/test-integration-cellseg.R` | Opt-in regression test against real paired `.cloupe`/SpaceRanger cell-segmentation output, gated by `LOUPE2R_CELLSEG_TEST_DIR`. Uses `sf` for official polygon centroids (planar/GEOS, not spherical -- see the comment above `sf_use_s2(FALSE)` in the file). |

## When a new SpaceRanger version is released

**Validated so far: 3.0.0, 4.0.1, 4.1.0** (4.1.0 confirmed 2026-10-02 — see `cloupe_extract`'s `CLAUDE.md` for the full concordance numbers). Note that 4.1.0 emits the *same* internal `.cloupe` format versions as 4.0.1, so the format-version guard didn't fire and `_TESTED_VERSIONS` needed no change — meaning a clean `version_check` never tells you a SpaceRanger version was actually validated.

Because all `.cloupe`-format parsing lives in `cloupe_extract`, check **its** `CLAUDE.md` first — that's where the format-version guard, the `Matrices`-section synthetic-row handling, and the SpaceRanger-output-column checks belong. (`cloupe_extract` lives inside the `Loupe2Py` repo, under `cloupe_extract/`, alongside `loupe2py`'s own `CLAUDE.md` — check both if unsure which one covers something.)

Separately, re-run `test-integration-visium-hd.R` against a real sample from the new version: it reads official SpaceRanger output (`tissue_positions.parquet`, `scalefactors_json.json`, `filtered_feature_bc_matrix`) directly for cross-checking, so a new SpaceRanger version adding, renaming, or restructuring those columns could silently make this test's comparisons less thorough than they look, even if it still passes without error.

## Future work and the paper revision

Future work for all three packages is tracked in Loupe2Py's [`improvements/`](https://github.com/niel-infante/Loupe2Py/tree/main/improvements) directory (one file per improvement, indexed in `INDEX.md`), since the shared core `cloupe_extract` lives there. **The JBT revision (due 2027-01-04) is governed by its `improvements/paper-revision-roadmap.md`**. Read that before changing `cloupe_to_seurat()`: roadmap Phase 2 replaces the text-file round trip (`ReadMtx`/`read.csv`) with an in-memory `cloupe_extract$read_cloupe()` call, and Phase 3 schedules the FOV work below.

**Cell-segmentation polygons: DONE (roadmap Phase 3).** `cloupe_to_seurat()` stores them the way Seurat's own Visium HD loader does (`Load10X_Spatial(bin.size = "polygons")` → `Read10X_Segmentations()`): sf polygons → `CreateSegmentation(compact = TRUE)`, as boundary `"segmentations"` inside the VisiumV2 image (with `"centroids"`, `coords_x_orientation = "horizontal"`), plotted by `SpatialDimPlot(plot_segmentations = TRUE)`. Without an image they go into an FOV of the same name. Two traps found along the way, both in SeuratObject 5.4.0 / Seurat 5.6.0. First, `CreateSegmentation(<data.frame>, compact = TRUE)` builds fine but cannot be plotted by either `SpatialDimPlot` or `ImageDimPlot`; only sf-built compact segmentations work. Second, a separate FOV built with `compact = FALSE` works but costs ~20 s and 0.8 GB per 150k cells, and `ImageDimPlot()` shows it transposed relative to the image. See `R/cloupe_data.R` `.segmentation_from_py()`.

**Halving R-side tissue-image memory with an integer array** has moved to Loupe2Py's `improvements/r-integer-image-array.md` (status: possible future thought, plot rendering not yet verified).
