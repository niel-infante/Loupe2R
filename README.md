# Loupe2R

Import 10x Genomics `.cloupe` files (including Visium HD) into [Seurat](https://satijalab.org/seurat/) objects.

Python/squidpy user? See the companion package, [**Loupe2Py**](https://github.com/niel-infante/Loupe2Py). Looking for the full function list (including internal, unexported functions)? See [`REFERENCE.md`](REFERENCE.md).

`Loupe2R` extracts the count matrix, spatial coordinates, tissue image, UMAP embedding, and Space Ranger cluster labels from a `.cloupe` file and assembles a Seurat object from them, via [reticulate](https://rstudio.github.io/reticulate/) calling out to [`cloupe_extract`](https://github.com/niel-infante/Loupe2Py/tree/main/cloupe_extract) — a separate, pip-installable Python package that does the actual `.cloupe` binary parsing (shared with [Loupe2Py](https://github.com/niel-infante/Loupe2Py), the squidpy/AnnData sibling of this package, which depends on `cloupe_extract` too). See [Credits](#credits).

**Read [Limitations & Risks](#limitations--risks) before using this on anything you plan to publish.** This package parses an undocumented, proprietary file format using an unofficial, reverse-engineered tool. It has been validated carefully on real data (see [Validation](#validation) below), but it is not a substitute for 10x Genomics' own SpaceRanger output when that's available.

## Installation

```r
# install.packages("remotes")
remotes::install_github("niel-infante/Loupe2R")
```

Loupe2R also requires, **separately**, a Python environment with [`cloupe_extract`](https://github.com/niel-infante/Loupe2Py/tree/main/cloupe_extract) installed (**not** installed by Loupe2R itself):

```bash
pip install "cloupe_extract @ git+https://github.com/niel-infante/Loupe2Py.git#subdirectory=cloupe_extract"
# (or `pip install loupe2py`, the Python/AnnData sibling package, which installs cloupe_extract automatically)
```

`cloupe_extract` pulls in `numpy`/`scipy`/`Pillow` itself and vendors its own copy of the `.cloupe` binary parser — no further Python-side setup, path configuration, or separate parser install is needed.

## Quick start

```r
library(reticulate)
use_condaenv("loupe2py", required = TRUE)   # any env with `cloupe_extract` installed

library(Loupe2R)
srt <- cloupe_to_seurat("path/to/sample.cloupe")
Seurat::SpatialFeaturePlot(srt, features = "nCount_Spatial")
```

For cell-segmentation `.cloupe` files, the exact cell outlines are imported too. They are coordinate-for-coordinate Space Ranger's own `cell_segmentations.geojson`, stored the way Seurat's own Visium HD loader (`Load10X_Spatial(bin.size = "polygons")`) stores them. This needs the `sf` package, as Seurat's loader does.

```r
srt <- cloupe_to_seurat("path/to/sample_cell.cloupe")
Seurat::SpatialDimPlot(srt, group.by = "sr_Graph.based", plot_segmentations = TRUE)
```

### Combining multiple Visium HD bin resolutions

A single `.cloupe` file only ever captures the one bin resolution that was open in Loupe Browser when it was saved. If you have separate `.cloupe` files for the same capture area at different resolutions, import each one and combine them:

```r
s008 <- cloupe_to_seurat("sample_008um.cloupe")
s016 <- cloupe_to_seurat("sample_016um.cloupe")
srt  <- combine_cloupe_bins(s008, s016)
Seurat::Assays(srt)  # "Spatial.008um" "Spatial.016um"
```

See `?combine_cloupe_bins` for the caveats this carries over from Seurat's own multi-resolution design (object-level cell identity tracks the first object passed in).

## Supported data

Tested against public 10x Genomics samples, each compared with Space Ranger's own output for the same run (full count matrix, barcodes, positions, grid indices, spot/bin size, UMAP, clusterings). Details and numbers: Supplementary Table S1 of the paper ([`paper/results/tableS1.md`](https://github.com/niel-infante/Loupe2Py/blob/main/paper/results/tableS1.md) in the Loupe2Py repository), regenerated from the public data by `paper/run_all.sh`.

| Data | Status | Checked on (public sample, Space Ranger) |
|---|---|---|
| Visium HD, binned (2/8/16 µm), H&E | **Supported**: everything exact | Human Colorectal Cancer FFPE, 4.0.1 |
| Visium HD, cell segmentation | **Supported**: everything exact, cell polygons vertex-identical (imported as Seurat segmentations) | Human Kidney FFPE, 4.0.1 |
| Visium HD 3′, binned and cell segmentation | **Supported**: everything exact | Mouse Ovary, 4.1.0 |
| Visium HD with multichannel immunofluorescence (16-bit) | **Supported**: everything exact; the image is the colour composite Loupe Browser shows | Human Breast Cancer FFPE, 3.1.2 |
| Large Visium HD (11 mm, 1.3 M cells, 773 M nonzero counts) | **Reads**: `cloupe_to_seurat()` 4–5 min, 21 GB peak memory, including all cell polygons; `cloupe_to_anndata()` 1.5 min, 14 GB (M1 Pro laptop, 32 GB RAM) | Human Colon Cancer Fresh Frozen, 4.1.0 |
| Standard Visium, 55 µm spots: v1 slides (H&E, FFPE IF), CytAssist 6.5 mm (V4) and 11 mm (V5) slides, gene and gene + protein | **Supported**: everything exact, including `array_row`/`array_col`. Standard barcodes don't encode the spot grid, but each slide type has one fixed barcode → grid layout; it comes from a table built from one public sample per type, and another sample of each type was held out to validate it. That covers every standard Visium slide type; a file whose barcodes match no table is refused (`UnsupportedLayoutError`) | Adult Mouse Brain 1.1.0 and Mouse Brain FFPE IF 1.3.0 (v1); CytAssist Human Breast Cancer FFPE 2.0.0, and with protein 2.1.0 (V4); CytAssist 11 mm Human Kidney FFPE and Human Lung Cancer FFPE, 2.0.1 (V5) |
| Loupe Browser annotations (cell tracks, renamed clusters) | **Supported**: labels identical to Loupe Browser's own CSV export, including commas, quotes, unicode, `NA`/`TRUE` and leading/trailing spaces. Saved filters and gene lists are stored in the file but not imported | Mouse Ovary cell segmentation (4.1.0), annotated in Loupe Browser 9.1.0 |
| `spaceranger aggr` (several libraries in one file) | **Refused** (`UnsupportedLayoutError`): only one image and spatial frame would be read. aggr doesn't support Visium HD | — |
| Xenium | **Not applicable**: Xenium Onboard Analysis writes no `.cloupe` file | — |
| Single-cell (Cell Ranger) `.cloupe` | **Not supported yet**: in a scoping test the count matrices of Cell Ranger 3.0 and 6.1, ATAC 2.0 and ARC 2.0 files read exactly, but the objects are still built as spatial ones and most of these files' format versions are refused. See [`improvements/cellranger-nonspatial.md`](https://github.com/niel-infante/Loupe2Py/blob/main/improvements/cellranger-nonspatial.md) | pbmc_1k_v3, pbmc_1k_protein_v3, 10k_PBMC_3p_nextgem_Chromium_X, atac_pbmc_500_nextgem, pbmc_granulocyte_sorted_3k (not validated) |

Files with internal format versions outside the tested set are refused before anything is read (`UnvalidatedFormatVersionError`; see [Limitations](#limitations--risks)).

## What this does and does not do

- Extracts counts, spatial coordinates, the tissue image, UMAP/other embeddings, Space Ranger clusterings (prefixed `sr_`), and any user-created Loupe Browser cell tracks. Labels come through exactly as stored, commas and leading zeros included; checked against Loupe Browser 9.1.0's own export. Clusters renamed in Loupe Browser come as Loupe Browser stores them: a separate track `<clustering> (Override)`, next to the `sr_` column, which keeps Space Ranger's names.
- For cell-segmentation files, also the exact cell polygons (`include_segmentation = TRUE`, the default; needs `sf`).
- Captures **one** bin resolution per `.cloupe` file — use `combine_cloupe_bins()` if you need more than one.
- Reflects whatever default, unfiltered pipeline output Loupe Browser was showing — not your own QC, filtering, or normalization choices.

## Limitations & Risks

**The `.cloupe` format is proprietary and undocumented.** It's a custom binary container (JSON header + byte-offset index, not SQLite) with no public spec. The parser this package ultimately depends on (vendored inside `cloupe_extract`; see [Credits](#credits)) is an unofficial, reverse-engineered tool with no version-compatibility guarantees across Loupe Browser/CellRanger/SpaceRanger releases. A future 10x software update could change the format in a way this parser misreads. See [Format version guard](#format-version-guard) below for how this package tries to catch that early.

**Loupe-derived annotations reflect default, unfiltered pipeline output, not your own analysis.** In [satijalab/seurat#9269](https://github.com/satijalab/seurat/issues/9269), a Seurat maintainer cautions that data exported from Loupe Browser reflects only the default parameters SpaceRanger/CellRanger ran with — no manual QC, filtering, or normalization decisions are captured. Treat `sr_*` clusterings and other Loupe-derived metadata as exploratory defaults, not a substitute for your own analysis.

**A `.cloupe` file cannot represent Visium HD's full multi-resolution structure.** Seurat's official path, `Seurat::Load10X_Spatial(bin.size = c(8, 16))`, loads multiple bin resolutions as separate assays from one SpaceRanger output directory. A `.cloupe` file only ever captures the single resolution that was open in Loupe Browser when it was saved; use `combine_cloupe_bins()` (above) if you have separate `.cloupe` files per resolution.

**Every `.cloupe` file's count matrix carried 2 bogus "genes" with inflated totals until `loupe2py` 0.1.1→0.2.1.** The `.cloupe` format itself appends synthetic `type_sum_<FeatureType>`/`genome_sum_<Reference>` rows to the `Matrices` section — each holding a barcode's *entire* total for that category, not a real gene's count. `loupe2py` wrote these out as if they were ordinary genes, which inflated `nCount_Spatial`/`percent.mt`-style metrics (3x, for the common single-feature-type/single-genome case) and added 2 meaningless entries to the gene list. Fixed in `loupe2py` 0.2.1 — see [its NEWS.md](https://github.com/niel-infante/Loupe2Py/blob/main/NEWS.md). Re-extract if you used an earlier version; the real per-gene counts themselves were always correct, only these 2 extra rows were the problem.

**Visium HD's cell-segmentation output uses the file's exact cell boundary data for position.** SpaceRanger 4.0+ can process a Visium HD run in two ways — binned (square bins at a chosen resolution) or cell-segmentation mode (transcripts assigned to individual cells via image-based nucleus/cell segmentation) — each producing its own separate `.cloupe` file; cell segmentation is a Visium HD analysis mode, not a separate non-HD product. Binned-mode barcodes encode their own exact grid position (see [Validation](#validation)); cell-segmentation-mode barcodes don't use that convention. Since `loupe2py` 0.2.2, position is computed as the true area centroid of each cell's embedded polygon boundary (`CellSegs.GeoJSON`) — confirmed coordinate-for-coordinate identical to SpaceRanger's own segmented output — which matches official ground truth exactly. Earlier versions averaged a coarser rectangular approximation of the cell mask instead (kept today only as a fallback for the rare barcode without polygon data): `loupe2py` 0.1.1 fixed a real bug in that averaging (`Centers` read with the wrong array layout, scrambling ~30-40% of cells onto a diagonal), and 0.2.2 replaced the averaging approach itself, which still had a small residual (~2 µm) even once correctly read; see [its NEWS.md](https://github.com/niel-infante/Loupe2Py/blob/main/NEWS.md). `array_row`/`array_col` are unconditionally `(0, 0)` for cell-segmentation-mode `.cloupe` files — there's no fixed grid for individual cells to round to — which doesn't affect plotting (that uses the real pixel coordinates) but is worth knowing if you read those columns directly.

**Prefer official SpaceRanger output when you have it.** If you have access to the SpaceRanger `outs/` directory for a sample, `Seurat::Load10X_Spatial()` on that is the authoritative path — use `Loupe2R` for `.cloupe`-only samples, or to cross-check.

### What a `.cloupe` file can't give you

Even for common cases, `.cloupe` doesn't carry everything in a full SpaceRanger output tree. Confirmed directly against real files:

| Not in `.cloupe` | What it's for |
|---|---|
| Raw (unfiltered) count matrix | Ambient-RNA correction, background-signal QC, custom re-filtering — `.cloupe`'s barcode set matches SpaceRanger's *filtered* matrix only |
| Molecule-level data (`molecule_info.h5`) | Per-UMI/per-read records for saturation analysis |
| Aligned reads (`possorted_genome_bam.bam`) | Variant calling, allele-specific expression, splice-junction/isoform analysis |
| Probe-level data (`probe_set.csv`, `raw_probe_bc_matrix.h5`) | Anything where gene-level aggregation is inappropriate (probe-based/FFPE chemistry) |
| `feature_slice.h5` | HD-specific rasterized per-gene expression image data |
| `barcode_mappings.parquet` | The exact HD bin-to-bin crosswalk (which 2 µm bins compose which 8 µm bin) — `combine_cloupe_bins()` merges resolutions as independent assays with no containment relationship between their bins, a practical but less precise substitute |
| Additional image products (`cytassist_image.tiff`, `aligned_fiducials.jpg`, `detected_tissue_image.jpg`) | Redoing tissue detection or checking fiducial-alignment quality |
| Full QC/metrics reporting (`web_summary.html`, `metrics_summary.csv`) | The `.cloupe` sections that would carry this (`Metrics`, `Analyses`) exist in the format but are confirmed empty in every real file checked — not partially present, genuinely absent |
| Differential expression / PCA tables | Confirmed absent, not just unextracted — the `Analyses` section contains only a null placeholder entry in every file checked |

### Format version guard

Loupe2R checks the `.cloupe` file's internal format-version fields against a known-tested set on every extraction. By default, if a file reports a version outside that set, `cloupe_to_seurat()` aborts with an error before extracting anything — an unrecognized version doesn't necessarily mean broken output, just untested, but the package would rather stop than guess silently. Pass `version_check = FALSE` to proceed anyway; an R `warning()` is raised instead, and you're then responsible for independently verifying the result, e.g. by cross-checking against official SpaceRanger output when possible. When extraction does proceed, the detected versions are stashed on the returned object via `Seurat::Misc(srt, "cloupe_format_info")`, regardless of whether they triggered a warning.

Validated format versions: container `9.0.0` and `8.0.0` (Visium HD; Space Ranger 3.1.2–4.1.0), `6.5.0`, `6.4.0`, `6.2.0`, `5.1.0` and `4.1.0` (standard 55 µm Visium; Space Ranger 1.1.0–2.1.0); run `3.0.0`; matrix `6.3.0`, `6.2.0` and `3.0.0`; projection `4.1.0`. Each was checked against Space Ranger's own output for the same run, on the public samples listed under [Supported data](#supported-data). This is the maintenance model going forward: as files with other versions are validated, extend `_TESTED_VERSIONS` in [`cloupe_extract`'s `extract.py`](https://github.com/niel-infante/Loupe2Py/blob/main/cloupe_extract/src/cloupe_extract/extract.py) — there's no way to preemptively support format versions that don't exist yet.

### Tissue image resolution

The tissue image is reconstructed at a caller-controlled resolution, not always native. `cloupe_to_seurat()`'s `um_per_px` (default `2`) sets it in microns per pixel, the same for every data layout. A large Visium HD capture area's native resolution can run into several billion pixels — confirmed directly to crash R outright (the image is held as a double-precision array; R's vector memory limit) — so native resolution is not the default. Pass `um_per_px = NULL` for full native resolution. `scale.factors$hires`/`$lowres` on the embedded image give the real resize ratio. Space Ranger's own `tissue_hires_image.png` is capped in pixels (6000 px on the long side for Visium HD, 2000 for standard Visium), so its resolution varies: 0.5–5.7 µm per pixel on the public samples checked. Before 1.0.0 the parameter was `px_per_bin` (pixels per bin; default 4).

### AGPL dependency

Loupe2R is licensed **AGPL-3.0-or-later** (see `LICENSE`). At runtime it calls a separately-installed Python package, `cloupe_extract`, via reticulate; `cloupe_extract` in turn vendors a pinned copy of [`cellgeni/cloupe`](https://github.com/cellgeni/cloupe)'s AGPL-3.0 `.cloupe` parser directly inside itself (see [Credits](#credits) and `cloupe_extract`'s own README). Loupe2R's functionality is inseparable from that AGPL-3.0 code in practice — there is no non-AGPL way to get a `.cloupe` file open — so Loupe2R adopts the same license rather than drawing a technical line around the reticulate call. This was a deliberate choice made when relicensing both packages together; MIT would likely have been legally defensible for Loupe2R specifically (it doesn't bundle or vendor the AGPL code itself), but AGPL-3.0 is the license that matches the spirit of the code both packages depend on.

## Credits

The hard part — reverse-engineering the proprietary `.cloupe` binary format at all (the header layout, byte-offset index block, matrix/projection encoding, and tiled image storage) — is not this package's work. It's [`cellgeni/cloupe`](https://github.com/cellgeni/cloupe), written by **Martin Prete** and **Nithin Mathew Joseph** of the Wellcome Sanger Institute's Cellular Genetics Informatics (cellgeni) team, AGPL-3.0 licensed, vendored inside [`cloupe_extract`](https://github.com/niel-infante/Loupe2Py/tree/main/cloupe_extract) (which this package depends on). The Visium HD-specific extraction built on top of it — bin-size and tile-pyramid image handling, barcode-based grid-position parsing, and the format-version guard — also lives in `cloupe_extract`, shared with `loupe2py` (the squidpy/AnnData sibling package, which depends on `cloupe_extract` too); this package (`Loupe2R`) adds the Seurat object assembly on top. None of it is possible without cellgeni/cloupe's groundwork; see [AGPL dependency](#agpl-dependency) above for how that dependency is used and licensed.

Also indebted to [Satija Lab's Seurat](https://satijalab.org/seurat/) and [10x Genomics' SpaceRanger](https://www.10xgenomics.com/support/software/space-ranger) for the reference outputs and object conventions this package's Visium HD support was validated against (see [Validation](#validation)).

## Validation

`cloupe_to_seurat()` was compared with the official Space Ranger output of two public 10x
Genomics Visium HD samples (Space Ranger 4.0.1): what it returns against Space Ranger's own files
for the same run, read independently (`Read10X_h5()`, `tissue_positions.parquet`,
`cell_segmentations.geojson` via sf, `analysis/`). Every check is exact:

| Check | Colorectal Cancer, 8 µm bins | Kidney, cell segmentation |
|---|---|---|
| Barcodes | identical set (516,880) | identical set (148,056) |
| Count matrix | 0 of 9.37 billion entries differ | 0 of 2.68 billion entries differ |
| Pixel positions | identical | cell centroids = centroids of the official polygons (≤ 1e-10 px) |
| `array_row`/`array_col` | identical | none (cells are not on a grid) |
| Cell polygons | — | 148,056 of 148,056 vertex-for-vertex identical |
| Graph-based and k-means (K = 2–10) clusterings | 10 of 10 identical | 10 of 10 identical |
| UMAP | identical to the CSV's precision | identical to the CSV's precision |
| Full-resolution tissue image vs. the source image given to Space Ranger | 0 of 3.67 billion pixels differ | 0 of 1.44 billion pixels differ |

The grid indices are exact because Visium HD barcodes state them (`s_008um_00269_00526-1` is
row 269, column 526), and `cloupe_extract` parses that rather than rounding pixel coordinates.
Barcodes Space Ranger excluded from its secondary analysis (517 on the colorectal sample) get
missing UMAP coordinates and cluster labels, flagged in `sr_in_secondary_analysis`, exactly
matching their absence from Space Ranger's `analysis/` files. The native tissue image is stored
losslessly in the `.cloupe`; the downsampled image the functions embed by default is a resampled
copy of it (see [Supported data](#supported-data) for other data types).

Every number here is regenerated from the public data by the paper's reproduction package
([`paper/`](https://github.com/niel-infante/Loupe2Py/tree/main/paper) in Loupe2Py:
`00_download.sh` fetches and verifies the data, `run_all.sh` rebuilds the tables and figures).

The same comparisons run as opt-in tests: set `LOUPE2R_TEST_DIR=<data>/crc_dataset` and
`LOUPE2R_CELLSEG_TEST_DIR=<data>/kidney_cellseg`, then run `devtools::test()`.

## License

AGPL-3.0-or-later + file LICENSE. See [AGPL dependency](#agpl-dependency) above for why.
