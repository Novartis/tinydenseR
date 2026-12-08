# Assign cell type labels to landmarks

Sets the active cell type annotation of the landmarks, in one of two
ways:

- **Mode A — cluster map**: map one or more landmark clusters to each
  cell type label. Useful when cell types are defined by expert
  annotation of clusters, as is common in cytometry with lineage-marker
  hierarchies.

- **Mode B — per-cell labels**: supply a label for every cell (for
  example from an existing annotation); the labels of the landmark cells
  become the landmark annotation.

Each call stores the result as a named solution and makes it the active
one; switch between stored solutions with
[`set_active_celltyping`](https://opensource.nibr.com/tinydenseR/reference/set_active_celltyping.md).

## Usage

``` r
celltyping(x, ...)

# S3 method for class 'TDRObj'
celltyping(
  x,
  .celltyping.map,
  .verbose = TRUE,
  .name = NULL,
  .cache.path = NULL,
  .cache.persist = FALSE,
  ...
)
```

## Arguments

- x:

  A
  [`TDRObj`](https://opensource.nibr.com/tinydenseR/reference/TDRObj-class.md),
  or a Seurat, SingleCellExperiment or SummarizedExperiment object
  holding one.

- ...:

  Additional arguments passed to methods.

- .celltyping.map:

  Cell type assignments, supplied in one of two mutually exclusive
  formats:

  Mode A — cluster map (named `list`)

  :   List names are cell-type labels (e.g., `"CD4.T.cells"`), and each
      element is a character vector of cluster IDs (e.g.,
      `c("cluster.01", "cluster.02")`) that belong to that cell type.
      Every cluster in `.tdr.obj$landmark.annot$clustering$ids` must
      appear in exactly one element.

  Mode B — per-cell labels (named `character` vector)

  :   A named character vector where
      [`names()`](https://rdrr.io/r/base/names.html) are the original
      cell IDs (before the `paste0(sample, "_", ...)` prefix added by
      tinydenseR) and values are cell-type labels. The vector must cover
      **all** cells across all samples; only the labels of landmark
      cells are used, as the landmark annotation (see "Cell-level
      labels" in Details). Cell IDs must be unique within each sample;
      if they repeat across samples (for example cytometry event
      numbers), the vector must be ordered by sample, in the order of
      the samples in the object.

- .verbose:

  Logical; if `TRUE`, print progress messages when refreshing downstream
  slots (default `TRUE`).

- .name:

  Character name for storing the solution (default `NULL`, which
  auto-generates `"manual.<timestamp>"` for Mode A or
  `"labels.<timestamp>"` for Mode B). Cannot be `"ids"`, which is
  reserved for the active solution.

- .cache.path:

  Character scalar or `NULL` (default). Only used when the object's
  on-disk cache is persisted (`get.map(.cache.persist = TRUE)`): a
  persisted cache is write-once, so the re-derived cell-level labels are
  written to a new run folder under this *write folder* instead of
  replacing the persisted files. If `NULL`, `x@config$.cache.write.root`
  and then `getOption("tinydenseR.cache.path")` are used; if none is
  set, the function stops. Ignored, with a warning, for objects whose
  cache is not persisted.

- .cache.persist:

  Logical (default `FALSE`). Only used with a persisted cache: if
  `TRUE`, the new run folder in the write folder is kept after the R
  session ends and is never deleted by
  [`tdr_cache_cleanup`](https://opensource.nibr.com/tinydenseR/reference/tdr_cache_cleanup.md);
  the write folder may then not be inside
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html) or a
  session-scoped write folder. If `FALSE`, the run folder is deleted
  when the session ends. Ignored, with a warning, for objects whose
  cache is not persisted. See the "Persisted cache" section of
  [`get.map`](https://opensource.nibr.com/tinydenseR/reference/get.map.md).

## Value

The `.tdr.obj` with the following updated fields:

- `$landmark.annot$celltyping$ids`:

  Factor vector of cell type labels for each landmark (active solution)

- `$landmark.annot$celltyping[[.name]]`:

  Copy of `$ids`, stored as a named solution for multi-solution
  workflows

If
[`get.map()`](https://opensource.nibr.com/tinydenseR/reference/get.map.md)
has already been run, the following slots are also refreshed (no
re-mapping required):

- `$cellmap$celltyping$ids`:

  Per-sample list of cell-level celltype assignments, re-derived from
  the existing fuzzy graph

- `$density$composition$celltyping$cell.count`:

  Samples x cell types count matrix

- `$density$composition$celltyping$cell.perc`:

  Samples x cell types percentage matrix

If
[`get.lm()`](https://opensource.nibr.com/tinydenseR/reference/get.lm.md)
has been run, any existing `$results$lm[[model]]$trad$celltyping` fits
are invalidated (set to `NULL`) with a warning.

## Details

`celltyping()` can be called at any point in the pipeline — before or
after
[`get.map`](https://opensource.nibr.com/tinydenseR/reference/get.map.md).
When called **after**
[`get.map()`](https://opensource.nibr.com/tinydenseR/reference/get.map.md),
it automatically refreshes the celltyping-dependent downstream slots
(cell-level labels and composition matrices) without re-reading
expression data or re-running the UMAP transform. Any existing
[`get.lm()`](https://opensource.nibr.com/tinydenseR/reference/get.lm.md)
results that depend on celltyping are invalidated with a warning so the
user can re-run
[`get.lm()`](https://opensource.nibr.com/tinydenseR/reference/get.lm.md),
and existing
[`get.pbDE()`](https://opensource.nibr.com/tinydenseR/reference/get.pbDE.md)
/
[`get.markerDE()`](https://opensource.nibr.com/tinydenseR/reference/get.markerDE.md)
results computed from celltyping are flagged as possibly stale.

Manual cell type annotation is useful when:

- Domain expertise is needed for fine-grained annotations

- Custom groupings are required for specific analyses

- Working with cytometry data where marker combinations define cell
  types

Cell type labels assigned here will be used in downstream analyses:

- [`get.map`](https://opensource.nibr.com/tinydenseR/reference/get.map.md)
  transfers landmark labels to all cells

- [`get.lm`](https://opensource.nibr.com/tinydenseR/reference/get.lm.md)
  enables cell-type-level differential density testing in traditional
  analysis

- [`get.pbDE`](https://opensource.nibr.com/tinydenseR/reference/get.pbDE.md)
  enables cell-type-specific pseudobulk differential expression analysis

**Cell-level labels.** In both modes the annotation is set at the
landmark level. Every cell's label
([`get.map()`](https://opensource.nibr.com/tinydenseR/reference/get.map.md),
or the refresh after it) is then derived from the landmark labels by
confidence-weighted voting over the cell's fuzzy-graph connections to
landmarks; cells below the label-confidence threshold
(`.label.confidence` of
[`get.map()`](https://opensource.nibr.com/tinydenseR/reference/get.map.md))
are labelled `"..low.confidence.."`. In Mode B, therefore, the supplied
per-cell labels are **not** kept as given: they define the landmark
labels, from which every cell's label — including that of the landmark
cells themselves — is re-derived.

## See also

[`get.map`](https://opensource.nibr.com/tinydenseR/reference/get.map.md)
for automatic cell typing with symphony reference objects,
[`lm.cluster`](https://opensource.nibr.com/tinydenseR/reference/lm.cluster.md)
for the clustering that produces cluster IDs used here,
[`import_cell_annotations`](https://opensource.nibr.com/tinydenseR/reference/import_cell_annotations.md)
for automatic multi-column ingestion of cell-level annotations from
metadata,
[`set_active_celltyping`](https://opensource.nibr.com/tinydenseR/reference/set_active_celltyping.md)
and
[`list_celltyping_solutions`](https://opensource.nibr.com/tinydenseR/reference/list_celltyping_solutions.md)
for stored solutions

## Examples

``` r
if (FALSE) { # \dontrun{
# After clustering with get.graph()
lm.cells <- setup.tdr.obj(.cells = .cells, .meta = .meta) |>
  get.landmarks() |>
  get.graph()

# Map clusters to cell types (before get.map — traditional order)
celltype_map <- list(
  "CD4.T.cells" = c("cluster.01", "cluster.02"),
  "CD8.T.cells" = c("cluster.03"),
  "B.cells" = c("cluster.04", "cluster.05"),
  "unknown" = c("cluster.06")
)
lm.cells <- celltyping(lm.cells, celltype_map)

# Late celltyping — after get.map (new supported workflow)
lm.cells <- setup.tdr.obj(.cells = .cells, .meta = .meta) |>
  get.landmarks() |>
  get.graph() |>
  get.map() |>
  celltyping(celltype_map)

# Mode B — per-cell labels (named character vector)
# cell_labels is a named character vector: names = original cell IDs,
# values = cell-type labels, covering ALL cells across all samples.
lm.cells <- celltyping(lm.cells, cell_labels)
} # }
```
