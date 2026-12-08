# Import multiple cell-level annotation columns as landmark-level celltyping solutions

Scans a cell-level metadata data.frame for categorical columns and
imports each as a named landmark-level celltyping solution via
[`celltyping`](https://opensource.nibr.com/tinydenseR/reference/celltyping.md)
Mode B. After importing, users can switch between solutions with
[`set_active_celltyping`](https://opensource.nibr.com/tinydenseR/reference/set_active_celltyping.md).

## Usage

``` r
import_cell_annotations(x, ...)

# S3 method for class 'TDRObj'
import_cell_annotations(
  x,
  .cell.meta,
  .sample.var,
  .celltype.vec = NULL,
  .verbose = TRUE,
  .cache.path = NULL,
  .cache.persist = FALSE,
  ...
)
```

## Arguments

- x:

  A
  [`TDRObj`](https://opensource.nibr.com/tinydenseR/reference/TDRObj-class.md),
  Seurat, or SingleCellExperiment object.

- ...:

  Additional arguments passed to methods.

- .cell.meta:

  A `data.frame` with rownames set to cell IDs (original IDs before the
  tinydenseR sample prefix). Must contain at least the `.sample.var`
  column.

- .sample.var:

  Character(1). Column name in `.cell.meta` identifying sample
  membership.

- .celltype.vec:

  Character(1) or `NULL`. If non-NULL, the name of a column in
  `.cell.meta` that should be set as the active `$ids` after import. If
  `NULL` (or not among the imported columns), the prior active `$ids` is
  kept and the cell-level celltyping labels and composition matrices are
  left unchanged.

- .verbose:

  Logical (default `TRUE`). If `TRUE`, prints a message listing the
  imported columns.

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

The updated object with imported celltyping solutions stored in
`@landmark.annot$celltyping$<column_name>`.

## Details

This function is designed to be called after
[`get.graph`](https://opensource.nibr.com/tinydenseR/reference/get.graph.md)
and **before**
[`get.map`](https://opensource.nibr.com/tinydenseR/reference/get.map.md)
in the pipeline, but it can also be used after
[`get.map()`](https://opensource.nibr.com/tinydenseR/reference/get.map.md).
Columns are imported as landmark-level solutions only; cell-level
celltyping labels and composition matrices are re-derived at most once,
and only when `.celltype.vec` activates an imported column.

## Column selection criteria

A column in `.cell.meta` is imported if it is:

- `character` or `factor` type (not numeric, logical, integer, etc.)

- Not the `.sample.var` column

- Has more than 1 unique non-NA value

- Has fewer unique non-NA values than total cells (excludes ID-like
  columns)

- Column name is not `"ids"` (reserved by the multi-solution system)

## See also

[`celltyping`](https://opensource.nibr.com/tinydenseR/reference/celltyping.md),
[`set_active_celltyping`](https://opensource.nibr.com/tinydenseR/reference/set_active_celltyping.md),
[`list_celltyping_solutions`](https://opensource.nibr.com/tinydenseR/reference/list_celltyping_solutions.md)

## Examples

``` r
if (FALSE) { # \dontrun{
tdr.obj <- setup.tdr.obj(.cells, .meta) |>
  get.landmarks() |>
  get.graph()

# Import all categorical cell-level columns
tdr.obj <- import_cell_annotations(tdr.obj,
  .cell.meta = cell_metadata,
  .sample.var = "sample_id",
  .celltype.vec = "cell_type_l1"
)

# Check what was imported
list_celltyping_solutions(tdr.obj)

# Switch to a different annotation
tdr.obj <- set_active_celltyping(tdr.obj, "cell_type_l2")
} # }
```
