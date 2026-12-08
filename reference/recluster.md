# Recluster landmarks

Re-runs Leiden community detection with new parameters and refreshes all
clustering-dependent downstream slots (cell-level IDs, composition
matrices, traditional fits). This is the recommended way to explore
different resolutions after the initial
[`get.graph()`](https://opensource.nibr.com/tinydenseR/reference/get.graph.md)
call.

## Usage

``` r
# S3 method for class 'Seurat'
recluster(x, ...)

# S3 method for class 'SingleCellExperiment'
recluster(x, ...)

recluster(x, ...)

# S3 method for class 'TDRObj'
recluster(
  x,
  .cl.resolution.parameter = 0.8,
  .cl.method = "snn",
  .small.size = 3,
  .column.name = NULL,
  .seed = 123,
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
  Seurat, SingleCellExperiment, or HDF5AnnData (anndataR) object with
  [`get.graph()`](https://opensource.nibr.com/tinydenseR/reference/get.graph.md)
  already run.

- ...:

  Additional arguments passed to methods.

- .cl.resolution.parameter:

  Numeric resolution for Leiden CPM (default 0.8). Internally scaled by
  1e-3. Higher = finer clusters.

- .cl.method:

  Character: `"snn"` or `"fgraph"` (default `"snn"`).

- .small.size:

  Integer threshold for straggler absorption (default 3).

- .column.name:

  Character name for storing the solution (default
  `paste0("leiden.res.", .cl.resolution.parameter)`). Cannot be `"ids"`.

- .seed:

  Integer for reproducibility (default 123).

- .verbose:

  Logical (default TRUE).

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

Updated object with new active clustering and refreshed downstream
slots.
