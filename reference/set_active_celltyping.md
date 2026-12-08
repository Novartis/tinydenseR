# Set active celltyping solution

Switches the active celltyping to a previously stored solution and
refreshes all celltyping-dependent downstream slots.

## Usage

``` r
# S3 method for class 'Seurat'
set_active_celltyping(x, ...)

# S3 method for class 'SingleCellExperiment'
set_active_celltyping(x, ...)

set_active_celltyping(x, ...)

# S3 method for class 'TDRObj'
set_active_celltyping(
  x,
  .column.name,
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
  Seurat, SingleCellExperiment, or HDF5AnnData (anndataR) object.

- ...:

  Additional arguments passed to methods.

- .column.name:

  Character: name of the stored celltyping solution to activate.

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

Updated object with the selected celltyping as active `$ids`.

## Details

Cell-level labels are re-derived from the landmark labels, except for a
solution created by `get.map(.ref.obj = )` (Symphony reference): its
cell-level labels come from the reference, not from the landmarks, so
the labels assigned by
[`get.map()`](https://opensource.nibr.com/tinydenseR/reference/get.map.md)
are restored exactly (as long as that landmark-level solution has not
been overwritten). Restoring writes no files, so a persisted object
needs no write folder for it.
