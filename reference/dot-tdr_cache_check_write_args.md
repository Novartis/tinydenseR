# Check the .cache.path / .cache.persist arguments of the relabelling functions

Used by
[`celltyping()`](https://opensource.nibr.com/tinydenseR/reference/celltyping.md),
[`set_active_celltyping()`](https://opensource.nibr.com/tinydenseR/reference/set_active_celltyping.md),
[`import_cell_annotations()`](https://opensource.nibr.com/tinydenseR/reference/import_cell_annotations.md),
[`recluster()`](https://opensource.nibr.com/tinydenseR/reference/recluster.md)
and
[`set_active_clustering()`](https://opensource.nibr.com/tinydenseR/reference/set_active_clustering.md).
For objects whose cache is not persisted, the arguments are ignored with
a warning.

## Usage

``` r
.tdr_cache_check_write_args(.tdr.obj, .cache.path, .cache.persist)
```

## Arguments

- .tdr.obj:

  A TDRObj.

- .cache.path:

  Character scalar or `NULL`.

- .cache.persist:

  Logical scalar.

## Value

A list with `path` and `persist` to pass on.
