# Remove all cached files for a tinydenseR object

Deletes the on-disk cache directory, deregisters it from the session-end
cleanup finalizer, and clears the path strings from `@cellmap`. After
cleanup, the cellmap entries will be `NULL` and must be regenerated via
[`get.map()`](https://opensource.nibr.com/tinydenseR/reference/get.map.md).

## Usage

``` r
tdr_cache_cleanup(.tdr.obj)
```

## Arguments

- .tdr.obj:

  A tinydenseR object.

## Value

Updated `.tdr.obj` with cache removed.

## Details

A persisted cache (`get.map(.cache.persist = TRUE)`) is never deleted:
only the session-scoped write folders recorded in the object (created by
[`celltyping()`](https://opensource.nibr.com/tinydenseR/reference/celltyping.md),
[`recluster()`](https://opensource.nibr.com/tinydenseR/reference/recluster.md),
etc.\\ without `.cache.persist = TRUE`) *in the current R session* are
removed; those created by another session are left to that session. The
persisted run folder, write folders created with
`.cache.persist = TRUE`, and the path strings pointing at them are left
untouched. Cell-level slots whose files were in a removed write folder
are cleared (`NULL`): celltyping labels can be regenerated with
`set_active_celltyping(..., .cache.path = )`, clustering labels with
[`get.map()`](https://opensource.nibr.com/tinydenseR/reference/get.map.md).
