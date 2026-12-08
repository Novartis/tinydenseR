# Refresh all clustering-dependent downstream slots

Mirrors `.refresh_celltyping` but for clustering annotations. Called
after reclustering or switching the active clustering solution.

## Usage

``` r
.refresh_clustering(
  .tdr.obj,
  .verbose = FALSE,
  .cache.path = NULL,
  .cache.persist = FALSE
)
```

## Arguments

- .tdr.obj:

  A TDRObj with `@landmark.annot$clustering$ids` already set to the new
  values.

- .verbose:

  Logical; print progress messages.

- .cache.path, .cache.persist:

  Passed to
  [`.relabel_cellmap()`](https://opensource.nibr.com/tinydenseR/reference/dot-relabel_cellmap.md).

## Value

The modified `.tdr.obj`.
