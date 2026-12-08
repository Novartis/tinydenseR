# Add a landmark-level celltyping solution and make it the active `$ids`

The landmark-level part of
[`celltyping()`](https://opensource.nibr.com/tinydenseR/reference/celltyping.md):
validates the map, sets `@landmark.annot$celltyping$ids` and stores it
under `.name`. Cell-level labels and composition are not touched; the
caller refreshes them (or restores the previous `$ids`).

## Usage

``` r
.celltyping_add_solution(.tdr.obj, .celltyping.map, .name = NULL)
```

## Arguments

- .tdr.obj:

  A TDRObj.

- .celltyping.map, .name:

  See
  [`celltyping`](https://opensource.nibr.com/tinydenseR/reference/celltyping.md).

## Value

The modified `.tdr.obj`.
