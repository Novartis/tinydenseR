# Point a persisted cache at its new location after moving it

After the persisted run folder of a saved object
(`get.map(..., .cache.persist = TRUE)`) has been moved or copied (e.g.\\
together with the saved object to another share), rewrites every path
string under `@config$.cache.root` to the same relative path under
`.new.root`, keeping the `schema_v` and `bytes` attributes, and sets
`@config$.cache.root` to `.new.root`. Path strings outside
`@config$.cache.root` (write folders) are not changed.

## Usage

``` r
tdr_cache_relocate(x, .new.root)
```

## Arguments

- x:

  A
  [`TDRObj`](https://opensource.nibr.com/tinydenseR/reference/TDRObj-class.md)
  with a persisted on-disk cache.

- .new.root:

  Character scalar: the new location of the run folder itself, i.e.\\
  the folder that contains the `clustering/`, `nearest.lm/`,
  `fuzzy.graphs/` (and `celltyping/`) sub-folders.

## Value

The updated `x`.

## Details

Nothing is written to disk. Before changing anything, every target file
must exist and its size must equal its recorded `bytes`; otherwise the
function stops and lists the problems.

## See also

[`get.map`](https://opensource.nibr.com/tinydenseR/reference/get.map.md),
[`tdr_cache_validate`](https://opensource.nibr.com/tinydenseR/reference/tdr_cache_validate.md),
[`tdr_cache_info`](https://opensource.nibr.com/tinydenseR/reference/tdr_cache_info.md)

## Examples

``` r
if (FALSE) { # \dontrun{
cube <- readRDS("/new/share/cube.rds")
cube <- tdr_cache_relocate(cube, "/new/share/cache/run_20260302_143012_a7f3c1b2")
tdr_cache_validate(cube)
} # }
```
