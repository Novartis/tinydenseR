# Is a folder protected from deletion by the persisted-cache marker?

`TRUE` if `dir` or any of its ancestors holds the marker, or if any
folder below `dir` does.

## Usage

``` r
.tdr_cache_is_protected(dir)
```

## Arguments

- dir:

  Folder path.

## Value

Logical scalar.
