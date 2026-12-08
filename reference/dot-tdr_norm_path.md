# Normalise a path that may not exist yet

Resolves the deepest existing ancestor with
[`normalizePath()`](https://rdrr.io/r/base/normalizePath.html) (so
symlinks such as macOS `/var` -\> `/private/var` are followed) and
appends the remaining, not yet existing, components.

## Usage

``` r
.tdr_norm_path(p)
```

## Arguments

- p:

  Character scalar.

## Value

Character scalar with `/` separators.
