# Create a new, uniquely named run folder without touching the caller's RNG

The folder is created with a single non-recursive
[`dir.create()`](https://rdrr.io/r/base/files2.html), which fails if the
folder already exists, so two processes writing under the same root
never share a run folder. The random part of the key is drawn from a
seed derived from the process id and the clock, inside
[`withr::with_seed()`](https://withr.r-lib.org/reference/with_seed.html),
so the caller's RNG stream is left untouched and two sessions with the
same seed still get different keys.

## Usage

``` r
.tdr_cache_new_run_dir(root)
```

## Arguments

- root:

  Existing directory under which to create the run folder.

## Value

The path of the new run folder, or `NULL` if it could not be created
(e.g. the root is not writable).
