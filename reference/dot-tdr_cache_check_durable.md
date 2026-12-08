# Refuse a location for persisted output that will not outlive the session

Persisted output may not be inside
[`tempdir()`](https://rdrr.io/r/base/tempfile.html) (deleted by R at
session end) or inside a session-scoped tinydenseR folder (deleted by
the session-end cleanup or
[`tdr_cache_cleanup()`](https://opensource.nibr.com/tinydenseR/reference/tdr_cache_cleanup.md)).

## Usage

``` r
.tdr_cache_check_durable(path, .tdr.obj = NULL, what = ".cache.path")
```

## Arguments

- path:

  Folder that will hold persisted output.

- .tdr.obj:

  Optional TDRObj whose recorded session-scoped write folders are also
  checked.

- what:

  Label for `path` in the error message.

## Value

Invisible `NULL`; stops otherwise.
