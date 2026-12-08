# Resolve the write folder for a persisted cache

Order: `.cache.path`, `@config$.cache.write.root`,
`getOption("tinydenseR.cache.path")`; otherwise stop.

## Usage

``` r
.tdr_cache_resolve_write_root(.tdr.obj, .cache.path = NULL)
```

## Arguments

- .tdr.obj:

  A TDRObj with a persisted cache.

- .cache.path:

  Character scalar or `NULL`.

## Value

Character scalar: the write folder (not yet validated).
