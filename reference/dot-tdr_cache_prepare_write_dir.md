# Validate a write folder and create a new run folder in it

Validate a write folder and create a new run folder in it

## Usage

``` r
.tdr_cache_prepare_write_dir(write_root, persisted_root)
```

## Arguments

- write_root:

  Character scalar: the write folder.

- persisted_root:

  The persisted run folder (`@config$.cache.root`); the write folder may
  not be inside it.

## Value

The path of the new run folder.
