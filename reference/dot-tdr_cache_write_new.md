# Write one cached slot to a file that must not exist yet

Used for every new run folder: the files
[`get.map()`](https://opensource.nibr.com/tinydenseR/reference/get.map.md)
writes and, for persisted caches, the files written to a write folder.
Refuses to replace an existing file (e.g.\\ two sample names that map to
one file name), and turns any error or warning raised while writing into
a clear message instead of a raw file-system error.

## Usage

``` r
.tdr_cache_write_new(
  object,
  cache_dir,
  slot_name,
  sample_name,
  .hint = .tdr_cache_readonly_msg()
)
```

## Arguments

- object:

  R object to serialize.

- cache_dir:

  Root cache directory for the current run.

- slot_name:

  Character – one of `"clustering"`, `"celltyping"`, `"nearest.lm"`,
  `"fuzzy.graphs"`.

- sample_name:

  Character – sample identifier (used as file stem).

- .hint:

  Character: what the user should do, appended to the error.

## Value

An attributed path string (see
[`.tdr_cache_write()`](https://opensource.nibr.com/tinydenseR/reference/dot-tdr_cache_write.md)).
