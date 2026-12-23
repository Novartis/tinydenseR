# Set up a TDRObj from a single gene-by-cell matrix, for step-wise use

Builds the
[`TDRObj`](https://opensource.nibr.com/tinydenseR/reference/TDRObj-class.md)
that
[`RunTDR()`](https://opensource.nibr.com/tinydenseR/reference/RunTDR.md)
builds from a BPCells `IterableMatrix` or a `dgCMatrix` before its first
pipeline step, so that the steps can be run one at a time, for example
to choose cache settings in
[`get.map`](https://opensource.nibr.com/tinydenseR/reference/get.map.md)
or to skip
[`get.embedding`](https://opensource.nibr.com/tinydenseR/reference/get.embedding.md).
Samples, their order, the `.min.cells.per.sample` filter and the
sample-level metadata are the same as in
[`RunTDR()`](https://opensource.nibr.com/tinydenseR/reference/RunTDR.md),
which uses the same code. The sample-level metadata can instead be given
as a table with one row per sample (`.meta`).

## Usage

``` r
setup.tdr.obj.matrix(
  x,
  .cell.meta,
  .sample.var,
  .assay.type = "RNA",
  .harmony.var = NULL,
  .celltype.vec = NULL,
  .min.cells.per.sample = 10,
  .prop.landmarks = 0.1,
  .tot.landmarks = 5000,
  .n.threads = if (is.hpc()) {
     max(RhpcBLASctl::blas_get_num_procs(),
    RhpcBLASctl::omp_get_num_procs(), RhpcBLASctl::omp_get_max_threads(), na.rm = TRUE)

    } else {
     parallel::detectCores(logical = TRUE)
 },
  .verbose = TRUE,
  .meta = NULL
)
```

## Arguments

- x:

  A gene-by-cell count matrix: a BPCells `IterableMatrix` (e.g.\\ from
  `BPCells::open_matrix_dir()`) or a `dgCMatrix`. Column names are the
  cell IDs and must be unique (prefix them with the library or sample
  when matrices are concatenated).

- .cell.meta:

  A `data.frame` of per-cell metadata with one row per cell and rownames
  equal to `colnames(x)`. Cells absent from `.cell.meta` are dropped
  with a warning.

- .sample.var:

  Character(1). Column of `.cell.meta` naming each cell's sample.
  Without `.meta`, columns constant within every sample become the
  sample-level metadata (`@metadata`).

- .assay.type:

  Character. Only `"RNA"` is supported.

- .harmony.var:

  Character vector of sample-level columns to correct with Harmony in
  [`get.landmarks()`](https://opensource.nibr.com/tinydenseR/reference/get.landmarks.md),
  or `NULL` (default, no batch correction), as in
  [`setup.tdr.obj`](https://opensource.nibr.com/tinydenseR/reference/setup.tdr.obj.md).
  With `.meta`, columns of `.meta`.

- .celltype.vec:

  Character(1) or `NULL`. Column of `.cell.meta` with per-cell labels.
  Setup only records the labels in the object, as
  [`RunTDR()`](https://opensource.nibr.com/tinydenseR/reference/RunTDR.md)
  does (one label per cell, which adds to the saved size);
  [`get.landmarks()`](https://opensource.nibr.com/tinydenseR/reference/get.landmarks.md),
  [`get.graph()`](https://opensource.nibr.com/tinydenseR/reference/get.graph.md)
  and
  [`get.map()`](https://opensource.nibr.com/tinydenseR/reference/get.map.md)
  do not use them. To make the column the active celltyping, pass
  `.celltype.vec` to
  [`import_cell_annotations()`](https://opensource.nibr.com/tinydenseR/reference/import_cell_annotations.md)
  (see Details); it is not needed here for step-wise runs.

- .min.cells.per.sample:

  Integer. Samples with fewer cells are dropped. Default 10.

- .prop.landmarks, .tot.landmarks:

  Proportion of cells sampled as landmarks, and its cap. See
  [`setup.tdr.obj`](https://opensource.nibr.com/tinydenseR/reference/setup.tdr.obj.md).

- .n.threads:

  Integer. Number of threads.

- .verbose:

  Logical. Print messages. Default `TRUE`.

- .meta:

  `NULL` (default) or a `data.frame` of sample-level metadata, one row
  per sample, row names = sample IDs. See "Sample-level metadata" in
  Details.

## Value

A
[`TDRObj`](https://opensource.nibr.com/tinydenseR/reference/TDRObj-class.md)
ready for
[`get.landmarks`](https://opensource.nibr.com/tinydenseR/reference/get.landmarks.md).

## Details

**Same result as
[`RunTDR()`](https://opensource.nibr.com/tinydenseR/reference/RunTDR.md).**
For the same inputs and seed,


    x <- setup.tdr.obj.matrix(mat, .cell.meta, .sample.var = "sample")
    x <- get.landmarks(x, .seed = 123)
    x <- get.graph(x, .seed = 123)
    x <- import_cell_annotations(x, .cell.meta = meta.kept,
                                 .sample.var = "sample")    # as RunTDR() does
    x <- get.map(x, .seed = 123)

gives the same object as
`RunTDR(mat, .cell.meta, .sample.var = "sample", .seed = 123)` before
its final
[`get.embedding()`](https://opensource.nibr.com/tinydenseR/reference/get.embedding.md)
step.
[`RunTDR()`](https://opensource.nibr.com/tinydenseR/reference/RunTDR.md)
passes `.celltype.vec` to
[`import_cell_annotations()`](https://opensource.nibr.com/tinydenseR/reference/import_cell_annotations.md);
do the same to activate that column.

**Sample-level metadata.** With `.meta = NULL` (default), the columns of
`.cell.meta` that are constant within every sample become the
sample-level metadata (`@metadata`), as in
[`RunTDR()`](https://opensource.nibr.com/tinydenseR/reference/RunTDR.md).
Alternatively, give `.meta`: a `data.frame` with one row per sample and
the sample IDs (the values of `.cell.meta[[.sample.var]]`) as row names,
which must be unique. `.cell.meta` then needs only the `.sample.var`
column, so sample-level columns need not be repeated on every cell.

- Every sample with cells in `x` must have a row in `.meta`, including
  samples then dropped by `.min.cells.per.sample`; rows of other samples
  are ignored.

- `@metadata` holds the rows of the samples kept, in the same order as
  without `.meta`, and `.meta`'s columns with their types unchanged
  (e.g.\\ `POSIXct` with its time zone, `Date`, factor levels), followed
  by the computed columns `n.perSample`, `n.cells` and `log10.n.cells`.
  `.meta` must not have columns with these names.

- No column of `.cell.meta` is added to `@metadata`, even one constant
  within each sample; per-cell columns remain available to
  [`import_cell_annotations()`](https://opensource.nibr.com/tinydenseR/reference/import_cell_annotations.md).

- `.harmony.var` must name columns of `.meta`.

**Cell annotations.**
[`import_cell_annotations`](https://opensource.nibr.com/tinydenseR/reference/import_cell_annotations.md)
imports character or factor per-cell columns (convert logical flags,
e.g. with [`factor()`](https://rdrr.io/r/base/factor.html)). Call it
after
[`get.landmarks()`](https://opensource.nibr.com/tinydenseR/reference/get.landmarks.md)
and
[`get.graph()`](https://opensource.nibr.com/tinydenseR/reference/get.graph.md),
as above; before
[`get.landmarks()`](https://opensource.nibr.com/tinydenseR/reference/get.landmarks.md)
it stops with an error. Its `.cell.meta` must hold exactly the cells
kept in the object, i.e. without samples dropped by
`.min.cells.per.sample` and cells absent from `x`:


    meta.kept <- .cell.meta[rownames(.cell.meta) %in% colnames(mat) &
                            .cell.meta$sample %in% rownames(x@metadata), ]

**What the object holds.** The matrix is kept by reference in
`@config$source.env`. For a BPCells `IterableMatrix` opened from a
directory (`BPCells::open_matrix_dir()`),
[`saveRDS()`](https://rdrr.io/r/base/readRDS.html) of the object stores
only that reference (the directory path and the cell and gene names),
never the counts: the BPCells directory must stay at its path for the
object to read expression data later. The saved size therefore grows
with the number of cells (cell names and per-sample cell indices, around
ten bytes per cell), not with the counts. A `dgCMatrix` is held in
memory and is saved with the object.

For a persisted, write-once cache that outlives the session, map with
`get.map(x, .cache.on.disk = TRUE, .cache.persist = TRUE, .cache.path = <folder outside tempdir()>)`;
see
[`?get.map`](https://opensource.nibr.com/tinydenseR/reference/get.map.md).

## See also

[`RunTDR`](https://opensource.nibr.com/tinydenseR/reference/RunTDR.md),
[`get.landmarks`](https://opensource.nibr.com/tinydenseR/reference/get.landmarks.md),
[`get.graph`](https://opensource.nibr.com/tinydenseR/reference/get.graph.md),
[`get.map`](https://opensource.nibr.com/tinydenseR/reference/get.map.md),
[`import_cell_annotations`](https://opensource.nibr.com/tinydenseR/reference/import_cell_annotations.md)

## Examples

``` r
if (FALSE) { # \dontrun{
mat <- BPCells::open_matrix_dir("/data/project/counts_bpcells")
x <- setup.tdr.obj.matrix(mat, .cell.meta = cell.meta,
                          .sample.var = "sample")
x <- get.landmarks(x, .seed = 123)
x <- get.graph(x, .seed = 123)
x <- get.map(x, .seed = 123, .cache.on.disk = TRUE,
             .cache.persist = TRUE, .cache.path = "/data/project/cache")
saveRDS(x, "/data/project/tdr.rds")

# Sample-level columns in their own table, one row per sample
x <- setup.tdr.obj.matrix(mat, .cell.meta = cell.meta[, "sample", drop = FALSE],
                          .sample.var = "sample", .meta = sample.meta)
} # }
```
