# Gene names excluded from HVG selection

V(D)J variable-region genes (`TR[ABDG][VDJ]`, `IG[KHL][VDJ]`),
mitochondrial genes (`MT-`) and ribosomal protein genes
(`RPS/RPL/RPLP/RPSA`), case-insensitively. Used by every HVG step of
[`get.landmarks()`](https://opensource.nibr.com/tinydenseR/reference/get.landmarks.md)
when `.exc.vdj.mito.ribo.genes.from.hvg = TRUE`.

## Usage

``` r
.tdr_vdj_mito_ribo_genes(genes)
```

## Arguments

- genes:

  Character vector of gene names.

## Value

The elements of `genes` to exclude.
