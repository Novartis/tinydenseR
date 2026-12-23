# tinydenseR 0.1.4.0000

## New features

- **`setup.tdr.obj.matrix()` takes a sample-level metadata table
  (`.meta`).** One row per sample, with the sample IDs (the values of
  `.cell.meta[[.sample.var]]`) as unique row names, as in `setup.tdr.obj()`.
  `.cell.meta` then needs only the sample column: sample-level columns no
  longer have to be repeated on every cell.
  - Every sample with cells in the matrix must have a row, including samples
    dropped by `.min.cells.per.sample`; other rows are ignored.
  - `@metadata` holds `.meta`'s rows for the samples kept, in the same order
    as without `.meta`, with column types unchanged (e.g. `POSIXct` and its
    time zone, `Date`, factor levels), followed by `n.perSample`, `n.cells`
    and `log10.n.cells`. Columns with these names in `.meta` are an error.
  - No `.cell.meta` column is added to `@metadata` when `.meta` is given;
    per-cell columns stay available to `import_cell_annotations()`.
    `.harmony.var` must name columns of `.meta`.
  - With `.meta = NULL` (default), the behaviour is unchanged.

---

# tinydenseR 0.1.3.0000

## New features

- **`setup.tdr.obj.matrix()`** sets up a `TDRObj` from one gene-by-cell
  matrix (a BPCells `IterableMatrix`, e.g. from `BPCells::open_matrix_dir()`,
  or a `dgCMatrix`) and per-cell metadata, for running the pipeline step by
  step: `get.landmarks()`, `get.graph()`, optionally
  `import_cell_annotations()`, and `get.map()` with any cache settings,
  without `get.embedding()`. It returns the object `RunTDR()` builds from
  the same matrix before its first step (same samples, sample order,
  `.min.cells.per.sample` filter and sample-level metadata), so the steps
  give the same results as `RunTDR()` up to `get.embedding()`. Harmony
  (`.harmony.var`) is optional. Cell IDs (`colnames`) must be unique.
- A BPCells matrix is kept by reference: `saveRDS()` of the object stores the
  directory path and cell and gene names, not the counts, so the BPCells
  directory must stay at its path. The saved size grows with the number of
  cells (around ten bytes per cell), not with the counts. A `dgCMatrix` is
  saved with the object. The persisted, write-once cache
  (`get.map(.cache.persist = TRUE)`) works with this backend.

## Bug fixes

- `import_cell_annotations()` now stops with a clear message when the object
  has no landmarks yet. Called before `get.landmarks()`, it used to store
  empty annotations without a warning, and `get.map()` failed later.

---

# tinydenseR 0.1.2.0000

## Bug fixes

- `get.landmarks()` (and `RunTDR()`) on RNA data now excludes V(D)J
  variable-region, mitochondrial and ribosomal protein genes from the
  per-sample highly variable genes in Pass 1, as documented for
  `.exc.vdj.mito.ribo.genes.from.hvg = TRUE` (the default). Pass 1 matched
  the exclusion pattern against cell names instead of gene names, so these
  genes could drive the per-sample PCA that picks the initial landmark pool.
  The pooled and final gene selection, and therefore the final landmark
  space (PCA, UMAP, graph, clustering), already excluded them. This affected
  every RNA input (files, Seurat, SingleCellExperiment, h5ad, BPCells) since
  the first release; cytometry is not affected.
- **Results change for RNA data.** Landmarks are sampled at random in
  proportion to leverage, so the corrected Pass 1 changes the landmark set
  and everything computed from it (densities, clusters, statistics, plsD,
  pseudobulk DE), even with the same `.seed`. Results of earlier versions
  cannot be reproduced exactly with this version. Objects built with an
  earlier version are unaffected until `get.landmarks()` is run again. On the
  COMBAT COVID-19 data of the scRNA-seq article, the change is no larger
  than that from changing `.seed`, and the article's results with its seed
  are unchanged.
- With `.exc.vdj.mito.ribo.genes.from.hvg = FALSE`, results are unchanged.

## Documentation

- `?get.landmarks`, `?setup.tdr.obj`, `?RunTDR` and `?get.subset` now explain
  that rare populations are represented by few landmarks: if results depend
  on them, check that they hold across several values of `.seed`, and
  increase `.tot.landmarks` if they do not. The default (5,000) is unchanged.
- The scRNA-seq (COMBAT COVID-19) article now uses `.tot.landmarks = 10000`
  and its figures are regenerated with this version. With 5,000 landmarks,
  its plsD2 progenitor signal replicated in 7 of 10 random seeds; with
  10,000, in all 10 (plsD1 and the plsD2 pDC and NK signals replicated in all
  seeds either way).

---

# tinydenseR 0.1.1.0000

## Persisted, write-once on-disk cache (opt-in)

- **`get.map(.cache.persist = TRUE, .cache.path = )`** keeps the on-disk
  cache after the R session ends, so an object saved with `saveRDS()` can be
  loaded and analysed later, e.g. from a shared trial folder. A persisted
  cache is **write-once**: no tinydenseR function modifies or deletes its
  files. For shared use, make the folder read-only for analysts.
  `.cache.path` may not be inside `tempdir()`, which R deletes at session end.
- `celltyping()`, `set_active_celltyping()`, `import_cell_annotations()`,
  `recluster()` and `set_active_clustering()` gain `.cache.path` and
  `.cache.persist`. On a persisted object they write the re-derived
  cell-level labels to a new run folder under a write folder (`.cache.path`,
  then `@config$.cache.write.root`, then `getOption("tinydenseR.cache.path")`)
  and stop with a clear message if none is set. Write folders are deleted at
  the end of the session that created them unless `.cache.persist = TRUE`;
  an object saved while it points at such a folder loses those labels then
  (reading them explains how to regenerate them).
- `tdr_cache_cleanup()` never deletes a persisted cache. For a persisted
  object it removes only the session-scoped write folders created in the
  current R session. Persisted run folders and persistent write folders
  carry a `.tdr_persisted` marker file, and no cleanup path (including the
  session-end cleanup) deletes a folder that is, contains or lies inside
  one.
- `tdr_cache_info()` reports persistence and write folders;
  `tdr_cache_validate()` also checks file sizes for persisted caches.
- New **`tdr_cache_relocate()`** points a persisted cache at its new location
  after the folder has been moved.
- Defaults are unchanged: without `.cache.persist = TRUE`, the cache is
  session-scoped and rewritten in place as before. The new arguments are
  ignored, with a warning, on objects whose cache is not persisted.

## Bug fixes

- `import_cell_annotations()` adds imported columns as landmark-level
  solutions only. Cell-level celltyping labels and composition matrices are
  re-derived once, and only when `.celltype.vec` activates a column; without
  it they are left unchanged. Previously, on an object that had been through
  `get.map()`, every column re-derived them, leaving cell-level labels and
  composition from the last imported column while the active landmark
  solution was restored. Imports that do not change the active solution no
  longer invalidate `get.lm()` celltyping fits, and repeated staleness
  warnings are gone.
- `set_active_celltyping()` back to a solution created by
  `get.map(.ref.obj = )` (Symphony reference) now restores the cell-level
  labels assigned by the reference. They were re-derived by fuzzy voting over
  landmarks, which changed many cells. Reference labels are kept in their own
  cache folder (`celltyping.ref/`), which in-place relabelling never rewrites.
- `get.map()` runs that drew the same run-folder name (same `.seed`, same
  start second, same `.cache.path`, e.g. HPC job arrays) wrote into each
  other's cache files. Every run now gets its own folder; names are otherwise
  unchanged. Cache files are never overwritten during `get.map()`.
- `get.map()` with an on-disk cache now stops when sample names differ only
  in letter case (e.g. `DonorA` and `donora`): their cache files collided on
  case-insensitive file systems (macOS, Windows, Windows file shares) and one
  sample silently read the other's labels. In-memory mapping is unchanged.
- `get.map(.cache.on.disk = FALSE)` on an object mapped earlier on disk no
  longer keeps the earlier cache folder in `@config$.cache.root`, where
  `tdr_cache_cleanup()` would delete it.
- `tdr_cache_cleanup()` reports folders it could not delete instead of
  reporting them as removed; `get.map()` reports a `.cache.path` it cannot
  create with a clear message.

## Potentially breaking changes

- New arguments make some abbreviated argument names ambiguous, which R
  reports as an error: `.cache.p` in `get.map()` (now matches
  `.cache.path` and `.cache.persist`), and `.c` in `celltyping()`,
  `set_active_celltyping()` and `set_active_clustering()`. Spell out the
  argument name (e.g. `.cache.path`, `.celltyping.map`, `.column.name`).

---

# tinydenseR 0.1.0.0000

# tinydenseR 0.0.3.0001

## Framework overview

tinydenseR is a clustering-independent framework for sample-level modeling of
single-cell data. It constructs a landmark-by-sample fuzzy density matrix from
UMAP-derived cell–landmark connection strengths and supports four downstream
analysis modes within a single analytical scaffold:

1. **Differential cell-state density analysis** — landmark-level linear
   modeling of density shifts across conditions
2. **pePC (partial-effect Principal Component projections)** — supervised
   quantitative sample embedding that isolates variation attributable to a
   specified effect
3. **plsD (graph-diffused, density contrast-aligned partial least squares
   Decomposition)** — multivariate feature interpretation identifying
   expression programs aligned with density contrasts
4. **Pseudobulk differential expression** — manifold-informed, connection-
   strength-weighted pseudobulk aggregation with design and marker modes

## S4 TDRObj class

The data container is a formal **S4 class** with **12 slots**, providing a
structured representation for landmark-based single-cell analysis objects.
A backward-compatible `$` accessor preserves legacy syntax
(`obj$pbDE`, `obj$markerDE`, etc.) while all internal code uses `@`-access.

## Multi-backend support

All analysis and plot functions dispatch via S3 generics with methods for
multiple input formats:

| Backend | Format |
|---------|--------|
| Seurat | v4, v5 (on-disk or in-memory) |
| SingleCellExperiment | On-disk or in-memory |
| H5AnnData | On-disk `.h5ad` files (via anndataR / rhdf5 + BPCells) |
| BPCells | IterableMatrix (on-disk) |
| dgCMatrix | Sparse matrix (in-memory) |
| DelayedMatrix | Converted to BPCells for on-disk efficiency |
| flowSet / cytoset | Flow, mass, and spectral cytometry (flowWorkspace) |

- **`RunTDR()`**: Unified entry point that sets up a `TDRObj` from any
  supported container.
- **`GetTDR()` / `SetTDR()`**: Extract / embed the `TDRObj` within a
  container.
- S3 methods follow a three-step pattern: extract → compute on TDRObj →
  re-embed, so all functions work identically on any backend.

## Manifold-informed pseudobulk DE

`get.pbDE()` supports **two analysis modes**:

| Mode | Purpose |
|------|---------|
| **design** | Pseudobulk DE across experimental conditions |
| **marker** | Marker identification comparing cell populations within samples |

Pseudobulk aggregation uses connection-strength-weighted sums over landmark
neighborhoods rather than hard cluster or cell-type membership, yielding a
manifold-informed pseudobulk representation while retaining samples as the
unit of inference.

## plsD: graph-diffused partial least squares decomposition

`get.plsD()` identifies graph-smoothed expression programs maximally aligned
with a fitted density contrast. Key properties:

- Sparse-implicit NIPALS PLS1 implementation (no dense intermediates)
- Concordance-filtered and raw loadings
- Post-hoc sign alignment with density contrast
- Designed for interpretation and hypothesis generation, not formal inference

## celltyping: multi-solution support

`celltyping()` accepts **two input modes**:

| Mode | Input type | Semantics |
|------|-----------|-----------|
| **A** | Named `list` | Cluster-to-label mapping |
| **B** | Named `character` vector | Per-cell labels for the full dataset |

Multiple named celltyping solutions can coexist. Switch active solutions with
`set_active_celltyping()` and list available solutions with
`list_celltyping_solutions()`.

## Reclustering and multi-resolution workflows

`recluster()` re-runs Leiden community detection with new parameters and
refreshes all clustering-dependent downstream slots. Multiple clustering
solutions can be stored and switched via `set_active_clustering()`.

## New features

- **`get.embedding()`**: Sample-level embeddings (PCA, diffusion-map
  trajectory, and pePC) from the landmark-by-sample density matrix.
- **`get.cellmap()`**: Accessor for per-cell mapping data by sample and slot.
- **`sim_trajectory_tdr`**: Bundled simulated scRNA-seq dataset with
  condition-dependent differential abundance for examples.
- **`simulate_DA_data()` / `simulate_DE_data()`**: Generate synthetic
  cytometry datasets for benchmarking.

## Vignettes

- **Clinical scRNA-seq analysis**: End-to-end workflow with on-disk data.
- **Clinical cytometry analysis**: Flow cytometry with longitudinal design.
- **Multi-backend workflows**: Demonstrates all supported input formats.
- **Package architecture**: Object structure and analysis pipeline overview.

---

# tinydenseR 0.0.2.0001

## On-disk caching for `get.map()`

`get.map()` supports on-disk caching (`.cache.on.disk = TRUE`, default),
serializing large per-sample data to disk to reduce peak RAM usage for
large datasets. All downstream functions read from cache transparently.

Cache management: `tdr_cache_info()`, `tdr_cache_validate()`,
`tdr_cache_cleanup()`.
