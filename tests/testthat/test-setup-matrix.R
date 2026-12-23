#####
# Copyright 2025 Novartis Biomedical Research Inc.
#
# SPDX-License-Identifier: MIT
#####

# ======================================================================
# test-setup-matrix.R
#
# setup.tdr.obj.matrix(): step-wise setup for one gene-by-cell matrix
# (BPCells IterableMatrix or dgCMatrix) plus per-cell metadata.
#   - same object and results as RunTDR() before get.embedding()
#   - same sample handling (order, filtering, sample-level metadata)
#   - optional Harmony
#   - persisted on-disk cache, also read in a separate R session
#   - saved object holds a reference to the BPCells directory, no counts
#   - import_cell_annotations() on the returned object
# Shared .cp_* helpers: helper-cache-persist.R
# ======================================================================

library(testthat)
library(tinydenseR)

# Five libraries concatenated column-wise, in non-alphabetical order; libE
# has fewer cells than .min.cells.per.sample and is dropped. `scale`
# multiplies the expression level (more non-zero entries, same cells);
# `n` is the number of cells in each of the four libraries kept.
.sm_data <- function(dir, scale = 1, seed = 7, n = 160) {
  libs <- c(libC = n, libA = n, libE = 6, libB = n, libD = n)
  genes <- c(paste0("g", 1:150), "MT-CO1", "RPL5")
  lib <- rep(names(libs), times = libs)
  cell_ids <- paste0(lib, "_AAAC", sequence(libs))
  n <- length(cell_ids)
  withr::with_seed(seed, {
    type <- sample(c("TypeA", "TypeB"), n, replace = TRUE)
    lam <- matrix(0.3 * scale, length(genes), n, dimnames = list(genes, cell_ids))
    lam[genes[1:20], type == "TypeA"] <- 6 * scale
    lam[genes[21:40], type == "TypeB"] <- 6 * scale
    lam[c("MT-CO1", "RPL5"), ] <- 3 * scale
    counts <- matrix(stats::rpois(length(lam), lam), nrow(lam), dimnames = dimnames(lam))
    doublet <- ifelse(stats::runif(n) < 0.1, "doublet", "singlet")
  })
  dgc <- methods::as(counts, "dgCMatrix")
  bp <- BPCells::convert_matrix_type(methods::as(dgc, "IterableMatrix"), "uint32_t")
  BPCells::write_matrix_dir(bp, dir, overwrite = TRUE)
  meta <- data.frame(
    row.names = cell_ids,
    sample = lib,
    batch = ifelse(lib %in% c("libC", "libA", "libE"), "b1", "b2"),
    group = ifelse(lib %in% c("libC", "libB"), "ctrl", "trt"),
    celltype = type,
    doublet = doublet,
    doublet_factor = factor(doublet),
    doublet_flag = doublet == "doublet",
    n_umi = colSums(counts),
    stringsAsFactors = FALSE
  )
  list(bp = BPCells::open_matrix_dir(dir), dgc = dgc, meta = meta, dir = dir)
}

# Size of an object saved with saveRDS(), and of a BPCells directory
.sm_rds_size <- function(o) {
  f <- withr::local_tempfile(fileext = ".rds")
  saveRDS(o, f)
  file.size(f)
}
.sm_dir_size <- function(p) {
  sum(file.size(list.files(p, full.names = TRUE, recursive = TRUE)))
}

# Cells kept in the object (see ?setup.tdr.obj.matrix, "Cell annotations")
.sm_kept <- function(meta, x) {
  meta[meta$sample %in% rownames(x@metadata), , drop = FALSE]
}

.sm_steps <- function(x, meta, .celltype.vec = NULL, ...) {
  x <- get.landmarks(x, .seed = 42, .verbose = FALSE)
  x <- get.graph(x, .seed = 42, .verbose = FALSE)
  x <- import_cell_annotations(x, .cell.meta = .sm_kept(meta, x),
                               .sample.var = "sample",
                               .celltype.vec = .celltype.vec, .verbose = FALSE)
  get.map(x, .seed = 42, .verbose = FALSE, ...)
}

.sm_compare_to_runtdr <- function(step, run) {
  for (s in c("cells", "metadata", "assay", "landmark.embed",
              "landmark.annot", "graphs", "density")) {
    expect_identical(methods::slot(step, s), methods::slot(run, s), label = s)
  }
  # @integration: identical except the UMAP model's nearest-neighbour index,
  # an external pointer (memory address); it must return the same neighbours
  strip <- function(o) { i <- o@integration; i$umap.model$nn_index <- NULL; i }
  expect_identical(strip(step), strip(run))
  nn <- function(o) lapply(0:9, function(k) o@integration$umap.model$nn_index$ann$getNNsByItem(k, 10))
  expect_identical(nn(step), nn(run))
  expect_identical(.cp_read_cellmap(step), .cp_read_cellmap(run))
  cfg <- function(o) {
    o@config[setdiff(names(o@config), c(".cache.root", "source.env"))]
  }
  expect_identical(cfg(step), cfg(run))
  expect_identical(colnames(step@config$source.env$mat),
                   colnames(run@config$source.env$mat))
  # get.embedding() was not run
  expect_length(step@sample.embed, 0L)
  expect_false(length(run@sample.embed) == 0L)
}

# ── Same result as RunTDR() ─────────────────────────────────────────────

test_that("setup.tdr.obj.matrix() + steps give RunTDR()'s object before get.embedding()", {
  skip_if_not_installed("BPCells")
  fx <- .sm_data(withr::local_tempdir())
  run <- suppressMessages(suppressWarnings(
    RunTDR(fx$bp, .cell.meta = fx$meta, .sample.var = "sample",
           .celltype.vec = "celltype", .seed = 42, .verbose = FALSE)
  ))
  x <- setup.tdr.obj.matrix(fx$bp, .cell.meta = fx$meta, .sample.var = "sample",
                            .celltype.vec = "celltype", .verbose = FALSE)
  step <- suppressMessages(suppressWarnings(
    .sm_steps(x, fx$meta, .celltype.vec = "celltype")
  ))
  .sm_compare_to_runtdr(step, run)
  # The active celltyping is the requested column, at cell level too
  expect_true(.cp_consistent(step, "celltyping"))
  tdr_cache_cleanup(run) |> suppressMessages()
  tdr_cache_cleanup(step) |> suppressMessages()
})

test_that("a dgCMatrix gives the same result as the BPCells matrix", {
  skip_if_not_installed("BPCells")
  fx <- .sm_data(withr::local_tempdir())
  a <- suppressWarnings(.sm_steps(
    setup.tdr.obj.matrix(fx$bp, fx$meta, "sample", .verbose = FALSE),
    fx$meta, .cache.on.disk = FALSE))
  b <- suppressWarnings(.sm_steps(
    setup.tdr.obj.matrix(fx$dgc, fx$meta, "sample", .verbose = FALSE),
    fx$meta, .cache.on.disk = FALSE))
  for (s in c("cells", "metadata", "assay", "landmark.annot", "graphs",
              "density", "cellmap")) {
    expect_identical(methods::slot(a, s), methods::slot(b, s), label = s)
  }
})

# ── Sample handling ─────────────────────────────────────────────────────

test_that("samples, their order, filtering and sample-level metadata match RunTDR()", {
  skip_if_not_installed("BPCells")
  fx <- .sm_data(withr::local_tempdir())
  x <- setup.tdr.obj.matrix(fx$bp, fx$meta, "sample", .verbose = FALSE)

  # First-occurrence order; libE (6 cells < 10) dropped
  expect_identical(names(x@cells), c("libC", "libA", "libB", "libD"))
  expect_identical(rownames(x@metadata), names(x@cells))
  expect_identical(unname(x@config$sampling$n.cells), rep(160L, 4))
  # Only columns constant within every sample become sample-level metadata
  expect_identical(colnames(x@metadata),
                   c("sample", "batch", "group", "n.perSample", "n.cells",
                     "log10.n.cells"))
  # Cell indices point at each sample's own cells in the source matrix
  src <- colnames(x@config$source.env$mat)
  for (s in names(x@cells)) {
    expect_true(all(startsWith(src[x@cells[[s]]], paste0(s, "_"))), label = s)
  }
  expect_false(any(startsWith(src, "libE_")))
  expect_identical(x@config$backend, "matrix")
  expect_null(x@integration$harmony.var)

  # A higher threshold drops more, as in RunTDR()
  y <- setup.tdr.obj.matrix(fx$bp, fx$meta, "sample",
                            .min.cells.per.sample = 200, .verbose = FALSE) |>
    tryCatch(error = conditionMessage)
  expect_match(y, "No samples have >= 200 cells", fixed = TRUE)
})

test_that("setup.tdr.obj.matrix() validates its inputs", {
  skip_if_not_installed("BPCells")
  fx <- .sm_data(withr::local_tempdir())
  expect_error(setup.tdr.obj.matrix(as.matrix(fx$dgc), fx$meta, "sample"),
               "x must be a BPCells IterableMatrix or a dgCMatrix", fixed = TRUE)
  expect_error(setup.tdr.obj.matrix(fx$bp, fx$meta, "sample", .assay.type = "cyto"),
               "only supports .assay.type = 'RNA'", fixed = TRUE)
  d <- fx$dgc
  colnames(d)[2] <- colnames(d)[1]
  expect_error(setup.tdr.obj.matrix(d, fx$meta, "sample"),
               "colnames(x) (cell IDs) must be unique", fixed = TRUE)
  expect_error(setup.tdr.obj.matrix(fx$bp, fx$meta, "nope"),
               ".sample.var 'nope' not found in .cell.meta.", fixed = TRUE)
})

# ── Harmony is optional ─────────────────────────────────────────────────

test_that(".harmony.var works as in setup.tdr.obj() and matches RunTDR()", {
  skip_if_not_installed("BPCells")
  fx <- .sm_data(withr::local_tempdir())
  x <- setup.tdr.obj.matrix(fx$bp, fx$meta, "sample", .harmony.var = "batch",
                            .verbose = FALSE)
  expect_identical(x@integration$harmony.var, "batch")
  # Harmony prints progress to stdout and stderr even when not verbose
  utils::capture.output(utils::capture.output({
    run <- suppressMessages(suppressWarnings(
      RunTDR(fx$bp, .cell.meta = fx$meta, .sample.var = "sample",
             .harmony.var = "batch", .seed = 42, .verbose = FALSE)
    ))
    step <- suppressMessages(suppressWarnings(.sm_steps(x, fx$meta)))
  }), type = "message")
  expect_false(is.null(step@integration$harmony.obj))
  .sm_compare_to_runtdr(step, run)
  # Not a sample-level column: same error as setup.tdr.obj()
  expect_error(setup.tdr.obj.matrix(fx$bp, fx$meta, "sample",
                                    .harmony.var = "celltype", .verbose = FALSE),
               "Variables not found in metadata: celltype", fixed = TRUE)
  tdr_cache_cleanup(run) |> suppressMessages()
  tdr_cache_cleanup(step) |> suppressMessages()
})

# ── Persisted cache, saved object, separate session ─────────────────────

test_that("the persisted cache works with the matrix backend, also in another R session", {
  skip_if_not_installed("BPCells")
  skip_on_cran()
  d <- .cp_durable_dir()
  fx <- .sm_data(file.path(d, "counts_bpcells"))
  x <- setup.tdr.obj.matrix(fx$bp, fx$meta, "sample", .verbose = FALSE)
  pers <- suppressWarnings(.sm_steps(x, fx$meta, .celltype.vec = "doublet",
                                     .cache.on.disk = TRUE, .cache.persist = TRUE,
                                     .cache.path = file.path(d, "cache")))
  mem <- suppressWarnings(.sm_steps(x, fx$meta, .celltype.vec = "doublet",
                                    .cache.on.disk = FALSE))
  expect_true(isTRUE(pers@config$.cache.persist))
  expect_message(tdr_cache_validate(pers), "sizes checked", fixed = TRUE)
  expect_identical(.cp_read_cellmap(pers), .cp_read_cellmap(mem))
  expect_identical(pers@density, mem@density)

  saved <- file.path(d, "tdr.rds")
  saveRDS(pers, saved)
  ref <- vapply(c("clustering", "celltyping", "nearest.lm", "fuzzy.graphs"),
                function(s) rlang::hash(.tdr_get_map_slot_all(pers, s)), "")
  expr <- vapply(names(pers@cells), function(s) {
    sum(.get_sample_matrix(NULL, pers, s) |> methods::as("dgCMatrix"))
  }, numeric(1))

  out <- .cp_rscript(sprintf('
    x <- readRDS(%s)
    tdr_cache_validate(x)
    h <- vapply(c("clustering", "celltyping", "nearest.lm", "fuzzy.graphs"),
                function(s) rlang::hash(tinydenseR:::.tdr_get_map_slot_all(x, s)), "")
    e <- vapply(names(x@cells), function(s) {
      sum(methods::as(tinydenseR:::.get_sample_matrix(NULL, x, s), "dgCMatrix"))
    }, numeric(1))
    cat("HASH=", paste(h, collapse = ","), "\\n", sep = "")
    cat("EXPR=", paste(e, collapse = ","), "\\n", sep = "")
  ', deparse(saved)))
  expect_true(any(grepl("^Cache OK: .* \\(persisted cache: sizes checked\\)", out)))
  expect_identical(sub("^HASH=", "", grep("^HASH=", out, value = TRUE)),
                   paste(ref, collapse = ","))
  expect_identical(sub("^EXPR=", "", grep("^EXPR=", out, value = TRUE)),
                   paste(expr, collapse = ","))
})

test_that("the saved object references the BPCells directory and holds none of its counts", {
  skip_if_not_installed("BPCells")
  d <- .cp_durable_dir()
  # Same cells and genes; scale = 10 gives several times more non-zero counts
  lo <- .sm_data(file.path(d, "lo"), scale = 1)
  hi <- .sm_data(file.path(d, "hi"), scale = 10)
  expect_gt(.sm_dir_size(hi$dir), 2 * .sm_dir_size(lo$dir))

  x_lo <- setup.tdr.obj.matrix(lo$bp, lo$meta, "sample", .verbose = FALSE)
  x_hi <- setup.tdr.obj.matrix(hi$bp, hi$meta, "sample", .verbose = FALSE)
  expect_s4_class(x_hi@config$source.env$mat, "IterableMatrix")
  # The object does not grow with the amount of data in the matrix
  expect_lt(abs(.sm_rds_size(x_hi) - .sm_rds_size(x_lo)), 0.01 * .sm_rds_size(x_lo))
  expect_lt(.sm_rds_size(x_hi), 0.25 * .sm_dir_size(hi$dir))

  # After the pipeline (persisted cache), reading expression still needs
  # the directory: the counts are not in the saved object
  pers <- suppressWarnings(.sm_steps(x_hi, hi$meta, .cache.on.disk = TRUE,
                                     .cache.persist = TRUE,
                                     .cache.path = file.path(d, "cache")))
  f <- file.path(d, "tdr.rds")
  saveRDS(pers, f)
  moved <- paste0(hi$dir, "_moved")
  file.rename(hi$dir, moved)
  expect_error(sum(.get_sample_matrix(NULL, readRDS(f), "libA") |>
                     methods::as("dgCMatrix")))
  file.rename(moved, hi$dir)
  expect_gt(sum(.get_sample_matrix(NULL, readRDS(f), "libA") |>
                  methods::as("dgCMatrix")), 0)
})

test_that("with more cells the saved object grows by cell names and indices only", {
  skip_if_not_installed("BPCells")
  d <- withr::local_tempdir()
  # Same genes and expression level; ten times the cells per library
  few <- .sm_data(file.path(d, "few"), n = 160)
  many <- .sm_data(file.path(d, "many"), n = 1600)
  x_few <- setup.tdr.obj.matrix(few$bp, few$meta, "sample", .verbose = FALSE)
  x_many <- setup.tdr.obj.matrix(many$bp, many$meta, "sample", .verbose = FALSE)
  added <- sum(lengths(x_many@cells)) - sum(lengths(x_few@cells))
  expect_identical(added, 4L * (1600L - 160L))

  grow_rds <- .sm_rds_size(x_many) - .sm_rds_size(x_few)
  grow_dir <- .sm_dir_size(many$dir) - .sm_dir_size(few$dir)
  # The counts on disk grow with the cells
  expect_gt(grow_dir, 5 * .sm_dir_size(few$dir))
  # The saved object grows by a few bytes per added cell
  expect_lt(grow_rds / added, 20)
  # That growth is cell names and cell indices: a small multiple of the two
  # saved on their own (the reference holds them for the matrix on disk and
  # again for the cells kept)
  names_idx <- .sm_rds_size(list(colnames(x_many@config$source.env$mat),
                                 x_many@cells))
  expect_lt(grow_rds, 3 * names_idx)
})

# ── Cell annotations ────────────────────────────────────────────────────

test_that("import_cell_annotations() works on the object for categorical per-cell columns", {
  skip_if_not_installed("BPCells")
  fx <- .sm_data(withr::local_tempdir())
  x <- setup.tdr.obj.matrix(fx$bp, fx$meta, "sample", .verbose = FALSE)

  # Before get.landmarks() there are no landmarks to label: clear error
  expect_error(import_cell_annotations(x, .cell.meta = .sm_kept(fx$meta, x),
                                       .sample.var = "sample", .verbose = FALSE),
               "No landmarks in the object: run get.landmarks() and get.graph()",
               fixed = TRUE)

  x <- suppressWarnings(get.landmarks(x, .seed = 42, .verbose = FALSE))
  x <- get.graph(x, .seed = 42, .verbose = FALSE)

  # The full table still has the dropped sample: rejected, hence .sm_kept()
  expect_error(import_cell_annotations(x, .cell.meta = fx$meta, .sample.var = "sample",
                                       .verbose = FALSE),
               "does not match total cell count", fixed = TRUE)

  kept <- .sm_kept(fx$meta, x)
  y <- import_cell_annotations(x, .cell.meta = kept, .sample.var = "sample",
                               .celltype.vec = "doublet", .verbose = FALSE)
  # character and factor columns are imported; logical and numeric are not
  expect_true(all(c("celltype", "doublet", "doublet_factor") %in%
                    list_celltyping_solutions(y)))
  expect_false(any(c("doublet_flag", "n_umi") %in% list_celltyping_solutions(y)))
  expect_identical(y@landmark.annot$celltyping$ids, y@landmark.annot$celltyping$doublet)

  # Cell-level labels after get.map(), persisted cache
  pers <- get.map(y, .seed = 42, .verbose = FALSE, .cache.on.disk = TRUE,
                  .cache.persist = TRUE, .cache.path = .cp_durable_dir())
  expect_true(.cp_consistent(pers, "celltyping"))
  expect_true(all(unlist(.tdr_get_map_slot_all(pers, "celltyping")) %in%
                    c("singlet", "doublet", "..low.confidence..")))

  # Importing again after get.map() without activation needs no write folder
  withr::local_options(tinydenseR.cache.path = NULL)
  z <- import_cell_annotations(pers, .cell.meta = kept, .sample.var = "sample",
                               .verbose = FALSE)
  expect_identical(z@cellmap, pers@cellmap)
})
