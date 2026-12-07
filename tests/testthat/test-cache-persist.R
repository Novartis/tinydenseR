#####
# Copyright 2025 Novartis Biomedical Research Inc.
#
# Licensed under the MIT License (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
# https://www.mit.edu/~amini/LICENSE.md
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#####

# ======================================================================
# test-cache-persist.R
#
# Persisted, write-once on-disk cache: get.map(.cache.persist = TRUE)
# and the .cache.path / .cache.persist arguments of celltyping(),
# set_active_celltyping(), import_cell_annotations(), recluster() and
# set_active_clustering().  Each test names the requirement it covers
# (R1-R3, C1-C5) and its test ID (T1-T12).  Helpers: helper-cache-persist.R
# ======================================================================

library(testthat)
library(tinydenseR)

.cp_cells_dir <- withr::local_tempdir(.local_envir = testthat::teardown_env())

# Graph-stage object with two celltyping and two clustering solutions
# stored at landmark level; the active ones are "orig" / the default
# Leiden solution, so the cube is mapped with consistent per-cell labels.
.cp_graph2 <- local({
  g <- NULL
  function() {
    if (is.null(g)) {
      o <- .cp_build_graph(cells_dir = .cp_cells_dir)
      first_cl <- setdiff(names(o@landmark.annot$clustering), "ids")[1]
      o <- lm.cluster(o, .cl.resolution.parameter = 5, .column.name = "res5",
                      .verbose = FALSE)
      o <- set_active_clustering(o, first_cl, .verbose = FALSE)
      o <- celltyping(o, .cp_ct_map(o, swap = TRUE), .name = "swap",
                      .verbose = FALSE)
      o <- celltyping(o, .cp_ct_map(o), .name = "orig", .verbose = FALSE)
      g <<- o
    }
    g
  }
})

# A persisted cube in a fresh temporary folder (removed with the test).
.cp_cube <- function(env = parent.frame()) {
  d <- .cp_durable_dir(env)
  .cp_map(.cp_graph2(), .cache.persist = TRUE, .cache.path = d)
}

.cp_under <- function(paths, dir) {
  all(startsWith(unname(paths),
                 paste0(normalizePath(dir, winslash = "/"), "/")))
}

# The five functions, each applied with optional extra arguments.
.cp_five <- list(
  celltyping = list(slot = "celltyping", fn = function(o, ...) {
    celltyping(o, .cp_ct_map(GetTDR(o), swap = TRUE), .name = "new",
               .verbose = FALSE, ...)
  }),
  set_active_celltyping = list(slot = "celltyping", fn = function(o, ...) {
    set_active_celltyping(o, "swap", .verbose = FALSE, ...)
  }),
  import_cell_annotations = list(slot = "celltyping", fn = function(o, ...) {
    import_cell_annotations(o, .cell.meta = .cp_cell_meta(GetTDR(o)),
                            .sample.var = "sample", .celltype.vec = "colX",
                            .verbose = FALSE, ...)
  }),
  recluster = list(slot = "clustering", fn = function(o, ...) {
    suppressWarnings(recluster(o, .cl.resolution.parameter = 20,
                               .column.name = "res20", .verbose = FALSE, ...))
  }),
  set_active_clustering = list(slot = "clustering", fn = function(o, ...) {
    suppressWarnings(set_active_clustering(o, "res5", .verbose = FALSE, ...))
  })
)

.cp_readonly_re <- "cache is persisted and read-only; give .cache.path"

# ── C1: get.map(.cache.persist) ─────────────────────────────────────────

test_that("T2/C1: .cache.persist = TRUE requires .cache.path and .cache.on.disk", {
  expect_error(
    .cp_map(.cp_graph2(), .cache.persist = TRUE),
    ".cache.persist = TRUE requires .cache.path: a folder that outlives the R session (not tempdir()).",
    fixed = TRUE
  )
  d <- withr::local_tempdir()
  expect_error(
    .cp_map(.cp_graph2(), .cache.persist = TRUE, .cache.path = d,
            .cache.on.disk = FALSE),
    ".cache.persist = TRUE requires .cache.on.disk = TRUE: a persisted cache lives on disk.",
    fixed = TRUE
  )
  for (bad in list(NA, "yes", c(TRUE, TRUE), 1)) {
    expect_error(.cp_map(.cp_graph2(), .cache.persist = bad),
                 ".cache.persist must be TRUE or FALSE.", fixed = TRUE)
  }
  # Nothing was written by the failed calls
  expect_length(list.files(d, recursive = TRUE, all.files = TRUE), 0L)
})

test_that("T1/R1: explicit .cache.persist = FALSE is identical to the default", {
  a <- .cp_map(.cp_graph2())
  b <- .cp_map(.cp_graph2(), .cache.persist = FALSE)
  expect_false(".cache.persist" %in% names(b@config))
  expect_identical(names(a@config), names(b@config))
  expect_true(b@config$.cache.root %in% .tdr_cleanup_env$registered_dirs)
  expect_identical(.cp_read_cellmap(a), .cp_read_cellmap(b))
  expect_identical(a@density, b@density)
  tdr_cache_cleanup(a) |> suppressMessages()
  tdr_cache_cleanup(b) |> suppressMessages()
})

test_that("C1: a persisted get.map() is not registered for deletion and records .cache.persist", {
  d <- .cp_durable_dir()
  cube <- .cp_map(.cp_graph2(), .cache.persist = TRUE, .cache.path = d)
  root <- cube@config$.cache.root
  expect_identical(dirname(root), normalizePath(d))
  expect_match(basename(root), "^run_[0-9]{8}_[0-9]{6}_[0-9a-f]{8}$")
  expect_false(root %in% .tdr_cleanup_env$registered_dirs)
  expect_true(isTRUE(cube@config$.cache.persist))
  expect_setequal(list.files(root),
                  c("clustering", "celltyping", "nearest.lm", "fuzzy.graphs"))
  expect_true(.cp_consistent(cube, "celltyping"))
  expect_true(.cp_consistent(cube, "clustering"))

  # Re-mapping without .cache.persist gives an ordinary, non-persisted object
  re <- .cp_map(cube)
  expect_null(re@config$.cache.persist)
  expect_true(re@config$.cache.root %in% .tdr_cleanup_env$registered_dirs)
  tdr_cache_cleanup(re) |> suppressMessages()
})

test_that("T8/C1: persisted, non-persisted and in-memory maps hold identical cell-level data", {
  cube <- .cp_cube()
  disk <- .cp_map(.cp_graph2())
  mem  <- .cp_map(.cp_graph2(), .cache.on.disk = FALSE)
  expect_identical(.cp_read_cellmap(cube), .cp_read_cellmap(mem))
  expect_identical(.cp_read_cellmap(disk), .cp_read_cellmap(mem))
  expect_identical(cube@density, mem@density)
  expect_identical(cube@landmark.annot, mem@landmark.annot)
  tdr_cache_cleanup(disk) |> suppressMessages()
})

test_that("R2/C1: get.map() never reuses an existing run folder of a persisted cache", {
  d <- .cp_durable_dir()
  key <- "run_20260101_000000_deadbeef"
  dir.create(file.path(d, key, "clustering"), recursive = TRUE)
  sentinel <- file.path(d, key, "clustering", "sample1.rds")
  saveRDS("do not touch", sentinel)
  md5 <- .cp_md5_dir(file.path(d, key))

  testthat::local_mocked_bindings(.tdr_make_run_key = function() key)
  cube <- .cp_map(.cp_graph2(), .cache.persist = TRUE, .cache.path = d)
  expect_false(identical(basename(cube@config$.cache.root), key))
  expect_identical(.cp_md5_dir(file.path(d, key)), md5)
  expect_identical(readRDS(sentinel), "do not touch")
})

test_that("C1: write folders get distinct run folders without touching the caller's RNG", {
  d <- withr::local_tempdir()
  set.seed(1)
  seed_before <- .Random.seed
  a <- .tdr_cache_new_run_dir(d)
  b <- .tdr_cache_new_run_dir(d)
  expect_identical(.Random.seed, seed_before)
  expect_false(identical(a, b))
  expect_true(dir.exists(a) && dir.exists(b))
  # Same user seed in "another session" still gives another folder
  set.seed(1)
  c <- .tdr_cache_new_run_dir(d)
  expect_false(c %in% c(a, b))
})

# ── C2: write-once relabelling ──────────────────────────────────────────

for (nm in names(.cp_five)) {
  local({
    nm <- nm
    spec <- .cp_five[[nm]]
    test_that(paste0("T4/R2/C2: ", nm, "() on a persisted cube writes only to a new write folder"), {
      cube <- .cp_cube()
      root <- cube@config$.cache.root
      md5 <- .cp_md5_dir(root)
      saved <- withr::local_tempfile(fileext = ".rds")
      saveRDS(cube, saved)
      wd <- withr::local_tempdir()

      out <- spec$fn(cube, .cache.path = wd)

      # Persisted files unchanged (every byte, no new or removed files)
      expect_identical(.cp_md5_dir(root), md5)
      # Only the rewritten slot moved, into one new run folder under wd
      expect_true(.cp_under(.cp_paths(out, spec$slot), wd))
      run_dirs <- unique(dirname(dirname(.cp_paths(out, spec$slot))))
      expect_length(run_dirs, 1L)
      expect_identical(list.files(wd), basename(run_dirs))
      for (s in setdiff(c("clustering", "celltyping", "nearest.lm", "fuzzy.graphs"),
                        spec$slot)) {
        expect_identical(.cp_paths(out, s), .cp_paths(cube, s))
      }
      expect_identical(out@config$.cache.root, root)
      expect_true(isTRUE(out@config$.cache.persist))
      rec <- out@config$.cache.write.dirs
      expect_identical(rec$path, run_dirs)
      expect_identical(rec$slot, spec$slot)
      expect_false(rec$persist)
      # Session-scoped by default
      expect_true(run_dirs %in% .tdr_cleanup_env$registered_dirs)

      # Both objects are internally consistent
      expect_true(.cp_consistent(out, spec$slot))
      reloaded <- readRDS(saved)
      expect_identical(.cp_read_cellmap(reloaded), .cp_read_cellmap(cube))
      expect_true(.cp_consistent(reloaded, "celltyping"))
      expect_true(.cp_consistent(reloaded, "clustering"))

      # Same per-cell result as the non-persisted, in-memory equivalent
      mem <- spec$fn(.cp_map(.cp_graph2(), .cache.on.disk = FALSE))
      expect_identical(.cp_read_cellmap(out), .cp_read_cellmap(mem))
      expect_identical(out@density, mem@density)
    })

    test_that(paste0("T5/R3/C2: ", nm, "() on a persisted cube without a write folder stops; nothing changes"), {
      withr::local_options(tinydenseR.cache.path = NULL)
      cube <- .cp_cube()
      parent <- dirname(cube@config$.cache.root)
      md5 <- .cp_md5_dir(parent)
      expect_error(spec$fn(cube), .cp_readonly_re, fixed = TRUE)
      expect_identical(.cp_md5_dir(parent), md5)
    })
  })
}

test_that("C2: write-folder lookup order is .cache.path, @config$.cache.write.root, option", {
  cube <- .cp_cube()
  d_arg <- withr::local_tempdir()
  d_cfg <- withr::local_tempdir()
  d_opt <- withr::local_tempdir()
  withr::local_options(tinydenseR.cache.path = d_opt)

  o1 <- celltyping(cube, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE)
  expect_true(.cp_under(.cp_paths(o1, "celltyping"), d_opt))

  cube2 <- cube
  cube2@config$.cache.write.root <- d_cfg
  o2 <- celltyping(cube2, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE)
  expect_true(.cp_under(.cp_paths(o2, "celltyping"), d_cfg))

  o3 <- celltyping(cube2, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE,
                   .cache.path = d_arg)
  expect_true(.cp_under(.cp_paths(o3, "celltyping"), d_arg))
  # .cache.write.root is never set automatically
  expect_null(o1@config$.cache.write.root)
  expect_identical(o3@config$.cache.write.root, d_cfg)
})

test_that("R2/C2: every call creates a new run folder; earlier write folders are not modified", {
  cube <- .cp_cube()
  wd <- withr::local_tempdir()
  o1 <- celltyping(cube, .cp_ct_map(cube, swap = TRUE), .name = "a",
                   .verbose = FALSE, .cache.path = wd)
  dir1 <- o1@config$.cache.write.dirs$path
  md5_1 <- .cp_md5_dir(dir1)
  o2 <- set_active_celltyping(o1, "orig", .verbose = FALSE, .cache.path = wd)
  expect_identical(.cp_md5_dir(dir1), md5_1)
  expect_length(o2@config$.cache.write.dirs$path, 2L)
  expect_identical(o2@config$.cache.write.dirs$path[1], dir1)
  dir2 <- o2@config$.cache.write.dirs$path[2]
  expect_false(identical(dir1, dir2))
  expect_true(.cp_under(.cp_paths(o2, "celltyping"), dir2))
  expect_true(.cp_consistent(o1, "celltyping"))
  expect_true(.cp_consistent(o2, "celltyping"))
})

test_that("C2: .cache.persist = TRUE keeps the write folder past the session", {
  cube <- .cp_cube()
  wd <- .cp_durable_dir()
  o <- celltyping(cube, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE,
                  .cache.path = wd, .cache.persist = TRUE)
  rec <- o@config$.cache.write.dirs
  expect_true(rec$persist)
  expect_false(rec$path %in% .tdr_cleanup_env$registered_dirs)
})

test_that("C2: import_cell_annotations() writes only when it activates a column", {
  cube <- .cp_cube()
  root <- cube@config$.cache.root
  md5 <- .cp_md5_dir(root)
  wd <- withr::local_tempdir()

  # No activation: landmark-level import only; nothing written, no write
  # folder needed even without one configured
  withr::with_options(list(tinydenseR.cache.path = NULL), {
    o <- import_cell_annotations(cube, .cell.meta = .cp_cell_meta(cube),
                                 .sample.var = "sample", .verbose = FALSE)
  })
  expect_null(o@config$.cache.write.dirs)
  expect_identical(o@cellmap, cube@cellmap)
  expect_true(all(c("colX", "colY") %in% list_celltyping_solutions(o)))

  # Activation: exactly one write folder, referenced by the object
  o <- import_cell_annotations(cube, .cell.meta = .cp_cell_meta(cube),
                               .sample.var = "sample", .celltype.vec = "colY",
                               .verbose = FALSE, .cache.path = wd)
  rec <- o@config$.cache.write.dirs
  expect_identical(nrow(rec), 1L)
  expect_true(.cp_under(.cp_paths(o, "celltyping"), rec$path))
  expect_true(.cp_consistent(o, "celltyping"))
  expect_length(list.files(wd), 1L)
  expect_identical(.cp_md5_dir(root), md5)
})

test_that("R3/C2: a write folder inside the persisted run folder is refused", {
  cube <- .cp_cube()
  root <- cube@config$.cache.root
  md5 <- .cp_md5_dir(root)
  expect_error(
    celltyping(cube, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE,
               .cache.path = file.path(root, "mine")),
    "is inside the persisted cache folder", fixed = TRUE
  )
  expect_identical(.cp_md5_dir(root), md5)
})

test_that("R3/C2: a failed write leaves no partial write folder and a clear message", {
  cube <- .cp_cube()
  root <- cube@config$.cache.root
  md5 <- .cp_md5_dir(root)
  wd <- withr::local_tempdir()
  n <- 0L
  real_write <- .tdr_cache_write
  testthat::local_mocked_bindings(.tdr_cache_write = function(...) {
    n <<- n + 1L
    if (n == 2L) stop("disk full")
    real_write(...)
  })
  expect_error(
    celltyping(cube, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE,
               .cache.path = wd),
    "disk full\nThis object's cache is persisted and read-only", fixed = TRUE
  )
  expect_length(list.files(wd), 0L)
  expect_identical(.cp_md5_dir(root), md5)
})

test_that("R1/C2: .cache.path / .cache.persist are ignored with a warning on non-persisted objects", {
  wd <- withr::local_tempdir()
  for (on_disk in c(TRUE, FALSE)) {
    obj <- .cp_map(.cp_graph2(), .cache.on.disk = on_disk)
    ref <- celltyping(obj, .cp_ct_map(obj, swap = TRUE), .name = "n",
                      .verbose = FALSE)
    expect_warning(
      got <- celltyping(obj, .cp_ct_map(obj, swap = TRUE), .name = "n",
                        .verbose = FALSE, .cache.path = wd),
      "apply only to persisted caches", fixed = TRUE
    )
    expect_warning(
      set_active_clustering(obj, "res5", .verbose = FALSE, .cache.persist = TRUE),
      "apply only to persisted caches", fixed = TRUE
    ) |> suppressWarnings()
    expect_identical(got@cellmap, ref@cellmap)
    expect_identical(got@config, ref@config)
    expect_length(list.files(wd), 0L)
    if (on_disk) tdr_cache_cleanup(got) |> suppressMessages()
  }
  obj <- .cp_map(.cp_graph2(), .cache.on.disk = FALSE)
  expect_error(celltyping(obj, .cp_ct_map(obj), .cache.persist = NA),
               ".cache.persist must be TRUE or FALSE.", fixed = TRUE)
  expect_error(celltyping(obj, .cp_ct_map(obj), .cache.path = 1),
               ".cache.path must be a single non-empty character string.",
               fixed = TRUE)
})

# ── T6: read-only persisted folder ──────────────────────────────────────

test_that("T6/R3: with a read-only persisted folder, the five functions need .cache.path and never fail with a raw permission error", {
  skip_if_not(.cp_can_make_readonly(),
              "file permissions cannot make a folder read-only here (Windows, or running as root)")
  withr::local_options(tinydenseR.cache.path = NULL)
  cube <- .cp_cube()
  parent <- dirname(cube@config$.cache.root)
  md5 <- .cp_md5_dir(parent)
  .cp_set_readonly(parent, TRUE)
  withr::defer(.cp_set_readonly(parent, FALSE))

  for (nm in names(.cp_five)) {
    spec <- .cp_five[[nm]]
    wd <- withr::local_tempdir()
    out <- spec$fn(cube, .cache.path = wd)
    expect_true(.cp_under(.cp_paths(out, spec$slot), wd), label = nm)
    expect_true(.cp_consistent(out, spec$slot), label = nm)

    expect_error(spec$fn(cube), .cp_readonly_re, fixed = TRUE)
    # Pointing the write folder at the read-only cube folder (or below it)
    expect_error(spec$fn(cube, .cache.path = parent),
                 paste0("Cannot write to the write folder '", parent, "'"),
                 fixed = TRUE)
    expect_error(spec$fn(cube, .cache.path = file.path(parent, "new")),
                 "Cannot create the write folder", fixed = TRUE)
  }
  expect_identical(.cp_md5_dir(parent), md5)
})

# ── T7: two analysts share one saved cube ───────────────────────────────

test_that("T7/R2: two analysts loading the same saved cube each read their own labels", {
  cube <- .cp_cube()
  root <- cube@config$.cache.root
  md5 <- .cp_md5_dir(root)
  saved <- withr::local_tempfile(fileext = ".rds")
  saveRDS(cube, saved)

  d1 <- withr::local_tempdir()
  d2 <- withr::local_tempdir()
  a1 <- readRDS(saved)
  a2 <- readRDS(saved)
  a1 <- celltyping(a1, .cp_ct_map(a1, swap = TRUE), .name = "a1",
                   .verbose = FALSE, .cache.path = d1)
  cls <- levels(a2@landmark.annot$clustering$ids)
  a2 <- celltyping(a2, list(Only = cls), .name = "a2", .verbose = FALSE,
                   .cache.path = d2)

  expect_true(.cp_under(.cp_paths(a1, "celltyping"), d1))
  expect_true(.cp_under(.cp_paths(a2, "celltyping"), d2))
  r1 <- unique(unlist(.tdr_get_map_slot_all(a1, "celltyping")))
  r2 <- unique(unlist(.tdr_get_map_slot_all(a2, "celltyping")))
  expect_true(all(r1 %in% c("TypeA", "TypeB", "..low.confidence..")))
  expect_true(all(r2 %in% c("Only", "..low.confidence..")))
  expect_true(.cp_consistent(a1, "celltyping"))
  expect_true(.cp_consistent(a2, "celltyping"))
  expect_false(identical(.tdr_get_map_slot_all(a1, "celltyping"),
                         .tdr_get_map_slot_all(a2, "celltyping")))

  expect_identical(.cp_md5_dir(root), md5)
  fresh <- readRDS(saved)
  expect_identical(.cp_read_cellmap(fresh), .cp_read_cellmap(cube))
})

# ── T3: survives the session (real separate R processes) ────────────────

test_that("T3/C1: a persisted cube survives the building session and reads back identically", {
  skip_on_cran()
  d <- withr::local_tempdir()
  cube_file <- file.path(d, "cube.rds")
  hash_file <- file.path(d, "hashes.rds")

  .cp_rscript(sprintf('
    cache <- file.path(%1$s, "cache")
    obj <- get.map(.cp_build_graph(cells_dir = %1$s), .verbose = FALSE,
                   .seed = 42, .cache.persist = TRUE, .cache.path = cache)
    saveRDS(obj, %2$s)
    slots <- c("clustering", "nearest.lm", "fuzzy.graphs")
    h <- lapply(stats::setNames(slots, slots), function(s) {
      vapply(names(obj@cells), function(sn) {
        rlang::hash(get.cellmap(obj, .slot = s, .sample = sn))
      }, character(1))
    })
    saveRDS(h, %3$s)
  ', deparse(d), deparse(cube_file), deparse(hash_file)))

  out <- .cp_rscript(sprintf('
    obj <- readRDS(%1$s)
    tdr_cache_validate(obj)
    slots <- c("clustering", "nearest.lm", "fuzzy.graphs")
    h <- lapply(stats::setNames(slots, slots), function(s) {
      vapply(names(obj@cells), function(sn) {
        rlang::hash(get.cellmap(obj, .slot = s, .sample = sn))
      }, character(1))
    })
    stopifnot(identical(h, readRDS(%2$s)))
    cat("ROOT=", obj@config$.cache.root, "\\n", sep = "")
    cat("SESSION2_OK\\n")
  ', deparse(cube_file), deparse(hash_file)))

  expect_true("SESSION2_OK" %in% out)
  expect_true(any(grepl("^Cache OK: 12 file\\(s\\) verified", out)))
  root <- sub("^ROOT=", "", grep("^ROOT=", out, value = TRUE))
  # Still there after both child sessions have ended
  expect_true(dir.exists(root))
  h <- readRDS(hash_file)
  expect_length(unlist(h), 12L)
})

# ── T10: dispatch through Seurat / SCE / SE ─────────────────────────────

.cp_containers <- function() {
  out <- list()
  if (requireNamespace("SeuratObject", quietly = TRUE)) {
    counts <- Matrix::sparseMatrix(
      i = 1:3, j = 1:3, x = 1, dims = c(3, 3),
      dimnames = list(paste0("gene", 1:3), paste0("cell", 1:3))
    )
    out$Seurat <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = counts))
  }
  if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    out$SingleCellExperiment <- SingleCellExperiment::SingleCellExperiment(
      assays = list(counts = matrix(1, nrow = 3, ncol = 3))
    )
  }
  if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    out$SummarizedExperiment <- SummarizedExperiment::SummarizedExperiment(
      assays = list(counts = matrix(1, nrow = 3, ncol = 3))
    )
  }
  out
}

for (cls in c("Seurat", "SingleCellExperiment", "SummarizedExperiment")) {
  local({
    cls <- cls
    test_that(paste0("T10/C2: the five functions are write-once through the ", cls, " wrapper"), {
      pkg <- switch(cls, Seurat = "SeuratObject", cls)
      skip_if_not_installed(pkg)
      withr::local_options(tinydenseR.cache.path = NULL)
      cube <- .cp_cube()
      root <- cube@config$.cache.root
      md5 <- .cp_md5_dir(root)
      container <- SetTDR(.cp_containers()[[cls]], cube)
      expect_s4_class(container, cls)

      for (nm in names(.cp_five)) {
        spec <- .cp_five[[nm]]
        wd <- withr::local_tempdir()
        res <- suppressWarnings(spec$fn(container, .cache.path = wd))
        expect_true(inherits(res, cls), label = paste(cls, nm))
        out <- GetTDR(res)
        expect_true(.cp_under(.cp_paths(out, spec$slot), wd), label = paste(cls, nm))
        expect_true(.cp_consistent(out, spec$slot), label = paste(cls, nm))
        expect_error(suppressWarnings(spec$fn(container)), .cp_readonly_re,
                     fixed = TRUE)
      }
      expect_identical(.cp_md5_dir(root), md5)
      expect_identical(.cp_read_cellmap(GetTDR(container)), .cp_read_cellmap(cube))
    })
  })
}

# ── T11: get.subset() on a persisted cube ───────────────────────────────

test_that("T11/R2: get.subset() on a persisted cube works and the child cache is its own", {
  cube <- .cp_cube()
  root <- cube@config$.cache.root
  md5 <- .cp_md5_dir(root)
  first_cluster <- levels(cube@landmark.annot$clustering$ids)[1]

  child <- get.subset(cube, .id = first_cluster, .id.from = "clustering",
                      .verbose = FALSE)
  expect_null(child@config$.cache.root)
  expect_null(child@config$.cache.persist)
  expect_null(child@config$.cache.write.dirs)

  child <- child |>
    get.landmarks(.verbose = FALSE, .seed = 42) |>
    get.graph(.k = 5, .scale = FALSE, .verbose = FALSE, .seed = 42) |>
    get.map(.verbose = FALSE, .seed = 42)
  expect_false(identical(child@config$.cache.root, root))
  expect_false(startsWith(child@config$.cache.root, paste0(root, "/")))
  expect_null(child@config$.cache.persist)
  expect_true(child@config$.cache.root %in% .tdr_cleanup_env$registered_dirs)

  child <- suppressWarnings(recluster(child, .cl.resolution.parameter = 5,
                                      .verbose = FALSE))
  expect_true(.cp_consistent(child, "clustering"))
  expect_identical(.cp_md5_dir(root), md5)
  tdr_cache_cleanup(child) |> suppressMessages()
})

# ── C3: cleanup never deletes a persisted cache ─────────────────────────

test_that("T9/C3: tdr_cache_cleanup() on a persisted object deletes only session-scoped write folders", {
  cube <- .cp_cube()
  root <- cube@config$.cache.root
  md5 <- .cp_md5_dir(root)
  wd_s <- withr::local_tempdir()
  wd_p <- .cp_durable_dir()

  o <- celltyping(cube, .cp_ct_map(cube, swap = TRUE), .name = "s",
                  .verbose = FALSE, .cache.path = wd_s)
  o <- suppressWarnings(recluster(o, .cl.resolution.parameter = 20,
                                  .verbose = FALSE, .cache.path = wd_p,
                                  .cache.persist = TRUE))
  rec <- o@config$.cache.write.dirs
  session_dir <- rec$path[!rec$persist]
  persist_dir <- rec$path[rec$persist]
  persist_md5 <- .cp_md5_dir(persist_dir)

  msgs <- testthat::capture_messages(cl <- tdr_cache_cleanup(o))
  expect_true(any(grepl(paste0("Persisted cache kept (write-once, never deleted by ",
                               "tdr_cache_cleanup()): ", root), msgs, fixed = TRUE)))
  expect_true(any(grepl("Removed 1 session-scoped write folder(s)", msgs, fixed = TRUE)))
  expect_true(any(grepl("Kept 1 persisted write folder(s)", msgs, fixed = TRUE)))
  expect_true(any(grepl("Cleared cell-level celltyping labels", msgs, fixed = TRUE)))

  expect_false(dir.exists(session_dir))
  expect_false(session_dir %in% .tdr_cleanup_env$registered_dirs)
  expect_identical(.cp_md5_dir(root), md5)
  expect_identical(.cp_md5_dir(persist_dir), persist_md5)

  expect_identical(cl@config$.cache.root, root)
  expect_true(isTRUE(cl@config$.cache.persist))
  expect_identical(cl@config$.cache.write.dirs$path, persist_dir)
  expect_null(cl@cellmap$celltyping$ids)
  expect_identical(cl@cellmap$clustering, o@cellmap$clustering)
  expect_identical(cl@cellmap$nearest.lm, cube@cellmap$nearest.lm)
  expect_identical(cl@cellmap$fuzzy.graphs, cube@cellmap$fuzzy.graphs)
  expect_true(.cp_consistent(cl, "clustering"))

  # The cleared celltyping slot can be regenerated into a new write folder
  wd2 <- withr::local_tempdir()
  re <- set_active_celltyping(cl, "s", .verbose = FALSE, .cache.path = wd2)
  expect_true(.cp_consistent(re, "celltyping"))
})

test_that("T9/C3: tdr_cache_cleanup() on a fresh persisted cube removes nothing", {
  cube <- .cp_cube()
  root <- cube@config$.cache.root
  md5 <- .cp_md5_dir(root)
  msgs <- testthat::capture_messages(cl <- tdr_cache_cleanup(cube))
  expect_true(any(grepl("Removed 0 session-scoped write folder(s)", msgs, fixed = TRUE)))
  expect_identical(.cp_md5_dir(root), md5)
  expect_identical(cl@cellmap, cube@cellmap)
  expect_identical(cl@config, cube@config)
})

# ── C4: tdr_cache_info() ────────────────────────────────────────────────

test_that("C4: tdr_cache_info() reports persistence and write folders", {
  cube <- .cp_cube()
  msgs <- testthat::capture_messages(info <- tdr_cache_info(cube))
  expect_true(info$persisted)
  expect_identical(nrow(info$write_dirs), 0L)
  expect_true(any(grepl("Persisted:     yes", msgs, fixed = TRUE)))
  expect_true(any(grepl("Write folders: 0", msgs, fixed = TRUE)))

  wd <- withr::local_tempdir()
  o <- celltyping(cube, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE,
                  .cache.path = wd)
  msgs <- testthat::capture_messages(info <- tdr_cache_info(o))
  expect_identical(info$write_dirs, o@config$.cache.write.dirs)
  expect_true(any(grepl("Write folders: 1", msgs, fixed = TRUE)))
  expect_true(any(grepl(paste0(info$write_dirs$path, "  [celltyping; session-scoped]"),
                        msgs, fixed = TRUE)))
  expect_identical(info$root, cube@config$.cache.root)
  expect_identical(info$n_files, 16L)
})

# ── validate: size check for persisted caches ───────────────────────────

test_that("tdr_cache_validate() checks file sizes for persisted caches only", {
  cube <- .cp_cube()
  expect_message(tdr_cache_validate(cube),
                 "Cache OK: 16 file(s) verified (persisted cache: sizes checked).",
                 fixed = TRUE)
  # A rewritten file of a different size is caught
  f <- .cp_paths(cube, "celltyping")[["sample2"]]
  saveRDS(c(readRDS(f), extra = "x"), f, compress = FALSE)
  expect_error(tdr_cache_validate(cube), "SIZE MISMATCH: celltyping/sample2",
               fixed = TRUE)
  # ...also at DE entry points (quiet validation)
  expect_error(.tdr_cache_validate_quiet(cube), "SIZE MISMATCH", fixed = TRUE)

  # Non-persisted caches: unchanged behaviour (existence only)
  obj <- celltyping(.cp_map(.cp_graph2()), .cp_ct_map(.cp_graph2()),
                    .verbose = FALSE)
  g <- .cp_paths(obj, "celltyping")[["sample2"]]
  saveRDS(c(readRDS(g), extra = "x"), g, compress = FALSE)
  expect_message(tdr_cache_validate(obj), "Cache OK: 16 file(s) verified.",
                 fixed = TRUE)
  tdr_cache_cleanup(obj) |> suppressMessages()
})

# ── C5: tdr_cache_relocate() ────────────────────────────────────────────

test_that("T12/C5: a moved persisted cache is relocated, validates and reads identically", {
  cube <- .cp_cube()
  wd <- withr::local_tempdir()
  cube <- celltyping(cube, .cp_ct_map(cube, swap = TRUE), .name = "w",
                     .verbose = FALSE, .cache.path = wd)
  reads <- .cp_read_cellmap(cube)
  old_root <- cube@config$.cache.root
  write_paths <- .cp_paths(cube, "celltyping")

  dest <- withr::local_tempdir()
  expect_true(file.copy(old_root, dest, recursive = TRUE))
  unlink(old_root, recursive = TRUE)
  new_root <- file.path(dest, basename(old_root))
  expect_error(tdr_cache_validate(cube, .verbose = FALSE), "MISSING")

  expect_message(moved <- tdr_cache_relocate(cube, new_root),
                 "Relocated cache root:", fixed = TRUE)
  expect_identical(moved@config$.cache.root, normalizePath(new_root, winslash = "/"))
  expect_silent(tdr_cache_validate(moved, .verbose = FALSE))
  expect_identical(.cp_read_cellmap(moved), reads)
  # Attributes kept; write-folder paths (outside the root) untouched
  for (s in c("clustering", "nearest.lm", "fuzzy.graphs")) {
    pick <- function(o, sn) {
      if (s == "clustering") o@cellmap$clustering$ids[[sn]] else o@cellmap[[s]][[sn]]
    }
    for (sn in names(moved@cells)) {
      v_new <- pick(moved, sn)
      v_old <- pick(cube, sn)
      expect_identical(attributes(v_new), attributes(v_old))
      expect_true(startsWith(v_new, moved@config$.cache.root))
    }
  }
  expect_identical(.cp_paths(moved, "celltyping"), write_paths)

  # The relocated object still honours write-once against its new root
  md5 <- .cp_md5_dir(new_root)
  wd2 <- withr::local_tempdir()
  o <- suppressWarnings(recluster(moved, .cl.resolution.parameter = 20,
                                  .verbose = FALSE, .cache.path = wd2))
  expect_true(.cp_consistent(o, "clustering"))
  expect_identical(.cp_md5_dir(new_root), md5)
})

test_that("T12/C5: tdr_cache_relocate() refuses size mismatches, missing files and non-persisted objects", {
  cube <- .cp_cube()
  old_root <- cube@config$.cache.root
  dest <- withr::local_tempdir()
  file.copy(old_root, dest, recursive = TRUE)
  new_root <- file.path(dest, basename(old_root))

  f <- file.path(new_root, "nearest.lm", "sample3.rds")
  writeBin(readBin(f, "raw", file.size(f))[-1], f)
  expect_error(tdr_cache_relocate(cube, new_root),
               "SIZE MISMATCH: nearest.lm/sample3", fixed = TRUE)
  unlink(f)
  expect_error(tdr_cache_relocate(cube, new_root),
               "MISSING: nearest.lm/sample3", fixed = TRUE)
  expect_error(tdr_cache_relocate(cube, file.path(dest, "nope")),
               ".new.root does not exist", fixed = TRUE)

  obj <- .cp_map(.cp_graph2())
  expect_error(tdr_cache_relocate(obj, new_root),
               "tdr_cache_relocate() is for persisted caches", fixed = TRUE)
  expect_error(tdr_cache_relocate(list(), new_root), "x must be a TDRObj.",
               fixed = TRUE)
  tdr_cache_cleanup(obj) |> suppressMessages()
})

# ── T8: equivalence of downstream results ───────────────────────────────

test_that("T8/R1: in-memory, non-persisted and persisted caches give identical downstream results", {
  g <- .cp_build_graph(n_samples = 6, cells_dir = .cp_cells_dir)
  d <- .cp_durable_dir()
  wd <- withr::local_tempdir()
  objs <- list(
    mem  = .cp_map(g, .cache.on.disk = FALSE),
    disk = .cp_map(g),
    pers = .cp_map(g, .cache.persist = TRUE, .cache.path = d)
  )
  run <- function(o, persisted) {
    o <- celltyping(o, .cp_ct_map(o), .name = "late", .verbose = FALSE,
                    .cache.path = if (persisted) wd)
    des <- model.matrix(~ group, data = o@metadata)
    o <- get.lm(o, .design = des, .verbose = FALSE)
    o <- get.lm(o, .design = des[, 1, drop = FALSE], .model.name = "reduced",
                .verbose = FALSE)
    o <- get.embedding(o, .full.model = "default", .red.model = "reduced",
                       .term.of.interest = "group", .verbose = FALSE)
    set.seed(1)
    o <- get.plsD(o, .coef.col = "groupB", .ncomp = 2, .verbose = FALSE)
    o <- get.pbDE(o, .design = des, .verbose = FALSE)
    o <- get.pbDE(o, .mode = "marker", .id = "cluster.1", .verbose = FALSE)
    utils::capture.output(
      o <- get.markerDE(o, .id1 = "TypeA", .id.from = "celltyping")
    )
    o
  }
  res <- lapply(names(objs), function(nm) {
    suppressMessages(suppressWarnings(run(objs[[nm]], nm == "pers")))
  })
  names(res) <- names(objs)
  expect_true(.cp_under(.cp_paths(res$pers, "celltyping"), wd))

  # The comparison is not vacuous
  expect_setequal(names(res$mem@results), c("lm", "pls", "pb", "marker"))
  expect_false(is.null(res$mem@sample.embed))

  se_mem <- SummarizedExperiment::assays(as.SummarizedExperiment(res$mem))
  expect_setequal(names(se_mem), c("counts", "normcounts", "logcounts"))
  for (nm in c("disk", "pers")) {
    expect_identical(.cp_read_cellmap(res[[nm]]), .cp_read_cellmap(res$mem),
                     label = nm)
    for (s in setdiff(methods::slotNames(res$mem), c("cellmap", "config"))) {
      expect_identical(methods::slot(res[[nm]], s), methods::slot(res$mem, s),
                       label = paste(nm, s))
    }
    expect_identical(
      SummarizedExperiment::assays(as.SummarizedExperiment(res[[nm]])),
      se_mem, label = nm
    )
  }
  tdr_cache_cleanup(res$disk) |> suppressMessages()
})

# ── Every get.map() run gets its own run folder ─────────────────────────

test_that("R2: get.map() runs that draw the same run key never share a run folder", {
  key <- "run_20261207_121314_1234abcd"
  testthat::local_mocked_bindings(.tdr_make_run_key = function() key)
  parent <- withr::local_tempdir()
  g <- .cp_graph2()

  # Ordinary vs ordinary (default .cache.path users, e.g. HPC job arrays)
  a <- .cp_map(g, .cache.path = parent)
  md5_a <- .cp_md5_dir(a@config$.cache.root)
  reads_a <- .cp_read_cellmap(a)
  b <- .cp_map(celltyping(g, .cp_ct_map(g, swap = TRUE), .verbose = FALSE),
               .cache.path = parent)
  expect_identical(basename(a@config$.cache.root), key)
  expect_false(identical(a@config$.cache.root, b@config$.cache.root))
  expect_identical(.cp_md5_dir(a@config$.cache.root), md5_a)
  expect_identical(.cp_read_cellmap(a), reads_a)

  # Persisted first, then an ordinary run in the same parent
  parent2 <- .cp_durable_dir()
  cube <- .cp_map(g, .cache.persist = TRUE, .cache.path = parent2)
  md5_cube <- .cp_md5_dir(cube@config$.cache.root)
  other <- .cp_map(g, .cache.path = parent2)
  expect_false(identical(other@config$.cache.root, cube@config$.cache.root))
  expect_false(cube@config$.cache.root %in% .tdr_cleanup_env$registered_dirs)
  expect_identical(.cp_md5_dir(cube@config$.cache.root), md5_cube)

  # Results are unaffected by the folder name
  expect_identical(.cp_read_cellmap(other), .cp_read_cellmap(cube))
  for (o in list(a, b, other)) tdr_cache_cleanup(o) |> suppressMessages()
})

test_that("R2: build and relabel writes never replace an existing file", {
  d <- withr::local_tempdir()
  first <- .tdr_cache_write_new(1:3, d, "clustering", "s1")
  expect_identical(readRDS(first), 1:3)
  expect_error(
    .tdr_cache_write_new(4:6, d, "clustering", "s1", .hint = "HINT"),
    "file already exists", fixed = TRUE
  )
  expect_error(
    .tdr_cache_write_new(4:6, d, "clustering", "s1", .hint = "HINT"),
    "\nHINT", fixed = TRUE
  )
  expect_identical(readRDS(first), 1:3)
})

# ── No delete path ever removes a persisted folder ──────────────────────

test_that("R2: an in-memory re-map of a persisted cube drops its cache root; cleanup cannot delete the cube", {
  cube <- .cp_cube()
  root <- cube@config$.cache.root
  md5 <- .cp_md5_dir(root)
  mem <- .cp_map(cube, .cache.on.disk = FALSE)
  expect_null(mem@config$.cache.root)
  expect_null(mem@config$.cache.persist)
  mem2 <- suppressMessages(tdr_cache_cleanup(mem))
  expect_true(dir.exists(root))
  expect_identical(.cp_md5_dir(root), md5)
  expect_identical(.cp_read_cellmap(cube), .cp_read_cellmap(mem))
})

test_that("R2: persisted run folders and persistent write folders carry the marker; others do not", {
  cube <- .cp_cube()
  expect_true(file.exists(file.path(cube@config$.cache.root, ".tdr_persisted")))
  wd <- .cp_durable_dir()
  s <- celltyping(cube, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE,
                  .cache.path = wd)
  p <- celltyping(cube, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE,
                  .cache.path = wd, .cache.persist = TRUE)
  expect_false(file.exists(file.path(s@config$.cache.write.dirs$path, ".tdr_persisted")))
  expect_true(file.exists(file.path(p@config$.cache.write.dirs$path, ".tdr_persisted")))
  obj <- .cp_map(.cp_graph2())
  expect_false(file.exists(file.path(obj@config$.cache.root, ".tdr_persisted")))
  tdr_cache_cleanup(obj) |> suppressMessages()
})

test_that("R2: tdr_cache_cleanup() refuses to delete a persisted folder even from a non-persisted object", {
  cube <- .cp_cube()
  root <- cube@config$.cache.root
  md5 <- .cp_md5_dir(root)
  foreign <- cube
  foreign@config$.cache.persist <- NULL
  expect_error(tdr_cache_cleanup(foreign), "will not delete", fixed = TRUE)
  expect_identical(.cp_md5_dir(root), md5)
  # Same when the root is only derived from the path strings
  foreign@config$.cache.root <- NULL
  expect_error(tdr_cache_cleanup(foreign), "will not delete", fixed = TRUE)
  expect_identical(.cp_md5_dir(root), md5)
})

test_that("R2: session-end cleanup never deletes a folder that is, contains or lies inside a persisted one", {
  skip_on_cran()
  d <- withr::local_tempdir()
  out <- .cp_rscript(sprintf('
    d <- %s
    mk <- function(...) { p <- file.path(d, ...); dir.create(p, recursive = TRUE); p }
    marked  <- mk("marked");  tinydenseR:::.tdr_cache_write_marker(marked)
    parent  <- mk("parent");  tinydenseR:::.tdr_cache_write_marker(mk("parent", "child"))
    inside  <- mk("marked", "inner")
    plain   <- mk("plain")
    for (x in c(marked, parent, inside, plain)) {
      file.create(file.path(x, "f.rds"))
      tinydenseR:::.tdr_cache_register_cleanup(x)
    }
    cat("REGISTERED\\n")
  ', deparse(d)))
  expect_true("REGISTERED" %in% out)
  expect_true(file.exists(file.path(d, "marked", "f.rds")))
  expect_true(file.exists(file.path(d, "parent", "f.rds")))
  expect_true(file.exists(file.path(d, "parent", "child", ".tdr_persisted")))
  expect_true(file.exists(file.path(d, "marked", "inner", "f.rds")))
  expect_false(dir.exists(file.path(d, "plain")))
})

test_that("R2: persisted-object cleanup keeps a session-scoped write folder that contains a persisted one", {
  cube <- .cp_cube()
  wd <- withr::local_tempdir()
  o <- celltyping(cube, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE,
                  .cache.path = wd)
  sdir <- o@config$.cache.write.dirs$path
  dir.create(file.path(sdir, "nested"))
  .tdr_cache_write_marker(file.path(sdir, "nested"))
  msgs <- testthat::capture_messages(cl <- tdr_cache_cleanup(o))
  expect_true(dir.exists(sdir))
  expect_true(any(grepl("persisted", msgs[grepl(sdir, msgs, fixed = TRUE)])))
  expect_identical(cl@config$.cache.write.dirs, o@config$.cache.write.dirs)
  expect_identical(cl@cellmap, o@cellmap)
})

# ── Reference (Symphony) solutions: switching back restores kNN labels ───

test_that("set_active_celltyping() restores reference per-cell labels exactly in every cache mode", {
  d <- .cp_cells_dir
  fx <- .cp_build_symphony(cells_dir = d)
  for (mode in c("memory", "disk", "persisted")) {
    cube_dir <- .cp_durable_dir()
    obj <- switch(mode,
      memory    = .cp_map_symphony(fx, .cache.on.disk = FALSE),
      disk      = .cp_map_symphony(fx),
      persisted = .cp_map_symphony(fx, .cache.persist = TRUE,
                                   .cache.path = cube_dir)
    )
    l0 <- .tdr_get_map_slot_all(obj, "celltyping")
    comp0 <- obj@density$composition$celltyping
    wd <- withr::local_tempdir()
    wpath <- if (mode == "persisted") wd

    cls <- levels(obj@landmark.annot$clustering$ids)
    o2 <- celltyping(obj, list(All = cls), .name = "manual", .verbose = FALSE,
                     .cache.path = wpath)
    expect_false(identical(.tdr_get_map_slot_all(o2, "celltyping"), l0),
                 label = mode)

    o3 <- set_active_celltyping(o2, "cell_type", .verbose = FALSE)
    expect_identical(.tdr_get_map_slot_all(o3, "celltyping"), l0, label = mode)
    expect_identical(o3@density$composition$celltyping, comp0, label = mode)
    if (mode != "memory") {
      # Restored from the reference files written by get.map(): no new write
      expect_identical(o3@cellmap$celltyping$ids, obj@cellmap$celltyping$ids,
                       label = mode)
    }
    if (mode == "disk") tdr_cache_cleanup(o3) |> suppressMessages()
  }
})

test_that("reference per-cell labels survive in-place rewrites of a non-persisted cache", {
  fx <- .cp_build_symphony(cells_dir = .cp_cells_dir)
  obj <- .cp_map_symphony(fx)
  l0 <- .tdr_get_map_slot_all(obj, "celltyping")
  cls <- levels(obj@landmark.annot$clustering$ids)
  o2 <- celltyping(obj, list(All = cls), .name = "manual", .verbose = FALSE)
  o2 <- celltyping(o2, list(Other = cls), .name = "manual2", .verbose = FALSE)
  o3 <- set_active_celltyping(o2, "cell_type", .verbose = FALSE)
  expect_identical(.tdr_get_map_slot_all(o3, "celltyping"), l0)
  tdr_cache_cleanup(o3) |> suppressMessages()
})

test_that("a reference solution overwritten at landmark level is re-derived, not restored", {
  fx <- .cp_build_symphony(cells_dir = .cp_cells_dir)
  obj <- .cp_map_symphony(fx, .cache.on.disk = FALSE)
  cls <- levels(obj@landmark.annot$clustering$ids)
  o2 <- celltyping(obj, list(All = cls), .name = "cell_type", .verbose = FALSE)
  o3 <- set_active_celltyping(o2, "cell_type", .verbose = FALSE)
  expect_true(.cp_consistent(o3, "celltyping"))
  expect_true(all(unlist(.tdr_get_map_slot_all(o3, "celltyping")) %in%
                    c("All", "..low.confidence..")))
})

test_that("reference solution files are validated, relocated and cleaned up with the cache", {
  fx <- .cp_build_symphony(cells_dir = .cp_cells_dir)
  cube <- .cp_map_symphony(fx, .cache.persist = TRUE,
                           .cache.path = .cp_durable_dir())
  root <- cube@config$.cache.root
  expect_true(dir.exists(file.path(root, "celltyping.ref")))
  l0 <- .tdr_get_map_slot_all(cube, "celltyping")

  dest <- withr::local_tempdir()
  file.copy(root, dest, recursive = TRUE)
  moved <- suppressMessages(tdr_cache_relocate(cube, file.path(dest, basename(root))))
  cls <- levels(moved@landmark.annot$clustering$ids)
  o2 <- celltyping(moved, list(All = cls), .name = "manual", .verbose = FALSE,
                   .cache.path = withr::local_tempdir())
  unlink(file.path(root, "celltyping.ref"), recursive = TRUE)
  o3 <- set_active_celltyping(o2, "cell_type", .verbose = FALSE)
  expect_identical(.tdr_get_map_slot_all(o3, "celltyping"), l0)

  broken <- celltyping(cube, list(All = cls), .name = "manual",
                       .verbose = FALSE, .cache.path = withr::local_tempdir())
  # Only the stored reference files are missing now ($ids is in the write folder)
  expect_error(tdr_cache_validate(broken, .verbose = FALSE),
               "MISSING: celltyping.ref:cell_type/", fixed = TRUE)

  obj <- .cp_map_symphony(fx)
  cl <- suppressMessages(tdr_cache_cleanup(obj))
  expect_null(cl@cellmap$celltyping$solutions)
})

# ── Sample names that differ only in letter case ────────────────────────

test_that("get.map() refuses on-disk caching of sample names that differ only in case", {
  g <- .cp_graph2()
  nm <- c("DonorA", "donora", "C", "D")
  cells <- stats::setNames(g@cells, nm)
  meta <- data.frame(row.names = nm, group = c("A", "B", "A", "B"))
  h <- setup.tdr.obj(.cells = cells, .meta = meta, .markers = g@config$markers,
                     .assay.type = "cyto", .verbose = FALSE) |>
    get.landmarks(.verbose = FALSE, .seed = 42) |>
    get.graph(.k = 5, .scale = FALSE, .seed = 42, .verbose = FALSE)

  for (persist in c(FALSE, TRUE)) {
    parent <- .cp_durable_dir()
    expect_error(
      .cp_map(h, .cache.path = parent, .cache.persist = persist),
      "Sample names that differ only in letter case cannot be cached on disk: 'DonorA' / 'donora'.",
      fixed = TRUE
    )
    expect_length(list.files(parent, all.files = TRUE, no.. = TRUE), 0L)
  }
  # In memory there is no file to collide: unchanged behaviour
  mem <- .cp_map(h, .cache.on.disk = FALSE)
  expect_identical(names(mem@cellmap$clustering$ids), nm)
})

# ── Cleanup ownership and removed session-scoped write folders ──────────

test_that("R2: cleanup in another R session never deletes write folders this session created", {
  skip_on_cran()
  cube <- .cp_cube()
  o <- celltyping(cube, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE,
                  .cache.path = withr::local_tempdir())
  wdir <- o@config$.cache.write.dirs$path
  md5 <- .cp_md5_dir(wdir)
  saved <- withr::local_tempfile(fileext = ".rds")
  saveRDS(o, saved)

  out <- .cp_rscript(sprintf('
    o <- readRDS(%s)
    msgs <- character(0)
    cl <- withCallingHandlers(tdr_cache_cleanup(o), message = function(m) {
      msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")
    })
    cat(msgs, sep = "")
    cat("KEPT_RECORD=", identical(cl@config$.cache.write.dirs, o@config$.cache.write.dirs), "\\n", sep = "")
    cat("KEPT_SLOT=", identical(cl@cellmap, o@cellmap), "\\n", sep = "")
  ', deparse(saved)))

  expect_true(dir.exists(wdir))
  expect_identical(.cp_md5_dir(wdir), md5)
  expect_true(any(grepl("not created in this R session", out, fixed = TRUE)))
  expect_true("KEPT_RECORD=TRUE" %in% out)
  expect_true("KEPT_SLOT=TRUE" %in% out)
  expect_true(.cp_consistent(o, "celltyping"))
})

test_that("R3: a removed session-scoped write folder is reported clearly and cleaned from the object", {
  cube <- .cp_cube()
  o <- celltyping(cube, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE,
                  .cache.path = withr::local_tempdir())
  wdir <- o@config$.cache.write.dirs$path
  # What the end of the creating session does
  unlink(wdir, recursive = TRUE)
  .tdr_cache_deregister(wdir)

  hint <- "session-scoped write folder"
  expect_error(get.cellmap(o, .slot = "celltyping", .sample = "sample1"),
               hint, fixed = TRUE)
  expect_error(.tdr_get_map_slot_all(o, "celltyping"), hint, fixed = TRUE)
  expect_error(tdr_cache_validate(o, .verbose = FALSE), hint, fixed = TRUE)

  msgs <- testthat::capture_messages(cl <- tdr_cache_cleanup(o))
  expect_true(any(grepl("no longer exist", msgs, fixed = TRUE)))
  expect_null(cl@config$.cache.write.dirs)
  expect_null(cl@cellmap$celltyping$ids)
  expect_identical(cl@cellmap$fuzzy.graphs, cube@cellmap$fuzzy.graphs)
})

# ── Persisted output must outlive the session ───────────────────────────

test_that("R2: persisted output is refused inside tempdir() or a session-scoped folder", {
  g <- .cp_graph2()
  in_tmp <- file.path(withr::local_tempdir(), "cube")
  expect_error(.cp_map(g, .cache.persist = TRUE, .cache.path = in_tmp),
               "inside this R session's temporary directory (tempdir())",
               fixed = TRUE)
  expect_false(dir.exists(in_tmp))

  cube <- .cp_cube()
  wd_tmp <- file.path(withr::local_tempdir(), "writes")
  expect_error(
    celltyping(cube, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE,
               .cache.path = wd_tmp, .cache.persist = TRUE),
    "inside this R session's temporary directory (tempdir())", fixed = TRUE
  )
  expect_false(dir.exists(wd_tmp))

  # A persistent write folder inside a session-scoped write folder
  o <- celltyping(cube, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE,
                  .cache.path = .cp_durable_dir())
  sdir <- o@config$.cache.write.dirs$path
  expect_error(
    suppressWarnings(recluster(o, .cl.resolution.parameter = 20, .verbose = FALSE,
                               .cache.path = sdir, .cache.persist = TRUE)),
    "is inside the session-scoped folder", fixed = TRUE
  )
  expect_identical(list.files(sdir, all.files = TRUE, no.. = TRUE),
                   "celltyping")

  # Session-scoped writes may still go to tempdir()
  ok <- celltyping(cube, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE,
                   .cache.path = wd_tmp)
  expect_true(.cp_consistent(ok, "celltyping"))
})

# ── R3: no side effects on refusal; failures are reported, not hidden ───

test_that("R3: a refused write folder inside the cube is not created", {
  cube <- .cp_cube()
  root <- cube@config$.cache.root
  bad <- file.path(root, "new-subdir")
  expect_error(
    celltyping(cube, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE,
               .cache.path = bad),
    "is inside the persisted cache folder", fixed = TRUE
  )
  expect_false(dir.exists(bad))
})

test_that("R3: get.map() reports a .cache.path it cannot create clearly", {
  f <- withr::local_tempfile()
  file.create(f)
  for (persist in c(FALSE, TRUE)) {
    path <- if (persist) {
      file.path(.cp_durable_dir(), basename(f), "x")
    } else {
      file.path(f, "x")
    }
    if (persist) file.create(dirname(path))
    expect_error(.cp_map(.cp_graph2(), .cache.path = path,
                         .cache.persist = persist),
                 "Cannot create .cache.path", fixed = TRUE)
  }
})

test_that("R3: a write folder cleanup cannot delete stays recorded and is reported", {
  skip_if_not(.cp_can_make_readonly(),
              "file permissions cannot make a folder read-only here (Windows, or running as root)")
  cube <- .cp_cube()
  wd <- withr::local_tempdir()
  o <- celltyping(cube, .cp_ct_map(cube, swap = TRUE), .verbose = FALSE,
                  .cache.path = wd)
  sdir <- o@config$.cache.write.dirs$path
  Sys.chmod(wd, "0555")
  withr::defer(Sys.chmod(wd, "0755"))

  msgs <- testthat::capture_messages(cl <- tdr_cache_cleanup(o))
  expect_true(dir.exists(sdir))
  expect_true(any(grepl("Could not delete", msgs, fixed = TRUE)))
  expect_true(any(grepl("Removed 0 session-scoped write folder(s)", msgs, fixed = TRUE)))
  expect_identical(cl@config$.cache.write.dirs, o@config$.cache.write.dirs)
  expect_identical(cl@cellmap, o@cellmap)
  expect_true(sdir %in% .tdr_cleanup_env$registered_dirs)

  # Same for a non-persisted cache root
  obj <- .cp_map(.cp_graph2(), .cache.path = withr::local_tempdir())
  root <- obj@config$.cache.root
  Sys.chmod(dirname(root), "0555")
  withr::defer(Sys.chmod(dirname(root), "0755"))
  expect_message(tdr_cache_cleanup(obj), "Could not delete cache directory",
                 fixed = TRUE)
  expect_true(dir.exists(root))
  expect_true(root %in% .tdr_cleanup_env$registered_dirs)
})

test_that("R3: an invalid .cache.path with .cache.persist = TRUE gets the clear message", {
  for (bad in list(1, c("a", "b"), character(0), NA_character_, "")) {
    expect_error(.cp_map(.cp_graph2(), .cache.persist = TRUE, .cache.path = bad),
                 ".cache.path must be a single non-empty character string.",
                 fixed = TRUE)
  }
})
