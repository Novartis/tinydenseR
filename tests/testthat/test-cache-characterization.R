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
# test-cache-characterization.R
#
# T0 / T1 (requirement R1): characterization tests that pin the on-disk
# cache behaviour of get.map(), the five functions that rewrite per-cell
# labels (celltyping, set_active_celltyping, import_cell_annotations,
# recluster, set_active_clustering), tdr_cache_cleanup(),
# tdr_cache_validate() and tdr_cache_info() as of commit cd34871.
# Written and run on the unmodified code; they must keep passing with
# the persisted-cache feature, proving that the defaults are unchanged.
# ======================================================================

library(testthat)
library(tinydenseR)

.cp_cells_dir <- withr::local_tempdir(.local_envir = testthat::teardown_env())
.cp_graph <- local({
  g <- NULL
  function() {
    if (is.null(g)) g <<- .cp_build_graph(cells_dir = .cp_cells_dir)
    g
  }
})

.run_key_re <- "^run_[0-9]{8}_[0-9]{6}_[0-9a-f]{8}$"
.slots_map  <- c("clustering", "nearest.lm", "fuzzy.graphs")

# ── get.map() ────────────────────────────────────────────────────────────

test_that("T0/R1: get.map() default writes a registered run folder under tempdir()", {
  obj <- .cp_map(.cp_graph())
  root <- obj@config$.cache.root

  expect_identical(dirname(root), .tdr_cache_root())
  expect_identical(dirname(root),
                   file.path(tempdir(), "tinydenseR_cache"))
  expect_match(basename(root), .run_key_re)
  expect_true(root %in% .tdr_cleanup_env$registered_dirs)
  expect_true(.tdr_cleanup_env$finalizer_set)

  # @config gains exactly .cache.root (and nothing persistence-related)
  expect_identical(
    names(obj@config),
    c("key", "sampling", "assay.type", "markers", "n.threads",
      "label.confidence", ".cache.root")
  )

  # One file per slot and sample; no celltyping slot without celltyping
  expect_setequal(list.files(root), .slots_map)
  for (s in .slots_map) {
    expect_setequal(list.files(file.path(root, s)),
                    paste0(names(obj@cells), ".rds"))
    for (sn in names(obj@cells)) {
      val <- switch(s, clustering = obj@cellmap$clustering$ids[[sn]],
                    obj@cellmap[[s]][[sn]])
      expect_true(.cp_is_path(val))
      expect_identical(as.character(val), file.path(root, s, paste0(sn, ".rds")))
      expect_identical(names(attributes(val)), c("schema_v", "bytes"))
      expect_identical(attr(val, "schema_v"), 3L)
      expect_equal(attr(val, "bytes"), file.size(val))
    }
  }
  expect_null(obj@cellmap$celltyping$ids)
  expect_length(list.files(root, pattern = "\\.(tmp|lock)$", recursive = TRUE), 0L)

  tdr_cache_cleanup(obj) |> suppressMessages()
})

test_that("T0/R1: get.map(.cache.path) writes under .cache.path and still registers it", {
  d <- withr::local_tempdir()
  obj <- .cp_map(.cp_graph(), .cache.path = file.path(d, "new", "sub"))
  root <- obj@config$.cache.root

  expect_identical(dirname(root),
                   normalizePath(file.path(d, "new", "sub"), mustWork = TRUE))
  expect_match(basename(root), .run_key_re)
  # Today the user-chosen folder is still deleted at session end
  expect_true(root %in% .tdr_cleanup_env$registered_dirs)
  expect_false(".cache.persist" %in% names(obj@config))

  tdr_cache_cleanup(obj) |> suppressMessages()
})

test_that("T0/R1: get.map(.cache.path) rejects an invalid path", {
  expect_error(.cp_map(.cp_graph(), .cache.path = c("a", "b")),
               ".cache.path must be a single non-empty character string.",
               fixed = TRUE)
  expect_error(.cp_map(.cp_graph(), .cache.path = ""),
               ".cache.path must be a single non-empty character string.",
               fixed = TRUE)
})

test_that("T0/R1: get.map(.cache.on.disk = FALSE) keeps everything in memory", {
  mem <- .cp_map(.cp_graph(), .cache.on.disk = FALSE)
  expect_null(mem@config$.cache.root)
  expect_identical(
    names(mem@config),
    c("key", "sampling", "assay.type", "markers", "n.threads",
      "label.confidence")
  )
  for (s in .slots_map) {
    entries <- switch(s, clustering = mem@cellmap$clustering$ids,
                      mem@cellmap[[s]])
    expect_false(any(vapply(entries, .cp_is_path, logical(1))))
  }

  # In-memory and on-disk read back identically
  disk <- .cp_map(.cp_graph())
  expect_identical(.cp_read_cellmap(disk), .cp_read_cellmap(mem))
  expect_identical(disk@density, mem@density)
  tdr_cache_cleanup(disk) |> suppressMessages()
})

test_that("T0/R1: the run folder is deleted when the building R session ends, even with .cache.path", {
  skip_on_cran()
  d <- withr::local_tempdir()
  out <- .cp_rscript(sprintf('
    obj <- get.map(.cp_build_graph(cells_dir = %1$s), .verbose = FALSE,
                   .seed = 42, .cache.path = %1$s)
    stopifnot(dir.exists(obj@config$.cache.root))
    cat("ROOT=", obj@config$.cache.root, "\\n", sep = "")
  ', deparse(d)))
  root <- sub("^ROOT=", "", grep("^ROOT=", out, value = TRUE))
  expect_length(root, 1L)
  expect_identical(dirname(root), normalizePath(d))
  expect_false(dir.exists(root))
})

# ── The five functions that rewrite per-cell labels ─────────────────────

test_that("T0/R1: celltyping() rewrites the celltyping files in place under .cache.root", {
  obj <- .cp_map(.cp_graph())
  root <- obj@config$.cache.root
  obj1 <- celltyping(obj, .cp_ct_map(obj), .name = "orig", .verbose = FALSE)

  expected <- file.path(root, "celltyping", paste0(names(obj1@cells), ".rds"))
  expect_identical(unname(.cp_paths(obj1, "celltyping")), expected)
  expect_true(all(file.exists(expected)))
  expect_true(.cp_consistent(obj1, "celltyping"))
  # Other slots untouched
  for (s in .slots_map) {
    expect_identical(.cp_paths(obj1, s), .cp_paths(obj, s))
  }
  md5_before <- .cp_md5_dir(root)
  reads_before <- .tdr_get_map_slot_all(obj1, "celltyping")

  obj2 <- celltyping(obj1, .cp_ct_map(obj1, swap = TRUE), .name = "swap",
                     .verbose = FALSE)
  # Same path strings, same file names: rewritten in place
  expect_identical(.cp_paths(obj2, "celltyping"), .cp_paths(obj1, "celltyping"))
  md5_after <- .cp_md5_dir(root)
  expect_identical(names(md5_after), names(md5_before))
  ct_files <- grep("^celltyping/", names(md5_before), value = TRUE)
  expect_true(all(md5_after[ct_files] != md5_before[ct_files]))
  other <- setdiff(names(md5_before), ct_files)
  expect_identical(md5_after[other], md5_before[other])
  expect_true(.cp_consistent(obj2, "celltyping"))

  # The observation in the prompt: obj2 <- celltyping(obj1, ...) changes
  # what obj1 reads (all 4 x 400 cells), while obj1's active landmark
  # solution is still "orig".
  reads_after <- .tdr_get_map_slot_all(obj1, "celltyping")
  n_changed <- vapply(names(reads_before), function(sn) {
    sum(reads_before[[sn]] != reads_after[[sn]])
  }, integer(1))
  expect_identical(unname(n_changed), rep(400L, 4))
  expect_identical(obj1@landmark.annot$celltyping$ids,
                   obj1@landmark.annot$celltyping$orig)
  expect_false(.cp_consistent(obj1, "celltyping"))

  tdr_cache_cleanup(obj2) |> suppressMessages()
})

test_that("T0/R1: celltyping(obj2 <- obj1) leaves obj1 unchanged in memory", {
  obj <- .cp_map(.cp_graph(), .cache.on.disk = FALSE)
  obj1 <- celltyping(obj, .cp_ct_map(obj), .name = "orig", .verbose = FALSE)
  before <- .tdr_get_map_slot_all(obj1, "celltyping")
  obj2 <- celltyping(obj1, .cp_ct_map(obj1, swap = TRUE), .verbose = FALSE)
  expect_identical(.tdr_get_map_slot_all(obj1, "celltyping"), before)
  expect_true(.cp_consistent(obj1, "celltyping"))
  expect_true(.cp_consistent(obj2, "celltyping"))
})

test_that("T0/R1: set_active_celltyping() rewrites the celltyping files in place", {
  obj <- .cp_map(.cp_graph())
  root <- obj@config$.cache.root
  obj <- celltyping(obj, .cp_ct_map(obj), .name = "orig", .verbose = FALSE)
  obj <- celltyping(obj, .cp_ct_map(obj, swap = TRUE), .name = "swap",
                    .verbose = FALSE)
  paths <- .cp_paths(obj, "celltyping")
  md5_before <- .cp_md5_dir(root)

  obj2 <- set_active_celltyping(obj, "orig", .verbose = FALSE)
  expect_identical(.cp_paths(obj2, "celltyping"), paths)
  expect_identical(unname(paths),
                   file.path(root, "celltyping", paste0(names(obj@cells), ".rds")))
  md5_after <- .cp_md5_dir(root)
  ct_files <- grep("^celltyping/", names(md5_before), value = TRUE)
  expect_true(all(md5_after[ct_files] != md5_before[ct_files]))
  expect_true(.cp_consistent(obj2, "celltyping"))
  tdr_cache_cleanup(obj2) |> suppressMessages()
})

test_that("T0/R1: import_cell_annotations(.celltype.vec) rewrites the celltyping files in place", {
  obj <- .cp_map(.cp_graph())
  root <- obj@config$.cache.root
  meta <- .cp_cell_meta(obj)
  obj2 <- import_cell_annotations(obj, .cell.meta = meta, .sample.var = "sample",
                                  .celltype.vec = "colX", .verbose = FALSE)
  expect_identical(unname(.cp_paths(obj2, "celltyping")),
                   file.path(root, "celltyping", paste0(names(obj@cells), ".rds")))
  expect_true(all(c("colX", "colY") %in% list_celltyping_solutions(obj2)))
  expect_identical(obj2@landmark.annot$celltyping$ids,
                   obj2@landmark.annot$celltyping$colX)
  expect_true(.cp_consistent(obj2, "celltyping"))
  tdr_cache_cleanup(obj2) |> suppressMessages()
})

test_that("T0/R1: recluster() rewrites the clustering files in place", {
  obj <- .cp_map(.cp_graph())
  root <- obj@config$.cache.root
  paths <- .cp_paths(obj, "clustering")
  others <- lapply(c("nearest.lm", "fuzzy.graphs"), .cp_paths, obj = obj)

  obj2 <- recluster(obj, .cl.resolution.parameter = 5, .column.name = "res5",
                    .verbose = FALSE)
  expect_identical(.cp_paths(obj2, "clustering"), paths)
  expect_identical(lapply(c("nearest.lm", "fuzzy.graphs"), .cp_paths, obj = obj2),
                   others)
  expect_true(.cp_consistent(obj2, "clustering"))
  expect_identical(obj2@config$.cache.root, root)
  tdr_cache_cleanup(obj2) |> suppressMessages()
})

test_that("T0/R1: set_active_clustering() rewrites the clustering files in place", {
  obj <- .cp_map(.cp_graph())
  paths <- .cp_paths(obj, "clustering")
  obj <- recluster(obj, .cl.resolution.parameter = 5, .column.name = "res5",
                   .verbose = FALSE)
  first <- setdiff(names(obj@landmark.annot$clustering), c("ids", "res5"))[1]
  obj2 <- set_active_clustering(obj, first, .verbose = FALSE)
  expect_identical(.cp_paths(obj2, "clustering"), paths)
  expect_true(.cp_consistent(obj2, "clustering"))
  tdr_cache_cleanup(obj2) |> suppressMessages()
})

test_that("T0/R1: the five functions give the same per-cell labels in memory and on disk", {
  disk <- .cp_map(.cp_graph())
  mem  <- .cp_map(.cp_graph(), .cache.on.disk = FALSE)
  run <- function(o) {
    o <- celltyping(o, .cp_ct_map(o), .name = "orig", .verbose = FALSE)
    o <- celltyping(o, .cp_ct_map(o, swap = TRUE), .name = "swap", .verbose = FALSE)
    o <- set_active_celltyping(o, "orig", .verbose = FALSE)
    o <- import_cell_annotations(o, .cell.meta = .cp_cell_meta(o),
                                 .sample.var = "sample", .celltype.vec = "colY",
                                 .verbose = FALSE)
    o <- suppressWarnings(recluster(o, .cl.resolution.parameter = 5,
                                    .column.name = "res5", .verbose = FALSE))
    suppressWarnings(set_active_clustering(o, "res5", .verbose = FALSE))
  }
  d <- run(disk)
  m <- run(mem)
  expect_identical(.cp_read_cellmap(d), .cp_read_cellmap(m))
  expect_identical(d@density, m@density)
  expect_identical(d@landmark.annot, m@landmark.annot)
  tdr_cache_cleanup(d) |> suppressMessages()
})

# ── tdr_cache_cleanup / validate / info ─────────────────────────────────

test_that("T0/R1: tdr_cache_cleanup() deletes the run folder, deregisters it and clears @cellmap", {
  obj <- .cp_map(.cp_graph())
  obj <- celltyping(obj, .cp_ct_map(obj), .verbose = FALSE)
  root <- obj@config$.cache.root
  expect_true(root %in% .tdr_cleanup_env$registered_dirs)

  expect_message(obj2 <- tdr_cache_cleanup(obj),
                 paste0("Removed cache directory: ", root), fixed = TRUE)
  expect_false(dir.exists(root))
  expect_false(root %in% .tdr_cleanup_env$registered_dirs)
  expect_null(obj2@config$.cache.root)
  expect_null(obj2@cellmap$clustering$ids)
  expect_null(obj2@cellmap$celltyping$ids)
  expect_null(obj2@cellmap$nearest.lm)
  expect_null(obj2@cellmap$fuzzy.graphs)
  # Landmark-level annotation and composition are kept
  expect_identical(obj2@landmark.annot, obj@landmark.annot)
  expect_identical(obj2@density, obj@density)
})

test_that("T0/R1: tdr_cache_validate() and tdr_cache_info() on a default on-disk cache", {
  obj <- .cp_map(.cp_graph())
  expect_message(tdr_cache_validate(obj), "Cache OK: 12 file(s) verified.",
                 fixed = TRUE)
  expect_invisible(tdr_cache_validate(obj, .verbose = FALSE))

  msgs <- testthat::capture_messages(info <- tdr_cache_info(obj))
  expect_identical(msgs[1], "On-disk cache: ACTIVE\n")
  expect_identical(
    names(info),
    c("active", "root", "schema_v", "slots", "n_samples", "n_files", "total_bytes")
  )
  expect_true(info$active)
  expect_identical(info$root, obj@config$.cache.root)
  expect_identical(info$slots, c("clustering", "nearest.lm", "fuzzy.graphs"))
  expect_identical(info$n_files, 12L)
  expect_identical(info$n_samples, 4L)

  # A missing file is reported and stops
  unlink(.cp_paths(obj, "nearest.lm")[1])
  expect_error(tdr_cache_validate(obj), "Cache validation failed")
  tdr_cache_cleanup(obj) |> suppressMessages()

  mem <- .cp_map(.cp_graph(), .cache.on.disk = FALSE)
  expect_message(tdr_cache_validate(mem),
                 "No on-disk cache active; nothing to validate.", fixed = TRUE)
  expect_identical(suppressMessages(tdr_cache_info(mem)), list(active = FALSE))
})
