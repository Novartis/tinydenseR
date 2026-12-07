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

# Shared fixtures for the on-disk cache tests
# (test-cache-characterization.R, test-cache-persist.R).
# All helpers are prefixed `.cp_` to avoid collisions with other helpers.

# Graph-stage cyto object (two well-separated blobs -> two clusters).
# Same data as .build_mapped_obj() in test-celltyping-late.R, stopped
# before get.map() so that each test can choose its own cache settings.
.cp_build_graph <- function(seed = 42, n_samples = 4,
                            cells_dir = tempdir()) {
  set.seed(seed)
  n <- 200; m <- 5
  blob1 <- matrix(rnorm(n * m, mean = 0, sd = 0.5), nrow = n, ncol = m)
  blob2 <- matrix(rnorm(n * m, mean = 5, sd = 0.5), nrow = n, ncol = m)

  .cells <- lapply(seq_len(n_samples), function(i) {
    mat <- rbind(blob1 + rnorm(1, 0, 0.1), blob2 + rnorm(1, 0, 0.1))
    dimnames(mat) <- list(
      paste0("s", i, "_", seq_len(nrow(mat))),
      paste0("M", seq_len(m))
    )
    uri <- tempfile(tmpdir = cells_dir, fileext = ".RDS")
    saveRDS(object = mat, file = uri, compress = FALSE)
    uri
  })
  names(.cells) <- paste0("sample", seq_len(n_samples))

  .meta <- data.frame(
    row.names = names(.cells),
    group = rep(c("A", "B"), length.out = n_samples)
  )

  setup.tdr.obj(
    .cells = .cells,
    .meta = .meta,
    .markers = paste0("M", seq_len(m)),
    .assay.type = "cyto",
    .verbose = FALSE
  ) |>
    get.landmarks(.verbose = FALSE, .seed = seed) |>
    get.graph(.k = 5, .scale = FALSE, .verbose = FALSE, .seed = seed)
}

# A temporary folder that outlives this R session's tempdir(): persisted
# caches refuse locations inside tempdir(). Created in the system temp
# directory (the parent of tempdir()) and removed by withr.
.cp_durable_dir <- function(env = parent.frame()) {
  withr::local_tempdir(tmpdir = dirname(tempdir()), .local_envir = env)
}

.cp_map <- function(obj, ...) {
  get.map(obj, .verbose = FALSE, .seed = 42, ...)
}

# Graph-stage RNA object plus a small Symphony reference built offline from
# the same synthetic counts. Per-cell labels from the reference (kNN vote)
# differ from fuzzy re-voting over landmarks for many cells, which is what
# the Symphony-specific tests rely on.
.cp_build_symphony <- function(seed = 42, cells_dir = tempdir()) {
  set.seed(seed)
  ng <- 120; nc <- 480
  mat <- methods::as(
    matrix(stats::rpois(ng * nc, lambda = seq(0.5, 6, length.out = ng)),
           ng, nc,
           dimnames = list(paste0("g", seq_len(ng)), paste0("cell", seq_len(nc)))),
    "dgCMatrix"
  )
  md <- data.frame(
    row.names = colnames(mat),
    sample = rep(paste0("s", 1:4), each = nc / 4),
    cell_type = sample(c("TypeA", "TypeB", "TypeC"), nc, replace = TRUE),
    colX = rep(c("X", "Y"), nc / 2)
  )
  utils::capture.output(
    ref <- suppressMessages(suppressWarnings(symphony::buildReference(
      mat, md, K = 8, topn = 60, d = 6, do_umap = FALSE, verbose = FALSE
    )))
  )
  cells <- lapply(split(seq_len(nc), md$sample), function(ii) {
    f <- tempfile(tmpdir = cells_dir, fileext = ".rds")
    saveRDS(mat[, ii], f)
    f
  })
  meta <- data.frame(row.names = names(cells), group = c("A", "A", "B", "B"))
  g <- setup.tdr.obj(.cells = cells, .meta = meta, .assay.type = "RNA",
                     .verbose = FALSE) |>
    get.landmarks(.nHVG = 50, .nPC = 5, .seed = seed, .verbose = FALSE) |>
    get.graph(.k = 5, .seed = seed, .verbose = FALSE)
  list(graph = g, ref = ref, cell_meta = md)
}

.cp_map_symphony <- function(fx, ...) {
  out <- NULL
  utils::capture.output(
    out <- suppressWarnings(get.map(fx$graph, .ref.obj = fx$ref,
                                    .verbose = FALSE, .seed = 42, ...))
  )
  out
}

# Two-type celltyping map; swap = TRUE inverts it so every cell changes label.
.cp_ct_map <- function(obj, swap = FALSE) {
  cls <- levels(obj@landmark.annot$clustering$ids)
  half <- floor(length(cls) / 2)
  a <- cls[seq_len(half)]
  b <- cls[(half + 1):length(cls)]
  if (isTRUE(swap)) list(TypeA = b, TypeB = a) else list(TypeA = a, TypeB = b)
}

# Cell-level metadata for import_cell_annotations(): rownames are the
# original cell IDs (without the "<sample>_" prefix added by tinydenseR).
.cp_cell_meta <- function(obj, seed = 1) {
  ids <- unlist(lapply(names(obj@cells), function(sn) {
    substring(names(.tdr_get_map_slot(obj, "clustering", sn)), nchar(sn) + 2L)
  }), use.names = FALSE)
  smp <- rep(names(obj@cells), times = obj@config$sampling$n.cells)
  withr::with_seed(seed, data.frame(
    row.names = ids,
    sample = smp,
    colX = sample(c("X1", "X2", "X3"), length(ids), replace = TRUE),
    colY = sample(c("Y1", "Y2"), length(ids), replace = TRUE)
  ))
}

.cp_is_path <- function(val) {
  is.character(val) && length(val) == 1L && !is.null(attr(val, "schema_v"))
}

# MD5 of every file under `dir`, named by path relative to `dir`.
.cp_md5_dir <- function(dir) {
  f <- sort(list.files(dir, recursive = TRUE, all.files = TRUE,
                       full.names = FALSE))
  stats::setNames(unname(tools::md5sum(file.path(dir, f))), f)
}

# Per-cell labels recomputed from the fuzzy graph and the ACTIVE landmark
# labels, with the same rule .relabel_cellmap() uses.
.cp_recompute_ids <- function(obj, annot = "celltyping") {
  conf <- obj@config$label.confidence
  if (is.null(conf)) conf <- 0.5
  lapply(stats::setNames(names(obj@cells), names(obj@cells)), function(sn) {
    fg <- .tdr_get_map_slot(obj, "fuzzy.graphs", sn)
    .tdr_transfer_labels(
      .method = "fuzzy",
      .label.confidence = conf,
      .n.cells = nrow(fg),
      .cell.names = names(.tdr_get_map_slot(obj, "clustering", sn)),
      .fgraph = fg,
      .landmark.labels = obj@landmark.annot[[annot]]$ids
    )
  })
}

# TRUE when per-cell labels and composition agree with the active landmark
# labels for `annot`.
.cp_consistent <- function(obj, annot = "celltyping") {
  stored <- .tdr_get_map_slot_all(obj, annot)
  expected <- .cp_recompute_ids(obj, annot)
  if (!identical(stored, expected)) return(FALSE)
  counts <- do.call(rbind, lapply(names(obj@cells), function(sn) {
    tb <- table(factor(stored[[sn]],
                       levels = colnames(obj@density$composition[[annot]]$cell.count)))
    as.numeric(tb)
  }))
  isTRUE(all.equal(unname(counts),
                   unname(obj@density$composition[[annot]]$cell.count))) &&
    setequal(colnames(obj@density$composition[[annot]]$cell.count),
             unique(unlist(stored)))
}

# All per-cell slots read back (whatever the storage).
.cp_read_cellmap <- function(obj) {
  slots <- c("clustering", "celltyping", "nearest.lm", "fuzzy.graphs")
  out <- lapply(stats::setNames(slots, slots), function(s) {
    .tdr_get_map_slot_all(obj, s)
  })
  out[!vapply(out, is.null, logical(1))]
}

# Path strings of one slot, as a plain named character vector.
.cp_paths <- function(obj, slot) {
  entries <- switch(slot,
    clustering = obj@cellmap$clustering$ids,
    celltyping = obj@cellmap$celltyping$ids,
    obj@cellmap[[slot]]
  )
  vapply(entries, function(v) as.character(v), character(1))
}

# ── Cross-session helpers (real separate R processes via Rscript) ────────

# R code that loads the same tinydenseR build the test session uses: the
# source tree when this session was loaded with pkgload (devtools::test()),
# the installed copy otherwise (R CMD check).
.cp_pkg_loader <- function() {
  path <- getNamespaceInfo("tinydenseR", "path")
  if (file.exists(file.path(path, "R", "cache.R")) &&
      isNamespaceLoaded("pkgload")) {
    sprintf(
      "suppressMessages(pkgload::load_all(%s, quiet = TRUE, helpers = FALSE))",
      deparse(path)
    )
  } else {
    sprintf(
      ".libPaths(%s); suppressMessages(library(tinydenseR))",
      paste(deparse(.libPaths()), collapse = "")
    )
  }
}

# Run `code` (character) in a fresh Rscript process. The builder above is
# injected so the child can build the same fixture. Returns the output
# lines; fails the calling test if the process exits non-zero.
.cp_rscript <- function(code) {
  script <- tempfile(fileext = ".R")
  on.exit(unlink(script), add = TRUE)
  writeLines(c(
    .cp_pkg_loader(),
    paste(".cp_build_graph <-", paste(deparse(.cp_build_graph), collapse = "\n")),
    code
  ), script)
  rscript <- file.path(R.home("bin"), "Rscript")
  out <- withr::with_envvar(
    c(R_TESTS = ""),
    suppressWarnings(system2(rscript, c("--vanilla", shQuote(script)),
                             stdout = TRUE, stderr = TRUE))
  )
  status <- attr(out, "status")
  if (!is.null(status) && status != 0L) {
    stop("Child R process failed (status ", status, "):\n",
         paste(out, collapse = "\n"), call. = FALSE)
  }
  out
}

# Whether permission bits can make a directory read-only for this user.
.cp_can_make_readonly <- function() {
  if (.Platform$OS.type == "windows") return(FALSE)
  d <- tempfile("ro_probe_")
  dir.create(d)
  on.exit({ Sys.chmod(d, "0755"); unlink(d, recursive = TRUE) }, add = TRUE)
  Sys.chmod(d, "0555")
  # root (or ACL overrides) can still write: then the test is meaningless
  !isTRUE(file.create(file.path(d, "x"), showWarnings = FALSE))
}

.cp_set_readonly <- function(dir, readonly = TRUE) {
  files <- list.files(dir, recursive = TRUE, full.names = TRUE)
  dirs  <- c(dir, list.dirs(dir, recursive = TRUE, full.names = TRUE))
  if (readonly) {
    Sys.chmod(files, "0444")
    Sys.chmod(rev(unique(dirs)), "0555")
  } else {
    Sys.chmod(unique(dirs), "0755")
    Sys.chmod(files, "0644")
  }
  invisible(NULL)
}
