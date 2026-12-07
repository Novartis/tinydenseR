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

# ──────────────────────────────────────────────────────────────────────
# Internal on-disk caching helpers for large get.map() slots
#
# By default, cache files are written to the system temporary directory
# (or to .cache.path) and are ephemeral — they exist only for the
# duration of the current R session.  An explicit cleanup finalizer
# ensures the cache is removed when the session ends (see
# .tdr_cache_register_cleanup).
#
# With get.map(.cache.persist = TRUE) the run folder is NOT registered
# for deletion and the cache becomes write-once: no file a path string
# may reference is modified or deleted.  Functions that re-derive
# per-cell labels write new files into a new run folder under a write
# folder instead (see .relabel_cellmap and .tdr_cache_resolve_write_root).
# ──────────────────────────────────────────────────────────────────────

# Current schema version — bump when cache format changes
.TDR_CACHE_SCHEMA_VERSION <- 3L

# Marker file written into every persisted run folder and every persistent
# write folder.  No tinydenseR delete path removes a folder that is, contains
# or lies inside a folder holding this marker.
.TDR_PERSIST_MARKER <- ".tdr_persisted"

#' Mark a folder as persisted (write-once, never deleted by tinydenseR)
#'
#' @param dir Existing folder.
#' @return Invisible \code{NULL}.
#' @keywords internal
.tdr_cache_write_marker <- function(dir) {
  writeLines(
    c("tinydenseR persisted cache: write-once; tinydenseR never modifies or",
      "deletes this folder. Remove it manually only if no saved object uses it."),
    file.path(dir, .TDR_PERSIST_MARKER)
  )
  invisible(NULL)
}

#' Is a folder protected from deletion by the persisted-cache marker?
#'
#' \code{TRUE} if \code{dir} or any of its ancestors holds the marker, or
#' if any folder below \code{dir} does.
#'
#' @param dir Folder path.
#' @return Logical scalar.
#' @keywords internal
.tdr_cache_is_protected <- function(dir) {
  if (is.null(dir) || !is.character(dir) || length(dir) != 1L ||
      is.na(dir) || !dir.exists(dir)) {
    return(FALSE)
  }
  d <- normalizePath(dir, winslash = "/", mustWork = TRUE)
  repeat {
    if (file.exists(file.path(d, .TDR_PERSIST_MARKER))) return(TRUE)
    parent <- dirname(d)
    if (identical(parent, d)) break
    d <- parent
  }
  length(list.files(dir, pattern = "^\\.tdr_persisted$", recursive = TRUE,
                    all.files = TRUE)) > 0L
}

# ── Package-private environment for session-end cleanup ──────────────
# A strong-referenced environment that lives for the duration of the R
# session.  reg.finalizer(..., onexit = TRUE) is attached to it once
# per session so that all registered cache directories are removed when
# the session exits (or when the environment is garbage-collected).
.tdr_cleanup_env <- new.env(parent = emptyenv())
.tdr_cleanup_env$registered_dirs <- character(0)
.tdr_cleanup_env$finalizer_set   <- FALSE

#' Register a cache directory for automatic removal at session end
#'
#' Adds \code{cache_dir} to a package-private registry and, on first
#' call, attaches a \code{reg.finalizer(..., onexit = TRUE)} to a
#' package-private environment so that all registered directories are
#' deleted when the R session terminates.
#'
#' @param cache_dir Character path of the cache directory to register.
#' @return Invisible \code{NULL}.
#' @keywords internal
.tdr_cache_register_cleanup <- function(cache_dir) {
  .tdr_cleanup_env$registered_dirs <- unique(c(
    .tdr_cleanup_env$registered_dirs, cache_dir
  ))
  if (!isTRUE(.tdr_cleanup_env$finalizer_set)) {
    reg.finalizer(
      e = .tdr_cleanup_env,
      f = function(env) {
        dirs <- env$registered_dirs
        for (d in dirs) {
          protected <- tryCatch(.tdr_cache_is_protected(d),
                                error = function(e) TRUE)
          if (dir.exists(d) && !isTRUE(protected)) {
            unlink(d, recursive = TRUE, force = TRUE)
          }
        }
      },
      onexit = TRUE
    )
    .tdr_cleanup_env$finalizer_set <- TRUE
  }
  invisible(NULL)
}

#' Remove a single cache directory from the cleanup registry
#'
#' Called by \code{tdr_cache_cleanup()} after manually deleting a cache
#' so that the finalizer does not attempt a redundant \code{unlink()}.
#'
#' @param cache_dir Character path to deregister.
#' @return Invisible \code{NULL}.
#' @keywords internal
.tdr_cache_deregister <- function(cache_dir) {
  .tdr_cleanup_env$registered_dirs <- setdiff(
    .tdr_cleanup_env$registered_dirs, cache_dir
  )
  invisible(NULL)
}

#' Return the root temporary cache directory for this R session
#'
#' All \code{get.map()} cache runs are stored under
#' \code{<tempdir()>/tinydenseR_cache/}.  The directory is created
#' lazily on first call.
#'
#' @return Character scalar — the session-level cache root path.
#' @keywords internal
.tdr_cache_root <- function() {
  root <- file.path(tempdir(), "tinydenseR_cache")
  if (!dir.exists(root)) {
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
  }
  root
}

#' Generate a unique run key for cache directory isolation
#'
#' Creates a key from timestamp + a random hex string to avoid collisions
#' across concurrent runs and across datasets.
#'
#' @return Character scalar, e.g. "run_20260302_143012_a7f3c1b2"
#' @keywords internal
.tdr_make_run_key <- function() {
  paste0("run_",
         format(Sys.time(), "%Y%m%d_%H%M%S"), "_",
         paste0(sprintf("%02x", sample.int(256, 4) - 1L), collapse = ""))
}

#' Create a new, uniquely named run folder without touching the caller's RNG
#'
#' The folder is created with a single non-recursive \code{dir.create()},
#' which fails if the folder already exists, so two processes writing
#' under the same root never share a run folder.  The random part of the
#' key is drawn from a seed derived from the process id and the clock,
#' inside \code{withr::with_seed()}, so the caller's RNG stream is left
#' untouched and two sessions with the same seed still get different keys.
#'
#' @param root Existing directory under which to create the run folder.
#' @return The path of the new run folder, or \code{NULL} if it could not
#'   be created (e.g. the root is not writable).
#' @keywords internal
.tdr_cache_new_run_dir <- function(root) {
  for (attempt in seq_len(100L)) {
    seed <- (as.numeric(Sys.getpid()) * 7919 +
               as.numeric(Sys.time()) * 1e6 + attempt) %%
      (.Machine$integer.max - 1)
    hex <- withr::with_seed(
      seed = as.integer(seed),
      paste0(sprintf("%02x", sample.int(256, 4) - 1L), collapse = "")
    )
    key <- paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_", hex)
    run_dir <- file.path(root, key)
    if (isTRUE(dir.create(run_dir, showWarnings = FALSE))) return(run_dir)
    # Failed for a reason other than a name collision: give up
    if (!dir.exists(run_dir)) return(NULL)
  }
  NULL
}

#' Normalise a path that may not exist yet
#'
#' Resolves the deepest existing ancestor with \code{normalizePath()} (so
#' symlinks such as macOS \code{/var} -> \code{/private/var} are followed)
#' and appends the remaining, not yet existing, components.
#'
#' @param p Character scalar.
#' @return Character scalar with \code{/} separators.
#' @keywords internal
.tdr_norm_path <- function(p) {
  p <- path.expand(p)
  if (!grepl("^(/|\\\\|[A-Za-z]:[/\\])", p)) p <- file.path(getwd(), p)
  rest <- character(0)
  cur <- p
  while (!file.exists(cur)) {
    parent <- dirname(cur)
    if (identical(parent, cur)) break
    rest <- c(basename(cur), rest)
    cur <- parent
  }
  base <- normalizePath(cur, winslash = "/", mustWork = FALSE)
  if (length(rest) == 0L) return(base)
  do.call(file.path, as.list(c(base, rest)))
}

# Is `path` equal to, or inside, folder `dir`?
.tdr_path_within <- function(path, dir) {
  a <- .tdr_norm_path(path)
  b <- .tdr_norm_path(dir)
  identical(a, b) || startsWith(a, paste0(sub("/+$", "", b), "/"))
}

#' Refuse a location for persisted output that will not outlive the session
#'
#' Persisted output may not be inside \code{tempdir()} (deleted by R at
#' session end) or inside a session-scoped tinydenseR folder (deleted by
#' the session-end cleanup or \code{tdr_cache_cleanup()}).
#'
#' @param path Folder that will hold persisted output.
#' @param .tdr.obj Optional TDRObj whose recorded session-scoped write
#'   folders are also checked.
#' @param what Label for \code{path} in the error message.
#' @return Invisible \code{NULL}; stops otherwise.
#' @keywords internal
.tdr_cache_check_durable <- function(path, .tdr.obj = NULL, what = ".cache.path") {
  if (.tdr_path_within(path, tempdir())) {
    stop(what, " '", path, "' is inside this R session's temporary ",
         "directory (tempdir()), which R deletes when the session ends. ",
         "Persisted output needs a folder that outlives the session.",
         call. = FALSE)
  }
  session_dirs <- .tdr_cleanup_env$registered_dirs
  if (!is.null(.tdr.obj) && !is.null(.tdr.obj@config$.cache.write.dirs)) {
    rec <- .tdr.obj@config$.cache.write.dirs
    session_dirs <- c(session_dirs, rec$path[!rec$persist])
  }
  for (d in unique(session_dirs)) {
    if (.tdr_path_within(path, d)) {
      stop(what, " '", path, "' is inside the session-scoped folder '", d,
           "', which is deleted when its R session ends. Persisted output ",
           "needs a folder that outlives the session.", call. = FALSE)
    }
  }
  invisible(NULL)
}

# Message used whenever a persisted object has no usable write folder.
.tdr_cache_readonly_msg <- function() {
  paste0(
    "This object's cache is persisted and read-only; give .cache.path.\n",
    "Its per-cell files are never modified. Pass .cache.path = <a folder you ",
    "can write to>; or set x@config$.cache.write.root, or ",
    "options(tinydenseR.cache.path = ...). New per-cell labels are written ",
    "to a new run folder there."
  )
}

#' Resolve the write folder for a persisted cache
#'
#' Order: \code{.cache.path}, \code{@config$.cache.write.root},
#' \code{getOption("tinydenseR.cache.path")}; otherwise stop.
#'
#' @param .tdr.obj A TDRObj with a persisted cache.
#' @param .cache.path Character scalar or \code{NULL}.
#' @return Character scalar: the write folder (not yet validated).
#' @keywords internal
.tdr_cache_resolve_write_root <- function(.tdr.obj, .cache.path = NULL) {
  candidates <- list(.cache.path,
                     .tdr.obj@config$.cache.write.root,
                     getOption("tinydenseR.cache.path"))
  for (cand in candidates) {
    if (!is.null(cand)) return(cand)
  }
  stop(.tdr_cache_readonly_msg(), call. = FALSE)
}

#' Validate a write folder and create a new run folder in it
#'
#' @param write_root Character scalar: the write folder.
#' @param persisted_root The persisted run folder (\code{@config$.cache.root});
#'   the write folder may not be inside it.
#' @return The path of the new run folder.
#' @keywords internal
.tdr_cache_prepare_write_dir <- function(write_root, persisted_root) {
  if (!is.character(write_root) || length(write_root) != 1L ||
      is.na(write_root) || !nzchar(write_root)) {
    stop(".cache.path must be a single non-empty character string.",
         call. = FALSE)
  }
  # Refuse before creating anything
  if (!is.null(persisted_root) && .tdr_path_within(write_root, persisted_root)) {
    stop("The write folder '", write_root, "' is inside the persisted ",
         "cache folder '", .tdr_norm_path(persisted_root), "'.\n",
         .tdr_cache_readonly_msg(), call. = FALSE)
  }
  if (!dir.exists(write_root)) {
    suppressWarnings(dir.create(write_root, recursive = TRUE,
                                showWarnings = FALSE))
  }
  if (!dir.exists(write_root)) {
    stop("Cannot create the write folder '", write_root, "'.\n",
         .tdr_cache_readonly_msg(), call. = FALSE)
  }
  write_root <- normalizePath(write_root, winslash = "/", mustWork = TRUE)
  run_dir <- if (file.access(write_root, mode = 2L) == 0L) {
    .tdr_cache_new_run_dir(write_root)
  }
  if (is.null(run_dir)) {
    stop("Cannot write to the write folder '", write_root, "'.\n",
         .tdr_cache_readonly_msg(), call. = FALSE)
  }
  run_dir
}

#' Check the .cache.path / .cache.persist arguments of the relabelling functions
#'
#' Used by \code{celltyping()}, \code{set_active_celltyping()},
#' \code{import_cell_annotations()}, \code{recluster()} and
#' \code{set_active_clustering()}.  For objects whose cache is not
#' persisted, the arguments are ignored with a warning.
#'
#' @param .tdr.obj A TDRObj.
#' @param .cache.path Character scalar or \code{NULL}.
#' @param .cache.persist Logical scalar.
#' @return A list with \code{path} and \code{persist} to pass on.
#' @keywords internal
.tdr_cache_check_write_args <- function(.tdr.obj, .cache.path, .cache.persist) {
  if (!is.logical(.cache.persist) || length(.cache.persist) != 1L ||
      is.na(.cache.persist)) {
    stop(".cache.persist must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(.cache.path) &&
      (!is.character(.cache.path) || length(.cache.path) != 1L ||
       is.na(.cache.path) || !nzchar(.cache.path))) {
    stop(".cache.path must be a single non-empty character string.",
         call. = FALSE)
  }
  if (!isTRUE(.tdr.obj@config$.cache.persist) &&
      (!is.null(.cache.path) || isTRUE(.cache.persist))) {
    warning(".cache.path and .cache.persist apply only to persisted caches ",
            "(get.map(.cache.persist = TRUE)); ignored for this object.",
            call. = FALSE)
    return(list(path = NULL, persist = FALSE))
  }
  list(path = .cache.path, persist = .cache.persist)
}

#' Write one cached slot to disk (crash-safe via atomic rename)
#'
#' Writes \code{object} to an RDS file inside \code{cache_dir/slot_name/}
#' using an atomic rename pattern (write to a \code{.rds.tmp} file, then
#' \code{file.rename()} to the final \code{.rds}).  When the \pkg{filelock}
#' package is installed, a shared file lock is held during the rename to
#' prevent concurrent writes from clobbering each other.
#'
#' @param object R object to serialize.
#' @param cache_dir Root cache directory for the current run.
#' @param slot_name Character – one of \code{"clustering"},
#'   \code{"celltyping"}, \code{"nearest.lm"},
#'   \code{"fuzzy.graphs"}.
#' @param sample_name Character – sample identifier (used as file stem).
#' @param compress Passed to \code{saveRDS}. Default \code{FALSE} for speed.
#' @return An attributed path string: a character scalar with
#'   \code{attr(, "schema_v")} and \code{attr(, "bytes")} set.
#' @keywords internal
.tdr_cache_write <- function(object,
                             cache_dir,
                             slot_name,
                             sample_name,
                             compress = FALSE) {
  
  slot_dir <- file.path(cache_dir, slot_name)
  dir.create(slot_dir, recursive = TRUE, showWarnings = FALSE)
  
  target <- file.path(slot_dir, paste0(sample_name, ".rds"))
  
  # Atomic write: save to temp file then rename
  tmp <- tempfile(tmpdir = slot_dir, fileext = ".rds.tmp")
  saveRDS(object = object, file = tmp, compress = compress)
  
  # Optional file-level locking for concurrent-write safety
  lck <- NULL
  if (requireNamespace("filelock", quietly = TRUE)) {
    lck <- filelock::lock(path = paste0(target, ".lock"), timeout = 10000)
  }
  on.exit({
    if (!is.null(lck)) filelock::unlock(lck)
    # Remove lock file (best-effort)
    lockfile <- paste0(target, ".lock")
    if (file.exists(lockfile)) try(file.remove(lockfile), silent = TRUE)
  }, add = TRUE)
  
  file.rename(from = tmp, to = target)
  
  # Return attributed path string
  path <- target
  attr(path, "schema_v") <- .TDR_CACHE_SCHEMA_VERSION
  attr(path, "bytes")    <- file.size(target)
  path
}

#' Write one cached slot to a file that must not exist yet
#'
#' Used for every new run folder: the files \code{get.map()} writes and,
#' for persisted caches, the files written to a write folder.  Refuses to
#' replace an existing file (e.g.\ two sample names that map to one file
#' name), and turns any error or warning raised while writing into a clear
#' message instead of a raw file-system error.
#'
#' @inheritParams .tdr_cache_write
#' @param .hint Character: what the user should do, appended to the error.
#' @return An attributed path string (see \code{.tdr_cache_write()}).
#' @keywords internal
.tdr_cache_write_new <- function(object, cache_dir, slot_name, sample_name,
                                 .hint = .tdr_cache_readonly_msg()) {
  target <- file.path(cache_dir, slot_name, paste0(sample_name, ".rds"))
  fail <- function(cnd) {
    stop("Could not write ", slot_name, " for sample '", sample_name,
         "' to '", cache_dir, "': ", conditionMessage(cnd), "\n", .hint,
         call. = FALSE)
  }
  if (file.exists(target)) {
    fail(simpleError(paste0("file already exists: ", target)))
  }
  path <- tryCatch(
    .tdr_cache_write(object = object, cache_dir = cache_dir,
                     slot_name = slot_name, sample_name = sample_name),
    error = fail,
    warning = fail
  )
  if (!file.exists(target)) fail(simpleError("file was not created"))
  path
}

# Hint appended to errors raised while get.map() writes its cache.
.tdr_cache_build_hint <- function() {
  paste0("Check that the cache folder (.cache.path, or tempdir() by default) ",
         "is writable and has free space, or use .cache.on.disk = FALSE.")
}

#' Read a cached slot from disk
#'
#' Accepts either a new-style attributed path string (schema v3+) or a
#' legacy metadata list (schema v2) with a \code{$path} element.
#'
#' @param meta_record An attributed path string (character scalar with
#'   \code{attr(, "schema_v")} and \code{attr(, "bytes")}), OR a
#'   legacy metadata list with \code{$path} and \code{$schema_v}.
#' @return The deserialized R object.
#' @keywords internal
.tdr_cache_read <- function(meta_record) {
  # Detect format: path string vs legacy metadata list
  if (is.character(meta_record) && length(meta_record) == 1L) {
    path     <- meta_record
    schema_v <- attr(meta_record, "schema_v")
  } else if (is.list(meta_record) && !is.null(meta_record$path)) {
    # Legacy v2 metadata list
    path     <- meta_record$path
    schema_v <- meta_record$schema_v
  } else {
    stop("Invalid cache record: expected an attributed path string or a ",
         "metadata list with $path.")
  }
  
  if (!file.exists(path)) {
    stop("Cache file missing: ", path,
         "\nRe-run get.map() to regenerate or set .cache.on.disk = FALSE.")
  }
  
  # Schema version gate
  if (!is.null(schema_v) &&
      schema_v != .TDR_CACHE_SCHEMA_VERSION) {
    stop("Cache schema mismatch: file has v", schema_v,
         " but current code expects v", .TDR_CACHE_SCHEMA_VERSION,
         ".\nRe-run get.map() to regenerate.")
  }
  
  readRDS(file = path)
}

#' Remove orphaned .rds.tmp files left by interrupted writes
#'
#' @param cache_dir Cache root directory to sweep.
#' @keywords internal
.tdr_cache_sweep_orphans <- function(cache_dir) {
  if (!dir.exists(cache_dir)) return(invisible(NULL))
  tmps <- list.files(cache_dir, pattern = "\\.rds\\.tmp$",
                     recursive = TRUE, full.names = TRUE)
  if (length(tmps) > 0L) {
    file.remove(tmps)
    message("Cleaned up ", length(tmps), " orphaned temp file(s).")
  }
  invisible(NULL)
}

#' Extra explanation for a missing file in a session-scoped write folder
#'
#' @param .tdr.obj A TDRObj.
#' @param path The missing path string.
#' @return A character scalar (empty if \code{path} is not in a recorded
#'   session-scoped write folder).
#' @keywords internal
.tdr_cache_missing_hint <- function(.tdr.obj, path) {
  rec <- .tdr.obj@config$.cache.write.dirs
  if (is.null(rec)) return("")
  hit <- rec$path[!rec$persist & startsWith(as.character(path),
                                             paste0(rec$path, "/"))]
  if (length(hit) == 0L) return("")
  paste0("\nIt was written to the session-scoped write folder '", hit[1],
         "', which is deleted when the R session that created it ends. ",
         "Regenerate it (e.g. set_active_celltyping(..., .cache.path = ) or ",
         "recluster(..., .cache.path = )), or pass .cache.persist = TRUE ",
         "to keep write folders.")
}

#' Access a per-sample map slot, transparently reading from cache if on-disk
#'
#' This is the single entry point downstream code should use to access
#' per-cell data from \code{@cellmap}.  Supports the unified cellmap
#' structure with four top-level slots: \code{clustering},
#' \code{celltyping}, \code{nearest.lm}, and \code{fuzzy.graphs}.
#' Clustering and celltyping have an inner \code{$ids} sub-list;
#' nearest.lm and fuzzy.graphs are flat named lists.
#'
#' Auto-detects on-disk path strings (\code{is.character(val) &&
#' length(val) == 1 && file.exists(val)}) and loads them with
#' \code{readRDS}.
#'
#' @param .tdr.obj tinydenseR object.
#' @param slot_name Character – one of \code{"clustering"},
#'   \code{"celltyping"}, \code{"nearest.lm"}, \code{"fuzzy.graphs"}.
#'   Legacy names (\code{"clustering.ids"}, \code{"celltyping.ids"},
#'   \code{"nearest.landmarks"}, \code{"fuzzy.graph"}) are mapped
#'   automatically.
#' @param sample_name Character – sample identifier.
#' @return The R object for that sample/slot.
#' @keywords internal
.tdr_get_map_slot <- function(.tdr.obj, slot_name, sample_name) {
  
  # Legacy name mapping
  slot_name <- switch(slot_name,
    "clustering.ids"    = "clustering",
    "celltyping.ids"    = "celltyping",
    "nearest.landmarks" = "nearest.lm",
    "fuzzy.graph"       = "fuzzy.graphs",
    slot_name
  )
  
  # Navigate to the correct sub-list
  val <- switch(slot_name,
    "clustering"   = .tdr.obj@cellmap$clustering$ids[[sample_name]],
    "celltyping"   = .tdr.obj@cellmap$celltyping$ids[[sample_name]],
    "nearest.lm"   = .tdr.obj@cellmap$nearest.lm[[sample_name]],
    "fuzzy.graphs" = .tdr.obj@cellmap$fuzzy.graphs[[sample_name]],
    stop("Unknown slot_name: ", slot_name)
  )
  
  if (is.null(val)) {
    stop("No entry for slot '", slot_name,
         "', sample '", sample_name, "'.")
  }
  
  # Auto-detect on-disk path string and lazy-load
  if (is.character(val) && length(val) == 1L && !is.null(attr(val, "schema_v"))) {
    if (!file.exists(val)) {
      stop("Cache file missing: ", val, .tdr_cache_missing_hint(.tdr.obj, val))
    }
    return(.tdr_cache_read(val))
  }
  if (is.character(val) && length(val) == 1L && file.exists(val)) {
    return(.tdr_cache_read(val))
  }
  
  val
}

#' Access a full slot as a named list (all samples), reading from cache lazily
#'
#' Returns a named list over all samples for the given slot, loading each
#' element from disk when the entry is an on-disk path string.
#'
#' @param .tdr.obj tinydenseR object.
#' @param slot_name Character – one of \code{"clustering"},
#'   \code{"celltyping"}, \code{"nearest.lm"}, \code{"fuzzy.graphs"}.
#'   Legacy names are mapped automatically.
#' @return A named list of R objects (one per sample).
#' @keywords internal
.tdr_get_map_slot_all <- function(.tdr.obj, slot_name) {
  
  # Legacy name mapping
  slot_name <- switch(slot_name,
    "clustering.ids"    = "clustering",
    "celltyping.ids"    = "celltyping",
    "nearest.landmarks" = "nearest.lm",
    "fuzzy.graph"       = "fuzzy.graphs",
    slot_name
  )
  
  entries <- switch(slot_name,
    "clustering"   = .tdr.obj@cellmap$clustering$ids,
    "celltyping"   = .tdr.obj@cellmap$celltyping$ids,
    "nearest.lm"   = .tdr.obj@cellmap$nearest.lm,
    "fuzzy.graphs" = .tdr.obj@cellmap$fuzzy.graphs,
    stop("Unknown slot_name: ", slot_name)
  )
  
  if (is.null(entries)) return(NULL)
  
  # Lazy-load any on-disk path strings
  lapply(entries, function(val) {
    if (is.character(val) && length(val) == 1L && !is.null(attr(val, "schema_v"))) {
      if (!file.exists(val)) {
        stop("Cache file missing: ", val, .tdr_cache_missing_hint(.tdr.obj, val))
      }
      .tdr_cache_read(val)
    } else if (is.character(val) && length(val) == 1L && file.exists(val)) {
      .tdr_cache_read(val)
    } else {
      val
    }
  })
}

#' Access per-cell map data for a single sample
#'
#' Retrieves per-cell data (cluster IDs, cell type IDs, nearest landmarks,
#' or fuzzy graph) for a single sample, transparently reading from on-disk
#' cache when caching is active or from in-memory slots otherwise.
#'
#' @param x A \code{\linkS4class{TDRObj}} processed through \code{get.map()}.
#' @param .slot Character. One of \code{"clustering"},
#'   \code{"celltyping"}, \code{"nearest.lm"}, \code{"fuzzy.graphs"}.
#'   Legacy names (\code{"clustering.ids"}, \code{"celltyping.ids"},
#'   \code{"nearest.landmarks"}, \code{"fuzzy.graph"}) are accepted for
#'   backward compatibility.
#' @param .sample Character. Sample identifier (must match a name in
#'   \code{names(x@@cells)}).
#' @return The per-cell object for that sample and slot: a named character
#'   vector (for \code{*ids}), an integer matrix (for
#'   \code{nearest.lm}), or a sparse matrix (for
#'   \code{fuzzy.graphs}).
#'
#' @seealso \code{\link{get.map}}, \code{\link{tdr_cache_validate}}
#'
#' @examples
#' \dontrun{
#' # Get cell type labels for the first sample
#' ct <- get.cellmap(x = lm.obj,
#'                   .slot = "celltyping",
#'                   .sample = names(lm.obj$cells)[1])
#' }
#' @export
get.cellmap <- function(x, .slot, .sample) {
  if (!is.TDRObj(x)) stop("x must be a TDRObj.")
  .tdr_get_map_slot(x, slot_name = .slot, sample_name = .sample)
}

#' Validate that all on-disk cache files are intact
#'
#' Walks the \code{@cellmap} sub-slots for path strings and checks file
#' existence.  This function is called automatically (in quiet mode) when
#' entering \code{get.lm()}, \code{get.pbDE()}, and \code{get.plsD()} so
#' that broken caches are caught early.
#'
#' Because the cache is ephemeral (stored under \code{tempdir()} and
#' cleaned up at session end), heavyweight checksum verification is no
#' longer performed.  Only file existence and schema version are checked.
#'
#' For a persisted cache (\code{get.map(.cache.persist = TRUE)}), the size
#' of every file is also compared with the \code{bytes} recorded when it
#' was written.  This cheap check catches truncated, replaced or rewritten
#' files in a shared folder (e.g.\ by an older tinydenseR version that
#' rewrites files in place); it cannot detect a same-size modification.
#'
#' @param .tdr.obj A tinydenseR object.
#' @param .verbose Logical; if \code{TRUE}, print a summary.  Default
#'   \code{TRUE}.
#' @return The (unmodified) \code{.tdr.obj}, invisibly.  Stops with an
#'   error if any cached file is missing.
#' @export
tdr_cache_validate <- function(.tdr.obj,
                               .verbose = TRUE) {
  
  # Collect all path strings from @cellmap sub-slots
  .is_path_string <- function(val) {
    is.character(val) && length(val) == 1L && !is.null(attr(val, "schema_v"))
  }
  
  # Define which sub-structures to walk
  slot_lists <- list(
    clustering   = .tdr.obj@cellmap$clustering$ids,
    celltyping   = .tdr.obj@cellmap$celltyping$ids,
    nearest.lm   = .tdr.obj@cellmap$nearest.lm,
    fuzzy.graphs = .tdr.obj@cellmap$fuzzy.graphs
  )
  sols <- .tdr.obj@cellmap$celltyping$solutions
  if (length(sols) > 0L) {
    slot_lists <- c(slot_lists, stats::setNames(
      lapply(sols, `[[`, "ids"), paste0("celltyping.ref:", names(sols))
    ))
  }
  
  n_ok      <- 0L
  n_missing <- 0L
  problems  <- character(0)
  has_paths <- FALSE
  check_size <- isTRUE(.tdr.obj@config$.cache.persist)
  
  for (slot_name in names(slot_lists)) {
    entries <- slot_lists[[slot_name]]
    if (is.null(entries)) next
    for (sample_name in names(entries)) {
      val <- entries[[sample_name]]
      if (is.null(val)) next
      if (!.is_path_string(val)) next
      
      has_paths <- TRUE
      
      # Schema version check
      sv <- attr(val, "schema_v")
      if (!is.null(sv) && sv != .TDR_CACHE_SCHEMA_VERSION) {
        stop("Cache schema mismatch: file has v", sv,
             " but current code expects v", .TDR_CACHE_SCHEMA_VERSION,
             ".\nRe-run get.map() to regenerate.")
      }
      
      if (!file.exists(val)) {
        n_missing <- n_missing + 1L
        problems <- c(problems,
                      paste0("MISSING: ", slot_name, "/", sample_name,
                             " -> ", val,
                             .tdr_cache_missing_hint(.tdr.obj, val)))
      } else if (check_size && !is.null(attr(val, "bytes")) &&
                 !isTRUE(file.size(val) == attr(val, "bytes"))) {
        problems <- c(problems,
                      paste0("SIZE MISMATCH: ", slot_name, "/", sample_name,
                             " -> ", val, " (expected ", attr(val, "bytes"),
                             " bytes, found ", file.size(val), ")"))
      } else {
        n_ok <- n_ok + 1L
      }
    }
  }
  
  if (!has_paths) {
    if (isTRUE(.verbose)) message("No on-disk cache active; nothing to validate.")
    return(invisible(.tdr.obj))
  }
  
  if (length(problems) > 0L) {
    stop("Cache validation failed (\n  ",
         paste(problems, collapse = "\n  "),
         "\n)\nRe-run get.map() to regenerate, or run ",
         "tdr_cache_cleanup() and re-map.")
  }
  
  if (isTRUE(.verbose)) {
    msg <- paste0("Cache OK: ", n_ok, " file(s) verified",
                  if (check_size) " (persisted cache: sizes checked)", ".")
    message(msg)
  }
  
  invisible(.tdr.obj)
}

#' Quiet internal cache validation for DE entry points
#'
#' Runs the same checks as \code{tdr_cache_validate()} but silently;
#' it only stops on errors and never emits messages.  Designed to be
#' injected at the top of \code{get.lm()}, \code{get.pbDE()}, etc.
#'
#' @param .tdr.obj A tinydenseR object.
#' @return \code{NULL} invisibly.
#' @keywords internal
.tdr_cache_validate_quiet <- function(.tdr.obj) {
  # Quick check: any path strings at all?
  has_cache <- !is.null(.tdr.obj@config$.cache.root) ||
    any(vapply(
      list(.tdr.obj@cellmap$clustering$ids,
           .tdr.obj@cellmap$celltyping$ids,
           .tdr.obj@cellmap$nearest.lm,
           .tdr.obj@cellmap$fuzzy.graphs),
      function(lst) {
        if (is.null(lst)) return(FALSE)
        any(vapply(lst, function(v) {
          is.character(v) && length(v) == 1L && !is.null(attr(v, "schema_v"))
        }, logical(1)))
      },
      logical(1)
    ))
  if (!has_cache) return(invisible(NULL))
  tdr_cache_validate(.tdr.obj, .verbose = FALSE)
  invisible(NULL)
}

#' Remove all cached files for a tinydenseR object
#'
#' Deletes the on-disk cache directory, deregisters it from the
#' session-end cleanup finalizer, and clears the path strings from
#' \code{@cellmap}.  After cleanup, the cellmap entries will be
#' \code{NULL} and must be regenerated via \code{get.map()}.
#'
#' A persisted cache (\code{get.map(.cache.persist = TRUE)}) is never
#' deleted: only the session-scoped write folders recorded in the object
#' (created by \code{celltyping()}, \code{recluster()}, etc.\ without
#' \code{.cache.persist = TRUE}) \emph{in the current R session} are
#' removed; those created by another session are left to that session.  The persisted run folder,
#' write folders created with \code{.cache.persist = TRUE}, and the path
#' strings pointing at them are left untouched.  Cell-level slots whose
#' files were in a removed write folder are cleared (\code{NULL}): celltyping
#' labels can be regenerated with \code{set_active_celltyping(...,
#' .cache.path = )}, clustering labels with \code{get.map()}.
#'
#' @param .tdr.obj A tinydenseR object.
#' @return Updated \code{.tdr.obj} with cache removed.
#' @export
tdr_cache_cleanup <- function(.tdr.obj) {
  if (isTRUE(.tdr.obj@config$.cache.persist)) {
    return(.tdr_cache_cleanup_persisted(.tdr.obj))
  }
  # Derive cache root from @config$.cache.root or from path strings
  cache_root <- .tdr.obj@config$.cache.root
  if (is.null(cache_root)) {
    # Fallback: derive from any path string (dirname/dirname → run dir)
    for (lst in list(.tdr.obj@cellmap$clustering$ids,
                     .tdr.obj@cellmap$nearest.lm,
                     .tdr.obj@cellmap$fuzzy.graphs,
                     .tdr.obj@cellmap$celltyping$ids)) {
      if (is.null(lst)) next
      for (val in lst) {
        if (is.character(val) && length(val) == 1L && !is.null(attr(val, "schema_v"))) {
          cache_root <- dirname(dirname(val))
          break
        }
      }
      if (!is.null(cache_root)) break
    }
  }
  
  if (!is.null(cache_root) && .tdr_cache_is_protected(cache_root)) {
    stop("tdr_cache_cleanup() will not delete '", cache_root, "': it is, ",
         "contains or lies inside a persisted tinydenseR cache, which is ",
         "write-once (see ?get.map). Nothing was deleted.", call. = FALSE)
  }
  if (!is.null(cache_root) && dir.exists(cache_root)) {
    unlink(cache_root, recursive = TRUE)
    if (dir.exists(cache_root)) {
      # unlink() does not signal failure; keep it registered so the
      # session-end cleanup tries again
      message("Could not delete cache directory (check permissions): ",
              cache_root)
    } else {
      .tdr_cache_deregister(cache_root)
      message("Removed cache directory: ", cache_root)
    }
  }
  
  # Clear path strings from cellmap
  .tdr.obj@cellmap$clustering$ids  <- NULL
  .tdr.obj@cellmap$celltyping$ids  <- NULL
  if (!is.null(.tdr.obj@cellmap$celltyping$solutions)) {
    .tdr.obj@cellmap$celltyping$solutions <- NULL
  }
  .tdr.obj@cellmap$nearest.lm      <- NULL
  .tdr.obj@cellmap$fuzzy.graphs    <- NULL
  .tdr.obj@config$.cache.root      <- NULL
  .tdr.obj
}


#' Cleanup for a persisted cache: remove session-scoped write folders only
#'
#' @param .tdr.obj A TDRObj with \code{@config$.cache.persist = TRUE}.
#' @return The updated \code{.tdr.obj}.
#' @keywords internal
.tdr_cache_cleanup_persisted <- function(.tdr.obj) {
  rec <- .tdr.obj@config$.cache.write.dirs
  if (is.null(rec)) {
    rec <- data.frame(path = character(0), slot = character(0),
                      persist = logical(0), stringsAsFactors = FALSE)
  }
  kept    <- rec$path[rec$persist]
  session <- rec$path[!rec$persist]

  # Already deleted (their creating session has ended)
  gone <- session[!dir.exists(session)]
  live <- setdiff(session, gone)
  # Only folders created (and registered) by this R session may be deleted:
  # a recorded path alone does not mean that this session owns it.
  foreign <- live[!(live %in% .tdr_cleanup_env$registered_dirs)]
  candidates <- setdiff(live, foreign)
  guarded <- candidates[vapply(candidates, .tdr_cache_is_protected, logical(1))]
  removed <- setdiff(candidates, guarded)

  for (d in removed) {
    unlink(d, recursive = TRUE)
    if (!dir.exists(d)) .tdr_cache_deregister(d)
  }
  # unlink() does not signal failure: check what is actually gone
  failed  <- removed[dir.exists(removed)]
  removed <- setdiff(removed, failed)

  # Cell-level slots whose files were in a removed or vanished folder
  cleared <- character(0)
  dropped <- c(removed, gone)
  if (length(dropped) > 0L) {
    prefixes <- paste0(dropped, "/")
    for (sn in c("clustering", "celltyping")) {
      ids <- .tdr.obj@cellmap[[sn]]$ids
      hit <- vapply(ids, function(v) {
        is.character(v) && length(v) == 1L && any(startsWith(v, prefixes))
      }, logical(1))
      if (any(hit)) {
        .tdr.obj@cellmap[[sn]]$ids <- NULL
        cleared <- c(cleared, sn)
      }
    }
  }

  rec <- rec[!(rec$path %in% dropped), , drop = FALSE]
  .tdr.obj@config$.cache.write.dirs <- if (nrow(rec) > 0L) rec else NULL

  message("Persisted cache kept (write-once, never deleted by ",
          "tdr_cache_cleanup()): ", .tdr.obj@config$.cache.root)
  message("Removed ", length(removed), " session-scoped write folder(s)",
          if (length(removed) > 0L) paste0(": ", paste(removed, collapse = ", ")))
  if (length(gone) > 0L) {
    message("Forgot ", length(gone), " session-scoped write folder(s) that ",
            "no longer exist (the R session that created them has ended): ",
            paste(gone, collapse = ", "))
  }
  if (length(foreign) > 0L) {
    message("Kept ", length(foreign), " session-scoped write folder(s) not ",
            "created in this R session (another session may still use them; ",
            "they are deleted when that session ends): ",
            paste(foreign, collapse = ", "))
  }
  if (length(kept) > 0L) {
    message("Kept ", length(kept), " persisted write folder(s): ",
            paste(kept, collapse = ", "))
  }
  if (length(guarded) > 0L) {
    message("Kept ", length(guarded), " session-scoped write folder(s) that ",
            "contain or lie inside a persisted cache: ",
            paste(guarded, collapse = ", "))
  }
  if (length(failed) > 0L) {
    message("Could not delete ", length(failed), " session-scoped write ",
            "folder(s) (check permissions); kept and still recorded: ",
            paste(failed, collapse = ", "))
  }
  if (length(cleared) > 0L) {
    message("Cleared cell-level ", paste(cleared, collapse = " and "),
            " labels stored in removed write folder(s); regenerate ",
            "celltyping with set_active_celltyping(..., .cache.path = ) ",
            "and clustering with get.map().")
  }
  .tdr.obj
}

#' Print a human-readable summary of the on-disk cache state
#'
#' Reports whether on-disk caching is active, the cache directory, schema
#' version, number of cached slots and files, and total size on disk.
#' Useful for interactive inspection and debugging.
#'
#' @param .tdr.obj A tinydenseR object.
#' @return A list (invisible) with components \code{active}, \code{root},
#'   \code{schema_v}, \code{slots} (character vector of cached slot names),
#'   \code{n_samples}, \code{n_files}, and \code{total_bytes}.  For a
#'   persisted cache (\code{get.map(.cache.persist = TRUE)}), also
#'   \code{persisted = TRUE} and \code{write_dirs}: a data frame of the
#'   write folders recorded in the object (\code{path}, \code{slot},
#'   \code{persist}; zero rows if none).
#' @examples
#' \dontrun{
#' # After running get.map() with on-disk caching
#' tdr_cache_info(lm.cells)
#' # On-disk cache: ACTIVE
#' # Directory:     /tmp/RtmpXXXXXX/tinydenseR_cache/run_20260302_143012_a7f3c1b2
#' # Schema:        v3
#' # Slots:         clustering, celltyping, nearest.lm, fuzzy.graphs
#' # Samples:       6
#' # Files:         24  (4 slots x 6 samples)
#' # Total size:    142.3 MB
#' }
#' @seealso \code{\link{tdr_cache_validate}}, \code{\link{tdr_cache_cleanup}},
#'   \code{\link{get.map}}
#' @export
tdr_cache_info <- function(.tdr.obj) {
  
  .is_path_string <- function(val) {
    is.character(val) && length(val) == 1L && !is.null(attr(val, "schema_v"))
  }
  
  slot_lists <- list(
    clustering   = .tdr.obj@cellmap$clustering$ids,
    celltyping   = .tdr.obj@cellmap$celltyping$ids,
    nearest.lm   = .tdr.obj@cellmap$nearest.lm,
    fuzzy.graphs = .tdr.obj@cellmap$fuzzy.graphs
  )
  
  # Count files and accumulate bytes
  n_files     <- 0L
  total_bytes <- 0
  sample_set  <- character(0)
  active_slots <- character(0)
  schema_v    <- NULL
  
  for (sn in names(slot_lists)) {
    entries <- slot_lists[[sn]]
    if (is.null(entries)) next
    slot_has_paths <- FALSE
    for (sm in names(entries)) {
      val <- entries[[sm]]
      if (is.null(val) || !.is_path_string(val)) next
      slot_has_paths <- TRUE
      n_files <- n_files + 1L
      sample_set <- union(sample_set, sm)
      b <- attr(val, "bytes")
      if (!is.null(b)) total_bytes <- total_bytes + b
      if (is.null(schema_v)) schema_v <- attr(val, "schema_v")
    }
    if (slot_has_paths) active_slots <- c(active_slots, sn)
  }
  
  if (n_files == 0L) {
    message("On-disk cache: INACTIVE")
    message("(Re-run get.map(.cache.on.disk = TRUE) to enable.)")
    return(invisible(list(active = FALSE)))
  }
  
  n_samples <- length(sample_set)
  cache_root <- .tdr.obj@config$.cache.root
  
  # Human-readable size
  fmt_size <- function(b) {
    if (b < 1024)         return(paste0(b, " B"))
    if (b < 1024^2)       return(sprintf("%.1f KB", b / 1024))
    if (b < 1024^3)       return(sprintf("%.1f MB", b / 1024^2))
    sprintf("%.1f GB", b / 1024^3)
  }
  
  message("On-disk cache: ACTIVE")
  if (!is.null(cache_root)) message("Directory:     ", cache_root)
  if (!is.null(schema_v))   message("Schema:        v", schema_v)
  message("Slots:         ", paste(active_slots, collapse = ", "))
  message("Samples:       ", n_samples)
  message("Files:         ", n_files,
          "  (", length(active_slots), " slot(s) x ", n_samples, " sample(s))")
  message("Total size:    ", fmt_size(total_bytes))
  
  out <- list(
    active      = TRUE,
    root        = cache_root,
    schema_v    = schema_v,
    slots       = active_slots,
    n_samples   = n_samples,
    n_files     = n_files,
    total_bytes = total_bytes
  )
  
  if (isTRUE(.tdr.obj@config$.cache.persist)) {
    wd <- .tdr.obj@config$.cache.write.dirs
    if (is.null(wd)) {
      wd <- data.frame(path = character(0), slot = character(0),
                       persist = logical(0), stringsAsFactors = FALSE)
    }
    message("Persisted:     yes (write-once; Directory is never modified)")
    message("Write folders: ", nrow(wd))
    for (i in seq_len(nrow(wd))) {
      message("  ", wd$path[i], "  [", wd$slot[i], "; ",
              if (wd$persist[i]) "persisted" else "session-scoped", "]")
    }
    out$persisted  <- TRUE
    out$write_dirs <- wd
  }
  
  invisible(out)
}

#' Point a persisted cache at its new location after moving it
#'
#' After the persisted run folder of a saved object (\code{get.map(...,
#' .cache.persist = TRUE)}) has been moved or copied (e.g.\ together with
#' the saved object to another share), rewrites every path string under
#' \code{@config$.cache.root} to the same relative path under
#' \code{.new.root}, keeping the \code{schema_v} and \code{bytes}
#' attributes, and sets \code{@config$.cache.root} to \code{.new.root}.
#' Path strings outside \code{@config$.cache.root} (write folders) are not
#' changed.
#'
#' Nothing is written to disk.  Before changing anything, every target
#' file must exist and its size must equal its recorded \code{bytes};
#' otherwise the function stops and lists the problems.
#'
#' @param x A \code{\linkS4class{TDRObj}} with a persisted on-disk cache.
#' @param .new.root Character scalar: the new location of the run folder
#'   itself, i.e.\ the folder that contains the \code{clustering/},
#'   \code{nearest.lm/}, \code{fuzzy.graphs/} (and \code{celltyping/})
#'   sub-folders.
#' @return The updated \code{x}.
#' @seealso \code{\link{get.map}}, \code{\link{tdr_cache_validate}},
#'   \code{\link{tdr_cache_info}}
#' @examples
#' \dontrun{
#' cube <- readRDS("/new/share/cube.rds")
#' cube <- tdr_cache_relocate(cube, "/new/share/cache/run_20260302_143012_a7f3c1b2")
#' tdr_cache_validate(cube)
#' }
#' @export
tdr_cache_relocate <- function(x, .new.root) {
  if (!is.TDRObj(x)) stop("x must be a TDRObj.")
  if (!isTRUE(x@config$.cache.persist)) {
    stop("tdr_cache_relocate() is for persisted caches ",
         "(get.map(.cache.persist = TRUE)).")
  }
  old_root <- x@config$.cache.root
  if (is.null(old_root)) stop("This object has no on-disk cache root.")
  if (!is.character(.new.root) || length(.new.root) != 1L ||
      is.na(.new.root) || !nzchar(.new.root)) {
    stop(".new.root must be a single non-empty character string.")
  }
  if (!dir.exists(.new.root)) {
    stop(".new.root does not exist: ", .new.root)
  }
  new_root <- normalizePath(.new.root, winslash = "/", mustWork = TRUE)
  prefix <- paste0(old_root, "/")

  # Pass 1: compute and check every new path; change nothing yet
  relocate_list <- function(lst, slot_name) {
    problems <- character(0)
    out <- lst
    for (sn in names(lst)) {
      val <- lst[[sn]]
      if (!(is.character(val) && length(val) == 1L &&
            !is.null(attr(val, "schema_v")))) next
      if (!startsWith(val, prefix)) next
      new_val <- file.path(new_root, substring(val, nchar(prefix) + 1L))
      if (!file.exists(new_val)) {
        problems <- c(problems, paste0("MISSING: ", slot_name, "/", sn,
                                       " -> ", new_val))
      } else if (!is.null(attr(val, "bytes")) &&
                 !isTRUE(file.size(new_val) == attr(val, "bytes"))) {
        problems <- c(problems, paste0("SIZE MISMATCH: ", slot_name, "/", sn,
                                       " -> ", new_val, " (expected ",
                                       attr(val, "bytes"), " bytes, found ",
                                       file.size(new_val), ")"))
      }
      attributes(new_val) <- attributes(val)
      out[[sn]] <- new_val
    }
    list(lst = out, problems = problems)
  }

  res <- list(
    clustering   = relocate_list(x@cellmap$clustering$ids, "clustering"),
    celltyping   = relocate_list(x@cellmap$celltyping$ids, "celltyping"),
    nearest.lm   = relocate_list(x@cellmap$nearest.lm, "nearest.lm"),
    fuzzy.graphs = relocate_list(x@cellmap$fuzzy.graphs, "fuzzy.graphs")
  )
  sols <- x@cellmap$celltyping$solutions
  sol_res <- lapply(stats::setNames(names(sols), names(sols)), function(nm) {
    relocate_list(sols[[nm]]$ids, paste0("celltyping.ref:", nm))
  })
  problems <- unlist(lapply(c(res, sol_res), `[[`, "problems"),
                     use.names = FALSE)
  if (length(problems) > 0L) {
    stop("Cannot relocate the cache to '", new_root, "' (\n  ",
         paste(problems, collapse = "\n  "),
         "\n)\nThe object is unchanged.")
  }

  # Pass 2: apply
  if (!is.null(x@cellmap$clustering$ids)) {
    x@cellmap$clustering$ids <- res$clustering$lst
  }
  if (!is.null(x@cellmap$celltyping$ids)) {
    x@cellmap$celltyping$ids <- res$celltyping$lst
  }
  if (!is.null(x@cellmap$nearest.lm)) {
    x@cellmap$nearest.lm <- res$nearest.lm$lst
  }
  if (!is.null(x@cellmap$fuzzy.graphs)) {
    x@cellmap$fuzzy.graphs <- res$fuzzy.graphs$lst
  }
  for (nm in names(sol_res)) {
    x@cellmap$celltyping$solutions[[nm]]$ids <- sol_res[[nm]]$lst
  }
  x@config$.cache.root <- new_root
  message("Relocated cache root: ", old_root, " -> ", new_root)
  x
}
