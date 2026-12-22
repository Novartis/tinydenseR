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

library(testthat)
library(tinydenseR)

# Test for setup.tdr.obj

test_that("setup.tdr.obj returns a list with correct names", {
  .cells <- list(sample1 = matrix(data = runif(n = 30), 
                                  nrow = 10, 
                                  ncol = 3, 
                                  dimnames = list(paste0("sample1",
                                                         formatC(x = 1:10,
                                                                 width = 2,
                                                                 format = "d",
                                                                 flag = "0")), 
                                                  c("CD3", "CD4", "CD8"))),
                 sample2 = matrix(data = runif(n = 30), 
                                  nrow = 10, 
                                  ncol = 3, 
                                  dimnames = list(paste0("sample2",
                                                         formatC(x = 1:10,
                                                                 width = 2,
                                                                 format = "d",
                                                                 flag = "0")), 
                                                  c("CD3", "CD4", "CD8")))) |>
    lapply(FUN = function(x){
      uri <- tempfile(fileext = ".RDS")
      
      saveRDS(object = x,
              file = uri,
              compress = FALSE)
      
      return(uri)
    })
  .meta <- data.frame(row.names = c("sample1", "sample2"),
                      group = c("A", "B"))
  result <- setup.tdr.obj(.cells = .cells,
                         .meta = .meta,
                         .markers = c("CD3", "CD4", "CD8"),
                         .assay.type = "cyto",
                         .verbose = FALSE)
  expect_true(is.TDRObj(result))
  expect_true(all(c("cells",
                    "metadata",
                    "config",
                    "integration",
                    "assay",
                    "landmark.embed",
                    "landmark.annot",
                    "graphs",
                    "density",
                    "sample.embed",
                    "cellmap",
                    "results") %in% names(x = result)))
  # Check nested config structure
  expect_true(all(c("key", "sampling", "assay.type", "markers", "n.threads") %in% names(x = result$config)))
  # Check nested integration structure
  expect_true(all(c("harmony.var", "harmony.obj") %in% names(x = result$integration)))
})

# Test error conditions for setup.tdr.obj

test_that("setup.tdr.obj throws error when .cells names don't match .meta rownames", {
  .cells <- list(wrong_name = tempfile())
  .meta <- data.frame(row.names = "sample1", group = "A")
  expect_error(setup.tdr.obj(.cells = .cells, .meta = .meta),
               "Sample names mismatch between .cells and .meta")
})

test_that("setup.tdr.obj throws error when .harmony.var not in metadata", {
  .cells <- list(sample1 = tempfile())
  .meta <- data.frame(row.names = "sample1", group = "A")
  expect_error(setup.tdr.obj(.cells = .cells, .meta = .meta, .harmony.var = "missing_var"),
               "Variables not found in metadata")
})

test_that("setup.tdr.obj throws error when .markers insufficient for cyto", {
  .cells <- list(sample1 = tempfile())
  .meta <- data.frame(row.names = "sample1", group = "A")
  expect_error(setup.tdr.obj(.cells = .cells, .meta = .meta, .markers = c("CD3"), .assay.type = "cyto"),
               ".markers must contain at least 3 markers for meaningful dimensionality reduction")
})

test_that("setup.tdr.obj throws error when .markers used with RNA", {
  .cells <- list(sample1 = tempfile())
  .meta <- data.frame(row.names = "sample1", group = "A")
  expect_error(setup.tdr.obj(.cells = .cells, .meta = .meta, .markers = c("CD3"), .assay.type = "RNA"),
               ".markers argument only applies to cytometry data")
})

# Test for get.landmarks

test_that("get.landmarks validates input properly", {
  # Test that get.landmarks expects a proper .tdr.obj structure
  expect_error(get.landmarks(list()),
               "no applicable method")  # S3 dispatch error for non-TDRObj
  
  # Test with incomplete object
  incomplete_obj <- list(
    config = list(assay.type = "RNA"),
    cells = list()
  )
  expect_error(get.landmarks(incomplete_obj),
               "no applicable method")  # S3 dispatch error for non-TDRObj
})

# Tests for the HVG exclusion list (.tdr_vdj_mito_ribo_genes(), used by get.landmarks())

test_that("HVG exclusion pattern excludes VDJ variable-region genes", {

  # TCR alpha/beta V/D/J segments
  tcr_ab <- c("TRAV1-1", "TRAV12-1", "TRAV38-2DV8", "TRBV2", "TRBV28",
              "TRAJ1", "TRAJ61", "TRBD1", "TRBD2", "TRBJ1-1", "TRBJ2-7")
  expect_true(all(tcr_ab %in% .tdr_vdj_mito_ribo_genes(tcr_ab)))


  # TCR gamma/delta V/D/J segments
  tcr_gd <- c("TRDV1", "TRDV2", "TRDV3", "TRDD1", "TRDD2", "TRDJ1",
              "TRGV1", "TRGV2", "TRGV9", "TRGV10", "TRGJ1", "TRGJ2")
  expect_true(all(tcr_gd %in% .tdr_vdj_mito_ribo_genes(tcr_gd)))

  # Ig V/D/J segments
  ig_vdj <- c("IGHV1-2", "IGHV3-23", "IGHV4-34", "IGHD1-1", "IGHD3-10",
              "IGHJ1", "IGHJ6", "IGKV1-5", "IGKV3-20", "IGKJ1", "IGKJ5",
              "IGLV1-40", "IGLV2-14", "IGLJ1", "IGLJ7")
  expect_true(all(ig_vdj %in% .tdr_vdj_mito_ribo_genes(ig_vdj)))
})

test_that("HVG exclusion pattern retains constant-region genes", {

  # TCR constant regions
  tcr_const <- c("TRAC", "TRBC1", "TRBC2", "TRDC", "TRGC1", "TRGC2")
  expect_false(any(tcr_const %in% .tdr_vdj_mito_ribo_genes(tcr_const)))

  # Ig constant regions and isotype genes
  ig_const <- c("IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2",
                "IGHM", "IGHD", "IGHE", "IGKC",
                "IGLC1", "IGLC2", "IGLC3", "IGLC7",
                "IGLL1", "IGLL5", "JCHAIN")
  expect_false(any(ig_const %in% .tdr_vdj_mito_ribo_genes(ig_const)))
})

test_that("HVG exclusion pattern excludes mitochondrial genes", {
  mito <- c("MT-CO1", "MT-CO2", "MT-CO3", "MT-ND1", "MT-ND4L",
            "MT-ATP6", "MT-ATP8", "MT-CYB", "MT-RNR1", "MT-RNR2", "MT-TA")
  expect_true(all(mito %in% .tdr_vdj_mito_ribo_genes(mito)))

  # Nuclear-encoded MT pseudogenes should NOT match
  expect_length(.tdr_vdj_mito_ribo_genes(c("MTRNR2L1", "MTRNR2L8", "MTRNR2L12")), 0L)
})

test_that("HVG exclusion pattern excludes ribosomal protein genes", {

  rps <- c("RPS2", "RPS3", "RPS3A", "RPS4X", "RPS4Y1", "RPS6",
           "RPS15A", "RPS27A", "RPS28", "RPS29")
  expect_true(all(rps %in% .tdr_vdj_mito_ribo_genes(rps)))

  rpl <- c("RPL3", "RPL7A", "RPL7L1", "RPL10A", "RPL22L1", "RPL26L1",
           "RPL35A", "RPL36A", "RPL36AL", "RPL39L", "RPL41")
  expect_true(all(rpl %in% .tdr_vdj_mito_ribo_genes(rpl)))

  rplp_rpsa <- c("RPLP0", "RPLP1", "RPLP2", "RPSA")
  expect_true(all(rplp_rpsa %in% .tdr_vdj_mito_ribo_genes(rplp_rpsa)))
})

test_that("HVG exclusion pattern does not match non-ribosomal RP-prefixed genes", {

  non_ribo <- c("RPA1", "RPA2", "RPA3", "RPE", "RPE65",
                "RPGR", "RPGRIP1", "RPH3A", "RPAIN", "RPF1",
                "RPP14", "RPP25", "RPP30", "RPP40",
                "RPRM", "RPRD1A", "RPRD2", "RPTOR",
                "RPUSD1", "RPUSD2", "RPN1", "RPN2",
                "RPS6KA1", "RPS6KB1", "RPS6KC1")
  expect_false(any(non_ribo %in% .tdr_vdj_mito_ribo_genes(non_ribo)))
})

test_that("HVG exclusion pattern does not match housekeeping/marker genes", {
  safe <- c("GAPDH", "ACTB", "B2M", "CD3D", "CD4", "CD8A", "FOXP3",
            "HLA-A", "HLA-B", "NKG7", "GZMB", "PTPRC",
            "TRAP1", "TRAF1", "TRAM1", "IGF1", "IGFBP1", "IGFBP3")
  expect_false(any(safe %in% .tdr_vdj_mito_ribo_genes(safe)))
})

test_that("HVG exclusion pattern rejects known false positives", {

  # RPS6KL1 (kinase, not ribosomal protein), ribosomal pseudogenes
  expect_length(.tdr_vdj_mito_ribo_genes(c("RPS6KL1", "RPL3P4", "RPS10P2")), 0L)
})

test_that("HVG exclusion pattern covers HGNC edge-case ribosomal symbols", {

  # "like" genes, sex-linked variants, and other HGNC-approved edge cases
  hgnc_edge <- c("RPL3L", "RPL10L", "RPL36AL", "RPS4Y2", "RPS27L")
  expect_true(all(hgnc_edge %in% .tdr_vdj_mito_ribo_genes(hgnc_edge)))
})

# ── The exclusion is applied to gene names at every HVG step (RNA) ──────

test_that("V(D)J, mitochondrial and ribosomal genes are excluded from every RNA PCA in get.landmarks()", {
  # RNA sample matrices are genes x cells. Excluded genes are given very
  # high, uninformative variance so that any step that fails to exclude
  # them selects them as HVGs. They come first, followed by genes never
  # detected, so that selecting HVGs by position in the gene list without
  # the excluded genes, but applying that position to the full list, picks
  # wrong (excluded or never-detected) genes.
  d <- withr::local_tempdir()
  ordinary <- paste0("g", 1:150)
  excluded <- c("MT-CO1", "MT-ND1", "RPL5", "RPS3", "RPLP0", "RPSA",
                "TRAV1-2", "TRBV20-1", "IGHV1-2", "IGKV3-20")
  undetected <- paste0("z", 1:10)
  genes <- c(excluded, undetected, ordinary)
  n_cells <- 200
  cells <- withr::with_seed(7, lapply(1:4, function(s) {
    lam <- matrix(2, length(genes), n_cells,
                  dimnames = list(genes, paste0("cell", seq_len(n_cells))))
    lam[ordinary[1:20], c(TRUE, FALSE)] <- 8
    lam[undetected, ] <- 0
    lam[excluded, ] <- stats::rexp(length(excluded) * n_cells, 1 / 40)
    m <- methods::as(matrix(stats::rpois(length(lam), lam), nrow(lam),
                            dimnames = dimnames(lam)), "dgCMatrix")
    f <- file.path(d, paste0("s", s, ".rds"))
    saveRDS(m, f)
    f
  }))
  names(cells) <- paste0("S", 1:4)
  meta <- data.frame(row.names = names(cells), group = c("x", "y", "x", "y"))
  obj <- setup.tdr.obj(.cells = cells, .meta = meta, .assay.type = "RNA",
                       .verbose = FALSE)

  # Every RNA PCA in get.landmarks() (per-sample Pass 1, pooled, final) is
  # computed with irlba::irlba() on a cells x genes matrix: record its genes.
  pca_genes <- list()
  real_irlba <- irlba::irlba
  testthat::local_mocked_bindings(
    irlba = function(A, ...) {
      pca_genes[[length(pca_genes) + 1L]] <<- colnames(A)
      real_irlba(A = A, ...)
    },
    .package = "irlba"
  )
  out <- suppressMessages(suppressWarnings(
    get.landmarks(obj, .nHVG = 30, .nPC = 5, .verbose = FALSE, .seed = 42)
  ))

  expect_length(pca_genes, 4L + 2L)   # 4 samples in Pass 1, pooled, final
  for (i in seq_along(pca_genes)) {
    expect_false(any(excluded %in% pca_genes[[i]]),
                 label = paste("PCA call", i, "includes excluded genes"))
    expect_false(any(undetected %in% pca_genes[[i]]),
                 label = paste("PCA call", i, "includes undetected genes"))
  }
  # Pass 1 (each sample, 200 cells) now ranks the informative genes on top;
  # the pooled step uses only 80 landmarks, where ranking near the cut-off
  # is noisy, so the sanity check is on Pass 1 and the final gene set.
  for (i in 1:4) {
    expect_true(all(ordinary[1:20] %in% pca_genes[[i]]),
                label = paste("Pass 1 PCA", i, "keeps the informative genes"))
  }
  expect_true(all(ordinary[1:20] %in% colnames(out@assay$expr)))
  expect_false(any(excluded %in% colnames(out@assay$expr)))

  # With the exclusion switched off, the same genes are selected
  pca_genes <- list()
  suppressMessages(suppressWarnings(
    get.landmarks(obj, .nHVG = 30, .nPC = 5, .verbose = FALSE, .seed = 42,
                  .exc.vdj.mito.ribo.genes.from.hvg = FALSE)
  ))
  expect_true(all(excluded %in% pca_genes[[1]]))
})
