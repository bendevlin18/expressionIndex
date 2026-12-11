### Tests for deriving and applying indexes on Seurat / DESeq2 objects,
### plus the helpers they rely on (resolve_groups, match_genes_ignore_case).

# ---- match_genes_ignore_case ------------------------------------------------

test_that("match_genes_ignore_case matches across symbol casing", {
  available <- c("GAPDH", "Actb", "Cx3cr1")
  expect_equal(expressionIndex:::match_genes_ignore_case(c("Gapdh", "ACTB"), available),
               c("GAPDH", "Actb"))
  expect_length(expressionIndex:::match_genes_ignore_case("Nope", available), 0)
})

test_that("calculate_index works on human-style (upper case) gene names", {
  human_mat <- dummy_mat
  rownames(human_mat) <- toupper(rownames(human_mat))
  index_df <- create_index(dummy_mat, early_cols, late_cols)

  scores <- calculate_index(human_mat, index_df)
  expect_false(any(is.na(scores$index)))
  expect_true(all(scores$index[4:6] > scores$index[1:3]))
})

test_that("calculate_index honours gene_column / direction_column", {
  index_df <- create_index(dummy_mat, early_cols, late_cols,
                           gene_column = "Gene", direction_column = "reg")
  scores <- calculate_index(dummy_mat, index_df, gene_column = "Gene", direction_column = "reg")
  expect_false(any(is.na(scores$index)))
})

# ---- resolve_groups ---------------------------------------------------------

meta <- data.frame(
  age = c("P5", "P5", "P5", "Adult", "Adult", "Adult"),
  row.names = colnames(dummy_mat)
)

test_that("resolve_groups returns sample names for each group", {
  groups <- expressionIndex:::resolve_groups(meta, "age", "P5", "Adult")
  expect_equal(groups$group1, early_cols)
  expect_equal(groups$group2, late_cols)
})

test_that("resolve_groups errors on bad input", {
  expect_error(expressionIndex:::resolve_groups(meta, "missing", "P5", "Adult"), "not found")
  expect_error(expressionIndex:::resolve_groups(meta, "age", "P5", "P5"), "share values")
  expect_error(expressionIndex:::resolve_groups(meta, "age", "P5", "P60"), "at least 2")
})

# ---- Seurat -----------------------------------------------------------------

test_that("create_index_seurat derives the same index as create_index", {
  skip_if_not_installed("Seurat")

  sobj <- SeuratObject::CreateSeuratObject(counts = methods::as(dummy_mat, "dgCMatrix"),
                                           meta.data = meta)
  # use the raw values as the "data" layer so results match create_index(dummy_mat)
  sobj <- SeuratObject::SetAssayData(sobj, layer = "data",
                                     new.data = methods::as(dummy_mat, "dgCMatrix"))

  derived <- create_index_seurat(sobj, group_by = "age", group1 = "P5", group2 = "Adult")
  expect_equal(derived, create_index(dummy_mat, early_cols, late_cols))

  sobj <- calculate_index_seurat(sobj, derived, column_name = "my_index")
  expect_true("my_index" %in% colnames(sobj@meta.data))
  expect_true(all(sobj$my_index[4:6] > sobj$my_index[1:3]))
})

# ---- DESeq2 -----------------------------------------------------------------

test_that("create_index_deseq derives an index and calculate_index_deseq applies it", {
  skip_if_not_installed("DESeq2")

  set.seed(1)
  counts <- matrix(stats::rnbinom(200 * 6, mu = 100, size = 10), nrow = 200,
                   dimnames = list(paste0("Gene", 1:200), colnames(dummy_mat)))
  counts[1:20, 4:6]  <- counts[1:20, 4:6] * 10    # UP in Adult
  counts[21:40, 1:3] <- counts[21:40, 1:3] * 10   # DOWN in Adult

  dds <- DESeq2::DESeqDataSetFromMatrix(counts, colData = transform(meta, age = factor(age)),
                                      design = ~ age)
  dds <- DESeq2::estimateSizeFactors(dds)

  derived <- create_index_deseq(dds, group_by = "age", group1 = "P5", group2 = "Adult",
                                use_vst = FALSE)
  expect_true(all(paste0("Gene", 1:20) %in% derived$gene[derived$direction == "UP"]))
  expect_true(all(paste0("Gene", 21:40) %in% derived$gene[derived$direction == "DOWN"]))

  dds <- calculate_index_deseq(dds, derived, use_vst = FALSE, column_name = "my_index")
  expect_true(all(dds$my_index[4:6] > dds$my_index[1:3]))
})

# ---- DESeq2 negative binomial method ----------------------------------------

make_deseq_counts <- function() {
  set.seed(2)
  counts <- matrix(stats::rnbinom(300 * 8, mu = 200, size = 20), nrow = 300,
                   dimnames = list(paste0("Gene", 1:300),
                                   c(paste0("ctrl", 1:4), paste0("lps", 1:4))))
  counts[1:20, 5:8]  <- counts[1:20, 5:8] * 4     # UP in lps
  counts[21:40, 1:4] <- counts[21:40, 1:4] * 4    # DOWN in lps
  counts
}
deseq_meta <- data.frame(
  condition = factor(rep(c("control", "LPS"), each = 4)),
  batch     = factor(rep(c("a", "b"), times = 4)),
  row.names = c(paste0("ctrl", 1:4), paste0("lps", 1:4))
)

test_that("method = 'deseq2' finds the simulated DE genes with correct direction", {
  skip_if_not_installed("DESeq2")
  dds <- DESeq2::DESeqDataSetFromMatrix(make_deseq_counts(), deseq_meta, design = ~ 1)

  derived <- create_index_deseq(dds, "condition", "control", "LPS", method = "deseq2")
  expect_equal(colnames(derived), c("gene", "direction", "valence"))
  expect_true(all(paste0("Gene", 1:20)  %in% derived$gene[derived$direction == "UP"]))
  expect_true(all(paste0("Gene", 21:40) %in% derived$gene[derived$direction == "DOWN"]))
  expect_true(all(diff(derived$valence) <= 0))
  # valence is DESeq2's log2FC: true effect is log2(4) = 2
  expect_equal(median(derived$valence[derived$gene %in% paste0("Gene", 1:20)]), 2, tolerance = 0.2)

  dds <- calculate_index_deseq(dds, derived, column_name = "nb_index")
  expect_true(all(dds$nb_index[5:8] > dds$nb_index[1:4]))
})

test_that("method = 'deseq2' honours lfc_threshold and covariates", {
  skip_if_not_installed("DESeq2")
  dds <- DESeq2::DESeqDataSetFromMatrix(make_deseq_counts(), deseq_meta, design = ~ 1)

  base   <- create_index_deseq(dds, "condition", "control", "LPS", method = "deseq2")
  strict <- create_index_deseq(dds, "condition", "control", "LPS", method = "deseq2",
                               lfc_threshold = 1.5)
  expect_lte(nrow(strict), nrow(base))
  expect_true(all(strict$gene %in% base$gene))

  adjusted <- create_index_deseq(dds, "condition", "control", "LPS", method = "deseq2",
                                 covariates = "batch")
  expect_true(all(paste0("Gene", 1:40) %in% adjusted$gene))

  expect_error(create_index_deseq(dds, "condition", "control", "LPS", method = "deseq2",
                                  covariates = "nope"), "not found")
})

test_that("method = 'deseq2' leaves the input object untouched", {
  skip_if_not_installed("DESeq2")
  dds <- DESeq2::DESeqDataSetFromMatrix(make_deseq_counts(), deseq_meta, design = ~ condition)
  derived <- create_index_deseq(dds, "condition", "control", "LPS", method = "deseq2")
  expect_false("expressionIndex_group" %in% colnames(SummarizedExperiment::colData(dds)))
  expect_equal(DESeq2::design(dds), ~ condition)
})

test_that("create_index points method = 'deseq2' to create_index_deseq", {
  expect_error(create_index(dummy_mat, early_cols, late_cols, method = "deseq2"),
               "create_index_deseq")
})
