### Tests for the gene-selection methods of create_index():
### ttest, ttest_fdr, boruta, splsda, elasticnet.
###
### Uses a larger simulated matrix than dummy_mat: 200 genes x 20 samples
### (10 early / 10 late). Genes 1-10 are higher in late, genes 11-20 higher in
### early, and the other 180 are noise.

make_method_mat <- function() {
  set.seed(42)
  m <- matrix(stats::rnorm(200 * 20, mean = 10, sd = 1), nrow = 200,
              dimnames = list(paste0("Gene", 1:200),
                              c(paste0("early", 1:10), paste0("late", 1:10))))
  m[1:10, 11:20]  <- m[1:10, 11:20] + 4
  m[11:20, 1:10]  <- m[11:20, 1:10] + 4
  m
}
method_mat <- make_method_mat()
m_early <- paste0("early", 1:10)
m_late  <- paste0("late", 1:10)
up_true   <- paste0("Gene", 1:10)
down_true <- paste0("Gene", 11:20)

expect_valid_index <- function(result) {
  expect_s3_class(result, "data.frame")
  expect_equal(colnames(result), c("gene", "direction", "valence"))
  expect_true(all(result$direction %in% c("UP", "DOWN")))
  expect_true(all(diff(result$valence) <= 0))
  # direction always agrees with the sign of the fold change
  expect_true(all((result$valence > 0) == (result$direction == "UP")))
}

expect_finds_signal <- function(result) {
  expect_true(any(up_true %in% result$gene[result$direction == "UP"]))
  expect_true(any(down_true %in% result$gene[result$direction == "DOWN"]))
  # no informative gene is assigned the wrong direction
  expect_false(any(up_true %in% result$gene[result$direction == "DOWN"]))
  expect_false(any(down_true %in% result$gene[result$direction == "UP"]))
}

test_that("default method is the classic t-test", {
  expect_equal(create_index(method_mat, m_early, m_late),
               create_index(method_mat, m_early, m_late, method = "ttest"))
})

test_that("ttest_fdr keeps a subset of the uncorrected t-test genes", {
  raw <- create_index(method_mat, m_early, m_late, method = "ttest")
  fdr <- create_index(method_mat, m_early, m_late, method = "ttest_fdr")
  expect_valid_index(fdr)
  expect_true(all(fdr$gene %in% raw$gene))
  expect_true(all(c(up_true, down_true) %in% fdr$gene))
  # with 180 noise genes at p < 0.05, expect a few false positives that FDR removes
  expect_lt(sum(!fdr$gene %in% c(up_true, down_true)),
            max(1, sum(!raw$gene %in% c(up_true, down_true))))
})

test_that("boruta selects informative genes", {
  skip_if_not_installed("Boruta")
  result <- create_index(method_mat, m_early, m_late, method = "boruta", seed = 1)
  expect_valid_index(result)
  expect_finds_signal(result)
})

test_that("boruta keeps gene names that data.frame() would rewrite", {
  skip_if_not_installed("Boruta")
  m <- method_mat
  rownames(m)[1:2] <- c("HLA-A", "1700001C19Rik")
  result <- create_index(m, m_early, m_late, method = "boruta", seed = 1)
  expect_true(all(result$gene %in% rownames(m)))
})

test_that("splsda selects n_features informative genes", {
  skip_if_not_installed("mixOmics")
  result <- create_index(method_mat, m_early, m_late, method = "splsda", n_features = 20)
  expect_valid_index(result)
  expect_equal(nrow(result), 20)
  expect_setequal(result$gene, c(up_true, down_true))
})

test_that("elasticnet selects informative genes", {
  skip_if_not_installed("glmnet")
  result <- create_index(method_mat, m_early, m_late, method = "elasticnet", seed = 1)
  expect_valid_index(result)
  expect_finds_signal(result)
})

test_that("every method's output plugs into calculate_index", {
  skip_if_not_installed("Boruta")
  skip_if_not_installed("mixOmics")
  skip_if_not_installed("glmnet")
  for (m in c("ttest", "ttest_fdr", "wilcox", "boruta", "splsda", "elasticnet")) {
    idx <- create_index(method_mat, m_early, m_late, method = m, seed = 1)
    scores <- calculate_index(method_mat, idx)$index
    expect_gt(mean(scores[11:20]), mean(scores[1:10]))
  }
})

test_that("an unknown method is rejected", {
  expect_error(create_index(method_mat, m_early, m_late, method = "magic"))
})

test_that("method passes through the object wrappers", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("glmnet")
  meta <- data.frame(age = rep(c("P5", "Adult"), each = 10), row.names = colnames(method_mat))
  sobj <- SeuratObject::CreateSeuratObject(counts = methods::as(method_mat, "dgCMatrix"),
                                           meta.data = meta)
  sobj <- SeuratObject::SetAssayData(sobj, layer = "data",
                                     new.data = methods::as(method_mat, "dgCMatrix"))
  expect_equal(
    create_index_seurat(sobj, "age", "P5", "Adult", method = "elasticnet", seed = 1),
    create_index(method_mat, m_early, m_late, method = "elasticnet", seed = 1)
  )
})

# ---- wilcox -----------------------------------------------------------------

manual_wilcox_selected <- function(mat, n1, p_threshold) {
  p <- apply(mat, 1, function(x) {
    stats::wilcox.test(x[seq_len(n1)], x[-seq_len(n1)], exact = FALSE, correct = TRUE)$p.value
  })
  names(p)[stats::p.adjust(p, "BH") < p_threshold]
}

test_that("vectorised wilcox matches wilcox.test + BH, including heavy ties", {
  set.seed(3)
  # zero-heavy, integer-valued data so most genes have many ties
  tied <- matrix(stats::rpois(150 * 20, lambda = 0.7), nrow = 150,
                 dimnames = list(paste0("G", 1:150), NULL))
  tied[1:15, 11:20] <- tied[1:15, 11:20] + stats::rpois(150, 3)
  tied <- tied[apply(tied, 1, function(x) length(unique(x)) > 1), ]

  for (thr in c(0.01, 0.05, 0.25)) {
    expect_setequal(expressionIndex:::select_genes_wilcox(tied, 10, thr),
                    manual_wilcox_selected(tied, 10, thr))
  }
  expect_setequal(expressionIndex:::select_genes_wilcox(method_mat, 10, 0.05),
                  manual_wilcox_selected(method_mat, 10, 0.05))
})

test_that("wilcox selects informative genes", {
  result <- create_index(method_mat, m_early, m_late, method = "wilcox")
  expect_valid_index(result)
  expect_finds_signal(result)
  expect_true(all(c(up_true, down_true) %in% result$gene))
})

# ---- Seurat pseudobulk ------------------------------------------------------

make_pb_seurat <- function(cells_per_mouse = 30) {
  set.seed(4)
  mice <- paste0("m", 1:8)
  age  <- rep(c("P5", "Adult"), each = 4)
  n    <- cells_per_mouse * length(mice)
  counts <- matrix(stats::rpois(300 * n, lambda = 2), nrow = 300,
                   dimnames = list(paste0("Gene", 1:300), paste0("cell", 1:n)))
  cell_mouse <- rep(mice, each = cells_per_mouse)
  cell_age   <- rep(age, each = cells_per_mouse)
  adult <- cell_age == "Adult"
  counts[1:20, adult]   <- stats::rpois(20 * sum(adult), lambda = 8)    # UP in Adult
  counts[21:40, !adult] <- stats::rpois(20 * sum(!adult), lambda = 8)   # DOWN in Adult

  meta <- data.frame(mouse = cell_mouse, age = cell_age,
                     sex = rep(rep(c("F", "M"), 4), each = cells_per_mouse),
                     row.names = colnames(counts))
  sobj <- SeuratObject::CreateSeuratObject(counts = methods::as(counts, "dgCMatrix"),
                                           meta.data = meta)
  list(sobj = sobj, counts = counts)
}

test_that("pseudobulk_dds sums counts per sample and group", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("DESeq2")
  sim <- make_pb_seurat()
  groups <- expressionIndex:::resolve_groups(sim$sobj@meta.data, "age", "P5", "Adult")
  dds <- expressionIndex:::pseudobulk_dds(sim$sobj, groups, "mouse", "sex", 10, NULL)

  expect_equal(ncol(dds), 8)
  expect_equal(unname(DESeq2::counts(dds)[, "m1_group1"]),
               unname(rowSums(sim$counts[, sim$sobj$mouse == "m1"])))
  expect_equal(as.character(dds$expressionIndex_group[colnames(dds) == "m1_group1"]), "group1")
  expect_equal(as.character(dds$expressionIndex_group[colnames(dds) == "m5_group2"]), "group2")
  expect_true(all(dds$n_cells == 30))
  expect_equal(as.character(dds$sex[colnames(dds) == "m2_group1"]), "M")
})

test_that("pseudobulk + deseq2 recovers the simulated DE genes", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("DESeq2")
  sim <- make_pb_seurat()
  derived <- create_index_seurat(sim$sobj, "age", "P5", "Adult",
                                 method = "deseq2", sample_by = "mouse", covariates = "sex")
  expect_true(all(paste0("Gene", 1:20)  %in% derived$gene[derived$direction == "UP"]))
  expect_true(all(paste0("Gene", 21:40) %in% derived$gene[derived$direction == "DOWN"]))
  # few false positives among the 260 null genes
  expect_lt(sum(!derived$gene %in% paste0("Gene", 1:40)), 15)
})

test_that("pseudobulk works with the other methods too", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("DESeq2")
  sim <- make_pb_seurat()
  derived <- create_index_seurat(sim$sobj, "age", "P5", "Adult",
                                 method = "ttest_fdr", sample_by = "mouse")
  expect_true(all(paste0("Gene", 1:20) %in% derived$gene[derived$direction == "UP"]))
})

test_that("pseudobulk handles a sample that has cells in both groups", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("DESeq2")
  sim <- make_pb_seurat()
  # compare two cell states within the same mice: split every mouse's cells in half
  sim$sobj$state <- rep(rep(c("A", "B"), each = 15), 8)
  groups <- expressionIndex:::resolve_groups(sim$sobj@meta.data, "state", "A", "B")
  dds <- expressionIndex:::pseudobulk_dds(sim$sobj, groups, "mouse", NULL, 10, NULL)
  expect_equal(ncol(dds), 16)
  expect_equal(sum(dds$expressionIndex_group == "group1"), 8)
})

test_that("pseudobulk drops small samples and checks its inputs", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("DESeq2")
  sim <- make_pb_seurat()

  # give mouse m1 only 5 cells; the other 25 become mouse "m1b"
  sim$sobj$mouse[which(sim$sobj$mouse == "m1")[6:30]] <- "m1b"
  groups <- expressionIndex:::resolve_groups(sim$sobj@meta.data, "age", "P5", "Adult")
  expect_warning(
    dds <- expressionIndex:::pseudobulk_dds(sim$sobj, groups, "mouse", NULL, 10, NULL),
    "Dropping 1 sample.*m1_group1"
  )
  expect_false("m1_group1" %in% colnames(dds))
  expect_true("m1b_group1" %in% colnames(dds))

  sim <- make_pb_seurat()

  expect_error(create_index_seurat(sim$sobj, "age", "P5", "Adult", method = "deseq2"),
               "needs sample_by")
  expect_error(create_index_seurat(sim$sobj, "age", "P5", "Adult", covariates = "sex"),
               "only used for pseudobulk")
  expect_error(create_index_seurat(sim$sobj, "age", "P5", "Adult", sample_by = "nope"),
               "not found")

  sim$sobj$noisy <- sample(c("x", "y"), ncol(sim$sobj), replace = TRUE)
  expect_error(create_index_seurat(sim$sobj, "age", "P5", "Adult", method = "deseq2",
                                   sample_by = "mouse", covariates = "noisy"),
               "constant per sample")
})
