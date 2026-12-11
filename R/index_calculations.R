


#' General function for index calculation based on a known dataset (i.e. microglia development index)
#'
#' @param mat A gene expression matrix
#' @param index_df Dataframe with columns including gene names, valence, and directionality
#' @param gene_column Name of the column in the dataframe that contains the gene names for indexing
#' @param direction_column Dataframe with columns including gene names, valence, and directionality

#' @return Dataframe with index score for each sample (row from initial matrix)
#' @export
#'

calculate_index <- function(mat, index_df, gene_column = 'gene', direction_column = 'direction') {

  up_genes   <- index_df[[gene_column]][index_df[[direction_column]] == "UP"]
  down_genes <- index_df[[gene_column]][index_df[[direction_column]] == "DOWN"]

  # keep only genes present in the receiving dataset. Matching ignores case so
  # mouse-style (Gapdh) and human-style (GAPDH) symbols both line up with the matrix
  up_genes_present   <- match_genes_ignore_case(up_genes, rownames(mat))
  down_genes_present <- match_genes_ignore_case(down_genes, rownames(mat))

  up_mat   <- mat[up_genes_present, , drop = FALSE]
  down_mat <- mat[down_genes_present, , drop = FALSE]

  # Matrix::colMeans works on both dense and sparse (e.g. Seurat dgCMatrix) input
  up_mean   <- Matrix::colMeans(up_mat)
  down_mean <- Matrix::colMeans(down_mat)

  idx_score <- up_mean / down_mean

  return(data.frame(index = idx_score))
}


#' Return the entries of \code{available} that match \code{genes}, ignoring case
#'
#' @param genes Character vector of gene symbols from an index
#' @param available Character vector of gene symbols in the expression matrix
#' @return The matching entries of \code{available}, spelled as in \code{available}
#' @keywords internal

match_genes_ignore_case <- function(genes, available) {
  available[toupper(available) %in% toupper(genes)]
}


#' Find the samples (or cells) in each of two groups from a metadata column
#'
#' @param meta A data frame of sample metadata whose row names are sample names
#' @param group_by Name of the metadata column that holds the group labels
#' @param group1 Value(s) of \code{group_by} for the low/early state
#' @param group2 Value(s) of \code{group_by} for the high/late state
#' @return A list with character vectors \code{group1} and \code{group2} of sample names
#' @keywords internal

resolve_groups <- function(meta, group_by, group1, group2) {
  if (!(group_by %in% colnames(meta))) {
    stop(sprintf("Column '%s' not found in the object's metadata.", group_by))
  }
  if (length(intersect(group1, group2)) > 0) {
    stop("group1 and group2 share values: ", paste(intersect(group1, group2), collapse = ", "))
  }

  labels  <- as.character(meta[[group_by]])
  samples <- list(
    group1 = rownames(meta)[!is.na(labels) & labels %in% group1],
    group2 = rownames(meta)[!is.na(labels) & labels %in% group2]
  )

  for (g in names(samples)) {
    if (length(samples[[g]]) < 2) {
      stop(sprintf("%s matches %d sample(s) in '%s'; at least 2 are needed for the t-test.",
                   g, length(samples[[g]]), group_by))
    }
  }
  samples
}



#' Function wrapper for calculating index using general calculate_index function on seurat object
#'
#' @param seurat_obj A seurat object already created
#' @param index_df Dataframe with columns including gene names, valence, and directionality
#' @param gene_column Name of the column in the dataframe that contains the gene names for indexing
#' @param direction_column Dataframe with columns including gene names, valence, and directionality
#' @param column_name What to name the output metadata column that is contained within the seurat object
#'
#' @return A seurat obj that was the input object + a metadata column containing index values accessible by "column_name" argument in metadata
#' @export
#'

#
calculate_index_seurat <- function(seurat_obj, index_df, gene_column = 'gene', direction_column = 'direction', column_name = "developmental_index") {
  mat <- Seurat::GetAssayData(seurat_obj, layer = "data")
  scores <- calculate_index(mat, index_df, gene_column = gene_column, direction_column = direction_column)
  seurat_obj[[column_name]] <- scores$index
  return(seurat_obj)
}

#' Function for calculating gene variance and adding it as a metadata column to the seurat object
#'
#' @param s_obj A seurat object already created
#' @param assay What to name the output metadata column that is contained within the seurat object
#' @param slot to name the output metadata column that is contained within the seurat object
#' @param column_name What to name the output metadata column that is contained within the seurat object
#'
#' @return A seurat obj that was the input object + a metadata column containing index values accessible by "column_name" argument in metadata
#' @export
#'

#
seurat_gene_var <- function(s_obj, assay = "RNA", slot = "data", column_name = "gene_variance") {
  # extract expression matrix
  mat <- Seurat::GetAssayData(s_obj, layer = "data")

  # calculate per gene variance
  cell_var <- sparseMatrixStats::colVars(mat)

  # add to metadata
  s_obj[[column_name]] <- cell_var

  return(s_obj)
}



#' Function for calculating rolling variance averaged across a specified gene window size
#'
#' @param s_obj A seurat object already created
#' @param index_col Name of the metadata column in the seurat object that contains index calculation
#' @param variance_col Name of the metadata column in the seurat object that contains gene variance calculation
#' @param window_size Window size (number of genes) to bin
#'
#' @return A dataframe containing the rolling index and rolling variance for comparison
#' @export
#'

rolling_variance_index <- function(s_obj, index_col = "developmental_index", variance_col = "gene_variance", window_size = 200) {

  meta <- s_obj@meta.data

  if (!(index_col %in% colnames(meta))) {
    stop("Index column not found in seurat metadata. Please calculate it with calculate_index_seurat(sobject, index_df)")
  }

  if (!(variance_col %in% colnames(meta))) {
    stop("Variance column not found in seurat metadata. Please calculate it with the function total_gene_var(sobject)")
  }

  df <- data.frame(index = meta[[index_col]],variance = meta[[variance_col]])
  df <- df[order(df$index), ]
  n <- nrow(df)

  rolling_index <- numeric(n - window_size + 1)
  rolling_var <- numeric(n - window_size + 1)

  for (i in seq_len(n - window_size + 1)) {

    window <- df[i:(i + window_size - 1), ]

    rolling_index[i] <- mean(window$index)
    rolling_var[i] <- mean(window$variance)

  }

  data.frame(index = rolling_index, variance = rolling_var)
}


#' Function to find genes that are involved in transitions between cells across index values
#'
#' @param s_obj A seurat object already created
#' @param index_name Which index to use for the calculations, contained in seurat object
#' @param chunk_size For chunking by x number of genes to do calculation without overloading memory, default of 500 genes works just fine
#' @param min_pct Minimum percent of cells that express a given gene. Default is 5%, if a gene is expressed in less that 5% of cells, it is dropped
#'
#' @return A dataframe containing the correlation between each gene and overall developmental index
#' @export
#'

find_transition_genes <- function(s_obj, index_name = "developmental_index", chunk_size = 500, min_pct = 0.05) {
  expr <- Seurat::GetAssayData(s_obj, layer = "data")
  pct_expr <- Matrix::rowMeans(expr > 0)
  expr <- expr[pct_expr >= min_pct, ]
  meta <- s_obj@meta.data

  dev_index <- meta[[index_name]]

  ri <- rank(dev_index)
  ri_c <- ri - mean(ri)
  denom_i <- sqrt(sum(ri_c^2))

  n_genes <- nrow(expr)
  cors <- numeric(n_genes)
  n_chunks <- ceiling(n_genes / chunk_size)

  for (chunk in seq_len(n_chunks)) {
    i <- (chunk - 1) * chunk_size + 1
    idx <- i:min(i + chunk_size - 1, n_genes)

    message(sprintf("Processing chunk %d / %d (genes %d-%d)",
                    chunk, n_chunks, min(idx), max(idx)))

    re <- matrixStats::rowRanks(as.matrix(expr[idx, ]), ties.method = "average")
    re_c <- re - rowMeans(re)
    cors[idx] <- (re_c %*% ri_c) / (sqrt(rowSums(re_c^2)) * denom_i)
  }

  names(cors) <- rownames(expr)
  data.frame(cors)
}


#' Function wrapper for calculating index using general calculate_index function on deseq2 object
#'
#' @param dds A deseq2 dataset object already created
#' @param index_df Dataframe with columns including gene names, valence, and directionality
#' @param gene_column Name of the column in the dataframe that contains the gene names for indexing
#' @param direction_column Dataframe with columns including gene names, valence, and directionality
#' @param use_vst Conditional to use variance stabilizing transformation data or not. If not, it will default to calculating index on the raw gene counts
#' @param column_name What to name the output metadata column that is contained within the seurat object
#'
#' @return A deseq2 dataset obj that was the input object + a metadata column containing index values accessible by "column_name" argument in metadata
#' @export



calculate_index_deseq <- function(dds, index_df, gene_column = 'gene', direction_column = 'direction', use_vst = TRUE, column_name = "developmental_index") {
  if (use_vst) {
    mat <- vst_matrix(dds)
  } else {
    mat <- DESeq2::counts(dds, normalized = TRUE)
  }

  scores <- calculate_index(mat, index_df, gene_column = gene_column, direction_column = direction_column)
  dds[[column_name]] <- scores$index
  return(dds)
}


#' Scale expression of each gene to 0-1 range across samples
#'
#' @param mat A genes x samples expression matrix
#' @return A matrix with each gene min-max scaled across samples
#' @keywords internal

scale_expression <- function(mat) {
  scaled <- t(apply(mat, 1, function(x) {
    rng <- max(x) - min(x)
    if (rng == 0) return(rep(0, length(x)))
    (x - min(x)) / rng
  }))
  # apply() can drop sample names (e.g. when the first gene is constant)
  dimnames(scaled) <- dimnames(mat)
  scaled
}


#' Remove unexpressed or NA genes from a matrix
#'
#' @param mat A genes x samples expression matrix
#' @return The matrix with NA-containing and zero-sum rows removed
#' @keywords internal

drop_unexpressed_genes <- function(mat) {
  mat <- mat[stats::complete.cases(mat), , drop = FALSE]
  mat <- mat[rowSums(mat) > 0, , drop = FALSE]
  mat
}


#' Create a new expression index from a gene expression matrix
#'
#' Picks the genes that separate two sample groups and returns an index data frame
#' compatible with \code{calculate_index()}. Expression is min-max scaled per gene
#' first, so all genes carry equal weight. Four ways of choosing genes are offered
#' through \code{method}:
#'
#' \describe{
#'   \item{\code{"ttest"} (default)}{Two-sample t-test (equal variances) per gene,
#'     kept if \code{p < p_threshold}. No multiple-testing correction, matching the
#'     original Python pipeline.}
#'   \item{\code{"ttest_fdr"}}{The same t-test, with Benjamini-Hochberg FDR correction
#'     across all tested genes; kept if the adjusted p is below \code{p_threshold}.
#'     The statistically safer choice, but with few samples it can keep very few genes.}
#'   \item{\code{"wilcox"}}{Wilcoxon rank-sum test per gene (normal approximation with
#'     tie and continuity correction, as \code{wilcox.test(exact = FALSE)}), with
#'     Benjamini-Hochberg FDR correction; kept if the adjusted p is below
#'     \code{p_threshold}. Makes no normality assumption, so it suits zero-heavy
#'     single-cell data, and is computed for all genes at once, so it is fast.}
#'   \item{\code{"boruta"}}{Boruta all-relevant feature selection (random forests
#'     against shuffled "shadow" copies of each gene). Genes the algorithm confirms
#'     are kept; tentative ones are dropped. Needs the \pkg{Boruta} package.}
#'   \item{\code{"splsda"}}{Sparse PLS discriminant analysis with one component;
#'     the \code{n_features} genes with the largest loadings are kept. Needs the
#'     \pkg{mixOmics} package.}
#'   \item{\code{"elasticnet"}}{Penalized logistic regression with cross-validated
#'     lambda; genes with non-zero coefficients are kept. Needs the \pkg{glmnet} package.}
#' }
#'
#' Whichever method picks the genes, each gene's direction comes from its log2 fold
#' change (group2 / group1) on the scaled data, so \code{"UP"} always means higher in
#' group2. Genes whose scaled mean is 0 in either group have no defined fold change
#' and are left out before selection, for every method.
#'
#' @param mat A genes x samples expression matrix (pre-normalized: TPM, FPKM, VST, etc.)
#' @param group1 Character vector of column names representing the low/early state
#' @param group2 Character vector of column names representing the high/late state
#' @param method How to choose genes: \code{"ttest"} (default), \code{"ttest_fdr"},
#'   \code{"wilcox"}, \code{"boruta"},
#'   \code{"splsda"} or \code{"elasticnet"}
#' @param p_threshold \code{"ttest"}, \code{"ttest_fdr"} and \code{"wilcox"} only: cutoff
#'   for the p (or FDR-adjusted p) value. Default is 0.05
#' @param n_features \code{"splsda"} only: number of genes to keep. Default is 50
#' @param alpha \code{"elasticnet"} only: mix between ridge (0) and lasso (1). Default is 0.5
#' @param lambda \code{"elasticnet"} only: \code{"lambda.min"} (default) or
#'   \code{"lambda.1se"} (sparser)
#' @param nfolds \code{"elasticnet"} only: cross-validation folds, capped at the number
#'   of samples. Default is 10
#' @param max_runs \code{"boruta"} only: maximum number of random forest runs. Default is 100
#' @param seed Optional random seed, for reproducible \code{"boruta"} and
#'   \code{"elasticnet"} results. Note that this sets the global seed
#' @param gene_column Name for the gene column in the output data frame. Default is \code{"gene"}
#' @param direction_column Name for the direction column in the output data frame. Default is \code{"direction"}
#' @param valence_column Name for the valence (log2FC) column in the output data frame. Default is \code{"valence"}
#'
#' @return A data frame with columns \code{gene}, \code{direction} (\code{"UP"} or \code{"DOWN"}),
#'   and \code{valence} (log2 fold change), sorted descending by valence. This output is
#'   directly compatible with \code{calculate_index()} and the rest of the pipeline.
#' @export
#'

create_index <- function(mat, group1, group2,
                         method = c("ttest", "ttest_fdr", "wilcox", "boruta", "splsda", "elasticnet"),
                         p_threshold = 0.05, n_features = 50,
                         alpha = 0.5, lambda = c("lambda.min", "lambda.1se"), nfolds = 10,
                         max_runs = 100, seed = NULL,
                         gene_column = "gene", direction_column = "direction",
                         valence_column = "valence") {

  if (identical(method, "deseq2")) {
    stop("method = 'deseq2' needs raw counts in a DESeqDataSet; use create_index_deseq().")
  }
  method <- match.arg(method)
  lambda <- match.arg(lambda)
  if (!is.null(seed)) set.seed(seed)

  mat <- drop_unexpressed_genes(mat)
  mat <- scale_expression(mat)

  g1_mat <- mat[, group1, drop = FALSE]
  g2_mat <- mat[, group2, drop = FALSE]

  mean_g1 <- rowMeans(g1_mat)
  mean_g2 <- rowMeans(g2_mat)
  log2fc  <- ifelse(mean_g1 == 0 | mean_g2 == 0, NA, log2(mean_g2 / mean_g1))

  # genes with a defined, non-zero fold change are the candidates for every method
  candidates <- rownames(mat)[!is.na(log2fc) & log2fc != 0]

  if (method == "wilcox") {
    selected <- select_genes_wilcox(mat[candidates, c(group1, group2), drop = FALSE],
                                    length(group1), p_threshold)
  } else if (method %in% c("ttest", "ttest_fdr")) {
    selected <- select_genes_ttest(g1_mat[candidates, , drop = FALSE],
                                   g2_mat[candidates, , drop = FALSE], p_threshold,
                                   p_adjust = if (method == "ttest_fdr") "BH" else "none")
  } else {
    # the model-based methods want samples x genes and a two-level outcome
    x <- t(mat[candidates, c(group1, group2), drop = FALSE])
    y <- factor(rep(c("group1", "group2"), c(length(group1), length(group2))))

    selected <- switch(method,
      boruta     = select_genes_boruta(x, y, max_runs),
      splsda     = select_genes_splsda(x, y, n_features),
      elasticnet = select_genes_elasticnet(x, y, alpha, lambda, nfolds)
    )
  }

  format_index(selected, log2fc[selected], method,
               gene_column, direction_column, valence_column)
}


#' Build the index data frame returned by the create_index functions
#'
#' @param genes Selected gene names
#' @param log2fc Log2 fold change (group2 / group1) of each selected gene
#' @param method Name of the selection method, for the warning when nothing is selected
#' @param gene_column,direction_column,valence_column Output column names
#' @return Data frame of gene, direction and valence, sorted descending by valence
#' @keywords internal

format_index <- function(genes, log2fc, method, gene_column = "gene",
                         direction_column = "direction", valence_column = "valence") {
  result <- data.frame(
    gene      = genes,
    direction = ifelse(log2fc > 0, "UP", "DOWN"),
    valence   = unname(log2fc),
    stringsAsFactors = FALSE
  )

  names(result)[names(result) == "gene"]      <- gene_column
  names(result)[names(result) == "direction"] <- direction_column
  names(result)[names(result) == "valence"]   <- valence_column

  result <- result[order(result[[valence_column]], decreasing = TRUE), ]
  rownames(result) <- NULL

  if (nrow(result) == 0) {
    warning(sprintf("No genes were selected by method '%s'.", method))
  }

  result
}


#' Stop with an install hint if a suggested package is missing
#'
#' @param pkg Package name
#' @param method The create_index() method that needs it
#' @keywords internal

require_package <- function(pkg, method) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("method = '%s' needs the '%s' package. Install it with %s.", method, pkg,
                 if (pkg == "mixOmics") "BiocManager::install(\"mixOmics\")"
                 else sprintf("install.packages(\"%s\")", pkg)))
  }
}


#' Gene selection by per-gene two-sample t-test
#'
#' @param g1_mat,g2_mat Genes x samples matrices for each group
#' @param p_threshold Significance cutoff
#' @param p_adjust Multiple-testing correction passed to \code{stats::p.adjust()}
#' @return Names of the genes with (adjusted) p below the cutoff
#' @keywords internal

select_genes_ttest <- function(g1_mat, g2_mat, p_threshold, p_adjust = "none") {
  pvals <- vapply(seq_len(nrow(g1_mat)), function(i) {
    stats::t.test(g1_mat[i, ], g2_mat[i, ], var.equal = TRUE)$p.value
  }, numeric(1))
  pvals <- stats::p.adjust(pvals, method = p_adjust)
  rownames(g1_mat)[pvals < p_threshold]
}


#' Gene selection by Wilcoxon rank-sum test with BH correction, for all genes at once
#'
#' Matches \code{stats::wilcox.test(exact = FALSE, correct = TRUE)}. The variance uses
#' the midranks directly, which is the same tie-corrected variance R uses.
#'
#' @param mat Genes x samples matrix with the \code{n1} group1 samples first
#' @param n1 Number of group1 samples
#' @param p_threshold Cutoff for the BH-adjusted p value
#' @return Names of the genes with adjusted p below the cutoff
#' @keywords internal

select_genes_wilcox <- function(mat, n1, p_threshold) {
  n  <- ncol(mat)
  n2 <- n - n1

  ranks <- matrixStats::rowRanks(mat, ties.method = "average")
  w     <- rowSums(ranks[, seq_len(n1), drop = FALSE]) - n1 * (n1 + 1) / 2
  dev   <- w - n1 * n2 / 2

  # permutation variance of the rank sum given the observed (mid)ranks
  sigma <- sqrt(n1 * n2 / (n * (n - 1)) * rowSums(ranks^2) - n1 * n2 * (n + 1)^2 / (4 * (n - 1)))
  z     <- (dev - sign(dev) * 0.5) / sigma
  pvals <- 2 * stats::pnorm(-abs(z))

  padj <- stats::p.adjust(pvals, method = "BH")
  rownames(mat)[!is.na(padj) & padj < p_threshold]
}


#' Gene selection by Boruta
#'
#' @param x Samples x genes matrix
#' @param y Two-level factor of sample groups
#' @param max_runs Maximum number of random forest runs
#' @return Names of the genes Boruta confirms as relevant
#' @keywords internal

select_genes_boruta <- function(x, y, max_runs) {
  require_package("Boruta", "boruta")

  # Boruta passes the data through data.frame(), which rewrites gene names such as
  # "HLA-A" or "1700001C19Rik"; use plain placeholders and map back afterwards
  genes <- colnames(x)
  colnames(x) <- paste0("g", seq_along(genes))

  # with few samples, genes the forest never splits on get NaN importance; Boruta
  # treats them as unimportant (0) and warns on every run, so silence that warning
  fit <- withCallingHandlers(
    Boruta::Boruta(x = as.data.frame(x), y = y, maxRuns = max_runs, doTrace = 0),
    warning = function(w) {
      if (grepl("getImp result contains NA", conditionMessage(w))) invokeRestart("muffleWarning")
    }
  )
  confirmed <- Boruta::getSelectedAttributes(fit, withTentative = FALSE)

  genes[match(confirmed, colnames(x))]
}


#' Gene selection by sparse PLS-DA
#'
#' @param x Samples x genes matrix
#' @param y Two-level factor of sample groups
#' @param n_features Number of genes to keep
#' @return Names of the genes selected on the first component
#' @keywords internal

select_genes_splsda <- function(x, y, n_features) {
  require_package("mixOmics", "splsda")

  fit <- mixOmics::splsda(X = x, Y = y, ncomp = 1, keepX = min(n_features, ncol(x)))
  mixOmics::selectVar(fit, comp = 1)$name
}


#' Gene selection by elastic net logistic regression
#'
#' @param x Samples x genes matrix
#' @param y Two-level factor of sample groups
#' @param alpha Elastic net mixing parameter
#' @param lambda Which cross-validated lambda to use: "lambda.min" or "lambda.1se"
#' @param nfolds Number of cross-validation folds
#' @return Names of the genes with non-zero coefficients
#' @keywords internal

select_genes_elasticnet <- function(x, y, alpha, lambda, nfolds) {
  require_package("glmnet", "elasticnet")

  nfolds <- min(nfolds, nrow(x))
  if (nfolds < 3) stop("method = 'elasticnet' needs at least 3 samples.")

  fit <- glmnet::cv.glmnet(x, y, family = "binomial", alpha = alpha, nfolds = nfolds,
                           grouped = nrow(x) / nfolds >= 3)
  coefs <- as.matrix(stats::coef(fit, s = lambda))

  selected <- rownames(coefs)[coefs[, 1] != 0]
  setdiff(selected, "(Intercept)")
}


#' Create a new expression index from a Seurat object
#'
#' Picks the cells in two groups from a metadata column and derives an index from
#' them. The result can be passed straight to \code{calculate_index_seurat()} or
#' \code{calculate_index_deseq()} to score any dataset.
#'
#' \strong{Per cell} (default, \code{sample_by = NULL}): each cell is a sample, and
#' its \code{layer} expression goes to \code{create_index()}. Cells from the same animal
#' are not independent, so p values come out far too small and even tiny differences
#' look significant. The selected cells are also converted to a dense matrix, so
#' consider subsetting or downsampling large objects first.
#'
#' \strong{Pseudobulk} (\code{sample_by} set): raw counts are summed per biological
#' sample (e.g. animal) within each group, giving one profile per sample and group.
#' These go into a DESeqDataSet and on to \code{create_index_deseq()}, so every
#' method there is available, and \code{method = "deseq2"} is the standard,
#' statistically sound single-cell differential expression test. Each group needs
#' at least 2 samples. This uses the \code{"counts"} layer; with Seurat v5 split
#' layers, run \code{JoinLayers()} first.
#'
#' @param seurat_obj A Seurat object
#' @param group_by Name of the metadata column that holds the group labels (e.g. \code{"age"})
#' @param group1 Value(s) of \code{group_by} for the low/early state (e.g. \code{"P5"})
#' @param group2 Value(s) of \code{group_by} for the high/late state (e.g. \code{"Adult"})
#' @param method How to choose genes; see \code{create_index()}. \code{"deseq2"} is also
#'   accepted when \code{sample_by} is set. Default is \code{"ttest"}
#' @param sample_by Optional metadata column naming the biological sample of each cell
#'   (e.g. \code{"mouse_id"}). If set, cells are aggregated to pseudobulk first
#' @param covariates Pseudobulk only: metadata columns to adjust for with
#'   \code{method = "deseq2"} (e.g. \code{"sex"}). Each must have one value per sample
#' @param min_cells Pseudobulk only: samples with fewer cells than this in a group are
#'   dropped, with a warning. Default is 10
#' @param assay Assay to use. Default \code{NULL} uses the object's default assay
#' @param layer Per cell only: layer of the assay to use. Default is \code{"data"} (log-normalized)
#' @param p_threshold Cutoff for the p value (\code{"ttest"}) or adjusted p value
#'   (\code{"ttest_fdr"}, \code{"wilcox"}, \code{"deseq2"}). Default is 0.05
#' @param ... Further arguments passed to \code{create_index()} or, for pseudobulk,
#'   \code{create_index_deseq()}, such as \code{n_features}, \code{alpha},
#'   \code{lfc_threshold}, \code{use_vst} or \code{seed}
#'
#' @return An index data frame with columns \code{gene}, \code{direction} and \code{valence};
#'   see \code{create_index()}
#' @export
#'
#' @examples
#' \dontrun{
#' my_index <- create_index_seurat(sobj, group_by = "age", group1 = "P5", group2 = "Adult")
#' sobj <- calculate_index_seurat(sobj, my_index, column_name = "my_index")
#'
#' # pseudobulk per mouse, then DESeq2
#' my_index <- create_index_seurat(sobj, "age", "P5", "Adult",
#'                                 method = "deseq2", sample_by = "mouse_id")
#' }

create_index_seurat <- function(seurat_obj, group_by, group1, group2, method = "ttest",
                                sample_by = NULL, covariates = NULL, min_cells = 10,
                                assay = NULL, layer = "data", p_threshold = 0.05, ...) {
  groups <- resolve_groups(seurat_obj@meta.data, group_by, group1, group2)

  if (!is.null(sample_by)) {
    dds <- pseudobulk_dds(seurat_obj, groups, sample_by, covariates, min_cells, assay)
    return(create_index_deseq(dds, "expressionIndex_group", "group1", "group2",
                              method = method, p_threshold = p_threshold,
                              covariates = covariates, ...))
  }

  if (method == "deseq2") {
    stop("method = 'deseq2' on a Seurat object needs sample_by, to aggregate cells to ",
         "pseudobulk samples first (e.g. sample_by = \"mouse_id\").")
  }
  if (!is.null(covariates)) {
    stop("covariates are only used for pseudobulk; set sample_by as well.")
  }

  mat <- Seurat::GetAssayData(seurat_obj, assay = assay, layer = layer)
  mat <- as.matrix(mat[, c(groups$group1, groups$group2), drop = FALSE])

  create_index(mat, groups$group1, groups$group2, method = method,
               p_threshold = p_threshold, ...)
}


#' Aggregate a Seurat object's counts to a pseudobulk DESeqDataSet
#'
#' Sums raw counts per \code{sample_by} value within each group. The result has
#' one column per sample and group, a \code{expressionIndex_group} colData column
#' (\code{"group1"} / \code{"group2"}), the sample, the covariates and the cell count.
#'
#' @param seurat_obj A Seurat object
#' @param groups List of cell names in \code{group1} and \code{group2}, from \code{resolve_groups()}
#' @param sample_by Metadata column naming each cell's biological sample
#' @param covariates Metadata columns to carry over; each must be constant within a sample and group
#' @param min_cells Drop sample/group combinations with fewer cells than this
#' @param assay Assay to use, \code{NULL} for the default assay
#' @return A DESeqDataSet of pseudobulk counts with design \code{~ 1}
#' @keywords internal

pseudobulk_dds <- function(seurat_obj, groups, sample_by, covariates, min_cells, assay) {
  meta <- seurat_obj@meta.data
  missing_cols <- setdiff(c(sample_by, covariates), colnames(meta))
  if (length(missing_cols) > 0) {
    stop("Column(s) not found in the Seurat metadata: ", paste(missing_cols, collapse = ", "))
  }

  cells <- c(groups$group1, groups$group2)
  meta  <- meta[cells, , drop = FALSE]
  if (anyNA(meta[[sample_by]])) stop(sprintf("Some selected cells have no '%s' value.", sample_by))

  group <- ifelse(cells %in% groups$group1, "group1", "group2")
  unit  <- paste(meta[[sample_by]], group, sep = "_")

  # drop sample/group combinations with too few cells
  n_cells <- table(unit)
  small   <- names(n_cells)[n_cells < min_cells]
  if (length(small) > 0) {
    warning(sprintf("Dropping %d sample(s) with fewer than %d cells: %s",
                    length(small), min_cells, paste(small, collapse = ", ")))
  }
  keep <- !unit %in% small
  cells <- cells[keep]; meta <- meta[keep, , drop = FALSE]
  group <- group[keep]; unit <- unit[keep]

  # sum counts per unit with a sparse cells x units indicator matrix
  unit_f    <- factor(unit)
  indicator <- Matrix::sparseMatrix(i = seq_along(unit_f), j = as.integer(unit_f), x = 1,
                                    dims = c(length(unit_f), nlevels(unit_f)),
                                    dimnames = list(cells, levels(unit_f)))
  counts <- Seurat::GetAssayData(seurat_obj, assay = assay, layer = "counts")[, cells, drop = FALSE]
  pb <- as.matrix(counts %*% indicator)
  storage.mode(pb) <- "integer"

  first <- match(levels(unit_f), unit)
  col_data <- data.frame(
    expressionIndex_group = factor(group[first], levels = c("group1", "group2")),
    sample  = meta[[sample_by]][first],
    n_cells = as.integer(table(unit_f)),
    row.names = levels(unit_f)
  )
  for (cov in covariates) {
    per_unit <- tapply(as.character(meta[[cov]]), unit_f, function(v) length(unique(v)))
    if (any(per_unit > 1)) {
      stop(sprintf("Covariate '%s' varies between cells of the same sample; it must be constant per sample.", cov))
    }
    col_data[[cov]] <- meta[[cov]][first]
  }

  DESeq2::DESeqDataSetFromMatrix(pb, col_data, design = ~ 1)
}


#' Create a new expression index from a DESeq2 dataset
#'
#' Picks the samples in two groups from a \code{colData} column and derives an
#' index from them. The result can be passed straight to \code{calculate_index_deseq()}
#' or \code{calculate_index_seurat()} to score any dataset.
#'
#' With \code{method = "deseq2"}, genes are chosen by DESeq2's own differential
#' expression test: a negative binomial GLM fitted to the raw counts of the two
#' groups, a Wald test of the group coefficient, and Benjamini-Hochberg adjusted
#' p-values. Genes with \code{padj < p_threshold} are kept, and \code{valence} is
#' DESeq2's log2 fold change (group2 / group1) rather than the fold change of
#' min-max scaled expression used by the other methods. DESeq2 is re-run on just
#' the two groups, so the object's own design and results are not used or changed.
#'
#' Any other \code{method} is passed to \code{create_index()}, on VST or normalized
#' expression as set by \code{use_vst}.
#'
#' @param dds A DESeqDataSet
#' @param group_by Name of the \code{colData} column that holds the group labels (e.g. \code{"condition"})
#' @param group1 Value(s) of \code{group_by} for the low/early state
#' @param group2 Value(s) of \code{group_by} for the high/late state
#' @param method \code{"deseq2"}, or any method of \code{create_index()}: \code{"ttest"}
#'   (default), \code{"ttest_fdr"}, \code{"wilcox"}, \code{"boruta"}, \code{"splsda"} or
#'   \code{"elasticnet"}
#' @param use_vst Not used by \code{"deseq2"}. Otherwise, if \code{TRUE} (default), use
#'   VST-transformed expression, as \code{calculate_index_deseq()} does; if \code{FALSE},
#'   use size-factor normalized counts
#' @param p_threshold Cutoff for the p value (\code{"ttest"}) or adjusted p value
#'   (\code{"ttest_fdr"}, \code{"wilcox"}, \code{"deseq2"}). Default is 0.05
#' @param lfc_threshold \code{"deseq2"} only: test whether the absolute log2 fold change is
#'   greater than this value, rather than different from 0 (DESeq2's \code{lfcThreshold}).
#'   Default is 0
#' @param covariates \code{"deseq2"} only: optional \code{colData} column names to adjust
#'   for, such as \code{"batch"} or \code{"sex"}. They are added to the design before the group
#' @param ... Further arguments passed to \code{create_index()}, such as
#'   \code{n_features}, \code{alpha}, \code{seed} or \code{gene_column}
#'
#' @return An index data frame with columns \code{gene}, \code{direction} and \code{valence};
#'   see \code{create_index()}
#' @export
#'
#' @examples
#' \dontrun{
#' my_index <- create_index_deseq(dds, group_by = "condition", group1 = "control", group2 = "LPS")
#' dds <- calculate_index_deseq(dds, my_index, column_name = "my_index")
#'
#' # DESeq2's negative binomial test, adjusting for batch
#' my_index <- create_index_deseq(dds, "condition", "control", "LPS",
#'                                method = "deseq2", covariates = "batch")
#' }

create_index_deseq <- function(dds, group_by, group1, group2, method = "ttest",
                               use_vst = TRUE, p_threshold = 0.05, lfc_threshold = 0,
                               covariates = NULL, ...) {
  meta <- as.data.frame(SummarizedExperiment::colData(dds))
  rownames(meta) <- colnames(dds)
  groups <- resolve_groups(meta, group_by, group1, group2)

  if (method == "deseq2") {
    return(select_genes_deseq2(dds, groups, p_threshold, lfc_threshold, covariates, ...))
  }

  if (use_vst) {
    mat <- vst_matrix(dds)
  } else {
    mat <- DESeq2::counts(dds, normalized = TRUE)
  }

  create_index(mat, groups$group1, groups$group2, method = method,
               p_threshold = p_threshold, ...)
}


#' VST-transformed expression matrix of a DESeqDataSet
#'
#' Uses \code{DESeq2::vst()}, which needs at least 1000 genes; smaller datasets
#' (e.g. targeted panels) fall back to the slower, equivalent
#' \code{DESeq2::varianceStabilizingTransformation()}.
#'
#' @param dds A DESeqDataSet
#' @return Genes x samples matrix of VST values
#' @keywords internal

vst_matrix <- function(dds) {
  if (nrow(dds) >= 1000) {
    vsd <- DESeq2::vst(dds, blind = FALSE)
  } else {
    vsd <- DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
  }
  SummarizedExperiment::assay(vsd)
}


#' Gene selection and index building with DESeq2's negative binomial Wald test
#'
#' @param dds A DESeqDataSet with raw counts
#' @param groups List of sample names in \code{group1} and \code{group2}, from \code{resolve_groups()}
#' @param p_threshold Cutoff for the BH-adjusted p value
#' @param lfc_threshold Passed to \code{DESeq2::results()} as \code{lfcThreshold}
#' @param covariates Optional colData columns to add to the design
#' @param gene_column,direction_column,valence_column Output column names
#' @return An index data frame; see \code{create_index()}
#' @keywords internal

select_genes_deseq2 <- function(dds, groups, p_threshold, lfc_threshold, covariates,
                                gene_column = "gene", direction_column = "direction",
                                valence_column = "valence") {
  group_col <- "expressionIndex_group"

  dds <- dds[, c(groups$group1, groups$group2)]
  dds[[group_col]] <- factor(ifelse(colnames(dds) %in% groups$group1, "group1", "group2"),
                             levels = c("group1", "group2"))

  missing_cov <- setdiff(covariates, colnames(SummarizedExperiment::colData(dds)))
  if (length(missing_cov) > 0) {
    stop("Covariate column(s) not found in colData: ", paste(missing_cov, collapse = ", "))
  }
  for (cov in covariates) {
    # drop levels absent from the two groups, so the design stays full rank
    if (is.character(dds[[cov]]) || is.factor(dds[[cov]])) dds[[cov]] <- droplevels(factor(dds[[cov]]))
  }

  DESeq2::design(dds) <- stats::as.formula(paste("~", paste(c(covariates, group_col), collapse = " + ")))
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  res <- DESeq2::results(dds, contrast = c(group_col, "group2", "group1"),
                         lfcThreshold = lfc_threshold, alpha = p_threshold)

  # padj is NA for genes DESeq2 filters out (all zero, outliers, low counts)
  keep <- !is.na(res$padj) & res$padj < p_threshold

  format_index(rownames(res)[keep], res$log2FoldChange[keep], "deseq2",
               gene_column, direction_column, valence_column)
}


#' Function for calculating TPM on any gene matrix
#'
#' @param counts_mat Matrix of gene counts
#' @param length_vector Labelled character vector containing gene names and their lengths
#' @param log Whether to log transform the output or not (I usually don't)
#'
#' @return A matrix of TPM values
#' @export
#'

calculate_tpm.matrix <- function(counts_mat, length_vector, log = FALSE) {

  if (is.null(names(length_vector))) {
    stop("length_vector must be named by gene IDs.")
  }

  gene_lengths <- length_vector[rownames(counts_mat)]

  if (any(is.na(gene_lengths))) {
    warning(paste("Removing", sum(is.na(gene_lengths)), "genes out of" , length(gene_lengths)," with missing lengths."))
    keep <- !is.na(gene_lengths)
    counts_mat <- counts_mat[keep, , drop = FALSE]
    gene_lengths <- gene_lengths[keep]
  }

  if (any(gene_lengths <= 0)) {
    stop("Gene lengths must be positive.")
  }

  gene_lengths_kb <- gene_lengths / 1000

  # RPK
  rpk <- counts_mat / gene_lengths_kb
  # Per-sample scaling
  scaling_factors <- colSums(rpk)
  tpm <- sweep(rpk, 2, scaling_factors, "/") * 1e6

  if (log == TRUE) {
    tpm <- log2(tpm + 1)
  }

  return(tpm)
}

#' Function for calculating TPM on any gene matrix
#'
#' @param object DESeq2 object
#' @param length_vector Labelled character vector containing gene names and their lengths
#' @param assay_name What to name the resulting assay that is saved in the deseq2 object
#' @param log Whether to log transform the output or not (I usually don't)
#' @param add_to_object Conditional for adding to object. You should almost always do it
#'
#' @return A matrix of TPM values
#' @export
#'

calculate_tpm.DESeqDataSet <- function(object, length_vector, assay_name = "TPM", log = FALSE, add_to_object = TRUE) {

  counts_mat <- DESeq2::counts(object, normalized = FALSE)

  tpm <- calculate_tpm.matrix(counts_mat, length_vector = length_vector, log = log)

  if (add_to_object) {
    SummarizedExperiment::assay(object, assay_name) <- tpm
    return(object)
  } else {
    return(tpm)
  }
}
