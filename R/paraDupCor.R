#' Run Parallel Pooled duplicateCorrelation
#'
#' Compute a pooled approximation to \code{limma::duplicateCorrelation()} by
#' splitting a feature matrix into chunks, running one duplicate-correlation fit
#' per chunk in parallel, and pooling the returned \code{atanh.correlations}
#' back into a single consensus correlation.
#'
#' @param tag Output label stored in the returned table.
#' @param matrix Numeric matrix with features in rows and samples in columns.
#' @param data Metadata aligned to the columns of \code{matrix}.
#' @param formula Model formula passed to \code{model.matrix()}.
#' @param block_col Name of the blocking variable in \code{data}. Defaults to
#'   \code{"subject_id"}.
#' @param chunk_n_cpg Number of CpGs per chunk, \code{NULL}, or \code{"all"}.
#'   If \code{NULL}, a default chunk size of 5\% of all rows is used, bounded to
#'   the interval 1,000 to 50,000. If \code{"all"}, all rows are used once and
#'   divided across chunks for parallel processing.
#' @param n_chunks Number of chunks/workers. If \code{NULL}, the function first
#'   looks for a previous \code{dupCorWorkers()} result stored in the current R
#'   session. If none is found, \code{dupCorWorkers()} is run automatically and
#'   its safe worker estimate is used.
#' @param seed Random seed used when sampling subsets of CpGs.
#' @param trim Trimming proportion used when averaging pooled
#'   \code{atanh.correlations}. Passed to \code{mean(..., trim = trim)}.
#'
#' @return A \code{data.table} with the pooled consensus correlation, total
#'   number of CpGs used, elapsed time, and simple RAM estimates.
#'
#' @details
#' With numeric \code{chunk_n_cpg}, the function samples
#' \code{chunk_n_cpg * n_chunks} CpGs in total and splits them into equal-sized
#' chunks. With \code{chunk_n_cpg = "all"}, all CpGs are used once and divided
#' across \code{n_chunks} parallel chunks.
#'
#' On Windows, parallel processing uses PSOCK clusters via
#' \code{parallel::makeCluster()}. On Linux and macOS, forked parallelism via
#' \code{parallel::mclapply()} is used.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' dupCorWorkers(matrix = mval, chunk_n_cpg = 20000L)
#'
#' paraDupCor(
#'   tag = "GLOBAL_pool",
#'   matrix = mval,
#'   data = meta,
#'   formula = ~ 1,
#'   block_col = "subject_id",
#'   chunk_n_cpg = 20000L
#' )
#'
#' paraDupCor(
#'   tag = "GLOBAL_pool_full",
#'   matrix = mval,
#'   data = meta,
#'   formula = ~ 1,
#'   block_col = "subject_id",
#'   chunk_n_cpg = "all",
#'   n_chunks = 8L
#' )
#' }



paraDupCor <- function(tag, matrix, data, formula, block_col = "subject_id", chunk_n_cpg = NULL, n_chunks = NULL, seed = 1L, trim = 0.15) {
  # Check required packages up front so the function fails clearly if they are missing.
  if (!require(data.table, quietly = TRUE)) stop("Package 'data.table' is required.")
  if (!require(limma, quietly = TRUE)) stop("Package 'limma' is required.")
  if (!require(parallel, quietly = TRUE)) stop("Package 'parallel' is required.")

  # If the user does not provide a chunk size, choose a conservative default:
  # 5% of all features, but never below 1,000 and never above 50,000.
  if (is.null(chunk_n_cpg)) {
    chunk_n_cpg <- max(1000L, min(50000L, floor(0.05 * nrow(matrix))))
  }
  
  # Allow two modes:
  # 1) numeric chunk_n_cpg = sample chunk_n_cpg * n_chunks CpGs in total
  # 2) chunk_n_cpg = "all" = split the full matrix into n_chunks parallel parts
  use_all_cpg <- is.character(chunk_n_cpg) && tolower(chunk_n_cpg) == "all"
  if (!use_all_cpg) {
    chunk_n_cpg <- as.integer(chunk_n_cpg)
    if (is.na(chunk_n_cpg) || chunk_n_cpg < 1L) stop("chunk_n_cpg must be a positive integer or 'all'.")
  }

  # If the user does not specify n_chunks, try to reuse the most recent worker
  # estimate from dupCorWorkers(). If none exists, compute a safe fallback now.
  if (is.null(n_chunks)) {
    worker_info <- getOption("paralimma.dupCorWorkers")

    if (is.null(worker_info) || !"workers_aggressive" %in% names(worker_info)) {
      worker_info <- dupCorWorkers(matrix, chunk_n_cpg = if (use_all_cpg) "all" else chunk_n_cpg)
      n_chunks <- max(1L, as.integer(worker_info$workers_safe[1]))
      message("No previous worker estimate found; using safe fallback of ", n_chunks, " chunks/workers.")
    } else {
      n_chunks <- max(1L, as.integer(worker_info$workers_aggressive[1]) - 1L)
    }
  } else {
    n_chunks <- as.integer(n_chunks)
  }

  # Identify all variables needed for the model and blocking structure.
  req <- unique(c(all.vars(formula), block_col))
  data <- as.data.frame(data)

  # Restrict to complete cases for the requested model variables and valid block IDs.
  complete_idx <- stats::complete.cases(data[, req, drop = FALSE]) & !is.na(data[[block_col]]) & data[[block_col]] != ""
  data <- droplevels(data[complete_idx, , drop = FALSE])
  matrix <- matrix[, complete_idx, drop = FALSE]

  # Extract block IDs and check that duplicateCorrelation is actually meaningful here.
  block_ids <- as.character(data[[block_col]])
  n_repeated_ids <- sum(table(block_ids) > 1L)
  if (n_repeated_ids == 0L) {
    return(data.table::data.table(test = tag, n = nrow(data), repeated_ids = 0L, rho = NA_real_, n_cpg = 0L, note = "no repeated IDs"))
  }

  # Build the design matrix that will be passed to limma.
  design <- stats::model.matrix(formula, data = data)

  # Create the pooled feature matrix to analyze:
  # - either the full matrix split into chunks
  # - or one random sampled subset split into equal-sized chunks
  if (use_all_cpg) {
    total_n_cpg <- nrow(matrix)
    m_pool <- matrix
    row_chunks <- split(seq_len(total_n_cpg), cut(seq_len(total_n_cpg), breaks = min(n_chunks, total_n_cpg), labels = FALSE))
    note_txt <- paste0("pooled all CpGs in ", length(row_chunks), " chunks")
  } else {
    total_n_cpg <- chunk_n_cpg * n_chunks
    if (nrow(matrix) < total_n_cpg) {
      stop("Requested ", total_n_cpg, " CpGs (chunk_n_cpg * n_chunks), but matrix only has ", nrow(matrix), " rows.")
    }

    set.seed(seed)
    idx_all <- sample(seq_len(nrow(matrix)), total_n_cpg, replace = FALSE)
    m_pool <- matrix[idx_all, , drop = FALSE]
    row_chunks <- split(seq_len(total_n_cpg), rep(seq_len(n_chunks), each = chunk_n_cpg))
    note_txt <- paste0("pooled ", n_chunks, "x", chunk_n_cpg)
  }

  # Report simple RAM estimates for the exported objects used by each worker.
  ram_per_worker_mb <- as.numeric(object.size(m_pool) + object.size(design) + object.size(block_ids)) / 1024^2
  ram_total_mb <- ram_per_worker_mb * length(row_chunks)

  started <- Sys.time()

  # Run one duplicateCorrelation per chunk.
  # Windows uses PSOCK clusters; Linux/macOS use forked parallelism via mclapply().
  if (.Platform$OS.type == "windows") {
    cl <- parallel::makeCluster(length(row_chunks))
    on.exit(parallel::stopCluster(cl), add = TRUE)

    parallel::clusterEvalQ(cl, library(limma))
    parallel::clusterExport(cl, c("m_pool", "design", "block_ids"), envir = environment())

    atanh_correlations <- unlist(parallel::parLapply(cl, row_chunks, function(chunk_idx) {
      limma::duplicateCorrelation(m_pool[chunk_idx, , drop = FALSE], design = design, block = block_ids)$atanh.correlations
    }), use.names = FALSE)
  } else {
    atanh_correlations <- unlist(parallel::mclapply(row_chunks, function(chunk_idx) {
      limma::duplicateCorrelation(m_pool[chunk_idx, , drop = FALSE], design = design, block = block_ids)$atanh.correlations
    }, mc.cores = length(row_chunks)), use.names = FALSE)
  }

  # Pool all chunk-level atanh correlations back into one final consensus rho.
  data.table::data.table(
    test = tag,
    n = nrow(data),
    repeated_ids = n_repeated_ids,
    rho = tanh(mean(atanh_correlations, trim = trim, na.rm = TRUE)),
    n_cpg = total_n_cpg,
    elapsed_sec = as.numeric(difftime(Sys.time(), started, units = "secs")),
    ram_per_worker_mb = ram_per_worker_mb,
    ram_total_mb = ram_total_mb,
    note = note_txt
  )
}
