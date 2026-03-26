#' Estimate Worker Counts For Parallel duplicateCorrelation
#'
#' Estimate conservative and aggressive numbers of parallel workers for
#' \code{paraDupCor()} based on the size of the input matrix, the planned chunk
#' size, total system RAM, and available CPU threads.
#'
#' The result is printed, returned invisibly, and stored in the current R
#' session so that \code{paraDupCor()} can reuse it when \code{n_chunks} is not
#' set manually.
#'
#' @param matrix Numeric matrix with features in rows and samples in columns.
#' @param chunk_n_cpg Number of CpGs per chunk, \code{NULL}, or \code{"all"}.
#'   If \code{NULL}, a default chunk size of 5\% of all rows is used, bounded to
#'   the interval 1,000 to 50,000. If \code{"all"}, the estimate is based on the
#'   full matrix.
#'
#' @return Invisibly returns a \code{data.table} with total RAM, detected and
#'   usable cores, estimated matrix size, and safe/aggressive worker counts.
#'
#' @details
#' Worker counts are estimated using simple RAM heuristics and a CPU headroom
#' rule so that the machine remains usable during parallel execution. The
#' aggressive estimate is intended as the default recommendation for
#' \code{paraDupCor()}, while the safe estimate is a fallback.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' dupCorWorkers(matrix = mval, chunk_n_cpg = 20000L)
#' dupCorWorkers(matrix = mval, chunk_n_cpg = "all")
#' }


dupCorWorkers <- function(matrix, chunk_n_cpg = NULL) {
  # Check required packages up front so the function fails clearly if they are missing.
  if (!require(data.table, quietly = TRUE)) stop("Package 'data.table' is required.")
  if (!require(parallel, quietly = TRUE)) stop("Package 'parallel' is required.")

  # If the user does not specify a chunk size, choose a conservative default:
  # 5% of all features, but never below 1,000 and never above 50,000.
  if (is.null(chunk_n_cpg)) {
    chunk_n_cpg <- max(1000L, min(50000L, floor(0.05 * nrow(matrix))))
  }
  
  # Small helper to detect total physical RAM on the current machine.
  # Uses simple OS-specific system calls for Windows, Linux, and macOS.
  get_total_ram_gb <- function() {
    bytes <- switch(
      Sys.info()[["sysname"]],
      Windows = as.numeric(system2(
        "powershell",
        c("-NoProfile", "-Command", "(Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory"),
        stdout = TRUE
      )),
      Linux = {
        kb <- sub(".*:\\s*([0-9]+)\\s*kB", "\\1",
                  system2("sh", c("-c", "grep MemTotal /proc/meminfo"), stdout = TRUE))
        as.numeric(kb) * 1024
      },
      Darwin = as.numeric(system2("sysctl", c("-n", "hw.memsize"), stdout = TRUE)),
      NA_real_
    )
    bytes / 1024^3
  }

  # Allow two modes:
  # 1) numeric chunk_n_cpg = estimate workers for one chunk of that size
  # 2) chunk_n_cpg = "all" = estimate workers for splitting the full matrix
  use_all_cpg <- is.character(chunk_n_cpg) && tolower(chunk_n_cpg) == "all"
  if (!use_all_cpg) {
    chunk_n_cpg <- as.integer(chunk_n_cpg)
    if (is.na(chunk_n_cpg) || chunk_n_cpg < 1L) stop("chunk_n_cpg must be a positive integer or 'all'.")
  }

  # Estimate the size of the matrix object that would be sent to each worker.
  # For "all", this is the full matrix; otherwise it is just one planned chunk.
  n_rows_use <- if (use_all_cpg) nrow(matrix) else min(nrow(matrix), chunk_n_cpg)
  matrix_size_gb <- as.numeric(object.size(matrix[seq_len(n_rows_use), , drop = FALSE])) / 1024^3

  # Detect total RAM and total available logical cores on the machine.
  total_ram_gb <- get_total_ram_gb()
  detected_cores <- parallel::detectCores(logical = TRUE)

  # Reserve some CPU headroom so the machine remains usable while the job runs.
  reserved_cores <- max(2L, ceiling(0.2 * detected_cores))
  usable_cores <- max(1L, detected_cores - reserved_cores)

  # Compute 2 worker recommendations:
  # - safe: more cautious on RAM
  # - aggressive: allows more workers if the user wants speed
  workers_safe <- floor((0.65 * total_ram_gb) / (3.0 * matrix_size_gb) - 1)
  workers_aggressive <- floor((0.80 * total_ram_gb) / (2.0 * matrix_size_gb) - 1)

  # Cap both recommendations so they never exceed the usable CPU count.
  out <- data.table::data.table(
    total_ram_gb = total_ram_gb,
    detected_cores = detected_cores,
    reserved_cores = reserved_cores,
    usable_cores = usable_cores,
    matrix_size_gb = matrix_size_gb,
    workers_safe = max(1L, min(workers_safe, usable_cores)),
    workers_aggressive = max(1L, min(workers_aggressive, usable_cores)),
    note_safe = "65% RAM budget, 3x safety factor",
    note_aggressive = "80% RAM budget, 2x safety factor"
  )

  # Store the result in the current R session so paraDupCor() can reuse it
  # automatically if the user does not manually set n_chunks.
  options(paralimma.dupCorWorkers = out)

  # Print the worker table and show what paraDupCor() would use by default.
  print(out)
  cat("Unless manually changed, paraDupCor() will use",
      max(1L, out$workers_aggressive[1] - 1L),
      "workers.\n")

  # Return the table invisibly so it can still be assigned if the user wants.
  invisible(out)
}