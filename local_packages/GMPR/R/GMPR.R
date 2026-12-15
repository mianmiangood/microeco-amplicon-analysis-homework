# Pure-R implementation of the algorithm in lichen-lab/GMPR.
# The input layout and output follow the original exported GMPR() function:
# rows are samples for the wrapper used by microeco after transposition.

GMPR <- function(OTUmatrix, min_ct = 2, intersect_no = 4) {
  if (!(inherits(OTUmatrix, "data.frame") || inherits(OTUmatrix, "matrix"))) {
    stop('Unknown datatype of object "OTUmatrix".')
  }
  sample_name <- rownames(OTUmatrix)
  if (ncol(OTUmatrix) < nrow(OTUmatrix)) {
    warning("Sample size is larger than OTU number. Check if samples are arranged in columns.")
  }
  if (length(OTUmatrix[OTUmatrix < 1 & OTUmatrix > 0]) >=
      0.1 * ncol(OTUmatrix) * nrow(OTUmatrix)) {
    stop("More than 10% values are fractional, please check.")
  }

  comm <- matrix(as.integer(as.matrix(OTUmatrix)),
                 nrow = nrow(OTUmatrix), ncol = ncol(OTUmatrix))
  n <- nrow(comm)
  index <- comm >= min_ct
  log_sum <- numeric(n)
  n_pairs <- rep(1L, n)  # includes the self-pair ratio of 1

  if (n > 1L) {
    for (i in seq_len(n - 1L)) {
      for (j in seq.int(i + 1L, n)) {
        common <- which(index[i, ] & index[j, ])
        h <- length(common)
        if (h >= intersect_no) {
          ratio <- sort(comm[i, common] / comm[j, common])
          med <- if (h %% 2L == 1L) {
            ratio[(h + 1L) %/% 2L]
          } else {
            mean(ratio[c(h %/% 2L, h %/% 2L + 1L)])
          }
          log_sum[i] <- log_sum[i] + log(med)
          log_sum[j] <- log_sum[j] + log(1 / med)
          n_pairs[i] <- n_pairs[i] + 1L
          n_pairs[j] <- n_pairs[j] + 1L
        }
      }
    }
  }

  size_factor <- exp(log_sum / n_pairs)
  names(size_factor) <- sample_name
  size_factor[abs(size_factor - 1) < 1e-10] <- NA
  size_factor
}
