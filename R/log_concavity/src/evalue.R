suppressMessages(library(logcondens))
suppressMessages(library(MASS))
suppressMessages(library(data.table))
suppressMessages(library(progress))
suppressMessages(library(tidyverse))
suppressMessages(library(ks))

.kde_proxy_evalue <- function(xs, d_proj, alpha = NULL) {
  # apply the RP procedure to a vector of e-values
  # Matrix of subsampled test statistics
  d <- ncol(xs)
  ts_mat <- matrix(NA, nrow = d_proj, ncol = 0)
  random_vectors <- list()
  # Repeatedly get test statistic on different projections
  for (proj in 1:d_proj) {
    # Get random vector for projection
    random_vector <- rnorm(n = d, mean = 0, sd = 1)
    # TODO: add option for making the random vector be sampled
    # from the nullspace of the sampled vectors
    random_vector <- random_vector / sqrt(sum(random_vector^2))
    random_vectors[[proj]] <- random_vector
    Y <- as.numeric(xs %*% random_vector)

    # Get KDE estimate on D_1.
    kde_D1 <- ks::kde(
      x = Y, eval.points = Y,
      h = hpi(x = Y), binned = FALSE
    )

    # Evaluate KDE on D_0
    eval_kde_D0 <- kde_D1$estimate

    # Get log-concave MLE on D_0
    log_concave_D0 <- logConDens(x = Y, smoothed = FALSE)

    # Evaluate log-concave MLE on D_0
    eval_log_concave_D0 <- evaluateLogConDens(
      xs = Y, res = log_concave_D0, which = 2
    )[, 3]

    # Store test stat for the projection
    ts_mat[proj] <-
      exp(sum(log(eval_kde_D0)) - sum(log(eval_log_concave_D0)))

    # Stop if test stat is NA
    stopifnot(!is.na(ts_mat[proj]))

    # Stop early if likelihood ratio already guarantees rejection
    if (!is.null(alpha) && sum(ts_mat, na.rm = TRUE) >= d_proj / alpha) {
      ts_mat[is.na(ts_mat)] <- 0
      break
    }
  }
  list(
    ts_mat = ts_mat,
    evalue = sum(ts_mat),
    random_vectors = random_vectors
  )
}
kde_rp_active_evalue <- function(xs, d_proj, B, alpha = NULL, c = 2) {
  # apply the RP procedure to a vector of e-values
  # Matrix of subsampled test statistics
  proxy_e_results <- .kde_proxy_evalue(xs, d_proj, alpha)
  query_p <- max(1 - 1 / (c * proxy_e_results$evalue), 0)
  query_e_value <- as.logical(rbinom(1, 1, query_p))
  if (query_e_value) {
    final_e_results <- kde_rp_evalue(xs, d_proj, B, alpha, proxy_e_results$random_vectors)
  } else {
    final_e_results <- NA
  }
  list(
    proxy = proxy_e_results,
    query_e = query_e_value,
    final = final_e_results,
    evalue = if (!query_e_value) proxy_e_results$evalue else (final_e_results$evalue / c)
  )
}



kde_rp_evalue <- function(xs, d_proj, B, alpha = NULL, random_vectors = NULL) {
  # apply the RP procedure to a vector of e-values
  # Matrix of subsampled test statistics
  n_obs <- nrow(xs)
  d <- ncol(xs)
  ts_mat <- matrix(NA, nrow = d_proj, ncol = B)

  # Repeatedly get test statistic on different projections
  for (proj in 1:d_proj) {
    # Get random vector for projection
    if (is.null(random_vectors) || proj > length(random_vectors)) {
      random_vector <- rnorm(n = d, mean = 0, sd = 1)
      random_vector <- random_vector / sqrt(sum(random_vector^2))
    } else {
      random_vector <- random_vectors[[proj]]
    }

    for (b in 1:B) {
      # Split Y into Y_0 and Y_1
      Y_0_indices <- sample(1:n_obs, size = n_obs / 2)

      Y_1_indices <- setdiff(1:n_obs, Y_0_indices)

      Y_0 <- matrix(xs[Y_0_indices, ], ncol = d)

      Y_1 <- matrix(xs[Y_1_indices, ], ncol = d)

      # Get projections of Y_0 and Y_1
      Y_0 <- as.numeric(Y_0 %*% random_vector)

      Y_1 <- as.numeric(Y_1 %*% random_vector)

      # Get KDE estimate on D_1.
      kde_D1 <- ks::kde(
        x = Y_1, eval.points = Y_0,
        h = hpi(x = Y_1), binned = FALSE
      )

      # Evaluate KDE on D_0
      eval_kde_D0 <- kde_D1$estimate

      # Get log-concave MLE on D_0
      log_concave_D0 <- logConDens(x = Y_0, smoothed = FALSE)

      # Evaluate log-concave MLE on D_0
      eval_log_concave_D0 <- evaluateLogConDens(
        xs = Y_0, res = log_concave_D0, which = 2
      )[, 3]

      # Store test stat for the projection
      ts_mat[proj, b] <-
        exp(sum(log(eval_kde_D0)) - sum(log(eval_log_concave_D0)))

      # Stop if test stat is NA
      stopifnot(!is.na(ts_mat[proj, b]))
    }

    # Stop early if likelihood ratio already guarantees rejection
    if (!is.null(alpha) && sum(ts_mat, na.rm = TRUE) >= d_proj * B / alpha) {
      ts_mat[is.na(ts_mat)] <- 0
      break
    }
  }
  list(
    evalue = sum(ts_mat)
  )
}
