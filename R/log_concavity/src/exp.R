suppressMessages(library(here))
suppressMessages(library(MASS))
suppressMessages(library(data.table))
source(here::here("R/log_concavity/src/evalue.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) {
  dir_path <- as.numeric(args[1])
  trial_start_idx <- as.numeric(args[2])
  trials <- as.numeric(args[3])
} else {
  dir_path <- "../results/lc"
  trial_start_idx <- 1
  trials <- 100
}
print(paste0("dir_path: ", dir_path, "\ntrial_start_idx: ", trial_start_idx, "\ntrials: ", trials))



gen_gmm_data <- function(n_obs, d, p, mu) {
  mu <- rep(mu * d^(-1 / 2), d)
  true_sample <- matrix(NA, nrow = n_obs, ncol = d)
  for (i in 1:n_obs) {
    mixture_comp <- rbinom(n = 1, size = 1, prob = p)
    if (mixture_comp == 0) {
      true_sample[i, ] <- mvrnorm(n = 1, mu = rep(0, d), Sigma = diag(d))
    } else if (mixture_comp == 1) {
      true_sample[i, ] <- mvrnorm(n = 1, mu = 0 - mu, Sigma = diag(d))
    }
  }
  true_sample
}

seed <- 322
# method settings
alpha <- 0.1
c <- 2
# B <- 100
# d_proj <- 100
# n <- 100
B <- 10
d_proj <- 10
n <- 50
# data settings
# trial_start_idx <- 1
# trials <- 100
ds <- c(1, 2, 3)
p <- 0.5
d_mu_norm_map <- list(
  c(c(0, 2), seq(4, 7, by = .5), c(8, 10)),
  c(c(0, 2), seq(4, 8, by = .5), c(10)),
  c(c(0, 2), seq(4, 8, by = .5), c(10)),
  c(c(0, 2), seq(4, 8, by = .5), c(10))
)
print(d_mu_norm_map)


pb <- progress_bar$new(
  format = "sim :current / :total [:bar] :eta",
  total = sum(sapply(d_mu_norm_map, length)) * trials * 2,
  clear = TRUE, show_after = 0
)

run_exp <- function(seed, d, mu, method) {
  set.seed(seed)
  xs <- gen_gmm_data(n, d, p, mu)
  if (method == "active_np_randproj") {
    start_time <- proc.time()[3]
    evalue_res <- kde_rp_active_evalue(xs, d_proj, B, alpha, c)
    end_time <- proc.time()[3]
    elapsed_time <- end_time - start_time
    active <- TRUE
  } else if (method == "np_randproj") {
    start_time <- proc.time()[3]
    evalue_res <- kde_rp_evalue(xs, d_proj, B, alpha)
    end_time <- proc.time()[3]
    elapsed_time <- end_time - start_time
    active <- FALSE
  }
  entry <- data.table(
    seed = seed,
    d = d,
    mu = mu,
    n = n,
    p = p,
    B = B,
    c = c,
    d_proj = d_proj,
    alpha = alpha,
    proxy_value = if (active) evalue_res$proxy$evalue else NA,
    query_final = if (active) evalue_res$query_e else NA,
    final_value = if (!active || !evalue_res$query_e) NA else evalue_res$final$evalue,
    evalue = evalue_res$evalue,
    active = active,
    method = method,
    time = elapsed_time
  )
  entry
}


# Check and create directory
if (!dir.exists(dir_path)) {
  dir.create(dir_path, recursive = TRUE)
  message("Directory created at: ", dir_path)
} else {
  message("Directory already exists at: ", dir_path)
}
for (trial_idx in trial_start_idx:(trial_start_idx + trials - 1)) {
  results <- list()
  seed <- trial_idx + seed
  for (d in ds) {
    mus <- d_mu_norm_map[[d]]
    for (mu in mus) {
      for (method in c("active_np_randproj", "np_randproj")) {
        entry <- run_exp(seed, d, mu, method)
        results <- append(results, list(entry))
        pb$tick()
      }
    }
  }
  fname <- paste0(dir_path, "/result_seed=", seed, ".csv")
  data_res <- rbindlist(lapply(results, as.data.table))
  fwrite(data_res, file = fname)
}
