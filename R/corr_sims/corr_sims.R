##############################################
# v2:
##############################################
library(dplyr)
library(ggplot2)
library(latex2exp)
library(glue)
library(tidyverse)
set.seed(58240)

source("../utils/twoStepHypothesisUtils.R")


save_folder <- "../data/corr_wider_proxy_sd1p5_mean0" # separate from the old unit-variance cache
create_dir(save_folder)
trials <- 200000 # independent statistic pairs per setting, matching Figure 2
rho <- c(0, 0.5, 1) # correlation between proxy and true Gaussian statistics
true_mu <- seq(0, 1, 0.25) # decreasing distribution of increasing signal for alternative true params
# proxy_mu_offsets <- seq(0, 1, 0.25) # distribution of proxy gaussian is biased by offset in mean
proxy_sd <- 1.5 # wider proxy gives a positive global null-density minimum
eta <- 1
proxy_mu_null_offset <- 0 # no fixed mean shift under the null
# affects which null distribution is selected for the proxy gaussian
generate_gaussian_pvalues <- function(samples, rho, proxy_mu, true_mu) {
  proxy_gaussian <- rnorm(samples, mean = 0, sd = 1)
  true_gaussian <- (rho * proxy_gaussian) + (sqrt(1 - rho^2) * rnorm(samples, mean = 0, sd = 1))

  res <- data.frame(
    proxy_pvalues = pnorm(proxy_sd * proxy_gaussian + proxy_mu, lower.tail = FALSE),
    true_pvalues = pnorm(true_gaussian + true_mu, lower.tail = FALSE)
  )
  res
}
make_gaussian_null_f <- function(mu, sd) {
  stopifnot(sd > 1)
  # Q = 1 - Phi(X), X ~ N(mu, sd^2).
  # Complete the square in log f to obtain the exact global minimum.
  res <- list()
  res$max_L <- exp(-mu^2 / (2 * (sd^2 - 1))) / sd
  res$fn <- function(q) {
    x <- qnorm(q, lower.tail = FALSE)
    exp(log(res$max_L) + (sd^2 - 1) / (2 * sd^2) *
          (x + mu / (sd^2 - 1))^2)
  }
  res
}
null_f <- make_gaussian_null_f(proxy_mu_null_offset, proxy_sd)
print(glue("max_L of {null_f$max_L}"))

density_sample <- function(proxy_pvalues, null_f, L) {
  sample_probs <- 1 - eta * L / null_f(proxy_pvalues)
  as.logical(rbinom(length(proxy_pvalues), 1, sample_probs))
}

density_active_pvalue <- function(proxy_pvalues, pvalues, sample_mask) {
  final_pvalues <- proxy_pvalues
  final_pvalues[sample_mask] <- pvalues[sample_mask]
  final_pvalues
}

run_trial <- function(rho, true_mu, overall_index) {
  # Generate Gaussian p-values based on current parameters
  r <- rho
  t_mu <- true_mu

  p_mu <- rho * true_mu

  pvalues_data <- generate_gaussian_pvalues(trials, r, p_mu, t_mu)
  proxy_pvalues <- pvalues_data$proxy_pvalues
  true_pvalues <- pvalues_data$true_pvalues

  proxy_c <- 0.5
  os_sample_mask <- one_step_sample(proxy_pvalues, c = proxy_c)
  os_pvalues <- one_step_active_pvalue(proxy_pvalues, true_pvalues, os_sample_mask, c = proxy_c)

  density_sample_mask <- density_sample(proxy_pvalues, null_f$fn, null_f$max_L)
  # Active pvalues using density method
  density_pvalues <- density_active_pvalue(proxy_pvalues, true_pvalues, density_sample_mask)

  # Collect results
  rbind(
    data.frame(
      trial = 1:trials,
      method = "ind",
      rho = r,
      true_mu = t_mu,
      proxy_pvalues = proxy_pvalues,
      true_pvalues = true_pvalues,
      final_pvalues = density_pvalues,
      did_query = as.numeric(density_sample_mask)
    ),
    data.frame(
      trial = 1:trials,
      method = "arb-dep",
      rho = r,
      true_mu = t_mu,
      proxy_pvalues = proxy_pvalues,
      true_pvalues = true_pvalues,
      final_pvalues = os_pvalues,
      did_query = as.numeric(os_sample_mask)
    )
  )
}

make_results <- function() {
  # results <- vector("list", length = length(rho) * length(true_mu))
  # index <- 1
  result_df <- expand.grid(rho = rho, true_mu = true_mu) %>%
    mutate(overall_index = row_number()) %>%
    pmap_df(., run_trial)
  result_df
}

# Check if path exists
results_path <- glue("{save_folder}/results.csv")
if (!file.exists(results_path)) {
  # does this output a dataframe on everything?
  # results_df <- do.call(rbind, make_results())
  results_df <- make_results()
  # Save results to file
  # write.csv(results_df, results_path)
} else {
  results_df <- read.csv(results_path)
  print("Loaded file from path")
}

plot_folder <- "../plots/corr"
create_dir(plot_folder)

plot_data_2d <-
  function(input_df) {
    data_df <- input_df %>%
      filter(method == "one_step" & true_mu == 0) %>%
      select("trial", "rho", "true_mu", "proxy_pvalues", "true_pvalues")
    plotList <- list()

    for (r in sort(unique(data_df$rho))) {
      df_subset <- data_df %>% filter(rho == r)
      plotXCorr <- ggplot(
        df_subset,
        aes(x = true_pvalues, y = proxy_pvalues)
      ) +
        geom_point(color = "darkorchid1", alpha = .7, size = .8) +
        labs(
          title = TeX("Correlated p-values"),
          subtitle = TeX(glue("$\\rho$={round(r, digits=3)}")),
          x = "True p-values", y = "Proxy p-values"
        )
      #  ggsave(plot = plotXCorr, filename = glue("{plot_folder}/test_plot_corr={round(rho, digits=3)}.pdf"))
      plotXCorr <- ggExtra::ggMarginal(plotXCorr,
        type = "histogram",
        xparams = list(binwidth = .05, fill = "darkorchid2"),
        yparams = list(binwidth = .05, fill = "darkorchid2")
      )
      plotList[[glue("Correlated $\\rho$={round(r, digits=3)}")]] <- plotXCorr
    }
    plotList
  }


paper_theme <- theme_bw() +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 10),
    plot.subtitle = element_text(hjust = 0.5, size = 8),
    legend.title = element_text(size = 10),
    axis.title = element_text(size = 10),
    legend.text = element_text(size = 10),
    axis.text = element_text(size = 8),
    strip.text = element_text(size = 9),
    panel.spacing = unit(1.2, "lines"),
    panel.grid.major = element_line(color = "lightgrey"),
    panel.grid.minor = element_line(color = "lightgrey"),
    legend.position = "left",
    legend.margin = margin(t = -10),
    panel.spacing.x = unit(2, "lines"),
    aspect.ratio = 1
  )
add_style <- function(cur_plot) {
  cur_plot +
    geom_line() +
    scale_color_manual(values = c("arb-dep" = "red", "ind" = "blue", "proxy" = "green", "true" = "purple")) +
    facet_wrap(~rho, scales = "fixed", ncol = 1, labeller = as_labeller(
      x = function(r) {
        res_vec <- sapply(r, function(x) {
          res_str <- glue("$\\rho={x}$")
          if (x == 0) {
            res_str <- glue("{res_str} (Indep.)")
          } else if (x == 1) {
            res_str <- glue("{res_str} (Perfect stat. corr.)")
          }
          TeX(res_str)
        })
        res_vec
      },
      default = label_parsed
    )) + paper_theme
}

plot_finalp_cdf <- function(input_df, mu) {
  first_method <- input_df %>%
    summarize(min_method = min(method)) %>%
    pull(min_method)
  input_df <- input_df %>%
    filter(true_mu == mu) # %>%
  # filter(method == first_method)
  cdf_df <- input_df %>%
    select(-proxy_pvalues, -true_pvalues) %>% # remove proxxy and true c-lumns
    bind_rows(
      input_df %>%
        filter(method == first_method) %>%
        select(rho, true_mu, method, proxy_pvalues) %>%
        rename(final_pvalues = proxy_pvalues) %>%
        mutate(method = "proxy"),
      input_df %>%
        filter(method == first_method) %>%
        select(rho, true_mu, method, true_pvalues) %>%
        rename(final_pvalues = true_pvalues) %>%
        mutate(method = "true")
    ) %>%
    group_by(rho, true_mu, method) %>%
    group_modify(~ {
      unique_vals <- sort(unique(.x$final_pvalues))
      tibble(
        cdf = c(0, ecdf(.x$final_pvalues)(unique_vals), 1),
        cdf_threshold = c(0, unique_vals, 1)
      )
    })
  plotCDF <- ggplot(
    cdf_df,
    aes(
      x = cdf_threshold,
      y = cdf,
      color = method
    )
  ) +
    scale_x_continuous(limits = c(0, 1)) +
    scale_y_continuous(limits = c(0, 1)) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "black") +
    labs(
      x = TeX("$\\tilde{\\textit{P}}$ (final p-value)"),
      y = "Empirical CDF",
      color = "Method"
    )
  add_style(plotCDF)
}
print(colnames(results_df))
# min_proxy_mu_offset <- results_df %>%
#   summarize(min_val = min(proxy_mu_offset)) %>%
#   pull(min_val)
# print(min_proxy_mu_offset)
width <- 3
height <- 5.5
fig_scale <- 1
null_cdf_plot <- plot_finalp_cdf(results_df, 0.0)
alt_cdf_plot <- plot_finalp_cdf(results_df, 1.)
ggsave(
  plot = null_cdf_plot,
  filename = glue("{plot_folder}/cor_plot_cdf_null.pdf"),
  height = height,
  width = width,
  scale = fig_scale
)
ggsave(
  plot = alt_cdf_plot,
  filename = glue("{plot_folder}/cor_plot_cdf_alt.pdf"),
  height = height,
  width = width,
  scale = fig_scale
)
plot_avg_did_query <- function(input_df) {
  avg_query_df <- input_df %>%
    group_by(rho, true_mu, method) %>%
    summarize(avg_did_query = mean(did_query), .groups = "drop") %>%
    ungroup()
  plotAvgQuery <- ggplot(
    avg_query_df,
    aes(x = true_mu, y = avg_did_query, color = method)
  ) +
    geom_line() +
    scale_x_continuous(limits = c(0, 1)) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(
      x = TeX("$\\mu$ (mean under alternative)"), y = TeX("Avg. $\\T$ (fraction queried)")
    )
  add_style(plotAvgQuery)
}
avg_query_plot <- plot_avg_did_query(results_df)
ggsave(
  plot = avg_query_plot,
  filename = glue("{plot_folder}/avg_did_query_plot.pdf"),
  height = height,
  width = width + 0.3,
  scale = fig_scale
)
