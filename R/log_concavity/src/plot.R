# Create Figure 1 in main paper.
# Plot results from Cule et al. (2010) permutation test
# and fully nonparametric random projection universal test of
# H_0: log-concave versus H_1: not log-concave.
# Use two-component normal location model.

suppressMessages(library(data.table))

suppressMessages(library(glue))
suppressMessages(library(tidyverse))
suppressMessages(library(gtable))
suppressMessages(library(cowplot))
suppressMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) {
  dir_path <- as.numeric(args[1])
} else {
  dir_path <- "../figures/log_concavity"
}

# Create theme
paper_theme <- theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 14),
    legend.title = element_text(size = 14),
    axis.title = element_text(size = 14),
    legend.text = element_text(size = 12),
    axis.text = element_text(size = 12),
    strip.text = element_text(size = 12),
    panel.spacing = unit(1.2, "lines")
  )

in_data_dir <- "../results/log_concavity"
# Define the function
combine_csv_files <- function(directory) {
  # List all CSV files in the directory
  csv_files <- list.files(directory, pattern = "\\.csv$", full.names = TRUE)

  # Read each CSV file into a list of data frames
  data_list <- lapply(csv_files, read.csv)

  # Combine all data frames into one using do.call and rbind
  combined_data <- do.call(rbind, data_list)

  return(combined_data)
}
all_data <- combine_csv_files(in_data_dir)

# Example usage
# combined_data <- combine_csv_files_base("/path/to/your/directory")


# Get rejection proportion at each (d, mu_norm) combination
reject_df <- all_data %>%
  group_by(d, mu, n, p, B, c, d_proj, alpha, method) %>%
  dplyr::summarise(
    reject_prop = mean(evalue >= 1 / alpha),
    sim_count = n()
  )

# Check parameters
# stopifnot(
#   unique(results$equal_space_mu) == 0,
#   unique(perm_test$B) == 99,
#   unique(fully_NP_randproj$B) == 100,
#   unique(results$n_obs) == 100,
#   sort(unique(results$mu_norm)) == 0:10,
#   unique(reject_df$sim_count) == 200 # )

# Plot rejection proportions
perm_randproj_tests <- reject_df %>%
  mutate(
    method = factor(method,
      levels = c(
        "np_randproj",
        "active_np_randproj"
      ),
      labels = c(
        "Standard e-value",
        "Active e-value"
      )
    ),
    d = factor(d,
      levels = 1:5,
      labels = c(
        "d = 1", "d = 2", "d = 3",
        "d = 4", "d = 5"
      )
    )
  ) %>%
  ggplot(aes(x = mu, y = reject_prop)) +
  facet_wrap(. ~ d) +
  # geom_hline(yintercept = 0.10, lty = "dashed", col = "darkgrey") +
  geom_vline(xintercept = 2, lty = "dashed", col = "darkgrey") +
  geom_line(aes(col = method), alpha = 0.7) +
  geom_point(aes(col = method), alpha = 0.7) +
  labs(
    x = expression("||" * mu * "|| in normal location family"),
    y = "Rejection proportion",
    col = "",
    title = expression("Tests for H"[0] *
      ": Log-concave vs H"[1] * ": Not log-concave"),
    subtitle = expression("Normal location family f(x) = 0.5" * phi[d] * "(x)" ~
      "+ 0.5" * phi[d] * "(x -" ~ mu * "). n = 100.")
  ) +
  scale_color_manual(values = c("black", "red")) +
  scale_x_continuous(breaks = seq(0, 10, by = 2)) +
  paper_theme +
  theme(legend.position = "bottom")

# Extract y-axis limits and calculate midpoint
plot_build <- ggplot_build(perm_randproj_tests)
y_limits <- plot_build$layout$panel_params[[1]]$y.range
y_midpoint <- mean(y_limits) * 2

# Add annotations with dynamic y position
perm_randproj_tests <- perm_randproj_tests +
  annotate(geom = "text", x = 1.5, y = y_midpoint, label = "Log-concave (null)", angle = 90, hjust=1) +
  annotate(geom = "text", x = 2.5, y = y_midpoint, label = "Not log-concave (alt.)", angle = 90, hjust=1)

#####################
##### Save plot #####
#####################
if (!dir.exists(dir_path)) {
  dir.create(dir_path, recursive = TRUE)
  message("Directory created at: ", dir_path)
} else {
  message("Directory already exists at: ", dir_path)
}

fig_height = 4.5

ggsave(
  plot = perm_randproj_tests,
  filename = paste0(dir_path, "/rej_pop.pdf"),
  width = 9, height = fig_height
)

time_df <- all_data %>%
  group_by(d, mu, n, p, B, c, d_proj, alpha, method) %>%
  dplyr::summarise(
    avg_time = mean(time),
    sim_count = n()
  )
time_plot <- time_df %>%
  mutate(
    method = factor(method,
      levels = c(
        "np_randproj",
        "active_np_randproj"
      ),
      labels = c(
        # "Universal test (fully nonparametric, random projections)"
        "Standard e-value",
        "Active e-value"
      )
    ),
    d = factor(d,
      levels = 1:5,
      labels = c(
        "d = 1", "d = 2", "d = 3",
        "d = 4", "d = 5"
      )
    )
  ) %>%
  ggplot(aes(x = mu, y = avg_time)) +
  facet_wrap(. ~ d) +
  # geom_hline(yintercept = 0.10, lty = "dashed", col = "darkgrey") +
  geom_vline(xintercept = 2, lty = "dashed", col = "darkgrey") +
  geom_line(aes(col = method), alpha = 0.7) +
  geom_point(aes(col = method), alpha = 0.7) +
  annotate(geom = "text", x = 1.5, y = 1.0, label = "Log-concave (null)", angle = 90, hjust = 1) +
  annotate(geom = "text", x = 2.5, y = 1.0, label = "Not log-concalve (alt.)", angle = 90, hjust = 1) +
  labs(
    x = expression("||" * mu * "|| in normal location family"),
    y = "Average runtime (s)",
    col = "",
    title = expression("Tests for H"[0] *
      ": Log-concave vs H"[1] * ": Not log-concave"),
    subtitle = expression("Normal location family f(x) = 0.5" * phi[d] * "(x)" ~
      "+ 0.5" * phi[d] * "(x -" ~ mu * "). n = 100.")
  ) +
  scale_color_manual(values = c("black", "red")) +
  scale_x_continuous(breaks = seq(0, 10, by = 2)) +
  paper_theme +
  theme(legend.position = "bottom")
ggsave(
  plot = time_plot,
  filename = paste0(dir_path, "/avg_time.pdf"),
  width = 9, height = fig_height
)

plot_histograms <- function(data) {
  reject_df <- data
  ggplot(reject_df, aes(x = time, fill = method)) +
    facet_wrap(. ~ d) +
    geom_histogram(position = "identity", alpha = 0.7, binwidth = 0.5) +
    labs(
      x = "Elapsed Time",
      y = "Count",
      fill = "Method",
      title = "Histograms of Elapsed Time by Method and Facet"
    ) +
    scale_fill_manual(values = c("black", "red")) +
    scale_x_continuous(breaks = seq(0, 10, by = 2)) +
    theme(
      legend.position = "bottom",
      panel.background = element_blank(),
      panel.grid.major = element_line(color = "gray90"),
      panel.grid.minor = element_line(color = "gray95")
    )
}
ggsave(
  plot = all_data %>% filter(mu == 4.0) %>% plot_histograms(),
  filename = paste0(dir_path, "/time_dist.pdf"),
  width = 9, height = fig_height
)
