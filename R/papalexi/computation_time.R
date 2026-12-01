library(ggplot2)


# These are the benchmark times and parameters observed in the real data experiment papalexi-2021, 
# These values were benchmarked in the script 3.1.1_CB_Estimate_SPCA_benchmarktime.R,
# and this was performed sequentially on personal laptop (Asus Zephyrus 2021-22 ish) running
#  OS: Windows 10 
# CPU: AMD Ryzen 9 5900HS (8 core/16 threads), 3 GHz base/4.6 GHz max boost
# RAM: 40GB DDR4 3200 MHz dual channel
# 
# 
# 
# t_cheap = .00455 # sec
# t_expensive = 34.35 # sec
# t_est_null_density = 56 #sec
#
# prop_retested = .34


# Create output directory for figures
save_folder <- "../figures/papalexi"
dir.create(save_folder, showWarnings = FALSE, recursive = TRUE)


#' roughly calculate computation time (sec) using specified params
#' @param M (integer) or (vec of integers) number of hypothesis tests
#' @param prop_alt (numeric) proportion of alt tests of the M tests
#' @param prop_retested_null (numeric) proportion of null tests using expensive test
#' @param prop_retested_alt  (numeric) proportion of alt  tests using expensive test
#' @param t_cheap (numeric) time in seconds for cheap test
#' @param t_expensive (numeric) time in seconds for expensive test
#' @param t_est_null_density (numeric) time in seconds to estimate null density
calc_comp_time <- function(M, prop_alt,
                           prop_retested_null, prop_retested_alt,
                           t_cheap, t_expensive, t_est_null_density) {
  t_allexpensive <- M * t_expensive
  t_active <- M * t_cheap + t_est_null_density +
    M * t_expensive * ((1 - prop_alt) * prop_retested_null + prop_alt * prop_retested_alt)

  return(list(
    t_allexpensive = t_allexpensive,
    t_active = t_active
  ))
}


my_M <- 1:1000
my_time <- calc_comp_time(
  M = my_M,
  prop_alt = 0,
  prop_retested_null = 0.3416328,
  prop_retested_alt = 0.7225808,
  t_cheap = .00455,
  t_expensive = 34.35,
  t_est_null_density = 56
)



# plot(my_M, my_time$t_allexpensive)
# plot(my_M, my_time$t_active)
#
# plot(my_M, my_time$t_active / my_time$t_allexpensive)
# abline(h = .34)

ggplot(
  NULL,
  aes(
    x = my_M,
    y = my_time$t_active / my_time$t_allexpensive
  )
) +
  geom_line() +
  geom_hline(aes(yintercept = .34), color = "gray32") +
  scale_y_continuous(limits = c(0, 2)) +
  scale_x_continuous(limits = c(0, 50)) +
  geom_text(aes(x = 40, y = .25, label = "proportion true = .34"), color = "gray32") +
  labs(
    x = "# of tests conducted",
    y = "active compute / true compute time"
  )






prop_alts <- seq(from = 0, to = 1, by = .2)
times_df <- NULL
for (prop_alt in prop_alts) {
  my_time <- calc_comp_time(
    M = my_M,
    prop_alt = prop_alt,
    prop_retested_null = 0.3416328,
    prop_retested_alt = 0.7225808,
    t_cheap = .00455,
    t_expensive = 34.35,
    t_est_null_density = 56
  )

  # times_df = rbind(times_df,
  #                  data.frame(M        = my_M,
  #                             prop_alt = prop_alt,
  #                             time = my_time$t_allexpensive,
  #                             type = 'alltrue'),
  #                  data.frame(M        = my_M,
  #                             prop_alt = prop_alt,
  #                             time = my_time$t_active,
  #                             type = 'active'))

  times_df <- rbind(
    times_df,
    data.frame(
      M = my_M,
      prop_alt = prop_alt,
      time_allexpensive = my_time$t_allexpensive,
      time_active = my_time$t_active
    )
  )
}



dim(times_df)


#
# ggplot(times_df,
#        aes(x = M,
#            y = time,
#            color = prop_alt, group = interaction(type, prop_alt))) +
#   geom_line() +
#   geom_hline(aes(yintercept = 1), color = 'gray32') +
#   # scale_y_continuous(limits = c(0, 2)) +
#   scale_x_continuous(limits = c(0, 50))
#   # geom_text(aes(x = 40, y = .25, label = 'proportion true = .34'), color = 'gray32') +
#   # labs(x = '# Hypothesis Tests',
#   #      y = 'Active Time / All True Time',
#   #      title = 'Time Reduction by Number of Tests')



# Time Reduction: Ratio
ggplot(
  times_df |> dplyr::filter(M <= 50),
  aes(
    x = M,
    y = time_active / time_allexpensive,
    color = prop_alt, group = prop_alt
  )
) +
  geom_hline(aes(yintercept = 1), color = "gray16") +
  geom_line() +
  labs(
    x = "# of tests conducted",
    # y = glue::glue("Ratio of {expressionfrac(plain('active compute time'), plain('true compute time'))}"),
    y = expression("Ratio of " ~ frac(plain("active compute time"), plain("true compute time"))),
    color = "Alt. proportion"
  ) +
  # scale_y_continuous(limits = c(0, NA)) +
  theme_bw() +
  theme(
    legend.position = "right",
    legend.position.inside = c(.825, .725),
    legend.background = element_rect(color = "black", linewidth = .4),
    plot.title = element_text(hjust = .5, size = 14),
    axis.title = element_text(size = 14),
    legend.title = element_text(hjust = .5)
  )

ggsave(
  filename = sprintf("%s/comp_time_ratio.pdf", save_folder),
  height = 4, width = 5.25
)


# Time Reduction: Absolute
ggplot(
  times_df |> dplyr::filter(M <= 50),
  aes(
    x = M,
    color = prop_alt, group = prop_alt
  )
) +
  geom_hline(aes(yintercept = 1), color = "gray16") +
  geom_line(aes(y = time_active), linetype = "dashed") +
  geom_line(aes(y = time_allexpensive), linetype = "solid") +
  labs(
    x = "# of tests conducted",
    y = "Time saved by active over true (sec)",
    title = "",
    color = "Alt. proportion"
  ) +
  theme_bw() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(.825, .725),
    plot.title = element_text(hjust = .5, size = 14),
    axis.title = element_text(size = 14),
    legend.title = element_text(hjust = .5)
  )


# Time Reduction: Absolute, difference
ggplot(
  times_df |> dplyr::filter(M <= 1000),
  aes(
    x = M,
    y = (time_allexpensive - time_active) / 60,
    color = prop_alt,
    group = prop_alt
  )
) +
  geom_hline(aes(yintercept = 1), color = "gray16") +
  geom_line() +
  labs(
    x = "# of tests conducted",
    y = "Time saved by active over true (mins)",
    color = "Alt. proportion"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    legend.position.inside = c(.2, .275),
    legend.background = element_rect(color = "white", linewidth = .4),
    plot.title = element_text(hjust = .5, size = 14),
    axis.title = element_text(size = 14),
    legend.title = element_text(hjust = .5)
  )


ggsave(
  filename = sprintf("%s/comp_time_diff.pdf", save_folder),
  height = 4, width = 5
)
