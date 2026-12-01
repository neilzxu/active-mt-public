# 2 Step Hyp using ...





# needed from real data tests:
#  naive lmYA p-values
#  corrected 2SLS pci2s p-values

# for now, arbitrarily set some of the AY tests to be part of 'training' for lpdens estimation
# be aware: 'unbiased'/'correct' p-values are not even exactly uniform, so do not expect 2 Step to fix this completely




# load in saved p-values that were gathered and saved from script 3.Y_pvalplots.R (those plots use similar data)
# (copy pasted to this lpdens folder)


library(dplyr)
library(ggplot2)
library(latex2exp)

library(lpdensity)

ggplot2::theme_set(theme_bw() +
  theme(
    plot.title = element_text(hjust = .5),
    strip.background = element_rect(fill = "white"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank()
  ))
myPalette <- "Dark2"

set.seed(58240)


# source utility functions
source("../utils/twoStepHypothesisUtils.R")

# Create output directory for figures
save_folder <- "../figures/papalexi"
dir.create(save_folder, showWarnings = FALSE, recursive = TRUE)




# ==============================================================================
# Load data
# ==============================================================================
pvals <- read.csv("./pvals_papalexi.csv")
# pvals <- read.csv("./localpolydensest/pvals_papalexi_noTFs.csv")

# we only need p-values from naive lmYA and 2SLS (pci2s)
pvals <- pvals |> filter(EstMethod == "lmYA" | EstMethod == "OCB2SLSpci2s")


NUM_TRAIN <- 2000 # number of AY tests' p-values to use for training
neg_AY_idx <- pvals |>
  filter(type == "negative") |>
  pull(AY_idx) |>
  unique()
AY_train_idx <- neg_AY_idx[sample(1:length(neg_AY_idx), size = NUM_TRAIN, replace = FALSE)]


dftrain <- pvals[pvals$AY_idx %in% AY_train_idx, ]
dftest <- pvals[!(pvals$AY_idx %in% AY_train_idx), ]

# all(dftrain$type == 'negative') # sanity check: all dftrain are 'negative'/null tests
# intersect(dftrain$AY_idx |> unique(), dftest$AY_idx |> unique()) # sanity check: no overlap
pvals |>
  filter(EstMethod == "lmYA") |>
  dim()
pvals |>
  distinct(AY_idx, type) |>
  pull(type) |>
  table() #

# ==============================================================================
# Estimate Null p-value density using lpdensity
# ==============================================================================

#' @param lpdensEstimate (matrix) result from lpdens call with (result)$Estimate
#' @examples
#' est1 <- lpdensity::lpdensity(data = dfsim_null0$x, bwselect = "imse-dpi", grid = seq(from = 0, to = 1, length.out = 1000))
#' myDensEstimate <- makeGetDensityEstimate(est1$Estimate)
makeGetDensityEstimate <- function(lpdensEstimate) {
  #' to get estimates, we just take the closest grid point (close enough hopefully)
  #' @param x (numeric) between 0,1 to get the estimated density at f(x)
  getDensityEstimate <- function(x) {
    lpdensEstimate[base::findInterval(x, lpdensEstimate[, "grid"]), "f_p"]
  }

  return(getDensityEstimate)
}


t0 <- Sys.time()
lpdensResult <- lpdensity::lpdensity(
  data = dftrain |> filter(EstMethod == "lmYA") |> pull(pval),
  bwselect = "imse-dpi",
  # grid = seq(from = 0, to = 1, length.out = 50),
  grid = c(
    seq(from = 0, to = .0999, length.out = 1000),
    seq(from = .1, to = 1, length.out = 901)
  ),
  regularize = TRUE
)
myDensEstimate <- makeGetDensityEstimate(lpdensResult$Estimate)
t1 <- Sys.time()
print(t1 - t0)


dftestwide <- merge(dftest |> filter(EstMethod == "lmYA") |> mutate(pval1 = pval) |> select(AY_idx, type, pval1),
  dftest |> filter(EstMethod == "OCB2SLSpci2s") |> mutate(pval2 = pval) |> select(AY_idx, type, pval2),
  by = c("AY_idx", "type")
)

# add estimated
dftestwide$estqx <- myDensEstimate(dftestwide$pval1)
# dftest[dftest$EstMethod == 'OCB2SLSpci2s', 'estqx'] = NA # estimated density on OCB2SLSpci2s doesn't make sense. only on biased lmYA pvals

ggplot(dftestwide) +
  geom_histogram(aes(x = pval1, y = after_stat(density)),
    breaks = seq(0, 1, length.out = 25),
    alpha = .6
  ) +
  geom_line(aes(x = pval1, y = estqx), color = "black", linewidth = 1) +
  labs(title = "Density Estimation")



# hist(dftestwide$pval1, freq = FALSE)
# points(dftestwide$pval1, dftestwide$estqx)

# trying to smooth density estimate
# qxspline = smooth.spline(x = lpdensResult$Estimate[,'grid'],
#                          y = lpdensResult$Estimate[,'f_p'],
#                          w = (1:50)^(-1/2))
#
# plot(predict(qxspline)$x, predict(qxspline)$y)

# Try to estimate z-transformed p-values (e.g. instead of [0,1], (-inf, inf))
#
# qnorm(0)
#
# zvals = qnorm(dftrain$pval)
#
#
# dftrain |>head()
# dftrain$EstMethod |> table()


# ==============================================================================
# Construct query indicators
# ==============================================================================

set.seed(12233445)
axestqx <- create_ax(-min(dftestwide$estqx, na.rm = TRUE)) # L = min of estimated dens
dftestwide$estax <- axestqx(dftestwide$estqx)
dftestwide$estaudited <- rbinom(n = nrow(dftestwide), size = 1, prob = dftestwide$estax)
dftestwide$estfinalp <- (1 - dftestwide$estaudited) * dftestwide$pval1 + (dftestwide$estaudited) * dftestwide$pval2


# important columns:
# pval1      - original p-value
# pval2      - unbiased/corrected p-values (unif(0,1) for null)
# estqx      - estimated density based on separate dataset
# estax      - audit prob based on estimated density (and constant c = -L = -min(est dens))
# estaudited - 0/1 where 1 = audited, 0 = not audited
# estfinalp  - final p-value after 2 step procedure

# prop audited from each type of test
dftestwide |>
  group_by(type) |>
  summarize(
    n_audited = sum(estaudited),
    total = n(),
    prop_audited = mean(estaudited)
  )

# stargazer::stargazer(
#  dftestwide |> group_by(type) |>
#    summarize(retested = sprintf("%s / %s", sum(estaudited), n())),
#  summary = FALSE
# )



# Compare QQ-Plots to unif

#' @param myTest (string) eg null alt
#' @param myPvalueType (string)
get_pval_plotdf <- function(myTest, myPvalueType) {
  # myTest = 'negative'; myPvalueType = 'pval1'
  pvals <- dftestwide |>
    filter(type == myTest) |>
    pull(eval(parse(text = myPvalueType))) |>
    sort()
  data.frame(
    test = myTest,
    pvaltype = myPvalueType,
    pvals = pvals,
    theoretical = ppoints(length(pvals))
  )
}
# get_pval_plotdf('negative', 'pval1')
# get_pval_plotdf('negative', 'estfinalp')


pvalTypeList <- c("pval1", "pval2", "estfinalp")
methodAdjustedList <- c("unadjusted", "adjusted", "adjusted")


pvalTypeListMap <- c(
  "pval1" = "proxy",
  "pval2" = "true",
  "estfinalp" = "active"
)
testTypeMap <- c(
  "negative" = "null",
  "positive" = "alt."
)


# collect df
pvals_df <- NULL
for (type in c("negative", "positive")) {
  for (j in 1:length(pvalTypeList)) {
    pvals_df <- rbind(
      pvals_df,
      cbind(get_pval_plotdf(type, pvalTypeList[j]),
        adjusted = methodAdjustedList[j]
      )
    )
  }
}

pvals_df <- pvals_df |>
  mutate(
    pvals_trans = -log(pvals, base = 10),
    theoretical_trans = -log(theoretical, base = 10)
  ) |>
  mutate(pvaltype = factor(pvaltype, levels = pvalTypeList)) |>
  mutate(test = factor(test, levels = c("negative", "positive")))
dim(pvals_df)
head(pvals_df)

# QQ Plot p-value vs Unif(0,1)
ggplot(
  pvals_df,
  aes(
    y = theoretical, x = pvals, group = pvaltype,
    # linetype = adjusted,
    color = pvaltype
  )
) +
  geom_abline(
    slope = 1, intercept = 0,
    # color = 'purple3',
    color = "black",
    linewidth = 1, alpha = .8
  ) +
  geom_line(linewidth = 1.75, alpha = .8) +
  ggh4x::facet_grid2(
    rows = vars(test), scales = "free_y", independent = "y",
    labeller = as_labeller(testTypeMap)
  ) +
  scale_color_brewer(
    palette = myPalette,
    labels = pvalTypeListMap
  ) +
  labs(
    title = "",
    y = "Empirical CDF", x = "P-value",
    color = "Method"
  ) +
  theme_bw() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(.75, .125),
    # legend.background = element_blank(),
    legend.background = element_rect(color = "black"),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    strip.text = element_text(size = 20),
    plot.title = element_text(size = 20, hjust = .5),
    axis.title = element_text(size = 20),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12)
  )
ggsave(
  filename = sprintf("%s/pval_qqplot.pdf", save_folder),
  height = 6.5, width = 4
)

# QQ Plot p-value vs Unif(0,1) transformed
ggplot(
  pvals_df,
  aes(
    x = theoretical_trans, y = pvals_trans, group = pvaltype,
    # linetype = adjusted,
    color = pvaltype
  )
) +
  geom_abline(
    slope = 1, intercept = 0,
    # color = 'purple3',
    color = "black",
    linewidth = 1, alpha = .8
  ) +
  geom_point(size = 1) +
  scale_color_brewer(
    palette = myPalette,
    labels = pvalTypeListMap
  ) +
  labs(
    title = "",
    x = "Empirical CDF", y = TeX("$-\\log(\\tilde{P})$"),
    color = "Method"
  ) +
  ggh4x::facet_grid2(
    rows = vars(test), scales = "free_y", independent = "y",
    labeller = as_labeller(testTypeMap)
  ) +
  theme_bw() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(.8, .15),
    # legend.background = element_blank(),
    legend.background = element_rect(color = "black"),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 9),
    strip.text = element_text(size = 11),
    plot.title = element_text(size = 19, hjust = .5),
    axis.title = element_text(size = 15),
    axis.text.x = element_text(size = 11)
  )
ggsave(
  filename = sprintf("%s/pval_qqplot_trans.pdf", save_folder),
  height = 6.5, width = 4
)


# Plots for negative/null hypothesis tests
# QQ Plot p-value vs Unif(0,1)
p_pval <- ggplot(
  pvals_df |> filter(test == "negative"),
  aes(
    y = theoretical, x = pvals, group = pvaltype,
    # linetype = adjusted,
    color = pvaltype
  )
) +
  geom_abline(
    slope = 1, intercept = 0,
    # color = 'purple3',
    color = "black",
    linewidth = 1, alpha = .8
  ) +
  # geom_point(size = 1, alpha = .8) +
  geom_line(linewidth = 1, alpha = .8) +
  scale_color_brewer(
    palette = myPalette,
    labels = pvalTypeListMap
  ) +
  labs(
    title = "",
    x = "P-value", y = "Empirical CDF",
    color = "Method"
  ) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(.2, .8),
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 12),
    plot.title = element_text(size = 19),
    axis.title = element_text(size = 15),
    axis.text.x = element_text(size = 11)
  )

p_pval
ggsave(
  plot = p_pval,
  filename = sprintf("%s/pval_qqplot_negative.pdf", save_folder),
  height = 5, width = 5
)


# QQ Plot p-value vs Unif(0,1) when transformed -log(pval)
p_pvaltrans <- ggplot(
  pvals_df |> filter(test == "negative"),
  aes( # x = theoretical, y = pvals,
    x = theoretical_trans, y = pvals_trans,
    group = pvaltype, color = pvaltype
  )
) +
  # stat_qq_line(distribution = stats::qunif, color = 'purple', line.p = c(0, 1)) +
  # stat_qq(distribution = stats::qunif, size = 1, alpha = .8) +
  geom_abline(
    slope = 1, intercept = 0,
    # color = 'purple3',
    color = "black",
    linewidth = 1, alpha = .8
  ) +
  geom_point(size = 1) +
  scale_color_brewer(
    palette = myPalette,
    labels = pvalTypeListMap
  ) +
  labs(
    title = "",
    x = "Empirical CDF", y = TeX("$-\\log(\\tilde{P})$"),
    color = "Method"
  ) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(.25, .75)
  )

p_pvaltrans
ggsave(
  plot = p_pvaltrans,
  filename = sprintf("%s/pval_qqplot_negative_trans.pdf", save_folder),
  height = 5, width = 5
)


# Plots for positive/alt hypothesis tests
# QQ Plot p-value vs Unif(0,1)
p_pval <- ggplot(
  pvals_df |> filter(test == "positive"),
  aes(
    y = theoretical, x = pvals, group = pvaltype,
    # linetype = adjusted,
    color = pvaltype
  )
) +
  geom_abline(
    slope = 1, intercept = 0,
    # color = 'purple3',
    color = "black",
    linewidth = 1, alpha = .8
  ) +
  # geom_point(size = 1, alpha = .8) +
  geom_line(linewidth = 1, alpha = .8) +
  scale_color_brewer(
    palette = myPalette,
    labels = pvalTypeListMap
  ) +
  labs(
    title = "",
    x = "P-value", y = "Empirical CDF",
    color = "Method"
  ) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(.8, .2)
  )

p_pval
ggsave(
  plot = p_pval,
  filename = sprintf("%s/pval_qqplot_positive.pdf", save_folder),
  height = 5, width = 5
)


# QQ Plot p-value vs Unif(0,1) when transformed -log(pval)
p_pvaltrans <- ggplot(
  pvals_df |> filter(test == "positive"),
  aes( # x = theoretical, y = pvals,
    x = theoretical_trans, y = pvals_trans,
    group = pvaltype, color = pvaltype
  )
) +
  # stat_qq_line(distribution = stats::qunif, color = 'purple', line.p = c(0, 1)) +
  # stat_qq(distribution = stats::qunif, size = 1, alpha = .8) +
  geom_abline(
    slope = 1, intercept = 0,
    # color = 'purple3',
    color = "black",
    linewidth = 1, alpha = .8
  ) +
  geom_point(size = 1) +
  scale_color_brewer(
    palette = myPalette,
    labels = pvalTypeListMap
  ) +
  labs(
    title = "",
    x = "Empirical CDF", y = TeX("$-\\log(\\tilde{P})$"),
    color = "Method"
  ) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(.25, .75)
  )

p_pvaltrans
ggsave(
  plot = p_pvaltrans,
  filename = sprintf("%s/pval_qqplot_positive_trans.pdf", save_folder),
  height = 5, width = 5
)






# ggplot(pvals_df  |> filter(test == 'positive'),
#                      aes(# x = theoretical, y = pvals,
#                        x = theoretical_trans, y = pvals_trans,
#                        group = pvaltype, color = pvaltype)) +
#   # stat_qq_line(distribution = stats::qunif, color = 'purple', line.p = c(0, 1)) +
#   # stat_qq(distribution = stats::qunif, size = 1, alpha = .8) +
#   geom_abline(slope = 1, intercept = 0,
#               # color = 'purple3',
#               color = 'black',
#               linewidth = 1, alpha = .8) +
#   geom_point(size = 1) +
#   scale_color_brewer(palette = myPalette) +
#   labs(title = '-log(p-values) vs -log(Unif(0,1))',
#        x = 'theoretical -log(Unif(0,1))', y = 'sample -log(pval)') +
#   theme(legend.position = 'inside',
#         legend.position.inside = c(.2, .75))

p_pvalhist <- ggplot(pvals_df, aes(x = pvals, fill = pvaltype)) +
  geom_histogram(aes(y = after_stat(density)), breaks = seq(0, 1, length.out = 15)) +
  # facet_grid(rows = vars(test), cols = vars(pvaltype), scales = 'free',
  #            labeller = as_labeller(c(pvalTypeListMap, testTypeMap)))  +
  ggh4x::facet_grid2(
    rows = vars(test), cols = vars(pvaltype), scales = "free_y", independent = "y",
    labeller = as_labeller(c(pvalTypeListMap, testTypeMap))
  ) +
  labs( # title = 'Histogram of p-values',
    y = "Frequency",
    x = "P-value"
  ) +
  scale_fill_brewer(palette = myPalette) +
  scale_color_brewer(palette = myPalette) +
  scale_y_continuous(expand = c(0, 0, .05, .05)) +
  scale_x_continuous(expand = c(0, 0, 0, 0)) +
  theme_bw() +
  theme(
    legend.position = "none",
    strip.text = element_text(size = 20),
    axis.title = element_text(size = 20),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12)
  )
p_pvalhist
ggsave(
  plot = p_pvalhist,
  filename = sprintf("%s/pval_histogram.pdf", save_folder),
  height = 6.5, width = 10.5
)






# Looking at the density estimation

# density estimation by pval1: looks too wiggly.
# poor estimation near bounds?
# e.g. Near 0, the density is not high enough? And near 1, I wouldn't expect an increase in density?
p_densityest <- ggplot(dftestwide) +
  # geom_histogram(aes(x = pval1, y = after_stat(density)), breaks = seq(0, 1, length.out = 100)) +
  geom_line(aes(x = pval1, y = estqx), color = "orange", linewidth = 1) +
  labs(title = "Density Estimation")
p_densityest
# ggsave(plot = p_densityest,
#        filename = sprintf('%s/density_estimation.pdf', save_folder),
#        height = 5, width = 5)

# auditing probability by pval1
# kind of shows how poorer estimates of density could be magnified when transforming to query probability
ggplot(dftestwide) +
  # geom_histogram(aes(x = pval1, y = after_stat(density)), breaks = seq(0, 1, length.out = 100)) +
  geom_line(aes(x = pval1, y = estax), color = "orange", linewidth = 1) +
  labs(title = "Query Probability by Proxy p-value")

# plot pval1 vs pval2
ggplot(dftestwide) +
  geom_point(aes(x = pval1, y = pval2))

qqplot(dftestwide$pval1, dftestwide$pval2)

cor(dftestwide$pval1, dftestwide$pval2, method = "pearson")
cor(dftestwide$pval1, dftestwide$pval2, method = "spearman")
cor(dftestwide$pval1, dftestwide$pval2, method = "kendall")





# Look at expected query fraction


dftestwide |>
  filter(type == "negative") |>
  pull(estax) |>
  mean() #  0.3416328 <- use this
dftestwide |>
  filter(type == "negative") |>
  pull(estaudited) |>
  mean() # 0.3417391


dftestwide |>
  filter(type == "positive") |>
  pull(estax) |>
  mean() # 0.7225808 <- use this
dftestwide |>
  filter(type == "positive") |>
  pull(estaudited) |>
  mean() # 0.6885246

dftestwide |>
  select(pval1, pval2) |>
  cor(method = "pearson") # 0.232426 <-- cor (regular)
dftestwide |>
  select(pval1, pval2) |>
  cor(method = "spearman") # 0.2517973 <-- cor (rank)

p_ax <- ggplot(dftestwide |> filter(type == "negative")) +
  geom_line(aes(x = pval1, y = estax)) +
  annotate("text",
    x = .6, y = .6,
    label = sprintf("Expected Fraction Queried: %.5f", dftestwide |> filter(type == "negative") |> pull(estax) |> mean())
  ) +
  labs(title = "Query Probability by p-value", x = "proxy p-value", y = "query probability")
p_ax
ggsave(
  plot = p_ax,
  filename = sprintf("%s/pval_retestprob.pdf", save_folder),
  height = 5, width = 5
)
