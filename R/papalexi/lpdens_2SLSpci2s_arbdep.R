# Active p-values- with gamma parameter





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
library(viridis) # colors 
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
# Construct active p-values 
# ==============================================================================

set.seed(12233445)
axestqx <- create_ax(-min(dftestwide$estqx, na.rm = TRUE)) # L = min of estimated dens
dftestwide$estax <- axestqx(dftestwide$estqx)
dftestwide$estaudited <- rbinom(n = nrow(dftestwide), size = 1, prob = dftestwide$estax) # term: audited=queried
dftestwide$estfinalp <- (1 - dftestwide$estaudited) * dftestwide$pval1 + (dftestwide$estaudited) * dftestwide$pval2


# important columns:
# pval1      - original p-value
# pval2      - unbiased/corrected p-values (unif(0,1) for null)
# estqx      - estimated density based on separate dataset
# estax      - audit prob based on estimated density (and constant c = -L = -min(est dens))
# estaudited - 0/1 where 1 = audited, 0 = not audited
# estfinalp  - final p-value after 2 step procedure



# New Terminology: (sorry, 'proxy' is used differently in 'proximal causal inference' and 'proxy and true pval')
# columns
# type: hypothesis test null (negative) or alternative (positive)
# pval_proxy = biased/cheap/not correct p-value (from linear reg Y on A, no accounting for X,U)
# pval_true  = true p-value (gotten from proximal causal inference )
# estqx      - estimated density based on separate dataset
# estax      - audit prob based on estimated density (and constant c = -L = -min(est dens))
# estaudited - 0/1 where 1 = audited, 0 = not audited
# estfinalp  - final p-value after 2 step procedure

dftestwide = dftestwide |> 
                mutate(pval_proxy = pval1,
                           pval_true  = pval2,
                           pval_active_indepdens = estfinalp)


dftesttall = dftestwide |> 
                select(type, pval_proxy, pval_true, pval_active_indepdens) |> 
                reshape2::melt(id.vars = c('type'), 
                               measure.vars = c('pval_proxy', 'pval_true', 'pval_active_indepdens'), 
                               variable.name = 'pvaltype',
                               value.name = 'pval')
dftesttall$pvaltype = factor(dftesttall$pvaltype, 
                             levels = c('pval_proxy', 'pval_true', 'pval_active_indepdens'),
                             labels  = c('Proxy',       'True',     'Independent'))
ggplot(dftesttall |> group_by(type, pvaltype) |> reframe(pval=sort(pval), rejection_rate = (1:n())/n()),
       aes(x = pval, y = rejection_rate, color = pvaltype)) +
  geom_abline(slope = 1, intercept = 0) +
  geom_line() +
  labs(title = 'Rejection Rate by P-value Threshold', 
       x = 'p-value threshold', y = 'rejection rate') +
  facet_grid(rows = vars(type))

# TODO: add arbitrary dep active p-values (vary the gamma parameter)


#' Calculate Active p-value under Arbitrary Dependence
#' Q=proxy, P=true, \gamma \in [0,1)
#' T | Q = Bern(1-\gamma Q)
#' \tilde{P} = (1-T)Q + T(1-\gamma)^{-1} P
#' @param proxy (vector) (or single) of proxy pvals
#' @param true (vector) (or single) of true pvals (sub unif(0,1) under null)
#' @param gamma (numeric) [0,1) hyperparameter parameter
#' @examples
#' # example code
#' my_proxies = rbeta(200, .3, .7) 
#' my_trues = runif(200)
#' gamma = .5
#' active_arbdep = active_pval_arbdep(my_proxies, my_trues, gamma)
active_pval_arbdep <- function(proxy, true, gamma) {
  prob = 1 - gamma * proxy
  query = rbinom(n = length(proxy), size = 1, prob = prob)
  active = (1 - query) * proxy + query * true / (1 - gamma)
  return(list(active=active, query=query, prob=prob))
}


# create df of arb dep active pvals w cols: type, pvaltype, pval 
set.seed(12345)
GAMMAS = c(.25, .5, .75)
arbdeptall = NULL
arbdep_queryprob_tall = NULL
arbdep_query01_tall = NULL
for(gamma in GAMMAS) {
  arbdep_res = active_pval_arbdep(dftestwide$pval_proxy, dftestwide$pval_true, gamma)
  
  arbdeptall = rbind(arbdeptall, 
                     data.frame(type = dftestwide$type,
                                pvaltype = sprintf('Arb Dep (\\gamma=%.2f)', gamma),
                                pval = arbdep_res$active))
  arbdep_queryprob_tall = rbind(arbdep_queryprob_tall, 
                     data.frame(type = dftestwide$type,
                                pvaltype = sprintf('Arb Dep (\\gamma=%.2f)', gamma),
                                queryprob = arbdep_res$prob))
  arbdep_query01_tall = rbind(arbdep_query01_tall, 
                                data.frame(type = dftestwide$type,
                                           pvaltype = sprintf('Arb Dep (\\gamma=%.2f)', gamma),
                                           queryprob = arbdep_res$query))
  
}



arbdep_queryprob_tall$type = factor(arbdep_queryprob_tall$type, levels = c('negative', 'positive'), labels = c('Null', 'Alternative'))
arbdep_query01_tall$type   = factor(  arbdep_query01_tall$type, levels = c('negative', 'positive'), labels = c('Null', 'Alternative'))

activepvalstall = rbind(dftesttall, 
                        arbdeptall)
activepvalstall$type = factor(activepvalstall$type, levels = c('negative', 'positive'), labels = c('Null', 'Alternative'))


# barplot(1:10, col = viridis::viridis(10))
# barplot(1:12, col = viridis::plasma(12))
pvaltype_colors = c( viridis::viridis(10)[c(4, 7, 10)], viridis::plasma(10)[c(4, 6, 8)])
barplot(1:length(pvaltype_colors), col = pvaltype_colors)

# I don't know how to get the old color pallette back...just choosing manually from old image
# pvaltype_colors = c('#5986a5', '#5dc594', '#fdec50', '#6f4a6e', '#b3487c', '#ed6565', '#f8b08f')

# Fig 4: rejection rate by pval threshold (qqplot) 
ggplot(activepvalstall |> group_by(type, pvaltype) |> reframe(pval=sort(pval), rejection_rate = (1:n())/n()),
       aes(x = pval, y = rejection_rate, color = pvaltype)) +
  geom_abline(slope = 1, intercept = 0) +
  geom_point() +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, .25, .5, .75, 1), labels = c('0', '.25', '.5', '.75', '1')) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_color_manual(values = pvaltype_colors, labels = lapply(levels(activepvalstall$pvaltype), latex2exp::TeX)) +
  labs(title = 'Rejection Rate by P-value Threshold', 
       x = 'p-value threshold', y = 'rejection rate',
       color = 'p-val type') +
  facet_grid(rows = vars(type))
ggsave(filename = sprintf("%s/all_qqunif01.pdf", save_folder),
       height = 6, width = 5)


# Fig 4: histogram of p-values by p-values (cutoff at [0,1])
activepvalstall$pvaltype_forlabel = activepvalstall$pvaltype
levels(activepvalstall$pvaltype_forlabel) =
  c("Proxy"=TeX("Proxy"),
    "True"=TeX("True"),
    "Independent" =TeX("Independent"),
    "Arb Dep ($\\gamma$=0.25)"   =TeX("Arb Dep ($\\gamma$=0.25)"),
    "Arb Dep ($\\gamma$=0.50)"   =TeX("Arb Dep ($\\gamma$=0.50)"),
    "Arb Dep ($\\gamma$=0.75)"   =TeX("Arb Dep ($\\gamma$=0.75)"))
ggplot(activepvalstall, 
       aes(x = pval, fill = pvaltype)) +
  geom_histogram(aes(y = after_stat(density)), color = 'black', breaks = seq(0, 1, by = .1)) +
  coord_cartesian(xlim= c(0, 1)) +
  scale_x_continuous(breaks = c(0, .25, .5, .75, 1), labels = c('0', '.25', '.5', '.75', '1')) +
  scale_fill_manual(values = pvaltype_colors, labels = lapply(levels(activepvalstall$pvaltype), latex2exp::TeX)) +
  labs(title = 'Histogram of p-values', 
       x = 'p-value', y = 'density', fill = 'p-val type') +
  facet_grid(rows = vars(type), cols = vars(pvaltype_forlabel), scales = 'free_y', labeller=label_parsed) +
  theme(axis.text.x = element_text(size = 10), panel.spacing = unit(.05, units = 'cm'))
  
ggsave(filename = sprintf("%s/all_hist01.pdf", save_folder),
       height = 5, width = 12)


# TODO: Fig 10 fig:arbdep-papalexi



# (A)
arbdeptall$type = factor(arbdeptall$type, levels = c('negative', 'positive'), labels = c('Null', 'Alternative'))
arbdeptall$pvaltype = factor(arbdeptall$pvaltype)
arbdeptall$pvaltype_forlabel = arbdeptall$pvaltype
levels(arbdeptall$pvaltype_forlabel) =
  c("Arb Dep ($\\gamma$=0.25)"   =TeX("$\\gamma$=0.25"),
    "Arb Dep ($\\gamma$=0.50)"   =TeX("$\\gamma$=0.50"),
    "Arb Dep ($\\gamma$=0.75)"   =TeX("$\\gamma$=0.75"))


ggplot(arbdeptall, 
       aes(x = pval, fill = pvaltype)) +
  geom_histogram(aes(y = after_stat(density)), color = 'black', breaks = seq(0, 20, by = .2)) +
  coord_cartesian(xlim= c(0, 4)) +
  scale_x_continuous(breaks = c(0, 1, 2, 3, 4)) +
  scale_fill_manual(values = pvaltype_colors[-(1:3)], labels = lapply(levels(arbdeptall$pvaltype), latex2exp::TeX), guide="none") +
  labs(title = 'Histogram of Arbitrary Dependence Active p-values', 
       x = 'p-value', y = 'density', fill = 'p-val type') +
  facet_grid(rows = vars(type), cols = vars(pvaltype_forlabel), scales = 'free_y', labeller=label_parsed) +
  theme(axis.text.x = element_text(size = 10), panel.spacing = unit(.05, units = 'cm'))

ggsave(filename = sprintf("%s/gamma_histogram.pdf", save_folder),
       height = 4, width = 6)


# (B)
gamma_lab_df = data.frame(pvaltype = c("Arb Dep (\\gamma=0.25)", "Arb Dep (\\gamma=0.50)", "Arb Dep (\\gamma=0.75)"),
                          gamma = c('.25', '.50', '.75'))

ggplot(merge(arbdeptall, gamma_lab_df, by = 'pvaltype') |> group_by(type, pvaltype, gamma) |> reframe(pval=sort(pval), rejection_rate = (1:n())/n()),
       aes(x = pval, y = rejection_rate, color = factor(gamma))) +
  geom_abline(slope = 1, intercept = 0) +
  geom_point(size = 1, key_glyph = ggplot2::draw_key_rect) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, .25, .5, .75, 1), labels = c('0', '.25', '.5', '.75', '1')) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_color_manual(values = pvaltype_colors[-(1:3)]) +
  labs(title = 'Rejection Rate by P-value Threshold', 
       x = 'p-value threshold', y = 'rejection rate',
       color = TeX("  $\\gamma$")) +
  facet_grid(cols = vars(type)) +
  guides(color=guide_legend(override.aes = list(size=2))) +
  theme(legend.margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "pt"))
ggsave(filename = sprintf("%s/gamma_qqunif01.pdf", save_folder),
       height = 4, width = 6)



# (C)
arbdep_queryprob_tall$pvaltype = factor(arbdep_queryprob_tall$pvaltype)
arbdep_queryprob_tall$pvaltype_forlabel = arbdep_queryprob_tall$pvaltype
levels(arbdep_queryprob_tall$pvaltype_forlabel) =
  c("Arb Dep ($\\gamma$=0.25)"   =TeX("$\\gamma$=0.25"),
    "Arb Dep ($\\gamma$=0.50)"   =TeX("$\\gamma$=0.50"),
    "Arb Dep ($\\gamma$=0.75)"   =TeX("$\\gamma$=0.75"))


ggplot(arbdep_queryprob_tall, 
       aes(x = queryprob, fill = pvaltype)) +
  geom_histogram(aes(y = after_stat(density)), color = 'black', breaks = seq(0, 1, by = .05)) +
  coord_cartesian(xlim= c(0, 1)) +
  scale_x_continuous(breaks = c(0, .25, .5, .75, 1), labels = c('0', '.25', '.5', '.75', '1')) +
  scale_fill_manual(values = pvaltype_colors[-(1:3)], labels = lapply(levels(arbdep_queryprob_tall$pvaltype), latex2exp::TeX), guide="none") +
  labs(title = 'Histogram of Probability of Querying True', 
       x = 'Probability of Querying True', y = 'density', fill = 'p-val type') +
  facet_grid(rows = vars(type), cols = vars(pvaltype_forlabel), scales = 'free_y', labeller=label_parsed) +
  theme(axis.text.x = element_text(size = 10), panel.spacing = unit(.05, units = 'cm'), 
        # panel.border = element_blank(), axis.line.y = element_line(linewidth = .2)
        )

ggsave(filename = sprintf("%s/gamma_queryprob.pdf", save_folder),
       height = 4, width = 6)













# (D)
# Roughly calculate the runtimes using these times for proxy, true (ignore est dens) 
# (after already estimating null density. calc time for testing 'new' test)
t_proxy = .00455 # sec
t_true = 34.35 # sec
# t_est_null_density = 56 # sec
arbdep_queryprob_tall$runtime = t_proxy + arbdep_queryprob_tall$queryprob * t_true
# dat_text <- data.frame(
#   pvaltype = "Arb Dep ($\\gamma$=0.25)",
#   type = "negative",
#   label='testing'
# )

ggplot(arbdep_queryprob_tall, 
       aes(x = runtime, fill = pvaltype)) +
  geom_histogram(aes(y = after_stat(density)), color = 'black', breaks = seq(0, 40, by = 2)) +
  # geom_text(data = dat_text, mapping = aes(x=-Inf, y=-Inf, label=label), hjust   = -0.1, vjust   = -1) +
  geom_vline(aes(xintercept = t_proxy), color = "#324aad", linewidth = .8, alpha = .8, linetype = 'solid') +
  # geom_text(aes(x=0.5, y = .1, label = 'proxy', hjust = 0), color = 'black', size = 10) +
  geom_vline(aes(xintercept = t_true), color = "#139355", linewidth = .8, alpha = .8, linetype = 'solid') +
  # geom_text(aes(x=35, y = .1, label = 'true', hjust = 1), color = 'black', size = 10) +
  coord_cartesian(xlim= c(0, 35)) +
  scale_x_continuous(breaks = c(0, 15, 30)) +
  scale_fill_manual(values = pvaltype_colors[-(1:3)], labels = lapply(levels(arbdep_queryprob_tall$pvaltype), latex2exp::TeX), guide="none") +
  labs(title = 'Histogram of Runtimes for New Active Test', 
       x = 'time (s)', y = 'density', fill = 'p-val type') +
  facet_grid(rows = vars(type), cols = vars(pvaltype_forlabel), scales = 'free_y', labeller=label_parsed) +
  theme(axis.text.x = element_text(size = 10), panel.spacing = unit(.05, units = 'cm'))

ggsave(filename = sprintf("%s/gamma_runtime.pdf", save_folder),
       height = 4, width = 6)






# trash
if(F) {

  ggplot(arbdep_queryprob_tall,
         aes(x = pvaltype, y = runtime)) +
    geom_boxplot()
  
  
}
