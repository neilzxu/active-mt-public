##############################################
# Simulation estimating null density with 
# simple local polynomial (package lpdens) Cattaneo, Jansson, and Ma, 2019 
# additionally consider varying correlation values and scaling factors s
# (nonzero correlation violates independence assumption,
#  and scaling factor increases chance of querying)
##############################################
library(dplyr)


library(ggplot2)


library(lpdensity)

ggplot2::theme_set(theme_bw() +
                     theme(plot.title = element_text(hjust = .5) # ,
                           # strip.background = element_rect(fill='white'), 
                           # panel.grid.minor = element_blank(),
                           # panel.grid.major = element_blank()
                           ))
myPalette = 'Dark2'
scalings <- seq(.25, 1, length.out = 4)
scalings_colors <- RColorBrewer::brewer.pal(n = length(scalings) + 2, name = "BuPu")[-(1:2)]
type_colors <- c("springgreen3", scalings_colors, "brown2")

set.seed(58240)


# set working dir to current file location
source('../utils/twoStepHypothesisUtils.R')


save_folder = '../plots/simBeta_lpdens/sim'
dir.create(save_folder, recursive = TRUE)

# parameters for distribution of T1, T2 for null, alt
# N_null, N_alt, nullT1Shape1, nullT1Shape2, altT1Shape1, altT1Shape2, altT2Shape1, altT2Shape2
paramsdf = matrix(c(# Inflated Null, different Alts
  5000, 1000, .5,  1,  5,  2, .2,  1, # null inflated, alt very deflated, ?? T2 power
  5000, 1000, .5,  1,  5,  5, .2,  1, # null inflated, alt medium deflated, ?? T2 power
  1000, 1000, .5,  1,  2,  5, .2,  1, # null inflated, alt slightly deflated, ?? alt T2 power
  5000, 1000, .5,  1, .5,  1, .2,  1, # null inflated,=alt inflated, ?? T2 power
  5000, 1000, .5,  1, .2,  1, .2,  1, # null inflated, alt inflated= ?? T2 power
  5000, 1000, .5,  1, .1,  1, .2,  1, # null inflated,=alt very inflated, ?? T2 power
  # Very Inflated Null, diff alts
  5000, 1000, .2,  1,  2,  5, .2,  1, # null very inflated, alt slightly deflated, ?? alt T2 power (some very small q)
  5000, 1000, .2,  1, .2,  1, .2,  1, # null very inflated,=alt inflated=, ?? alt T2 power (some very small q)
  # Slightly Deflated Null, diff alts
  5000, 1000,  2,  5,  2,  5, .2,  1, # null slightly deflated,=alt slightly deflated, ?? alt T2 power (some very small q)
  5000, 1000,  2,  5, .2,  1, .2,  1, # null slightly deflated, alt inflated=, ?? alt T2 power (some very small q)
  # Perfect Unif Null, diff alts
  5000, 1000, 1,  1,  2,  5, .2,  1, # null unif, alt slightly deflated, ?? alt T2 power
  5000, 1000, 1,  1, .2,  1, .2,  1 # null unif, alt good =T2, ?? alt T2 power
), 
byrow = TRUE, ncol = 8) |> as.data.frame()
colnames(paramsdf) = c('N_null', 'N_alt', 'nullT1Shape1', 'nullT1Shape2', 
                       'altT1Shape1',  'altT1Shape2', 
                       'altT2Shape1',  'altT2Shape2')






# for(i in 1:nrow(paramsdf)) {
# for(i in c(1, 2, 3, 4)) {
for(i in c(3)) {
  # i = 3



save_folder_i = sprintf('%s/setting=%02d/', save_folder, i)
dir.create(save_folder_i, recursive = TRUE, showWarnings = FALSE)
dir.create(sprintf('%ssimsetup/', save_folder_i), recursive = TRUE, showWarnings = FALSE)
dir.create(sprintf('%sscaling/', save_folder_i), recursive = TRUE, showWarnings = FALSE)

params = as.list(paramsdf[i, ])

# null p-values to estimate density on
dfsim_null0 = sim2StepHypTestBeta(N_null=params$N_null*.25, N_alt=2,
                                  nullT1Shape1=params$nullT1Shape1, nullT1Shape2=params$nullT1Shape2,
                                  altT1Shape1= params$altT1Shape1,  altT1Shape2= params$altT1Shape2,
                                  altT2Shape1= params$altT2Shape1,  altT2Shape2= params$altT2Shape2,
                                  scale = 1) |> filter(test == 'null')

# null p-values to 'correct' for with 2StepHypTesting
dfsim = sim2StepHypTestBeta(N_null=params$N_null, N_alt=params$N_alt,
                            nullT1Shape1=params$nullT1Shape1, nullT1Shape2=params$nullT1Shape2,
                            altT1Shape1= params$altT1Shape1,  altT1Shape2= params$altT1Shape2,
                            altT2Shape1= params$altT2Shape1,  altT2Shape2= params$altT2Shape2,
                            scale = 1)

lpdensResult = lpdensity::lpdensity(data = dfsim_null0$x, bwselect = "imse-dpi", grid = seq(from = 0, to = 1, length.out = 1000))
myDensEstimate <- makeGetDensityEstimate(lpdensResult$Estimate)

# add estimated
dfsim$estqx = myDensEstimate(dfsim$x)

# ggplot(dfsim) +
#   geom_line(aes(x = x, y = nullqx)) +
#   geom_line(aes(x = x, y = estqx), color = 'blue') +
#   scale_y_continuous(limits = c(0, 100))


set.seed(12233445)
axestqx = create_ax(-min(dfsim$estqx)) # L = min of estimated dens
dfsim$estax = axestqx(dfsim$estqx)
dfsim$estaudited = rbinom(n = nrow(dfsim), size = 1, prob = dfsim$estax)
dfsim$estfinalp  = (1 - dfsim$estaudited) * dfsim$x + (dfsim$estaudited) * dfsim$x2








# =============== Line Plots of Densities (known) ================================
seq01 = seq(from = 0.01, to = .99, length.out = 100)
simdensities = rbind(data.frame(test     = 'Null', 
                                pvaltype = 'Biased',
                                p        = seq01, 
                                density  = dbeta(x = seq01, shape1 = params$nullT1Shape1, shape2 = params$nullT1Shape2),
                                cdf      = qbeta(seq01, shape1 = params$nullT1Shape1, shape2 = params$nullT1Shape2)),
                     data.frame(test     = 'Null', 
                                pvaltype = 'Unbiased',
                                p        = seq01, 
                                density  = dbeta(x = seq01, shape1 = 1, shape2 = 1),
                                cdf      = qbeta(seq01, shape1 = 1, shape2 = 1)),
                     data.frame(test     = 'Alternative', 
                                pvaltype = 'Biased',
                                p        = seq01, 
                                density  = dbeta(x = seq01, shape1 = params$altT1Shape1, shape2 = params$altT1Shape2),
                                cdf      = qbeta(seq01, shape1 = params$altT1Shape1, shape2 = params$altT1Shape2)),
                     data.frame(test     = 'Alternative', 
                                pvaltype = 'Unbiased',
                                p        = seq01, 
                                density  = dbeta(x = seq01, shape1 = params$altT2Shape1, shape2 = params$altT2Shape2),
                                cdf      = qbeta(seq01, shape1 = params$altT2Shape1, shape2 = params$altT2Shape2))) |>
              mutate(test = factor(test, levels = c('Null', 'Alternative')))



# plot of densities
ggplot(simdensities,
       aes(x = p, y = density, color = test, linetype = pvaltype)) +
  geom_line(linewidth = 1) +
  scale_color_brewer(palette=myPalette) +
  labs(title = 'Density of Simulated p-values',
       x = 'p-value', y = 'density',
       color = 'test type', linetype = 'p-val type') +
  theme(legend.position = c(.8, .65),
        legend.background = element_rect(color = 'black'), 
        panel.grid = element_blank())
ggsave(sprintf('%s/simsetup/sim_densities.pdf', save_folder_i),
       height = 4, width = 4)

# qq plot against Unif(0,1)
ggplot(simdensities,
       aes(x = cdf, y = p, color = test, linetype = pvaltype)) +
  geom_line(linewidth = 1) +
  scale_color_brewer(palette=myPalette) +
  labs(title = 'QQ-Plot of Sim p-vas vs Unif(0,1)',
       x = 'p-value', y = 'Unif(0,1)',
       color = 'test type', linetype = 'p-val type') +
  theme(legend.position = c(.8, .3),
        legend.background = element_rect(color = 'black'))
ggsave(sprintf('%s/simsetup/sim_qqplot.pdf', save_folder_i),
       height = 4, width = 4)


# qqplot(runif(100), rbeta(100, .5, 1));abline(a = 0, b = 1) # checking axis order




# =============== Histograms of Marginal Distns ================================
# expected query fractions across all evaluation tests
num_retestedest = dfsim$estax |> mean() # ~ .53 audited expected # actually: dfsim$estaudited |> mean()
num_retested    = dfsim$ax |> mean()

pvals = rbind(dfsim |> select(test,         x) |> rename('pval' = x) |> mutate(pvaltype = 'Proxy'),
              dfsim |> select(test,        x2) |> rename('pval' = x2) |> mutate(pvaltype = 'True'),
              dfsim |> select(test,    finalp) |> rename('pval' = finalp) |> 
                              mutate(pvaltype =sprintf('Active (known) \n[%2.f%% queried]'    , num_retested   *100)),
              dfsim |> select(test, estfinalp) |> rename('pval' = estfinalp) |> 
                              mutate(pvaltype = sprintf('Active (est dens) \n[%2.f%% queried]', num_retestedest*100))) |>
  mutate(pvaltype = factor(pvaltype, levels = c('Proxy', 'True', 
                                                sprintf('Active (known) \n[%2.f%% queried]'   , num_retested   *100),
                                                sprintf('Active (est dens) \n[%2.f%% queried]', num_retestedest*100))))




ggplot(pvals, aes(x = pval, fill = test)) +
  geom_histogram(breaks = seq(0, 1, length.out = 25)) +
  # facet_grid(rows = vars(test), cols = vars(pvaltype), scales = 'free') +
  ggh4x::facet_grid2(rows = vars(test),
                     cols = vars(pvaltype), 
                     scales = 'free_y', independent = 'y') + 
  labs(title = 'Histogram of p-values',
       x = 'p-values') +
  scale_fill_brewer(palette=myPalette) +
  scale_color_brewer(palette=myPalette) +
  scale_y_continuous(expand = c(0, 0, .05, .05)) +
  scale_x_continuous(expand = c(0, 0, 0, 0)) +
  theme(legend.position = 'none')
ggsave(sprintf('%s/simsetup/sim_pvalhist.pdf', save_folder_i),
       height = 4, width = 10)

pvaltypecolors = c('#d93c00', '#1b9e5a', '#7570b3', '#aa84c6') # colors: c('red', 'green', 'purple', 'light purple')
pvaltypecolors = c('#d93c00', '#1b9e5a', '#1610c9', '#337bce') # colors: c('red', 'green', 'blue', 'light blue')
# ggplot(pvals, aes(sample = pval, color = pvaltype)) +
ggplot(pvals |> group_by(test, pvaltype) |> arrange(pval) |> mutate(rej_rate = 1:n() / n()), 
       aes(x = pval, y = rej_rate, color = pvaltype)) +  
  geom_abline(aes(intercept = 0, slope = 1)) +
  geom_line(alpha = .8, linewidth = .8) +
  # geom_qq(distribution = stats::qunif, geom = 'line', linewidth = 1.4, alpha = .8) +
  # coord_flip() +
  ggh4x::facet_grid2(rows = vars(test),
                     # cols = vars(pvaltype), 
                     scales = 'free_y', independent = 'y',
                     labeller = as_labeller(c('null'='Null',
                                               'alt'='Alternative'))) + 
  scale_color_manual(values = pvaltypecolors) +
  labs(title = 'rejection rate by p-value threshold',
       x = 'p-value threshold', y = 'rejection rate', 
       color = 'p-value type') +
  theme_bw() +
  theme(# legend.position = c(.7, .1),
        legend.position = 'right',
        # legend.background = element_rect(color = 'black'),
        legend.key.size = unit(.4, "cm"),
        legend.title = element_text(size = 15, hjust = .1),
        legend.text = element_text(size = 12, margin = margin(t = 4, r = 0, b = 4, l = 4)),
        panel.grid = element_blank(), 
        strip.background = element_rect(fill = 'white'),
        plot.title = element_text(size = 20, hjust = .3),
        axis.title = element_text(size = 15),
        axis.text  = element_text(size = 12),
        strip.text = element_text(size = 15),
        plot.margin = unit(c(.1, .1, .1, .1), "cm"))
ggsave(sprintf('%s/simsetup/sim_pvalqqplot.pdf', save_folder_i),
       height = 5, width = 5.4, scale = 1)



# =============== Scaling Simulation ===========================================
# ------------------------------------------------------------------------------

# === Scaling Setup ===
# ---------------------
l <- dfsim |>
  dplyr::filter(test == "null") |>
  pull(nullqx) |>
  min() - .01 # find the lower bound using only null
# l = min(dfsim$estqx)

# prop significant at diff cutoff vals (fpr for null, power for alt)
pvals_nullt1 <- dfsim |>dplyr::filter(test == "null") |>dplyr::pull(x)  |> sort()
pvals_nullt2 <- dfsim |>dplyr::filter(test == "null") |>dplyr::pull(x2) |> sort()
pvals_altt1  <- dfsim |> dplyr::filter(test == "alt") |>dplyr::pull(x)  |> sort()
pvals_altt2  <- dfsim |> dplyr::filter(test == "alt") |>dplyr::pull(x2) |> sort()

scalingsimpower <- data.frame(
  test = c(
    rep("null", times = 2 * length(pvals_nullt1)),
    rep("alt", times = 2 * length(pvals_altt1))
  ),
  type = c(
    rep("t1", times = length(pvals_nullt1)),
    rep("t2", times = length(pvals_nullt1)),
    rep("t1", times = length(pvals_altt1)),
    rep("t2", times = length(pvals_altt1))
  ),
  alpha = c(
    pvals_nullt1, pvals_nullt2,
    pvals_altt1, pvals_altt2
  ),
  propsignificant = c(
    calc_propsignificant(pvals_nullt1),
    calc_propsignificant(pvals_nullt2),
    calc_propsignificant(pvals_altt1),
    calc_propsignificant(pvals_altt2)
  )
)
scalingsim <- NULL
propaudit_null <- c()
propaudit_alt <- c()
nullidx <- which(dfsim$test == "null")
altidx <- which(dfsim$test == "alt")
for (j in 1:length(scalings)) {
  axls <- create_ax(-scalings[j] * l) # create a(x) fn
  # ax <- axls(dfsim$estqx) # audit probabilities (estimated)
  ax <- axls(dfsim$nullqx) # audit probabilities (knon)
  ax <- pmax(.001, ax) # force small lower bound on audit prob
  finalp <- mapply(FUN = audit, x = dfsim$x, auditprob = ax, x2 = dfsim$x2) # audit
  
  # auditprobs[, j] = ax
  # finalpvals[ ,j] = finalp
  scalingsim <- rbind(
    scalingsim,
    data.frame(
      test = dfsim$test,
      scaling = scalings[j],
      type = sprintf("s=%0.2f", scalings[j]),
      x = dfsim$x,
      ax = ax,
      finalp = finalp
    )
  )
  # scalingsim = rbind(scalingsimfixx,
  #                    data.frame(# test    = dfsim$test,
  #                               scaling = scalings[j],
  #                               type    = sprintf('s=%0.2f', scalings[j]),
  #                               x       = x,
  #                               ax      = ...))
  
  
  
  pvals_nullfinal <- finalp[nullidx] |> sort()
  pvals_altfinal <- finalp[altidx] |> sort()
  
  scalingsimpower <- rbind(
    scalingsimpower,
    data.frame(
      test = c(
        rep("null", times = length(pvals_nullfinal)),
        rep("alt", times = length(pvals_altfinal))
      ),
      type = sprintf("s=%0.2f", scalings[j]),
      alpha = c(
        pvals_nullfinal,
        pvals_altfinal
      ),
      propsignificant = c(
        calc_propsignificant(pvals_nullfinal),
        calc_propsignificant(pvals_altfinal)
      )
    )
  )
  
  # prop audited
  propaudit_null <- c(propaudit_null, ax[nullidx] |> mean())
  propaudit_alt <- c(propaudit_alt, ax[altidx] |> mean())
  
  # p-value results from using the same prop and final p-values, but now uses
}

scalingsim <- scalingsim |>
  dplyr::mutate(
    test = factor(test, levels = c("null", "alt")),
    type = factor(type, levels = sprintf("s=%0.2f", scalings))
  )
scalingsimpower <- scalingsimpower |>
  dplyr::mutate(
    test = factor(test, levels = c("null", "alt")),
    type = factor(type, levels = c("t2", sprintf("s=%0.2f", scalings), "t1"))
  )

#' fn getting the proportion audited based on observed
#' propaudit_null and propaudit_alt
getPropAudited <- function(palt) {
  (1 - palt) * propaudit_null + palt * propaudit_alt
}


prop_audited_50 = getPropAudited(.5)

# === Scaling Plots ===
# ---------------------

# prop significant plots (fpr for nulls, and power for alts)
library(latex2exp)



p_value_labels = list('t2'     = TeX(r'(true    \[100% queried\])'),
                      's=0.25' = TeX(sprintf(r'($\eta$=0.25 \[%2.f%% queried\])', prop_audited_50[1]*100)),
                      's=0.50' = TeX(sprintf(r'($\eta$=0.50 \[%2.f%% queried\])', prop_audited_50[2]*100)),
                      's=0.75' = TeX(sprintf(r'($\eta$=0.75 \[%2.f%% queried\])', prop_audited_50[3]*100)),
                      's=1.00' = TeX(sprintf(r'($\eta$=1.00 \[%2.f%% queried\])', prop_audited_50[4]*100)),
                      't1'     = TeX(        r'(proxy      \[0% queried\])'))
types = names(p_value_labels)
type_labeller_fn <- function(type) {
  p_value_labels[[type]]
}

ggplot(scalingsimpower, 
       aes(x = alpha, y = propsignificant, color = type)) +
  geom_abline(aes(slope = 1, intercept = 0), color = 'black') +
  geom_line(alpha = .8, linewidth = 1.4) +
  scale_color_manual(values = type_colors ,
                     labels = lapply(types, type_labeller_fn)
                     # label = as_labeller(c('t2' = 'true', 
                     #                       's=0.25' = sprintf('s=0.25\n[%2.f%% queried]', prop_audited_50[1]*100),
                     #                       's=0.50' = sprintf('s=0.50\n[%2.f%% queried]', prop_audited_50[2]*100),
                     #                       's=0.75' = sprintf('s=0.75\n[%2.f%% queried]', prop_audited_50[3]*100),
                     #                       's=1.00' = sprintf('s=1.00 (active) \n[%2.f%% queried]', prop_audited_50[4]*100),
                     #                       't1' = 'proxy'))
                     ) +
  scale_linetype(guide = "none") +
  facet_grid(cols = vars(test), labeller = as_labeller(c('null'='Null',
                                                          'alt'='Alternative'))) +
  labs(title = "rejection rate by p-value threshold",
       color = "p-value type",
       x = 'p-value threshold', y ='rejection rate') +
  theme(# legend.position = c(.87, .3),
        legend.position = 'right',
        # legend.background = element_rect(color = 'black'),
        legend.key.size = unit(.4, "cm"),
        legend.title = element_text(size = 15, hjust = 0),
        legend.text = element_text(size = 12, margin = margin(t = 4, b = 4, l = 4, r = 0)), 
        strip.background = element_rect(fill='white'),
        panel.grid = element_blank(),
        plot.title = element_text(size = 23, hjust = .5),
        axis.title = element_text(size = 20),
        axis.text  = element_text(size = 12),
        strip.text = element_text(size = 17),
        plot.margin = unit(c(.1, .1, .1, .1), "cm"))

ggsave(sprintf('%s/scaling/scaling_qqplot.pdf', save_folder_i),
       height = 4.5, width = 10.5)


# testing latex2exp
# x = seq(0, 4, length.out = 100)
# alpha = 0:5
# data = data.frame(alpha = rep(alpha, each= length(x)), 
#                   v = c(x^alpha[1], x^alpha[2], x^alpha[3], x^alpha[4], x^alpha[5], x^alpha[6]),
#                   x = rep(x, times = length(alpha)))
# type_labeller_fn <- function(alpha) {
#   TeX(sprintf(r'($alpha=%d$)', alpha))
# }
# ggplot(data, aes(x = x, y = v, color = as.factor(alpha))) +
#   geom_line() +
#   coord_cartesian(ylim = c(-1, 10)) +
#   scale_color_discrete(labels = lapply(alpha, type_labeller_fn))




# auditing probability (same for both nulls/alts)
scalings_types_labels = list(
                      's=0.25' = TeX(sprintf(r'($\eta$=0.25 \[%2.f%% queried\])', prop_audited_50[1]*100)),
                      's=0.50' = TeX(sprintf(r'($\eta$=0.50 \[%2.f%% queried\])', prop_audited_50[2]*100)),
                      's=0.75' = TeX(sprintf(r'($\eta$=0.75 \[%2.f%% queried\])', prop_audited_50[3]*100)),
                      's=1.00' = TeX(sprintf(r'($\eta$=1.00 (active) \[%2.f%% queried\])', prop_audited_50[4]*100)))
scalings_types = names(scalings_types_labels)
scalings_types_labeller_fn <- function(type) {
  scalings_types_labels[[type]]
}


ggplot(scalingsim |> mutate(type = factor(type, levels = scalings_types)),
       aes(x = x, y = ax, color = type, group = type)) +
  geom_line(linewidth = 1.4) +
  # facet_grid(vars(test), scale = 'free_y') + 
  labs(title = "query probability by proxy p-value",
       color = "scaling factor",
       x = "proxy p-value", y = "query probability") +
  scale_color_manual(values = scalings_colors,
                     labels = lapply(scalings_types, scalings_types_labeller_fn)
                     # label = as_labeller(c('t2' = 'true',
                     #                       's=0.25' = 's=0.25',
                     #                       's=0.50' = 's=0.50',
                     #                       's=0.75' = 's=0.75',
                     #                       's=1.00' = 's=1 (active)',
                     #                       't1' = 'proxy'))
                     ) +
  theme(# legend.position = c(.235, .185),
        legend.position = 'right', 
        legend.background = element_rect(),
        legend.key.size = unit(.4, "cm"),
        legend.title = element_text(size = 15, hjust = .5),
        legend.text = element_text(size = 12),
        panel.grid = element_blank(),
        plot.title = element_text(size = 25, hjust = .5),
        axis.title = element_text(size = 20),
        axis.text  = element_text(size = 12),
        strip.text = element_text(size = 15),
        plot.margin = unit(c(.1, .1, .1, .1), "cm"))

ggsave(sprintf('%s/scaling/scaling_retestprob.pdf', save_folder_i),
       height = 5, width = 8) # width = 5.5)






prop_alt = seq(from = 0, to = 1, by = .05)
scaling_retested = sapply(X = prop_alt,
                          FUN = getPropAudited) |> t() |> data.frame()
colnames(scaling_retested) = scalings
scaling_retested$prop_alt = prop_alt
scaling_retested = reshape2::melt(data = scaling_retested, id.vars = 'prop_alt', 
                                  variable.name = 'scaling', value.name = 'prop_retested')


ggplot(scaling_retested,
       aes(x = prop_alt, y = prop_retested, color = scaling)) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = scalings_colors,
                     label = as_labeller(c('t2'   = 'true', 
                                           '0.25' = 's=0.25',
                                           '0.5'  = 's=0.50',
                                           '0.75' = 's=0.75',
                                           '1'    = 's=1 (active)',
                                           't1'   = 'proxy'))) +
  labs(title = 'Expected Query Fraction by Alternative Proportion',
       x = 'proportion alt',
       y = 'expected query fraction') +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1))

ggsave(sprintf('%s/scaling/scaling_retest_by_propalt.pdf', save_folder_i),
       height = 5, width = 5.5)








}



