##############################################
# Simulation estimating null density with 
# simple local polynomial (package lpdens) Cattaneo, Jansson, and Ma, 2019 
##############################################
library(dplyr)
library(ggplot2)


library(lpdensity)

ggplot2::theme_set(theme_bw() +
                     theme(plot.title = element_text(hjust = .5),
                           strip.background = element_rect(fill='white'), 
                           panel.grid.minor = element_blank(),
                           panel.grid.major = element_blank()))
myPalette = 'Dark2'

set.seed(58240)


# set working dir to current file location
source('../utils/twoStepHypothesisUtils.R')


save_folder = '../plots/simBeta_lpdens/sim'
dir.create(save_folder)

# parameters for distribution of T1, T2 for null, alt
# N_null, N_alt, nullT1Shape1, nullT1Shape2, altT1Shape1, altT1Shape2, altT2Shape1, altT2Shape2
paramsdf = matrix(c(# Inflated Null, different Alts
  5000, 1000, .5,  1,  5,  2, .2,  1, # null inflated, alt very deflated, ?? T2 power
  5000, 1000, .5,  1,  5,  5, .2,  1, # null inflated, alt medium deflated, ?? T2 power
  5000, 1000, .5,  1,  2,  5, .2,  1, # null inflated, alt slightly deflated, ?? alt T2 power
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
#   
# }

i = 3

for(i in c(1, 2, 3, 4, 7, 8)) {
# for(i in c(2, 3)) {
# for(i in c(5)) {
  save_folder_i = sprintf('%s/setting=%02d/', save_folder, i)
  dir.create(save_folder_i, recursive = TRUE, showWarnings = FALSE)
  
  
  params = as.list(paramsdf[i, ])
  
  # null p-values to estimate density on
  dfsim_null0 = sim2StepHypTestBeta(N_null=params$N_null, N_alt=2,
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
  
  
  
  
  
  # dfsim_null0$x |> hist(breaks = seq(0, 1, length.out = 100))
  # 
  # lpdensity::lpdensity()
  # est1 = lpdensity::lpdensity(data = dfsim_null0$x, bwselect = "imse-dpi", grid = seq(from = 0, to = 1, length.out = 1000))
  # summary(est1)
  # 
  # 
  # # Report results for a subset of grid points
  # summary(est1, grid=est1$Estimate[4:10, "grid"])
  # summary(est1, gridIndex=4:10)
  # # Plot the estimates and confidence intervals
  # plot(est1, legendTitle="My Plot", legendGroups=c("X"))
  # set.seed(42) # fix the seed for simulating critical values
  # plot(est1, alpha=0.01, CIuniform=TRUE, legendTitle="My Plot", legendGroups=c("X"))
  # 
  # plot(est1, legendTitle="My Plot", legendGroups=c("X"),
  #      hist=TRUE, histData=dfsim_null0$x, histBreaks=seq(-1.5, 1.5, 0.25))
  # 
  # est1$Estimate
  # predict(est1, .3) # no predict fn
  # # point estimates are
  # est1$Estimate[, c('grid', 'f_p')]
  # lpdensEstimate = est1$Estimate
  
  
  
  #' #' @param lpdensEstimate (matrix) result from lpdens call with (result)$Estimate
  #' #' @examples 
  #' #' est1 = lpdensity::lpdensity(data = dfsim_null0$x, bwselect = "imse-dpi", grid = seq(from = 0, to = 1, length.out = 1000))
  #' #' myDensEstimate <- makeGetDensityEstimate(est1$Estimate)
  #' makeGetDensityEstimate <- function(lpdensEstimate) {
  #'   #' to get estimates, we just take the closest grid point (close enough hopefully)
  #'   #' @param x (numeric) between 0,1 to get the estimated density at f(x)
  #'   getDensityEstimate <- function(x) {
  #'     lpdensEstimate[base::findInterval(x, lpdensEstimate[,'grid']), 'f_p']
  #'   }
  #'   
  #'   return(getDensityEstimate)
  #' }
  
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
  
  
  # important columns:
  # x          - original p-value
  # x2         - unbiased/corrected p-values (unif(0,1) for null) 
  # estqx      - estimated density based on separate dataset
  # estax      - audit prob based on estimated density (and constant c = -L = -min(est dens))
  # estaudited - 0/1 where 1 = audited, 0 = not audited
  # estfinalp  - final p-value after 2 step procedure
  
  
  
  ggplot(dfsim, aes(x = x, fill = test)) +
    geom_histogram(breaks = seq(0, 1, length.out = 25)) +
    facet_grid(rows = vars(test), scales = 'free') +
    labs(title = 'Histogram of Biased T1 p-values') +
    scale_fill_brewer(palette=myPalette) +
    scale_color_brewer(palette=myPalette) +
    scale_y_continuous(expand = c(0, 0, .05, .05)) +
    scale_x_continuous(expand = c(0, 0, 0, 0)) +
    theme(legend.position = 'none')
  
  
  ggplot(dfsim, aes(x = x2, fill = test)) +
    geom_histogram(breaks = seq(0, 1, length.out = 25)) +
    facet_grid(rows = vars(test), scales = 'free') +
    labs(title = 'Histogram of UnBiased T2 p-values') +
    scale_fill_brewer(palette=myPalette) +
    scale_color_brewer(palette=myPalette) +
    scale_y_continuous(expand = c(0, 0, .05, .05)) +
    scale_x_continuous(expand = c(0, 0, 0, 0)) +
    theme(legend.position = 'none')
  
  
  ggplot(dfsim, aes(x = finalp, fill = test)) +
    geom_histogram(breaks = seq(0, 1, length.out = 25)) +
    facet_grid(vars(test), scale = 'free_y') +
    labs(title = 'Histogram of Final p-values',
         x = 'p-value') +
    scale_fill_brewer(palette=myPalette) +
    scale_color_brewer(palette=myPalette) +
    scale_y_continuous(expand = c(0, 0, .05, .05)) +
    scale_x_continuous(expand = c(0, 0, 0, 0)) +
    theme(legend.position = 'none')
  
  
  ggplot(dfsim, aes(x = estfinalp, fill = test)) +
    geom_histogram(breaks = seq(0, 1, length.out = 25)) +
    facet_grid(vars(test), scale = 'free_y') +
    labs(title = 'Histogram of Final p-values using Estimated Density',
         x = 'p-value') +
    scale_fill_brewer(palette=myPalette) +
    scale_color_brewer(palette=myPalette) +
    scale_y_continuous(expand = c(0, 0, .05, .05)) +
    scale_x_continuous(expand = c(0, 0, 0, 0)) +
    theme(legend.position = 'none')
  
  
  
  
  
  
  
  
  # Compare QQ-Plots to unif
  
  #' @param myTest (string) eg null alt
  #' @param myPvalueType (string)
  get_pval_plotdf <- function(myTest, myPvalueType) {
    # myTest = 'null'; myPvalueType = 'finalp'
    pvals = dfsim |> filter(test == myTest) |> pull(eval(parse(text = myPvalueType))) |> sort()
    data.frame(test = myTest, 
               pvaltype = myPvalueType,
               pvals = pvals,
               theoretical = ppoints(length(pvals)))
  } 
  # get_pval_plotdf('null', 'finalp')
  # get_pval_plotdf('null', 'estfinalp')
  
  
  
  pvalTypeList       = c(         'x',       'x2',   'finalp', 'estfinalp')
  methodAdjustedList = c('unadjusted', 'adjusted', 'adjusted',  'adjusted')
  
  # for nicer labels in plots
  pvalTypeListMap = c(        'x' = 'proxy p-val',
                              'x2' = 'true p-val',
                              'finalp' = 'active p-val (true density)', 
                              'estfinalp' = 'active p-val (estimated density)')
  testTypeMap = c('null' = 'Null',
                  'alt' = 'Alt')
  
  
  
  # collect df
  pvals_df = NULL
  for(type in c('null', 'alt')) {
    for(j in 1:length(pvalTypeList)) {
      pvals_df = rbind(pvals_df, 
                       cbind(get_pval_plotdf(type, pvalTypeList[j]),
                             adjusted    = methodAdjustedList[j]))
    }
  }
  
  pvals_df = pvals_df |>
    mutate(pvals_trans = -log(pvals, base = 10),
           theoretical_trans = -log(theoretical, base = 10)) |> 
    mutate(pvaltype = factor(pvaltype, levels = pvalTypeList)) |>
    mutate(    test = factor(test, levels = c('null', 'alt')))
  dim(pvals_df); head(pvals_df)
  
  # QQ Plot p-value vs Unif(0,1)
  p_pval = ggplot(pvals_df |> filter(test == 'null'), 
                  aes(y = theoretical, x = pvals, group = pvaltype, color = pvaltype, linetype = adjusted)) +
    geom_abline(slope = 1, intercept = 0, 
                # color = 'purple3',
                color = 'black',
                linewidth = 1, alpha = .8) +
    # geom_point(size = 1, alpha = .8) +
    geom_line( linewidth = 1, alpha = .8) +
    scale_color_brewer(palette = myPalette, 
                       # labels = pvalTypeListMap
                       labels = sub(" p-val", "", pvalTypeListMap)) + 
    labs(title = 'QQ Plot of p-values against Unif(0,1)',
         x = 'theoretical Unif(0,1)', y = 'sample p-values',
         color = 'p-value type') +
    theme(legend.position = 'inside', 
          legend.position.inside = c(.78, .3), 
          legend.background = element_blank()) +
    guides(color    = guide_legend(order = 2), 
           linetype = guide_legend(order = 1))
  p_pval
  ggsave(plot = p_pval,
         filename = sprintf('%s/pval_qqplot.pdf', save_folder_i),
         height = 5, width = 5)
  
  #QQ Plot p-value vs Unif(0,1) when transformed -log(pval)
  p_pvaltrans = ggplot(pvals_df  |> filter(test == 'null'), 
                       aes(# x = theoretical, y = pvals,
                         x = theoretical_trans, y = pvals_trans,
                         group = pvaltype, color = pvaltype)) +
    # stat_qq_line(distribution = stats::qunif, color = 'purple', line.p = c(0, 1)) +
    # stat_qq(distribution = stats::qunif, size = 1, alpha = .8) +
    geom_abline(slope = 1, intercept = 0, 
                # color = 'purple3',
                color = 'black', 
                linewidth = 1, alpha = .8) +
    geom_point(size = 1) +
    scale_color_brewer(palette = myPalette,
                       # labels = pvalTypeListMap
                       labels = sub(" p-val", "", pvalTypeListMap)) + 
    labs(title = '-log(p-values) vs -log(Unif(0,1))',
         x = 'theoretical -log(Unif(0,1))', y = 'sample -log(pval)',
         color = 'p-value type') +
    theme(legend.position = 'inside', 
          legend.position.inside = c(.25, .75)) +
    guides(color    = guide_legend(order = 2), 
           linetype = guide_legend(order = 1))
  p_pvaltrans
  ggsave(plot = p_pvaltrans,
         filename = sprintf('%s/pval_qqplot_trans.pdf', save_folder_i),
         height = 5, width = 5)
  
  
  
  
  
  
  p_pvalhist = ggplot(pvals_df, aes(x = pvals, fill = test)) +
    geom_histogram(breaks = seq(0, 1, length.out = 25)) +
    facet_grid(rows = vars(test), cols = vars(pvaltype), scales = 'free',
               labeller = as_labeller(c(pvalTypeListMap, testTypeMap)))  +
    labs(title = 'Histogram of p-values',
         x = 'p-value') +
    scale_fill_brewer(palette=myPalette) +
    scale_color_brewer(palette=myPalette) +
    scale_y_continuous(expand = c(0, 0, .05, .05)) +
    scale_x_continuous(expand = c(0, 0, 0, 0)) +
    theme(legend.position = 'none')
  
  ggsave(plot = p_pvalhist,
         filename = sprintf('%s/pval_histogram.pdf', save_folder_i),
         height = 5, width = 10)
  
  
  # matching style
  nicenames = data.frame(pvaltype = c(    'x',   'x2', 'finalp', 'estfinalp'),
                         pvaltypenice = c('Proxy', 'True', 'Active\n(known density)', 'Active\n(estimated density)')) |>
    mutate(pvaltypenice = factor(pvaltypenice, levels = c('Proxy', 'True', 'Active\n(known density)', 'Active\n(estimated density)')))
  testnicenames = data.frame(test = c('null', 'alt'),
                             testnicename = c('Null', 'Alt')) |>
    mutate(testnicename = factor(testnicename, levels = c('Null', 'Alt')))
  # # matching style
  # nicenames = data.frame(pvaltype     = names(pvalTypeListMap),
  #                        pvaltypenice = pvalTypeListMap) |>
  #   mutate(pvaltypenice = factor(pvaltypenice, levels = pvaltypenice))
  # testnicenames = data.frame(test = c('null', 'alt'),
  #                            testnicename = c('Null', 'Alt')) |>
  #   mutate(testnicename = factor(testnicename, levels = c('Null', 'Alt')))
  
  phists = ggplot(pvals_df |> filter(pvaltype %in% c('x', 'x2', 'finalp', 'estfinalp')) |>
           merge(nicenames, by = 'pvaltype') |>
           merge(testnicenames, by = 'test'),
         aes(x = pvals, fill = test)) +
    geom_histogram(breaks = seq(from = 0, to = 1, by = .05)) +
    labs(title = 'Histogram of p-values', x = 'p-value') +
    # facet_grid(rows = vars(test),
    #            cols = vars(nicename), scales = 'free_y') +
    ggh4x::facet_grid2(rows = vars(testnicename),
                       cols = vars(pvaltypenice), scales = 'free_y', independent = 'y') + 
    scale_x_continuous() +
    scale_fill_brewer(palette=myPalette) +
    theme_bw() +
    theme(plot.title = element_text(hjust = .5),
          legend.position = 'none')
  
  pqqplot = ggplot(pvals_df |> filter(pvaltype %in% c('x', 'x2', 'finalp', 'estfinalp')) |>
                     merge(nicenames, by = 'pvaltype') |>
                     merge(testnicenames, by = 'test'), 
                   aes(# x = theoretical, y = pvals,
                     x = pvals, y = theoretical, 
                     group = pvaltypenice, color = pvaltypenice)) +
    # stat_qq_line(distribution = stats::qunif, color = 'purple', line.p = c(0, 1)) +
    # stat_qq(distribution = stats::qunif, size = 1, alpha = .8) +
    geom_abline(slope = 1, intercept = 0, 
                # color = 'purple3',
                color = 'black', 
                linewidth = 1, alpha = .8) +
    # geom_point(size = 1) +
    geom_line() +
    scale_color_brewer(palette = myPalette,
                       # labels = pvalTypeListMap
                       #labels = sub(" p-val", "", pvalTypeListMap)
                       ) + 
    labs(title = 'QQ Plot of p-values against Unif(0,1)',
         x = 'theoretical Unif(0,1)', y = 'sample p-values',
         color = 'p-value type') +
    ggh4x::facet_grid2(rows = vars(testnicename), scales = 'free_y', independent = 'y') + 
    theme_bw() +
    theme(plot.title = element_text(hjust = .5),
          legend.position = 'inside', 
          legend.position.inside = c(.75, .25),
          legend.background = element_blank(),
          legend.key.size   = unit(.4, 'cm'),
          legend.title = element_text(size = 8),
          legend.text = element_text(size = 7)) +
    guides(color    = guide_legend(order = 2), 
           linetype = guide_legend(order = 1)) 
  
  pqqplottrans = ggplot(pvals_df |> filter(pvaltype %in% c('x', 'x2', 'finalp', 'estfinalp')) |>
           merge(nicenames, by = 'pvaltype') |>
           merge(testnicenames, by = 'test'), 
         aes(# x = theoretical, y = pvals,
           x = pvals_trans, y = theoretical_trans, 
           group = pvaltype, color = pvaltype)) +
    # stat_qq_line(distribution = stats::qunif, color = 'purple', line.p = c(0, 1)) +
    # stat_qq(distribution = stats::qunif, size = 1, alpha = .8) +
    geom_abline(slope = 1, intercept = 0, 
                # color = 'purple3',
                color = 'black', 
                linewidth = 1, alpha = .8) +
    geom_point(size = 1) +
    scale_color_brewer(palette = myPalette,
                       # labels = pvalTypeListMap
                       labels = sub(" p-val", "", pvalTypeListMap)) + 
    labs(title = '-log(p-values) vs -log(Unif(0,1))',
         x = 'sample -log(pval)', y = 'theoretical -log(Unif(0,1))', 
         color = 'p-value type') +
    ggh4x::facet_grid2(rows = vars(testnicename), scales = 'free_y', independent = 'y') + 
    theme_bw() +
    theme(plot.title = element_text(hjust = .5),
          legend.position = 'inside', 
          legend.position.inside = c(.75, .25),
          legend.background = element_blank(),
          legend.key.size   = unit(.35, 'cm')) +
    guides(color    = guide_legend(order = 2), 
           linetype = guide_legend(order = 1)) 
  # pstyle = gridExtra::arrangeGrob(phists, 
  #                                 pqqplot,
  #                                 pqqplottrans,
  #                                     nrow = 2, 
  #                                     layout_matrix = matrix(c(1, 1, 2, 3), nrow=2, byrow = TRUE),
  #                                     widths = c(1,  1))
  # gridExtra::grid.arrange(pstyle)
  
  
  pstyle = gridExtra::arrangeGrob(phists, 
                                  pqqplot + theme(legend.position.inside = c(.75, .125),
                                                  legend.key.size   = unit(.175, 'cm')),
                                  nrow = 1, 
                                  widths = c(3.5,  2))
  gridExtra::grid.arrange(pstyle)
  ggsave(plot = pstyle,
         filename = sprintf('%s/pval_all.pdf', save_folder_i),
         height = 4, width = 10)
  
}






