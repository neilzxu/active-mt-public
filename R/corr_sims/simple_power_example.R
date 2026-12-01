##############################################
# Simulation with Alt
# v2: put as function in utils and just call
##############################################
library(dplyr)
library(ggplot2)
ggplot2::theme_set(theme_bw() +
                     theme(plot.title = element_text(hjust = .5),
                           strip.background = element_rect(fill='white'),
                           panel.grid.minor = element_blank(),
                           panel.grid.major = element_blank()))
myPalette = 'Dark2'

set.seed(58240)

# set working dir to current file location
source('../utils/twoStepHypothesisUtils.R')


save_folder = '../plots/simBeta_wAlts'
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

# sim and plot
dir.create(sprintf('%s/arrangedplots/', save_folder))
dir.create(sprintf('%s/arrangedplotsfewer/', save_folder))
for(i in 1:nrow(paramsdf)) {
  
  # i = 3 
  tryCatch({

    dir.create(sprintf('%s/%02d', save_folder, i))

    params = as.list(paramsdf[i, ])

    dfsim = sim2StepHypTestBeta(N_null=params$N_null, N_alt=params$N_alt,
                                nullT1Shape1=params$nullT1Shape1, nullT1Shape2=params$nullT1Shape2,
                                 altT1Shape1= params$altT1Shape1,  altT1Shape2= params$altT1Shape2,
                                 altT2Shape1= params$altT2Shape1,  altT2Shape2= params$altT2Shape2)

    # Assemble nicely formatted and wanted plots
    p_dens = visBetaDensities(nullT1Shape1=params$nullT1Shape1, nullT1Shape2=params$nullT1Shape2,
                               altT1Shape1= params$altT1Shape1,  altT1Shape2= params$altT1Shape2,
                               altT2Shape1= params$altT2Shape1,  altT2Shape2= params$altT2Shape2,
                              save_folder = NULL)

    res = plot2StepHypTestBeta(dfsim, save_folder = NULL)

    # power and FPR at alpha = .05
    alpha = .05
    pvals_nullT1    = dfsim |> dplyr::filter(test == 'null') |> dplyr::pull(x)      |> sort()
    pvals_nullT2    = dfsim |> dplyr::filter(test == 'null') |> dplyr::pull(x2)     |> sort()
    pvals_nullFinal = dfsim |> dplyr::filter(test == 'null') |> dplyr::pull(finalp) |> sort()

    pvals_altT1    = dfsim |> dplyr::filter(test == 'alt') |> dplyr::pull(x)      |> sort()
    pvals_altT2    = dfsim |> dplyr::filter(test == 'alt') |> dplyr::pull(x2)     |> sort()
    pvals_altFinal = dfsim |> dplyr::filter(test == 'alt') |> dplyr::pull(finalp) |> sort()


    FPR_T1    = calc_propsignificant_alpha(   pvals_nullT1, alpha)
    FPR_T2    = calc_propsignificant_alpha(   pvals_nullT2, alpha)
    FPR_Final = calc_propsignificant_alpha(pvals_nullFinal, alpha)
    Power_T1  = calc_propsignificant_alpha(    pvals_altT1, alpha)
    Power_T2  = calc_propsignificant_alpha(    pvals_altT2, alpha)
    Power_Final = calc_propsignificant_alpha( pvals_altFinal, alpha)

    # prop audited
    propAudit_Null = dfsim |> filter(test == 'null') |> pull(ax) |> mean()
    propAudit_Alt  = dfsim |> filter(test ==  'alt') |> pull(ax) |> mean()


    # plot for displaying params and other info
    p_summvalues = ggplot() +
      # geom_text(aes(x = .25,
      #               y = (length(params):1)/length(params),
      #               label = paste0(names(params), ': ', params)), hjust = 0) +
      geom_text(aes(x = .25,
                    y = .85,
                    label = paste0(paste0(names(params), ': ', params), collapse = '\n')), hjust = 0) +
      geom_text(aes(x = .5, y = .55,
                    label = sprintf(' Null FPR: \n        T1: %.2f\n        T2: %.2f\n    Final: %.2f\n',
                                    FPR_T1, FPR_T2, FPR_Final))) +
      geom_text(aes(x = .5, y = .4,
                    label = sprintf('Alt Power: \n        T1: %.2f\n        T2: %.2f\n    Final: %.2f\n',
                                    Power_T1, Power_T2, Power_Final))) +
      geom_text(aes(x = .5, y = .25,
                    label = sprintf('Prop Test Audited:\n    Null: %.2f\n     Alt: %.2f',
                                    propAudit_Null, propAudit_Alt))) +
      scale_y_continuous(limits = c(0, 1)) +
      scale_x_continuous(limits = c(0, 1)) +
      theme_void()



    pall = gridExtra::arrangeGrob(p_dens + facet_grid(vars(Type), scales = 'free') + theme(legend.position = 'none'),
                                  res$paxx,
                                  res$ppropsig + theme(legend.position = c(.8, .2),
                                                       legend.background = element_blank(),
                                                       legend.key.size = unit(.4, 'cm')),
                                  # res$ppropsig + theme(#legend.key.height = unit(.1, 'cm'),
                                  #                      #legend.spacing.x = unit(.1, 'cm'),
                                  #                      legend.box.spacing = unit(0, "pt"),# The spacing between the plotting area and the legend box (unit)
                                  #                      legend.margin = margin(0,0,0,0), # the margin around each legend
                                  #                      legend.box.margin = margin(0, 0, 0, 0)),
                                  res$pT1hist, res$pT2hist, res$pfinalp,
                                  p_summvalues,
                                  layout_matrix = matrix(c(1, 2, 3,7,
                                                           4, 5, 6,7), nrow=2, byrow = TRUE),
                                  heights = c(1, 1),
                                  widths = c(1, 1, 1, .5))
    gridExtra::grid.arrange(pall)
    ggsave(plot = pall,
           filename = sprintf('%s/arrangedplots/arrangedplot_%02d.pdf', save_folder, i),
           height = 5, width = 10, scale = 1.3)
    ggsave(plot = pall,
           filename = sprintf('%s/arrangedplots/arrangedplot_%02d.png', save_folder, i),
           height = 5, width = 10, scale = 1.3)


    psome = gridExtra::arrangeGrob(res$pT1hist,
                                   res$pT2hist,
                                   res$pfinalp,
                                   res$ppropsig + scale_y_continuous(expand = c(0, 0, 0, 0)) +
                                     # geom_abline(aes(intercept = 0, slope  = 1), color = 'black') +
                                     theme(legend.position = c(.8, .2),
                                                        legend.background = element_blank(),
                                                        legend.key.size = unit(.4, 'cm')),
                                   # res$ppropsig + theme(#legend.key.height = unit(.1, 'cm'),
                                   #                      #legend.spacing.x = unit(.1, 'cm'),
                                   #                      legend.box.spacing = unit(0, "pt"),# The spacing between the plotting area and the legend box (unit)
                                   #                      legend.margin = margin(0,0,0,0), # the margin around each legend
                                   #                      legend.box.margin = margin(0, 0, 0, 0)),
                                   layout_matrix = matrix(c(1, 2, 3, 4), nrow=1, byrow = TRUE),
                                   heights = c(1),
                                   widths = c(1, 1, 1, 1))
    gridExtra::grid.arrange(psome)
    ggsave(plot = psome,
           filename = sprintf('%s/arrangedplotsfewer/arrangedplotfewer_%02d.pdf', save_folder, i),
           height = 2, width = 10, scale = 1.6)
    ggsave(plot = psome,
           filename = sprintf('%s/arrangedplotsfewer/arrangedplotfewer_%02d.png', save_folder, i),
           height = 2, width = 10, scale = 1.6)
    
    
    
    # matching style
    nicenames = data.frame(variable = c(    'x',   'x2', 'finalp'),
                           nicename = c('Proxy', 'True', 'Active')) |>
                mutate(nicename = factor(nicename, levels = c('Proxy', 'True', 'Active')))
    testnicenames = data.frame(test = c('null', 'alt'),
                               testnicename = c('Null', 'Alt')) |>
                    mutate(testnicename = factor(testnicename, levels = c('Null', 'Alt')))
    
    phiststyle = ggplot(reshape2::melt(dfsim) |> filter(variable %in% c('x', 'x2', 'finalp')) |>
             merge(nicenames, by = 'variable') |>
             merge(testnicenames, by = 'test'),
           aes(x = value, fill = test)) +
      geom_histogram(breaks = seq(from = 0, to = 1, by = .05)) +
      labs(title = 'Histogram of p-values', x = 'p-value') +
      # facet_grid(rows = vars(test),
      #            cols = vars(nicename), scales = 'free_y') +
      ggh4x::facet_grid2(rows = vars(testnicename),
                         cols = vars(nicename), scales = 'free_y', independent = 'y') + 
      scale_x_continuous() +
      scale_fill_brewer(palette=myPalette) +
      theme_bw() +
      theme(plot.title = element_text(hjust = .5),
            legend.position = 'none')
    
    phiststyle
    
    
    psomestyle = gridExtra::arrangeGrob(phiststyle, 
                             res$ppropsig + scale_y_continuous(expand = c(0, 0, 0, 0)) +
                             geom_abline(aes(intercept = 0, slope  = 1), color = 'gray52') +
                             geom_line(linewidth = .7) +
                             labs(title = 'Proportion Significant', color = 'p-val') +
                             theme_bw() +
                             theme(legend.position   = c(.8, .15),
                                   legend.background = element_blank(),
                                   legend.key.size   = unit(.35, 'cm'), 
                                   plot.title        = element_text(hjust = .5)),
                             nrow = 1, 
                             widths = c(2.5, 1))
    gridExtra::grid.arrange(psomestyle)
    
    
    ggsave(plot = psomestyle,
           filename = sprintf('%s/arrangedplotsfewer/arrangedplotfewer_%02d_style.pdf', save_folder, i),
           height = 3.5, width = 8, scale = 1)
    ggsave(plot = psomestyle,
           filename = sprintf('%s/arrangedplotsfewer/arrangedplotfewer_%02d_style.png', save_folder, i),
           height = 3.5, width = 8, scale = 1)

  }, error = function(e) {
    message(sprintf('errored at i=%d', i))
  }
  )
}








#
#
# N_null = 5000; N_alt = 1000
# # Same T1 distns for alt and null
# nullT1Shape1 = .5; nullT1Shape2 = 1 # null T2 assumed to be Unif(0,1)
# altT1Shape1  =  2;  altT1Shape2 = 5
# altT2Shape1  = .2;  altT2Shape2 = 1
#
#
#
# dfsim = sim2StepHypTestBeta(N_null=N_null, N_alt=N_alt,
#                             nullT1Shape1=nullT1Shape1, nullT1Shape2=nullT1Shape2,
#                             altT1Shape1=altT1Shape1, altT1Shape2=altT1Shape2,
#                             altT2Shape1=altT2Shape1, altT2Shape2=altT2Shape2)
#
# # Assemble nicely formatted and wanted plots
# p_dens = visBetaDensities(nullT1Shape1=nullT1Shape1, nullT1Shape2=nullT1Shape2,
#                           altT1Shape1=altT1Shape1, altT1Shape2=altT1Shape2,
#                           altT2Shape1=altT2Shape1, altT2Shape2=altT2Shape2,
#                           save_folder = NULL)
#
# res = plot2StepHypTestBeta(dfsim, save_folder = NULL)
# pall = gridExtra::arrangeGrob(p_dens + facet_grid(vars(Type), scales = 'free') + theme(legend.position = 'none'),
#                               res$paxx,
#                               res$ppropsig + theme(legend.position = c(.8, .2),
#                                                    legend.background = element_blank(),
#                                                    legend.key.size = unit(.4, 'cm')),
#                               # res$ppropsig + theme(#legend.key.height = unit(.1, 'cm'),
#                               #                      #legend.spacing.x = unit(.1, 'cm'),
#                               #                      legend.box.spacing = unit(0, "pt"),# The spacing between the plotting area and the legend box (unit)
#                               #                      legend.margin = margin(0,0,0,0), # the margin around each legend
#                               #                      legend.box.margin = margin(0, 0, 0, 0)),
#                               res$pT1hist, res$pT2hist, res$pfinalp,
#                               layout_matrix = matrix(c(1, 2, 3,
#                                                        4, 5, 6), nrow=2, byrow = TRUE),
#                               heights = c(1, 1))
# gridExtra::grid.arrange(pall)
# if(!is.null(save_folder)) {
#   ggsave(plot = pall,
#          filename = sprintf('%s/allplots.pdf', save_folder),
#          height = 5, width = 10, scale = 1.3)
# }
#
#
# library(dplyr)
#
#
# dfsim |> group_by(test) |>
#   summarize(avg_T2_tests = sum(ax),
#             count = n())
#
#
# nullT1Shape1 =  1; nullT1Shape2 = 1 # null T2 assumed to be Unif(0,1)
# altT1Shape1  =  .3;  altT1Shape2 = 1
# altT2Shape1  = .3;  altT2Shape2 = 1
# visBetaDensities(nullT1Shape1=nullT1Shape1, nullT1Shape2=nullT1Shape2,
#                  altT1Shape1=altT1Shape1, altT1Shape2=altT1Shape2,
#                  altT2Shape1=altT2Shape1, altT2Shape2=altT2Shape2,
#                  save_folder = NULL) + facet_grid(vars(Type), scales = 'free') +
#   theme(legend.position = 'none')

#
#
# i = 10
# params = as.list(paramsdf[i, ])
#
# # NULL
# nullx1  = rbeta(params$N_null, shape1 = params$nullT1Shape1, shape2 = params$nullT1Shape2) # bad pvals
# nullqx1 = dbeta(nullx1,        shape1 = params$nullT1Shape1, shape2 = params$nullT1Shape2) # bad pvals' densities
# # Alt
# altx1   = rbeta(params$N_alt, shape1 = params$altT1Shape1, shape2 = params$altT1Shape2) # bad pvals
# altqx1  = dbeta(altx1,        shape1 = params$altT1Shape1, shape2 = params$altT1Shape2) # bad pvals' densities
#
# altx1_nullT1q = dbeta(altx1, shape1 = params$nullT1Shape1, shape2 = params$nullT1Shape2)
# L   = min(nullqx1) - .01 # find the lower bound using ONLY null
# axL = create_ax(-1*L)              # auditing probs
#
#
# # audit probability
# nullax  = axL(nullqx1)           # null
# altax   = axL(altx1_nullT1q)     # alt   (use the estimated/known Null's T1 density)
# # !! Sometimes very small altx1 q dens bc based on null, for now trim at 0.01...
# # our way of choosing L isn't really proper... bc its based on the OBSERVED pvals
# altax = pmax(0.01, altax) # hist(altax); min(altax)
#
#
#
