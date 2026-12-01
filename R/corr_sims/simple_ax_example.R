##########################################################
# DESCRIBE SCRIPT HERE
##########################################################



library(ggplot2)
ggplot2::theme_set(theme_bw() +
                   theme(plot.title = element_text(hjust = .5)))
set.seed(430213)

# set working dir to current file location

# create plots folder
dir.create('../plots/')


#' Set c parameter. Then creates and 
#' outputs a function that takes in density qx value
#' and returns the probability of auditing, ax
#' (From eqn, choose c = -L where L is the lower bound for qx)
#' (e.g. qx \in [.05, \infty) --> use c = -.05)
#' @example 
#' ax01 = create_ax(-.01) # L = .01
#' qx = seq(from = .001, to = 5, length.out = 200)
#' plot(qx, ax01(qx), type = 'l')
create_ax <- function(c) {
  ax <- function(qx) {   c / qx + 1   }
  ax
}





qx = seq(from = .001, to = 5, length.out = 200)
df = NULL
Ls = c(.01, .02, .03, .04, .05, .1)
for(L in Ls) {
  axL = create_ax(-L) 
  df = rbind(df, data.frame(L = L, ax = axL(qx), qx = qx))
}
df$L = factor(df$L, levels = Ls)
head(df); dim(df)



ggplot(df, aes(x = qx, y = ax, color = L)) +
  geom_line() +
  scale_y_continuous(limits = c(0, 1)) +
  labs(title = 'Audit Prob by q(x) Lower Bound')
ggsave('../plots/ax_by_L.pdf', height = 5, width = 5)



##############################################
# Simulation with bad p-values ~ Beta distn  #
##############################################
N = 5000
myShape1 = .5
myShape2 = 1

# First just look at the density
xs = seq(from = .001, to = .99, length.out = 100)
xs_dbeta = dbeta(xs, shape1 = myShape1, shape2 = myShape2)
plot(xs, xs_dbeta, type = 'l') # plot of density of beta

# generate bad qx samples 
badx = rbeta(N, shape1 = myShape1, shape2 = myShape2) # this one bc bounded below
hist(badx, breaks = 20)

# get the true density of the bad qx samples
badqx = dbeta(badx, shape1 = myShape1, shape2 = myShape2)
plot(badx, badqx) # looks more extreme bc of smaller x's


L   = min(badqx) - .01 # find the lower bound
axL = create_ax(-L)    # find auditing probs
ax  = axL(badqx)



#' Audit with auditprob probability --> return sample from Unif(0, 1)
#' Else keep original pval x0
audit <- function(x0, auditprob) {
  if(rbinom(n=1, size=1, auditprob) > .5) {
    return(runif(n=1, min=0, max=1))
  } else {
    return(x0)
  }
}


finalp = rep(NA, times = length(badx))
for(i in 1:length(badx)) {
  finalp[i] = audit(x0 = badx[i], auditprob = ax[i])
}

df  = data.frame(x = badx, qx = badqx, ax = ax, finalp = finalp)

# ---------- Plots -------------
save_folder = '../plots/simBeta_05_10'
dir.create(save_folder)

# original bad x histogram
ggplot(df, aes(x = badx)) +
  geom_histogram(bins = 50, fill = 'darkorange2') +
  labs(title = 'Histogram of Original Bad p-values')
ggsave(sprintf('%s/badpval_histogram.pdf', save_folder), height = 5, width = 5)

# original bad x density
ggplot(df, aes(x = badx, y = badqx)) +
  geom_line(color = 'darkorchid2') +
  labs(title = 'True Density of Original Bad p-values')
ggsave(sprintf('%s/badpval_density.pdf', save_folder), height = 5, width = 5)

# audit prob by bad qx density
ggplot(df, aes(x = qx, y = ax)) +
  geom_line(color = 'darkorchid2') +
  labs(title = 'Audit Prob by Bad qx Density')
ggsave(sprintf('%s/auditprob_by_density.pdf', save_folder), height = 5, width = 5)

# audit prob by bad pval x 
ggplot(df, aes(x = x, y = ax)) +
  geom_line(color = 'darkorchid2') +
  labs(title = 'Audit Prob by Bad Original p-values')
ggsave(sprintf('%s/auditprob_by_badpval.pdf', save_folder), height = 5, width = 5)



# final pval histogram
ggplot(df, aes(x = finalp)) +
  geom_histogram(breaks = seq(0, 1, length.out = 20),
                 fill = 'darkorange2') +
  labs(title = 'Histogram of Final Audited p-values')
ggsave(sprintf('%s/finalpval_histogram.pdf', save_folder), height = 5, width = 5)









# hist(badx)
# plot(badx, badqx)
# plot(badx, ax)
# 
# hist(finalps)


