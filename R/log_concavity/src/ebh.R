ebh <- function(evalues, alpha) {
  # apply the e-BH procedure to a vector of e-values
  # @param evalues a vector of e-values
  # @param alpha the FDR level to control
  # @return a logical vector indicating which e-values are rejected
  sorted.evalues <- sort(evalues)

  K <- numeric(length(evalues))
  for (i in 1:K) {
    level <- K - i + 1
    if (sorted.evalues[i] >= K / (alpha * level)) {
      break
    }
  }
  # if the loop ends without breaking, no rejections are made, so any level is fine
  rej.mask <- evalues >= (K / (alpha * level))
  rej.mask
}

one.step.sample <- function(proxy.evalues, c = 2) {
  # Sample which e-values to query given a vector of proxy e-values.
  # @param proxy.evalues a vector of proxy e-values
  # @param c a parmater in [1, infinity) that tradesoff sampling probability with the queried e-value power
  # @return a logical vector indicating which e-values need to be sampled
  bernoulli.p <- max(1 - (1 / (c * proxy.evalues)), 0)
  sample.mask <- rbinom(length(proxy.evalues), 1, bernoulli.p)
  sample.mask
}
one.step.active.evalue <- function(proxy.evalues, evalues, sample.mask, c = 2) {
  # Produce final active e-values
  # @param proxy.evalues vector of proxy e-values
  # @param evalues vector of e-values that were queried
  # @param sample.mask logical vector indicating which e-values were queried
  # @param c a parmater in [1, infinity) that tradesoff sampling probability with the queried e-value power
  # @return a logical vector indicating which e-values need to be sampled
  scaling <- 1 - (1 / c)
  final.evalues <- proxy.evalues
  final.evalues[sample.mask] <- evalues * scaling
  final.evalues
}

sua.sample <- function(proxy.evalues, alpha) {
  # Samples e-values that are above 1/ alpha and set everything else to 0
  # @param proxy.evalues a vector of proxy e-values
  # @param alpha level that is used to filter proxies that indicated "good enough" hypotheses to sample.
  # @return a logical vector indicating which e-values need to be sampled
  sample.mask <- proxy.evalues >= (1 / alpha)
  sample.mask
}
sua.active.evalue <- function(proxy.evalues, evalues, sample.mask) {
  # Produce final active e-values
  # @param proxy.evalues vector of proxy e-values
  # @param evalues vector of e-values that were queried
  # @param alpha level that eBH will be applied at to these e-values
  # @return a logical vector indicating which e-values need to be sampled
  final.evalues <- rep(1, length(proxy.evalues))
  final.evalues[sample.mask] <- evalues
  final.evalues
}
