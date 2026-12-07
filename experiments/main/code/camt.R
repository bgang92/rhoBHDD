# Adapted from CAMT 1.1 by Jun Chen, GPL-2. See CAMT_LICENSE.txt.
# https://github.com/jchen1981/CAMT/blob/master/R/camt.cor.func.R
# CAMT EM and knockoff+ equations, Zhang and Chen (2022).
# The reference EM iteration, nlm controls, endpoint rules and bootstrap
# initializer are retained. This numeric-matrix implementation needs only base R.
bootstrap_pi0 <- function(p) {
  lambda <- seq(.05, .95, .05)
  count <- vapply(lambda, function(l) sum(p >= l), integer(1))
  n <- length(p)
  est <- count / (n * (1-lambda))
  target <- quantile(est, .1)
  mse <- count / (n^2 * (1-lambda)^2) * (1-count/n) + (est-target)^2
  min(.99, min(est[mse == min(mse)]))
}

spline_matrix <- function(x) {
  interior <- unique(as.numeric(quantile(x, (1:6)/7)))
  interior <- interior[interior > min(x) & interior < max(x)]
  splines::ns(x, knots=interior)
}

camt <- function(p, prior_design, density_design) {
  X <- cbind(1, prior_design)
  Z <- cbind(1, density_design)
  n <- length(p)
  fitted_p <- pmin(pmax(p, 1e-15), 1-1e-15)
  log_p <- log(fitted_p)
  prior <- bootstrap_pi0(p)
  equation <- function(k) {
    a <- (1-prior)*fitted_p^(-k)
    sum(-a*(1+(1-k)*log_p)/(prior+(1-k)*a))
  }
  k <- tryCatch(uniroot(equation,c(.01,.99))$root, error=function(e) .75)
  a <- c(qlogis(prior), rep(0,ncol(X)-1))
  b <- c(qlogis(k), rep(0,ncol(Z)-1))
  ai <- seq_along(a)
  bi <- length(a)+seq_along(b)
  old <- 0
  for (iteration in seq_len(50)) {
    prior_exp <- exp(drop(X %*% a))
    shape_exp <- exp(drop(Z %*% b))
    pi0 <- prior_exp/(1+prior_exp)
    shape <- shape_exp/(1+shape_exp)
    mix <- pi0+(1-pi0)*((1-shape)*fitted_p^(-shape))
    posterior <- pi0/mix
    likelihood <- sum(log(mix))
    if (iteration > 1 && abs((likelihood-old)/old) < 1e-5) break
    old <- likelihood
    objective <- function(v) {
      u <- drop(X %*% v[ai])
      t <- drop(Z %*% v[bi])
      prior_exp <- exp(u)
      shape_exp <- exp(t)
      prob <- prior_exp/(1+prior_exp)
      fitted_shape <- shape_exp/(1+shape_exp)
      -sum(posterior*log(prob)+(1-posterior)*log(1-prob) +
           (1-posterior)*(-fitted_shape*log_p+log(1-fitted_shape)))
    }
    updated <- suppressWarnings(nlm(objective, c(a,b), iterlim=5))$estimate
    a <- updated[ai]
    b <- updated[bi]
  }
  pi0[pi0 < .1] <- .1
  pi0[pi0 == 1] <- .9999
  one <- p == 1
  if (any(one)) p[one] <- seq(max(p[!one]),1,length.out=sum(one)+2)[1L+seq_len(sum(one))]
  p[p==0] <- 1e-15
  odds <- (1-pi0)/pi0
  observed <- 1/(1+dbeta(p,1-shape,1)*odds)
  mirror <- 1/(1+(1-shape)*(1-p)^(-shape)*odds)
  ord <- order(observed)
  thresholds <- observed[ord]
  pooled <- sort(c(observed,mirror),decreasing=TRUE)
  ranks <- seq_len(n)
  fdp <- (2+2*n-match(thresholds,pooled)-ranks)/ranks
  adjusted <- numeric(n)
  adjusted[ord] <- rev(cummin(rev(pmin(1,fdp))))
  stopifnot(all(is.finite(adjusted)))
  adjusted
}
