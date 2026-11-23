ns <- function(name) getFromNamespace(name, 'splineBJM')

no_lts_fixture <- function(n = 40L, seed = 916L, K = 1L) {
  set.seed(seed)
  x <- as.numeric(scale(runif(n, -.5, .5)))
  T <- rweibull(n, 2, 8 * exp(.2 * x))
  C <- runif(n, 3, 15)
  subject <- data.frame(id = seq_len(n), fu = pmin(T, C), event = as.integer(T <= C), x = x)
  d <- do.call(rbind, lapply(seq_len(n), function(i) {
    t <- c(0, min(.5, subject$fu[i] / 2))
    do.call(rbind, lapply(seq_len(K), function(k) data.frame(subject[rep(i, length(t)), ], row.names = NULL,
      visit = t, marker = paste0('m', k), value = .1 * T[i] + .2 * t +
        k / 3 + x[i] + rnorm(length(t), 0, .5))))
  }))
  out <- sbjm_prepare(d, id = 'id', time = 'visit', event_time = 'fu', event = 'event',
    marker = 'marker', value = 'value', baseline = ~ x)
  attr(out, 'raw_data') <- d
  out
}

fit_no_lts <- function(d = no_lts_fixture(), ...) sbjm_fit(d, lts = FALSE,
  survival_model = 'weibull', df = 4L, smoothing = 'fixed', maxit = 2L,
  quad_order = 8L, ...)

