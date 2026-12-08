# Independent fixtures required by the GPT 6 Pro source review.
known_weibull <- function(shape = 2, scale = 5) {
  # Test oracle only. Production always estimates these parameters from data.
  mod <- survival::survreg(survival::Surv(seq_len(10), rep(1, 10)) ~ 1,
    dist = 'weibull')
  mod$coefficients[] <- log(scale); mod$scale <- 1 / shape
  structure(list(model = mod, shape = shape), class = 'sbjm_weibull')
}

scalar_curve_object <- function(time_multiplier = .3, variance = .25, boundary = c(0, 10)) {
  basis <- ns('sbjm_basis_maker')(boundary, 4L, extension = 'linear')
  # Solve once for coefficients of u; the basis reproduces affine functions.
  u <- seq(boundary[1], boundary[2], length.out = 4L)
  coef <- drop(solve(basis(u), u))
  fit <- list(K = 1L, p = 0L, q = 1L, random = 'RI', nD = 8L, nE = 0L,
    df = 4L, theta = c(coef, time_multiplier * coef), Bfun = basis, lts = FALSE,
    basis_boundary = boundary, omega = list(family = 'IND', sd = .05),
    Omega = matrix(.0025, 1, 1), residual = list(family = 'COMMON', variance = variance),
    quadrature = list(order = 64L, quadrature_power = 4L))
  list(fit = fit, survival = known_weibull(),
    data = list(markers = 'm1'), recipe = list(marker_center = c(m1 = 0),
    marker_scale = c(m1 = 1), transform = list(m1 = list(name = 'log'))))
}

test_that('joint likelihood at nonzero censoring time matches independent integrals', {
  object <- scalar_curve_object(time_multiplier = 0, variance = .25)
  fit <- object$fit; survival <- object$survival
  subject <- data.frame(subject_id = c('event', 'censored'), fup_time = c(4, 2), evt = c(1L, 0L))
  sdat <- list(list(y = 4.2, t = 0, mk = 1L, x = numeric()),
               list(y = 5, t = 0, mk = 1L, x = numeric()))
  support <- ns('.sbjm_support_no_lts')(subject, survival, 256L)
  fit$loglik <- ns('.sbjm_no_lts_pass')(fit, sdat, support)$ll
  out <- ns('.sbjm_no_lts_diagnostics')(fit, sdat, subject, survival, support, 256L)
  sigma <- sqrt(.2525)
  censored <- integrate(function(u) dnorm(5, u, sigma) * dweibull(u, 2, 5),
    2, 10, rel.tol = 1e-11)$value + integrate(function(u)
      dnorm(5, u, sigma) * dweibull(u, 2, 5), 10, Inf, rel.tol = 1e-11)$value
  exact_joint <- dnorm(4.2, 4, sigma, log = TRUE) + dweibull(4, 2, 5, log = TRUE) + log(censored)
  exact_conditional <- dnorm(4.2, 4, sigma, log = TRUE) +
    log(censored) - pweibull(2, 2, 5, lower.tail = FALSE, log.p = TRUE)
  expect_equal(out$loglik_joint, exact_joint, tolerance = 1e-9)
  expect_equal(fit$loglik, exact_conditional, tolerance = 1e-9)
  s2 <- subject; s2$fup_time <- c(20, 30)
  far <- ns('.sbjm_support_no_lts')(s2, survival, 64L)
  expect_equal(far$nodes[[1]]$u, 20)
  expect_true(all(far$nodes[[2]]$u > 30)); expect_true(all(far$tail == 0))
})

test_that('positive-landmark risk and both-boundary extrapolation masses are correct', {
  object <- scalar_curve_object(boundary = c(2, 7))
  fit <- object$fit; fit$theta[] <- 0
  sd <- list(list(y = 0, t = 0, mk = 1L, x = numeric()))
  subject <- data.frame(subject_id = 'p', fup_time = Inf, evt = 0L)
  s <- 1; horizons <- c(0, .5, 3, 10)
  risk <- ns('.sbjm_risk_no_lts')(fit, sd, subject, object$survival, s, horizons, 32L)
  expect_equal(as.numeric(risk), -expm1(-((s + horizons)^2 - s^2) / 25), tolerance = 1e-12)
  dg <- attr(risk, 'integration')
  below <- 1 - exp(-(2^2 - 1) / 25); above <- exp(-(7^2 - 1) / 25)
  expect_equal(dg$prior_mass_below_basis, below, tolerance = 1e-12)
  expect_equal(dg$prior_mass_above_basis, above, tolerance = 1e-12)
  expect_equal(dg$posterior_mass_outside_basis, below + above, tolerance = 1e-12)
  object$fit <- fit
  comp <- ns('.sbjm_biomarker_no_lts')(object, sd, subject, 0, 1, 'm1', 'measurement', 'future', 32L)
  dg2 <- attr(comp, 'integration')
  expect_equal(dg2$posterior_mass_outside_basis, below + above, tolerance = 1e-12)
  expect_true(dg2$conditioning_integral_refinement_ok)
})

test_that('nonconstant biomarker mean agrees with future-survivor integration', {
  object <- scalar_curve_object(time_multiplier = .3, variance = .25)
  history <- list(list(y = 5, t = 0, mk = 1L, x = numeric()))
  subject <- data.frame(subject_id = 'p', fup_time = Inf, evt = 0L)
  comp <- ns('.sbjm_biomarker_no_lts')(object, history, subject, 0, 2, 'm1',
    'measurement', 'future', 128L)
  gain <- .0025 / .2525
  density <- function(u) dnorm(5, u, sqrt(.2525)) * dweibull(u, 2, 5)
  mu <- function(u) 1.6 * u + gain * (5 - u)
  Vfuture <- .0025 * .25 / .2525 + .25
  calc <- function(f) integrate(f, 2, 10, rel.tol = 1e-11)$value +
    integrate(f, 10, Inf, rel.tol = 1e-11)$value
  den <- calc(density)
  exact <- calc(function(u) density(u) * mu(u)) / den
  exact2 <- calc(function(u) density(u) * (Vfuture + mu(u)^2)) / den
  expect_equal(sum(comp$weight * comp$mean), exact, tolerance = 1e-9)
  expect_equal(sum(comp$weight * (comp$sd^2 + comp$mean^2)), exact2, tolerance = 1e-9)
})

test_that('finite transformed means survive weight underflow and component overflow', {
  object <- scalar_curve_object(time_multiplier = 59, variance = .0024)
  history <- list(list(y = 5, t = 0, mk = 1L, x = numeric()))
  subject <- data.frame(subject_id = 'p', fup_time = Inf, evt = 0L)
  components <- ns('.sbjm_biomarker_no_lts')(object, history, subject, 0, 1, 'm1',
    'measurement', 'future', 512L)
  expect_true(any(components$weight == 0))
  expect_true(any(components$mean + components$sd^2/2 > log(.Machine$double.xmax)))
  expect_true(all(is.finite(components$log_weight)))
  pred <- structure(list(components = components, recipe = object$recipe,
    scale = 'response', target = 'measurement', conditioning = 'future',
    first_moment_exists_certified = c(m1 = TRUE)), class = 'sbjm_biomarker_prediction')
  gain <- .0025 / .0049; vf <- .0025*.0024/.0049 + .0024
  a <- 1/25 + 1/(2*.0049); b <- 5/.0049
  logI <- function(beta) {
    mu <- beta/(2*a)
    beta^2/(4*a) + log(exp(-a*(1-mu)^2)/(2*a) +
      mu*sqrt(pi/a)*pnorm((mu-1)*sqrt(2*a)))
  }
  exact_log_mean <- 5*gain + vf/2 + logI(b+60-gain) - logI(b)
  result <- summary(pred, type = 'mean')
  expect_equal(log(result$estimate), exact_log_mean, tolerance = 1e-10)
  expect_true(is.finite(result$estimate))
  expect_equal(result$numerical_status, 'finite')
  expect_equal(result$summary_accuracy, 'not_assessed')
  pred$recipe$transform$m1$name <- 'log1p'
  expect_equal(log1p(summary(pred, type = 'mean')$estimate), exact_log_mean, tolerance = 1e-10)
  pred$recipe$marker_center['m1'] <- 1
  pred$recipe$marker_scale['m1'] <- 2
  mapped_log_mean <- 1 + 2*5*gain + 4*vf/2 + logI(b+2*(60-gain)) - logI(b)
  expect_equal(log1p(summary(pred,type='mean')$estimate),mapped_log_mean,tolerance=1e-10)
  pred$recipe$marker_scale['m1'] <- 1
  pred$recipe$marker_center['m1'] <- 1000
  expect_warning(over <- summary(pred, type = 'mean'), 'numerical range')
  expect_equal(over$numerical_status, 'numerical_overflow')
  expect_false(is.nan(over$estimate))
  pred$moment_certified <- pred$first_moment_exists_certified
  pred$first_moment_exists_certified <- NULL
  expect_error(summary(pred, type='mean'), 'Regenerate this older no-LTS')
})

test_that('correlated RIS marginal mean and covariance derivatives match finite differences', {
  set.seed(91642)
  K <- 2L; q <- 4L; df <- 4L; M <- 6L; nD <- df*M
  sdat <- lapply(1:2, function(i) list(y = rnorm(7), t = c(0,.2,.5,.8,0,.4,.9),
    mk = c(1L,2L,1L,2L,2L,1L,2L), x = .2*i))
  support <- list(nodes = rep(list(data.frame(u = c(2,5,14),p = c(.2,.4,.4))),2), tail = c(0,0))
  basis <- ns('sbjm_basis_maker')(c(0,10),df,extension='linear')
  cfg <- list(K=K,q=q,nD=nD,nE=0L,
    A=lapply(sdat,ns('sbjm_X_tail'),K=K,p=1L),
    Bf=lapply(support$nodes,function(x)lapply(x$u,basis)),
    Zlist=lapply(sdat,function(s){
      Z<-matrix(0,length(s$y),q)
      Z[cbind(seq_along(s$y),2*s$mk-1L)]<-1
      Z[cbind(seq_along(s$y),2*s$mk)]<-s$t;Z
    }),omega_sharing='SHARED',residual_sharing='SHARED',residual_family='MARKER_DIAG')
  theta<-rnorm(nD,sd=.03)
  par<-c(log(c(.7,.2,.9,.25)),.2,c(.05,-.03),log(c(.7,.5)),c(.02,.01))
  decode<-function(v,th=theta)list(theta=th,
    omega=list(family='HCS',sd=exp(v[1:4]),rho=v[5]),
    omega_trend=list(slope=v[6:7]),residual=list(family='MARKER_DIAG',variance=exp(v[8:9])),
    residual_trend=list(slope=v[10:11]))
  pass<-ns('.sbjm_engine')(cfg,sdat,support,'compiled')$pass
  base<-pass(decode(par),TRUE)
  eps<-1e-6
  mean_fd<-vapply(seq_len(nD),function(j){
    plus<-minus<-theta;plus[j]<-plus[j]+eps;minus[j]<-minus[j]-eps
    (pass(decode(par,plus))$ll-pass(decode(par,minus))$ll)/(2*eps)
  },numeric(1))
  expect_lt(max(abs(drop(base$bf-base$Aff%*%theta)-mean_fd)/(1+abs(mean_fd))),1e-6)
  covariance_score<-numeric(length(par))
  for(i in seq_along(sdat)) {
    s<-sdat[[i]];Z<-cfg$Zlist[[i]];A<-cfg$A[[i]]
    node_score<-matrix(0,3,length(par));lp<-numeric(3)
    for(k in 1:3) {
      u<-support$nodes[[i]]$u[k]
      sd_u<-exp(par[1:4]+rep(par[6:7],each=2)*u/2)
      Cor<-matrix(par[5],q,q);diag(Cor)<-1
      O<-Cor*(sd_u%o%sd_u)
      rvar<-exp(par[8:9]+par[10:11]*u)[s$mk]
      V<-Z%*%O%*%t(Z)+diag(rvar)
      inv<-solve(V)
      mu<-drop(A%*%drop(crossprod(matrix(theta,df,M),as.numeric(basis(u)))))
      r<-s$y-mu;alpha<-drop(inv%*%r)
      lp[k]<-log(support$nodes[[i]]$p[k])-.5*(length(r)*log(2*pi)+
        as.numeric(determinant(V,logarithm=TRUE)$modulus)+sum(r*alpha))
      dV<-vector('list',11L)
      for(j in 1:4){ E<-diag(as.numeric(seq_len(q)==j)); dV[[j]]<-Z%*%(E%*%O+O%*%E)%*%t(Z) }
      off<-sd_u%o%sd_u;diag(off)<-0;dV[[5]]<-Z%*%off%*%t(Z)
      for(j in 1:2){
        E<-diag(as.numeric(rep(1:2,each=2)==j))
        dV[[5+j]]<-u/2*Z%*%(E%*%O+O%*%E)%*%t(Z)
        dV[[7+j]]<-diag(rvar*as.numeric(s$mk==j))
        dV[[9+j]]<-u*dV[[7+j]]
      }
      G<-tcrossprod(alpha)-inv
      node_score[k,]<-vapply(dV,function(d).5*sum(G*d),numeric(1))
    }
    w<-exp(lp-ns('.sbjm_logsumexp')(lp))
    covariance_score<-covariance_score+drop(crossprod(w,node_score))
  }
  covariance_fd<-vapply(seq_along(par),function(j){
    plus<-minus<-par;plus[j]<-plus[j]+eps;minus[j]<-minus[j]-eps
    (pass(decode(plus))$ll-pass(decode(minus))$ll)/(2*eps)
  },numeric(1))
  expect_lt(max(abs(covariance_score-covariance_fd)/(1+abs(covariance_fd))),1e-6)
})

test_that('power-four mapping preserves mass and handles rounding without dropping nodes', {
  for (power in c(1L, 4L)) for (Q in c(4L,64L,256L)) {
    for (interval in list(c(0,Inf),c(2,5),c(2,2+1e-10),c(1,100),c(1600,Inf))) {
      z <- ns('.sbjm_weibull_interval')(0,1,interval[1],interval[2],Q,power=power)
      expect_length(z$u,Q);expect_true(all(z$p>0 & is.finite(z$log_p)))
      expect_equal(sum(z$p),1,tolerance=1e-12)
      expect_lt(abs(z$weight_sum_correction),1e-12)
      expect_true(all(z$u>=interval[1] & z$u<=interval[2]))
      expect_equal(z$log_mass, -interval[1]+log(-expm1(-(interval[2]-interval[1]))),tolerance=1e-12)
      if (is.infinite(interval[2])) {
        # Analytic constant-rate exponential transform; Q4 need not integrate degree 11 exactly.
        if(Q>=64L) expect_equal(sum(z$p*exp(-2*(z$u-interval[1]))),1/3,tolerance=1e-10)
      }
    }
  }
  rounded <- ns('.sbjm_weibull_interval')(0,1,2,5,256L,power=4L)
  expect_gt(rounded$endpoint_evaluations,0)
  expect_true(all(rounded$p[rounded$u==5]>0))
  expect_error(ns('.sbjm_weibull_interval')(0,1,2,2+1e-15,64L), 'resolution')
  expect_equal(ns('.sbjm_quadrature_power')(list(quadrature=list(order=64L))),1L)
  expect_equal(ns('.sbjm_quadrature_power')(list(quadrature=list(quadrature_power=4L))),4L)
})

test_that("full-support state probabilities match direct Gaussian-Weibull integrals", {
  f <- scalar_curve_object(time_multiplier = .3)
  raw <- data.frame(id = 1L, t = 0, y = exp(5), fu = 12, ev = 0L)
  raw$m1 <- raw$y
  f$data <- sbjm_prepare(raw, id = "id", time = "t", event_time = "fu",
    event = "ev", markers = "m1", format = "wide", transform = c(m1 = "log"),
    standardize = FALSE)
  f$recipe <- f$data$recipe
  class(f) <- "spline_bjm"
  z <- as.data.frame(sbjm_predict_states(f, landmark = 0, horizon = 2,
    cutoffs = list(m1 = exp(7)), quad_order = 128L))
  prior <- function(u) dnorm(5, u, sqrt(.2525)) * dweibull(u, 2, 5)
  below <- function(u) {
    mu <- 1.6*u + (.0025/.2525)*(5-u)
    pnorm(7, mu, sqrt(.25 + .0025*.25/.2525))
  }
  integrate_part <- function(fun, a, b) integrate(fun, a, b, rel.tol = 1e-10)$value
  den <- integrate_part(prior, 0, 10) + integrate_part(prior, 10, Inf)
  joint <- function(u) prior(u)*below(u)
  expected <- c(integrate_part(prior, 0, 2),
                integrate_part(joint, 2, 10) + integrate_part(joint, 10, Inf)) / den
  expect_equal(z$probability, c(expected, 1 - sum(expected)), tolerance = 1e-8)
})
