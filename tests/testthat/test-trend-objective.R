test_that("contracted trend objective and gradient preserve RI/RIS algebra", {
  set.seed(908)
  for(K in c(1L,3L,10L))for(block in 1:2)for(case in 1:4) {
    q<-K*block;n<-25L
    A<-matrix(rnorm(q*q),q);O<-tcrossprod(A)+diag(q)
    inverse<-solve(O);logdet<-as.numeric(determinant(O,logarithm=TRUE)$modulus)
    S<-matrix(replicate(n,{a<-matrix(rnorm(q*q),q);as.numeric(tcrossprod(a)+diag(q))}),q*q,n)
    w<-runif(n);w[1]<-0;x<-c(0,12,12,runif(n-3,-2,12));slope<-runif(K,-.1,.1)
    reference<-function(delta){
      a<-rep(delta,each=block);rate<-as.numeric(outer(a,a,'+')/2)
      trace<-colSums(sweep(S,1,as.numeric(t(inverse)),'*')*exp(-rate%o%x))
      .5*(sum(w)*logdet+sum(w*(block*sum(delta)*x+trace)))
    }
    objective<-splineBJM:::.sbjm_trend_objective(S,w,x,inverse,logdet,K)
    error<-abs(objective$fn(slope)-reference(slope))/(1+abs(reference(slope)))
    eps<-1e-6
    numeric_gradient<-vapply(seq_len(K),function(j){
      plus<-minus<-slope;plus[j]<-plus[j]+eps;minus[j]<-minus[j]-eps
      (reference(plus)-reference(minus))/(2*eps)
    },numeric(1))
    gradient_error<-max(abs(objective$gr(slope)-numeric_gradient)/(1+abs(numeric_gradient)))
    # Verify that caching one point cannot leak into another evaluation.
    shifted<-slope+.01;objective$gr(shifted)
    cache_error<-abs(objective$fn(slope)-reference(slope))/(1+abs(reference(slope)))
    expect_lt(error, 1e-12)
    expect_lt(gradient_error, 1e-6)
    expect_lt(cache_error, 1e-12)
  }
})

test_that("matched covariance moments have a zero trend score", {
  K <- 3L; q <- 2L * K
  O <- matrix(0.3, q, q); diag(O) <- 1
  x <- c(0, 1, 4, 12); w <- c(1, 0.2, 2, 0.5)
  slope <- c(0.04, -0.02, 0.01)
  S <- vapply(x, function(t) {
    multiplier <- exp(rep(slope, each = 2L) * t / 2)
    as.numeric(O * (multiplier %o% multiplier))
  }, numeric(q * q))
  co <- chol(O)
  obj <- splineBJM:::.sbjm_trend_objective(
    S, w, x, chol2inv(co), 2 * sum(log(diag(co))), K
  )
  expect_lt(max(abs(obj$gr(slope))), 1e-10)
  for (j in seq_len(K)) {
    shifted <- slope; shifted[j] <- shifted[j] + 0.01
    expect_gt(obj$fn(shifted), obj$fn(slope))
  }
})
