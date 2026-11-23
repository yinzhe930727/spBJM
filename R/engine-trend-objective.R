.sbjm_trend_objective <- function(S, w, x, inverse, logdet, K) {
  q <- nrow(inverse)
  block_size <- q %/% K
  coordinate <- rep(seq_len(K), each = block_size)
  group <- as.numeric(outer(coordinate, coordinate, function(a, b) {
    pmin(a, b) + K * (pmax(a, b) - 1L)
  }))
  # Both orientations of every off-diagonal marker block are included.
  contracted <- rowsum(S * as.numeric(t(inverse)), group, reorder = TRUE)
  pair <- as.integer(rownames(contracted))
  left <- (pair - 1L) %% K + 1L
  right <- (pair - 1L) %/% K + 1L
  weighted <- sweep(contracted, 2L, w, "*")
  rate_derivative <- matrix(0, K, length(pair))
  for (j in seq_along(pair)) {
    rate_derivative[left[j], j] <- rate_derivative[left[j], j] + 0.5
    rate_derivative[right[j], j] <- rate_derivative[right[j], j] + 0.5
  }
  linear <- block_size * sum(w * x)
  constant <- sum(w) * logdet
  previous <- NULL
  cached <- NULL
  evaluate <- function(slope) {
    slope <- as.numeric(slope)
    if (!identical(slope, previous)) {
      rate <- (slope[left] + slope[right]) / 2
      contribution <- weighted * exp(-rate %o% x)
      cached <<- list(
        value = 0.5 * (constant + linear * sum(slope) + sum(contribution)),
        gradient = 0.5 * (linear - drop(
          rate_derivative %*% drop(contribution %*% x)
        ))
      )
      previous <<- slope
    }
    cached
  }
  list(fn = function(slope) evaluate(slope)$value,
       gr = function(slope) evaluate(slope)$gradient)
}
