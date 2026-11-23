test_that('whole-subject bootstrap refits preparation, Weibull and the boundary reproducibly', {
  raw <- attr(no_lts_fixture(60L), 'raw_data')
  old <- RNGkind(); on.exit(do.call(RNGkind, as.list(old)), add = TRUE)
  set.seed(91626, kind = "L'Ecuyer-CMRG")
  streams <- list(.Random.seed)
  for (i in 2:3) streams[[i]] <- parallel::nextRNGStream(streams[[i - 1L]])
  one <- function(stream) {
    assign('.Random.seed', stream, envir = .GlobalEnv)
    ids <- unique(raw$id)
    draw <- sample(ids, length(ids), replace = TRUE)
    b <- do.call(rbind, lapply(seq_along(draw), function(j) {
      rows <- raw[raw$id == draw[j], ]; rows$id <- j; rows
    }))
    subject <- b[!duplicated(b$id), ]
    center <- mean(subject$x); scale <- sd(subject$x)
    b$x <- (b$x - center) / scale
    prep <- sbjm_prepare(b, id = 'id', time = 'visit', event_time = 'fu',
      event = 'event', marker = 'marker', value = 'value', baseline = ~ x)
    fit <- fit_no_lts(prep)
    list(draw = draw, row_counts = as.integer(table(b$id)),
      aft = fit$survival$aft, shape = fit$survival$shape,
      n_subject = fit$survival$n_subject, boundary = fit$fit$basis_boundary,
      actual_max_fu = max(b$fu), theta = fit$fit$theta,
      marker_center = fit$recipe$marker_center, covariate_center = center)
  }
  serial <- lapply(streams, one)
  expect_true(all(vapply(serial, function(x) x$n_subject == 60L &&
    all(x$row_counts == 2L) && x$boundary[2] == x$actual_max_fu &&
    length(unique(x$draw)) < 60L, logical(1))))
  expect_false(identical(serial[[1]]$aft, serial[[2]]$aft))
  expect_false(identical(serial[[1]]$marker_center, serial[[2]]$marker_center))
  expect_false(identical(serial[[1]]$covariate_center, serial[[2]]$covariate_center))
  if (.Platform$OS.type != 'windows') {
    parallel <- parallel::mclapply(streams, one, mc.cores = 2L, mc.set.seed = FALSE)
    expect_identical(serial, parallel)
  }
})
