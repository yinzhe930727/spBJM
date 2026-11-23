evaluation_fixture <- function() {
  set.seed(31)
  n <- 120L
  time <- stats::runif(n, 0.1, 4)
  event <- stats::rbinom(n, 1, 0.75)
  score <- stats::plogis(1.5 - 0.8 * time + 0.3 * event + stats::rnorm(n))
  subject <- data.table::data.table(
    subject_id = as.character(seq_len(n)), fup_time = 1 + time,
    evt = event, .x1 = stats::rnorm(n)
  )
  structure(list(
    panels = list(list(
      landmark = 1, horizon = c(1, 2),
      risk = cbind(score^2, score), subject = subject,
      outcome_observed = TRUE
    )),
    baseline = ".x1", training_subject = subject,
    outcome_observed = TRUE
  ), class = "spline_bjm_prediction")
}

test_that("tdROC is the default AUC and Brier backend", {
  result <- sbjm_evaluate(evaluation_fixture())
  expect_identical(result$backend, rep("tdROC", 2L))
  expect_true(all(is.finite(result$AUC)))
  expect_true(all(is.finite(result$AUC_integral)))
  expect_true(all(is.finite(result$BS)))
  expect_true(all(result$BS >= 0 & result$BS <= 1))
})

test_that("IPCW and timeROC use explicit, non-fallback censoring", {
  prediction <- evaluation_fixture()
  own <- sbjm_evaluate(prediction, backend = "ipcw")
  own_training <- sbjm_evaluate(
    prediction, backend = "ipcw", ipcw_source = "training"
  )
  cox <- sbjm_evaluate(prediction, backend = "ipcw", censoring = "cox")
  timeroc <- sbjm_evaluate(prediction, backend = "timeROC")
  expect_true(all(is.finite(own$AUC)) && all(is.finite(own$BS)))
  expect_true(all(is.finite(cox$AUC)) && all(is.finite(cox$BS)))
  expect_equal(timeroc$BS, own$BS, tolerance = 0)
  expect_equal(timeroc$AUC, own$AUC, tolerance = 1e-10)
  expect_identical(own$brier_weight_source, rep("evaluation:marginal", 2L))
  expect_identical(own_training$brier_weight_source,
                   rep("training:marginal", 2L))
  expect_identical(timeroc$auc_weight_source,
                   rep("evaluation:marginal", 2L))

  prediction$baseline <- character()
  expect_error(
    sbjm_evaluate(prediction, backend = "ipcw", censoring = "cox"),
    "requires at least one baseline"
  )
  prediction <- evaluation_fixture()
  prediction$panels[[1L]]$risk[1L, 1L] <- NA_real_
  expect_error(sbjm_evaluate(prediction), "non-finite")
  prediction <- evaluation_fixture()
  prediction$panels[[1L]]$risk[1L, 1L] <- 1.01
  expect_error(sbjm_evaluate(prediction), "outside")
})

test_that("undefined AUC cells are returned with status", {
  prediction <- evaluation_fixture()
  prediction$panels[[1L]]$subject$evt <- 0L
  result <- sbjm_evaluate(prediction, backend = "ipcw")
  expect_true(all(is.na(result$AUC)))
  expect_true(all(is.finite(result$BS)))
  expect_true(all(grepl("no_cases", result$status)))
})
