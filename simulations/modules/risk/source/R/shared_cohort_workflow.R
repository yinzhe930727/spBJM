## R67 shared-cohort layer for paired K=1/K=5 DT2 comparisons.

r49_protocol <- modifyList(r43_protocol, list(
  id = "spline_bjm_v1.5_dual_increasing_shared_cohort_prediction_r63",
  revision = "R67",
  cohort_storage = "one immutable train/test RDS per replication",
  cohort_pairing = "all methods read the exact same SHA-256-verified RDS",
  rng_kind = "Mersenne-Twister",
  rng_normal_kind = "Inversion",
  rng_sample_kind = "Rejection"
))
r43_protocol <- r49_protocol
r38_protocol <- r49_protocol

r49_set_K <- function(K) {
  K <- as.integer(K)
  if (!K %in% c(1L, 5L)) stop("K must be 1 or 5")
  markers <- paste0("m", seq_len(K))
  r49_protocol$K <<- K
  r49_protocol$markers <<- markers
  r43_protocol$K <<- K
  r43_protocol$markers <<- markers
  r38_protocol$K <<- K
  r38_protocol$markers <<- markers
  invisible(r49_protocol)
}

r49_set_rng_contract <- function() {
  RNGkind(
    kind = r49_protocol$rng_kind,
    normal.kind = r49_protocol$rng_normal_kind,
    sample.kind = r49_protocol$rng_sample_kind
  )
  invisible(RNGkind())
}

r49_canonical_frame <- function(value) {
  value <- as.data.frame(value, stringsAsFactors = FALSE)
  rownames(value) <- NULL
  value
}

r49_scientific_equal <- function(left, right) {
  identical(left$seed, right$seed) &&
    identical(left$config, right$config) &&
    identical(left$truth, right$truth) &&
    identical(r49_canonical_frame(left$subject),
              r49_canonical_frame(right$subject)) &&
    identical(r49_canonical_frame(left$long),
              r49_canonical_frame(right$long))
}

r49_sha256_file <- function(path) {
  output <- system2("sha256sum", path, stdout = TRUE, stderr = TRUE)
  if (!length(output) || !grepl("^[0-9a-f]{64}  ", output[[1L]])) {
    stop("sha256sum failed for ", path, ": ", paste(output, collapse = " "))
  }
  substr(output[[1L]], 1L, 64L)
}

r49_sha256_object <- function(value) {
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(value, path, version = 3)
  r49_sha256_file(path)
}

r49_simulation_signature <- function(simulation) {
  list(
    seed = simulation$seed,
    n_subjects = nrow(simulation$subject),
    n_long_rows = nrow(simulation$long),
    subject_sha256 = r49_sha256_object(
      r49_canonical_frame(simulation$subject)
    ),
    longitudinal_sha256 = r49_sha256_object(
      r49_canonical_frame(simulation$long)
    )
  )
}

r49_generate_shared_cohort <- function(replication, K) {
  replication <- as.integer(replication)
  if (length(replication) != 1L || is.na(replication) || replication < 1L) {
    stop("replication must be a positive integer")
  }
  K <- as.integer(K)
  r49_set_K(K)
  generate <- function() {
    r49_set_rng_contract()
    r38_set_K(5L)
    train_full <- r38_generate(
      r38_config(r49_protocol$prediction_n_train, "train", K = 5L),
      r38_seed(replication, "train")
    )
    r49_set_rng_contract()
    test_full <- r38_generate(
      r38_config(r49_protocol$prediction_n_test, "test", censor = TRUE,
                 K = 5L),
      r38_seed(replication, "test")
    )
    train <- if (K == 1L) r38_subset_markers(train_full, 1L) else train_full
    test <- if (K == 1L) r38_subset_markers(test_full, 1L) else test_full
    r49_set_K(K)
    list(train = train, test = test)
  }
  first <- generate()
  second <- generate()
  deterministic_train <- r49_scientific_equal(first$train, second$train)
  deterministic_test <- r49_scientific_equal(first$test, second$test)
  if (!deterministic_train || !deterministic_test) {
    stop("R49 same-process full scientific DGP replay failed")
  }
  list(
    protocol = r49_protocol,
    truth = r38_truth_metadata("DT2"),
    K = K,
    replication = replication,
    fixed_denominator = r49_protocol$prediction_replications,
    train_seed = first$train$seed,
    test_seed = first$test$seed,
    rng_kind = RNGkind(),
    deterministic_full_replay_train = deterministic_train,
    deterministic_full_replay_test = deterministic_test,
    signatures = list(
      train = r49_simulation_signature(first$train),
      test = r49_simulation_signature(first$test)
    ),
    slbjm_late_train_n = sum(
      first$train$subject$fup_time > r49_protocol$slbjm_tau
    ),
    prediction_target_end = max(r49_protocol$landmarks) +
      max(r49_protocol$horizons),
    train = first$train,
    test = first$test,
    created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)
  )
}

r49_cohort_path <- function(root, mode, replication, K) {
  file.path(root, "cohorts", mode, paste0("K", as.integer(K)),
            sprintf("rep_%04d.rds", replication))
}

r49_read_shared_cohort <- function(root, mode, replication,
                                   source_manifest_hash, K) {
  K <- as.integer(K)
  r49_set_K(K)
  path <- r49_cohort_path(root, mode, replication, K)
  sidecar <- paste0(path, ".sha256")
  if (!file.exists(path) || !file.exists(sidecar)) {
    stop("Shared cohort or SHA-256 sidecar is absent: ", path)
  }
  expected <- strsplit(trimws(readLines(sidecar, n = 1L, warn = FALSE)),
                       "[[:space:]]+")[[1L]][1L]
  observed <- r49_sha256_file(path)
  if (!identical(observed, expected)) stop("Shared cohort SHA-256 mismatch")
  value <- readRDS(path)
  stopifnot(
    identical(value$source_manifest_hash, source_manifest_hash),
    identical(as.integer(value$replication), as.integer(replication)),
    identical(as.integer(value$K), K),
    identical(as.integer(value$train_seed), r38_seed(replication, "train")),
    identical(as.integer(value$test_seed), r38_seed(replication, "test")),
    isTRUE(value$deterministic_full_replay_train),
    isTRUE(value$deterministic_full_replay_test),
    value$prediction_target_end < r49_protocol$slbjm_tau,
    value$slbjm_late_train_n >= 20L,
    nrow(value$train$subject) == r49_protocol$prediction_n_train,
    nrow(value$test$subject) == r49_protocol$prediction_n_test
  )
  value$cohort_file_sha256 <- observed
  value
}

r49_run_method <- function(root, method_key, replication,
                           mode, source_manifest_hash, K,
                           cohort_mode = mode) {
  K <- as.integer(K)
  r49_set_K(K)
  method_key <- match.arg(method_key, r49_protocol$methods)
  replication <- as.integer(replication)
  cohort <- r49_read_shared_cohort(
    root, cohort_mode, replication, source_manifest_hash, K
  )
  ## Deep copies protect the immutable cohort object from any data.table
  ## by-reference behavior inside method adapters.
  train <- unserialize(serialize(cohort$train, NULL, version = 3))
  test <- unserialize(serialize(cohort$test, NULL, version = 3))
  method <- switch(
    method_key,
    splineBJM = r38_run_spline_prediction(train, test),
    SLBJM = r43_run_slbjm_prediction(train, test),
    landmark_cox = r38_run_landmark_prediction(train, test),
    JMbayes2 = r43_run_jmbayes2_prediction(train, test, replication)
  )
  if (is.null(method$usable_prediction)) {
    method$usable_prediction <- isTRUE(method$qualified)
  }
  list(
    protocol = r49_protocol,
    truth = r38_truth_metadata("DT2"), truth_label = "DT2", K = K,
    replication = replication,
    fixed_denominator = r49_protocol$prediction_replications,
    method_key = method_key,
    cohort_file = r49_cohort_path(root, cohort_mode, replication, K),
    cohort_file_sha256 = cohort$cohort_file_sha256,
    cohort_signatures = cohort$signatures,
    train_seed = cohort$train_seed, test_seed = cohort$test_seed,
    n_train = nrow(cohort$train$subject),
    n_test = nrow(cohort$test$subject),
    censoring_fraction_train = mean(cohort$train$subject$evt == 0L),
    censoring_fraction_test = mean(cohort$test$subject$evt == 0L),
    method = method,
    finished_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)
  )
}
