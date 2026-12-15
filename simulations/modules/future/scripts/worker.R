source("modules/future/scripts/core.R")
p <- readRDS(file.path(out, "protocol.rds"))
cfg <- p$config
stopifnot(
  unname(tools::md5sum(file.path(out, "scripts/core.R"))) == p$core_md5,
  unname(tools::md5sum(file.path(out, "source/original_study_core.R"))) == p$base_core_md5,
  unname(tools::md5sum(file.path(out, "scripts/worker.R"))) == p$worker_md5
)
args <- commandArgs(TRUE)
index <- if (length(args)) as.integer(args[1]) else as.integer(Sys.getenv("LSB_JOBINDEX"))
stopifnot(length(index) == 1L, is.finite(index), index >= 1, index <= nrow(p$jobs))
job <- p$jobs[index, ]
dest <- file.path(out, "results/replicates", paste0(job$job_id, ".rds"))
if (file.exists(dest)) {
  old <- readRDS(dest)
  stopifnot(identical(old$protocol_config, cfg), old$diagnostics$seed == job$seed)
  cat("Existing verified checkpoint", job$job_id, "\n")
  quit(save = "no")
}
# Raise the order if the quadrature check fails. A fit error ends the attempt.
start <- proc.time()[["elapsed"]]
attempts <- list()
for (q in cfg$fit_orders) {
  cc <- cfg
  cc$quad_order <- q
  ans <- nl_run(job$n, job$a, job$replicate, job$seed, cc, save_fit = TRUE)
  attempts[[as.character(q)]] <- list(
    diagnostics = ans$diagnostics, quadrature = ans$quadrature,
    metrics = ans$metrics, theta = if (!is.null(ans$fit)) ans$fit$fit$theta else NULL
  )
  if (!isTRUE(ans$diagnostics$fit_returned) || isTRUE(ans$diagnostics$quadrature_ok)) break
}
ans$diagnostics$fit_order <- q
ans$diagnostics$fit_attempts <- length(attempts)
ans$diagnostics$prediction_stable <- FALSE
# Check the forecast separately. Retain the most refined prediction.
if (!is.null(ans$fit) && isTRUE(ans$diagnostics$prediction_returned)) {
  prediction_error <- tryCatch(
    {
      lo <- fb_predictions(ans$fit, cfg, order = cfg$prediction_orders[1])
      refinements <- list()
      for (qp in cfg$prediction_orders[-1]) {
        hi <- fb_predictions(ans$fit, cfg, order = qp)
        change <- c(
          mean = max(abs(vapply(lo, `[[`, numeric(1), "mean") - vapply(hi, `[[`, numeric(1), "mean"))),
          cdf = max(abs(unlist(lapply(lo, `[[`, "cdf")) - unlist(lapply(hi, `[[`, "cdf")))),
          density = max(abs(unlist(lapply(lo, `[[`, "density")) - unlist(lapply(hi, `[[`, "density"))))
        )
        stable <- change["mean"] <= cfg$prediction_mean_tolerance &&
          change["cdf"] <= cfg$prediction_cdf_tolerance && change["density"] <= cfg$prediction_density_tolerance
        refinements[[as.character(qp)]] <- change
        lo <- hi
        if (stable) break
      }
      ans$diagnostics$prediction_stable <- stable
      ans$diagnostics$prediction_order <- qp
      ans$diagnostics$prediction_mean_change <- change["mean"]
      ans$diagnostics$prediction_cdf_change <- change["cdf"]
      ans$diagnostics$prediction_density_change <- change["density"]
      ans$prediction_refinements <- refinements
      truth <- lapply(cfg$future, function(t) fb_oracle(job$a, t, "original", cfg))
      ans$metrics <- do.call(rbind, Map(function(pred, oracle, t) fb_score(pred, oracle, t, cfg), lo, truth, cfg$future))
      for (nm in c("n", "a", "replicate", "seed", "qualified", "prediction_stable")) ans$metrics[[nm]] <- ans$diagnostics[[nm]]
      ans$curves <- lapply(seq_along(cfg$future), function(j) list(t = cfg$future[j], density = lo[[j]]$density, cdf = lo[[j]]$cdf))
      NULL
    },
    error = function(e) conditionMessage(e)
  )
  if (!is.null(prediction_error)) {
    ans$diagnostics$error <- paste("Prediction refinement:", prediction_error)
    ans$diagnostics$prediction_stable <- FALSE
    ans$diagnostics$prediction_returned <- FALSE
    ans$metrics <- ans$curves <- NULL
  }
}
ans$fit_attempt_records <- attempts
ans$protocol_config <- cfg
ans$protocol_core_md5 <- p$core_md5
ans$diagnostics$total_seconds <- proc.time()[["elapsed"]] - start
if (job$replicate != 1L) ans$fit <- NULL
temp <- paste0(dest, ".tmp-", Sys.getpid())
ans$software <- fit_environment()
saveRDS(ans, temp)
stopifnot(file.rename(temp, dest))
print(ans$diagnostics)
