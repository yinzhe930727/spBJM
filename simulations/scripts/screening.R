# Section 4.3 uses the full-data, censoring-adjusted test. The separate
# complete-case analysis is retained by each worker for diagnostic purposes.
screening_rates <- function(x, dest, archived) {
  x <- x[analysis == "full"]
  null <- fread("modules/screening/null_manifest.csv")[, .(scenario_id, n, censoring)]
  power <- fread("modules/screening/power_manifest.csv")[
    , .(scenario_id, n, censoring, mechanism, level, nu0, nu1, gamma, delta)
  ]
  design <- rbindlist(list(null, power), fill = TRUE)
  is_null <- x$scenario_id %in% null$scenario_id
  stopifnot(
    nrow(design) == 52L, setequal(x$scenario_id, design$scenario_id),
    !anyDuplicated(x, by = c("scenario_id", "replication")),
    all(x$replication[is_null] %in% 2001:2500),
    all(x$replication[!is_null] %in% 1:500),
    all(x$B_parametric == 199), !anyNA(x$valid),
    all(x[valid == TRUE, valid_draws == 199 & is.finite(p_value) &
      p_value >= 0 & p_value <= 1])
  )
  # Use all 500 scheduled datasets in the denominator. An unresolved test
  # cannot reject. Keep the unresolved count visible alongside each estimate.
  counts <- x[, .(
    requested = .N, evaluable = sum(valid), unresolved = sum(!valid),
    rejections = sum(valid & p_value <= 0.05)
  ), by = scenario_id]
  if (any(counts$requested != 500L)) stop("Each setting needs all 500 records.")
  rates <- merge(design, counts, by = "scenario_id", sort = FALSE)
  rates[, rate := rejections / requested]
  rates[, strength_order := match(level, c("mild", "moderate", "strong"))]
  ci <- t(vapply(rates$rejections, function(k) binom.test(k, 500)$conf.int[1:2], numeric(2)))
  rates[, c("mc_lower", "mc_upper") := list(ci[, 1], ci[, 2])]
  if (archived) {
    ref <- fread("reference_results/screening/all_screening_verified.csv")
    check <- merge(rates, ref, by = "scenario_id")
    stopifnot(
      nrow(check) == 52, all(check$rejections.x == check$rejections.y),
      all(check$unresolved.x == check$unresolved.y),
      max(abs(check$mc_lower.x - check$mc_lower.y)) < 1e-12,
      max(abs(check$mc_upper.x - check$mc_upper.y)) < 1e-12
    )
  }
  fwrite(rates, file.path(dest, "figure2_rates.csv"))
  print(rates[is.na(mechanism), .(censoring, rejections, requested, rate)])
  message("Unresolved screening tests: ", sum(rates$unresolved))
  rates
}
