# Section 4.1. A repetition contributes only when its method returned an
# eligible prediction. This gives different denominators for some methods.
risk_table <- function(x, dest, archived) {
  methods <- c(splineBJM = "spBJM", SLBJM = "slBJM", JMbayes2 = "SJM", landmark_cox = "lmCox")
  x <- x[backend == "tdROC" & primary_eligible == TRUE]
  keys <- c("K", "method", "metric", "landmark", "horizon")
  stopifnot(
    !anyDuplicated(x, by = c(keys, "replication")), all(is.finite(x$value)),
    all(x$replication %in% 1:100), all(x$method %in% names(methods))
  )
  tab <- x[, .(n = .N, mean = mean(value), mcse = sd(value) / sqrt(.N)), by = keys]
  if (nrow(tab) != 96L) stop("Missing one or more of the 96 Table 2 estimates.")
  if (archived) {
    ref <- fread("reference_results/risk/prediction_summary.csv")[policy == "primary" & backend == "tdROC"]
    check <- merge(tab, ref, by = keys)
    stopifnot(
      nrow(check) == 96, all(check$n.x == check$n.y),
      max(abs(check$mean.x - check$mean.y)) < 1e-12,
      max(abs(check$mcse.x - check$mcse.y)) < 1e-12
    )
  }
  tab[, method := unname(methods[method])]
  setnames(tab, c("K", "landmark", "horizon"), c("M", "s", "h"))
  setorder(tab, M, s, h, method, metric)
  fwrite(tab, file.path(dest, "table2_estimates.csv"))
  cells <- dcast(tab, M + s + h + method ~ metric, value.var = "mean")
  cells[, pair := sprintf("%.3f / %.3f", AUC, BS)]
  printed <- dcast(cells, M + s + h ~ method, value.var = "pair")
  setcolorder(printed, c("M", "s", "h", unname(methods)))
  if (archived) {
    target <- fread("reference_results/risk/printed_table2.csv")
    if (!identical(as.matrix(printed), as.matrix(target))) {
      stop("The rounding or order differs from the manuscript. Check table2_estimates.csv.")
    }
  }
  fwrite(printed, file.path(dest, "table2.csv"))
  print(printed)
}
