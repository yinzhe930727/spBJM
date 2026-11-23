.sbjm_constancy_lme4_control <- function() {
  lme4::lmerControl(optimizer = "bobyqa",
    optCtrl = list(rhoend = 1e-10, maxfun = 100000L))
}

.sbjm_constancy_fit <- function(subjects, random,
    control = .sbjm_constancy_lme4_control(), score_tol = 1e-4) {
  context <- .sbjm_constancy_lme4_context(subjects, random, control)
  .sbjm_constancy_lme4_extract(context$template, subjects, random,
    context$provenance$initialization_diagnostics, score_tol)
}

.sbjm_constancy_lme4_context <- function(subjects, random, control) {
  X <- do.call(rbind, lapply(subjects, `[[`, "X"))
  colnames(X) <- paste0("x", seq_len(ncol(X)))
  data <- data.frame(
    y = unlist(lapply(subjects, `[[`, "y"), use.names = FALSE), X,
    time = unlist(lapply(subjects, `[[`, "time"), use.names = FALSE),
    id = factor(rep(seq_along(subjects), lengths(lapply(subjects, `[[`, "y"))))
  )
  fixed <- stats::reformulate(colnames(X), response = "y", intercept = FALSE)
  formula <- if (random == "RIS") stats::update(fixed, . ~ . + (1 + time | id)) else
    stats::update(fixed, . ~ . + (1 | id))
  environment(formula) <- baseenv()
  diagnostics <- character()
  template <- withCallingHandlers(
    lme4::lmer(formula, data = data, REML = FALSE, control = control),
    warning = function(w) {
      diagnostics <<- c(diagnostics, conditionMessage(w)); invokeRestart("muffleWarning")
    }, message = function(m) {
      diagnostics <<- c(diagnostics, conditionMessage(m)); invokeRestart("muffleMessage")
    })
  provenance <- list(pid = Sys.getpid(),
    splineBJM_path = getNamespaceInfo(asNamespace("splineBJM"), "path"),
    lme4_path = getNamespaceInfo(asNamespace("lme4"), "path"),
    lme4_version = as.character(utils::packageVersion("lme4")),
    initialization_diagnostics = unique(diagnostics))
  list(data = data, formula = formula, template = template, control = control,
    provenance = provenance)
}

.sbjm_constancy_lme4_fit <- function(subjects, random, context,
    retry, score_tol) {
  y <- unlist(lapply(subjects, `[[`, "y"), use.names = FALSE)
  warnings <- character()
  tryCatch({
  model <- withCallingHandlers({
    if (!retry) lme4::refit(context$template, y, control = context$control) else {
      data <- context$data
      data$y <- y
      lme4::lmer(context$formula, data = data, REML = FALSE, control = context$control)
    }
  }, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }, message = function(m) {
    warnings <<- c(warnings, conditionMessage(m)); invokeRestart("muffleMessage")
  })
  .sbjm_constancy_lme4_extract(model, subjects, random, warnings, score_tol)
  }, error = function(e) {
    attr(e, "package_diagnostics") <- paste(warnings, collapse = "; ")
    stop(e)
  })
}

.sbjm_constancy_lme4_extract <- function(model, subjects, random, warnings,
    score_tol) {
  warnings <- unique(c(warnings, model@optinfo$conv$lme4$messages,
    if (model@optinfo$conv$opt != 0L) paste("optimizer code", model@optinfo$conv$opt)))
  G <- as.matrix(lme4::VarCorr(model)$id)
  L <- t(chol(G))
  par <- if (random == "RIS") c(log(L[1L, 1L]), L[2L, 1L], log(L[2L, 2L]),
    log(stats::sigma(model))) else c(log(L[1L, 1L]), log(stats::sigma(model)))
  columns <- paste0("x", seq_len(ncol(subjects[[1L]]$X)))
  beta <- lme4::fixef(model)
  if (!is.null(attr(lme4::getME(model, "X"), "col.dropped")) ||
      !setequal(names(beta), columns) ||
      stats::nobs(model) != sum(vapply(subjects, function(x) length(x$y), integer(1)))) {
    stop("lme4 changed the fixed-effect columns or observation set.", call. = FALSE)
  }
  value <- .sbjm_constancy_evaluate(par, subjects, random,
    unname(beta[columns]), TRUE)
  y <- unlist(lapply(subjects, `[[`, "y"), use.names = FALSE)
  time <- unlist(lapply(subjects, `[[`, "time"), use.names = FALSE)
  sy <- max(stats::sd(y), 1e-4); st <- max(stats::sd(time), 1e-2)
  ly <- log(sy); lslope <- log(sy / st)
  if (random == "RI") {
    lower <- c(ly - 12, ly - 12); upper <- c(ly + 5, ly + 5)
  } else {
    lower <- c(ly - 12, -exp(lslope + 5), lslope - 12, ly - 12)
    upper <- c(ly + 5, exp(lslope + 5), lslope + 5, ly + 5)
  }
  fit <- list(par = par, convergence = model@optinfo$conv$opt,
    message = paste(unique(c(warnings, model@optinfo$conv$lme4$messages)), collapse = "; "))
  answer <- .sbjm_constancy_finalize(value, fit, lower, upper, score_tol = score_tol)
  answer$package_diagnostics <- paste(warnings, collapse = "; ")
  answer
}

.sbjm_constancy_lme4_refit <- function(subjects, random, context,
    score_tol) {
  package_message <- function(value) {
    message <- if (inherits(value, "error")) attr(value, "package_diagnostics") else
      value$package_diagnostics
    if (is.null(message)) "" else message
  }
  first <- tryCatch(.sbjm_constancy_lme4_fit(subjects, random, context,
    FALSE, score_tol), error = identity)
  if (!inherits(first, "error") && isTRUE(first$qualified)) {
    return(list(fit = first, retried = FALSE, error = "",
      package_diagnostics = package_message(first)))
  }
  second <- tryCatch(.sbjm_constancy_lme4_fit(subjects, random, context,
    TRUE, score_tol), error = identity)
  messages <- c(template = package_message(first), fresh = package_message(second))
  messages <- messages[nzchar(messages)]
  diagnostics <- paste(paste(names(messages), messages, sep = ": "), collapse = " | ")
  if (!inherits(second, "error") && isTRUE(second$qualified)) {
    return(list(fit = second, retried = TRUE, error = "", package_diagnostics = diagnostics))
  }
  diagnose <- function(value) {
    if (inherits(value, "error")) return(conditionMessage(value))
    sprintf("unqualified package fit: convergence=%s boundary=%s score=%.3g rcond=%.3g G_ratio=%.3g",
      value$convergence, value$at_boundary, value$standardized_score,
      value$information_rcond, value$random_effect_ratio)
  }
  list(fit = NULL, retried = TRUE, error = paste(
    "template refit:", diagnose(first), "fresh package fit:", diagnose(second)),
    package_diagnostics = diagnostics)
}
