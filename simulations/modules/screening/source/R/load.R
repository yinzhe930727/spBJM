bjm_screen_source <- function(root = ".", envir = parent.frame()) {
  files <- c(
    "R/survival_working_model.R",
    "R/prepare.R",
    "R/constancy_test.R",
    "R/r61_dgp.R",
    "R/parametric_bootstrap.R"
  )
  paths <- file.path(root, files)
  missing <- paths[!file.exists(paths)]
  if (length(missing)) {
    stop("missing standalone source: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  for (path in paths) sys.source(path, envir = envir)
  invisible(paths)
}
