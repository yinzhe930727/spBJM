#' Predict event risk and event-free biomarker ranges
#'
#' For each marker separately, the event probability and the probabilities of
#' being event-free with a new measurement in each range sum to one. All
#' available biomarker histories through the landmark enter both predictions.
#' @inheritParams sbjm_predict_biomarker
#' @param cutoffs Named list of strictly increasing finite boundaries, in the
#'   requested scale of each marker. If omitted, use distinct quartiles of the
#'   fitted model's training measurements for each selected marker (descriptive,
#'   visit-weighted, type-7 sample quartiles). Supply numeric(0) for one
#'   undivided event-free band. The outer ranges extend to infinity in either direction.
#' @param markers Target marker names. Defaults to the names of supplied cutoffs
#'   or to all fitted markers if cutoffs are omitted.
#' @param scale A common scale or a named character vector, one per selected
#'   marker. The default is "response" (original units). "transformed" uses
#'   transformed units before standardization, and "model" uses standardized
#'   model units. For sqrt or power transforms explicitly use "transformed"
#'   or "model", since a Gaussian forecast on that scale does not in general
#'   define an original-scale distribution.
#' @return A prediction object. Use as.data.frame() for subject, landmark,
#'   horizon, marker, scale, state, lower/upper bounds and probability.
#'   Event rows have missing bounds. Intervals are left-closed, right-open.
#'   The object records the cutoffs and their source. Estimates are plug-in
#'   probabilities and inherit the numerical integration of the fitted model.
#' @export
sbjm_predict_states <- function(object, newdata = NULL, landmark, horizon,
    cutoffs = NULL, markers = NULL, scale = "response", step = 0.25,
    quad_order = NULL) {
  if (!inherits(object, "spline_bjm")) stop("object must be a fitted spline_bjm.")
  if (is.null(markers)) markers <- if (is.null(cutoffs)) object$data$markers else names(cutoffs)
  if (!is.character(markers) || !length(markers) || anyNA(markers) ||
      anyDuplicated(markers) || !all(markers %in% object$data$markers))
    stop("Specify distinct fitted marker names.")
  if (!is.null(cutoffs) && (!is.list(cutoffs) || anyDuplicated(names(cutoffs)) ||
      !setequal(names(cutoffs), markers))) stop("Supply named cutoffs for each selected marker.")
  if (length(scale) == 1L && is.null(names(scale))) scale <- setNames(rep(scale, length(markers)), markers)
  if (!is.character(scale) || anyDuplicated(names(scale)) || !setequal(names(scale), markers) ||
      !all(scale %in% c("response", "transformed", "model"))) stop("Invalid marker scale.")
  recipe <- object$recipe
  training_cuts <- is.null(cutoffs)
  training <- object$data$data
  config <- lapply(setNames(markers, markers), function(m) {
    units <- scale[[m]]
    tr <- recipe$transform[[m]]$name
    if (units == "response" && !tr %in% c("identity", "log", "log1p"))
      stop("For marker ", m, " use transformed or model cutoffs with its ", tr, " transform.")
    display <- function(y) {
      if (units == "model") return(y)
      y <- recipe$marker_center[[m]] + recipe$marker_scale[[m]] * y
      if (units == "response" && tr == "log") return(exp(y))
      if (units == "response" && tr == "log1p") return(expm1(y))
      y
    }
    cuts <- if (training_cuts) unique(as.numeric(stats::quantile(
      display(training$y[training$oc == m]), c(.25, .5, .75)))) else cutoffs[[m]]
    if (!is.numeric(cuts) || !is.null(dim(cuts)) ||
        any(!is.finite(cuts)) || is.unsorted(cuts, strictly = TRUE))
      stop("Cutoffs for ", m, " must be finite and strictly increasing.")
    z <- cuts
    if (units == "response" && tr %in% c("log", "log1p")) {
      shift <- as.integer(tr == "log1p")
      valid <- cuts > -shift
      if (any(!valid)) stop("Response cutoffs for ", m, " are outside its ", tr, " domain.")
      z[valid] <- if (shift) log1p(cuts[valid]) else log(cuts[valid])
    }
    if (units != "model") z <- (z - recipe$marker_center[[m]]) / recipe$marker_scale[[m]]
    list(cuts = cuts, boundaries = c(-Inf, z, Inf), display = display)
  })
  data <- if (is.null(newdata)) object$data else if (inherits(newdata, "sbjm_data")) newdata else
    .sbjm_prepare_impl(newdata, recipe = recipe, require_outcome = FALSE)
  args <- list(object = object, newdata = data, landmark = unique(landmark),
               horizon = horizon, quad_order = quad_order)
  if (!missing(step)) args$step <- step
  risk_fit <- do.call(stats::predict, args)
  risk <- as.data.frame(risk_fit)
  mix <- do.call(sbjm_predict_biomarker, c(args, list(markers = markers, scale = "model",
    conditioning = "future", target = "measurement")))
  keys <- c("subject_id", "landmark", "horizon")
  risk$cell <- seq_len(nrow(risk))
  comp <- merge(as.data.frame(mix$components), risk[c(keys, "cell")], by = keys, sort = FALSE)
  pieces <- lapply(markers, function(m) {
    groups <- split(comp[comp$marker == m, , drop = FALSE], factor(comp$cell[comp$marker == m],
                                                                  levels = risk$cell))
    cfg <- config[[m]]
    lapply(seq_along(groups), function(i) {
      d <- groups[[i]]
      if (!nrow(d)) stop("Missing biomarker distribution for a risk prediction.")
      bounds <- cfg$boundaries
      # Use the upper tail when both boundaries exceed the component mean.
      conditional <- vapply(seq_len(length(bounds) - 1L), function(j) {
        upper <- bounds[j] >= d$mean
        mass <- stats::pnorm(bounds[j+1L], d$mean, d$sd) - stats::pnorm(bounds[j], d$mean, d$sd)
        mass[upper] <- stats::pnorm(bounds[j], d$mean[upper], d$sd[upper], lower.tail = FALSE) -
          stats::pnorm(bounds[j+1L], d$mean[upper], d$sd[upper], lower.tail = FALSE)
        sum(d$weight * mass)
      }, numeric(1))
      r <- risk$risk[i]
      probability <- c(r, (1-r) * conditional)
      if (any(!is.finite(probability)) || any(probability < 0) || abs(sum(probability)-1) > 1e-9)
        stop("Invalid state probability partition for marker ", m, ".")
      data.frame(risk[i, keys, drop = FALSE][rep(1L, length(probability)), , drop = FALSE],
        time = d$time[1L], marker = m, scale = scale[[m]],
        state = c("event", rep("event_free", length(conditional))),
        lower = c(NA_real_, -Inf, cfg$cuts), upper = c(NA_real_, cfg$cuts, Inf),
        probability = probability, row.names = NULL)
    })
  })
  tab <- as.data.frame(data.table::rbindlist(lapply(pieces, data.table::rbindlist)))
  h <- as.data.frame(data$data)[, c("subject_id","oc","time","y")]
  h <- h[h$oc %in% markers & h$time <= max(landmark), , drop = FALSE]
  for (m in markers) h$y[h$oc == m] <- config[[m]]$display(h$y[h$oc == m])
  structure(list(probabilities = tab, history = h, cutoffs = lapply(config, "[[", "cuts"),
    cutoff_source = if (training_cuts) "training_quartiles" else "supplied",
    integration = list(risk = lapply(risk_fit$panels, "[[", "integration"),
                       biomarker = mix$integration)), class = "sbjm_state_prediction")
}

#' @export
as.data.frame.sbjm_state_prediction <- function(x, ...) x$probabilities

#' Plot individual landmark predictions for selected biomarkers
#'
#' Each panel uses the left axis for observed history and the right axis for
#' stacked state probabilities. A single horizon is displayed as a vertical bar.
#' @param x A result from sbjm_predict_states().
#' @param subject_id One subject. May be omitted for a single subject.
#' @param markers Optional subset of the predicted markers, in display order.
#' @param event_label Label for the terminal event.
#' @param ... Additional arguments passed to the base plot for each panel.
#' @return The prediction object, invisibly.
#' @export
plot.sbjm_state_prediction <- function(x, subject_id = NULL, markers = names(x$cutoffs),
                                       event_label = "Event", ...) {
  tab <- x$probabilities
  ids <- unique(tab$subject_id)
  if (is.null(subject_id) && length(ids) == 1L) subject_id <- ids
  if (length(subject_id) != 1L || !subject_id %in% ids) stop("Choose one predicted subject_id.")
  if (!length(markers) || anyDuplicated(markers) || !all(markers %in% names(x$cutoffs)))
    stop("Choose predicted markers.")
  tab <- tab[tab$subject_id == subject_id, , drop = FALSE]
  landmarks <- sort(unique(tab$landmark))
  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old))
  graphics::par(mfrow = c(min(2L, length(markers)), min(2L, length(landmarks))),
    mar = c(5.9, 4.1, 2.1, 4.2), las = 1)
  for (m in markers) for (s in landmarks) {
    d <- tab[tab$marker == m & tab$landmark == s, , drop = FALSE]
    times <- sort(unique(d$time))
    h <- x$history[x$history$subject_id == subject_id & x$history$oc == m & x$history$time <= s, ]
    h <- h[order(h$time), ]
    cuts <- x$cutoffs[[m]]
    yr <- c(h$y, cuts)
    ylim <- if (length(yr)) grDevices::extendrange(yr, f = .06) else c(0, 1)
    if (!diff(ylim)) ylim <- ylim + c(-1,1) * max(1, abs(ylim[1]) * .05)
    xlim <- range(c(h$time, s, times))
    graphics::plot(xlim, ylim, type = "n", xlab = "", ylab = "", ...,
      main = paste(m, "at landmark", s))
    graphics::mtext("Time", 1, 2)
    graphics::mtext(paste(m, unique(d$scale), sep = " - "), 2, 2.6, las = 0)
    graphics::axis(4, at = seq(ylim[1], ylim[2], length.out = 5), labels = paste0(seq(0,100,25), "%"))
    graphics::mtext("Predicted probability", 4, 2.8, las = 0)
    if (nrow(h)) graphics::lines(h$time, h$y, type = "o", pch = 16, cex = .6)
    graphics::abline(v = s, lty = 2)
    labels <- c(event_label, paste0("[", c("-Inf", format(cuts, trim = TRUE)), ", ",
                                      c(format(cuts, trim = TRUE), "Inf"), ")"))
    colours <- c("#382F39", grDevices::hcl.colors(length(cuts)+1L, "Viridis"))
    mat <- vapply(times, function(t) d$probability[d$time == t], numeric(length(labels)))
    bottom <- rep(ylim[1], length(times))
    for (j in seq_along(labels)) {
      top <- bottom + diff(ylim) * mat[j, ]
      if (length(times) == 1L) {
        graphics::segments(times, bottom, times, top, col = colours[j], lwd = 8, lend = 1)
      } else {
        graphics::polygon(c(times, rev(times)), c(bottom, rev(top)), col = colours[j], border = NA)
      }
      bottom <- top
    }
    usr <- graphics::par("usr")
    line_height <- graphics::par("csi") * graphics::par("mex") * diff(usr[3:4]) / graphics::par("pin")[2L]
    graphics::legend(mean(usr[1:2]), usr[3L] - 3.0 * line_height,
      xjust = .5, yjust = 1, legend = labels, fill = colours, border = NA,
      bty = "n", ncol = min(length(labels), 4L), cex = .75, xpd = NA)
  }
  invisible(x)
}
