# Use the current package on synthetic data. This quick example illustrates
# the API and is separate from the larger experiments reported in the paper.
source("scripts/common.R")
use_library("current")
set.seed(101)
n <- 240
follow_up <- rexp(n, rate = 0.15)
group <- rbinom(n, size = 1, prob = 0.5)
intercept <- rnorm(n, sd = 0.7)

# Visits occur every half year until the event or year 8. Everyone event-free
# at 8 shares the same slope, matching the two-part model with tau = 8.
# The fit receives observed follow-up and event status, never a censored event time.
study <- do.call(rbind, lapply(seq_len(n), function(i) {
  end <- min(follow_up[i], 8)
  times <- seq(0, end, by = 0.5)
  slope <- 0.15 * sin(min(follow_up[i], 8))
  data.frame(
    id = as.character(i), visit = times, group = group[i],
    end = end, event = as.integer(follow_up[i] <= 8),
    marker = group[i] + slope * times + intercept[i] + rnorm(length(times), sd = 0.5)
  )
}))
# Wide format means one row per visit and one column per biomarker.
training <- sbjm_prepare(study,
  format = "wide", id = "id", time = "visit",
  markers = "marker", baseline = ~group, event_time = "end", event = "event"
)
model <- sbjm_fit(training,
  tau = 8, random = "RI", covariance = "IND",
  sharing = "shared", covariance_time = "constant", df = 5
)
print(model$fit[c("converged", "lambda_converged", "qualified")])
if (!isTRUE(model$fit$qualified)) {
  warning("The example fit did not pass all numerical checks. Treat its predictions as illustrative.")
}

# A new person has only three measurements by year 2. We omit the outcome
# columns because the future outcome is unknown at the landmark.
history <- data.frame(
  id = "new", visit = 0:2, marker = c(1.0, 0.9, 0.7),
  group = 1
)
prediction <- predict(model, newdata = history, landmark = 2, horizon = 1:3)
risk <- as.data.frame(prediction)
stopifnot(nrow(risk) == 3, all(is.finite(risk$risk)), all(risk$risk >= 0 & risk$risk <= 1))
print(risk[, c("landmark", "horizon", "risk")])
