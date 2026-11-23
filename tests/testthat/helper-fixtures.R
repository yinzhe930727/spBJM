sbjm_fixture <- function(n = 48L, seed = 10L) {
  set.seed(seed)
  subject <- data.frame(
    id = seq_len(n), fup = stats::runif(n, 2.5, 7),
    event = stats::rbinom(n, 1, 0.65), age = stats::rnorm(n, 55, 8),
    sex = factor(rep(c("F", "M"), length.out = n))
  )
  subject$age_z <- as.numeric(scale(subject$age))
  wide <- merge(subject, data.frame(visit = c(0, 0.5, 1)))
  wide$m1 <- 0.03 * wide$age + 0.2 * wide$visit + stats::rnorm(nrow(wide))
  wide$m2 <- exp(0.01 * wide$age - 0.1 * wide$visit +
                   stats::rnorm(nrow(wide), sd = 0.2))
  long <- rbind(
    transform(wide, marker = "m1", value = m1),
    transform(wide, marker = "m2", value = m2)
  )
  list(subject = subject, wide = wide, long = long)
}

prepare_fixture <- function(n = 48L, seed = 10L) {
  fixture <- sbjm_fixture(n, seed)
  sbjm_prepare(
    fixture$long, id = "id", time = "visit", event_time = "fup",
    event = "event", marker = "marker", value = "value",
    markers = c("m1", "m2"), baseline = ~ age_z + sex,
    transform = c(m2 = "log")
  )
}
