test_that("one preparer handles long and wide data", {
  fixture <- sbjm_fixture()
  long <- sbjm_prepare(
    fixture$long, id = "id", time = "visit", event_time = "fup",
    event = "event", marker = "marker", value = "value",
    markers = c("m1", "m2"), baseline = ~ age_z + sex,
    transform = c(m2 = "log")
  )
  wide <- sbjm_prepare(
    fixture$wide, id = "id", time = "visit", event_time = "fup",
    event = "event", markers = c("m1", "m2"), baseline = ~ age_z + sex,
    format = "wide", transform = c(m2 = "log")
  )
  expect_s3_class(long, "sbjm_data")
  expect_identical(long$markers, c("m1", "m2"))
  expect_equal(long$data$y, wide$data$y, tolerance = 0)
  expect_equal(as.numeric(tapply(long$data$y, long$data$oc, mean)),
               c(0, 0), tolerance = 1e-14)
  expect_length(long$baseline, 2L)
})

test_that("recipes reuse training transformations and factor levels", {
  fixture <- sbjm_fixture()
  train <- fixture$long[fixture$long$id <= 30, ]
  test <- fixture$long[fixture$long$id > 30, ]
  training_subject <- train[!duplicated(train$id), ]
  age_center <- mean(training_subject$age)
  age_scale <- stats::sd(training_subject$age)
  train$age_z <- (train$age - age_center) / age_scale
  test$age_z <- (test$age - age_center) / age_scale
  prepared <- sbjm_prepare(
    train, id = "id", time = "visit", event_time = "fup",
    event = "event", marker = "marker", value = "value",
    markers = c("m2", "m1"), baseline = ~ age_z + sex,
    transform = c(m2 = "log")
  )
  baked <- sbjm_prepare(test, recipe = prepared$recipe)
  expect_identical(baked$markers, c("m2", "m1"))
  expect_identical(baked$recipe, prepared$recipe)
  expect_false(all(abs(tapply(baked$data$y, baked$data$oc, mean)) < 1e-12))

  unseen <- test
  unseen$sex <- factor("X")
  expect_error(sbjm_prepare(unseen, recipe = prepared$recipe),
               "new level|factor level|levels")
  path <- tempfile()
  saveRDS(prepared$recipe, path)
  expect_identical(readRDS(path), prepared$recipe)
})

test_that("preparation rejects silent truncation and invalid transforms", {
  fixture <- sbjm_fixture(12L)
  varying <- fixture$long
  varying$age[2L] <- varying$age[2L] + 1
  expect_error(
    sbjm_prepare(
      varying, id = "id", time = "visit", event_time = "fup",
      event = "event", marker = "marker", value = "value",
      baseline = "age"
    ),
    "constant within subject"
  )
  after <- fixture$long
  after$visit[1L] <- after$fup[1L] + 1
  expect_error(
    sbjm_prepare(
      after, id = "id", time = "visit", event_time = "fup",
      event = "event", marker = "marker", value = "value"
    ),
    "after event/censoring"
  )
  nonpositive <- fixture$long
  nonpositive$value[which(nonpositive$marker == "m2")[1L]] <- 0
  expect_error(
    sbjm_prepare(
      nonpositive, id = "id", time = "visit", event_time = "fup",
      event = "event", marker = "marker", value = "value",
      transform = c(m2 = "log")
    ),
    "positive"
  )
})

test_that("preparation enforces a reproducible input recipe", {
  fixture <- sbjm_fixture(12L)
  expect_error(
    sbjm_prepare(
      fixture$long, id = "id", time = "visit", event_time = "fup",
      event = "event", marker = "marker", value = "value",
      baseline = ~ age + sex
    ),
    "must be standardized"
  )
  expect_error(
    sbjm_prepare(
      fixture$long, id = "id", time = "visit", event_time = "fup",
      event = "event", marker = "marker", value = "value",
      baseline = ~ scale(age)
    ),
    "transform variables before"
  )
  duplicate <- rbind(fixture$long, fixture$long[1L, ])
  expect_error(
    sbjm_prepare(
      duplicate, id = "id", time = "visit", event_time = "fup",
      event = "event", marker = "marker", value = "value"
    ),
    "duplicate subject/time/marker"
  )
  constant <- fixture$long
  constant$value[constant$marker == "m1"] <- 1
  expect_error(
    sbjm_prepare(
      constant, id = "id", time = "visit", event_time = "fup",
      event = "event", marker = "marker", value = "value"
    ),
    "zero or undefined variation"
  )
  zero_follow_up <- fixture$long
  zero_follow_up$fup[zero_follow_up$id == zero_follow_up$id[1L]] <- 0
  expect_error(
    sbjm_prepare(
      zero_follow_up, id = "id", time = "visit", event_time = "fup",
      event = "event", marker = "marker", value = "value"
    ),
    "positive"
  )
  negative_visit <- fixture$long
  negative_visit$visit <- negative_visit$visit - 1
  expect_s3_class(sbjm_prepare(
    negative_visit, id = "id", time = "visit", event_time = "fup",
    event = "event", marker = "marker", value = "value"
  ), "sbjm_data")
})
