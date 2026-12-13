raw_of <- function(x, i) x$.__enclos_env__$private$raw[[i]]

test_that("sampled datasets are valid", {
  s <- SurvICLPrior$new(seed = 1)$sample_datasets(2, train_fraction = 0.8,
                                                  show_progress = FALSE)
  expect_s3_class(s, "SurvICLDatasets")
  expect_type(s$train, "list"); expect_type(s$test, "list")
  expect_length(s$train, 2); expect_length(s$test, 2)
  for (i in 1:2) {
    tr <- s$train[[i]]; te <- s$test[[i]]
    expect_s3_class(tr, "data.frame")
    expect_equal(nrow(tr) + nrow(te), 1024)
    expect_equal(nrow(tr), round(0.8 * 1024))
    expect_identical(names(tr), names(te))
    both <- rbind(tr, te)
    expect_true(all(both$observed_time > 0))
    expect_type(both$event_observed, "logical")
    expect_true(all(c(paste0("true_event_time_", 1:5), "true_risk_score") %in% names(both)))
    expect_equal(mean(both$observed_time), 1)
    expect_true(all(s$feature_names[[i]] %in% names(tr)))
  }
})

test_that("n_datasets and train_fraction are required and checked", {
  p <- SurvICLPrior$new(n_rows = 50, n_features = 2, seed = 2)
  expect_error(p$sample_datasets(train_fraction = 0.8), "n_datasets is required")
  expect_error(p$sample_datasets(2), "train_fraction is required")
  expect_error(p$sample_datasets(2, train_fraction = 1.2), "train_fraction")
  expect_error(p$sample_datasets(2, train_fraction = c(0.9, 0.5)), "train_fraction")
})

test_that("train_fraction bounds are respected per dataset", {
  p <- SurvICLPrior$new(n_rows = 400, n_features = 3, seed = 3)
  s <- p$sample_datasets(15, train_fraction = c(0.5, 0.9), show_progress = FALSE)
  share <- vapply(seq_along(s$train), function(i)
    nrow(s$train[[i]]) / (nrow(s$train[[i]]) + nrow(s$test[[i]])), numeric(1))
  expect_true(all(share >= 0.495 & share <= 0.905))
  expect_gt(length(unique(share)), 1)
})

test_that("n_rows bounds are respected per dataset", {
  p <- SurvICLPrior$new(n_rows = c(100, 300), n_features = 3, seed = 7)
  s <- p$sample_datasets(20, train_fraction = 0.7, show_progress = FALSE)
  sizes <- vapply(seq_along(s$train), function(i)
    nrow(s$train[[i]]) + nrow(s$test[[i]]), numeric(1))
  expect_true(all(sizes >= 100 & sizes <= 300))
  expect_gt(length(unique(sizes)), 1)
})

test_that("the seed makes sampling reproducible", {
  a <- SurvICLPrior$new(seed = 3)$sample_datasets(1, 0.8, show_progress = FALSE)
  b <- SurvICLPrior$new(seed = 3)$sample_datasets(1, 0.8, show_progress = FALSE)
  expect_identical(a$train, b$train)
})

test_that("survival_curve matches the proportional-odds formula", {
  s <- SurvICLPrior$new(seed = 4)$sample_datasets(2, 0.8, show_progress = FALSE)
  t <- c(0.5, 1, 2)
  for (from in c("test", "train")) {
    curve <- s$survival_curve(dataset = 2, from = from, rows = 3, times = t)
    expect_named(curve, c("dataset", "from", "row", "time", "survival_probability"))
    S0 <- exp(-raw_of(s, 2)$model$baseline$H0(t * s$info[[2]]$time_scale))
    eta <- if (from == "test") s$test[[2]]$true_risk_score[3] else s$train[[2]]$true_risk_score[3]
    expect_equal(curve$survival_probability, 1 / ((1 - S0) / S0 * exp(eta) + 1),
                 tolerance = 1e-8)
  }
  expect_error(s$survival_curve(dataset = 1, rows = 1e6, times = 1), "rows must be between")
  expect_error(s$survival_curve(dataset = 9, times = 1), "dataset must be")
})

test_that("true survival agrees with the simulated event times", {
  s <- SurvICLPrior$new(seed = 5)$sample_datasets(1, 0.5, show_progress = FALSE)
  te <- as.matrix(s$test[[1]][paste0("true_event_time_", 1:5)])
  q <- stats::quantile(te, c(.2, .5, .8), names = FALSE)
  simulated <- sapply(q, function(v) mean(te > v))
  curve <- s$survival_curve(dataset = 1, from = "test", times = q)
  exact <- tapply(curve$survival_probability, curve$time, mean)
  expect_lt(max(abs(simulated - exact)), 0.05)
})

test_that("plots and progress bar", {
  p <- SurvICLPrior$new(n_rows = 200, n_features = 5, seed = 6)
  out <- capture.output(s <- p$sample_datasets(3, 0.8, show_progress = TRUE))
  expect_true(any(grepl("100%", out)))
  f1 <- tempfile(fileext = ".png"); f2 <- tempfile(fileext = ".png")
  s$plot(dataset = 2, file = f1)
  s$plot_overview(file = f2)
  expect_true(file.exists(f1) && file.exists(f2))
})
