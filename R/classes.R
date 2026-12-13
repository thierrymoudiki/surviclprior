#' SurvICL synthetic survival-data prior
#'
#' Samples synthetic survival datasets from the prior of SurvICL
#' (Alberge et al., arXiv:2610.22242; independent implementation). Each
#' dataset has features from a random causal graph, event times from a random
#' baseline hazard combined with a proportional-odds model, and censoring from
#' a competing censoring process plus, in half of the datasets, an
#' end-of-study cutoff.
#'
#' All other settings follow the paper (or, where the paper gives no value,
#' fixed defaults of this package).
#'
#' @examples
#' prior <- SurvICLPrior$new(n_rows = c(200, 500), seed = 1)
#' datasets <- prior$sample_datasets(n_datasets = 3, train_fraction = 0.8)
#' datasets
#' head(datasets$train[[1]])
#' @export
SurvICLPrior <- R6::R6Class("SurvICLPrior",
  public = list(

    #' @description Create a prior.
    #' @param n_rows number of rows (individuals) per dataset: a single
    #'   number, or `c(min, max)` to draw it for each dataset. The paper uses 1024.
    #' @param n_features number of features: a single number, or `c(min, max)`
    #'   to draw it for each dataset. The paper uses `c(1, 100)`.
    #' @param drop_unpredictable if `TRUE`, discard datasets where a random
    #'   survival forest does not beat the population average survival curve,
    #'   as the paper does. Slower; needs the `ranger` package.
    #' @param seed optional random seed.
    initialize = function(n_rows = 1024, n_features = c(1, 100),
                          drop_unpredictable = FALSE, seed = NULL) {
      .check_bounds(n_rows, "n_rows", lower = 10)
      .check_bounds(n_features, "n_features", lower = 1)
      if (!is.logical(drop_unpredictable) || length(drop_unpredictable) != 1)
        stop("drop_unpredictable must be TRUE or FALSE", call. = FALSE)
      if (drop_unpredictable && !requireNamespace("ranger", quietly = TRUE))
        stop("drop_unpredictable = TRUE needs the 'ranger' package", call. = FALSE)
      cfg <- survicl_default_config()
      cfg$n_samples <- round(n_rows)
      cfg$n_features <- round(n_features)
      cfg$filter_predictable <- drop_unpredictable
      private$config <- cfg
      if (!is.null(seed)) set.seed(seed)
    },

    #' @description Sample datasets.
    #' @param n_datasets how many datasets to sample.
    #' @param train_fraction share of each dataset's rows that go to `train`
    #'   (the rest go to `test`): a single number such as `0.8`, or
    #'   `c(min, max)` to draw it for each dataset. The paper pre-trains with
    #'   `c(0.03, 0.9)`.
    #' @param show_progress show a text progress bar.
    #' @return a [SurvICLDatasets] object.
    sample_datasets = function(n_datasets, train_fraction,
                               show_progress = interactive()) {
      if (missing(n_datasets))
        stop("n_datasets is required: how many datasets to sample", call. = FALSE)
      if (missing(train_fraction))
        stop("train_fraction is required: the share of rows in train, ",
             "e.g. 0.8, or c(0.5, 0.9) to draw it per dataset", call. = FALSE)
      if (!is.numeric(n_datasets) || length(n_datasets) != 1 || n_datasets < 1)
        stop("n_datasets must be a single number >= 1", call. = FALSE)
      .check_bounds(train_fraction, "train_fraction", lower = 0, upper = 1,
                    open = TRUE)

      cfg <- private$config
      cfg$context_frac <- train_fraction
      n_datasets <- round(n_datasets)
      bar <- if (show_progress)
        utils::txtProgressBar(min = 0, max = n_datasets, style = 3)
      raw <- vector("list", n_datasets)
      for (i in seq_len(n_datasets)) {
        raw[[i]] <- generate_survicl_dataset(cfg)
        if (show_progress) utils::setTxtProgressBar(bar, i)
      }
      if (show_progress) close(bar)
      SurvICLDatasets$new(raw)
    },

    #' @description Print the settings.
    #' @param ... ignored.
    print = function(...) {
      cat("<SurvICLPrior>\n")
      cat("  rows per dataset    :", .fmt_bounds(private$config$n_samples), "\n")
      cat("  features            :", .fmt_bounds(private$config$n_features), "\n")
      cat("  drop unpredictable  :", private$config$filter_predictable, "\n")
      invisible(self)
    }
  ),
  private = list(config = NULL)
)


#' Synthetic survival datasets
#'
#' Returned by `SurvICLPrior$sample_datasets()`. Holds several datasets;
#' `train[[i]]` and `test[[i]]` are the two parts of dataset `i`.
#'
#' Every data frame has the same kind of columns:
#' * the features (`x1`, `x2`, ...; numeric or factor),
#' * `observed_time`: time of event or censoring, whichever came first,
#' * `event_observed`: `TRUE` if the event was observed, `FALSE` if censored,
#' * `true_event_time_1` ... `true_event_time_5`: uncensored event times
#'   (5 independent draws; the paper's training targets),
#' * `true_risk_score`: the individual's risk; higher means shorter survival.
#'
#' Times are divided by each dataset's mean observed time, so a time of 1 is
#' "the average observed time".
#'
#' @examples
#' datasets <- SurvICLPrior$new(n_rows = 300, seed = 2)$
#'   sample_datasets(n_datasets = 2, train_fraction = 0.8)
#' head(datasets$test[[1]])
#' datasets$survival_curve(dataset = 1, from = "test", rows = 1:3,
#'                         times = c(0.5, 1, 2))
#' plot(datasets, dataset = 1)
#' @export
SurvICLDatasets <- R6::R6Class("SurvICLDatasets",
  public = list(
    #' @field train list of data frames, one per dataset: the training rows.
    train = NULL,
    #' @field test list of data frames, one per dataset: the test rows.
    test = NULL,
    #' @field feature_names list of character vectors: the feature columns
    #'   of each dataset.
    feature_names = NULL,
    #' @field info list, one per dataset: what was sampled (graph size,
    #'   baseline hazard, censoring, time scale, ...).
    info = NULL,

    #' @description Built by `SurvICLPrior`; not called directly.
    #' @param raw list of datasets produced by the internal generator.
    initialize = function(raw) {
      private$raw <- raw
      parts <- lapply(raw, .split_dataset)
      self$train <- lapply(parts, `[[`, "train")
      self$test  <- lapply(parts, `[[`, "test")
      self$feature_names <- lapply(raw, function(r) names(r$X))
      self$info <- lapply(raw, `[[`, "meta")
    },

    #' @description True probability of surviving past each time, for some
    #'   individuals of one dataset.
    #' @param dataset which dataset (its number).
    #' @param from `"test"` or `"train"`: the data frame that `rows` point into.
    #' @param rows row numbers in `test[[dataset]]` or `train[[dataset]]`
    #'   (default: all of them).
    #' @param times time points, on the scale of `observed_time`.
    #' @return data.frame with columns `dataset`, `from`, `row`, `time`,
    #'   `survival_probability`.
    survival_curve = function(dataset, from = c("test", "train"), rows = NULL,
                              times) {
      private$check_dataset(dataset)
      from <- match.arg(from)
      r <- private$raw[[dataset]]
      map <- which(if (from == "train") r$is_context else !r$is_context)
      if (is.null(rows)) rows <- seq_along(map)
      if (any(rows < 1 | rows > length(map)))
        stop(sprintf("rows must be between 1 and %d (the rows of %s[[%d]])",
                     length(map), from, dataset), call. = FALSE)
      S <- survicl_survival(r, times, map[rows])
      data.frame(dataset = dataset, from = from,
                 row = rep(rows, times = length(times)),
                 time = rep(times, each = length(rows)),
                 survival_probability = as.vector(S))
    },

    #' @description Plot one dataset: true survival curves for a spread of
    #'   individuals, the population and baseline curves, the Kaplan-Meier
    #'   estimate and the baseline hazard.
    #' @param dataset which dataset (its number).
    #' @param n_curves number of individual curves to draw.
    #' @param file optional `.png` or `.pdf` path to save to.
    plot = function(dataset = 1, n_curves = 12, file = NULL) {
      private$check_dataset(dataset)
      plot_survicl(private$raw[[dataset]], n_curves = n_curves, file = file)
      invisible(self)
    },

    #' @description Plot several datasets side by side: Kaplan-Meier
    #'   estimate against the true population survival curve.
    #' @param datasets which datasets (default: the first 8).
    #' @param file optional `.png` or `.pdf` path to save to.
    plot_overview = function(datasets = seq_len(min(8, length(self$train))),
                             file = NULL) {
      for (d in datasets) private$check_dataset(d)
      plot_survicl_grid(private$raw[datasets], ncol = min(4, length(datasets)),
                        file = file)
      invisible(self)
    },

    #' @description Print a summary.
    #' @param ... ignored.
    print = function(...) {
      n_tr <- vapply(self$train, nrow, numeric(1))
      n_te <- vapply(self$test, nrow, numeric(1))
      n_ft <- lengths(self$feature_names)
      cens <- vapply(self$info, `[[`, numeric(1), "censor_rate")
      rng <- function(v, fmt = "%d") if (min(v) == max(v)) sprintf(fmt, min(v))
        else paste(sprintf(fmt, min(v)), "to", sprintf(fmt, max(v)))
      cat("<SurvICLDatasets>", length(self$train), "dataset(s)\n")
      cat("  rows        :", rng(n_tr + n_te), "\n")
      cat("  train share :", rng(round(100 * n_tr / (n_tr + n_te)), "%d%%"), "\n")
      cat("  features    :", rng(n_ft), "\n")
      cat("  censored    :", rng(round(100 * cens), "%d%%"), "\n")
      invisible(self)
    }
  ),
  private = list(
    raw = NULL,
    check_dataset = function(dataset) {
      n <- length(private$raw)
      if (!is.numeric(dataset) || length(dataset) != 1 || dataset < 1 || dataset > n)
        stop(sprintf("dataset must be a number between 1 and %d", n), call. = FALSE)
    }
  )
)

#' @export
plot.SurvICLDatasets <- function(x, dataset = 1, ...) x$plot(dataset = dataset, ...)


# ---- helpers -----------------------------------------------------------------

.split_dataset <- function(raw) {
  truth <- as.data.frame(raw$latent_time)
  names(truth) <- sprintf("true_event_time_%d", seq_along(truth))
  all <- data.frame(raw$X, observed_time = raw$time,
                    event_observed = raw$event == 1, truth,
                    true_risk_score = raw$eta,
                    check.names = FALSE, row.names = NULL)
  train <- all[raw$is_context, , drop = FALSE]
  test  <- all[!raw$is_context, , drop = FALSE]
  rownames(train) <- NULL; rownames(test) <- NULL
  list(train = train, test = test)
}

.check_bounds <- function(v, name, lower = -Inf, upper = Inf, open = FALSE) {
  ok <- is.numeric(v) && length(v) %in% 1:2 && !anyNA(v) &&
    v[1] <= v[length(v)] &&
    (if (open) all(v > lower & v < upper) else all(v >= lower & v <= upper))
  if (!ok) {
    lim <- if (open) sprintf("strictly between %g and %g", lower, upper)
      else if (is.finite(upper)) sprintf("between %g and %g", lower, upper)
      else sprintf("at least %g", lower)
    stop(name, " must be a number or c(min, max), ", lim, call. = FALSE)
  }
  invisible(TRUE)
}

.fmt_bounds <- function(v) {
  if (length(v) == 2) sprintf("%g to %g", v[1], v[2]) else format(v)
}
