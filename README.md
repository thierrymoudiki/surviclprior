# surviclprior

The synthetic survival-data prior of **SurvICL** (Alberge et al.,
[arXiv:2610.22242](https://arxiv.org/abs/2610.22242)), in R. This is an
independent implementation of the prior only, not affiliated with the
SurvICL authors.

## Quickstart

```r
install.packages("surviclprior_0.1.0.tar.gz", repos = NULL, type = "source")
library(surviclprior)

# 1. Define the prior: each dataset gets 500-2000 rows and 5-50 features
prior <- SurvICLPrior$new(n_rows = c(500, 2000), n_features = c(5, 50), seed = 42)

# 2. Sample 100 datasets, 80% of each one's rows in train
datasets <- prior$sample_datasets(n_datasets = 100, train_fraction = 0.8)
datasets

# 3. Use the data: train and test are lists of data frames
datasets$train[[1]]          # training rows of dataset 1
datasets$test[[1]]           # test rows of dataset 1
datasets$feature_names[[1]]  # which columns are features

# 4. True survival curves of individuals 1 and 2 in test[[1]]
datasets$survival_curve(dataset = 1, from = "test", rows = 1:2,
                        times = c(0.5, 1, 2))
plot(datasets, dataset = 1)
datasets$plot_overview()     # first 8 datasets side by side
```

## Columns of each data frame

| column | meaning |
|---|---|
| `x1`, `x2`, ... | features (numeric or factor) |
| `observed_time` | time of event or censoring, whichever came first |
| `event_observed` | `TRUE` if the event was observed, `FALSE` if censored |
| `true_event_time_1` ... `_5` | uncensored event times, 5 independent draws (the paper's training targets) |
| `true_risk_score` | the individual's risk; higher means shorter survival |

Times are divided by each dataset's mean observed time, so a time of 1 is
"the average observed time".

## Settings

`SurvICLPrior$new()`:

* `n_rows`: a number, or `c(min, max)` to draw it for each dataset (default 1024),
* `n_features`: a number, or `c(min, max)` (default `c(1, 100)`),
* `drop_unpredictable`: discard datasets that a random survival forest cannot
  predict better than the population average, as the paper does (needs the
  `ranger` package; default `FALSE`),
* `seed`.

`$sample_datasets()`:

* `n_datasets` (required),
* `train_fraction` (required): share of rows in `train`, a number or
  `c(min, max)` to draw it for each dataset. The paper pre-trains with
  `c(0.03, 0.9)`, so the model also learns from very small training sets,
* `show_progress`: text progress bar (default: on in interactive sessions).

## What comes from the paper

Graph and feature counts, the baseline-hazard form with 1-5 Gaussian bumps,
the proportional-odds model, five label draws, 50% end-of-study censoring,
10% grid coarsening, the 95% censoring filter, mean-duration scaling, and
1024 rows, and the paper's 3-90% train share as an option. The paper leaves the hazard parameter
ranges, the function `f`, and the feature-graph internals unspecified; this
package fixes its own values for those.
