# Internal engine: sampling the SurvICL prior. Not exported.
# =============================================================================
#  SurvICL synthetic data prior -- R implementation
#
#  Reference: Alberge et al., "SurvICL: A Foundation Model for In-Context
#  Survival Analysis", arXiv:2610.22242v1 (Section 5, Table 2, Appendix C).
#
#  Pipeline for one synthetic dataset
#    1. Features x      : random structural causal model (SCM), 2-32 nodes,
#                         1-100 features, numerical + categorical
#                         (paper defers to the TabICLv2 SCM prior).
#    2. Risk eta(x)     : random nonlinear function of SCM nodes.
#    3. Baseline hazard : h0(t) = a*softplus(f(t/t_max))
#                                 + sum_k A_k exp(-(t-mu_k)^2 / (2 sigma_k^2)),
#                         K ~ U{1..5}; S0 = exp(-H0).
#    4. Event times     : proportional odds (paper's final prior)
#                         S(t|x) = 1 / ((1-S0)/S0 * exp(eta) + 1)
#                         t* = H0^{-1}( log(1 + exp(-eta)(1/U - 1)) ),
#                         5 latent draws per individual.
#                         Other structural families of Appendix Table 9
#                         (cox, transform, ah, ach, aft_homo, aft_hetero,
#                         grand_mix) are available via `family=`.
#    5. Censoring       : (i) concurrent censoring time from its own
#                         baseline + individual hazard; (ii) in 50% of
#                         datasets a shared end-of-study cutoff applied to a
#                         random subset; observed = min(event, censoring).
#    6. Ties            : with prob. 0.1, times are coarsened to a grid.
#    7. Filters         : reject if > 95% censored; optionally reject
#                         "non-predictable" datasets (marginal Kaplan-Meier
#                         beats an ExtraTrees survival forest on IBS).
#    8. Normalisation   : times divided by the mean observed duration;
#                         n = 1024 rows, context fraction ~ U[0.03, 0.9].
#
#  Where the paper gives no numbers (it lists the survival parameter range
#  only as "Wide", and does not define f or the SCM internals), the defaults
#  below are choices of this implementation. They are all exposed in
#  `survicl_default_config()`.
#
#  Dependencies: base R only. Optional: {ranger} for the predictability filter.
# =============================================================================


# ---------------------------------------------------------------- utilities --

.softplus <- function(z) ifelse(z > 30, z, log1p(exp(z)))
.sigmoid  <- function(z) 1 / (1 + exp(-z))
.runif_log <- function(n, lo, hi) exp(runif(n, log(lo), log(hi)))
.rint <- function(lo, hi) if (lo == hi) lo else sample(lo:hi, 1)
.standardise <- function(v) {
  s <- sd(v)
  if (!is.finite(s) || s < 1e-12) return(v - mean(v))
  (v - mean(v)) / s
}

.activations <- list(
  identity = function(z) z,
  tanh     = tanh,
  relu     = function(z) pmax(z, 0),
  leaky    = function(z) ifelse(z > 0, z, 0.1 * z),
  sigmoid  = .sigmoid,
  sin      = sin,
  abs      = abs,
  square   = function(z) z^2 / 3,
  softplus = .softplus,
  step     = function(z) as.numeric(z > 0),
  cube     = function(z) z^3 / 5,
  exp_neg  = function(z) exp(-z^2)
)
.random_activation <- function() {
  f <- .activations[[sample(length(.activations), 1)]]
  function(z) { out <- f(z); dim(out) <- dim(z); out }   # keep matrix shape
}


# ----------------------------------------------------------- configuration --

# Default hyper-parameters of the prior.
# Values marked [paper] come from arXiv:2610.22242; the rest are
# implementation choices for quantities the paper does not specify.
survicl_default_config <- function() {
  list(
    # dataset shape
    n_samples         = 1024,          # [paper]
    context_frac      = c(0.03, 0.9),  # [paper]
    n_nodes           = c(2, 32),      # [paper]
    n_features        = c(1, 100),     # [paper]
    n_label_draws     = 5,             # [paper] latent event-time draws per row

    # SCM feature prior
    edge_prob         = c(0.15, 0.6),
    noise_sd          = c(0.01, 0.5),
    p_tree_mechanism  = 0.25,          # share of nodes using a tree-like mechanism
    p_categorical     = c(0, 0.5),     # per-dataset share of categorical features
    n_categories      = c(2, 10),
    missing_rate      = 0,             # set >0 to inject MCAR missingness

    # risk function eta(x)
    eta_scale         = c(0.3, 3),     # sd of eta after standardisation

    # baseline hazard
    K_bumps           = c(1, 5),       # [paper]
    t_max             = c(1, 100),
    a_rate            = c(0.2, 5),     # a = a_rate / t_max
    bump_rel_height   = c(0.1, 10),    # A_k = a * this
    bump_rel_width    = c(0.01, 0.3),  # sigma_k = t_max * this
    f_hidden          = 16,            # f = random 1-D MLP
    grid_size         = 4000,
    grid_span         = 4,             # grid covers [0, grid_span * t_max]

    # structural family
    family            = "po",          # [paper] final prior uses PO
    transform_rho     = c(0.05, 3),    # [paper] Aranda-Ordaz rho
    ah_c              = c(0.1, 1),     # additive-hazard amplitude, x mean h0
    aft_hetero_scale  = c(0.1, 0.8),

    # censoring
    p_admin_cutoff    = 0.5,           # [paper]
    admin_subset_frac = c(0.2, 1),
    admin_quantile    = c(0.3, 0.95),
    censor_level      = c(0.05, 3),    # censoring hazard / event hazard scale
    p_no_concurrent   = 0.1,           # datasets with admin censoring only

    # ties
    p_grid_coarsen    = 0.1,           # [paper, App. Table 10]
    grid_levels       = c(5, 50),

    # filters
    max_censor_frac   = 0.95,          # [paper]
    filter_predictable = FALSE,        # [paper] uses this; needs {ranger}
    max_tries         = 50,

    # normalisation
    scale_by_mean_duration = TRUE      # [paper]
  )
}

.draw <- function(r, integer = FALSE) {
  if (length(r) == 1) return(r)
  if (integer) .rint(r[1], r[2]) else runif(1, r[1], r[2])
}


# --------------------------------------------------- 1. SCM feature prior ---

# Sample a random DAG and propagate n samples through it.
# Returns the node matrix (all latent columns), the features and metadata.
sample_scm <- function(n, cfg = survicl_default_config()) {
  n_nodes    <- .draw(cfg$n_nodes, TRUE)
  n_features <- .draw(cfg$n_features, TRUE)

  # each node is a vector of `d` latent columns, enough to host the features
  d <- max(1L, ceiling((n_features + 2) / n_nodes)) + sample(0:1, 1)

  # random DAG in topological order (lower-triangular adjacency)
  p_edge <- .draw(cfg$edge_prob)
  adj <- matrix(FALSE, n_nodes, n_nodes)
  for (j in seq_len(n_nodes)[-1]) {
    adj[seq_len(j - 1), j] <- runif(j - 1) < p_edge
    # keep the graph mostly connected
    if (!any(adj[, j]) && runif(1) < 0.8) adj[sample(j - 1, 1), j] <- TRUE
  }

  noise_sd <- .draw(cfg$noise_sd)
  root_type <- sample(c("normal", "uniform", "mixture", "heavy"), 1)
  root_sample <- function(m) {
    switch(root_type,
      normal  = rnorm(m),
      uniform = runif(m, -sqrt(3), sqrt(3)),
      mixture = {
        k <- sample(2:4, 1); ctr <- rnorm(k, sd = 2)
        ctr[sample(k, m, TRUE)] + rnorm(m, sd = 0.5)
      },
      heavy   = rt(m, df = 3) / sqrt(3)
    )
  }

  nodes <- vector("list", n_nodes)
  for (j in seq_len(n_nodes)) {
    pa <- which(adj[, j])
    if (length(pa) == 0) {
      nodes[[j]] <- matrix(root_sample(n * d), n, d)
      next
    }
    X <- do.call(cbind, nodes[pa])
    if (runif(1) < cfg$p_tree_mechanism) {
      # tree-like mechanism: random axis-aligned splits -> piecewise constant
      out <- matrix(0, n, d)
      for (c in seq_len(d)) {
        depth <- sample(1:4, 1)
        leaf <- integer(n)
        for (s in seq_len(depth)) {
          v <- X[, sample(ncol(X), 1)]
          leaf <- leaf * 2L + as.integer(v > quantile(v, runif(1, 0.2, 0.8)))
        }
        vals <- rnorm(2^depth)
        out[, c] <- vals[leaf + 1L]
      }
    } else {
      # MLP-like mechanism: random linear map + random activation
      W <- matrix(rnorm(ncol(X) * d, sd = 1 / sqrt(ncol(X))), ncol(X), d)
      act <- .random_activation()
      out <- act(X %*% W + matrix(rnorm(d, sd = 0.5), n, d, byrow = TRUE))
    }
    out <- apply(out, 2, .standardise)
    out <- matrix(out, n, d)
    nodes[[j]] <- out + matrix(rnorm(n * d, sd = noise_sd), n, d)
  }

  Z <- do.call(cbind, nodes)
  node_of_col <- rep(seq_len(n_nodes), each = d)

  # features = random subset of latent columns (others stay hidden)
  feat_cols <- sample(ncol(Z), min(n_features, ncol(Z)))
  Xf <- as.data.frame(Z[, feat_cols, drop = FALSE])
  names(Xf) <- sprintf("x%d", seq_along(feat_cols))

  # categorical features: quantile-binning + random label permutation
  p_cat <- .draw(cfg$p_categorical)
  is_cat <- runif(length(feat_cols)) < p_cat
  for (i in which(is_cat)) {
    k <- .draw(cfg$n_categories, TRUE)
    br <- unique(quantile(Xf[[i]], sort(runif(k - 1))))
    lev <- findInterval(Xf[[i]], br) + 1L
    perm <- sample(max(lev))
    Xf[[i]] <- factor(perm[lev])
  }

  list(Z = Z, X = Xf, node_of_col = node_of_col, feat_cols = feat_cols,
       adj = adj, is_cat = is_cat, n_nodes = n_nodes, d = d)
}


# ------------------------------------------------------ 2. risk eta(x) ------

# Random nonlinear function of the SCM (a "target node", as in TabICL-style
# priors). Uses a small random MLP over a few randomly chosen nodes, so eta
# depends on observed features, hidden confounders, or both.
sample_eta <- function(scm, cfg = survicl_default_config()) {
  n_src <- min(scm$n_nodes, sample(1:3, 1))
  # prefer later (more downstream) nodes
  w <- seq_len(scm$n_nodes)^1.5
  src_nodes <- sample(scm$n_nodes, n_src, prob = w)
  cols <- which(scm$node_of_col %in% src_nodes)
  X <- scm$Z[, cols, drop = FALSE]
  h <- sample(4:16, 1)
  W1 <- matrix(rnorm(ncol(X) * h, sd = 1 / sqrt(ncol(X))), ncol(X), h)
  act <- .random_activation()
  H <- act(X %*% W1 + matrix(rnorm(h), nrow(X), h, byrow = TRUE))
  eta <- .standardise(drop(H %*% rnorm(h)))
  eta * .draw(cfg$eta_scale)
}


# -------------------------------------------- 3. random baseline hazard -----

# Sample h0(t) = a*softplus(f(t/t_max)) + sum_k A_k N-bump(t; mu_k, sigma_k)
# and tabulate H0 on a grid. Returns closures H0(t), H0inv(H), h0(t).
sample_baseline <- function(cfg = survicl_default_config()) {
  t_max <- .runif_log(1, cfg$t_max[1], cfg$t_max[2])
  a     <- .runif_log(1, cfg$a_rate[1], cfg$a_rate[2]) / t_max
  K     <- .draw(cfg$K_bumps, TRUE)
  A     <- a * .runif_log(K, cfg$bump_rel_height[1], cfg$bump_rel_height[2])
  mu    <- runif(K, 0, t_max)
  sig   <- t_max * .runif_log(K, cfg$bump_rel_width[1], cfg$bump_rel_width[2])

  # f: random 1-D MLP (the paper does not define f; this gives smooth,
  # non-monotone shapes covering increasing / decreasing / bathtub hazards)
  hdim <- cfg$f_hidden
  w1 <- rnorm(hdim, sd = 3); b1 <- rnorm(hdim, sd = 1.5)
  w2 <- rnorm(hdim, sd = 1 / sqrt(hdim)); b2 <- rnorm(1)
  act <- sample(list(tanh, sin, function(z) pmax(z, 0)), 1)[[1]]
  f <- function(u) drop(act(outer(u, w1) + matrix(b1, length(u), hdim, byrow = TRUE)) %*% w2) + b2

  h0 <- function(t) {
    bumps <- if (K > 0) rowSums(sapply(seq_len(K), function(k)
      A[k] * exp(-(t - mu[k])^2 / (2 * sig[k]^2)))) else 0
    a * .softplus(f(t / t_max)) + bumps
  }

  tg <- seq(0, cfg$grid_span * t_max, length.out = cfg$grid_size)
  hg <- pmax(h0(tg), 1e-10)
  Hg <- c(0, cumsum(diff(tg) * (head(hg, -1) + tail(hg, -1)) / 2))
  # beyond the grid: extrapolate with a constant hazard (keeps H0 invertible)
  h_end <- max(hg[length(hg)], a * 1e-3)
  t_end <- tg[length(tg)]; H_end <- Hg[length(Hg)]

  H0 <- function(t) {
    out <- approx(tg, Hg, xout = pmin(t, t_end), rule = 2)$y
    out + pmax(t - t_end, 0) * h_end
  }
  H0inv <- function(H) {
    H <- pmax(H, 0)
    out <- approx(Hg, tg, xout = pmin(H, H_end), rule = 2, ties = "ordered")$y
    out + pmax(H - H_end, 0) / h_end
  }
  list(h0 = h0, H0 = H0, H0inv = H0inv, grid_t = tg, grid_h = hg,
       grid_H = Hg, t_max = t_max,
       params = list(a = a, K = K, A = A, mu = mu, sigma = sig, t_max = t_max))
}


# ---------------------------------------- 4. structural families / sampling --

# Draw event times given a baseline, a risk vector and a structural family.
# Returns an n x n_draws matrix of latent times.
# Families follow Appendix Table 9 of the paper.
sample_times <- function(base, eta, family = "po", n_draws = 1,
                         cfg = survicl_default_config(), eta2 = NULL) {
  n <- length(eta)
  fam <- family
  if (fam == "grand_mix") fam <- sample(c("cox", "aft_homo", "po", "ah"), 1)
  if (fam == "cox_aft")   fam <- sample(c("cox", "aft_homo"), 1)
  rho <- .draw(cfg$transform_rho)
  c_ah <- .draw(cfg$ah_c) * mean(base$grid_h)

  # ah needs per-row cumulative hazards; precompute once
  if (fam == "ah") {
    tg <- base$grid_t
    shift <- c_ah * tanh(eta)
    Hmat <- t(sapply(shift, function(s) {
      hh <- pmax(base$grid_h + s, 1e-10)
      c(0, cumsum(diff(tg) * (head(hh, -1) + tail(hh, -1)) / 2))
    }))
  }
  if (fam %in% c("aft_homo", "aft_hetero")) {
    ref <- log(base$H0inv(rexp(20000)))
    m_ref <- mean(ref[is.finite(ref)])
    if (fam == "aft_hetero") {
      if (is.null(eta2)) eta2 <- rnorm(n)
      s_x <- exp(.draw(cfg$aft_hetero_scale) * .standardise(eta2))
    }
  }

  one_draw <- function() {
    U <- runif(n)
    E <- -log(U)
    switch(fam,
      po = base$H0inv(log1p(exp(-eta) * (1 / U - 1))),          # [paper eq.]
      cox = base$H0inv(E * exp(-eta)),
      transform = base$H0inv(log1p(exp(-eta) * (U^(-rho) - 1)) / rho),
      ach = base$H0inv(E * exp(eta)) * exp(-eta),
      ah = vapply(seq_len(n), function(i) {
        Hi <- Hmat[i, ]
        if (E[i] <= Hi[length(Hi)])
          approx(Hi, base$grid_t, xout = E[i], ties = "ordered")$y
        else base$grid_t[length(base$grid_t)] +
          (E[i] - Hi[length(Hi)]) / max(base$grid_h[length(base$grid_h)] + shift[i], 1e-6)
      }, numeric(1)),
      aft_homo = exp(-eta + (log(base$H0inv(E)) - m_ref) + m_ref),
      aft_hetero = exp(-eta + s_x * (log(base$H0inv(E)) - m_ref) + m_ref),
      stop("unknown family: ", fam)
    )
  }
  out <- replicate(n_draws, one_draw())
  out <- matrix(out, n, n_draws)
  out[out <= 0 | !is.finite(out)] <- .Machine$double.eps
  attr(out, "family_used") <- fam
  # everything needed to recompute the exact S(t|x) later (see survicl_survival)
  attr(out, "params") <- list(
    family = fam, rho = rho, c_ah = c_ah,
    m_ref = if (exists("m_ref", inherits = FALSE)) m_ref else NULL,
    s_x   = if (exists("s_x",   inherits = FALSE)) s_x   else NULL
  )
  out
}


# ----------------------------------------------------- 5-6. censoring, ties --

apply_censoring <- function(t_event, scm, cfg = survicl_default_config(),
                            family = "po") {
  n <- length(t_event)
  C <- rep(Inf, n)
  info <- list(concurrent = FALSE, admin = FALSE, admin_cutoff = NA)

  # (i) concurrent censoring: its own baseline + individual hazard
  if (runif(1) >= cfg$p_no_concurrent) {
    cb <- sample_baseline(cfg)
    # rescale the censoring clock so that censoring competes with events
    ratio <- .runif_log(1, cfg$censor_level[1], cfg$censor_level[2])
    s <- median(t_event) / median(cb$H0inv(rexp(2000))) / ratio
    eta_c <- sample_eta(scm, cfg)
    fam_c <- if (family %in% c("grand_mix", "cox_aft")) "po" else family
    C <- drop(sample_times(cb, eta_c, fam_c, 1, cfg)) * s
    info$concurrent <- TRUE
  }

  # (ii) shared end-of-study cutoff on a random subset (50% of datasets)
  if (runif(1) < cfg$p_admin_cutoff) {
    cutoff <- quantile(t_event, .draw(cfg$admin_quantile), names = FALSE)
    subset <- runif(n) < .draw(cfg$admin_subset_frac)
    C[subset] <- pmin(C[subset], cutoff)
    info$admin <- TRUE; info$admin_cutoff <- cutoff
  }

  time  <- pmin(t_event, C)
  event <- as.integer(t_event <= C)
  list(time = time, event = event, censor_time = C, info = info)
}

coarsen_times <- function(time, cfg = survicl_default_config()) {
  G <- .draw(cfg$grid_levels, TRUE)
  step <- max(time) / G
  pmax(ceiling(time / step), 1) * step
}


# ------------------------------------------------- 7. filters (IBS) ---------

# Kaplan-Meier on (time, event); returns a step function S(t)
.km <- function(time, event) {
  ut <- sort(unique(time[event == 1]))
  if (length(ut) == 0) return(function(t) rep(1, length(t)))
  at_risk <- vapply(ut, function(u) sum(time >= u), numeric(1))
  d <- vapply(ut, function(u) sum(time == u & event == 1), numeric(1))
  S <- cumprod(1 - d / at_risk)
  function(t) { i <- findInterval(t, ut); c(1, S)[i + 1] }
}

# Integrated Brier score with IPCW (Graf et al.). `surv_mat` is
# n_test x length(times) predicted survival.
integrated_brier <- function(time_tr, event_tr, time_te, event_te,
                             surv_mat, times) {
  G <- .km(time_tr, 1 - event_tr)
  Gt <- pmax(G(times), 1e-3)
  Gi <- pmax(G(time_te - 1e-10), 1e-3)
  bs <- vapply(seq_along(times), function(j) {
    tj <- times[j]; S <- surv_mat[, j]
    died <- time_te <= tj & event_te == 1
    alive <- time_te > tj
    mean(died * S^2 / Gi + alive * (1 - S)^2 / Gt[j])
  }, numeric(1))
  sum(diff(times) * (head(bs, -1) + tail(bs, -1)) / 2) / (max(times) - min(times))
}

# Paper's predictability filter: keep the dataset only if an ExtraTrees
# survival forest beats the marginal (population) survival curve on IBS.
is_predictable <- function(X, time, event) {
  if (!requireNamespace("ranger", quietly = TRUE)) {
    warning("{ranger} not installed; skipping predictability filter")
    return(TRUE)
  }
  n <- length(time); tr <- sample(n, floor(0.7 * n)); te <- setdiff(seq_len(n), tr)
  times <- quantile(time[te][event[te] == 1], seq(0.1, 0.9, length.out = 20),
                    names = FALSE)
  times <- sort(unique(times))
  if (length(times) < 3) return(FALSE)
  df <- data.frame(X, .time = time, .event = event)
  fit <- ranger::ranger(data = df[tr, ], dependent.variable.name = ".time",
                        status.variable.name = ".event",
                        splitrule = "extratrees", num.trees = 100,
                        num.threads = 1)
  pr <- predict(fit, df[te, ])
  surv_et <- t(apply(pr$survival, 1, function(s)
    approx(pr$unique.death.times, s, xout = times, rule = 2,
           yleft = 1)$y))
  km <- .km(time[tr], event[tr])
  surv_km <- matrix(km(times), length(te), length(times), byrow = TRUE)
  ibs_et <- integrated_brier(time[tr], event[tr], time[te], event[te], surv_et, times)
  ibs_km <- integrated_brier(time[tr], event[tr], time[te], event[te], surv_km, times)
  ibs_et < ibs_km
}


# ------------------------------------------------------ main generator ------

# Generate one synthetic survival dataset from the SurvICL prior.
#
# @return list with
#   X           data.frame of features (numeric + factor columns)
#   time, event observed (possibly censored) time and event indicator
#   latent_time n x n_label_draws matrix of uncensored event times
#               (the paper's training targets for query rows)
#   is_context  logical; TRUE = context (train) row, FALSE = query row
#   eta         individual risk values
#   meta        sampled hyper-parameters, censoring info, etc.
generate_survicl_dataset <- function(cfg = survicl_default_config(),
                                     seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  for (attempt in seq_len(cfg$max_tries)) {
    n <- .draw(cfg$n_samples, TRUE)     # row count drawn per dataset
    scm  <- sample_scm(n, cfg)
    eta  <- sample_eta(scm, cfg)
    base <- sample_baseline(cfg)
    eta2 <- if (cfg$family == "aft_hetero") sample_eta(scm, cfg) else NULL
    lat  <- sample_times(base, eta, cfg$family, cfg$n_label_draws, cfg, eta2)
    t_ev <- lat[, 1]

    cens <- apply_censoring(t_ev, scm, cfg, family = cfg$family)
    time <- cens$time; event <- cens$event

    coarsened <- runif(1) < cfg$p_grid_coarsen
    if (coarsened) time <- coarsen_times(time, cfg)

    # filters
    if (mean(event == 0) > cfg$max_censor_frac) next
    if (sum(event) < 5) next
    if (cfg$filter_predictable && !is_predictable(scm$X, time, event)) next

    # normalisation: divide by the mean observed duration
    scale <- if (cfg$scale_by_mean_duration) mean(time) else 1
    time <- time / scale
    lat  <- lat / scale

    X <- scm$X
    if (cfg$missing_rate > 0) {
      for (j in seq_along(X)) X[[j]][runif(n) < cfg$missing_rate] <- NA
    }

    ctx_frac <- .draw(cfg$context_frac)
    n_ctx <- min(max(1, round(ctx_frac * n)), n - 1)   # keep both parts non-empty
    is_context <- seq_len(n) %in% sample(n, n_ctx)

    return(list(
      X = X, time = time, event = event, latent_time = lat,
      is_context = is_context, eta = eta,
      model = list(baseline = base, params = attr(lat, "params")),
      meta = list(
        attempts = attempt, family = attr(lat, "family_used"),
        n_nodes = scm$n_nodes, n_features = ncol(X),
        n_categorical = sum(scm$is_cat), adjacency = scm$adj,
        baseline = base$params, censoring = cens$info,
        censor_rate = mean(event == 0), coarsened = coarsened,
        time_scale = scale, context_frac = ctx_frac
      )
    ))
  }
  stop("no valid dataset after ", cfg$max_tries, " attempts")
}

# Generate a batch of datasets (e.g. for pre-training).
generate_survicl_batch <- function(n_datasets, cfg = survicl_default_config(),
                                   seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  lapply(seq_len(n_datasets), function(i) generate_survicl_dataset(cfg))
}

# Flatten one dataset into a single data.frame (handy for export).
as_survicl_df <- function(ds) {
  lt <- ds$latent_time
  colnames(lt) <- sprintf("latent_t%d", seq_len(ncol(lt)))
  data.frame(ds$X, time = ds$time, event = ds$event,
             split = ifelse(ds$is_context, "context", "query"), lt,
             check.names = FALSE)
}


