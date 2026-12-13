# Internal: exact survival curves and plots. Not exported.
# =============================================================================
#  Survival functions and plotting
# =============================================================================

# Exact survival S(t | x_i) of a generated dataset, on its normalised time
# scale (the scale of ds$time). Returns a length(idx) x length(t) matrix.
survicl_survival <- function(ds, t, idx = seq_along(ds$eta)) {
  base <- ds$model$baseline; p <- ds$model$params
  sc   <- ds$meta$time_scale
  eta  <- ds$eta[idx]
  to   <- pmax(t * sc, 0)                       # back to the generator's clock
  H0   <- function(tt) base$H0(tt)
  S0   <- function(tt) exp(-H0(tt))
  e    <- exp(eta)
  out <- switch(p$family,
    po        = 1 / (outer(e, expm1(H0(to))) + 1),
    cox       = exp(-outer(e, H0(to))),
    transform = (1 + outer(e, expm1(p$rho * H0(to))))^(-1 / p$rho),
    ach       = t(vapply(seq_along(eta), function(i)
                  exp(-H0(to * e[i]) / e[i]), numeric(length(to)))),
    aft_homo  = t(vapply(seq_along(eta), function(i)
                  S0(to * e[i]), numeric(length(to)))),
    aft_hetero = {
      s <- p$s_x[idx]; m <- p$m_ref
      t(vapply(seq_along(eta), function(i)
        S0(exp((log(pmax(to, 1e-300)) + eta[i] - m) / s[i] + m)),
        numeric(length(to))))
    },
    ah = {
      tg <- base$grid_t; hg <- base$grid_h
      t(vapply(seq_along(eta), function(i) {
        sh <- p$c_ah * tanh(eta[i])
        hh <- pmax(hg + sh, 1e-10)
        Hg <- c(0, cumsum(diff(tg) * (head(hh, -1) + tail(hh, -1)) / 2))
        H  <- approx(tg, Hg, xout = pmin(to, max(tg)), rule = 2)$y +
              pmax(to - max(tg), 0) * max(hg[length(hg)] + sh, 1e-6)
        exp(-H)
      }, numeric(length(to))))
    },
    stop("unknown family: ", p$family)
  )
  matrix(out, length(idx), length(t))
}

# palette: blue <-> neutral gray <-> red diverging pair for the risk score
.surv_pal <- list(
  low = "#257de0", mid = "#a8a8a8", high = "#ec4647",
  ink = "#191919", ink2 = "#666666", grid = "#e6e6e6", km = "#191919"
)
.eta_colours <- function(eta, lim) {
  ramp <- colorRampPalette(c(.surv_pal$low, .surv_pal$mid, .surv_pal$high))(101)
  ramp[pmin(pmax(round((eta + lim) / (2 * lim) * 100) + 1, 1), 101)]
}
.km_curve <- function(time, event) {
  ut <- sort(unique(time[event == 1]))
  at_risk <- vapply(ut, function(u) sum(time >= u), numeric(1))
  d <- vapply(ut, function(u) sum(time == u & event == 1), numeric(1))
  list(t = c(0, ut), S = c(1, cumprod(1 - d / at_risk)))
}
.frame <- function(xlim, ylim, xlab, ylab, main = NULL) {
  plot(NA, xlim = xlim, ylim = ylim, xlab = "", ylab = "", axes = FALSE,
       xaxs = "i", yaxs = "i")
  abline(h = pretty(ylim), v = pretty(xlim), col = .surv_pal$grid, lwd = 0.8)
  axis(1, col = NA, col.ticks = NA, col.axis = .surv_pal$ink2, cex.axis = 0.85)
  axis(2, col = NA, col.ticks = NA, col.axis = .surv_pal$ink2, cex.axis = 0.85, las = 1)
  mtext(xlab, 1, 2.3, col = .surv_pal$ink2, cex = 0.85)
  mtext(ylab, 2, 2.8, col = .surv_pal$ink2, cex = 0.85)
  if (!is.null(main)) mtext(main, 3, 0.6, adj = 0, col = .surv_pal$ink, font = 2, cex = 0.95)
}

# Plot the survival functions of one generated dataset.
#
# Left panel : exact S(t|x) for `n_curves` individuals spread across the
#              risk range (blue = low eta / long survival, red = high eta),
#              the population survival (mean of S(t|x) over all rows), the
#              baseline S0(t), and the Kaplan-Meier estimate from the observed
#              (censored) data with censoring ticks.
# Right panel: the sampled baseline hazard h0(t).
# Pass `file = "x.png"` (or .pdf) to save instead of drawing on screen.
plot_survicl <- function(ds, n_curves = 12, show_hazard = TRUE,
                         t_upper = quantile(ds$time, 0.99, names = FALSE),
                         file = NULL, width = 10, height = 4.6) {
  if (!is.null(file)) {
    if (grepl("\\.pdf$", file)) pdf(file, width, height)
    else png(file, width, height, units = "in", res = 150)
    on.exit(dev.off(), add = TRUE)
  }
  op <- par(no.readonly = TRUE); on.exit(par(op), add = TRUE)

  tt  <- seq(0, t_upper, length.out = 300)
  idx <- order(ds$eta)[unique(round(seq(1, length(ds$eta), length.out = n_curves)))]
  S_ind <- survicl_survival(ds, tt, idx)
  S_pop <- colMeans(survicl_survival(ds, tt))
  S0    <- exp(-ds$model$baseline$H0(tt * ds$meta$time_scale))
  km    <- .km_curve(ds$time, ds$event)
  # robust colour range so a single extreme eta doesn't wash out the scale
  lim   <- max(quantile(abs(ds$eta), 0.98, names = FALSE), 0.1)
  cols  <- .eta_colours(ds$eta[idx], lim)

  widths <- if (show_hazard) c(4, 2.6, 1.3) else c(4, 1.3)
  layout(matrix(seq_along(widths), 1), widths = widths)
  par(bg = "white", family = "sans", mar = c(3.6, 4.2, 2.6, 1))

  title <- sprintf("%s prior  |  %d features  |  %.0f%% censored%s",
                   toupper(ds$meta$family), ds$meta$n_features,
                   100 * ds$meta$censor_rate,
                   if (ds$meta$coarsened) "  |  grid-coarsened" else "")
  .frame(c(0, t_upper), c(0, 1.0001), "time (scaled by mean duration)",
         "survival probability", title)
  for (i in seq_along(idx)) lines(tt, S_ind[i, ], col = cols[i], lwd = 1.3)
  lines(tt, S0, col = .surv_pal$ink2, lwd = 2, lty = 2)
  lines(tt, S_pop, col = .surv_pal$ink, lwd = 2.2)
  lines(km$t, km$S, type = "s", col = .surv_pal$km, lwd = 1.6, lty = 3)
  cens <- ds$time[ds$event == 0 & ds$time <= t_upper]
  if (length(cens)) {
    cens <- sort(sample(cens, min(length(cens), 150)))
    Sk <- km$S[findInterval(cens, km$t)]
    segments(cens, Sk - 0.012, cens, Sk + 0.012, col = .surv_pal$ink2, lwd = 0.7)
  }

  if (show_hazard) {
    hz <- ds$model$baseline$h0(tt * ds$meta$time_scale) * ds$meta$time_scale
    .frame(c(0, t_upper), c(0, max(hz) * 1.08), "time (scaled)",
           "baseline hazard h0(t)", "Baseline hazard")
    lines(tt, hz, col = .surv_pal$ink, lwd = 2)
  }

  # legend panel: line keys + colour bar for eta
  par(mar = c(3.6, 0.5, 2.6, 0.5))
  plot.new(); plot.window(c(0, 1), c(0, 1))
  keys <- list(
    list("Kaplan-Meier", .surv_pal$km, 1.6, 3),
    list("Population S(t)", .surv_pal$ink, 2.2, 1),
    list("Baseline S0(t)", .surv_pal$ink2, 2, 2)
  )
  for (k in seq_along(keys)) {
    y <- 0.97 - 0.075 * (k - 1)
    segments(0.02, y, 0.2, y, col = keys[[k]][[2]], lwd = keys[[k]][[3]], lty = keys[[k]][[4]])
    text(0.24, y, keys[[k]][[1]], adj = 0, cex = 0.8, col = .surv_pal$ink)
  }
  text(0.02, 0.71, "Individual S(t|x)", adj = 0, cex = 0.8, col = .surv_pal$ink, font = 2)
  text(0.02, 0.665, "coloured by risk eta", adj = 0, cex = 0.75, col = .surv_pal$ink2)
  ramp <- .eta_colours(seq(-lim, lim, length.out = 100), lim)
  yb <- seq(0.12, 0.6, length.out = 101)
  rect(0.05, yb[-101], 0.17, yb[-1], col = ramp, border = NA)
  text(0.21, 0.6,  sprintf(">= %+.1f high risk", lim),  adj = 0, cex = 0.72, col = .surv_pal$ink2)
  text(0.21, 0.36, " 0.0", adj = 0, cex = 0.72, col = .surv_pal$ink2)
  text(0.21, 0.12, sprintf("<= %+.1f low risk", -lim), adj = 0, cex = 0.72, col = .surv_pal$ink2)
  invisible(list(t = tt, idx = idx, S_individual = S_ind, S_population = S_pop))
}

# Small multiples: Kaplan-Meier vs exact population survival for several
# datasets of a batch, to eyeball the diversity of the prior.
plot_survicl_grid <- function(batch, ncol = 4, file = NULL,
                              width = 3 * ncol, height = NULL) {
  nrow <- ceiling(length(batch) / ncol)
  if (is.null(height)) height <- 2.6 * nrow
  if (!is.null(file)) {
    if (grepl("\\.pdf$", file)) pdf(file, width, height)
    else png(file, width, height, units = "in", res = 150)
    on.exit(dev.off(), add = TRUE)
  }
  op <- par(no.readonly = TRUE); on.exit(par(op), add = TRUE)
  par(mfrow = c(nrow, ncol), mar = c(3.4, 4, 2.2, 0.8), oma = c(0, 0, 2, 0), bg = "white")
  for (ds in batch) {
    tu <- quantile(ds$time, 0.99, names = FALSE)
    tt <- seq(0, tu, length.out = 200)
    km <- .km_curve(ds$time, ds$event)
    .frame(c(0, tu), c(0, 1.0001), "time (scaled)", "S(t)",
           sprintf("%s, %.0f%% cens.%s", toupper(ds$meta$family),
                   100 * ds$meta$censor_rate, if (ds$meta$coarsened) ", grid" else ""))
    lines(tt, colMeans(survicl_survival(ds, tt)), col = .surv_pal$ink, lwd = 2.2)
    lines(km$t, km$S, type = "s", col = .surv_pal$km, lwd = 1.6, lty = 3)
  }
  mtext("Solid: exact population survival   Dotted: Kaplan-Meier from censored data",
        outer = TRUE, cex = 0.85, col = .surv_pal$ink2)
  invisible(NULL)
}
