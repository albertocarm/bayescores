#' Helper to Place Censored Observations
#'
#' @description
#' Distributes a given number of censored observations within a time interval `[a, b]`.
#'
#' @param a (`numeric`)\cr Start of the interval.
#' @param b (`numeric`)\cr End of the interval.
#' @param ci (`integer`)\cr Number of censored observations to place.
#' @param eps (`numeric`)\cr A small epsilon value for numerical comparisons.
#' @param mode (`character`)\cr Method for placing censored observations, either "even"
#'   (evenly spaced) or "uniform" (from a uniform distribution).
#'
#' @return A numeric vector of censored times.
#' @keywords internal
.place_censors <- function(a, b, ci, eps = 1e-6, mode = c("even", "uniform")) {
  mode <- match.arg(mode)
  if (ci <= 0L) return(numeric(0))
  if (b <= a + eps) return(rep(a + eps, ci))
  if (mode == "even") {
    seq(a + (b - a) / (ci + 1), b - (b - a) / (ci + 1), length.out = ci)
  } else {
    sort(runif(ci, min = a, max = b))
  }
}

#' One Interval of Guyot's Algorithm
#'
#' @description
#' Steps 2 and 3 of Guyot et al. (2012) for one interval. The censored patients are
#' spread evenly over the interval. The number of events at each point of the curve is
#' then calculated against the reconstructed Kaplan-Meier estimate at the last event
#' (equation 6 of the article), not against the previous digitized point, so that
#' rounding errors do not add up.
#'
#' @param n_cens (`integer`)\cr Number of censored patients in the interval.
#' @param n_lo (`integer`)\cr Number at risk at the start of the interval.
#' @param t_lo,t_hi (`numeric`)\cr Start and end of the interval.
#' @param times,surv (`numeric`)\cr Points of the digitized curve in the interval.
#' @param km (`numeric`)\cr Reconstructed survival at the last event before `t_lo`.
#' @param eps (`numeric`)\cr A small epsilon value for numerical comparisons.
#'
#' @return A list containing: `cens` (censored patients before each point, and after the
#'   last one), `d` (events at each point), `n_end` (patients left at the end of the
#'   interval) and `km` (reconstructed survival at the last event).
#' @keywords internal
.guyot_interval <- function(n_cens, n_lo, t_lo, t_hi, times, surv, km, eps = 1e-6) {
  m <- length(times)
  at <- t_lo + seq_len(n_cens) * (t_hi - t_lo) / (n_cens + 1)
  cens <- tabulate(findInterval(at, c(t_lo, times)), nbins = m + 1L)
  d <- integer(m)
  n <- as.integer(n_lo)
  for (j in seq_len(m)) {
    cens[j] <- min(cens[j], n)
    n <- n - cens[j]
    if (n > 0L && km > eps) {
      d[j] <- max(0L, min(as.integer(round(n * (1 - surv[j] / km))), n))
      km <- km * (1 - d[j] / n)
      n <- n - d[j]
    }
  }
  cens[m + 1L] <- min(cens[m + 1L], n)
  list(cens = cens, d = d, n_end = n - cens[m + 1L], km = km)
}

#' Find the Number Censored in an Interval
#'
#' @description
#' Step 4 of Guyot et al. (2012), and step 8 for the last interval. The first guess is
#' changed by the difference `gap` until the difference is 0. If no number fits exactly,
#' the next smaller one is used.
#'
#' @param n_cens (`integer`)\cr First guess of the number censored.
#' @param n_max (`integer`)\cr Largest possible number censored.
#' @param run (`function`)\cr Runs the interval for a given number censored.
#' @param gap (`function`)\cr Difference that has to become 0. A larger number censored
#'   makes it smaller.
#'
#' @return The result of `run` for the number censored that was found.
#' @keywords internal
.fit_censored <- function(n_cens, n_max, run, gap) {
  tried <- integer(0)
  fit <- run(n_cens)
  while (gap(fit) != 0L && !(n_cens %in% tried)) {
    tried <- c(tried, n_cens)
    n_cens <- max(0L, min(n_cens + gap(fit), n_max))
    fit <- run(n_cens)
  }
  while (gap(fit) < 0L && n_cens > 0L) {
    n_cens <- n_cens - 1L
    fit <- run(n_cens)
  }
  fit
}

#' Reconstruct IPD for a Single Curve Using Guyot's Algorithm
#'
#' @description
#' This function takes digitized Kaplan-Meier (KM) curve data and a table of the
#' number of patients at risk at specific time points to reconstruct individual
#' patient data (IPD) for a single treatment arm or group. It implements the
#' algorithm described by Guyot et al. (2012).
#'
#' @param d_curve (`data.frame`)\cr The digitized KM curve points. Must contain 'time'
#'   and 'St' (survival probability) columns.
#' @param nr_curve (`data.frame`)\cr The number of patients at risk. Must contain
#'   'time_tick' and 'nrisk' columns.
#' @param totev (`integer` or `NULL`)\cr Optional total number of events. If
#'   provided, the number censored after the last number-at-risk time is changed until
#'   the total is met (steps 7 and 8 of the article). A warning says if it cannot be met.
#' @param eps (`numeric`)\cr A small epsilon value for numerical comparisons.
#' @param ensure_monotone (`logical`)\cr If `TRUE`, forces the survival curve to be
#'   monotonically decreasing.
#' @param censor_placement (`character`)\cr Method for placing censored observations,
#'   "even" or "uniform".
#' @param jitter_admin (`numeric`)\cr A small time value to add to the last time
#'   point for administrative censoring.
#' @param check (`logical`)\cr If `TRUE`, performs a check to verify if the
#'   reconstructed number at risk matches the published numbers.
#'
#' @return
#' A list containing: `ipd` (the reconstructed IPD `data.frame`), `drops`
#' (details of survival probability drops), `check` (the verification `data.frame`),
#' and `compat` (a logical indicating if the check was successful). `compat` is `FALSE`
#' if the curve falls faster than the published numbers at risk allow. The curve is
#' then kept, and fewer patients than published are at risk at the next time.
#'
#' @references
#' Guyot, P., Ades, A. E., Ouwens, M. J., & Welton, N. J. (2012).
#' Enhanced secondary analysis of survival data: reconstructing the data from
#' published Kaplan-Meier survival curves. *BMC Medical Research Methodology*, 12(1), 1-13.
#'
#' @keywords internal
recon_one_curve_guyot <- function(d_curve,
                                  nr_curve,
                                  totev = NULL,
                                  eps = 1e-6,
                                  ensure_monotone = TRUE,
                                  censor_placement = c("even", "uniform"),
                                  jitter_admin = 1e-6,
                                  check = TRUE) {
  censor_placement <- match.arg(censor_placement)
  stopifnot(all(c("time", "St") %in% names(d_curve)))
  stopifnot(all(c("time_tick", "nrisk") %in% names(nr_curve)))

  # --- Normalize/clean digitized KM data ---
  Smax <- max(d_curve$St, na.rm = TRUE)
  if (Smax > 1 + 1e-3) d_curve$St <- d_curve$St / 100
  d_curve$St <- pmin(base::pmax(d_curve$St, 0), 1)
  d_curve <- d_curve[order(d_curve$time, -d_curve$St), , drop = FALSE]
  d_curve <- stats::aggregate(St ~ time, data = d_curve, FUN = min)
  d_curve <- d_curve[order(d_curve$time), , drop = FALSE]
  if (nrow(d_curve) == 0 || d_curve$time[1] > 0 + eps) {
    d_curve <- rbind(data.frame(time = 0, St = 1), d_curve)
  } else {
    d_curve$St[1] <- 1
  }
  if (ensure_monotone) d_curve$St <- cummin(d_curve$St)

  # --- Published number at risk ---
  nr_curve <- nr_curve[order(nr_curve$time_tick), , drop = FALSE]
  Ttick <- nr_curve$time_tick
  Ntick <- as.integer(round(nr_curve$nrisk))
  stopifnot(length(Ttick) >= 2L)
  N0_pub <- Ntick[1L]
  nint <- length(Ttick) - 1L

  # --- Survival just before time tt ---
  S_before <- function(tt) {
    idxs <- which(tvec < tt)
    if (!length(idxs)) 1.0 else Svec[max(idxs)]
  }

  # containers
  ipd_events <- list()
  ipd_cens <- list()
  out_drops <- list()
  tvec <- d_curve$time
  Svec <- d_curve$St

  # points of the curve in [t_lo, t_hi), with one at t_lo itself, as the article requires.
  # Patients with an event exactly at t_lo are still counted in the number at risk at t_lo,
  # so a step at t_lo belongs to this interval
  points_in <- function(t_lo, t_hi) {
    inside <- tvec > t_lo + eps & tvec < t_hi - eps
    rbind(data.frame(time = t_lo, St = S_before(t_lo + eps)), d_curve[inside, c("time", "St")])
  }

  # adds one finished interval to the containers
  add_interval <- function(fit, d_int, n_lo, t_lo, t_hi) {
    if (any(fit$d > 0L)) {
      ipd_events[[length(ipd_events) + 1L]] <<- data.frame(time = rep(d_int$time, fit$d), status = 1L)
    }
    seg_starts <- c(t_lo, d_int$time)
    seg_ends <- c(d_int$time, t_hi)
    for (seg in which(fit$cens > 0L)) {
      ct <- .place_censors(seg_starts[seg], seg_ends[seg], fit$cens[seg], eps = eps, mode = censor_placement)
      ipd_cens[[length(ipd_cens) + 1L]] <<- data.frame(time = ct, status = 0L)
    }
    out_drops[[length(out_drops) + 1L]] <<- data.frame(
      time = d_int$time, S_prev = c(S_before(t_lo - eps), head(d_int$St, -1)), S_curr = d_int$St,
      n_i = n_lo, d_i = as.integer(fit$d), c_i = as.integer(sum(fit$cens))
    )
  }

  n_lo <- N0_pub # patients at risk at the start of the interval
  km <- 1 # reconstructed survival at the last event
  n_events <- 0L
  n_censored <- 0L

  # --- Guyot loop over intervals [t_i, t_{i+1}) ---
  for (i in seq_len(nint)) {
    t_lo <- Ttick[i]
    t_hi <- Ttick[i + 1]
    n_hi <- Ntick[i + 1]
    if (t_hi <= t_lo + eps) next
    d_int <- points_in(t_lo, t_hi)

    # step 1: first guess of the number censored
    S_lo <- S_before(t_lo - eps)
    S_hi <- S_before(t_hi - eps)
    S_ratio <- if (S_lo <= eps) 0 else pmin(base::pmax(S_hi / S_lo, 0), 1)
    c_max <- max(0L, n_lo - n_hi)
    c_i <- max(0L, min(as.integer(round(n_lo * S_ratio - n_hi)), c_max))

    # steps 2 to 4: the number censored is changed until the patients left at t_{i+1}
    # equal the published number at risk
    fit <- .fit_censored(
      c_i, c_max,
      run = function(k) .guyot_interval(k, n_lo, t_lo, t_hi, d_int$time, d_int$St, km, eps),
      gap = function(f) f$n_end - n_hi
    )
    # if rounding leaves a patient over, this patient is censored after the last step
    left_over <- max(0L, fit$n_end - n_hi)
    fit$cens[length(fit$cens)] <- fit$cens[length(fit$cens)] + left_over
    add_interval(fit, d_int, n_lo, t_lo, t_hi)

    # n_lo falls below the published number only if the curve contradicts it: as in the
    # code of the article, the curve is then kept
    n_lo <- fit$n_end - left_over
    km <- fit$km
    n_events <- n_events + sum(fit$d)
    n_censored <- n_censored + sum(fit$cens)
  } # end intervals loop

  # --- after the last number at risk (steps 6 to 8) ---
  if (length(totev) != 1L || is.na(totev)) totev <- NULL
  if (n_lo > 0L) {
    t_lo <- Ttick[length(Ttick)]
    t_end <- max(tvec, t_lo)
    d_int <- points_in(t_lo, Inf)
    # step 6: the average rate of censoring so far
    c_i <- min(as.integer(round(n_censored * (t_end - t_lo) / (t_lo - Ttick[1L]))), n_lo)
    run <- function(k) .guyot_interval(k, n_lo, t_lo, t_end, d_int$time, d_int$St, km, eps)
    if (is.null(totev)) {
      fit <- run(c_i)
    } else if (n_events < totev) {
      # step 8: the number censored is changed until the total number of events is met
      fit <- .fit_censored(c_i, n_lo, run, gap = function(f) n_events + sum(f$d) - as.integer(totev))
    } else {
      # step 7: all events have already occurred
      fit <- run(0L)
      fit$d[] <- 0L
      fit$n_end <- n_lo
    }
    add_interval(fit, d_int, n_lo, t_lo, t_end)
    n_events <- n_events + sum(fit$d)
    n_lo <- fit$n_end
  }
  if (!is.null(totev) && n_events != totev) {
    warning("totev is ", totev, ", but the curve and the numbers at risk give ", n_events, " events")
  }

  # --- combine intervals ---
  ipd_int <- rbind(
    if (length(ipd_events)) do.call(rbind, ipd_events) else NULL,
    if (length(ipd_cens)) do.call(rbind, ipd_cens) else NULL
  )
  if (is.null(ipd_int)) ipd_int <- data.frame(time = numeric(0), status = integer(0))

  # --- administrative censoring: the patients left at the end of the curve ---
  t_admin <- max(max(d_curve$time, na.rm = TRUE), Ttick[length(Ttick)]) + jitter_admin
  ipd_out <- if (n_lo > 0L) rbind(ipd_int, data.frame(time = rep(t_admin, n_lo), status = 0L)) else ipd_int

  # --- SORT and TRIM TAIL (censored only) to match N0 ---
  if (nrow(ipd_out)) ipd_out <- ipd_out[order(ipd_out$time, -ipd_out$status), , drop = FALSE]
  excess <- nrow(ipd_out) - N0_pub
  if (excess > 0L) {
    tiny <- 1e-9
    # 1) remove from administrative block (t >= t_admin - tiny)
    idx_admin <- which(ipd_out$status == 0L & ipd_out$time >= t_admin - tiny)
    if (length(idx_admin) > 0L) {
      rm1 <- min(length(idx_admin), excess)
      ipd_out <- ipd_out[-tail(idx_admin, rm1), , drop = FALSE]
      excess <- nrow(ipd_out) - N0_pub
    }
    # 2) if still in excess, remove censored from the last interval backwards
    if (excess > 0L) {
      for (ii in seq(from = length(Ttick) - 1L, to = 1L, by = -1L)) {
        a <- Ttick[ii]
        b <- Ttick[ii + 1]
        idx_i <- which(ipd_out$status == 0L & ipd_out$time >= a - tiny & ipd_out$time < b - tiny)
        if (!length(idx_i)) next
        # remove those with the latest times first
        idx_i <- idx_i[order(ipd_out$time[idx_i], decreasing = TRUE)]
        rm2 <- min(length(idx_i), excess)
        ipd_out <- ipd_out[-idx_i[seq_len(rm2)], , drop = FALSE]
        excess <- nrow(ipd_out) - N0_pub
        if (excess <= 0L) break
      }
    }
    if (nrow(ipd_out) != N0_pub) warning("Could not trim exactly to N0; delta = ", nrow(ipd_out) - N0_pub)
  }

  # drops output
  drops_out <- if (length(out_drops)) {
    do.call(rbind, out_drops)
  } else {
    data.frame(
      time = numeric(0), S_prev = numeric(0), S_curr = numeric(0),
      n_i = integer(0), d_i = integer(0), c_i = integer(0)
    )
  }

  # verification
  nrisk_check <- NULL
  compat_ok <- NA
  if (check) {
    ticks <- Ttick
    n_at_risk <- function(ipd, tt) sum(ipd$time >= tt, na.rm = TRUE)
    rec <- vapply(ticks, function(tt) n_at_risk(ipd_out, tt), FUN.VALUE = integer(1))
    nrisk_check <- data.frame(
      time_tick = ticks,
      nrisk_published = Ntick,
      nrisk_reconstructed = as.integer(rec)
    )
    compat_ok <- all(nrisk_check$nrisk_published == nrisk_check$nrisk_reconstructed)
  }

  list(ipd = ipd_out, drops = drops_out, check = nrisk_check, compat = compat_ok)
}

#' Reconstruct Individual Patient Data from Multiple Kaplan-Meier Curves
#'
#' @description
#' A wrapper function that applies the Guyot reconstruction algorithm to multiple
#' curves (e.g., different treatment arms) provided in a single data frame. It
#' splits the data by curve, applies `recon_one_curve_guyot` to each, and then
#' combines the results.
#'
#' @param plot_km (`data.frame`)\cr The digitized KM curve points for one or more
#'   curves. Must contain 'time', 'St', and an optional 'curve' identifier column.
#'   If 'curve' is missing, all data is assumed to belong to a single curve.
#' @param nrisk_tbl (`data.frame`)\cr The number of patients at risk for one or more
#'   curves. Must contain 'time_tick', 'nrisk', and an optional 'curve' identifier
#'   column.
#' @param totev (`integer`, named `list`, or `NULL`)\cr Optional total number of
#'   events for each curve. If a single integer, it's applied to all curves. If a
#'   named list, names should match the 'curve' identifiers.
#' @param ensure_monotone (`logical`)\cr If `TRUE`, forces the survival curves to be
#'   monotonically decreasing.
#' @param censor_placement (`character`)\cr Method for placing censored observations,
#'   "even" or "uniform".
#' @param jitter_admin (`numeric`)\cr A small time value to add to the last time
#'   point for administrative censoring.
#' @param verbose (`logical`)\cr If `TRUE`, prints a summary of the verification
#'   check for each curve.
#'
#' @return
#' A list containing the combined results: `ipd` (`data.frame`), `drops` (`data.frame`),
#' `check` (`data.frame`), and `compat` (`logical`).
#'
#' @importFrom dplyr bind_rows group_by summarise
#' @importFrom stats aggregate
#' @importFrom utils head tail
#' @export
reconstruct_ipd <- function(plot_km, nrisk_tbl, totev = NULL,
                                        ensure_monotone = TRUE,
                                        censor_placement = c("even", "uniform"),
                                        jitter_admin = 1e-6,
                                        verbose = TRUE) {
  censor_placement <- match.arg(censor_placement)
  stopifnot(all(c("time", "St") %in% names(plot_km)))
  if (!("curve" %in% names(plot_km))) plot_km$curve <- 1L
  plot_km$curve <- as.integer(plot_km$curve)

  stopifnot(all(c("time_tick", "nrisk") %in% names(nrisk_tbl)))
  if (!("curve" %in% names(nrisk_tbl))) nrisk_tbl$curve <- 1L
  nrisk_tbl$curve <- as.integer(nrisk_tbl$curve)

  curves <- sort(unique(plot_km$curve))
  ipd_all <- list()
  drops_all <- list()
  checks <- list()
  compats <- c()

  for (k in curves) {
    d_k <- subset(plot_km, curve == k, select = c("time", "St"))
    nr_k <- subset(nrisk_tbl, curve == k, select = c("time_tick", "nrisk"))
    te_k <- if (is.null(totev)) {
      NULL
    } else {
      if (length(totev) == 1L) {
        totev
      } else {
        nm <- names(totev)
        if (length(nm) && as.character(k) %in% nm) totev[[as.character(k)]] else NULL
      }
    }

    out <- recon_one_curve_guyot(d_k, nr_k,
                                 totev = te_k,
                                 ensure_monotone = ensure_monotone,
                                 censor_placement = censor_placement,
                                 jitter_admin = jitter_admin,
                                 check = TRUE
    )

    if (nrow(out$ipd)) {
      out$ipd$curve <- k
      ipd_all[[length(ipd_all) + 1]] <- out$ipd
    }
    if (nrow(out$drops)) {
      out$drops$curve <- k
      drops_all[[length(drops_all) + 1]] <- out$drops
    }
    if (!is.null(out$check)) checks[[length(checks) + 1]] <- transform(out$check, curve = k)
    compats <- c(compats, isTRUE(out$compat))
  }

  res <- list(
    ipd = if (length(ipd_all)) dplyr::bind_rows(ipd_all) else data.frame(time = numeric(0), status = integer(0), curve = integer(0)),
    drops = if (length(drops_all)) dplyr::bind_rows(drops_all) else data.frame(time = numeric(0), S_prev = numeric(0), S_curr = numeric(0), n_i = integer(0), d_i = integer(0), c_i = integer(0), curve = integer(0)),
    check = if (length(checks)) dplyr::bind_rows(checks) else NULL,
    compat = all(compats)
  )
  if (verbose && !is.null(res$check)) {
    print(
      res$check |>
        dplyr::group_by(curve) |>
        dplyr::summarise(ok = all(nrisk_published == nrisk_reconstructed))
    )
  }
  res
}
