# The two components correspond to gtha.m and gthavar.m.
thb_arm <- function(time, event, trpn, n) {
  risk <- rev(seq_along(time))
  hazard <- cumsum(event / risk)
  before <- which(time < trpn)
  widths <- diff(c(time[before], trpn))
  survival <- exp(-hazard)
  burden <- c(sum(hazard[before] * widths),
              sum((1 - survival[before]) * widths))

  phi <- cumsum(diff(c(0, time)) * c(1, survival[-length(time)]))
  last <- length(before)
  phi_tau <- if (last) {
    phi[last] + survival[last] * (trpn - time[last])
  } else {
    trpn
  }
  weights <- cbind(
    n * pmax(trpn - time, 0) / risk,
    n * (phi_tau - phi) / risk * (time <= trpn)
  )
  # gmhat.m is linear in the weights, so each arm is computed once.
  contributions <- weights * event
  influence <- contributions -
    cbind(cumsum(contributions[, 1L] / risk),
          cumsum(contributions[, 2L] / risk))
  list(burden = burden, influence = influence)
}

thb_endpoint <- function(time, event, zo, trpn) {
  sorted <- order(time, method = "radix")
  n <- length(time)
  group <- zo[sorted]
  control <- thb_arm(time[sorted][group == 0], event[sorted][group == 0],
                     trpn, n)
  treated <- thb_arm(time[sorted][group == 1], event[sorted][group == 1],
                     trpn, n)
  # glammul.m uses the last sorted position for all equal times.
  rows <- rank(time, ties.method = "max")
  control_if <- treated_if <- matrix(0, n, 2L)
  control_if[group == 0, ] <- control$influence
  treated_if[group == 1, ] <- treated$influence
  list(control = control$burden, treated = treated$burden,
       control_if = control_if, treated_if = treated_if, rows = rows)
}

thb_summary <- function(estimate, influence, null, ak, critical, test = TRUE) {
  estimate <- unname(estimate)
  se <- sqrt(mean(influence^2)) / sqrt(length(influence))
  z <- (estimate - null) / se
  p <- NA_real_
  if (test && !is.na(z)) {
    p <- if (is.null(ak)) 2 * pnorm(abs(z), lower.tail = FALSE) else
      mean(abs(ak) > abs(z))
  }
  lower <- estimate - critical * se
  if (null == 1) lower <- max(0, lower)
  c(estimate = estimate, std.error = se, lower = lower,
    upper = estimate + critical * se, statistic = z, p.value = p)
}

thb_with_fixed_seed <- function(draw) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) seed <- get(".Random.seed", envir = .GlobalEnv)
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) {
      assign(".Random.seed", seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  })
  set.seed(1L, kind = "Mersenne-Twister", normal.kind = "Inversion")
  draw()
}

thb_break_ties <- function(ytime, cen, zo, trpn) {
  tied <- vapply(seq_len(ncol(ytime)), function(j) {
    anyDuplicated(ytime[, j]) > 0L
  }, logical(1))
  if (!any(tied) && !anyDuplicated(apply(ytime, 1L, min))) return(ytime)

  # Adapt the uniform jitter used by YPmodelPhreg. Use the same offset
  # within a participant to preserve simultaneous endpoints.
  times <- sort(unique(c(ytime, trpn)))
  limit <- min(c(1e-4, diff(times) / 2))
  offsets <- thb_with_fixed_seed(function() stats::runif(nrow(ytime), 0, limit))
  # Allocate draws in data order so a permutation of rows gives the same fit.
  keys <- c(unname(as.list(as.data.frame(ytime))),
            unname(as.list(as.data.frame(cen))), list(zo, method = "radix"))
  sorted <- do.call(order, keys)
  ytime[sorted, ] <- ytime[sorted, , drop = FALSE] + offsets
  ytime
}

thb <- function(ytime, cen, zo, trpn = 0.9 * max(ytime), conf.level = 0.95) {
  thb_fit(ytime, cen, zo, trpn, conf.level)
}

thb_fit <- function(ytime, cen, zo, trpn, conf.level = 0.95, ak = NULL) {
  if (!is.matrix(ytime) || !is.numeric(ytime) || any(dim(ytime) == 0L) ||
      any(!is.finite(ytime)) || any(ytime < 0)) {
    stop("ytime must be a nonempty matrix of finite, nonnegative times.")
  }
  if (!is.matrix(cen) || !(is.numeric(cen) || is.logical(cen)) ||
      !identical(dim(ytime), dim(cen)) ||
      !all(cen %in% c(0, 1))) {
    stop("cen must be a 0/1 matrix with the same dimensions as ytime.")
  }
  if (!(is.numeric(zo) || is.logical(zo)) || !is.null(dim(zo)) ||
      length(zo) != nrow(ytime) ||
      !all(zo %in% c(0, 1)) || length(unique(zo)) != 2L) {
    stop("zo must have one 0/1 value per participant and contain both groups.")
  }
  if (!is.numeric(trpn) || length(trpn) != 1L ||
      !is.finite(trpn) || trpn <= 0) {
    stop("trpn must be a finite positive number.")
  }
  if (!is.null(ak) && (!is.numeric(ak) || !is.null(dim(ak)) || !length(ak) ||
                      any(!is.finite(ak)))) {
    stop("ak must be NULL or a nonempty vector of finite reference draws.")
  }
  if (!is.numeric(conf.level) || length(conf.level) != 1L ||
      !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1) {
    stop("conf.level must be a finite number strictly between 0 and 1.")
  }
  # Preserve the original MATLAB intervals at the default level.
  critical <- if (conf.level == 0.95) 1.96 else
    stats::qnorm((1 - conf.level) / 2, lower.tail = FALSE)
  if (is.null(ak)) ak <- thb_with_fixed_seed(function() stats::rnorm(1000000L))
  n <- nrow(ytime)
  k <- ncol(ytime)
  endpoints <- colnames(ytime)
  if (is.null(endpoints)) endpoints <- paste0("endpoint", seq_len(k))
  wr <- NULL
  if (k >= 2L && min(table(zo)) >= 2L) {
    other_times <- ytime[, -k, drop = FALSE]
    other_events <- cen[, -k, drop = FALSE]
    other_first <- apply(other_times, 1L, min)
    other_status <- rowSums(other_events == 1 & other_times == other_first) > 0
    wr <- fn_wr0(other_first, other_status, ytime[, k], cen[, k], zo, critical)
  }
  ytime <- thb_break_ties(ytime, cen, zo, trpn)
  first_time <- apply(ytime, 1L, min)
  first_event <- rowSums(cen == 1 & ytime == first_time) > 0
  logrank <- fn_logrank(first_time, first_event, zo)
  cox_endpoint <- do.call(rbind, lapply(seq_len(k), function(j) {
    thb_cox(ytime[, j], cen[, j], zo, ak, critical)
  }))
  rownames(cox_endpoint) <- endpoints
  cox <- list(endpoint = cox_endpoint,
              overall = thb_cox(first_time, first_event, zo, ak, critical))
  fits <- lapply(seq_len(k), function(j) {
    thb_endpoint(ytime[, j], cen[, j], zo, trpn)
  })
  control <- t(vapply(fits, function(fit) fit$control, numeric(2)))
  treated <- t(vapply(fits, function(fit) fit$treated, numeric(2)))
  transforms <- c("hazard", "transformed")
  dimnames(control) <- dimnames(treated) <- list(endpoints, transforms)
  methods <- c("THBr", "THBd", "THBtr", "THBtd")
  overall <- vector("list", 4L)
  individual <- vector("list", 4L)
  crn <- 1 + 10 / max(n, 100)

  for (j in seq_along(transforms)) {
    den <- sum(control[, j])
    num <- sum(treated[, j])
    ratios <- treated[, j] / control[, j]
    ratio_if <- matrix(0, n, k)
    total_ratio_if <- total_diff_if <- numeric(n)
    endpoint_ratio <- endpoint_diff <- vector("list", k)
    for (i in seq_len(k)) {
      c_if <- fits[[i]]$control_if[, j]
      t_if <- fits[[i]]$treated_if[, j]
      diff_if <- c_if - t_if
      rows <- fits[[i]]$rows
      endpoint_ratio_if <- (t_if - ratios[i] * c_if) / control[i, j]
      ratio_if[, i] <- endpoint_ratio_if[rows]
      total_diff_if <- total_diff_if + diff_if[rows]
      total_ratio_if <- total_ratio_if + (t_if - (num / den) * c_if)[rows]
      endpoint_ratio[[i]] <- thb_summary(ratios[i], endpoint_ratio_if, 1, ak,
                                         critical * crn, test = FALSE)
      endpoint_diff[[i]] <- thb_summary(control[i, j] - treated[i, j],
                                        diff_if, 0, ak, critical, test = FALSE)
    }
    ratio_index <- 2L * j - 1L
    diff_index <- 2L * j
    overall[[ratio_index]] <- thb_summary(num / den, crn * total_ratio_if / den,
                                          1, ak, critical)
    overall[[diff_index]] <- thb_summary(den - num, total_diff_if, 0, ak,
                                         critical)
    individual[[ratio_index]] <- do.call(rbind, endpoint_ratio)
    individual[[diff_index]] <- do.call(rbind, endpoint_diff)
    if (j == 1L) {
      ichl <- thb_summary(mean(ratios), rowMeans(ratio_if), 1, ak, critical)
    }
  }

  names(individual) <- methods
  individual <- lapply(individual, function(x) {
    rownames(x) <- endpoints
    x[, c("estimate", "std.error", "lower", "upper"), drop = FALSE]
  })
  overall <- do.call(rbind, overall)
  rownames(overall) <- methods
  structure(
    list(overall = overall, endpoint = individual,
         burden = list(control = control, treatment = treated),
         ichl = ichl, logrank = logrank, win_ratio = wr, cox = cox),
    class = "thb", trpn = trpn, conf.level = conf.level
  )
}
