# Scalar adaptation of the risk-set score and information in
# coxitrk.m and coxvarkd.m from the YPmodel regression project.
thb_cox <- function(time, event, zo, ak, critical) {
  sorted <- order(time, method = "radix")
  group <- zo[sorted]
  event <- event[sorted] == 1
  risk_treatment <- rev(cumsum(rev(group == 1)))[event]
  risk_control <- rev(cumsum(rev(group == 0)))[event]
  observed <- group[event]
  # Risk sets containing only one arm contribute no score or information.
  informative <- risk_treatment > 0 & risk_control > 0
  risk_treatment <- risk_treatment[informative]
  risk_control <- risk_control[informative]
  observed <- observed[informative]
  undefined <- c(log.hazard.ratio = NA_real_, hazard.ratio = NA_real_,
                 std.error = NA_real_, lower = NA_real_, upper = NA_real_,
                 statistic = NA_real_, p.value = NA_real_)
  if (!length(observed) || all(observed == 0) || all(observed == 1)) {
    return(undefined)
  }

  log_risk_ratio <- log(risk_treatment / risk_control)
  fraction <- function(beta) {
    1 / (1 + exp(-(beta + log_risk_ratio)))
  }
  score <- function(beta) sum(observed - fraction(beta))
  bound <- 40 + max(abs(log_risk_ratio))
  beta <- uniroot(score, c(-bound, bound), tol = 1e-12)$root
  fitted <- fraction(beta)
  se <- 1 / sqrt(sum(fitted * (1 - fitted)))
  z <- beta / se
  p <- if (is.null(ak)) 2 * pnorm(abs(z), lower.tail = FALSE) else
    mean(abs(ak) > abs(z))
  c(log.hazard.ratio = beta, hazard.ratio = exp(beta), std.error = se,
    lower = exp(beta - critical * se), upper = exp(beta + critical * se),
    statistic = z, p.value = p)
}
