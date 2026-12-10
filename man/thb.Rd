\name{thb}
\alias{thb}
\alias{print.thb}
\title{Estimate and Compare Total Hazard Burden}
\usage{
thb(ytime, cen, zo, trpn = 0.9 * max(ytime), conf.level = 0.95)
\method{print}{thb}(x, digits = 3L, comparisons = TRUE, ..., details = TRUE)
}
\arguments{
  \item{ytime}{Nonempty numeric matrix of finite, nonnegative observed
  times. Rows are participants and columns are endpoints. Use a common
  time origin and units. For each endpoint, supply the time to the event
  of interest, a competing event, or right censoring, whichever occurs
  first. Preserve any earlier observed event when a later terminal event
  ends follow-up. Column names label the endpoints. For the win ratio, place the terminal endpoint in the last column of \code{ytime} and the nonterminal endpoints in the preceding columns.}
  \item{cen}{Event indicator matrix with the same dimensions and order as
  \code{ytime}. Use 1 for an observed event of interest and 0 when
  follow-up for that endpoint ends at a competing event or right censoring.}
  \item{zo}{Treatment indicator vector in participant order. Use 0 for
  control and 1 for treatment. Both groups must be represented.}
  \item{trpn}{Positive truncation time for the burden integrals, in the
  units of \code{ytime}. Defaults to 90 percent of the maximum observed
  time. Supply the original observed times in \code{ytime}.}
  \item{conf.level}{Confidence level for the reported intervals. Must be
  strictly between zero and one. Defaults to 0.95.}
  \item{x}{An object returned by \code{thb()}.}
  \item{digits}{Number of decimal places for estimates, standard errors,
  and confidence limits in the printed tables. Defaults to three.
  P-values are displayed to four decimal places, with values below
  0.0001 displayed as \code{<0.0001}.}
  \item{comparisons}{Logical. Display comparison results in the printout.}
  \item{...}{Unused arguments.}
  \item{details}{Logical. Display the endpoint-specific THB tables.}
}
\description{
Given observed times and event indicators for two groups, \code{thb()}
estimates total hazard burden up to a specified truncation time. It
reports overall and endpoint-specific ratios and differences with
confidence intervals, using both the original and transformed
cumulative hazards. The overall contrasts also include p-values.
For comparison, it computes the log-rank test, Cox hazard ratios,
the win ratio when available, and the mean of the endpoint-specific ratios of integrated cumulative hazards (ICH_L).
}
\details{
For group \eqn{g}, let \eqn{\Lambda_{kg}(t)} denote the cause-specific
cumulative hazard for endpoint \eqn{k}. The total hazard burden through
\eqn{\tau} is
\deqn{B_g(\tau) = \sum_{k=1}^{K} \int_0^\tau \Lambda_{kg}(t)\,dt.}
Each component is the area under an endpoint-specific cumulative hazard
curve. Summing these components gives a group-level measure of burden
across the endpoints of interest. Estimation uses the Nelson-Aalen
estimator for each cumulative hazard.

The overall ratio is \eqn{B_T(\tau)/B_C(\tau)}, and the difference is
\eqn{B_C(\tau)-B_T(\tau)}, where \eqn{C} and \eqn{T} denote control and
treatment. Ratios below one and positive differences indicate lower
burden in the treatment group. The transformed measures replace each
\eqn{\Lambda_{kg}(t)} in the integral with
\eqn{1-\exp\{-\Lambda_{kg}(t)\}}.

Confidence intervals use asymptotic normality and participant-level
influence contributions. For the original and transformed ratios, the
finite-sample factor \eqn{1+10/\max(n,100)} scales the overall standard
errors and the endpoint-specific confidence interval margins. The
reported endpoint-specific standard errors are unscaled. Lower confidence
limits for the overall and endpoint-specific ratios are bounded below by
zero. Difference intervals allow negative values. Overall ratios are
tested against one and differences against zero.

The total hazard burden ratio compares the sums of burdens across
endpoints. Ratios require a positive control burden.

Tied observation times are broken by small uniform offsets using a fixed
seed. All endpoints for a participant receive the same offset, bounded
by the smaller of \eqn{10^{-4}} and half the minimum gap between distinct
observed times and the truncation time. The win ratio uses the original
times. The caller's random state is preserved.

The default 95 percent intervals use a critical value of 1.96.
Other confidence levels use standard normal quantiles. The
confidence level does not affect p-values. ICH_L lower confidence limits
are also bounded below by zero.

For first-event comparisons, the minimum observed endpoint time is
counted as an event if any endpoint occurred at that time.
The truncation time \code{trpn} applies to THB and ICH_L.
The log-rank test, Cox models, and win ratio use the supplied follow-up
without truncation at \code{trpn}.
}

\value{
\code{thb()} returns a list of class \code{thb} with these components:
\describe{
  \item{\code{overall}}{A matrix with one row per THB measure and columns
  for the estimate, standard error, confidence limits, test statistic,
  and p-value. \code{THBr} is the treatment-to-control ratio and
  \code{THBd} is the control-minus-treatment difference.
  \code{THBtr} and \code{THBtd} are their transformed counterparts.}
  \item{\code{endpoint}}{A named list with a matrix for each of the four
  THB measures. Rows are endpoints. Columns give their estimates,
  standard errors, and confidence limits.}
  \item{\code{burden}}{A list containing \code{control} and
  \code{treatment} matrices. Rows are endpoints, and columns contain
  burdens on the original and transformed scales.}
  \item{\code{ichl}}{The mean of the endpoint-specific ratios of integrated cumulative hazards on the original
  scale, with its standard error, confidence limits, test statistic,
  and p-value. Printed as ICH_L.}
  \item{\code{logrank}}{The log-rank test statistic and p-value for the
  first-event composite.}
  \item{\code{win_ratio}}{The win ratio, confidence limits, and p-value.
  The ratio compares control wins to treatment wins. Values below 1
  favor treatment.
  This component is \code{NULL} when there are fewer than two endpoints
  or fewer than two participants in either group. Confidence limits and
  the p-value are missing when the variance cannot be estimated.}
  \item{\code{cox}}{Cox hazard ratio results for the individual endpoints
  (\code{endpoint}) and the first-event composite (\code{overall}).}
}
The print method returns \code{x} invisibly.
}
\references{
Yang, S., et al. \emph{Total Hazard Burden for Treatment Effect
Assessment Under Competing Risks}. Manuscript.

Yang, S. (2025). Testing and estimation of treatment effects in clinical
trials for terminal and non-terminal events subject to competing risks.
\emph{Statistics in Medicine}, 44, e70205. \doi{10.1002/sim.70205}.
}
\seealso{\code{\link{topcat_simulated}}}
\examples{
# Simulated data that mimic the TOPCAT data.
data(topcat_simulated)
endpoints <- c("HHF", "ACA", "CVD")
ytime <- as.matrix(topcat_simulated[paste0(endpoints, "_time")])
cen <- as.matrix(topcat_simulated[paste0(endpoints, "_cen")])
colnames(ytime) <- colnames(cen) <- endpoints

fit <- thb(ytime, cen, zo = topcat_simulated$zo)
print(fit)
print(fit, details = FALSE, comparisons = FALSE)
fit$endpoint$THBr
fit$burden$control

# Supply a prespecified truncation time in months
fit_48 <- thb(ytime, cen, zo = topcat_simulated$zo, trpn = 48)
print(fit_48, details = FALSE, comparisons = FALSE)
}
