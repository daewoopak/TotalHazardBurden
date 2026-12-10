\name{topcat_simulated}
\alias{topcat_simulated}
\docType{data}
\title{Synthetic Time-to-Event Data in the TOPCAT Endpoint Structure}
\description{
Illustrative data for comparing total hazard burden across two groups.
The 3,444 synthetic records use the endpoint structure and published
group-specific event counts from the TOPCAT application. Simulated event
times were calibrated to approximate the pattern of overall p-values
reported in that application. The records contain no trial participant data.
}
\usage{data(topcat_simulated)}
\format{
A data frame with 3,444 rows and 10 columns:
\describe{
  \item{\code{id}}{Synthetic participant identifier.}
  \item{\code{zo}}{Group indicator, with 0 for control and 1 for treatment.}
  \item{\code{terminal_outcome}}{Cardiovascular death (\code{CVD}),
  non-cardiovascular death (\code{NCVD}), or \code{censored}.}
  \item{\code{terminal_time}}{Time to death or end of follow-up, in months.}
  \item{\code{HHF_time}, \code{ACA_time}, \code{CVD_time}}{Observed time
  for hospitalization for heart failure, aborted cardiac arrest, and
  cardiovascular death, respectively, in months.}
  \item{\code{HHF_cen}, \code{ACA_cen}, \code{CVD_cen}}{Binary indicators
  that the corresponding endpoint occurred at the recorded time.}
}
}
\details{
For endpoints still under observation, death ends follow-up at the
recorded death time. Non-cardiovascular death is a competing event for
cardiovascular death and has \code{CVD_cen = 0}. The terminal outcome
and time columns describe how the analysis inputs were constructed.
}
\seealso{\code{\link{thb}}}
\examples{
data(topcat_simulated)
with(topcat_simulated, table(zo, terminal_outcome))
}
\keyword{datasets}
