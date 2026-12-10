\name{TotalHazardBurden-package}
\alias{TotalHazardBurden-package}
\alias{TotalHazardBurden}
\docType{package}
\title{Total Hazard Burden for Treatment Effect Assessment}
\description{
Total hazard burden is a group-specific, nonparametric measure that summarizes the aggregate accumulation of hazards across multiple time-to-event endpoints over a prespecified time window, \eqn{[0, \tau]}{[0, tau]}. It is defined as the sum of the areas under the cumulative hazard curves for the events of interest over this interval. This measure provides an overall summary across multiple endpoints while accommodating competing risks, which may differ across endpoints. The ratio and difference in total hazard burdens between two comparison groups describe group differences on relative and absolute scales, respectively. Extended versions are also available based on specific transformations of the cumulative cause-specific hazards, including forms that are asymptotically equivalent to the total restricted mean survival time and total restricted mean time lost in the absence of competing risks. For methodological details, see Yang et al., \emph{Total Hazard Burden for Treatment Effect Assessment Under Competing Risks} (manuscript).
}
\details{
For each event of interest, the data are represented by two columns: one containing the time to the event of interest, its competing event, or independent censoring, whichever occurs first; and the other containing the event indicator, coded as 1 if the event of interest is observed and 0 otherwise. Thus, for \eqn{K} events of interest and \eqn{n} subjects, the data are organized into two \eqn{n \times K} matrices: one containing the observed times and the other containing the event indicators.

For comparison, the package reports the log-rank p-value, as well as estimates, confidence intervals, and p-values for the two-sample Cox model, the win ratio, and the mean of the endpoint-specific ratios of integrated cumulative hazards (the latter proposed by Yang, 2025). The log-rank test and Cox model are applied to time to the first event. The win ratio first compares the terminal endpoint. If this comparison does not determine a winner, it compares the time to the first occurrence among the nonterminal events. To make this precise, the two data input matrices should be arranged such that the terminal endpoint corresponds to the last column of each matrix. For the simulated data set that mimics the TOPCAT data, cardiovascular death is compared first, followed by the first occurrence of hospitalization for heart failure or aborted cardiac arrest if the pair remains unresolved. Results from these alternative methods are labeled Log-rank, Cox, Win ratio, and ICH_L, respectively.
}
\references{
Yang, S., et al. \emph{Total Hazard Burden for Treatment Effect
Assessment Under Competing Risks}. Manuscript.

Yang, S. (2025). Testing and estimation of treatment effects in clinical
trials for terminal and non-terminal events subject to competing risks.
\emph{Statistics in Medicine}, 44, e70205. \doi{10.1002/sim.70205}.
}
\keyword{package}
