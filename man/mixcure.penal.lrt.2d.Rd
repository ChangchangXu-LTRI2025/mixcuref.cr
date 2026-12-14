\name{mixcure.penal.lrt.2d}
\alias{mixcure.penal.lrt.2d}
\title{Joint likelihood ratio tests for mixture cure coefficients}
\description{
Fits a Weibull proportional hazards mixture cure model and tests paired
incidence and latency coefficients.
}
\usage{
mixcure.penal.lrt.2d(formula, data, init = NULL, pl, iterlim = 200,
  cure_only = NULL, latency_only = NULL)
}
\arguments{
  \item{formula}{Right-censored survival model formula.}
  \item{data}{Data frame containing the variables in \code{formula}.}
  \item{init}{Starting values in incidence, latency, and Weibull shape order.
  When component assignments are supplied, starting values for either the
  shared model or selected model may be used. Omit \code{init} to obtain automatic starting values.}
  \item{pl}{Whether to use Firth-type penalized likelihood.}
  \item{iterlim}{Iteration limit for likelihood optimization.}
  \item{cure_only, latency_only}{Character vectors containing formula term labels
  to include only in the incidence or latency component, respectively.}
}
\details{
With automatic starting values or component assignments, tests use non-intercept coefficients
present in both components. Each test fixes the two coefficients of a pair to
zero and profiles the remaining coefficients of the selected model.
}
\value{
A list containing \code{coefficients} and an \code{llr} table. With automatic starting values or component
assignments, each row of \code{llr} contains the constrained log likelihood and
the two-degree-of-freedom likelihood ratio p-value for a shared coefficient.
}
\examples{
data(Simdata_6var, package = "mixcuref.cr")
simdata <- transform(Simdata_6var, age10 = (AGE - 55) / 10)
formula <- survival::Surv(Time, CENS == 1) ~
  age10 + Subtype_1 + Subtype_2 + Subtype_3 +
  Clinical_factor_1 + Clinical_factor_2

lrt <- mixcure.penal.lrt.2d(formula, data = simdata, pl = FALSE)
lrt$llr
}
