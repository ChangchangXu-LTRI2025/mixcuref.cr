\name{mixcure.penal.wald.cr.area}
\alias{mixcure.penal.wald.cr.area}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Wald-type 2d test statistic and confidence region area
}
\description{
A function that calculates Wald-type 2d test statistic, p values and confidence region areas for each of the covariates under MC model
}
\usage{
mixcure.penal.wald.cr.area(formula, data, apct = 0.05, init, true.val, pl,
  cure_only = NULL, latency_only = NULL)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{formula}{
  Model specification of the form \code{Surv(time, status) ~ terms}. By default
  the terms are included in both components.
  }
  \item{data}{
  a data object in the form of dataframe.
  }
  \item{apct}{
  identify the significance level for Wald test statistic.
  }
  \item{init}{
  a vector of initial values input for the optimization of the vector of parameters specified in the likelihood. Usually, specified in the order of 1) regression parameters for the incidence part, 2) regression parameters for the latency part, and 3) the shape parameter of Weibull hazard function for the latency part.
  }
  \item{true.val}{
  Null values for constructing the Wald test statistic. With component
  assignments, supply one value per retained parameter or a two-element
  vector of null incidence and latency coefficients to use for all pairs.
  }
  \item{pl}{
  if TRUE, uses FT-PL; otherwise uses the usual likelihood for the model.
  }
  \item{cure_only, latency_only}{
  Character vectors containing formula term labels to include only in the
  incidence or latency component, respectively.
  }

}
\details{
%%  ~~ If necessary, more details than the description above ~~
}
\value{
The function returns a table of parameter estimates, se, covariance, 2 df chisq value, 2df p value, and CR area.
}
\references{
%% ~put references to the literature/web site here ~
}
\author{
Changchang Xu
}
\note{
%%  ~~further notes~~
}

%% ~Make other sections like Warning with \section{Warning }{....} ~

\seealso{
%% ~~objects to See Also as \code{\link{help}}, ~~~
}
\examples{
data(Simdata_6var, package = "mixcuref.cr")

simdata <- transform(Simdata_6var, age10 = (AGE - 55) / 10)
formula <- survival::Surv(Time, CENS == 1) ~
  age10 + Subtype_1 + Subype_2 + Subtype_3 + Clinical_factor_1 + Clinical_factor_2

mixcure.penal.wald.cr.area(
  formula, data = simdata, true.val = c(0, 0), pl = FALSE,
  latency_only = "Clinical_factor_2"
)
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory (show via RShowDoc("KEYWORDS")):
% \keyword{ ~kwd1 }
% \keyword{ ~kwd2 }
% Use only one keyword per line.
% For non-standard keywords, use \concept instead of \keyword:
% \concept{ ~cpt1 }
% \concept{ ~cpt2 }
% Use only one concept per line.
