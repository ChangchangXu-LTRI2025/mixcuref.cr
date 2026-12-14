\name{mixcure.penal.profile.point}
\alias{mixcure.penal.profile.point}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
3D data points generating for interactive Profile likelihood confidence surface under MC
}
\description{
A function to generate 3D data points for interactive Profile likelihood confidence surface under MC. Called under plcr.surface() function.
}
\usage{
mixcure.penal.profile.point(formula, data, init = NULL, k, kval, pl, iterlim = 200,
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
  \item{k}{
  Position of the covariate coefficient in the incidence design matrix,
  including the intercept. With automatic starting values or component assignments, a design
  column name may also be used and the coefficient must occur in both components.
  }
    \item{kval}{
  a two-element vector (i,j) that points to the value of point (logOR, logHR) to be considered for estimating the profile likelihood function.
  }
  \item{init}{
  Starting values in incidence, latency, and Weibull shape order. Omit \code{init} to obtain automatic starting values.
  }
  \item{pl}{
  if TRUE, uses FT-PL; otherwise uses the usual likelihood for the model.
  }
  \item{iterlim}{
  identify uplimt of iteration numbers for likelihood optimization under nlm().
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
This function returns a list object, in which the first item is a table containing the matrix of covariate number, logOR, logHR and loglikelihood value.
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
formula <- survival::Surv(Time, CENS == 1) ~ Subtype_1

# Profile the subtype's log odds ratio and log hazard ratio at zero.
point <- mixcure.penal.profile.point(
  formula, data = Simdata_6var, k = "Subtype_1", kval = c(0, 0), pl = FALSE
)
point$coefficients[[1L]][1:4]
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
