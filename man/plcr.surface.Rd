\name{plcr.surface}
\alias{plcr.surface}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
3D interactive Profile likelihood confidence surface for a covariate under MC
}
\description{
A function to generate the interactive 3D Profile likelihood confidence surface of the joint confidence region (PLCR) estimation of logOR and logHR of the same covariate under MC model
}
\usage{
plcr.surface(formula, covar, indata, init = NULL, pl, alpha_lo = -2, alpha_hi = 2,
  beta_lo = -2, beta_hi = 2, a_step = 0.1, b_step = 0.1,
  title_name = NULL, cure_only = NULL, latency_only = NULL,
  file = "PLCR_surface.html", selfcontained = TRUE)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{formula}{
  Model specification of the form \code{Surv(time, status) ~ terms}. By default
  the terms are included in both components.
  }
  \item{indata}{
  a data object in the form of dataframe.
  }
  \item{covar}{
  Position of the covariate coefficient among non-intercept incidence
  coefficients. With automatic starting values or component assignments, a design column name
  may also be used and the coefficient must occur in both components.
  }
  \item{init}{
  Starting values in incidence, latency, and Weibull shape order. Omit \code{init} to obtain automatic starting values.
  }
  \item{pl}{
  if TRUE, uses FT-PL; otherwise uses the usual likelihood for the model.
  }
  \item{alpha_lo}{
  defined lower bound for logOR.
  }
  \item{alpha_hi}{
  defined upper bound for logOR.
  }
  \item{beta_lo}{
  defined lower bound for logHR.
  }
  \item{beta_hi}{
  defined upper bound for logHR.
  }
  \item{a_step}{
  defined incremental step size for logOR.
  }
  \item{b_step}{
  defined incremental step size for logHR.
  }
  \item{title_name}{
  Title of the plot. Note default is NULL.
  }
  \item{cure_only, latency_only}{
  Character vectors containing formula term labels to include only in the
  incidence or latency component, respectively.
  }
  \item{file}{
  Path for the HTML output. Relative paths are resolved from the current
  working directory. The default is \code{"PLCR_surface.html"}. Set
  \code{file = NULL} to return the plot without saving a file.
  }
  \item{selfcontained}{
  If \code{TRUE}, embed the plot resources in a single HTML file using Pandoc.
  If \code{FALSE}, save the supporting files alongside the HTML file.
  }
}
\details{
%%  ~~ If necessary, more details than the description above ~~
}
\value{
An interactive 3D surface plot as a Plotly HTML widget. When \code{file} is
provided, the plot is also saved there.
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

\dontrun{
# Write the example to the current R session's temporary directory.
surface_file <- tempfile("PLCR_surface-", fileext = ".html")
plcr.surface(
  formula, covar = "Subtype_1", indata = Simdata_6var, pl = FALSE,
  alpha_lo = -1, alpha_hi = 1, beta_lo = -1, beta_hi = 1,
  a_step = 1, b_step = 1, file = surface_file, selfcontained = FALSE
)
}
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
