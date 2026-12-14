\name{plot.mixcure.penal.polar.plcr}
\alias{plot.mixcure.penal.polar.plcr}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Plotting profile likelihood confidence region (PLCR) estimation by radial-angular method
}
\description{
A function that uses the output from mixcure.penal.polar.plcr() to plot PLCR by Radial-angular method with the option of overlaying it with marginal PLCIs for the same covariates. The default is plotting PLCR, and Wald-CR can also be plotted as an alternative.
}
\usage{
plot.mixcure.penal.polar.plcr(obj_cr, cr_type="PLCR", title_name =NULL, plci=NULL)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{obj_cr}{
The output object from  mixcure.penal.polar.plcr().
}
  \item{cr_type}{
If plotting PLCRs, input "PLCR", else specify "Wald" for plotting Wald-CRs.
}
  \item{title_name}{
If title's name needs to be specified, can be filled here.
}
  \item{plci}{
If NULL is specified, no overlay of PLCIs will be plotted, otherwise PLCIs will be plotted.
}
}
\details{
For categorical variables of 3 or more categories, pre-treatment for transforming it to binary dummy variables are needed, when being specified in the formula.
}
\value{
This ggplot based plotting function returns the plots of confidence region of logOR and logHR of the same covariates.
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
  age10 + Subtype_1 + Subtype_2 + Subtype_3 +
  Clinical_factor_1 + Clinical_factor_2

\donttest{
region <- mixcure.penal.polar.plcr(formula, data = simdata, pl = FALSE, iterlim = 200)
plot.mixcure.penal.polar.plcr(region, cr_type = "PLCR")
plot.mixcure.penal.polar.plcr(region, cr_type = "Wald")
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
