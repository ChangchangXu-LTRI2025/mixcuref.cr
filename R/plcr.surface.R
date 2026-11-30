plcr.surface <- function(formula, covar, indata, init, pl, alpha_lo = -2, alpha_hi = 2,
                         beta_lo = -2, beta_hi = 2, a_step = 0.1, b_step = 0.1,
                         title_name = NULL, cure_only = NULL, latency_only = NULL) {

if (.cr_has_assignment(cure_only, latency_only)) {
  if (missing(init)) init <- NULL
  model <- mixcuref::mixcure_profile_model(
    formula, indata, init = init, cure_only = cure_only, latency_only = latency_only
  )
  if (is.numeric(covar)) {
    covariates <- setdiff(names(model$cure), "(Intercept)")
    if (length(covar) != 1L || !covar %in% seq_along(covariates)) {
      stop("'covar' must identify a non-intercept incidence coefficient.", call. = FALSE)
    }
    covar <- covariates[[covar]]
  }
  pair <- .cr_pair_index(model, .cr_pair_name(model, covar))
  outdat <- expand.grid(kval2 = seq(beta_lo, beta_hi, by = b_step),
                         kval1 = seq(alpha_lo, alpha_hi, by = a_step))
  outdat$loglik <- vapply(seq_len(nrow(outdat)), function(i) {
    values <- c(outdat$kval1[i], outdat$kval2[i])
    -.cr_profile_fit(model, pair, values, pl, model$init, 200L)$minimum
  }, numeric(1L))
} else {

library(ggplot2)
library(ggpubr)
library(plyr)
library(ggExtra)
library(ggfortify)
library(tidyverse)
library(png)
library(ggforce)
library(htmlwidgets)
library(plotly)

  outdat <- rbind.data.frame()
for (i in seq(alpha_lo, alpha_hi, by = a_step)) {
  for (j in seq(beta_lo, beta_hi, by = b_step)) {

    single.prof.point <- mixcure.penal.profile.point(formula=formula,
                                                     data = indata, k = covar+1,
                                                     kval = c(i,j), init=init, pl=pl)
    outdat <- rbind.data.frame(outdat, single.prof.point$coefficients[[1]][1:4])

  }
}
colnames(outdat) <- c("var", "kval1","kval2","loglik")
}

p.exlr <- plotly::plot_ly(
  outdat,
  x = ~kval1, y = ~kval2, z = ~as.numeric(loglik),
  type = "scatter3d", mode = "markers",
  marker = list(size = 2, color = ~as.numeric(outdat$loglik), colorscale = "Rainbow")
) |>
  plotly::layout(
    title = list(
      text = title_name,
      x = 0.5,                # center title
      xanchor = "center",
      yanchor = "top"
    ),
    scene = list(
      aspectmode = "manual",              # allow custom scaling
      aspectratio = list(x = 1, y = 1, z = 1),
      xaxis = list(title = "logOR"),
      yaxis = list(title = "logHR"),
      zaxis = list(title = "Log-Likelihood")
    ),
    coloraxis = list(colorbar = list(title = "Log-Likelihood")),
    uirevision = TRUE                    # keep user camera on re-renders
  ) |>
  plotly::config(displayModeBar = TRUE, scrollZoom = TRUE)  # zoom with wheel; toolbar shown


htmlwidgets::saveWidget(p.exlr, "PLCR_surface.html", selfcontained = TRUE)
return(p.exlr)
}
