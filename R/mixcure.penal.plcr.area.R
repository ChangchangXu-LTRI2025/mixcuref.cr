##############################################
### Mixcure PLCR area by polar             ###
### Input: mixcure.penal.polar.plcr output ###
##############################################

mixcure.penal.plcr.area <- function(obj) {
  pairs <- attr(obj, "joint_coefficients")
  if (!is.null(pairs)) {
    region <- obj$plcr
    angle_steps <- diff(region[[ncol(region)]])
    area <- vapply(seq_along(pairs), function(i) {
      radius_sq <- region[[i + 1L]]^2
      # Integrate one half of the squared radius over the angle.
      sum(angle_steps * (head(radius_sq, -1L) + tail(radius_sq, -1L))) / 4
    }, numeric(1L))
    return(data.frame(var.name = pairs, cr.area = area))
  }
  require(splines)
  require(survival)
  require(abind)
  library(reshape)
  library(reshape2)


  r.phi.mcvar = obj$plcr
  dat_r_phi_mcvar0 <- melt(r.phi.mcvar[,-1], id=c("phi"))
  colnames(dat_r_phi_mcvar0) <- c("phi", "variable","value")
  varname <- unique(dat_r_phi_mcvar0$variable)

  area.vec <- rep(NA, length(varname))
  for (i in 1: length(varname) ) {

  datafm2 <-dat_r_phi_mcvar0[dat_r_phi_mcvar0$variable==varname[i],]
  radius.val2 <- datafm2$value
  area.vec[i] <- sum(0.0635*radius.val2^2)
  }

  out.area <- cbind.data.frame(
    var.name = varname,
    cr.area = area.vec
  )
  return(out.area)
}
