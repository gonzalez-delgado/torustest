# Internal helpers (not exported).

# Greatest common divisor of two non-negative integers.
.gcd <- function(a, b){
  a <- abs(a); b <- abs(b)
  while(b > 0){ r <- a %% b; a <- b; b <- r }
  a
}

# Elementwise all.equal: TRUE for the elements of a equal to b up to numerical tolerance.
# Used to match coordinates and intercepts affected by rounding errors.
.vec_all_equal <- function(a, b){
  logic <- as.logical(apply(X = as.matrix(a), FUN = all.equal, MARGIN = 1, current = b))
  logic[is.na(logic)] <- FALSE
  return(logic)
}

# Distance from point = (x, y) to the straight line y = slope * x + intercept.
.d_point_line <- function(point, intercept, slope){
  return(abs(slope * point[1] + intercept - point[2]) / sqrt(1 + slope^2))
}

# Dot product of v with u, or with (u[1], -u[2]) if split is TRUE.
.dot_u <- function(v, u, split = FALSE){
  if(split){u[2] <- -u[2]}
  return(v %*% u)
}

# Apply FUN to each element of X, in parallel on NC cores if NC > 1.
# Random numbers on the workers come from L'Ecuyer streams seeded from the
# current R session, so results are reproducible with set.seed().
# 'export' names functions/objects to send to the workers, looked up from 'envir'.
.parallel_lapply <- function(X, FUN, NC = 1, export = character(0), envir = environment(.parallel_lapply), ...){
  if(NC <= 1) return(lapply(X, FUN, ...))
  cl <- parallel::makeCluster(NC, type = "PSOCK")
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterSetRNGStream(cl, iseed = sample.int(.Machine$integer.max, 1))
  if(length(export) > 0) parallel::clusterExport(cl, varlist = export, envir = envir)
  parallel::parLapply(cl, X, FUN, ...)
}

# Plot of a step of the geodesic projection algorithm (used by geodesic.projection).
# both_data: data frame with columns phi, psi, sample (and proj_phi, proj_psi if proj_size is given).
# diag_list: list of ggplot2::geom_abline layers with the straight lines of L_u.
# u: director vector of the geodesic, shown in the title.
# zoom_out: if TRUE, the axes show [-1,2] x [-1,2]; else [0,1] x [0,1].
# proj_size, proj_alpha: size and transparency (NA: opaque) of the projected points; proj_size = NULL draws no projections.
.projection_plot <- function(both_data, diag_list, u, size_points = 1, zoom_out = FALSE, proj_size = NULL, proj_alpha = NA){

  expand <- if(zoom_out) c(-1, 2) else c(0, 0)

  p <- ggplot2::ggplot(both_data, ggplot2::aes(x = phi, y = psi, col = sample))+
    ggplot2::geom_point(size = size_points)+
    diag_list+
    ggplot2::scale_x_continuous(expand = expand)+
    ggplot2::scale_y_continuous(expand = expand)+
    ggplot2::theme(legend.position = 'none')

  if(!is.null(proj_size)){
    p <- p + ggplot2::geom_point(ggplot2::aes(x = proj_phi, y = proj_psi, col = sample), size = proj_size, alpha = proj_alpha)
  }

  p+
    ggplot2::ggtitle(paste0('Geodesic projection to (', u[1], ',', u[2], ')'))+
    ggplot2::labs(x = expression(phi), y = expression(psi))
}
