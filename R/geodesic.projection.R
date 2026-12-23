#' Geodesic projection of a pair of samples on the torus
#'
#' Given a vector of integers u=(a,b), two samples on the torus are projected to the
#' closed geodesic given by the canonical projection of the straight line with director
#' vector u and containing the origin.
#'
#' @param u A vector of two integers (a,b), not both zero. It is divided by gcd(a,b), so that u and k*u define the same geodesic.
#' @param data_1 n x 2 matrix containing n observations in the two-dimensional flat torus, parameterized as the periodic [0,1) x [0,1).
#' Coordinates outside [0,1) are reduced modulo 1.
#' @param data_2 m x 2 matrix containing m observations in the two-dimensional flat torus, parameterized as the periodic [0,1) x [0,1).
#' Coordinates outside [0,1) are reduced modulo 1.
#' @param do_plots Whether to produce plots illustrating the steps of the algorithm for the given geodesic and samples.
#' Plots are not produced when u is horizontal or vertical, where the projection is a marginal.
#' @param size_points If do_plots is TRUE, the size of the points to plot (to choose according to n,m).
#'
#' @return  \itemize{
#'   \item plot_list - If do_plots is TRUE, a list with the corresponding plots.
#'   \item circle_one - The projected sample data_1 parameterized on the circle (periodic [0,1)). Unless u is horizontal
#'   or vertical, the projected points are grouped by the segment of the geodesic they fall on, and are not in the order of data_1.
#'   \item circle_two - The projected sample data_2 parameterized on the circle (periodic [0,1)), ordered as circle_one.
#'   \item proj_data - A data frame containing the coordinates on [0,1]x[0,1] of both samples and the corresponding projections.
#'
#' }
#'
#' @examples
#'
#' set.seed(10)
#' data_1 <- matrix(runif(60), ncol = 2)
#' data_2 <- matrix(rbeta(60, 2, 2), ncol = 2)
#' pr <- geodesic.projection(u = c(-1, -2), data_1, data_2, do_plots = TRUE)
#' pr$plot_list[[1]]
#' pr$plot_list[[2]]
#' pr$plot_list[[3]]
#' pr$plot_list[[4]]
#' pr$plot_list[[5]]
#' pr$circle_one; pr$circle_two
#'
#' @export

geodesic.projection<-function(u, data_1, data_2, do_plots = FALSE, size_points = 1){

  # ----------- Check inputs -----------

  if(length(u) != 2 || !is.numeric(u) || any(u != round(u))){stop('u must be given as a vector of two integers')}
  if(u[1] == 0 & u[2] == 0){stop('u must have non-zero module')}
  u <- u / .gcd(u[1], u[2]) # u and k*u define the same geodesic

  data_1 <- as.matrix(data_1); data_2 <- as.matrix(data_2)
  if(ncol(data_1) != 2 || ncol(data_2) != 2){stop('data_1 and data_2 must have two columns')}
  data_1 <- data_1 %% 1; data_2 <- data_2 %% 1 # Reduce to the periodic [0,1) x [0,1)

  if(u[1] == 0 | u[2] == 0){ # Vertical geodesic: psi (y) marginal. Horizontal geodesic: phi (x) marginal
    
    col <- ifelse(u[1] == 0, 2, 1)
    proj_data <- data.frame(phi = c(data_1[, 1], data_2[, 1]),
                            psi = c(data_1[, 2], data_2[, 2]),
                            sample = factor(rep(1:2, c(nrow(data_1), nrow(data_2)))))
    proj_data$proj_phi <- if(col == 1) proj_data$phi else 0
    proj_data$proj_psi <- if(col == 2) proj_data$psi else 0

    return(list(circle_one = as.numeric(data_1[, col]),
                circle_two = as.numeric(data_2[, col]),
                proj_data = proj_data))
  
  }

  x_split <- FALSE

  data_1 <- as.data.frame(data_1)
  colnames(data_1) <- c('phi','psi')
  data_1$sample <- 1 #Sample label

  data_2 <- as.data.frame(data_2)
  colnames(data_2) <- c('phi','psi')
  data_2$sample <- 2 #Sample label

  # ----------- Octant corrections for computational convenience -----------

  #(-u1,-u2) equals (u1,u2)
  if(u[1] < 0 & u[2] < 0){u[1] <- -u[1]; u[2] <- -u[2]}
  #(-u1,u2) equals (u1,-u2)
  if(u[1] < 0 & u[2] > 0){u[1]<- -u[1]; u[2]<- -u[2]}
  if(u[1] > 0 & u[2] < 0){x_split <- TRUE; u[2] <- -u[2]}

  # ----------- Define the set P_u and transfer it to [0,1]x[0,1] -----------

  points <- matrix(c(0, 0), ncol=2, nrow=1)
  colnames(points) <- c('x','y')

  points <- as.data.frame(rbind(points, rbind(cbind(u[1] / u[2] * (1:u[2]), 1:u[2]), cbind(1:u[1], u[2] / u[1] * (1:u[1])))))
  points <- points - floor(points)
  points <- points[order(points$x),]
  points <- points[!duplicated(points), ]

  # ----------- Define the straight lines of L_u -----------

  intercepts <- c()
  if(x_split){

    for(i in 1:nrow(points)){

      int_i <- points[i,2] + u[2] / u[1] * (1 - points[i,1])
      intercepts <- c(intercepts, int_i)
    }
  }else{

    for(i in 1:nrow(points)){

      int_i <- points[i,2] - u[2] / u[1] * points[i,1]
      intercepts <- c(intercepts, int_i)
    }
  }

  int_max <- ifelse(length(intercepts) == 1,
                  ifelse(x_split, 2, 1),
                  max(intercepts) + max(diff(sort(intercepts))))

  int_min <- ifelse(length(intercepts) == 1,
                  ifelse(x_split, 0, -1),
                  min(intercepts) - max(diff(sort(intercepts))))

  intercepts <- c(intercepts, int_max, int_min)

  both_data <- rbind(data_1, data_2)
  both_data$sample <- as.factor(both_data$sample)

  if(do_plots){ # Produce plots illustrating the algorithm for the given samples and geodesic

    diag_list <- lapply(intercepts, function(int_k){
      ggplot2::geom_abline(intercept = int_k, slope = ifelse(x_split, -u[2] / u[1], u[2] / u[1]), linewidth = 0.2)})

    u_title <- c(u[1], ifelse(x_split, -u[2], u[2])) # Director vector shown in the plot titles

    plot_list <- list()
    plot_list[[1]] <- .projection_plot(both_data, diag_list, u_title, size_points)
    plot_list[[2]] <- .projection_plot(both_data, diag_list, u_title, size_points, zoom_out = TRUE)

  }

  d_twodiag <- max(diff(sort(intercepts)))/sqrt(1 + (u[2] / u[1])^2) # Distance between two lines of L_u

  intercepts <- sort(intercepts)
  mat_dis <- matrix(NA, ncol = length(intercepts), nrow = nrow(both_data)) # Distances to each line of L_u
  
  for(k in 1:length(intercepts)){

    mat_dis[, k] <- apply(FUN = .d_point_line,
                          X = both_data[, 1:2],
                          MARGIN = 1,
                          intercept = intercepts[k],
                          slope = ifelse(x_split, -u[2]/u[1], u[2]/u[1]))
  }

  both_data$diag_proj <- apply(X = mat_dis,
                              FUN = which.min,
                              MARGIN=1) # Closest line of L_u to each point

  if(x_split){u_norm <- c(u[2], u[1]) / sqrt(sum(u^2))}else{
    u_norm <- c(-u[2], u[1]) / sqrt(sum(u^2))}

  both_data$diag_proj <- both_data$diag_proj - which(.vec_all_equal(intercepts, 0))

  # ----------- Project points to the closest line of L_u -----------

  k <- apply(X = both_data[, 1:2], FUN = .dot_u, MARGIN = 1, u = u, split = x_split) / sum(u^2)
  both_data$proj_phi <- k * u[1] + both_data$diag_proj * d_twodiag * u_norm[1]
  both_data$proj_psi <- k * ifelse(x_split, -u[2], u[2]) + both_data$diag_proj * d_twodiag * u_norm[2]

  if(do_plots){ # Produce plots illustrating the algorithm for the given samples and geodesic

    plot_list[[3]] <- .projection_plot(both_data, diag_list, u_title, size_points, zoom_out = TRUE, proj_size = 0.5)

  }

  # ----------- Transfer projections outside [0,1]x[0,1] to [0,1] x[0,1] -----------

  if(length(which(both_data$proj_phi > 1)) > 0){both_data$proj_phi[which(both_data$proj_phi > 1)] <- both_data$proj_phi[which(both_data$proj_phi > 1)] - 1}
  if(length(which(both_data$proj_phi < 0)) > 0){both_data$proj_phi[which(both_data$proj_phi < 0)] <- both_data$proj_phi[which(both_data$proj_phi < 0)] + 1}
  if(length(which(both_data$proj_psi > 1)) > 0){both_data$proj_psi[which(both_data$proj_psi > 1)] <- both_data$proj_psi[which(both_data$proj_psi > 1)] - 1}
  if(length(which(both_data$proj_psi < 0)) > 0){both_data$proj_psi[which(both_data$proj_psi < 0)] <- both_data$proj_psi[which(both_data$proj_psi < 0)] + 1}

  if(do_plots){ # Produce plots illustrating the algorithm for the given samples and geodesic

    plot_list[[4]] <- .projection_plot(both_data, diag_list, u_title, size_points, zoom_out = TRUE, proj_size = 0.5)
    plot_list[[5]] <- .projection_plot(both_data, diag_list, u_title, size_points, proj_size = 0.8, proj_alpha = 0.5)

  }

  if(x_split){points$x <- 1 - points$x}
  points$x_end <- (1 - points$y + ifelse(x_split, -u[2] / u[1], u[2] / u[1]) * points$x) / ifelse(x_split, -u[2] / u[1], u[2] / u[1])
  points$y_end <- 1

  if(length(which(points$x_end > 1)) > 0){
    points$x_end[which(points$x_end > 1)] <- 1
    points$y_end[which(points$x_end == 1)] <- points$y[which(points$x_end == 1)] + ifelse(x_split, -u[2] / u[1], u[2] / u[1]) * (1 - points$x[which(points$x_end == 1)])}

  if(length(which(points$x_end<0)) > 0){
    points$x_end[which(points$x_end < 0)] <- 0
    points$y_end[which(points$x_end == 0)] <- points$y[which(points$x_end == 0)] - ifelse(x_split, -u[2] / u[1], u[2] / u[1]) * points$x[which(points$x_end == 0)]}

  if(!x_split){
    points$x_end_new <- ifelse(0 <= points$x_end - 1 & points$x_end - 1 <= 1, points$x_end - 1, points$x_end)}else{
      points$x_end_new <- ifelse(0 <= points$x_end + 1 & points$x_end + 1 <= 1, points$x_end + 1, points$x_end)
    }
  points$y_end_new <- ifelse(0 <= points$y_end - 1 & points$y_end - 1 <= 1, points$y_end - 1, points$y_end)

  if(!x_split){
    one_one <- which(.vec_all_equal(points$x_end, 1) & .vec_all_equal(points$y_end, 1))
    if(length(one_one) > 0){points[one_one, c('x_end_new', 'y_end_new')] <- c(0,0)}}else{
      one_one <- which(.vec_all_equal(points$x_end, 0) & .vec_all_equal(points$y_end, 1))
      if(length(one_one) > 0){points[one_one, c('x_end_new', 'y_end_new')] <- c(1,0)}
    }

  points$len_diag <- sqrt((points$x_end - points$x)^2 + (points$y_end - points$y)^2)
  if(sum(duplicated(round(points[, c('x', 'y')], 10))) > 0){points <- points[!duplicated(round(points[, c('x', 'y')], 10)), ]}

  ordered_points <- matrix(NA, ncol = 3, nrow = nrow(points))
  ordered_points[1, ] <- as.numeric(points[1, c('x', 'y', 'len_diag')])

  if(nrow(ordered_points) > 1){
    for(i in 2:nrow(ordered_points)){
      ordered_points[i, 1:2] <- as.numeric(points[which(.vec_all_equal(points$x, ordered_points[i - 1, 1]) & .vec_all_equal(points$y, ordered_points[i - 1, 2])), c('x_end_new', 'y_end_new')])
      ordered_points[i, 3] <- as.numeric(points$len_diag[which(.vec_all_equal(points$x, ordered_points[i, 1]) & .vec_all_equal(points$y, ordered_points[i, 2]))])
    }}

  if(sum(duplicated(ordered_points)) > 0){ordered_points <- ordered_points[!duplicated(ordered_points), ]}

  ordered_points <- as.data.frame(ordered_points)
  colnames(ordered_points) <- c('x0', 'y0', 'len')
  ordered_points$intercept <- ordered_points$y0 - ifelse(x_split, -u[2] / u[1], u[2] / u[1]) * ordered_points$x0
  int_order <- ordered_points$intercept

  # ----------- Intercept of the segment of the geodesic containing each (wrapped) projection -----------

  both_data$intercept <- both_data$proj_psi - ifelse(x_split, -u[2] / u[1], u[2] / u[1]) * both_data$proj_phi
  sample_one <- both_data[which(both_data$sample == 1), ]
  sample_two <- both_data[which(both_data$sample == 2), ]

  # ----------- Parameterize samples on the circle ----------- 

  sample_one_circle <- c(); sample_two_circle <- c() 
  for(i in 1:length(int_order)){

    ni1 <- which(.vec_all_equal(sample_one$intercept, int_order[i]))
    if(length(ni1) != 0){
      proj_i <- sample_one[ni1, c('proj_phi', 'proj_psi')]
      origin_i <- matrix(rep(as.numeric(ordered_points[which(.vec_all_equal(ordered_points$intercept, int_order[i])), c('x0', 'y0')]), nrow(proj_i)), nrow = nrow(proj_i), ncol = 2, byrow = TRUE) # Origin of segment i
      dis_i1 <- sqrt((proj_i - origin_i)[, 1]^2 + (proj_i - origin_i)[, 2]^2) +
        ifelse(i > 1, sum(ordered_points$len[1:(which(.vec_all_equal(ordered_points$intercept, int_order[i])) - 1)]), 0)
      sample_one_circle <- c(sample_one_circle, dis_i1)}

    ni2 <- which(.vec_all_equal(sample_two$intercept, int_order[i]))
    if(length(ni2) != 0){
      proj_i <- sample_two[ni2, c('proj_phi','proj_psi')]
      origin_i <- matrix(rep(as.numeric(ordered_points[which(.vec_all_equal(ordered_points$intercept, int_order[i])), c('x0', 'y0')]), nrow(proj_i)), nrow = nrow(proj_i), ncol = 2, byrow = TRUE) # Origin of segment i
      dis_i2 <- sqrt((proj_i - origin_i)[, 1]^2 + (proj_i - origin_i)[, 2]^2) + ifelse(i > 1, sum(ordered_points$len[1:(which(.vec_all_equal(ordered_points$intercept, int_order[i])) - 1)]), 0)
      sample_two_circle <- c(sample_two_circle, dis_i2)}
  }

  L <- sum(ordered_points$len)
  sample_one_circle <- sample_one_circle / L
  sample_two_circle <- sample_two_circle / L
  
  # ----------- Return the results -----------

  if(do_plots){
    return(list(plot_list = plot_list,
                circle_one = sample_one_circle,
                circle_two = sample_two_circle,
                proj_data = both_data[, c('phi', 'psi', 'sample', 'proj_phi', 'proj_psi')]))}else{
      return(list(circle_one = sample_one_circle,
                  circle_two = sample_two_circle,
                  proj_data = both_data[, c('phi', 'psi', 'sample', 'proj_phi', 'proj_psi')]))
    }
}

