#' @title Aggregated Projection Method (APM)
#' @description Implements the APM method using a pure Rcpp backend (no Armadillo dependency).
#' It estimates the global factors by aggregating projection matrices from multiple groups
#' and determines the number of factors using an Information Criterion.
#' @param Y_list A list of matrices (T x N_g), representing data for each group.
#' @param r_max Maximum number of global factors to consider (default is 8).
#' @return A list containing:
#' \item{G_hat}{The estimated global factors (T x r0).}
#' \item{r0}{The estimated number of global factors.}
#' \item{eigenvalues}{The eigenvalues of the aggregated projection matrix.}
#' @examples
#' \dontrun{
#' set.seed(123)
#' # 1. Generate simulation data
#' # T=100, 3 Groups, each has 20 variables
#' T <- 100
#' N <- 20
#' # True global factors (r=2)
#' G_true <- matrix(rnorm(T * 2), T, 2)
#'
#' # Create data for 3 groups sharing these global factors
#' Y_list <- list()
#' for(i in 1:3) {
#'   Lambda <- matrix(rnorm(N * 2), N, 2)
#'   Noise <- matrix(rnorm(T * N), T, N)
#'   Y_list[[i]] <- G_true %*% t(Lambda) + Noise
#' }
#'
#' # 2. Apply APM estimation
#' result <- APM_estimate(Y_list, r_max = 5)
#'
#' # 3. Check results
#' cat("Estimated r0:", result$r0, "\n") # Should be 2
#' print(head(result$G_hat))
#' }
#' @importFrom stats prcomp lm residuals
#' @importFrom Rcpp sourceCpp
#' @useDynLib SA25204139, .registration = TRUE
#' @export
APM_estimate <- function(Y_list, r_max = 8) {
  M <- length(Y_list)
  T <- nrow(Y_list[[1]])
  N_g_list <- vapply(Y_list, ncol, numeric(1))
  
  # Step 1: Estimate group factors using PCA
  K_hat_list <- lapply(Y_list, function(Y) {
    pc <- prcomp(Y, center = TRUE, scale. = FALSE)
    # Safety check: if rank is less than r_max
    if(ncol(pc$x) < r_max) stop("r_max is larger than the rank of data matrix.")
    pc$x[, 1:r_max, drop = FALSE]
  })
  
  # Step 2: Construct Aggregated Projection Matrix (Using Pure Rcpp)
  Psi <- apm_cpp_pure(K_hat_list)
  
  # Step 3: Eigen-decomposition (Using R's base eigen is fast enough for T x T)
  eig <- eigen(Psi, symmetric = TRUE)
  eigvals <- eig$values
  eigvecs <- eig$vectors
  
  # Step 4: Information Criterion (Same as before)
  N_min <- min(N_g_list)
  delta <- sqrt(min(N_min, T))
  g_func <- (sqrt(N_min) + sqrt(T)) / sqrt(N_min * T) * log(log(delta))
  
  # Estimate Noise
  sigma_e2_sum <- 0; sigma_y2_sum <- 0
  for (m in 1:M) {
    # Regress Y on estimated factors to get residuals
    fit <- lm(Y_list[[m]] ~ K_hat_list[[m]] - 1)
    sigma_e2_sum <- sigma_e2_sum + mean(residuals(fit)^2)
    sigma_y2_sum <- sigma_y2_sum + mean(Y_list[[m]]^2)
  }
  C_const <- exp((sigma_e2_sum/M) / (sigma_y2_sum/M)) * (1 - 1/M)
  
  # Select r0
  r0_hat <- 0
  for (r in 1:r_max) {
    if ((1 - eigvals[r] - C_const * g_func) < 0) {
      r0_hat <- r
    } else {
      break
    }
  }
  
  G_hat <- if (r0_hat > 0) sqrt(T) * eigvecs[, 1:r0_hat, drop = FALSE] else matrix(0, T, 0)
  
  return(list(G_hat = G_hat, r0 = r0_hat, eigenvalues = eigvals))
}