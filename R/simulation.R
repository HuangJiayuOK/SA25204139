#' @title Generate Group Factor Data
#' @description Simulates data from a group factor model for testing and comparison.
#' Supports independent, shared, and correlated local factor structures.
#' @param T Number of time points.
#' @param M Number of groups.
#' @param N_g Vector of group sizes (length M).
#' @param r0 Number of global factors.
#' @param r_g Number of local factors per group.
#' @param case Local factor structure:
#' \itemize{
#'   \item 1: Independent local factors (AR(1) process).
#'   \item 2: Shared local factors (some groups share the same local factors).
#'   \item 3: Independent White Noise local factors (fallback).
#' }
#' @param rho_G Autocorrelation of global factors (AR(1)).
#' @param rho_F Autocorrelation of local factors (AR(1)).
#' @return A list containing:
#' \item{Y_list}{A list of data matrices (T x N_g).}
#' \item{G}{True global factors.}
#' \item{F_list}{True local factors.}
#' \item{Gamma_list}{True global factor loadings.}
#' \item{Lambda_list}{True local factor loadings.}
#' @examples
#' # Simulate data with T=100, M=3 groups, each having 20 variables
#' # 2 Global Factors, 2 Local Factors
#' T <- 100
#' M <- 3
#' N_g <- c(20, 20, 20)
#'
#' # Case 1: Independent Local Factors
#' sim_data <- generate_group_data(T, M, N_g, r0=2, r_g=2, case=1)
#'
#' # Check dimensions
#' dim(sim_data$Y_list[[1]]) # Should be 100 x 20
#' dim(sim_data$G)           # Should be 100 x 2
#'
#' # Access true factors
#' head(sim_data$G)
#' @importFrom stats rnorm arima.sim
#' @export
generate_group_data <- function(T, M, N_g, r0, r_g, case = 1, rho_G = 0.5, rho_F = 0.5) {
  
  # Input validation
  if(length(N_g) != M) stop("Length of N_g must match number of groups M.")
  
  # Helper to generate AR(1) process
  gen_ar1 <- function(n, phi) {
    as.numeric(arima.sim(model = list(ar = phi), n = n))
  }
  
  # 1. Generate Global Factors G (T x r0)
  G <- matrix(0, T, r0)
  if(r0 > 0) {
    for(i in 1:r0) G[, i] <- gen_ar1(T, rho_G)
  }
  
  # 2. Generate Local Factors F_list
  F_list <- vector("list", M)
  
  if (case == 1) { 
    # Case 1: Independent Local Factors (AR1)
    for (m in 1:M) {
      F_m <- matrix(0, T, r_g)
      for(j in 1:r_g) F_m[, j] <- gen_ar1(T, rho_F)
      F_list[[m]] <- F_m
    }
  } else if (case == 2) { 
    # Case 2: Shared Local Factors (Hard Case for CCD/MCC)
    # Define two sets of "underlying" local factors
    F_base1 <- matrix(0, T, r_g)
    F_base2 <- matrix(0, T, r_g)
    for(j in 1:r_g) {
      F_base1[, j] <- gen_ar1(T, rho_F)
      F_base2[, j] <- gen_ar1(T, rho_F)
    }
    
    # Assign F_base1 to first half groups, F_base2 to second half
    for(m in 1:M) {
      if(m <= ceiling(M/2)) {
        F_list[[m]] <- F_base1
      } else {
        F_list[[m]] <- F_base2
      }
    }
  } else {
    # Default/Simple fallback (White Noise)
    for (m in 1:M) {
      F_m <- matrix(0, T, r_g)
      for(j in 1:r_g) F_m[, j] <- rnorm(T)
      F_list[[m]] <- F_m
    }
  }
  
  # 3. Generate Data Y = G*Gamma' + F*Lambda' + E
  Y_list <- vector("list", M)
  Gamma_list <- vector("list", M)
  Lambda_list <- vector("list", M)
  
  for (m in 1:M) {
    # Loadings ~ N(0, 1)
    Gamma <- matrix(rnorm(N_g[m] * r0), N_g[m], r0)
    Lambda <- matrix(rnorm(N_g[m] * r_g), N_g[m], r_g)
    
    Gamma_list[[m]] <- Gamma
    Lambda_list[[m]] <- Lambda
    
    # Construct Signal
    # Check if r0 > 0 to avoid dimension error
    Signal_G <- if(r0 > 0) tcrossprod(Gamma, G) else matrix(0, N_g[m], T)
    Signal_F <- tcrossprod(Lambda, F_list[[m]])
    
    # Noise ~ N(0, 1)
    Noise <- matrix(rnorm(N_g[m] * T), N_g[m], T)
    
    # Y is T x N (transpose of standard factor model notation Y = Lambda F + e)
    # Here we generated (N x T), so we transpose to get (T x N)
    Y_list[[m]] <- t(Signal_G + Signal_F + Noise) 
  }
  
  return(list(
    Y_list = Y_list, 
    G = G, 
    F_list = F_list,
    Gamma_list = Gamma_list,
    Lambda_list = Lambda_list
  ))
}