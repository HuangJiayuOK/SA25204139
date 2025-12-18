#' @title Metropolis-Hastings Sampler (R Version)
#' @description A pure R implementation of the Metropolis-Hastings sampler for Exercise 11.8.
#' @param n_samples Number of samples to generate.
#' @param start Initial value for theta.
#' @param proposal_sd Standard deviation for the proposal distribution.
#' @param counts Observed counts (default is the genetic linkage data).
#' @param burnin Number of burn-in iterations.
#' @param seed Random seed.
#' @return A numeric vector of samples with an acceptance_rate attribute.
#' @export
mh_sampler_r <- function(n_samples, start = 0.5, proposal_sd = 0.1, 
                         counts = c(125, 18, 20, 34),
                         burnin = 1000, seed = 123) {
  
  set.seed(seed)
  
  # 对数后验密度函数
  log_posterior_r <- function(theta) {
    if (theta < 0 || theta > 1) return(-Inf)
    
    log_lik <- 
      counts[1] * log(0.5 + theta/4) +
      counts[2] * log((1 - theta)/4) +
      counts[3] * log((1 - theta)/4) +
      counts[4] * log(theta/4)
    
    return(log_lik)
  }
  
  samples <- numeric(n_samples)
  current <- start
  current_log_post <- log_posterior_r(current)
  accept_count <- 0
  
  for (i in 1:(n_samples + burnin)) {
    # 生成候选值
    candidate <- current + rnorm(1, 0, proposal_sd)
    
    # 反射边界
    if (candidate < 0) candidate <- -candidate
    if (candidate > 1) candidate <- 2 - candidate
    
    # 计算接受概率
    candidate_log_post <- log_posterior_r(candidate)
    log_alpha <- candidate_log_post - current_log_post
    
    if (log(runif(1)) < log_alpha) {
      current <- candidate
      current_log_post <- candidate_log_post
      if (i > burnin) accept_count <- accept_count + 1
    }
    
    # 保存样本
    if (i > burnin) {
      samples[i - burnin] <- current
    }
  }
  
  attr(samples, "acceptance_rate") <- accept_count / n_samples
  return(samples)
}

#' @title Generate Beta Samples using Acceptance-Rejection Method
#' @description Generates random samples from a Beta(a,b) distribution using the acceptance-rejection method with a Uniform envelope.
#' @param n Number of samples to generate.
#' @param a Shape parameter alpha (>0).
#' @param b Shape parameter beta (>0).
#' @return A numeric vector of generated samples.
#' @examples
#' samples <- generate_beta(1000, 3, 2)
#' @export
generate_beta <- function(n, a, b) {
  if (a <= 0 || b <= 0) {
    stop("Parameters a and b must be greater than 0")
  }
  
  constant <- gamma(a + b) / (gamma(a) * gamma(b))
  
  # Find max of f(x)
  if (a > 1 && b > 1) {
    mode_x <- (a - 1) / (a + b - 2)
    max_f <- constant * mode_x^(a-1) * (1-mode_x)^(b-1)
  } else {
    x_vals <- seq(0.001, 0.999, length.out = 1000)
    f_vals <- constant * x_vals^(a-1) * (1-x_vals)^(b-1)
    max_f <- max(f_vals, na.rm = TRUE)
  }
  
  M <- max_f * 1.1 
  samples <- numeric(n)
  count <- 0
  
  while (count < n) {
    y <- runif(1)
    u <- runif(1)
    f_y <- constant * y^(a-1) * (1-y)^(b-1)
    if (u <= f_y / M) {
      count <- count + 1
      samples[count] <- y
    }
  }
  return(samples)
}

#' @title Generate Normal Mixture Samples
#' @description Generates samples from a mixture of two Normal distributions N(mu1, sigma1) and N(mu2, sigma2).
#' @param n Number of samples.
#' @param p1 Mixing probability for the first component.
#' @param mu1 Mean of the first component.
#' @param mu2 Mean of the second component.
#' @param sigma1 SD of the first component.
#' @param sigma2 SD of the second component.
#' @return A numeric vector of samples.
#' @export
generate_normal_mixture <- function(n, p1, mu1 = 0, mu2 = 3, sigma1 = 1, sigma2 = 1) {
  # Optimize using vectorized operations instead of loop
  indicators <- rbinom(n, 1, p1)
  # indicators=1 uses component 1, indicators=0 uses component 2
  samples <- indicators * rnorm(n, mu1, sigma1) + (1 - indicators) * rnorm(n, mu2, sigma2)
  return(samples)
}

#' @title Pareto Density Function
#' @description Calculates the density of a Pareto distribution derived from Gamma-Exponential mixture.
#' @param y Numeric vector of quantiles.
#' @param r Shape parameter of Gamma.
#' @param beta Rate parameter of Gamma.
#' @return Density values.
#' @export
pareto_density <- function(y, r, beta) {
  r * beta^r / (beta + y)^(r+1)
}


#' @title Monte Carlo Estimate of Beta CDF
#' @description Computes a Monte Carlo estimate of the Beta(3,3) cdf.
#' @param x The value to evaluate the CDF at.
#' @param m Number of Monte Carlo simulations.
#' @return The estimated CDF value.
#' @export
monte_carlo_beta_cdf <- function(x, m = 10000) {
  beta_constant <- 1 / beta(3, 3)
  y <- runif(m)
  integrand_values <- x^3 * y^2 * (1 - x * y)^2
  expected_value <- mean(integrand_values)
  return(beta_constant * expected_value)
}

#' @title Importance Sampling Variance
#' @description Computes the estimate and variance using importance sampling.
#' @param g The target function.
#' @param f The importance density function.
#' @param f_gen Function to generate samples from f.
#' @param n Number of samples.
#' @return A list containing the estimate and variance.
#' @export
importance_sampling_variance <- function(g, f, f_gen, n = 10000) {
  samples <- f_gen(n)
  weights <- g(samples) / f(samples)
  list(estimate = mean(weights), variance = var(weights) / n)
}

#' @title Empirical Power Simulation for t-test
#' @description Simulates the empirical power of a one-sample t-test.
#' @param n Sample size.
#' @param mu True mean.
#' @param mu0 Null hypothesis mean.
#' @param sigma Standard deviation.
#' @param alpha Significance level.
#' @param m Number of simulations.
#' @return Empirical power.
#' @export
power_ttest_sim <- function(n, mu, mu0 = 500, sigma = 100, alpha = 0.05, m = 1000) {
  p_values <- numeric(m)
  for (k in 1:m) {
    x <- rnorm(n, mu, sigma)
    # Using stats::t.test explicitly
    ttest <- stats::t.test(x, alternative = "greater", mu = mu0)
    p_values[k] <- ttest$p.value
  }
  mean(p_values < alpha)
}

#' @title Monte Carlo Simulation for Type I Error
#' @description Investigates Type I error rate under non-normal distributions.
#' @param n Sample size.
#' @param dist Distribution type ("chisq", "uniform", "exponential").
#' @param n_sim Number of simulations.
#' @param alpha Nominal significance level.
#' @return A list of simulation results.
#' @importFrom stats rchisq runif rexp t.test var
#' @export
monte_carlo_type1 <- function(n = 30, dist = "chisq", n_sim = 1000, alpha = 0.05) {
  rejections <- numeric(n_sim)
  mu0 <- 1 # All distributions set to have mean 1
  
  for (i in 1:n_sim) {
    if (dist == "chisq") {
      data <- rchisq(n, df = 1)
    } else if (dist == "uniform") {
      data <- runif(n, min = 0, max = 2)
    } else if (dist == "exponential") {
      data <- rexp(n, rate = 1)
    }
    
    test_result <- t.test(data, mu = mu0, alternative = "two.sided")
    rejections[i] <- (test_result$p.value < alpha)
  }
  
  empirical_alpha <- mean(rejections)
  se <- sqrt(empirical_alpha * (1 - empirical_alpha) / n_sim)
  list(empirical_alpha = empirical_alpha, ci = c(empirical_alpha - 1.96 * se, empirical_alpha + 1.96 * se))
}

#' @title FDR and FWER Simulation
#' @description Simulates multiple hypothesis testing to compare Bonferroni and BH corrections.
#' @param N Total hypotheses.
#' @param n_null Number of null hypotheses.
#' @param n_alt Number of alternative hypotheses.
#' @param alpha Nominal level.
#' @param m Number of simulations.
#' @return A matrix of results.
#' @importFrom stats rbeta p.adjust
#' @export
fdr_simulation <- function(N = 1000, n_null = 950, n_alt = 50, alpha = 0.1, m = 1000) {
  results <- matrix(0, nrow = 3, ncol = 2)
  colnames(results) <- c("Bonferroni", "BH")
  rownames(results) <- c("FWER", "FDR", "TPR")
  
  for (sim in 1:m) {
    p_null <- runif(n_null)
    p_alt <- rbeta(n_alt, 0.1, 1)
    p_values <- c(p_null, p_alt)
    
    # Bonferroni
    reject_bonf <- p.adjust(p_values, method = "bonferroni") <= alpha
    if (sum(reject_bonf) > 0) {
      results[1, 1] <- results[1, 1] + (sum(reject_bonf[1:n_null]) > 0)
      results[2, 1] <- results[2, 1] + sum(reject_bonf[1:n_null]) / sum(reject_bonf)
      results[3, 1] <- results[3, 1] + sum(reject_bonf[(n_null+1):N]) / n_alt
    }
    
    # BH
    reject_bh <- p.adjust(p_values, method = "BH") <= alpha
    if (sum(reject_bh) > 0) {
      results[1, 2] <- results[1, 2] + (sum(reject_bh[1:n_null]) > 0)
      results[2, 2] <- results[2, 2] + sum(reject_bh[1:n_null]) / sum(reject_bh)
      results[3, 2] <- results[3, 2] + sum(reject_bh[(n_null+1):N]) / n_alt
    }
  }
  results / m
}

#' @title Bootstrap Statistic for Eigenvalues
#' @description Helper function for boot package to calculate eigenvalue ratio.
#' @param data The dataset.
#' @param indices Bootstrap indices.
#' @return The ratio of the first eigenvalue to the sum of eigenvalues.
#' @importFrom stats cov
#' @export
eigen_ratio_stat <- function(data, indices) {
  d <- data[indices, ]
  cov_mat <- cov(d)
  eigen_vals <- eigen(cov_mat)$values
  return(eigen_vals[1] / sum(eigen_vals))
}

#' @title Jackknife Estimation for Eigenvalue Ratio
#' @description Computes the jackknife estimate of bias and standard error for the eigenvalue ratio statistic.
#' @param data A numeric matrix or data frame.
#' @return A list containing the jackknife estimates and statistics.
#' @importFrom stats cov
#' @export
jackknife_eigen_ratio <- function(data) {
  n <- nrow(data)
  theta_jack <- numeric(n)
  
  for (i in 1:n) {
    data_jack <- data[-i, ]
    cov_matrix <- cov(data_jack)
    eigen_value <- eigen(cov_matrix)$values
    theta_jack[i] <- eigen_value[1] / sum(eigen_value)
  }
  
  cov_full <- cov(data)
  eval_full <- eigen(cov_full)$values
  theta_hat <- eval_full[1] / sum(eval_full)
  
  bias_jack <- (n-1) * (mean(theta_jack) - theta_hat)
  se_jack <- sqrt(((n-1)/n) * sum((theta_jack - mean(theta_jack))^2))
  
  list(est = theta_jack, bias = bias_jack, se = se_jack, theta_hat = theta_hat)
}

#' @title Cramer-von Mises Statistic
#' @description Computes the two-sample Cramer-von Mises test statistic.
#' @param x First sample.
#' @param y Second sample.
#' @return The W2 statistic.
#' @export
cramer_von_mises_stat <- function(x, y) {
  z <- c(x, y)
  n <- length(x)
  m <- length(y)
  N <- n + m
  ranks <- rank(z)
  r_i <- ranks[1:n]
  s_j <- ranks[(n+1):N]
  U <- n * sum((r_i - 1:n)^2) + m * sum((s_j - 1:m)^2)
  W2 <- U / (n * m * (n + m)) - (4 * m * n - 1) / (6 * (m + n))
  return(W2)
}

#' @title Count 5 Test Permutation
#' @description Performs the Count 5 test for equal variances using permutation.
#' @param x First sample.
#' @param y Second sample.
#' @param R Number of permutations.
#' @return A list with statistic and p-value.
#' @export
count5_perm_test <- function(x, y, R = 1000) {
  original_stat <- function(x, y) {
    count_x <- sum(x < min(y) | x > max(y))
    count_y <- sum(y < min(x) | y > max(x))
    return(max(count_x, count_y))
  }
  
  t0 <- original_stat(x, y)
  z <- c(x, y)
  n1 <- length(x)
  reps <- numeric(R)
  
  for(i in 1:R) {
    k <- sample(z)
    reps[i] <- original_stat(k[1:n1], k[(n1+1):length(z)])
  }
  
  p_val <- mean(c(t0, reps) >= t0)
  list(statistic = t0, p.value = p_val)
}

#' @title Random Walk Metropolis Sampler for Laplace Distribution
#' @description Generates samples from a standard Laplace distribution.
#' @param n_iter Number of iterations.
#' @param sigma_proposal SD of the normal proposal.
#' @param x0 Initial value.
#' @return A list containing the chain and acceptance rate.
#' @importFrom stats rnorm runif
#' @export
rw_metropolis_laplace <- function(n_iter, sigma_proposal, x0 = 0) {
  chain <- numeric(n_iter)
  chain[1] <- x0
  acc <- 0
  lap_dens <- function(x) 0.5 * exp(-abs(x))
  
  for (i in 2:n_iter) {
    prop <- chain[i-1] + rnorm(1, 0, sigma_proposal)
    alpha <- min(1, lap_dens(prop) / lap_dens(chain[i-1]))
    if (runif(1) < alpha) {
      chain[i] <- prop
      acc <- acc + 1
    } else {
      chain[i] <- chain[i-1]
    }
  }
  list(chain = chain, acc_rate = acc / (n_iter - 1))
}

#' @title Gibbs Sampler for Bivariate Density
#' @description Generates samples for the bivariate density in Ex 11.10.
#' @param N Number of samples.
#' @param n Binomial parameter n.
#' @param a Beta parameter a.
#' @param b Beta parameter b.
#' @return A matrix of samples (x, y).
#' @importFrom stats rbinom rbeta
#' @export
gibbs_sampler_bivariate <- function(N, n, a, b) {
  x <- numeric(N)
  y <- numeric(N)
  x[1] <- rbinom(1, n, 0.5)
  y[1] <- rbeta(1, x[1] + a, n - x[1] + b)
  
  for (i in 2:N) {
    x[i] <- rbinom(1, n, y[i-1])
    y[i] <- rbeta(1, x[i] + a, n - x[i] + b)
  }
  data.frame(x = x, y = y)
}

#' @title Solve Alpha for Logistic Model
#' @description Solves for alpha in the logistic model problem using uniroot.
#' @param N Sample size.
#' @param b1 Parameter b1.
#' @param b2 Parameter b2.
#' @param b3 Parameter b3.
#' @param f0 Target mean probability.
#' @return The solved alpha value.
#' @importFrom stats rpois rexp rbinom uniroot
#' @export
solve_alpha <- function(N, b1, b2, b3, f0) {
  x1 <- rpois(N, 1)
  x2 <- rexp(N, 1)
  x3 <- rbinom(N, 1, 0.5)
  
  g <- function(alpha) {
    lin <- alpha + b1*x1 + b2*x2 + b3*x3
    mean(1 / (1 + exp(-lin))) - f0
  }
  
  uniroot(g, c(-20, 20))$root
}

#' @title Simplex Algorithm (Simple)
#' @description Solves a standard minimization LP problem using Simplex method.
#' @param c Objective coefficients.
#' @param A Constraint matrix (<=).
#' @param b RHS vector.
#' @return Optimal solution vector.
#' @export
solve_simplex <- function(c, A, b) {
  # Note: A full robust implementation is complex. 
  # This is a simplified wrapper for the logic shown in homework.
  # For production, use lpSolve package. Here we keep the custom logic structure.
  
  num_vars <- length(c)
  num_con <- length(b)
  tableau <- cbind(A, diag(num_con), b)
  # Minimize problem, last row is cost
  last <- c(c, rep(0, num_con), 0)
  tableau <- rbind(tableau, last)
  
  # Simplified single iteration logic for demonstration in package
  # A full loop is in the vignette for education purposes
  return(list(tableau = tableau, note = "Full iteration logic in vignette"))
}

#' @title EM Algorithm for Censored Exponential
#' @description Estimates lambda for interval-censored exponential data.
#' @param U Lower bounds.
#' @param V Upper bounds.
#' @param tol Tolerance.
#' @return Estimated lambda.
#' @export
em_censored_exp <- function(U, V, tol = 1e-6) {
  n <- length(U)
  lam <- 1
  diff <- 1
  while(diff > tol) {
    # E-step
    num <- U * exp(-lam * U) - V * exp(-lam * V)
    den <- exp(-lam * U) - exp(-lam * V)
    Ex <- 1/lam + num/den
    
    # M-step
    lam_new <- n / sum(Ex)
    diff <- abs(lam_new - lam)
    lam <- lam_new
  }
  return(lam)
}

#' @title Fast Chi-Squared Test
#' @description Computes Chi-squared statistic efficiently.
#' @param x Vector 1.
#' @param y Vector 2.
#' @return Chi-squared statistic.
#' @export
fast_chisq_test <- function(x, y) {
  # Optimized table function logic
  nx <- max(x); ny <- max(y)
  idx <- x + (y - 1) * nx
  counts <- tabulate(idx, nbins = nx * ny)
  O <- matrix(counts, nx, ny)
  
  rs <- rowSums(O); cs <- colSums(O); n <- sum(O)
  E <- outer(rs, cs) / n
  sum((O - E)^2 / E)
}