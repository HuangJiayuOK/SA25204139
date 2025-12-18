## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 7, 
  fig.height = 5
)
library(SA25204139)
library(microbenchmark)
library(ggplot2)
library(knitr)


## ----simulation_setup---------------------------------------------------------
set.seed(2025)
T <- 100
M <- 5
N_g <- rep(40, M)
r0_true <- 2
r_g <- 2

# Case 2  共享局部因子
sim_data <- generate_group_data(T, M, N_g, r0 = r0_true, r_g = r_g, case = 2)
Y_list <- sim_data$Y_list


## ----monte_carlo_sim----------------------------------------------------------
# 重复次数
n_reps <- 50 

results <- data.frame(
  APM = numeric(n_reps),
  CCD = numeric(n_reps),
  MCC = numeric(n_reps)
)

set.seed(2025)

# 开始模拟
for(i in 1:n_reps) {
  # 1.生成数据 (Case 2: Shared Local Factors)
  sim_data <- generate_group_data(T, M, N_g, r0 = r0_true, r_g = r_g, case = 2)
  Y_list <- sim_data$Y_list
  
  # 2. Run APM
  fit_apm <- APM_estimate(Y_list, r_max = 6)
  results$APM[i] <- fit_apm$r0
  
  # 3. 和 Competitors
  fit_cc <- CC_methods(Y_list, r_max = 6)
  results$CCD[i] <- fit_cc$r0_ccd
  results$MCC[i] <- fit_cc$r0_mcc
}

# 计算
summary_table <- data.frame(
  Method = c("APM (Ours)", "CCD", "MCC"),
  True_r0 = c(r0_true, r0_true, r0_true),
  Avg_Estimated_r0 = c(mean(results$APM), mean(results$CCD), mean(results$MCC)),
  Success_Rate = c(
    mean(results$APM == r0_true),
    mean(results$CCD == r0_true),
    mean(results$MCC == r0_true)
  ) * 100 # Convert to percentage
)

kable(summary_table, digits = 2, 
      caption = paste0("Simulation Results over ", n_reps, " Replications (Case 2)"))

## ----benchmark_setup----------------------------------------------------------
# Define a Pure R version of the aggregation step for benchmarking
compute_psi_R_naive <- function(K_list) {
  M <- length(K_list)
  T <- nrow(K_list[[1]])
  Psi <- matrix(0, T, T)
  for(m in 1:M) {
    K <- K_list[[m]]
    P <- K %*% solve(t(K) %*% K) %*% t(K)
    Psi <- Psi + P
  }
  Psi / M
}

K_bench <- lapply(1:50, function(i) matrix(rnorm(100 * 5), 100, 5))

## ----run_benchmark------------------------------------------------------------
# Note: APM_estimate calls apm_cpp_pure internally.
res_bench <- microbenchmark(
  Pure_R_Loop = compute_psi_R_naive(K_bench),
  Rcpp_Manual = SA25204139:::apm_cpp_pure(K_bench), 
  times = 20
)

print(res_bench)

## ----plot_benchmark-----------------------------------------------------------
bench_data <- summary(res_bench)
r_median <- bench_data$median[bench_data$expr == "Pure_R_Loop"]
cpp_median <- bench_data$median[bench_data$expr == "Rcpp_Manual"]

# 计算相对速度
ratio <- cpp_median / r_median

plot_df <- data.frame(
  Method = c("Pure R (BLAS)", "Pure Rcpp (Manual)"),
  Time_ms = c(r_median, cpp_median) / 1e6
)

ggplot(plot_df, aes(x = reorder(Method, -Time_ms), y = Time_ms, fill = Method)) +
  geom_bar(stat = "identity", width = 0.5) +
  scale_fill_manual(values = c("Pure R (BLAS)" = "#E69F00", "Pure Rcpp (Manual)" = "#56B4E9")) +
  labs(title = "Performance Analysis",
       subtitle = sprintf("Manual C++ is comparable to Optimized R (Ratio: %.2f)", ratio),
       y = "Median Time (milliseconds)",
       x = "Implementation") +
  theme_minimal() +
  geom_text(aes(label = sprintf("%.2f ms", Time_ms)), vjust = -0.5)


