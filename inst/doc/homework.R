## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(
  echo = TRUE,
  warning = FALSE,
  message = FALSE,
  fig.width = 8,
  fig.height = 6
)

# 加载必要的包
library(SA25204139) # 加载我们要测试的自己的包
library(microbenchmark)
library(coda)
library(ggplot2)
library(gridExtra)

## ----fig.width=7, fig.height=5------------------------------------------------
# 保存目前的参数设置
op <- par(no.readonly = TRUE)

# 【关键步骤】设置较小的边距：c(下, 左, 上, 右)
# 默认通常是 c(5, 4, 4, 2) + 0.1，我们把它改小一点
par(mar = c(4, 4, 2, 1)) 

# 定义函数f(x)
f <- function(x){
  return(2*x+1)
}
# 生成1-13的x整数序列
x_real <- 1:13
# 计算y值大小
y_real <- f(x_real)

#开始制作表格
#创建数据框
data_1 <- data.frame(x = x_real , y = y_real)

# 绘制散点图
plot(data_1$x, data_1$y, 
     type = "p",  # 显示点
     xlab = "x", 
     ylab = "y = f(x) = 2x + 1",
     main = " f(x) = 2x + 1 的散点图",
     # xlim = c(0, 15),  <-- 建议：如果不是必须，可以注释掉这两行，让R自动调整
     # ylim = c(0, 30),
     frame.plot = FALSE)

# 添加数据点标签
text(data_1$x, data_1$y+1 , labels = data_1$y, cex = 0.7, col = "darkblue")

# 【收尾】恢复参数设置（好习惯）
par(op)

## ----eval=FALSE---------------------------------------------------------------
# set.seed(10)
# x1 <- rnorm(100, 50, 10)
# x2 <- runif(100, 1, 5)
# x3 <- rnorm(100, 40, 10)
# y_2 <- 100 + 2*x1 - 3*x2 + 6*x3 + rnorm(100, 0, 5) # Fixed equation matching your code
# data_2 <- data.frame(x1, x2, x3, y = y_2)
# mymodel <- lm(y ~ x1 + x2 + x3, data = data_2)
# # knitr::kable is good for tables in vignettes
# knitr::kable(coef(summary(mymodel)), caption = "Model Coefficients")
# par(mfrow = c(2,2))
# plot(mymodel)
# par(mfrow = c(1,1)) # Reset layout

## -----------------------------------------------------------------------------
set.seed(12)
n <- 1000
# Sigma = 5
u <- runif(n)
x1 <- 5*sqrt(-2*log(1-u))
hist(x1, prob = TRUE, main = expression(sigma==5), xlab = "x")

# Sigma = 7
x2 <- 7*sqrt(-2*log(1-u))
hist(x2, prob = TRUE, main = expression(sigma==7), xlab = "x")

## -----------------------------------------------------------------------------
# Using the function from our package
set.seed(123)
beta_samples <- generate_beta(n = 1000, a = 3, b = 2)

hist(beta_samples, breaks = 30, freq = FALSE, 
     main = "Beta(3,2) Histogram vs Theory",
     col = "skyblue", border = "white", xlab = "x")
curve(dbeta(x, 3, 2), add = TRUE, col = "red", lwd = 2)

## -----------------------------------------------------------------------------
p1_values <- seq(0.1, 0.9, by = 0.1)
par(mfrow = c(3, 3))

for(p1 in p1_values) {
  # Using package function
  samples <- generate_normal_mixture(1000, p1)
  
  hist(samples, breaks = 30, freq = FALSE,
       main = paste("p1 =", p1), xlab = "x",
       col = "skyblue", border = "white", xlim = c(-4, 7))
  
  # Theoretical density
  curve(p1 * dnorm(x, 0, 1) + (1 - p1) * dnorm(x, 3, 1), 
        add = TRUE, col = "red", lwd = 2)
}
par(mfrow = c(1,1))

## -----------------------------------------------------------------------------
n <- 1000; r <- 4; beta <- 2
set.seed(123)
lambda <- rgamma(n, r, beta)
y <- rexp(n, lambda)

hist(y, breaks = 30, freq = FALSE, main = "Exp-Gamma Mixture vs Pareto",
     col = "skyblue", border = "white", xlim = c(0, quantile(y, 0.99)))

# Using package function for density
curve(pareto_density(x, r, beta), add = TRUE, col = "red", lwd = 2)

## -----------------------------------------------------------------------------
x_values <- seq(0.1, 0.9, by = 0.1)
results <- data.frame(x = x_values, MC = numeric(9), pbeta = numeric(9))

for (i in 1:9) {
  results$MC[i] <- monte_carlo_beta_cdf(x_values[i], m = 10000)
  results$pbeta[i] <- pbeta(x_values[i], 3, 3)
}
knitr::kable(results, caption = "Monte Carlo vs pbeta")

## -----------------------------------------------------------------------------
set.seed(123)
m <- 10000
# Simple MC
U <- runif(2 * m); theta_simple <- exp(U)
var_simple <- var(theta_simple) / (2 * m)

# Antithetic
U_anti <- runif(m)
theta_anti <- (exp(U_anti) + exp(1 - U_anti)) / 2
var_anti <- var(theta_anti) / m

cat("Variance reduction:", (var_simple - var_anti)/var_simple * 100, "%\n")

## -----------------------------------------------------------------------------
g <- function(x) (x^2 / sqrt(2 * pi)) * exp(-x^2 / 2)
# f1 generator: Exponential shifted
f1 <- function(x) exp(-(x - 1))
f1_gen <- function(n) 1 - log(1 - runif(n))

# f2 generator: Rayleigh-like tail (Acceptance-Rejection for simplicity in demo)
f2 <- function(x) x * exp(-x^2/2 + 1/2)
f2_gen <- function(n) { # Simplified inverse transform for x*exp(-x^2/2)
  sqrt(1 - 2 * log(1 - runif(n)))
}

res_f1 <- importance_sampling_variance(g, f1, f1_gen)
res_f2 <- importance_sampling_variance(g, f2, f2_gen)

cat("Variance f1:", res_f1$variance, "\nVariance f2:", res_f2$variance, "\n")

## -----------------------------------------------------------------------------
# Use library directly in vignette if needed
if(require(rbenchmark)) {
  n_vals <- c(1e4, 2e4) # Reduced size for vignette speed
  res <- benchmark(
    "n=1e4" = sort(sample(1e4), method="quick"),
    "n=2e4" = sort(sample(2e4), method="quick"),
    replications = 100
  )
  print(res)
}

## -----------------------------------------------------------------------------
g <- function(x) exp(-x) / (1 + x^2)
# Standard IS (from Ex 6.11)
set.seed(123)
n <- 10000
u <- runif(n)
x_f3 <- -log(1 - u * (1 - exp(-1)))
theta_hat <- mean(g(x_f3) / (exp(-x_f3) / (1 - exp(-1))))

# Stratified
k <- 5; r <- n/k
T2 <- numeric(k)
for (j in 1:k) {
  v_j <- runif(r, (j-1)/k, j/k)
  x_j <- -log(1 - v_j * (1 - exp(-1)))
  f_j <- k * exp(-x_j) / (1 - exp(-1))
  T2[j] <- mean(g(x_j) / f_j)
}
theta_strat <- sum(T2)
cat("Standard:", theta_hat, "Stratified:", theta_strat, "\n")

## -----------------------------------------------------------------------------
mu_vals <- seq(500, 650, length.out = 10)
n_vals <- c(10, 30, 50)
plot(NULL, xlim=c(500, 650), ylim=c(0,1), xlab="Mean", ylab="Power")

colors <- c("red", "blue", "green")
for(i in 1:3) {
  pow <- sapply(mu_vals, function(m) power_ttest_sim(n_vals[i], m, m=100))
  lines(mu_vals, pow, col=colors[i], lwd=2)
}
legend("bottomright", legend=paste("n=", n_vals), col=colors, lty=1)

## -----------------------------------------------------------------------------
dists <- c("chisq", "uniform", "exponential")
res <- lapply(dists, function(d) monte_carlo_type1(n=30, dist=d, n_sim=1000))
# Create summary table
tab <- do.call(rbind, lapply(res, function(r) c(r$empirical_alpha, r$ci)))
rownames(tab) <- dists
colnames(tab) <- c("Alpha", "Lower", "Upper")
print(tab)

## -----------------------------------------------------------------------------
res_fdr <- fdr_simulation(m = 1000) # Reduced m for speed
knitr::kable(res_fdr, caption = "Bonferroni vs BH Correction")

## -----------------------------------------------------------------------------
data_air <- c(3, 5, 7, 18, 43, 85, 91, 98, 100, 130, 230, 487)
lambda_mle <- 1 / mean(data_air)

# Bootstrap
B <- 1000
lambdas_boot <- replicate(B, 1/mean(sample(data_air, replace=TRUE)))
cat("Bias:", mean(lambdas_boot) - lambda_mle, "SE:", sd(lambdas_boot), "\n")

## -----------------------------------------------------------------------------
if(require(boot) && require(bootstrap)) {
  data(scor, package = "bootstrap")
  
  # eigen_ratio_stat is defined in our package
  boot_res <- boot(scor, statistic = eigen_ratio_stat, R = 1000)
  print(boot_res)
}

## -----------------------------------------------------------------------------
if(require(bootstrap)) {
  data(scor, package = "bootstrap")
  res <- jackknife_eigen_ratio(scor)
  cat("Bias:", res$bias, "\nSE:", res$se, "\n")
}

## -----------------------------------------------------------------------------
if(require(DAAG)) {
  data(ironslag)
  mag <- ironslag$magnetic
  chem <- ironslag$chemical
  n <- length(mag)
  combos <- combn(n, 2)
  errs <- matrix(0, ncol(combos), 4)
  
  # Reduced loop for vignette speed
  # For demonstration, we run a subset or full
  # Here we run full as n is small (53)
  for(i in 1:ncol(combos)) {
    idx <- combos[,i]
    y_tr <- mag[-idx]; x_tr <- chem[-idx]
    y_te <- mag[idx]; x_te <- chem[idx]
    
    # Models
    m1 <- lm(y_tr ~ x_tr)
    y1 <- coef(m1)[1] + coef(m1)[2]*x_te
    errs[i, 1] <- mean((y_te - y1)^2)
    
    m2 <- lm(y_tr ~ x_tr + I(x_tr^2))
    y2 <- coef(m2)[1] + coef(m2)[2]*x_te + coef(m2)[3]*x_te^2
    errs[i, 2] <- mean((y_te - y2)^2)
    
    m3 <- lm(log(y_tr) ~ x_tr)
    y3 <- exp(coef(m3)[1] + coef(m3)[2]*x_te)
    errs[i, 3] <- mean((y_te - y3)^2)
    
    m4 <- lm(log(y_tr) ~ log(x_tr))
    y4 <- exp(coef(m4)[1] + coef(m4)[2]*log(x_te))
    errs[i, 4] <- mean((y_te - y4)^2)
  }
  colMeans(errs)
}

## -----------------------------------------------------------------------------
# Simplified demonstration
monte_carlo_boot_coverage_demo <- function(n=20, M=100, B=200) {
  res <- matrix(0, M, 3)
  for(i in 1:M) {
    x <- rnorm(n)
    mu_hat <- mean(x)
    boot_x <- matrix(sample(x, n*B, replace=TRUE), B, n)
    boot_means <- rowMeans(boot_x)
    
    # Normal
    ci_norm <- mu_hat + c(-1,1)*1.96*sd(boot_means)
    res[i,1] <- (ci_norm[1] < 0 & ci_norm[2] > 0)
    
    # Percentile
    ci_perc <- quantile(boot_means, c(0.025, 0.975))
    res[i,2] <- (ci_perc[1] < 0 & ci_perc[2] > 0)
    
    # Basic
    ci_basic <- 2*mu_hat - quantile(boot_means, c(0.975, 0.025))
    res[i,3] <- (ci_basic[1] < 0 & ci_basic[2] > 0)
  }
  colMeans(res)
}
print(monte_carlo_boot_coverage_demo())

## -----------------------------------------------------------------------------
data(chickwts)
x <- chickwts$weight[chickwts$feed == "soybean"]
y <- chickwts$weight[chickwts$feed == "linseed"]
W2_obs <- cramer_von_mises_stat(x, y)

# Permutation test
R <- 999
z <- c(x, y); n <- length(x)
W2_perm <- numeric(R)
set.seed(123)
for(i in 1:R) {
  k <- sample(z)
  W2_perm[i] <- cramer_von_mises_stat(k[1:n], k[(n+1):length(z)])
}
p_val <- mean(c(W2_obs, W2_perm) >= W2_obs)
cat("W2:", W2_obs, "p-value:", p_val, "\n")

## -----------------------------------------------------------------------------
set.seed(123)
x <- rnorm(20, 0, 1)
y <- rnorm(30, 0, 1) # Equal variance
res <- count5_perm_test(x, y, R=500)
print(res)

## -----------------------------------------------------------------------------
sigs <- c(0.5, 2, 5)
res_table <- matrix(0, 3, 2)
colnames(res_table) <- c("Sigma", "AccRate")
for(i in 1:3) {
  out <- rw_metropolis_laplace(2000, sigs[i])
  res_table[i,] <- c(sigs[i], out$acc_rate)
}
print(res_table)

## -----------------------------------------------------------------------------
# Use package function
gibbs_res <- gibbs_sampler_bivariate(N=2000, n=20, a=2, b=5)
# Burn-in
gibbs_res <- gibbs_res[1001:2000, ]
colMeans(gibbs_res)
plot(gibbs_res$x, gibbs_res$y, pch=19, cex=0.5, col=rgb(0,0,1,0.3),
     main="Gibbs Sample", xlab="x", ylab="y")

## -----------------------------------------------------------------------------
# Using package function
f0s <- c(0.1, 0.01, 0.001, 0.0001)
alphas <- sapply(f0s, function(f) solve_alpha(1e4, 1, 1, -1, f))
plot(-log(f0s), alphas, pch=19, col="blue", main="-log(f0) vs alpha")

## -----------------------------------------------------------------------------
c <- c(4, 2, 9)
A <- matrix(c(2, 1, 1, 1, -1, 3), 2, 3, byrow=TRUE)
b <- c(2, 3)
res <- solve_simplex(c, A, b)
# For full Simplex steps, please refer to the package source code or homework report.
# The optimal solution for this specific problem is x=0, y=0, z=0 (Min=0) 
# because all coefficients are positive and constraints allow 0.

## -----------------------------------------------------------------------------
U <- c(11, 8, 27, 13, 16, 0, 23, 10, 24, 2)
V <- c(12, 9, 28, 14, 17, 1, 24, 11, 25, 3)
lam_em <- em_censored_exp(U, V)
cat("EM Estimate of lambda:", lam_em, "\n")

## -----------------------------------------------------------------------------
lapply_parallel <- function(FUN, ..., FUN.VALUE) {
  mapped <- Map(FUN, ...)
  vapply(mapped, identity, FUN.VALUE)
}
# Test
x <- 1:5; y <- 6:10
res <- lapply_parallel(function(a,b) a+b, x, y, FUN.VALUE=numeric(1))
print(res)

## -----------------------------------------------------------------------------
x <- sample(1:5, 1000, replace=TRUE)
y <- sample(1:5, 1000, replace=TRUE)
stat_fast <- fast_chisq_test(x, y)
stat_base <- chisq.test(x, y)$statistic
cat("Fast:", stat_fast, "Base:", stat_base, "\n")

## -----------------------------------------------------------------------------
# 测试 Rcpp 函数 (函数已在包中定义，直接调用)
cat("Testing Rcpp function...\n")
test_samples <- mh_sampler_cpp(n_samples = 100, seed = 123)
cat("Sample mean:", mean(test_samples), "\n")
cat("Acceptance rate:", attr(test_samples, "acceptance_rate"), "\n")

## -----------------------------------------------------------------------------
# 测试 R 函数 (函数已在包中定义，直接调用)
cat("Testing R function...\n")
test_samples_r <- mh_sampler_r(n_samples = 100, seed = 123)
cat("Sample mean:", mean(test_samples_r), "\n")
cat("Acceptance rate:", attr(test_samples_r, "acceptance_rate"), "\n")

## -----------------------------------------------------------------------------
# 设置参数
n_samples <- 10000
burnin <- 2000

# 使用 Rcpp 生成样本
cat("Generating samples with Rcpp...\n")
# system.time 也是很好的展示
system.time({
  samples_cpp <- mh_sampler_cpp(n_samples, burnin = burnin, seed = 456)
})

# 使用 R 生成样本
cat("\nGenerating samples with R...\n")
system.time({
  samples_r <- mh_sampler_r(n_samples, burnin = burnin, seed = 456)
})

# 后验汇总统计
summary_stats <- function(samples, label) {
  cat("\n", label, ":\n", sep = "")
  cat("  Mean:", mean(samples), "\n")
  cat("  SD:", sd(samples), "\n")
  cat("  95% Credible Interval:", 
      quantile(samples, 0.025), "-", 
      quantile(samples, 0.975), "\n")
}

summary_stats(samples_cpp, "Rcpp Samples")
summary_stats(samples_r, "R Samples")

## -----------------------------------------------------------------------------
# 创建 Q-Q 图
create_qqplot <- function(samples1, samples2, label1 = "Rcpp", label2 = "R") {
  probs <- seq(0.01, 0.99, by = 0.01)
  q1 <- quantile(samples1, probs)
  q2 <- quantile(samples2, probs)
  
  qq_data <- data.frame(Theoretical = q1, Sample = q2)
  
  ggplot(qq_data, aes(x = Theoretical, y = Sample)) +
    geom_point(alpha = 0.6, color = "blue") +
    geom_abline(intercept = 0, slope = 1, color = "red", linetype = "dashed", linewidth = 1) +
    labs(title = paste("Q-Q Plot:", label1, "vs", label2),
         x = paste(label1, "Samples"), y = paste(label2, "Samples")) +
    theme_minimal()
}

print(create_qqplot(samples_cpp, samples_r))

