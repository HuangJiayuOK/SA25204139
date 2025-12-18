#' @title Estimate Global Factors using CCA Methods (CCD and MCC)
#' @description Implements the Canonical Correlation Difference (CCD) and Modified Canonical Correlation (MCC) methods for comparison.
#' These methods are based on pairwise canonical correlations between groups.
#' @param Y_list A list of data matrices (T x N_g), one for each group.
#' @param r_max Maximum number of factors to consider.
#' @param threshold_mcc Threshold for MCC method (default 0.5).
#' @return A list containing estimated r0 for CCD and MCC.
#' @importFrom stats prcomp cancor
#' @export
CC_methods <- function(Y_list, r_max = 8, threshold_mcc = 0.5) {
  M <- length(Y_list)
  T <- nrow(Y_list[[1]])
  
  # 1. 提取各组的因子 (使用 PCA)
  # K_hat_m: T x r_max
  K_list <- lapply(Y_list, function(Y) {
    # 提取前 r_max 个主成分
    pc <- prcomp(Y, center = TRUE, scale. = TRUE)
    # 如果数据秩不足 r_max，就取所有的
    n_pc <- min(ncol(pc$x), r_max)
    pc$x[, 1:n_pc, drop = FALSE]
  })
  
  # 2. 计算所有组对之间的典型相关系数 (Canonical Correlations)
  # 需要存储前 r_max 个典型相关系数
  # canonical_corrs 矩阵: r_max 行 x (M*(M-1)/2) 列
  canon_corrs_list <- list()
  
  for(i in 1:(M-1)) {
    for(j in (i+1):M) {
      # 使用 R 内置的 cancor，非常稳健
      cc <- cancor(K_list[[i]], K_list[[j]])
      
      # cc$cor 是典型相关系数向量
      corrs <- cc$cor
      
      # 补齐长度到 r_max (如果不足，补0)
      if(length(corrs) < r_max) {
        corrs <- c(corrs, rep(0, r_max - length(corrs)))
      } else {
        corrs <- corrs[1:r_max]
      }
      
      canon_corrs_list[[length(canon_corrs_list) + 1]] <- corrs
    }
  }
  
  # 将列表转换为矩阵并计算平均值
  canon_corrs_mat <- do.call(cbind, canon_corrs_list)
  avg_rho <- rowMeans(canon_corrs_mat) # 得到平均典型相关系数向量
  
  # --- 方法 1: CCD (Canonical Correlation Difference) ---
  # 寻找相邻相关系数下降最大的位置
  # diff[i] = rho_i - rho_{i+1}
  rho_diff <- -diff(c(avg_rho, 0)) # 添加0为了计算最后一个
  r0_ccd <- which.max(rho_diff)
  
  # --- 方法 2: MCC (Modified Canonical Correlation) ---
  # 统计有多少个平均相关系数超过了阈值
  # 这里使用简化的阈值逻辑
  # 对于对比实验，0.5 通常是一个合理的默认值
  r0_mcc <- sum(avg_rho > threshold_mcc)
  
  return(list(
    r0_ccd = r0_ccd,
    r0_mcc = r0_mcc,
    avg_rho = avg_rho # 返回平均相关系数以便调试
  ))
}