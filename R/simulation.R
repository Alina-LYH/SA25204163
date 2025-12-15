#' 生成 Spike Covariance 模型数据
#'
#' @description 
#' 根据论文中的 Model 1 生成仿真数据。
#' Sigma = I + omega * v * v^T
#'
#' @param n 样本量
#' @param p 维度
#' @param omega 信号强度 (eigenvalue gap)
#' @param sparsity v 的稀疏度
#' @return 一个列表，包含数据矩阵 X 和真实载荷 v
#' @importFrom MASS mvrnorm
#' @export
generate_spike_model <- function(n, p, omega = 5, sparsity = 5) {
  # 构造真实的主成分 v
  v <- rep(0, p)
  v[1:sparsity] <- 1/sqrt(sparsity) # 归一化
  
  # 构造协方差矩阵 Sigma
  Sigma <- diag(1, p) + omega * (v %*% t(v))
  
  # 生成正态分布数据
  X <- MASS::mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
  
  return(list(X = X, true_beta = v * sqrt(1 + omega))) # 论文中 beta0 = sqrt(lambda_max) * u1
}