#' @importFrom Rcpp sourceCpp
#' @importFrom stats qnorm coef
#' @useDynLib SA25204163, .registration = TRUE
NULL

#' 求解稀疏 PCA (第一步估计)
#'
#' @description 
#' 使用基于梯度的迭代算法求解非凸优化问题，得到初始的稀疏估计 beta_init。
#' 对应论文公式 (7) 和 Algorithm 2 的第1步。
#'
#' @param X 中心化后的数据矩阵 (n x p)
#' @param lambda 稀疏惩罚参数
#' @param max_iter 最大迭代次数
#' @param tol 收敛阈值
#' @return 返回估计的稀疏载荷向量 beta
#' @export
solve_sparse_pca <- function(X, lambda, max_iter = 1000, tol = 1e-4) {
  n <- nrow(X)
  p <- ncol(X)
  Sigma_hat <- t(X) %*% X / n
  
  # 初始化：使用经典的 PCA 结果作为热启动，或者随机初始化
  # 为了简化，这里使用经典 PCA 的第一主成分并缩放
  eig <- eigen(Sigma_hat)
  beta <- eig$vectors[,1] * sqrt(eig$values[1])
  
  # 简单的近端梯度下降 (Proximal Gradient Descent)
  # 目标函数: 1/4 ||Sigma - beta beta^T||_F^2 + lambda ||beta||_1
  # 梯度: (-Sigma + ||beta||^2 I) beta
  
  learning_rate <- 1e-3 # 学习率，实际中可能需要调整或使用回溯线搜索
  
  for (iter in 1:max_iter) {
    beta_old <- beta
    
    # 计算梯度
    # gradient = -Sigma %*% beta + sum(beta^2) * beta
    # 为了数值稳定性，分开写
    norm_sq <- sum(beta^2)
    grad <- - (Sigma_hat %*% beta) + norm_sq * beta
    
    # 梯度下降步骤
    z <- beta - learning_rate * grad
    
    # 软阈值操作 (Soft Thresholding) 处理 L1 惩罚
    threshold <- learning_rate * lambda
    beta <- sign(z) * pmax(abs(z) - threshold, 0)
    
    # 检查收敛
    if (sqrt(sum((beta - beta_old)^2)) < tol) {
      break
    }
  }
  
  return(as.vector(beta))
}

#' 运行 Nodewise Lasso (第二步：估计逆 Hessian)
#'
#' @description
#' 对输入矩阵的每一列运行 Lasso 回归，以估计精度矩阵（逆 Hessian）。
#' 对应论文 Algorithm 1。
#'
#' @param Rn 由 calculate_Rn_cpp 计算得到的矩阵
#' @param lambda_node Nodewise Lasso 的惩罚参数
#' @return 估计的逆 Hessian 矩阵 Theta
#' @importFrom glmnet glmnet coef.glmnet
#' @export
nodewise_lasso <- function(Rn, lambda_node = 0.1) {
  p <- ncol(Rn)
  Theta <- matrix(0, p, p)
  
  # 逐列进行 Lasso 回归
  for (j in 1:p) {
    # 响应变量是第 j 列
    y <- Rn[, j]
    # 自变量是除去第 j 列的其他列
    X_node <- Rn[, -j]
    
    # 运行 Lasso (使用 glmnet 加速)
    # 这里的 lambda 应该根据理论或交叉验证选择，这里为演示简化为固定值
    fit <- glmnet::glmnet(X_node, y, lambda = lambda_node, intercept = FALSE)
    coefs <- as.vector(coef(fit))[-1] # 去掉截距
    
    # 构建 gamma 向量 (j位置为-1，其余为系数)
    # 注意：glmnet 输出的系数对应的是去除第 j 列后的索引
    gamma <- rep(0, p)
    gamma[-j] <- -coefs
    gamma[j] <- 1
    
    # 估计噪声水平 tau^2
    # tau^2 = gamma^T * Rn * gamma + penalty (论文公式 Algorithm 1 step 2)
    # 简化计算：利用 KKT 条件，tau^2 近似为残差平方和
    tau2 <- as.numeric(t(gamma) %*% Rn %*% gamma + lambda_node * sum(abs(gamma[-j])))
    
    # 计算 Theta 的第 j 列
    if (tau2 > 1e-6) {
      Theta[, j] <- gamma / tau2
    }
  }
  return(Theta)
}

#' 去偏稀疏 PCA 主函数
#'
#' @description
#' 整合所有步骤：初始估计 -> 构造Rn -> Nodewise Lasso -> 去偏 -> 推断。
#' 返回去偏后的估计量、最大特征值估计以及置信区间。
#'
#' @param X 数据矩阵
#' @param lambda_pca PCA阶段的惩罚参数
#' @param lambda_node Nodewise阶段的惩罚参数
#' @return 一个列表，包含去偏估计 b_hat, 特征值 lambda_hat, 标准误 se, 置信区间 ci
#' @export
debiased_spca <- function(X, lambda_pca = NULL, lambda_node = NULL) {
  n <- nrow(X)
  p <- ncol(X)
  
  # 简单的参数默认值设置 (参考论文理论: sqrt(log p / n))
  if (is.null(lambda_pca)) lambda_pca <- sqrt(log(p)/n)
  if (is.null(lambda_node)) lambda_node <- sqrt(log(p)/n)
  
  # 1. 初始估计 (Sparse PCA)
  message("Step 1: Computing Initial Sparse PCA Estimator...")
  beta_init <- solve_sparse_pca(X, lambda_pca)
  
  # 2. 计算 Rn 矩阵 (使用 Rcpp 加速)
  Sigma_hat <- t(X) %*% X / n
  message("Step 2: Calculating Hessian Approximation Matrix...")
  Rn <- calculate_Rn_cpp(Sigma_hat, beta_init)
  
  # 3. Nodewise Lasso 估计 Theta
  message("Step 3: Running Nodewise Lasso...")
  Theta <- nodewise_lasso(Rn, lambda_node)
  
  # 4. 去偏 (De-biasing)
  # 论文公式 (14): b_hat = beta - Theta^T ( ||beta||^2 beta - Sigma beta )
  # 括号里的项其实就是 PCA 目标函数的梯度部分 (不含罚项)
  beta_norm2 <- sum(beta_init^2)
  gradient_part <- beta_norm2 * beta_init - Sigma_hat %*% beta_init
  
  correction <- t(Theta) %*% gradient_part
  b_hat <- beta_init - correction
  
  # 5. 特征值估计
  # 论文公式 (15)
  lambda_hat <- beta_norm2 - 2 * t(beta_init) %*% t(Theta) %*% gradient_part
  
  # 6. 渐近方差估计 (用于置信区间)
  # 论文公式 (20): sigma_j^2 = 1/n * sum( (Theta_j^T X_i X_i^T beta)^2 ) - ...
  # 这是一个逐元素的方差估计
  sigma_sq_vec <- numeric(p)
  term2 <- (t(Theta) %*% Sigma_hat %*% beta_init)^2 # 这是一个向量
  
  # 为了计算第一项，我们需要循环或者巧妙的矩阵运算
  # sum_i (Theta_j^T X_i X_i^T beta)^2 = sum_i ( (Theta[,j]^T X[i,]) * (X[i,]^T beta) )^2
  # 令 u = X %*% beta (n x 1)
  # 令 V = X %*% Theta (n x p)
  # 这里的第 i 行第 j 列元素就是 Theta_j^T X_i
  u <- X %*% beta_init
  V <- X %*% Theta
  
  # 逐列计算平方和
  for(j in 1:p) {
    term1 <- mean( (V[,j] * u)^2 ) * n # 论文公式里是 sum，这里保持量级一致性
    # 注意论文公式 (20) 是 1/n sum ... 所以上面的 mean 不需要乘 n?
    # 让我们仔细看公式 (20)。 sigma_j^2 = 1/n sum (...) - (...)^2
    # 这里的 sigma_j 是渐近方差，最后构造区间时用 sigma_j / sqrt(n)
    
    sigma_sq_vec[j] <- mean((V[,j] * u)^2) - (t(Theta[,j]) %*% Sigma_hat %*% beta_init)^2
  }
  
  se <- sqrt(pmax(sigma_sq_vec, 0)) # 防止数值误差导致负数
  
  # 95% 置信区间
  z_score <- qnorm(0.975)
  ci_lower <- b_hat - z_score * se / sqrt(n)
  ci_upper <- b_hat + z_score * se / sqrt(n)
  
  return(list(
    beta_init = beta_init,
    b_hat = as.vector(b_hat),
    lambda_hat = as.numeric(lambda_hat),
    se = se,
    ci_lower = as.vector(ci_lower),
    ci_upper = as.vector(ci_upper)
  ))
}