#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;
using namespace arma;

//' 计算经验风险的Hessian近似矩阵 (Rcpp版)
//' @description 使用Armadillo加速计算 Rn = -Sigma + ||beta||^2 * I + 2 * beta * beta^T
//' @param Sigma_hat 样本协方差矩阵
//' @param beta 载荷向量
//' @export
// [[Rcpp::export]]
arma::mat calculate_Rn_cpp(arma::mat Sigma_hat, arma::vec beta) {
   int p = Sigma_hat.n_rows;
   double beta_norm2 = dot(beta, beta);
   arma::mat I = arma::eye(p, p);
   arma::mat Rn = -Sigma_hat + (beta_norm2 * I) + 2.0 * (beta * beta.t());
   return Rn;
 }