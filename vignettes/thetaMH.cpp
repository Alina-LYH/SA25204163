#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
NumericVector M_Cpp(int n, double sigma, double theta0, IntegerVector y) {
  NumericVector out(n);
  double theta = theta0;
  int y1 = y[0], y2 = y[1], y3 = y[2], y4 = y[3];
  for (int i = 0; i < n; i++) {
    double prop = theta + R::rnorm(0.0, sigma);
    if (prop <= 0.0 || prop >= 1.0) {
      out[i] = theta;
    } else {
      double p1_cur = 0.5 + theta / 4.0;
      double p2_cur = (1.0 - theta) / 4.0;
      double p3_cur = (1.0 - theta) / 4.0;
      double p4_cur = theta / 4.0;
      double lp_cur = y1 * std::log(p1_cur) + y2 * std::log(p2_cur) + y3 * std::log(p3_cur) + y4 * std::log(p4_cur);
      double p1_prop = 0.5 + prop / 4.0;
      double p2_prop = (1.0 - prop) / 4.0;
      double p3_prop = (1.0 - prop) / 4.0;
      double p4_prop = prop / 4.0;
      double lp_prop = y1 * std::log(p1_prop) + y2 * std::log(p2_prop) + y3 * std::log(p3_prop) + y4 * std::log(p4_prop);
      double log_alpha = lp_prop - lp_cur;
      if (std::log(R::runif(0.0, 1.0)) < log_alpha) {
        theta = prop;
      }
      out[i] = theta;
    }
  }
  return out;
}
