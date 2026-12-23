
#include <RcppEigen.h>

// [[Rcpp::depends(RcppEigen)]]

namespace {

constexpr int thin = Eigen::ComputeThinU | Eigen::ComputeThinV;
constexpr int full = Eigen::ComputeFullU | Eigen::ComputeFullV;

template <typename SVD>
Rcpp::List svd_result(const SVD& svd) {
  if(!svd.computeU()) {
    return Rcpp::List::create(
      Rcpp::Named("values") = svd.singularValues());
  }
  return Rcpp::List::create(
    Rcpp::Named("d") = svd.singularValues(),
    Rcpp::Named("u") = svd.matrixU(),
    Rcpp::Named("v") = svd.matrixV());
}

} // namespace

// [[Rcpp::export]]
Rcpp::List svd_J(
  const Eigen::Map<Eigen::MatrixXd> a,
  unsigned int type = 0) {

#if EIGEN_VERSION_AT_LEAST(5, 0, 0)
  if(type == 0) return svd_result(a.jacobiSvd<thin>());
  if(type == 1) return svd_result(a.jacobiSvd<full>());
#else
  if(type < 2) return svd_result(a.jacobiSvd(type == 0 ? thin : full));
#endif
  if(type == 2) return svd_result(a.jacobiSvd());
  Rcpp::stop("No valid type requested.");
}

// [[Rcpp::export]]
Rcpp::List svd_BDC(
  const Eigen::Map<Eigen::MatrixXd> a,
  unsigned int type = 0) {

#if EIGEN_VERSION_AT_LEAST(5, 0, 0)
  if(type == 0) return svd_result(a.bdcSvd<thin>());
  if(type == 1) return svd_result(a.bdcSvd<full>());
#else
  if(type < 2) return svd_result(a.bdcSvd(type == 0 ? thin : full));
#endif
  if(type == 2) return svd_result(a.bdcSvd());
  Rcpp::stop("No valid type requested.");
}
