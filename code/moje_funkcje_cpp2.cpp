#include <Rcpp.h>
#include <algorithm>

using namespace Rcpp;

// [[Rcpp::export]]
List drawns(NumericVector R, bool geometric = false, std::string sorted = "absolute") {
  int n = R.size();
  NumericVector d_t(n), max_vec(n);
  IntegerVector max_vec_int(n);
  NumericVector Return_cumulative(n);
  
  if (geometric) {
    Return_cumulative[0] = R[0];
    for (int i = 1; i < n; i++) {
      Return_cumulative[i] = (1 + Return_cumulative[i - 1]) * (1 + R[i]) - 1;
    }
  } else {
    Return_cumulative = cumsum(R);
  }
  
  for (int i = 0; i < n; i++) {
    max_vec[i] = *std::max_element(Return_cumulative.begin(), Return_cumulative.begin() + i + 1);
    max_vec_int[i] = std::distance(Return_cumulative.begin(), std::max_element(Return_cumulative.begin(), Return_cumulative.begin() + i + 1));
    d_t[i] = max_vec[i] - Return_cumulative[i];
  }
  
  NumericVector relative = d_t / max_vec;
  
  IntegerVector indeks = seq(0, n - 1);
  if (sorted == "absolute") {
    indeks = sort_indexes(d_t, true);
  } else if (sorted == "relative") {
    indeks = sort_indexes(relative, true);
  }
  
  return List::create(
    _["drawns"] = d_t[indeks],
                     _["from"] = max_vec_int[indeks],
                                            _["to"] = indeks,
                                            _["relative"] = relative[indeks]
  );
}

// [[Rcpp::export]]
List maxDD(NumericVector R, bool geometric = false) {
  List wyniki = drawns(R, geometric, "absolute");
  double max_drawdown = as<NumericVector>(wyniki["drawns"])[0];
  return List::create(
    _["maxdrawdown"] = max_drawdown,
    _["relative"] = exp(-max_drawdown) - 1,
    _["from"] = as<IntegerVector>(wyniki["from"])[0],
                                                 _["to"] = as<IntegerVector>(wyniki["to"])[0]
  );
}

// [[Rcpp::export]]
double aveDD(NumericVector R, bool geometric = false) {
  List wyniki = drawns(R, geometric, "none");
  return mean(as<NumericVector>(wyniki["drawns"]));
}

// [[Rcpp::export]]
double CDaR(NumericVector R, bool geometric = false, double p = 0.2) {
  List drawns_temp = drawns(R, geometric, "none");
  NumericVector drawdowns = as<NumericVector>(drawns_temp["drawns"]);
  double q_quantile = Rcpp::quantile(drawdowns, p);
  NumericVector filtered = drawdowns[drawdowns >= q_quantile];
  if (p < 1) {
    return sum(filtered) / std::round(drawdowns.size() * (1 - p));
  } else {
    return sum(filtered);
  }
}

// [[Rcpp::export]]
double beta_CDAR(NumericVector R, NumericVector Rm, bool geometric = false, double p = 0.9) {
  List drawns_temp = drawns(Rm, false, "none");
  NumericVector drawdowns = as<NumericVector>(drawns_temp["drawns"]);
  double q_quantile = Rcpp::quantile(drawdowns, p);
  NumericVector filtered = drawdowns[drawdowns >= q_quantile];
  double sum_dd_R = 0;
  for (int i : filtered) {
    NumericVector temp_R = -R[Range(drawns_temp["from"][i] + 1, drawns_temp["to"][i])];
    double cumul_R = geometric ? prod(temp_R + 1) - 1 : sum(temp_R);
    sum_dd_R += cumul_R;
  }
  return sum_dd_R / sum(filtered);
}

// [[Rcpp::export]]
double beta_CDAR2(NumericVector R, NumericVector Rm, bool geometric = false, double p = 0.9) {
  List drawns_temp = drawns(Rm, false, "none");
  NumericVector drawdowns = as<NumericVector>(drawns_temp["drawns"]);
  double q_quantile = Rcpp::quantile(drawdowns, p);
  NumericVector filtered = drawdowns[drawdowns >= q_quantile];
  double sum_dd_R = 0;
  for (int i : filtered) {
    NumericVector temp_R = -R[Range(drawns_temp["from"][i] + 1, drawns_temp["to"][i])];
    double cumul_R = geometric ? prod(temp_R + 1) - 1 : sum(temp_R);
    sum_dd_R += exp(-cumul_R) - 1;
  }
  return sum_dd_R / sum(exp(-filtered) - 1);
}

