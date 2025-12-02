#include <Rcpp.h>
#include <algorithm> // Do obsługi quantile
using namespace Rcpp;

// [[Rcpp::export]]
List drawns_cpp(NumericVector R, bool sorted = false) {
  int n = R.size();
  
  // Tworzenie wektorów
  NumericVector d_t(n);
  NumericVector max_vec(n);
  IntegerVector max_vec_int(n);
  NumericVector Return_cumulative(n);
  
  // Wyznaczanie skumulowanych zwrotów
  Return_cumulative[0] = R[0];
  for (int i = 1; i < n; i++) {
    Return_cumulative[i] = Return_cumulative[i - 1] + R[i];
  }
  
  // Wyznaczanie drawdowns
  for (int i = 0; i < n; i++) {
    double max_val = Return_cumulative[0];
    int max_index = 0;
    for (int j = 0; j <= i; j++) {
      if (Return_cumulative[j] > max_val) {
        max_val = Return_cumulative[j];
        max_index = j + 1; // Indeksy w R zaczynają się od 1
      }
    }
    max_vec[i] = max_val;
    max_vec_int[i] = max_index;
    d_t[i] = max_vec[i] - Return_cumulative[i];
  }
  
  // Wyznaczanie relatywnych drawdowns
  NumericVector relative = exp(-d_t) - 1;
  
  // Sortowanie drawdowns
  if (sorted) {
    IntegerVector sort_indices = seq(0, n - 1);
    std::sort(sort_indices.begin(), sort_indices.end(), [&](int i, int j) {
      return d_t[i] > d_t[j];
    });
    
    NumericVector sorted_d_t(n);
    IntegerVector sorted_from(n);
    IntegerVector sorted_to(n);
    NumericVector sorted_relative(n);
    
    for (int i = 0; i < n; i++) {
      sorted_d_t[i] = d_t[sort_indices[i]];
      sorted_from[i] = max_vec_int[sort_indices[i]];
      sorted_to[i] = sort_indices[i] + 1; // Indeksy w R zaczynają się od 1
      sorted_relative[i] = relative[sort_indices[i]];
    }
    
    return List::create(
      Named("drawns") = sorted_d_t,
      Named("from") = sorted_from,
      Named("to") = sorted_to,
      Named("relative") = sorted_relative
    );
  } else {
    return List::create(
      Named("drawns") = d_t,
      Named("from") = max_vec_int,
      Named("to") = seq(1, n),
      Named("relative") = relative
    );
  }
}

// [[Rcpp::export]]
double beta_CDAR4_cpp(NumericVector R, NumericVector Rm, double p = 0.9) {
  // Wywołanie funkcji drawns_cpp
  List drawns_temp = drawns_cpp(Rm, false);
  
  NumericVector relative = drawns_temp["relative"];
  IntegerVector from = drawns_temp["from"];
  IntegerVector to = drawns_temp["to"];
  
  // Wyznaczenie kwantyla
  NumericVector sorted_relative = clone(relative).sort();
  int quantile_index = std::floor((1 - p) * sorted_relative.size());
  double q_quantile = sorted_relative[quantile_index];
  
  // Indeksy drawdowns poniżej lub równych kwantylowi
  std::vector<int> drawdowns_under_quantile_ind;
  for (int i = 0; i < relative.size(); i++) {
    if (relative[i] <= q_quantile) {
      drawdowns_under_quantile_ind.push_back(i);
    }
  }
  
  // Obliczanie sum_dd_R2
  double sum_dd_R2 = 0;
  for (int i : drawdowns_under_quantile_ind) {
    sum_dd_R2 += relative[i];
  }
  
  // Wyznaczanie cumsum(R)
  NumericVector cumsum_R(R.size());
  cumsum_R[0] = R[0];
  for (int i = 1; i < R.size(); i++) {
    cumsum_R[i] = cumsum_R[i - 1] + R[i];
  }
  
  // Obliczanie sum_dd_R
  double sum_dd_R = 0;
  for (int i : drawdowns_under_quantile_ind) {
    int start_idx = from[i] - 1; // Indeksy w R zaczynają się od 1
    int end_idx = to[i] - 1;     // Indeksy w R zaczynają się od 1
    double y_from = cumsum_R[start_idx];
    double y = cumsum_R[end_idx];
    sum_dd_R += exp(-(y_from - y)) - 1;
  }
  
  // Wynik końcowy
  return sum_dd_R / sum_dd_R2;
}

// [[Rcpp::export]]
double beta_ERod_cpp(NumericVector R, NumericVector Rm, double epsilon = 1e-06) {
  // Wywołanie funkcji drawns_cpp
  List drawns_temp = drawns_cpp(Rm, false);
  
  NumericVector drawns = drawns_temp["drawns"];
  IntegerVector from = drawns_temp["from"];
  IntegerVector to = drawns_temp["to"];
  
  // Indeksy drawdowns powyżej progu epsilon
  std::vector<int> drawdowns_under_quantile_ind;
  for (int i = 0; i < drawns.size(); i++) {
    if (drawns[i] >= epsilon) {
      drawdowns_under_quantile_ind.push_back(i);
    }
  }
  
  double sum_dd_R = 0;
  double sum_dd_R2 = 0;
  
  // Obliczenia sum dla wybranych indeksów
  for (int i : drawdowns_under_quantile_ind) {
    int start_idx = from[i];
    int end_idx = to[i];
    double cumul_R = 0;
    
    for (int j = start_idx; j < end_idx; j++) {
      cumul_R -= R[j]; // Ujemny zwrot
    }
    sum_dd_R += cumul_R;
  }
  
  // Suma drawdowns dla indeksów powyżej epsilon
  for (int i : drawdowns_under_quantile_ind) {
    sum_dd_R2 += drawns[i];
  }
  
  // Wynik końcowy
  return sum_dd_R / sum_dd_R2;
}