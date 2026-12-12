#include <Rcpp.h>
using namespace Rcpp;

// Standardized state occupation probabilities of the four-state model (disease-free, first disease,
// multimorbidity, death), averaged over participants. Transitions: 1 disease-free -> first disease,
// 2 disease-free -> death, 3 first disease -> multimorbidity, 4 first disease -> death, 5 multimorbidity -> death.
// risk: participant x 5 relative risks; increments: interval x 5 baseline hazard increments.
// Within each interval the hazards are constant and the transition probabilities are obtained by uniformization.
// [[Rcpp::export]]
NumericMatrix state_occupation(NumericMatrix risk, NumericMatrix increments) {
  const int n = risk.nrow(), k = increments.nrow();
  NumericMatrix out(k + 1, 4);
  out(0, 0) = 1;
  for (int i = 0; i < n; i++) {
    double p0 = 1, p1 = 0, p2 = 0;
    for (int t = 0; t < k; t++) {
      double h[5];
      for (int j = 0; j < 5; j++) h[j] = risk(i, j) * increments(t, j);
      double rate0 = h[0] + h[1], rate1 = h[2] + h[3], rate2 = h[4];
      double lambda = std::max(rate0, std::max(rate1, rate2));
      if (lambda > 0) {
        int sub = std::max(1, (int)std::ceil(lambda / 15));
        double lam = lambda / sub;
        for (int s = 0; s < sub; s++) {
          double w = std::exp(-lam), v0 = p0, v1 = p1, v2 = p2;
          double a0 = w * v0, a1 = w * v1, a2 = w * v2;
          for (int m = 1; m < 250; m++) {
            double u0 = v0 * (1 - rate0 / lambda);
            double u1 = v1 * (1 - rate1 / lambda) + v0 * h[0] / lambda;
            double u2 = v2 * (1 - rate2 / lambda) + v1 * h[2] / lambda;
            v0 = u0; v1 = u1; v2 = u2; w *= lam / m;
            a0 += w * v0; a1 += w * v1; a2 += w * v2;
            if (m > lam && w < 1e-14) break;
          }
          p0 = a0; p1 = a1; p2 = a2;
        }
      }
      out(t + 1, 0) += p0 / n; out(t + 1, 1) += p1 / n; out(t + 1, 2) += p2 / n;
      out(t + 1, 3) += (1 - p0 - p1 - p2) / n;
    }
  }
  return out;
}
