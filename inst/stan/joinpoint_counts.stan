// Joinpoint model for counts: Poisson, negative binomial and binomial.
//
// The sum runs over every admissible placement of 0 to kmax joinpoints. The
// coefficients of placement m are mode_m + L_m z, with a standard normal
// vector z common to all placements. The log determinant of L_m is part of
// `constant`, so the posterior is exact for any mode_m and L_m; close to the
// posterior mode and scale of each placement they make z nearly standard
// normal, whatever the placement. Elements of z that a placement does not
// use have a standard normal density, which integrates to one.
functions {
  // Log density of y and z, times the prior probability, for every
  // placement; the terms that do not depend on the placement are left out.
  vector log_weights(vector z, array[] real cv, int N, int M, int P,
                     int family, vector y, vector trials, vector eta0,
                     matrix A, vector u, matrix V, vector y_eta0, matrix y_A,
                     matrix unused, vector constant) {
    vector[M] lp = constant + y_eta0 + y_A * z - 0.5 * unused * square(z)
                   - 0.5 * (rep_row_vector(1, P)
                            * to_matrix(square(u + V * z), P, M))';
    matrix[N, M] eta = to_matrix(eta0 + A * z, N, M);
    if (family == 1) {
      lp -= (rep_row_vector(1, N) * exp(eta))';
    } else if (family == 3) {
      lp -= (trials' * log1p_exp(eta))';
    } else {
      // Variance mu + (cv mu)^2; log1p keeps it accurate as cv goes to 0.
      real c2 = square(cv[1]);
      lp -= ((y + inv(c2))' * log1p(c2 * exp(eta)))';
    }
    return lp;
  }
}
data {
  int<lower=1> N;
  int<lower=1> M;
  int<lower=1> P;
  int<lower=0> kmax;
  int<lower=1> C;
  int<lower=1, upper=3> family;        // 1 Poisson, 2 negative binomial, 3 binomial
  vector<lower=0>[N] y;
  vector<lower=0>[N] trials;           // binomial totals
  vector[N * M] eta0;                 // linear predictor at the mode
  matrix[N * M, P] A;                  // its derivative by z
  vector[P * M] u;                     // standardized prior residuals u + V z
  matrix[P * M, P] V;
  vector[M] y_eta0;                    // sum of y times the linear predictor:
  matrix[M, P] y_A;                    // y_eta0 + y_A z
  matrix[M, P] unused;                 // 1 for coefficients a placement lacks
  vector[M] constant;                  // log prior probability and log |L|
  array[M] int<lower=0> k;
  array[M, max(kmax, 1)] int<lower=0> at;
  real<lower=0> prior_cv;
}
parameters {
  vector[P] z;
  array[family == 2] real<lower=0> cv;          // coefficient of variation beyond Poisson
}
model {
  if (family == 2) {
    real phi = inv_square(cv[1]);
    cv[1] ~ student_t(3, 0, prior_cv);
    // sum of lgamma(y + phi) - lgamma(phi) - y log(phi)
    if (phi < 1000) {
      target += lgamma(y + phi) - lgamma(phi) - y * log(phi);
    } else {
      target += (phi + y - 0.5) .* log1p(y / phi) - y
                + (inv(y + phi) - inv(phi)) / 12;
    }
  }
  target += log_sum_exp(log_weights(z, cv, N, M, P, family, y, trials, eta0,
                                   A, u, V, y_eta0, y_A, unused, constant));
}
generated quantities {
  // Posterior probabilities given the parameters, and one sampled placement.
  vector[kmax + 1] p_number = rep_vector(0, kmax + 1);
  vector[C] p_at = rep_vector(0, C);
  int placement;
  {
    vector[M] w = softmax(log_weights(z, cv, N, M, P, family, y, trials, eta0,
                                   A, u, V, y_eta0, y_A, unused, constant));
    for (m in 1:M) {
      p_number[k[m] + 1] += w[m];
      for (j in 1:k[m]) p_at[at[m, j]] += w[m];
    }
    placement = categorical_rng(w);
  }
}
