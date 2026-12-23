// Joinpoint model with normal errors and a known correlation structure.
//
// The sum runs over every admissible placement of 0 to kmax joinpoints. The
// coefficients of each placement have independent normal priors and are
// integrated out: with the design X scaled by the prior standard deviations
// and whitened, y ~ N(0, s^2 I + X X'), whose density needs only the
// eigenvalues of X'X and the projections of y on its eigenvectors. Only the
// residual scale s is sampled; it is fixed at 1 for known standard errors.
functions {
  // Log density of y, times the prior probability, for every placement.
  vector log_weights(real s2, int N, int P, matrix eigval, matrix proj2,
                     vector rest, vector log_prior) {
    matrix[rows(eigval), P] v = eigval + s2;
    return log_prior - 0.5 * (N - P) * log(s2)
           - 0.5 * (log(v) + proj2 ./ v) * rep_vector(1, P) - 0.5 * rest / s2;
  }
}
data {
  int<lower=1> N;                      // observations
  int<lower=1> M;                      // placements
  int<lower=1> P;                      // most coefficients, kmax + 2
  int<lower=0> kmax;
  int<lower=1> C;                      // candidate positions
  matrix[M, P] eigval;                 // eigenvalues (0 where unused)
  matrix[M, P] proj2;                  // squared projections (0 where unused)
  vector[M] rest;                      // sum of squares outside the design
  vector[M] log_prior;                 // log prior probability
  array[M] int<lower=0> k;             // joinpoints of each placement
  array[M, max(kmax, 1)] int<lower=0> at; // candidate of each joinpoint, or 0
  int<lower=0, upper=1> known_scale;
  real<lower=0> prior_sigma;
}
parameters {
  array[1 - known_scale] real<lower=0> sigma;
}
model {
  if (!known_scale) sigma[1] ~ student_t(3, 0, prior_sigma);
  target += log_sum_exp(log_weights(known_scale ? 1.0 : square(sigma[1]), N, P,
                                   eigval, proj2, rest, log_prior));
}
generated quantities {
  // Posterior probabilities given the parameters, and one sampled placement.
  vector[kmax + 1] p_number = rep_vector(0, kmax + 1);
  vector[C] p_at = rep_vector(0, C);
  int placement;
  {
    vector[M] w = softmax(log_weights(known_scale ? 1.0 : square(sigma[1]), N, P,
                                    eigval, proj2, rest, log_prior));
    for (m in 1:M) {
      p_number[k[m] + 1] += w[m];
      for (j in 1:k[m]) p_at[at[m, j]] += w[m];
    }
    placement = categorical_rng(w);
  }
}
