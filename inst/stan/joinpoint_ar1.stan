// Joinpoint model with normal errors that follow a first order
// autoregression with unknown correlation.
//
// As joinpoint_normal.stan, but the design has to be whitened again for
// every value of the correlation: the cross products of all columns
// (intercept, x and the hinge of every candidate, scaled by their prior
// standard deviations) are calculated once, and those of each placement are
// taken from them.
functions {
  // Log density of y, times the prior probability, for every placement, up
  // to a constant.
  vector log_weights(real sigma, real rho, int N, int M, int C, matrix B,
                     vector y, vector gap, vector log_prior, array[] int k,
                     array[,] int at) {
    vector[M] lp;
    real s2 = square(sigma);
    vector[N - 1] r;
    vector[N - 1] w;
    matrix[N, C + 2] Bw;
    vector[N] yw;
    matrix[C + 2, C + 2] G;
    vector[C + 2] b;
    real common;
    for (i in 1:(N - 1)) r[i] = pow(rho, gap[i]);
    w = inv_sqrt(1 - square(r));
    Bw[1] = B[1];
    Bw[2:N] = diag_pre_multiply(w, B[2:N] - diag_pre_multiply(r, B[1:(N - 1)]));
    yw[1] = y[1];
    yw[2:N] = w .* (y[2:N] - r .* y[1:(N - 1)]);
    G = crossprod(Bw);
    b = Bw' * yw;
    common = sum(log(w)) - 0.5 * dot_self(yw) / s2;
    for (m in 1:M) {
      int p = k[m] + 2;
      array[p] int id;
      matrix[p, p] L;
      id[1] = 1;
      id[2] = 2;
      for (j in 1:k[m]) id[j + 2] = at[m, j] + 2;
      L = cholesky_decompose(add_diag(G[id, id], s2));
      lp[m] = log_prior[m] + common - 0.5 * (N - p) * log(s2)
              - sum(log(diagonal(L)))
              + 0.5 * dot_self(mdivide_left_tri_low(L, b[id])) / s2;
    }
    return lp;
  }
}
data {
  int<lower=2> N;
  int<lower=1> M;
  int<lower=1> P;
  int<lower=0> kmax;
  int<lower=1> C;
  matrix[N, C + 2] B;                  // columns, divided by sqrt(v)
  vector[N] y;                         // response, divided by sqrt(v)
  vector<lower=0>[N - 1] gap;          // time between neighboring observations
  vector[M] log_prior;
  array[M] int<lower=0> k;
  array[M, max(kmax, 1)] int<lower=0> at;
  real<lower=0> prior_sigma;
}
parameters {
  real<lower=0> sigma;
  real<lower=0, upper=1> rho;
}
model {
  sigma ~ student_t(3, 0, prior_sigma);
  target += log_sum_exp(log_weights(sigma, rho, N, M, C, B, y, gap, log_prior,
                                   k, at));
}
generated quantities {
  // Posterior probabilities given the parameters, and one sampled placement.
  vector[kmax + 1] p_number = rep_vector(0, kmax + 1);
  vector[C] p_at = rep_vector(0, C);
  int placement;
  {
    vector[M] w = softmax(log_weights(sigma, rho, N, M, C, B, y, gap, log_prior,
                                   k, at));
    for (m in 1:M) {
      p_number[k[m] + 1] += w[m];
      for (j in 1:k[m]) p_at[at[m, j]] += w[m];
    }
    placement = categorical_rng(w);
  }
}
