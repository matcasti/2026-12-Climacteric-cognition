// Robust linear regression (Student-t errors).
// The outcome and the covariates are standardized. `beta` is the effect of
// interest and `gamma` holds the coefficients of the covariates.
data {
  // Number of women and of covariates
  int<lower=1> N;
  int<lower=0> K;

  // Outcome, measure of interest and covariates
  vector[N] y;
  vector[N] x;
  matrix[N, K] Z;

  // SD of the prior of the effect
  real<lower=0> prior_sd;
}

parameters {
  // Intercept, effect of interest and covariates
  real alpha;
  real beta;
  vector[K] gamma;

  // Residual spread and heaviness of the tails
  real<lower=0> sigma;
  real<lower=1> nu;
}

model {
  // Priors of the coefficients
  alpha ~ normal(0, 1);
  beta  ~ normal(0, prior_sd);
  gamma ~ normal(0, 1);

  // Priors of the residuals: a small nu lets extreme scores weigh less
  sigma ~ normal(0, 1);
  nu    ~ gamma(2, 0.1);

  // Linear model with Student-t errors
  y ~ student_t(nu, alpha + beta * x + Z * gamma, sigma);
}
