data {
  int<lower=0> N;
  int<lower=0> p;
  int<lower=0> G;
  matrix[N,p] X;
  matrix[N,G] Y;
}

parameters {
  real alpha;
  real<lower=0> sigma;
  real<lower=0> tau2_gamma;
  real<lower=0> tau2_xi;
  vector[G] gamma_g;
  vector[p] gamma;
  vector[G] xi_g;
  vector[p] xi;
  vector[N] a;
  real<lower=0> sigma_a;
}

model {
  a ~ normal(0, sigma_a);
  tau2_gamma ~ cauchy(0,5);
  tau2_xi ~ cauchy(0,.5);
  sigma ~ inv_gamma(0.5,0.5);
  sigma_a ~ inv_gamma(0.5,0.5);
  gamma_g ~ normal(0, sqrt(tau2_gamma));
  xi_g ~ normal(0, sqrt(tau2_xi));
  xi ~ normal(0, sqrt(tau2_xi));
  gamma ~ normal(0, sqrt(tau2_gamma));

  vector[N] X_times_gamma = X * gamma;
  vector[N] X_times_xi = X * xi;
  for (g in 1:G){
    vector[N] mu = alpha + a + rep_vector(gamma_g[g], N) + X_times_gamma;
    vector[N] sigma_g = sigma * exp(rep_vector(xi_g[g], N) + X_times_xi/2);
    col(Y, g) ~ normal(mu, sigma_g);
  }
}

