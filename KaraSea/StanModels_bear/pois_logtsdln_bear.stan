data {
    int N; // number of obs 
    int M; // number of study categories
    int K; // number of predictors
    
    int<lower = 0> y[N]; // outcome
    matrix[N, K] x; // predictors
    int g[N];    // study
}

parameters {
    real a[M]; //categorical fixed effect: study
    vector[K] beta;
    real<lower=0> sigma_st; // log-t sd
    real<lower=0> eta[N];
}

model {
  a ~ normal(0,2);
  beta ~ normal(0,10);
  log(sigma_st) ~ normal( 0,1);
  target += -log(sigma_st);

  for(n in 1:N){
    log(eta[n]) ~ student_t(2, 0, sigma_st); 
    target += -log(eta[n]);
    if(g[n]==2) target += poisson_lpmf(y[n]| exp(a[g[n]] + x[n]*beta + log(eta[n]))) - log1m_exp(-exp( a[g[n]] + x[n]*beta + log(eta[n]))); //presence only data
    else target += poisson_lpmf(y[n]| exp(a[g[n]] + x[n]*beta + log(eta[n])));
  }
}

