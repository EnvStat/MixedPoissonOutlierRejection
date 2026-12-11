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
    real<lower=0, upper=1> theta; //  outliers prop
}

model {
  a ~ normal(0,2);
  beta ~ normal(0,10);
  theta ~ beta(.5,10); // infopr: beta(.5,20) st P(theta<0.1)=0.95 
  log(sigma_st) ~ normal( 0,1);
  target += -log(sigma_st);

  for(n in 1:N){
    log(eta[n]) ~ student_t(2, 0, sigma_st); 
    target += -log(eta[n]);
    if(g[n]==2) target += log_sum_exp( log(theta) + poisson_lpmf(y[n]|exp( a[g[n]] + log(eta[n]))) ,
    log1m(theta) + poisson_lpmf(y[n]|exp(a[g[n]] + x[n]*beta + log(eta[n])) ))
    - log1m_exp(log_sum_exp(log(theta)-exp( a[g[n]] + log(eta[n])), log1m(theta)-exp( a[g[n]] + x[n]*beta + log(eta[n])) )); //presence only data
    else target += log_sum_exp( log(theta) + poisson_lpmf(y[n]|exp( a[g[n]] + log(eta[n]))) ,
    log1m(theta) + poisson_lpmf(y[n]|exp(a[g[n]] + x[n]*beta + log(eta[n])) ));
  }
}

