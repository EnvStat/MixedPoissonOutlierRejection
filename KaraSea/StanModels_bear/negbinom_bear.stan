data {
    int N; // number of obs 
    int M; // number of study categories
    int K; // number of predictors
    
    int<lower = 0> y[N]; // outcome
    matrix[N, K] x; // predictors
    int g[N];    // study
}

parameters {
    //real alpha;
    real a[M]; //categorical fixed effect: study
    vector[K] beta;
    real<lower=0> r; // overdispersion parameter
    //real<lower=0> eta[N];
}

model {
  a ~ normal(0,2);
  beta ~ normal(0,10);
  r ~ gamma(1,.1);

  for(n in 1:N){
    //eta[n] ~ gamma(r,r); 
    if(g[n]==2) target += neg_binomial_2_lpmf(y[n]| exp(a[g[n]] + x[n]*beta), r) - log1m( (r/(r+exp( a[g[n]] + x[n]*beta ) ) )^r ); //presence only data
    else target += neg_binomial_2_lpmf(y[n]| exp(a[g[n]] + x[n]*beta ), r);
  }
}

