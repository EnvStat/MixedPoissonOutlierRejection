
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

}

model {
  a ~ normal(0,2);
  beta ~ normal(0,10);

  for(n in 1:N){
    if(g[n]==2) target += poisson_lpmf(y[n]| exp(a[g[n]] + x[n]*beta )) - log1m_exp(-exp( a[g[n]] + x[n]*beta )); //presence only data
    else target += poisson_lpmf(y[n]| exp(a[g[n]] + x[n]*beta ));
  }
}

