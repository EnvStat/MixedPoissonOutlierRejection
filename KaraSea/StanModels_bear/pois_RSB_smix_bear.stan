functions{ 
real rsb_lpdf(real y,real a, real b){ 
      return (-lbeta(a,b)+(a-1)*log(log(1+y)))-log(1+y)-(a+b)*log(1+log(1+y));
  }
}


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
    real<lower=0, upper=1> s; // proportion of outliers
    real<lower=0> eta[N];
    }

model {
  a ~ normal(0,2);
  beta ~ normal(0,10);
  s~ beta(1,1);

  for(n in 1:N){
    eta[n] ~ rsb(0.5,0.5);
    if(g[n]==2) target += log_sum_exp( bernoulli_lpmf(0|s) + poisson_lpmf(y[n]|exp( a[g[n]] + x[n]*beta)) - log1m_exp(-exp( a[g[n]] + x[n]*beta)) ,
    bernoulli_lpmf(1|s) + poisson_lpmf(y[n]|exp( a[g[n]] + x[n]*beta + log(eta[n]) ) ) - log1m_exp(-exp( a[g[n]] + x[n]*beta + log(eta[n]))));
    else target += log_sum_exp( bernoulli_lpmf(0|s) + poisson_lpmf(y[n]|exp( a[g[n]] + x[n]*beta)) ,
    bernoulli_lpmf(1|s) + poisson_lpmf(y[n]|exp( a[g[n]] + x[n]*beta + log(eta[n]) ) ));
  }
}

