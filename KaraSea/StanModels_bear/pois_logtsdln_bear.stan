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
    //real alpha;
    real a[M]; //categorical fixed effect: study
    vector[K] beta;
    real<lower=0> sigma_st; // log-t sd
    //real<lower=0, upper=1> s;
    real<lower=0> eta[N];
}

model {
  //alpha ~ normal(0,10);
  a ~ normal(0,2);
  //sigma ~ student_t(3,0,0.2);
  beta ~ normal(0,10);
  log(sigma_st) ~ normal( 0,1);
  target += -log(sigma_st);

  for(n in 1:N){
    //s~ beta(1,1);
    log(eta[n]) ~ student_t(2, 0, sigma_st); // set k = 1 ?
    target += -log(eta[n]);
    if(g[n]==2) target += poisson_lpmf(y[n]| exp(a[g[n]] + x[n]*beta + log(eta[n]))) - log1m_exp(-exp( a[g[n]] + x[n]*beta + log(eta[n]))); //presence only data
    else target += poisson_lpmf(y[n]| exp(a[g[n]] + x[n]*beta + log(eta[n])));
  }
}

