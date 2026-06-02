functions{ 
real rsb_lpdf(real y,real a, real b){ 
      return (-lbeta(a,b)+(a-1)*log(log(1+y)))-log(1+y)-(a+b)*log(1+log(1+y));
  }

  
}


data {
  int<lower=1> n;
  int<lower=0> y[n];
  vector[n] x;
}

parameters {
  real a;
  real b; 
  vector<lower=0>[n] epsilon;
}

model {
  a ~ normal(0, sqrt(10^2));
  b ~ normal(0, sqrt(10^2));
  for(i in 1:n) epsilon[i] ~ rsb(0.5,0.5);
  
  y ~ poisson(exp(a+b*x + log(epsilon)));
  // for(i in 1:n){
  //   epsilon[i] ~ rsb(0.5,0.5);
  //   y[i] ~ poisson(exp(a+b*x[i])*epsilon[i]);
  // }
}

