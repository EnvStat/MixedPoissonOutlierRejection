
data{
  int<lower = 1> n;
  int<lower = 0> y[n];
  vector[n] x;
  real<lower = 0> r;
}
parameters{
  real a;
  real b;
  vector<lower=0>[n] epsilon;
//  real<lower = 0> r;
}
model{
  a ~ normal(0, sqrt(10^2));
  b ~ normal(0, sqrt(10^2));
  //  r ~ gamma(1,1);
  epsilon ~ gamma(r,r);
  
  y ~ poisson(exp(a+b*x + log(epsilon)));
  // for (i in 1:n) {
  //   epsilon[i] ~ gamma(r,r);
  //   y[i] ~ poisson(exp(a+b*x[i])*epsilon[i]);
  // }
}
