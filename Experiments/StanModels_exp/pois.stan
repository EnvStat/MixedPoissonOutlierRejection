data{
  int<lower = 1> n;
  int<lower = 0> y[n];
  vector[n] x;
  // int<lower = 1> np;
  // int<lower = 0> yp[np];
  // vector[np] xp;
}
parameters{
  real a;
  real b;
}
model{
  a ~ normal(0, sqrt(10^2));
  b ~ normal(0, sqrt(10^2)); 
  
  y ~ poisson(exp(a+b*x));

}

