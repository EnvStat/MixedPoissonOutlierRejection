data{
  int<lower = 1> n;
  int<lower = 0> y[n];
  vector[n] x;
  real<lower=0> k; // degrees of freedom of student-t
}
parameters{
  real a;
  real b;
//  real c;
  real<lower=0, upper=1> s; //  outliers prop
  real<lower=0> epsilon[n]; //  Pois mixing comp
}
model{
  a ~ normal(0, sqrt(10));
  b ~ normal(0, sqrt(10)); 
 // c ~ normal(0, sqrt(10)); 
  
  s~ beta(.5,10);
  
 // y ~ poisson(exp(a+b*x));
  for(n0 in 1:n){
    log(epsilon[n0]) ~ student_t(k, 0, 1);
    target += -log(epsilon[n0]);
    target += log_sum_exp( log(s) + poisson_lpmf(y[n0]|exp( a + log(epsilon[n0]))) ,
    log1m(s) + poisson_lpmf(y[n0]|exp( a+ x[n0]*b + log(epsilon[n0])) )); 
  }

}

