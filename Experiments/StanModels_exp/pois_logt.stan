
data {
  int<lower=1> n;
  int<lower=0> y[n];
  vector[n] x;
  real<lower=0> k; // degrees of freedom of stu-t
}

parameters {
  real a;
  real b;
  vector<lower=0>[n] epsilon;
}
model {
  a ~ normal(0, sqrt(10^2));
  b ~ normal(0, sqrt(10^2));
  log(epsilon) ~ student_t(k, 0, 1);
  target += -log(epsilon);
  
  y ~ poisson(exp(a+b*x + log(epsilon)));
  // for(i in 1:n){
  //   log(epsilon[i]) ~ student_t(k, 0, 1);
  //   target += -log(epsilon[i]);
  //   y[i] ~ poisson(exp(a+b*x[i])* epsilon[i]);
  // }
}

