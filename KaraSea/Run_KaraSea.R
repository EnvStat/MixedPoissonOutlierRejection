##################################
# Kara Sea study: run ############
##################################

library(rstan)
rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores())

# Data ####
setwd("~/KaraSea/Data_bear")
x = as.data.frame(read.table(file="covariates.txt", header = T))[,c( "ICE","DISTCOAST","SALT","STUDY")] 
y = read.table(file="responses.txt")[,1]

# all obs
std.x = x
means = colMeans(x)
sds = apply(x, 2, sd)
for(i in 1:(ncol(x)-1)){
  std.x[,i] = (x[,i]-means[i])/sds[i]
}
# No outliers 
# sites where ice=0, bears=3
outs = which(y==3 & x$ICE==0) #349
x.noouts = x[-outs, ]
y.noouts = y[-outs]
std.x.noouts = x.noouts
means = colMeans(x.noouts)
sds = apply(x.noouts, 2, sd)
for(i in 1:(ncol(x)-1)){
  std.x.noouts[,i] = (x.noouts[,i]-means[i])/sds[i]
}

# Model runs ####
dat = list('N'=length(y), 
           'M'=length(unique(std.x$STUDY)), 
           'K'=dim(std.x)[2]-1, 
           'y'=y, 
           'x'=std.x[,-ncol(std.x)],
           'g'=std.x$STUDY,
           r = .5,
           k =2) # set to 2 in stan model
dat.noout = list('N'=length(y.noouts), 
                 'M'=length(unique(std.x.noouts$STUDY)), 
                 'K'=dim(std.x.noouts)[2]-1, 
                 'y'=y.noouts, 
                 'x'=std.x.noouts[,-ncol(std.x.noouts)],
                 'g'=std.x.noouts$STUDY,
                 r = .5,
                 k =2) 


rm(list = setdiff(ls(), c("dat", "dat.noout"))) ; gc()
model.names = c('pois','negbinom','pois_logtsdln','pois_RSB','pois_RSB_smix') 
n.iter = 2000

# All obs
for (cm in 1:length(model.names)) {
  init1 = list("r"= runif(1,.01,1),  "s" = runif(1, .01,.2), "sigma_st"= runif(1, .1,.5)) # s not needed
  init2 = list("r"= runif(1,.01,1),  "s" = runif(1, .01,.2), "sigma_st"= runif(1, .1,.5))
  init3 = list("r"= runif(1,.01,1),  "s" = runif(1, .01,.2), "sigma_st"= runif(1, .1,.5))
  init4 = list("r"= runif(1,.01,1),  "s" = runif(1, .01,.2), "sigma_st"= runif(1, .1,.5))
  # Run model
  setwd("~/KaraSea/StanModels_bear")
  fit0 = stan( file = paste0(model.names[cm], "_bear.stan"), data = dat, warmup=round(n.iter/3), iter = n.iter, thin = 2, chains = 4, init = list(init1, init2, init3, init4))
  
  setwd("~/KaraSea/Posts_bear") # fit posteriors, save location
  saveRDS(fit0, file = paste0("post_", model.names[cm], "_bear.Rda")) # _noseal526
  gc()}

# No out
for (cm in 1:length(model.names)) {
  init1 = list("r"= runif(1,.01,1),  "s" = runif(1, .01,.2), "sigma_st"= runif(1, .1,.5))
  init2 = list("r"= runif(1,.01,1),  "s" = runif(1, .01,.2), "sigma_st"= runif(1,.1, .5))
  init3 = list("r"= runif(1,.01,1),  "s" = runif(1, .01,.2), "sigma_st"= runif(1, .1,.5))
  init4 = list("r"= runif(1,.01,1),  "s" = runif(1, .01,.2), "sigma_st"= runif(1,.1, .5))
  # Run model
  setwd("~/KaraSea/StanModels_bear")
  fit0 = stan( file = paste0(model.names[cm], "_bear.stan"), data = dat.noout, warmup=round(n.iter/3), iter = n.iter, thin = 2, chains = 4, init = list(init1, init2, init3, init4))
  
  setwd("~/KaraSea/Posts_bear") # fit posteriors, save location
  saveRDS(fit0, file = paste0("post_", model.names[cm], "_bear_noout.Rda")) # _noseal _526
  gc()}