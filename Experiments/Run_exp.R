###################################
# Experiments: run ################
###################################

# load functions
setwd("~/Experiments")
source("functions_exp.R")

#  1 extreme outlier of 2 alternative types, compare 5 count models ####
# load stan codes
setwd('~/Experiments/StanModels_exp')

mymodels.stan = list(stan_model('pois.stan') , stan_model('pois_gamma.stan') , 
                     stan_model('pois_logt.stan') , stan_model('pois_RSB.stan'), stan_model('pois_logt_mixb0.stan') )
names(mymodels.stan) = c("Poisson", "Negative Binomial",  "Poisson-log-t", "Poisson-RSB", "Poisson-log-t-mix") 

# Simulate two datasets, with corrupted y and x
n.obs = 5
Data.extrm.exp = truedata.generate.extrm(nbr.obs = n.obs)
# Run experiments
ABEreg.extrm.exp = Experiment.run2(Data.extrm.exp)
setwd("~/Experiments/PostSamples_exp")
save(ABEreg.extrm.exp, file = paste0("ABEreg.exp.PoisNBlogtRSB_extrmouts_",n.obs,"obs"))


#  1 moderate outlier of 4 alternative types, compare 5 count models ####
# load stan codes
setwd('~/Experiments/StanModels_exp')

mymodels.stan = list(stan_model('pois.stan') , stan_model('pois_gamma.stan') , 
                     stan_model('pois_logt.stan') , stan_model('pois_RSB.stan'), stan_model('pois_logt_mixb0.stan') )
names(mymodels.stan) = c("Poisson", "Negative Binomial",  "Poisson-log-t", "Poisson-RSB", "Poisson-log-t-mix") 

## Run experiments 
# Set nbr rep, nbr obs 
set.seed(123)
nbr.exp.rep = 20 #  nbr times to repeat same experiment
nbr.obs = 100 # or 10  

ABEreg.exp.all = vector(mode='list', length= nbr.exp.rep) ; 
for(exp in 1:nbr.exp.rep){
  Data = truedata.generate(nbr.obs)  
  
  # Run model
  ABEreg.exp.all[[exp]] = Experiment.run1(Data) 
  gc() 
}
names(ABEreg.exp.all) = paste0("Rep", 1:nbr.exp.rep)

setwd("~/Experiments/PostSamples_exp")
save(ABEreg.exp.all, file = paste0("ABEreg.exp.PoisNBlogtRSB_",nbr.obs,"obs"))


#  1 to 10 moderate outliers of 4 alternative types, compare 5 count models ####
# load stan codes
setwd('~/Experiments/StanModels_exp')

mymodels.stan = list(stan_model('pois.stan') , stan_model('pois_gamma.stan') , 
                     stan_model('pois_logt.stan') , stan_model('pois_RSB.stan'), stan_model('pois_logt_mixb0.stan') )
names(mymodels.stan) = c("Poisson", "Negative Binomial",  "Poisson-log-t", "Poisson-RSB", "Poisson-log-t-mix") 

## Run experiments 
# Set nbr rep, nbr obs, list of multiple outs 
set.seed(123)
nbr.exp.rep = 20 #  nbr times to repeat same experiment
nbr.obs = 100   
# multiple outliers: rep 1,...,10 times one prog. more extreme outlier
myouts.list = vector(mode = "list", length = 5 ); which.outs = c(2,4,6,8,10) 
for(l0 in 1:length(myouts.list)) myouts.list[[l0]] = list(which.outs[l0], rep(which.outs[l0],2), rep(which.outs[l0],3), rep(which.outs[l0],4), rep(which.outs[l0],5),   
                                                          rep(which.outs[l0],6), rep(which.outs[l0],7), rep(which.outs[l0],8), rep(which.outs[l0],9), rep(which.outs[l0],10))

 for(jj in 1:length(myouts.list)){ 
ABEreg.exp.all = vector(mode='list', length= nbr.exp.rep) ; 
for(exp in 1:nbr.exp.rep){
  Data = truedata.generate(nbr.obs)  
  
  # Run model
  ABEreg.exp.all[[exp]] = Experiment.run1(Data, outs.list = myouts.list) #  # multiple outliers
  gc() 
}
names(ABEreg.exp.all) = paste0("Rep", 1:nbr.exp.rep)

setwd("~/Experiments/PostSamples_exp")
save(ABEreg.exp.all, file = paste0("ABreg.exp.PoisNBlogtRSB_100obsmultiouts", jj ))}  # multiple outs


#  1 moderate outlier of 4 alternative types, compare Poisson-logt with k=1,2,4,6 ####

# load stan codes
setwd('~/Experiments/StanModels_exp')
k.val = c(1,2,4,6)
# load Pois-logt stan model in a list l = length(k.val)
mymodels.stan = list(stan_model('pois_logt.stan') , NA, NA, NA) # same model, change k
names(mymodels.stan) = paste0("Poislogt_k=", k.val)
gc()

## Run experiment
# Set nbr rep, nbr obs
set.seed(123)
nbr.exp.rep = 1 # nbr times to repeat same experiment
nbr.obs = 10 # 100  

ABreg.exp.all = vector(mode='list', length= nbr.exp.rep) ; 
for(exp in 1:nbr.exp.rep){
  Data = truedata.generate(nbr.obs)  
  
  # Run model
  ABreg.exp.all[[exp]] = Experiment.run.logt(Data) 
  gc() 
}
names(ABreg.exp.all) = paste0("Rep", 1:nbr.exp.rep)
setwd("~/Experiments/PostSamples_exp")
save(ABreg.exp.all, file = paste0("ABreg.exp.Poislogt_k1246_",nbr.obs,"obs"))



## Experiments : posterior check ####

## Set posterior samples directory 
setwd("~/Experiments/PostSamples_exp")
ABEreg.exp.all =  load(paste0("ABEreg.exp.PoisNBlogtRSB_",nbr.obs,"obs"))  # or ABreg.exp.Poislogt_k1246_10obs
# Posteriors check
nbr.exp.rep = length(ABEreg.exp.all)
post.smry = vector(mode = "list", length = nbr.exp.rep)
for(r0 in 1:nbr.exp.rep) (post.smry[[r0]] = posts_plots(ABEreg.exp.all[[r0]]))

