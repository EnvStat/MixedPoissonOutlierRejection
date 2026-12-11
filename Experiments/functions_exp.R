## Robust Regression Experiments Function ###

# Load functions & posteriors ####
library(rstan)
library(LaplacesDemon)
library(vioplot) # posterior plots
library(kableExtra) # tables
library(viridis) # KL vs Disc colors
library(kldest) # KL.div btw kde & knn-de of MC samples (kernel density estimate)
#library(FNN) # old KL.div btw knn-de of MC samples (k nearest neighbors density estimate)

# default stan models argument
mymodels.stan = list(1, 2, 3, 4, 5)
names(mymodels.stan) = c("Poisson", "Negative Binomial",  "Poisson-log-t", "Poisson-RSB", "Poisson-log-t-mix") 


# Function to assign a new name to R object ####
loadRData <- function(fileName){
  #loads an RData file, and returns it
  load(fileName)
  get(ls()[ls() != "fileName"])
}

# Function to generate true data:  ####

# Returns List of 4:
# - data [n.obs,2] : (x,y) randomly generated from N+(0,1), Pois(exp(a+bx)) : same data for 4 cases
# - outliers [10, 2]: (x.out, y.out) added so that progressively further from data along x or y axis
# - true.coeff [1,2]: (a,b) randomly generated from Unif: mean(lambda.true|x=2) in (130,170)
# - Discrep [10,1]: y.out - exp(a+b*x.out)
# - logDiscrep [10,1]: log(y.out/ exp(a+b*x.out))

truedata.generate = function(n.obs,  n.outs = 1, plot.data = T){  # DGP.x = data.frame("mu" = c(0,0,0,0), "sd"=c(1,1,1,1))DGP.a = data.frame("mu" = c(3,1,3,2), "sd"=c(1,1,1,1)), DGP.b = data.frame("mu" = c(0,1,1,2), "sd"=c(1,1,1,1))
  par(mfrow=c(2,2), mar = c(3,3,3,2), mgp = c(1.7,.7,0), bty = "L")
  
  out.types = c("LHS-y", "RHS-y", "LHS-x", "RHS-x")
  exp.names1 = paste0(n.obs, " observations + ",n.outs," ", out.types, " outlier") 

  ### Exp : n.obs observations + 1 outlier, gradually further along opposite x and y trend
  b = runif(1,0.01, 2.4333); a = runif(1, 4.868-2*b, 5.136-2*b) # so that lambda in (130,170)
  # True data
  x = rnorm(n.obs) # ,DGP.x$mu[1],DGP.x$sd[1] 
  y = rpois(n.obs,exp(a+b*x))
  
  # LHS-y : y corrupted
  # outliers: y.out = decreases to 0, x.out fix
  x.out = rep(max(x), 10); 
  logDelta = seq(0, -a-b*x.out[1]+log(.001), l = 10)
  y.out = floor(exp(logDelta+rep(a,10)+x.out*b)) # floor(seq(floor(exp(a+ b*max(x))),0,l = 10)) 
  if(plot.data){
    plot(x,y,main=exp.names1[1], pch =20, col = "gray20", cex = 1, #paste(exp.names[1], exp.names1[1], sep = "\n")
         ylim = range(c(y,y.out)), xlim = range(c(x,x.out)))
    points(x.out, y.out, col="red4", pch =8)}
  legend("topleft", pch = 8, col = "white", c(paste0("a.true=", round(a,3)), paste0("b.true=", round(b, 3))), cex = 1)
  Data.exp1.lhs1 = list("data" = data.frame("x" = x, "y" = y), "outliers" = data.frame("x.out" = x.out, "y.out" = y.out), "true.coeff" = data.frame("a"=a, "b"= b),  "Discrep" = y.out - exp(a + b*x.out), "logDiscrep" = logDelta)
  
  # RHS-y : y corrupted
  # outliers: y.out increases, x.out fixed
  x.out = rep(mean(x), l=10); 
  logDelta = seq(0,  log(3*max(y))-b*(mean(x))-a, l = 10)
  y.out = floor(exp(logDelta+rep(a,10)+x.out*b)) # floor(seq(floor(exp(a+ b*mean(x))), 3*max(y), l = 10))
  if(plot.data){
    plot(x,y,main=exp.names1[2], pch =20, col = "gray20", cex = 1, 
         ylim = range(c(y,y.out)), xlim = range(c(x,x.out)))# outliers: x.out increases, y fixed to 5 (change y.out and repeat!!!!)
    points(x.out, y.out, col="red", pch =8)}
  Data.exp1.rhs1 = list("data" = data.frame("x" = x, "y" = y), "outliers" = data.frame("x.out" = x.out, "y.out" = y.out), "true.coeff" = data.frame("a"=a, "b"= b),  "Discrep" = y.out - exp(a + b*x.out), "logDiscrep" = logDelta)
  
  # LHS-x : x corrupted
  # outliers: x.out increases, y.out fixed
  y.out = floor(rep(exp(a+mean(x)*b), l = 10))
  logDelta = seq(0,  b*(mean(x)-3*max(x)), l = 10)
  x.out = (-logDelta+(mean(x)*b))/b # seq(mean(x),(log(3*max(y))-a)/b, l=10); 
  if(plot.data){
    plot(x,y,main=exp.names1[3], pch =20, col = "gray20", cex = 1, 
         ylim = range(c(y,y.out)), xlim = range(c(x,x.out)))# outliers: x.out increases, y fixed to 5 (change y.out and repeat!!!!)
    points(x.out, y.out, col="red4", pch =8)}
  Data.exp1.lhs2 = list("data" = data.frame("x" = x, "y" = y), "outliers" = data.frame("x.out" = x.out, "y.out" = y.out), "true.coeff" = data.frame("a"=a, "b"= b), "Discrep" = y.out - exp(a + b*x.out), "logDiscrep" = logDelta)
  
  # RHS-x : x corrupted
  # outliers: x.out decreases, y.out fixed
  y.out = floor(rep(exp(a+mean(x)*b), l = 10))
   logDelta = seq(0, a+mean(x)*b-log(0.001), l =10)
   x.out = (-logDelta+(mean(x)*b))/b  #seq(mean(x), (log(.001)-a)/b, l=10);
  if(plot.data){
    plot(x,y,main=exp.names1[4], pch =20, col = "gray20", cex = 1, 
         ylim = range(c(y,y.out)), xlim = range(c(x,x.out)))# outliers: x.out increases, y fixed to 5 (change y.out and repeat!!!!)
    points(x.out, y.out, col="red", pch =8)}
  Data.exp1.rhs2 = list("data" = data.frame("x" = x, "y" = y), "outliers" = data.frame("x.out" = x.out, "y.out" = y.out), "true.coeff" = data.frame("a"=a, "b"= b),  "Discrep" = y.out - exp(a + b*x.out), "logDiscrep" = logDelta)
  
  
  Exp.truedata = list(Data.exp1.lhs1, Data.exp1.rhs1, Data.exp1.lhs2, Data.exp1.rhs2)
  names(Exp.truedata) = paste0(n.obs, "obs +", n.outs, c(" LHS-y out", " RHS-y out", " LHS-x out", " RHS-x out"))
  return(Exp.truedata)
  
}

# change of y.out for LHS-x and RHS-x out
truedata.generate1 = function(n.obs,  n.outs = 1, plot.data = T){  # DGP.x = data.frame("mu" = c(0,0,0,0), "sd"=c(1,1,1,1))DGP.a = data.frame("mu" = c(3,1,3,2), "sd"=c(1,1,1,1)), DGP.b = data.frame("mu" = c(0,1,1,2), "sd"=c(1,1,1,1))
  par(mfrow=c(2,2), mar = c(3,3,3,2), mgp = c(1.7,.7,0), bty = "L")
  
  out.types = c("LHS-y", "RHS-y", "LHS-x", "RHS-x")
  exp.names1 = paste0(n.obs, " observations + ",n.outs," ", out.types, " outlier") 
  
  ### Exp : n.obs observations + 1 outlier, gradually further along opposite x and y trend
  b = runif(1,0.01, 2.4333); a = runif(1, 4.868-2*b, 5.136-2*b) # so that lambda in (130,170)
  # True data
  x = rnorm(n.obs) # ,DGP.x$mu[1],DGP.x$sd[1] 
  y = rpois(n.obs,exp(a+b*x))
  
  # LHS-y : y corrupted
  # outliers: y.out = decreases to 0, x.out fix
  x.out = rep(max(x), 10); 
  logDelta = seq(0, -a-b*x.out[1]+log(.001), l = 10)
  y.out = floor(exp(logDelta+rep(a,10)+x.out*b)) # floor(seq(floor(exp(a+ b*max(x))),0,l = 10)) 
  if(plot.data){
    plot(x,y,main=exp.names1[1], pch =20, col = "gray20", cex = 1, #paste(exp.names[1], exp.names1[1], sep = "\n")
         ylim = range(c(y,y.out)), xlim = range(c(x,x.out)))
    points(x.out, y.out, col="red4", pch =8)}
  legend("topleft", pch = 8, col = "white", c(paste0("a.true=", round(a,3)), paste0("b.true=", round(b, 3))), cex = 1)
  Data.exp1.lhs1 = list("data" = data.frame("x" = x, "y" = y), "outliers" = data.frame("x.out" = x.out, "y.out" = y.out), "true.coeff" = data.frame("a"=a, "b"= b),  "Discrep" = y.out - exp(a + b*x.out), "logDiscrep" = logDelta)
  
  # RHS-y : y corrupted
  # outliers: y.out increases, x.out fixed
  x.out = rep(mean(x), l=10); 
  logDelta = seq(0,  log(3*max(y))-b*(mean(x))-a, l = 10)
  y.out = floor(exp(logDelta+rep(a,10)+x.out*b)) # floor(seq(floor(exp(a+ b*mean(x))), 3*max(y), l = 10))
  if(plot.data){
    plot(x,y,main=exp.names1[2], pch =20, col = "gray20", cex = 1, 
         ylim = range(c(y,y.out)), xlim = range(c(x,x.out)))# outliers: x.out increases, y fixed to 5 (change y.out and repeat!!!!)
    points(x.out, y.out, col="red", pch =8)}
  Data.exp1.rhs1 = list("data" = data.frame("x" = x, "y" = y), "outliers" = data.frame("x.out" = x.out, "y.out" = y.out), "true.coeff" = data.frame("a"=a, "b"= b),  "Discrep" = y.out - exp(a + b*x.out), "logDiscrep" = logDelta)
  
  # LHS-x : x corrupted
  # outliers: x.out increases, y.out fixed
  y.out = rep(round(min(y) + (max(y)-min(y))/2),10 ) #floor(rep(exp(a+mean(x)*b), l = 10))
  logDelta = seq(0, log(y.out[1]) - a-b*20*max(x), l = 10)
  x.out = (-logDelta+log(y.out)-a)/b # seq(mean(x),(log(3*max(y))-a)/b, l=10); 
  if(plot.data){
    plot(x,y,main=exp.names1[3], pch =20, col = "gray20", cex = 1, 
         ylim = range(c(y,y.out)), xlim = range(c(x,x.out)))# outliers: x.out increases, y fixed to 5 (change y.out and repeat!!!!)
    points(x.out, y.out, col="red4", pch =8)}
  Data.exp1.lhs2 = list("data" = data.frame("x" = x, "y" = y), "outliers" = data.frame("x.out" = x.out, "y.out" = y.out), "true.coeff" = data.frame("a"=a, "b"= b), "Discrep" = y.out - exp(a + b*x.out), "logDiscrep" = logDelta)
  
  # RHS-x : x corrupted
  # outliers: x.out decreases, y.out fixed
  y.out = rep(round(min(y) + (max(y)-min(y))/2),10) # floor(rep(exp(a+mean(x)*b), l = 10))
  logDelta = seq(0, log(y.out[1])-log(0.001), l =10)
  x.out = (-logDelta+log(y.out)-a)/b  #seq(mean(x), (log(.001)-a)/b, l=10);
  if(plot.data){
    plot(x,y,main=exp.names1[4], pch =20, col = "gray20", cex = 1, 
         ylim = range(c(y,y.out)), xlim = range(c(x,x.out)))# outliers: x.out increases, y fixed to 5 (change y.out and repeat!!!!)
    points(x.out, y.out, col="red", pch =8)}
  Data.exp1.rhs2 = list("data" = data.frame("x" = x, "y" = y), "outliers" = data.frame("x.out" = x.out, "y.out" = y.out), "true.coeff" = data.frame("a"=a, "b"= b),  "Discrep" = y.out - exp(a + b*x.out), "logDiscrep" = logDelta)
  
  
  Exp.truedata = list(Data.exp1.lhs1, Data.exp1.rhs1, Data.exp1.lhs2, Data.exp1.rhs2)
  names(Exp.truedata) = paste0(n.obs, " obs + ", n.outs, c(" LHS-y out", " RHS-y out", " LHS-x out", " RHS-x out"))
  return(Exp.truedata)
  
}

# Generate simulated data
truedata.generate.extrm2 = function(nbr.obs = 5, plot.data=T){
  x = rnorm(nbr.obs)
  a.true = 3.6; b.true = 1.1
  y = rpois(nbr.obs, exp(a.true + x*b.true))
  
  
  # Extreme-y
  lambda.out = 100
  x.out1 = (log(lambda.out)-a.true)/b.true
  y.out1 = logDelta1 = matrix(ncol=3, nrow=10)
  logDelta1 = seq(0, log(3*max(y))-b.true*(x.out1)-a.true, l = 10)
  y.out1= floor(exp(logDelta1+rep(a.true,10)+x.out1*b.true))
  
  # Extreme-x
  y.out2 = 100
  logDelta2 = seq(0, a.true+mean(x)*b.true-log(.001), l =10) # changed on 6.3.26: from mean(x) to max(x) and from -log(0.001) to -log(min(y)+.01)!!!!
  x.out2 = (-logDelta2+(mean(x)*b.true))/b.true
  
  # Save Data in list
  Data.exp100.extrm.y = list("data" = data.frame("x" = x, "y" = y), "outliers" = data.frame("x.out" = rep(x.out1,10), "y.out" = y.out1), "true.coeff" = data.frame("a"=a.true, "b"= b.true), "Discrep" = y.out1 - exp(a.true + b.true*x.out1), "logDiscrep" = logDelta1)
  Data.exp100.extrm.x = list("data" = data.frame("x" = x, "y" = y), "outliers" = data.frame("x.out" = x.out2, "y.out" = rep(y.out2,10)), "true.coeff" = data.frame("a"=a.true, "b"= b.true), "Discrep" = y.out2 - exp(a.true + b.true*x.out2), "logDiscrep" = logDelta2)
  
  Data.extrm.exp = list(Data.exp100.extrm.y, Data.exp100.extrm.x)
  names(Data.extrm.exp) = paste0("Extreme", c("-y","-x"), c(":lambda.out=",":y.out=" ), c(100,100))
  
  # Plot data  # Added on 12.08.26!!!!!
  if(plot.data){
    par(mfrow = c(1,2), bty = "L")
    for(e0 in 1:2){
      if( grepl(x = names(Data.extrm.exp)[e0], pattern = "-y")) out.type = "y" else out.type = "x"
      x = Data.extrm.exp[[e0]][["data"]]$x
      y = Data.extrm.exp[[e0]][["data"]]$y
      x.out = Data.extrm.exp[[e0]][["outliers"]]$x.out
      y.out = Data.extrm.exp[[e0]][["outliers"]]$y.out
      #par(pty ="s")
      plot(x,y,main = paste0(nbr.obs," simulated unbiased data","\n", "+1 outlier type-", out.type), pch =20, col = "gray20", cex = 1, 
           ylim = range(c(y,y.out)), xlim = range(c(x,x.out)), cex.main = 1.5, cex.lab=1.2)
      par(pty ="m")
      if(out.type=="y") out.col = "red" else out.col = "red4"
      points(x.out, y.out, col=out.col, pch =8)
    } 
    par(mfrow= c(1,1))
  }
  return(Data.extrm.exp)
}


# Returns List of 2:
# 1 with extreme y-out , 1 with extreme x-out
# each sublist has the same structure as sublists of truedata.generate function

truedata.generate.extrm = function(nbr.obs = 5){
  x = rnorm(nbr.obs)
  a.true = 3.6; b.true = 1.1
  y = rpois(nbr.obs, exp(a.true + x*b.true))
  
  
  # Extreme-y
  lambda.out = 100
  x.out1 = (log(lambda.out)-a.true)/b.true
  y.out1 = logDelta1 = matrix(ncol=3, nrow=10)
  logDelta1 = seq(0, log(3*max(y))-b.true*(x.out1)-a.true, l = 10)
  y.out1= floor(exp(logDelta1+rep(a.true,10)+x.out1*b.true))
  
  # Extreme-x
  y.out2 = 100
  logDelta2 = seq(0, a.true+mean(x)*b.true-log(.01), l =10) # changed on 6.3.26: from mean(x) to max(x) and from -log(0.001) to -log(min(y)+.01)!!!!
  x.out2 = (-logDelta2+(mean(x)*b.true))/b.true
  
  # Save Data in list
  Data.exp100.extrm.y = list("data" = data.frame("x" = x, "y" = y), "outliers" = data.frame("x.out" = rep(x.out1,10), "y.out" = y.out1), "true.coeff" = data.frame("a"=a.true, "b"= b.true), "Discrep" = y.out1 - exp(a.true + b.true*x.out1), "logDiscrep" = logDelta1)
  Data.exp100.extrm.x = list("data" = data.frame("x" = x, "y" = y), "outliers" = data.frame("x.out" = x.out2, "y.out" = rep(y.out2,10)), "true.coeff" = data.frame("a"=a.true, "b"= b.true), "Discrep" = y.out2 - exp(a.true + b.true*x.out2), "logDiscrep" = logDelta2)
  
  Data.extrm.exp = list(Data.exp100.extrm.y, Data.exp100.extrm.x)
  names(Data.extrm.exp) = paste0("Extreme", c("-y","-x"), c(":lambda.out=",":y.out=" ), c(100,100))
  
  return(Data.extrm.exp)
}


# Function: Experiments runs ####

# Return List of 4: each element correspond to one experiment design (+ one outlier of type LHS1/LHS2/RHS1/RHS2)
# Experiment Design: sublist of 4:
# - 'A': sublist of 4: for each Count Model 'a' [mcmc.sample, 11] post samples from models with no out, with one prog. farther out
# - 'B': sublist of 4: for each Count Model 'b' [mcmc.sample, 11] post samples ...
# - 'Data': sublist of 4 (see function 'truedata.generate'), includes 'Discrep': sublist of 4: for each Count Model predicted discrep [1, 10]  y.out - exp(a.true + x.out*b.true)
# - 'Discrepancy.pred': sublist of 4: for each Count Model predicted expected discrep [1, 10]  mean(y.out - exp(a.post + x.out*b.post))

Experiment.run = function(Data.true, outs.list = NA, # Not used!!!!!!
                          r0=.5, k0=1, # CM dispersion parameters
                          n.iter=1000, countmodels = mymodels.stan, savefit=F){
  
  ABD.reg = vector(mode = "list", l = length(Data.true))
  names(ABD.reg) = names(Data.true)
  
  # 4 exp designs : LHS1,RHS1, LHS2, RHS2
  for(e0 in 1:length(Data.true)){
    # Simulated data + outliers
    x.simu = Data.true[[e0]][["data"]]$x 
    b= Data.true[[e0]][["true.coeff"]][2] ;a=Data.true[[e0]][["true.coeff"]][1]
    y.simu = Data.true[[e0]][["data"]]$y
    Data =  Data.true[[e0]] #[["Discrep"]]
    
    y.out.tot = Data.true[[e0]][["outliers"]]$y.out
    x.out.tot = Data.true[[e0]][["outliers"]]$x.out
    # Linear coeff lists, for posteriors of a, b
    A = vector(mode='list', length= length(names(countmodels))) ; names(A) = names(countmodels)
    B = vector(mode='list', length= length(names(countmodels))) ; names(B) = names(countmodels)
    Discrp.pred = vector(mode='list', length= length(names(countmodels))) ; names(Discrp.pred) = names(countmodels)
    # Computational efficiency metric
    time1000 = vector(mode='list', length= length(names(countmodels))) ; names(time1000) = names(countmodels)
    
    # for each count model (Pois, NB, PlogSt, PRSB)
    for (cm in 1:length(names(countmodels))) {
      
      # Run model without outliers
      mydata = list(n = length(y.simu),
                    y = y.simu,
                    r = r0 , # Neg.Bin overdispersion
                    k = k0, # st. df
                    x = x.simu)
      # Run model
      fit0 = sampling( countmodels[[cm]], data = mydata, warmup=round(n.iter/3), iter = n.iter, thin = 3, chains = 4)
      
      if(savefit) {
        setwd("/home/piailari/Documents/RobustCountProc/Experiments/stanmodels-exp") # fit posteriors, save location
        saveRDS(fit0, file = paste0("post_", names(countmodels)[cm],"_", n0, "goodobs_nooutlier.Rda"))}
      
      a0 = as.matrix(fit0, "a"); b0 = as.matrix(fit0, "b")
      # posterior lambda, no outliers
      A[[cm]] = a0; B[[cm]] = b0 # 1st column 
      
      # Discrepancy: y.out - E(lambda.out|y.good)
      lambdapred.tot = apply(exp(a0%*%matrix(1,ncol=length(x.out.tot))+b0%*%matrix(x.out.tot,nrow=1)), 2, mean) 
      Discrp.pred[[cm]] = y.out.tot - lambdapred.tot   # y - lambda.pred
      # Discrp[[cm]] = y.out.tot - exp(coeff[1] + x.out.tot*coeff[2]) # y-lambda.true
      
      # Time required to get 1000 independent samples for each param (added 12.02.26)
      time1000[[cm]] = sum(get_elapsed_time(fit0)[,"sample"]) / summary(fit0)$summary[,'n_eff'] * 1000 
      if(cm!=1) time1000[[cm]] = c(time1000[[cm]], NA) # no epsilon param for outlier (to fix for multi outs)
      
      # Add outliers
      # outlier sets (Exp1&2=1:n.out, Exp3=1:6)
      if(is.na(outs.list[1])) outs.list.temp = 1:length(x.out.tot) else outs.list.temp = outs.list
      
      # for each combination of outliers
      for (n1 in 1:length(outs.list.temp)) { 
        if(is.list(outs.list.temp)) nout.index = outs.list.temp[[n1]] else nout.index = outs.list.temp[n1]
        y.out = y.out.tot[n1] 
        x.out = x.out.tot[n1]
        
        # Run model with outliers
        mydata = list(n = length(y.simu) +length(y.out),
                      y = c(y.simu, y.out),  # y.out add in the end!!
                      r = r0 , # Neg.Bin overdispersion
                      k = k0, # Chisq. df
                      x = c(x.simu, x.out))
        # Run model
        fit = sampling( countmodels[[cm]], data = mydata, warmup=round(n.iter/3), iter = n.iter, thin = 3, chains = 4)
        m.fit = extract(fit)
        if(savefit) {
          setwd("/home/piailari/Documents/RobustCountProc/Experiments/stanmodels-exp")
          saveRDS(fit, file = paste0("post_", names(countmodels)[cm],"_", n0, "goodobs_", n1,  ".Rda"))
        }
        A.out = as.matrix(fit, "a"); B.out = as.matrix(fit, "b")
        
        # Compare posterior distribution of location param (lambda), with and without outliers
        
        # a,b posteriors (N.samp x N.outs+1)
        A[[cm]]= cbind( A[[cm]] , A.out ) # save...
        B[[cm]]= cbind( B[[cm]] , B.out )
        
        # Time required to get 1000 independent samples for each param
        time1000[[cm]] = rbind(time1000[[cm]], sum(get_elapsed_time(fit)[,"sample"]) / summary(fit)$summary[,'n_eff'] * 1000 )
        invisible(gc())
      }
    }
    ABD.reg[[e0]] = (list("A"= A, "B"=B, "Data"= Data,"Discrepancy.pred"= Discrp.pred, "time1000samples" = time1000))  }
  
  setwd("~/Documents/RobustCountProc/Experiments")  
  return(ABD.reg)
}

# Same function, but saves also eta.out posterior
Experiment.run1 = function(Data.true, outs.list = NA,
                           r0=.5, k0=1, # CM dispersion parameters
                           n.iter=1000, countmodels = mymodels.stan, savefit=F){
  
  ABD.reg = vector(mode = "list", l = length(Data.true))
  names(ABD.reg) = names(Data.true)
  
  # 4 exp designs : LHS1,RHS1, LHS2, RHS2
  for(e0 in 1:length(Data.true)){
    # Simulated data + outliers
    x.simu = Data.true[[e0]][["data"]]$x 
    b= Data.true[[e0]][["true.coeff"]][2] ;a=Data.true[[e0]][["true.coeff"]][1]
    y.simu = Data.true[[e0]][["data"]]$y
    Data =  Data.true[[e0]] #[["Discrep"]]
    n.obs = length(y.simu)
    
    y.out.tot = Data.true[[e0]][["outliers"]]$y.out
    x.out.tot = Data.true[[e0]][["outliers"]]$x.out
    # Linear coeff lists, for posteriors of a, b
    A = vector(mode='list', length= length(names(countmodels))) ; names(A) = names(countmodels)
    B = vector(mode='list', length= length(names(countmodels))) ; names(B) = names(countmodels)
    Eta = vector(mode='list', length= length(names(countmodels))) ; names(Eta) = names(countmodels)
    Discrp.pred = vector(mode='list', length= length(names(countmodels))) ; names(Discrp.pred) = names(countmodels)
    # Computational efficiency metric
    time1000 = vector(mode='list', length= length(names(countmodels))) ; names(time1000) = names(countmodels)
    
    # for each count model (Pois, NB, PlogSt, PRSB)
    for (cm in 1:length(names(countmodels))) {
      
      # Run model without outliers
      mydata = list(n = length(y.simu),
                    y = y.simu,
                    r = r0 , # Neg.Bin overdispersion
                    k = k0, # st. df
                    x = x.simu)
      # Run model
      fit0 = sampling( countmodels[[cm]], data = mydata, warmup=round(n.iter/3), iter = n.iter, thin = 3, chains = 4)
      
      if(savefit) {
        setwd("/home/piailari/Documents/RobustCountProc/Experiments/stanmodels-exp") # fit posteriors, save location
        saveRDS(fit0, file = paste0("post_", names(countmodels)[cm],"_", n0, "goodobs_nooutlier.Rda"))}
      
      a0 = as.matrix(fit0, "a"); b0 = as.matrix(fit0, "b")
      # posterior lambda, no outliers
      A[[cm]] = a0; B[[cm]] = b0; Eta[[cm]] = b0*NA # 1st column (no out-> no eta)
      
      # Discrepancy: y.out - E(lambda.out|y.good)
      lambdapred.tot = apply(exp(a0%*%matrix(1,ncol=length(x.out.tot))+b0%*%matrix(x.out.tot,nrow=1)), 2, mean) 
      Discrp.pred[[cm]] = y.out.tot - lambdapred.tot   # y - lambda.pred
      # Discrp[[cm]] = y.out.tot - exp(coeff[1] + x.out.tot*coeff[2]) # y-lambda.true
      
      # Time required to get 1000 independent samples for each param (added 12.02.26)
      time1000[[cm]] = sum(get_elapsed_time(fit0)[,"sample"]) / summary(fit0)$summary[,'n_eff'] * 1000 
      if(cm!=1) time1000[[cm]] = c(time1000[[cm]], NA) # no epsilon param for outlier (to fix for multi outs)
      
      # Add outliers
      # outlier sets (Exp1&2=1:n.out, Exp3=1:6)
      if(is.na(outs.list[1])) outs.list.temp = 1:length(x.out.tot) else outs.list.temp = outs.list
      
      # for each combination of outliers
      for (n1 in 1:length(outs.list.temp)) { 
        if(is.list(outs.list.temp)) nout.index = outs.list.temp[[n1]] else nout.index = outs.list.temp[n1]
        y.out = y.out.tot[n1] 
        x.out = x.out.tot[n1]
        
        # Run model with outliers
        mydata = list(n = length(y.simu) +length(y.out),
                      y = c(y.simu, y.out),  # y.out add in the end!!
                      r = r0 , # Neg.Bin overdispersion
                      k = k0, # Chisq. df
                      x = c(x.simu, x.out))
        # Run model
        fit = sampling( countmodels[[cm]], data = mydata, warmup=round(n.iter/3), iter = n.iter, thin = 3, chains = 4)
        m.fit = extract(fit)
        if(savefit) {
          setwd("/home/piailari/Documents/RobustCountProc/Experiments/stanmodels-exp")
          saveRDS(fit, file = paste0("post_", names(countmodels)[cm],"_", n0, "goodobs_", n1,  ".Rda"))
        }
        A.out = as.matrix(fit, "a"); B.out = as.matrix(fit, "b")
        if(cm!=1) Eta.out = as.matrix(fit, paste0("epsilon[",n.obs+1,"]")) else Eta.out = A.out*NA # Pois: no eta
        
        # Compare posterior distribution of location param (lambda), with and without outliers
        
        # a,b posteriors (N.samp x N.outs+1)
        A[[cm]]= cbind( A[[cm]] , A.out ) # save...
        B[[cm]]= cbind( B[[cm]] , B.out )
        Eta[[cm]]= cbind( Eta[[cm]] , Eta.out )
        
        # Time required to get 1000 independent samples for each param
        time1000[[cm]] = rbind(time1000[[cm]], sum(get_elapsed_time(fit)[,"sample"]) / summary(fit)$summary[,'n_eff'] * 1000 )
        invisible(gc())
      }
    }
    ABD.reg[[e0]] = (list("A"= A, "B"=B,"Eta"=Eta, "Data"= Data,"Discrepancy.pred"= Discrp.pred, "time1000samples" = time1000))  }
  
  setwd("~/Documents/RobustCountProc/Experiments")  
  return(ABD.reg)
}

# Experiments run function, saves a, b, s (prop. outs), and eta.out posterior
Experiment.run2 = function(Data.true, outs.list = NA,
                           r0=.5, k0=1, # CM dispersion parameters
                           n.iter=1000, countmodels = mymodels.stan, savefit=F, trace.plot = T){
  
  ABD.reg = vector(mode = "list", l = length(Data.true))
  names(ABD.reg) = names(Data.true)
  
  # 4 exp designs : LHS1,RHS1, LHS2, RHS2
  for(e0 in 1:length(Data.true)){
    # Simulated data + outliers
    x.simu = Data.true[[e0]][["data"]]$x 
    b= Data.true[[e0]][["true.coeff"]][2] ;a=Data.true[[e0]][["true.coeff"]][1]
    y.simu = Data.true[[e0]][["data"]]$y
    Data =  Data.true[[e0]] #[["Discrep"]]
    n.obs = length(y.simu)
    
    y.out.tot = Data.true[[e0]][["outliers"]]$y.out
    x.out.tot = Data.true[[e0]][["outliers"]]$x.out
    # Linear coeff lists, for posteriors of a, b
    A = vector(mode='list', length= length(names(countmodels))) ; names(A) = names(countmodels)
    B = vector(mode='list', length= length(names(countmodels))) ; names(B) = names(countmodels)
    S = vector(mode='list', length= length(names(countmodels))) ; names(S) = names(countmodels)
    Eta = vector(mode='list', length= length(names(countmodels))) ; names(Eta) = names(countmodels)
    Discrp.pred = vector(mode='list', length= length(names(countmodels))) ; names(Discrp.pred) = names(countmodels)
    # Computational efficiency metric
    time1000 = vector(mode='list', length= length(names(countmodels))) ; names(time1000) = names(countmodels)
    
    # for each count model (Pois, NB, PlogSt, PRSB)
    for (cm in 1:length(names(countmodels))) {
      
      # Run model without outliers
      mydata = list(n = length(y.simu),
                    y = y.simu,
                    r = r0 , # Neg.Bin overdispersion
                    k = k0, # st. df
                    x = x.simu)
      init1 = list("a"= runif(1,-3,3),"b"= runif(1,-3,3),"c"= runif(1,-3,3),  "s" = runif(1, .01,.2))  
      init2 = list("a"= runif(1,-3,3),"b"= runif(1,-3,3),"c"= runif(1,-3,3),  "s" = runif(1, .01,.2))
      init3 = list("a"= runif(1,-3,3),"b"= runif(1,-3,3),"c"= runif(1,-3,3),  "s" = runif(1, .01,.2))
      init4 = list("a"= runif(1,-3,3),"b"= runif(1,-3,3),"c"= runif(1,-3,3),  "s" = runif(1, .01,.2))
      init_func <- function() list(a= jitter(as.numeric(a)),b= jitter(as.numeric(b)), s = runif(1, .01,.02))
      # Run model
      fit0 = sampling( countmodels[[cm]], data = mydata, warmup=round(n.iter/3), iter = n.iter, thin = 3, chains = 4, init = list(init1,init2,init3, init4))  #init_func
      if(trace.plot) {
        if(grepl("mix", names(countmodels)[cm])) prms = c("a", "b", "s") else prms = c("a", "b")
        (quietgg(stan_trace(fit0,  inc_warmup = T, pars=prms)  )   ) }   # traceplot  , "c"
      
      if(savefit) {
        setwd("/home/piailari/Documents/RobustCountProc/Experiments/stanmodels-exp") # fit posteriors, save location
        saveRDS(fit0, file = paste0("post_", names(countmodels)[cm],"_", n0, "goodobs_nooutlier.Rda"))}
      
      a0 = as.matrix(fit0, "a"); b0 = as.matrix(fit0, "b"); 
      if(grepl("mix", names(countmodels)[cm])) s0 = as.matrix(fit0, "s") else s0 = a0*NA # Bernoulli par (prop.out) = NA if not 'mix' model
      # posterior lambda, no outliers
      A[[cm]] = a0; B[[cm]] = b0; S[[cm]] = s0; Eta[[cm]] = b0*NA # 1st column (no out-> no eta)
      
      # Discrepancy: y.out - E(lambda.out|y.good)
      lambdapred.tot = apply(exp(a0%*%matrix(1,ncol=length(x.out.tot))+b0%*%matrix(x.out.tot,nrow=1)), 2, mean) 
      Discrp.pred[[cm]] = y.out.tot - lambdapred.tot   # y - lambda.pred
      # Discrp[[cm]] = y.out.tot - exp(coeff[1] + x.out.tot*coeff[2]) # y-lambda.true
      
      # Time required to get 1000 independent samples for each param (added 12.02.26)
      time1000[[cm]] = sum(get_elapsed_time(fit0)[,"sample"]) / summary(fit0)$summary[,'n_eff'] * 1000 
      if(names(countmodels)[cm]!="Poisson") time1000[[cm]] = c(time1000[[cm]], NA) # no epsilon param for outlier (to fix for multi outs)
      
      # Add outliers
      # outlier sets (Exp1&2=1:n.out, Exp3=1:6)
      if(is.na(outs.list[1])) outs.list.temp = 1:length(x.out.tot) else outs.list.temp = outs.list
      
      # for each combination of outliers
      for (n1 in 1:length(outs.list.temp)) { 
        if(is.list(outs.list.temp)) nout.index = outs.list.temp[[n1]] else nout.index = outs.list.temp[n1]
        y.out = y.out.tot[n1] 
        x.out = x.out.tot[n1]
        
        # Run model with outliers
        mydata = list(n = length(y.simu) +length(y.out),
                      y = c(y.simu, y.out),  # y.out add in the end!!
                      r = r0 , # Neg.Bin overdispersion
                      k = k0, # Chisq. df
                      x = c(x.simu, x.out))
        init1 = list("a"= runif(1,-3,3),"b"= runif(1,-3,3),"c"= runif(1,-3,3),  "s" = runif(1, .01,.2))  
        init2 = list("a"= runif(1,-3,3),"b"= runif(1,-3,3),"c"= runif(1,-3,3),  "s" = runif(1, .01,.2))
        init3 = list("a"= runif(1,-3,3),"b"= runif(1,-3,3),"c"= runif(1,-3,3),  "s" = runif(1, .01,.2))
        init4 = list("a"= runif(1,-3,3),"b"= runif(1,-3,3),"c"= runif(1,-3,3),  "s" = runif(1, .01,.2))
        init_func <- function() list(a= jitter(as.numeric(a)),b= jitter(as.numeric(b)), s = runif(1, .01,.02))
        # Run model
        fit = sampling( countmodels[[cm]], data = mydata, warmup=round(n.iter/3), iter = n.iter, thin = 3, chains = 4, init = list(init1,init2,init3, init4))  # init_func
        m.fit = extract(fit)
        if(trace.plot) {
          if(grepl("mix", names(countmodels)[cm])) prms = c("a", "b", "s") else prms = c("a", "b")
          (quietgg(stan_trace(fit0,  inc_warmup = T, pars=prms)  )   ) } 
        
        if(savefit) {
          setwd("/home/piailari/Documents/RobustCountProc/Experiments/stanmodels-exp")
          saveRDS(fit, file = paste0("post_", names(countmodels)[cm],"_", n0, "goodobs_", n1,  ".Rda"))
        }
        A.out = as.matrix(fit, "a"); B.out = as.matrix(fit, "b"); 
        if(grepl("mix", names(countmodels)[cm])) S.out = as.matrix(fit, "s") else S.out = A.out*NA # Bernoulli par (prop.out) = NA if not 'mix' model
        
        if(names(countmodels)[cm]!="Poisson") Eta.out = as.matrix(fit, paste0("epsilon[",n.obs+1,"]")) else Eta.out = A.out*NA # Pois: no eta
        
        # Compare posterior distribution of location param (lambda), with and without outliers
        
        # a,b posteriors (N.samp x N.outs+1)
        A[[cm]]= cbind( A[[cm]] , A.out ) # save...
        B[[cm]]= cbind( B[[cm]] , B.out )
        S[[cm]]= cbind( S[[cm]] , S.out )
        Eta[[cm]]= cbind( Eta[[cm]] , Eta.out )
        
        # Time required to get 1000 independent samples for each param
        time1000[[cm]] = rbind(time1000[[cm]], sum(get_elapsed_time(fit)[,"sample"]) / summary(fit)$summary[,'n_eff'] * 1000 )
        invisible(gc())
      }
    }
    ABD.reg[[e0]] = (list("A"= A, "B"=B, "S"=S , "Eta"=Eta, "Data"= Data,"Discrepancy.pred"= Discrp.pred, "time1000samples" = time1000))  }
  
  setwd("~/Documents/RobustCountProc/Experiments")  
  return(ABD.reg)
}


# Slightly modified function, to chankǵe df (k), and only use one model
Experiment.run.logt = function(Data.true, outs.list = NA,  
                               k0=k.val, # change log-t df
                               n.iter=1000, countmodels = mymodels.stan, savefit=F){
  
  ABD.reg = vector(mode = "list", l = length(Data.true))
  names(ABD.reg) = names(Data.true)
  
  # 4 exp designs : LHS1,RHS1, LHS2, RHS2
  for(e0 in 1:length(Data.true)){
    # Simulated data + outliers
    x.simu = Data.true[[e0]][["data"]]$x 
    b= Data.true[[e0]][["true.coeff"]][2] ;a=Data.true[[e0]][["true.coeff"]][1]
    y.simu = Data.true[[e0]][["data"]]$y
    Data =  Data.true[[e0]] #[["Discrep"]]
    
    y.out.tot = Data.true[[e0]][["outliers"]]$y.out
    x.out.tot = Data.true[[e0]][["outliers"]]$x.out
    # Linear coeff lists, for posteriors of a, b
    A = vector(mode='list', length= length(names(countmodels))) ; names(A) = names(countmodels)
    B = vector(mode='list', length= length(names(countmodels))) ; names(B) = names(countmodels)
    Discrp.pred = vector(mode='list', length= length(names(countmodels))) ; names(Discrp.pred) = names(countmodels)
    # Computational efficiency metric
    time1000 = vector(mode='list', length= length(names(countmodels))) ; names(time1000) = names(countmodels)
    
    # for each count model (Pois, NB, PlogSt, PRSB)
    for (cm in 1:length(names(countmodels))) {
      
      # Run model without outliers
      mydata = list(n = length(y.simu),
                    y = y.simu,
                    #r = r0 , # Neg.Bin overdispersion
                    k = k0[cm], # st. df
                    x = x.simu)
      # Run model
      fit0 = sampling( countmodels[[1]], data = mydata, warmup=round(n.iter/3), iter = n.iter, thin = 3, chains = 4) # always Pois-logt
      
      if(savefit) {
        setwd("/home/piailari/Documents/RobustCountProc/Experiments/stanmodels-exp") # fit posteriors, save location
        saveRDS(fit0, file = paste0("post_", names(countmodels)[cm],"_", n0, "goodobs_nooutlier.Rda"))}
      
      a0 = as.matrix(fit0, "a"); b0 = as.matrix(fit0, "b")
      # posterior lambda, no outliers
      A[[cm]] = a0; B[[cm]] = b0 # 1st column 
      
      # Discrepancy: y.out - E(lambda.out|y.good)
      lambdapred.tot = apply(exp(a0%*%matrix(1,ncol=length(x.out.tot))+b0%*%matrix(x.out.tot,nrow=1)), 2, mean) 
      Discrp.pred[[cm]] = y.out.tot - lambdapred.tot   # y - lambda.pred
      # Discrp[[cm]] = y.out.tot - exp(coeff[1] + x.out.tot*coeff[2]) # y-lambda.true
      
      # Time required to get 1000 independent samples for each param (added 12.02.26)
      time1000[[cm]] = sum(get_elapsed_time(fit0)[,"sample"]) / summary(fit0)$summary[,'n_eff'] * 1000 
      
      # Add outliers
      # outlier sets (Exp1&2=1:n.out, Exp3=1:6)
      if(is.na(outs.list[1])) outs.list.temp = 1:length(x.out.tot) else outs.list.temp = outs.list
      
      # for each combination of outliers
      for (n1 in 1:length(outs.list.temp)) { 
        if(is.list(outs.list.temp)) nout.index = outs.list.temp[[n1]] else nout.index = outs.list.temp[n1]
        y.out = y.out.tot[n1] 
        x.out = x.out.tot[n1]
        
        # Run model with outliers
        mydata = list(n = length(y.simu) +length(y.out),
                      y = c(y.simu, y.out),  # y.out add in the end!!
                      #r = r0 , # Neg.Bin overdispersion
                      k = k0[cm], # St. df
                      x = c(x.simu, x.out))
        # Run model
        fit = sampling( countmodels[[1]], data = mydata, warmup=round(n.iter/3), iter = n.iter, thin = 3, chains = 4)
        m.fit = extract(fit)
        if(savefit) {
          setwd("/home/piailari/Documents/RobustCountProc/Experiments/stanmodels-exp")
          saveRDS(fit, file = paste0("post_", names(countmodels)[cm],"_", n0, "goodobs_", n1,  ".Rda"))
        }
        A.out = as.matrix(fit, "a"); B.out = as.matrix(fit, "b")
        
        # Compare posterior distribution of location param (lambda), with and without outliers
        
        # a,b posteriors (N.samp x N.outs+1)
        A[[cm]]= cbind( A[[cm]] , A.out ) # save...
        B[[cm]]= cbind( B[[cm]] , B.out )
        
        # Time required to get 1000 independent samples for each param
        time1000[[cm]] = rbind(time1000[[cm]], sum(get_elapsed_time(fit)[,"sample"]) / summary(fit)$summary[,'n_eff'] * 1000 )
      }
    }
    ABD.reg[[e0]] = (list("A"= A, "B"=B, "Data"= Data,"Discrepancy.pred"= Discrp.pred, "time1000samples" = time1000))  }
  
  setwd("~/Documents/RobustCountProc/Experiments")  
  return(ABD.reg)
}



# Posterior check ####

# Proportion of experiments (over a tot of nbr.exp.rep*11), s.t. the posterior samples of a and b include the true value in the 80% CI
coverage.ab = function(ABreg.exp.all, q1 = .1, q2=.9){
  mymodels.names = names(ABreg.exp.all[[1]][[1]][[1]])
  Cover.list = list("Cover.a" = matrix(nrow = length(mymodels.names), ncol = length(ABreg.exp.all[[1]])),
                    "Cover.b" = matrix(nrow = length(mymodels.names), ncol = length(ABreg.exp.all[[1]]))) # [n.models, n.exp.d]
  rownames(Cover.list[[1]]) = rownames(Cover.list[[2]]) = mymodels.names
  colnames(Cover.list[[1]]) = colnames(Cover.list[[2]]) = names(ABreg.exp.all[[1]])
  
  for (p0 in 1:2) { # for a, b
    for (cm in 1:length(mymodels.names)) { # for each count mod 
      for (exp.d in 1:length(ABreg.exp.all[[1]])) { # for each exp design LHS/RHS 1/2
        count.prm = 0
        for (exp.rep in 1:length(ABreg.exp.all)) { # for each exp repeat 1:20
          true.prm = ABreg.exp.all[[exp.rep]][[exp.d]][["Data"]][["true.coeff"]][,p0]
          for (out in 1:11) { # for each outlier
            CI = quantile(ABreg.exp.all[[exp.rep]][[exp.d]][[p0]][[cm]][,out], c(q1,q2))
            if(true.prm>CI[1] & true.prm<CI[2]) count.prm = count.prm  + 1
          }
        }
        Cover.list[[p0]][cm, exp.d] = count.prm / (length(ABreg.exp.all)*11) * 100 # % Coverage
      }
      
    }
    
  }
  return(Cover.list) # Return also CI%?
}

# Convergence check & visual comparison of posteriors
# argument: ABEreg.exp.all one experiment repetition at a time, including posteriors of a,b,eta.out
# Returns list of 2:
# - summaries: list of 4 sublist of 4, with Rhat and ESS for a,b,eta.out under each exp design, for each count model
# - warnings.count: count prms with Rhat>1.05 and count of prms with ESS<200
posts_plots = function(ABEreg.exp.all, print.table = T, plot.data=T, exp.rep=1){
  n.exp.dsgn = length(ABEreg.exp.all); n.countm = length(ABEreg.exp.all[[1]]$A)
  par(mfrow = c(4,2), mar = c(3,3,3,3), oma = c(1,1,1,1), mgp = c(1.7,.7,0), bty = "L")
  smr.tables.list = vector(mode = "list", length = n.exp.dsgn)
  names(smr.tables.list) <- names(ABEreg.exp.all)
  for (e0 in 1:n.exp.dsgn) { # LHS1,RHS1,LHS2,RHS2
    smr.tables.list[[e0]] = vector(mode = "list", length = 4)
    names(smr.tables.list[[e0]]) <- names(ABEreg.exp.all[[1]]$Eta) # a summary table for each cm
    warns.count.r = warns.count.es = 0
    for (cm in 1:n.countm) { # for each cm
      A.posts = ABEreg.exp.all[[e0]]$A[[cm]] # [n.samp x 11] (11= n.outs+1)
      B.posts = ABEreg.exp.all[[e0]]$B[[cm]]
      Eta.posts = ABEreg.exp.all[[e0]]$Eta[[cm]]
      # get Rhat and ESS
      rhat.a = rhat.b = rhat.eta = c()
      for (j0 in 1:ncol(A.posts)) {
        rhat.a[j0] = Rhat(matrix(A.posts[,j0], ncol =4))
        rhat.b[j0] = Rhat(matrix(B.posts[,j0], ncol =4))
        rhat.eta[j0] = Rhat(matrix(Eta.posts[,j0], ncol =4))
      }
      warns.count.r = warns.count.r + sum(rhat.a>1.05, na.rm = T) + sum(rhat.b>1.05, na.rm = T)+ sum(rhat.eta>1.05, na.rm = T)
      
      ess.a = ESS(A.posts)
      ess.b = ESS(B.posts)
      ess.eta = ess.a*NA
      if(cm!=1) ess.eta[2:11] = ESS(Eta.posts[,2:11]) 
      warns.count.es = warns.count.es + sum(ess.a<200, na.rm = T) + sum(ess.b<200, na.rm = T) + sum(ess.eta<200, na.rm = T)
      
      
      smr.df = data.frame("ESS a"=ess.a, "Rhat a"=rhat.a, "ESS b"=ess.b, "Rhat b"=rhat.b, "ESS eta.out"=ess.b, "Rhat eta.out"=rhat.b)
      smr.tables.list[[e0]][[cm]] = smr.df
      if(print.table) print(kableExtra::kable(smr.df, digits = 4, caption = paste0("Convergence check for ", names(mymodels.stan)[cm], " model, ", names(ABEreg.exp.all)[e0]), format = "markdown"))
      
      # Plot
      vioplot::vioplot(A.posts, side = "right", col = "gray", xaxt = 'n', ylim = range(A.posts,B.posts), ylab = "posterior reg coeff", xlab = "outlier discrep order", main = names(mymodels.stan)[cm])
      vioplot::vioplot((A.posts[,1]%*%matrix(1, nrow =1, ncol=11)), side = "right", col = rgb(1, 1, 1, alpha =0), add = T, lty=2) # Reference no out
      abline(h = ABEreg.exp.all[[e0]][["Data"]][["true.coeff"]]$a, col= "black", lty = 2)
      axis(4, at = ABEreg.exp.all[[e0]][["Data"]][["true.coeff"]]$a, col= "black", labels = "a.true", las=2)
      vioplot::vioplot(B.posts, side = "left", col = "orange", add = T)
      vioplot::vioplot((B.posts[,1]%*%matrix(1, nrow =1, ncol=11)), side = "left", col = rgb(1, 1, 1, alpha =0), add = T, lty =2) # Reference no out
      abline(h = ABEreg.exp.all[[e0]][["Data"]][["true.coeff"]]$b, col= "red", lty = 2)
      axis(4, at = ABEreg.exp.all[[e0]][["Data"]][["true.coeff"]]$b, col= "red", labels = "b.true", las=2)
      axis(1, at = 1:11, 0:10)
      if(cm==1) legend("topleft", fill = c("gray", "orange"), legend = c("a","b"))
      
      # Plot log.eta posts
      if(cm!=1) {
        vioplot::vioplot(log(Eta.posts[,2:11]), side = "right", col = "lightblue", xaxt = 'n', ylab = "posterior log(eta.out)", xlab = "outlier discrep order", main = names(mymodels.stan)[cm])
        points(1:10, ABEreg.exp.all[[e0]][["Data"]]$logDiscrep, col= "blue", lty = 2, "b", pch = 4)
        if(cm==2) legend("bottomleft",legend = "log(y.out/lambda.out)", col ="blue", pch = 4 )
        
        axis(1, at = 1:10, 1:10)
      } else {
        # Plot Data or Exp specifics in topleft plot
        if(plot.data){
          x = ABEreg.exp.all[[e0]][["Data"]][["data"]]$x
          y = ABEreg.exp.all[[e0]][["Data"]][["data"]]$y
          x.out = ABEreg.exp.all[[e0]][["Data"]][["outliers"]]$x.out
          y.out = ABEreg.exp.all[[e0]][["Data"]][["outliers"]]$y.out
          par(pty ="s")
          plot(x,y,main = paste0(names(ABEreg.exp.all)[e0],"\n", "Exp rep ", exp.rep), pch =20, col = "gray20", cex = 1, 
               ylim = range(c(y,y.out)), xlim = range(c(x,x.out)))
          par(pty ="m")
          if(e0%in%c(2,4)) out.col = "red" else out.col = "red4"
          points(x.out, y.out, col=out.col, pch =8)
          
          if(n.exp.dsgn==4){ # show out.val as legend (not needed?), works if exp.designs: LHS1,RHS1,LHS2,RHS2
            if(e0%in%3:4) out.value = paste0("y.out=",mean(y.out), "   ") 
            if(e0%in%1:2) out.value = paste0("x.out=",round(mean(x.out),3), "   ")
            legend("topleft", legend = out.value, pch=1,col="white")}
        } else {
          plot.new()
          title(main = paste0(names(ABEreg.exp.all)[e0],"\n", "Exp rep ", exp.rep), line = -2, cex.main = 1.4 )
          if(n.exp.dsgn==4){
            if(e0%in%3:4) out.value = paste0("y.out=",mean(ABEreg.exp.all[[e0]][["Data"]][["outliers"]]$y.out), "   ") 
            if(e0%in%1:2) out.value = paste0("x.out=",round(mean(ABEreg.exp.all[[e0]][["Data"]][["outliers"]]$x.out),3), "   ")
            legend("center", legend = out.value, pch=1,col="white")}}
      }
    }
    
  }
  
  print(paste0("Number of parameter posteriors with Rhat>1.05: " , warns.count.r))
  print(paste0("Number of parameter posteriors with ESS<200: " , warns.count.es)) # ~264 total (11out.val*4model*2out.type*3par)
  
  
  return(list("summaries" = smr.tables.list, "warnings.count" = data.frame("rhat.warns"= warns.count.r, "ess.warns" = warns.count.es) ))
}

# similar function, for extreme outlier experiment
posts_plots_xy = function(ABEreg.exp.all, print.table = T, plot.data=T){
  names.mymodels.stan = c("Poisson", "Negative Binomial", "Poisson-log Student-t", "Poisson-RSB")
  n.exp.dsgn = length(ABEreg.exp.all); n.countm = length(ABEreg.exp.all[[1]]$A)
  par(mfrow = c(4,2), mar = c(3,3,3,3), oma = c(1,1,1,1), mgp = c(1.7,.7,0), bty = "L", cex.main = 1.5, cex.lab=1.2)
  smr.tables.list = vector(mode = "list", length = n.exp.dsgn)
  names(smr.tables.list) <- names(ABEreg.exp.all)
  for (e0 in 1:n.exp.dsgn) { # yout+lbd100, xout+y100
    if( grepl(x = names(ABEreg.exp.all)[e0], pattern = "-y")) out.type = "y" else out.type = "x"
    
    smr.tables.list[[e0]] = vector(mode = "list", length = 4)
    names(smr.tables.list[[e0]]) <- names(ABEreg.exp.all[[1]]$Eta) # a summary table for each cm
    warns.count.r = warns.count.es = 0
    for (cm in 1:n.countm) { # for each cm
      A.posts = ABEreg.exp.all[[e0]]$A[[cm]] # [n.samp x 11] (11= n.outs+1)
      B.posts = ABEreg.exp.all[[e0]]$B[[cm]]
      Eta.posts = ABEreg.exp.all[[e0]]$Eta[[cm]]
      # get Rhat and ESS
      rhat.a = rhat.b = rhat.eta = c()
      for (j0 in 1:ncol(A.posts)) {
        rhat.a[j0] = Rhat(matrix(A.posts[,j0], ncol =4))
        rhat.b[j0] = Rhat(matrix(B.posts[,j0], ncol =4))
        rhat.eta[j0] = Rhat(matrix(Eta.posts[,j0], ncol =4))
      }
      warns.count.r = warns.count.r + sum(rhat.a>1.05, na.rm = T) + sum(rhat.b>1.05, na.rm = T)+ sum(rhat.eta>1.05, na.rm = T)
      
      ess.a = ESS(A.posts)
      ess.b = ESS(B.posts)
      ess.eta = ess.a*NA
      if(cm!=1) ess.eta[2:11] = ESS(Eta.posts[,2:11]) 
      warns.count.es = warns.count.es + sum(ess.a<200, na.rm = T) + sum(ess.b<200, na.rm = T) + sum(ess.eta<200, na.rm = T)
      
      
      smr.df = data.frame("ESS a"=ess.a, "Rhat a"=rhat.a, "ESS b"=ess.b, "Rhat b"=rhat.b, "ESS eta.out"=ess.b, "Rhat eta.out"=rhat.b)
      smr.tables.list[[e0]][[cm]] = smr.df
      if(print.table) print(kableExtra::kable(smr.df, digits = 4, caption = paste0("Convergence check for ", names.mymodels.stan[cm], " model, ", names(ABEreg.exp.all)[e0]), format = "markdown"))
      
      # Plot
      vioplot::vioplot(A.posts, side = "right", col = "gray", xaxt = 'n', ylim = range(A.posts,B.posts), ylab = "posterior reg coeff", xlab = "outlier discrepancy index", main = names.mymodels.stan[cm], cex.main = 1.5, cex.lab=1.2)
      vioplot::vioplot((A.posts[,1]%*%matrix(1, nrow =1, ncol=11)), side = "right", col = rgb(1, 1, 1, alpha =0), add = T, lty=2) # Reference no out
      abline(h = ABEreg.exp.all[[e0]][["Data"]][["true.coeff"]]$a, col= "black", lty = 2)
      axis(4, at = ABEreg.exp.all[[e0]][["Data"]][["true.coeff"]]$a, col= "black", labels = expression(""~a[true]~""), las=2)  #  "a.true"
      vioplot::vioplot(B.posts, side = "left", col = "orange", add = T)
      vioplot::vioplot((B.posts[,1]%*%matrix(1, nrow =1, ncol=11)), side = "left", col = rgb(1, 1, 1, alpha =0), add = T, lty =2) # Reference no out
      abline(h = ABEreg.exp.all[[e0]][["Data"]][["true.coeff"]]$b, col= "red", lty = 2)
      axis(4, at = ABEreg.exp.all[[e0]][["Data"]][["true.coeff"]]$b, col= "red", labels = expression(""~b[true]~""), las=2) #  "b.true"
      axis(1, at = 1:11, 0:10)
      if(cm==1) legend("topleft", fill = c("gray", "orange"), legend = c("a","b"))
      
      # Plot log.eta posts
      if(cm!=1) {
        vioplot::vioplot(log(Eta.posts[,2:11]), side = "right", col = "lightblue", xaxt = 'n', ylab = expression("posterior log("~eta[out]~")"), xlab = "outlier discrepancy index", main = names.mymodels.stan[cm], cex.main = 1.5, cex.lab=1.2)
        points(1:10, ABEreg.exp.all[[]][["Data"]]$logDiscrep, col= "blue", lty = 2, "b", pch = 4)
        if(cm==2) legend("bottomleft",legend = expression("log("~y[out]~"/"~lambda[out]~")"), col ="blue", pch = 4 ) #"log(y.out/lambda.out)"
        
        axis(1, at = 1:10, 1:10)
      } else {
        # Plot Data or Exp specifics in top-right plot
        if(plot.data){
          x = ABEreg.exp.all[[e0]][["Data"]][["data"]]$x
          y = ABEreg.exp.all[[e0]][["Data"]][["data"]]$y
          x.out = ABEreg.exp.all[[e0]][["Data"]][["outliers"]]$x.out
          y.out = ABEreg.exp.all[[e0]][["Data"]][["outliers"]]$y.out
          #par(pty ="s")
          plot(x,y,main = paste0("5 simulated unbiased data","\n", "+1 outlier type-", out.type), pch =20, col = "gray20", cex = 1, 
               ylim = range(c(y,y.out)), xlim = range(c(x,x.out)), cex.main = 1.5, cex.lab=1.2)
          par(pty ="m")
          if(out.type=="y") out.col = "red" else out.col = "red4"
          points(x.out, y.out, col=out.col, pch =8)
         
        } else {
          plot.new()
          title(main = paste0(names(ABEreg.exp.all)[e0],"\n", "Exp rep ", exp.rep), line = -2, cex.main = 1.4 )}
      }
    }
    
  }
  
  print(paste0("Number of parameter posteriors with Rhat>1.05: " , warns.count.r))
  print(paste0("Number of parameter posteriors with ESS<200: " , warns.count.es)) 
  
  
  return(list("summaries" = smr.tables.list, "warnings.count" = data.frame("rhat.warns"= warns.count.r, "ess.warns" = warns.count.es) ))
}

# function to visualize posterior (including prop. outs s)
posts_plots_xy2 = function(ABEreg.exp.all, print.table = T, plot.data=T){
  names.mymodels.stan = c("Poisson", "Negative Binomial", "Poisson-log Student-t", "Poisson-RSB")
  n.exp.dsgn = length(ABEreg.exp.all); n.countm = length(ABEreg.exp.all[[1]]$A)
  par(mfrow = c(n.countm,3), mar = c(3,3,3,3), oma = c(1,1,1,1), mgp = c(1.7,.7,0), bty = "L", cex.main = 1.5, cex.lab=1.2) # c(4,2)
  smr.tables.list = vector(mode = "list", length = n.exp.dsgn)
  names(smr.tables.list) <- names(ABEreg.exp.all)
  for (e0 in 1:n.exp.dsgn) { # yout+lbd100, xout+y100
    if( grepl(x = names(ABEreg.exp.all)[e0], pattern = "-y")) out.type = "y" else out.type = "x"
    
    smr.tables.list[[e0]] = vector(mode = "list", length = 4)
    names(smr.tables.list[[e0]]) <- names(ABEreg.exp.all[[1]]$Eta) # a summary table for each cm
    warns.count.r = warns.count.es = 0
    for (cm in 1:n.countm) { # for each cm
      A.posts = ABEreg.exp.all[[e0]]$A[[cm]] # [n.samp x 11] (11= n.outs+1)
      B.posts = ABEreg.exp.all[[e0]]$B[[cm]]
      S.posts = ABEreg.exp.all[[e0]]$S[[cm]]
      Eta.posts = ABEreg.exp.all[[e0]]$Eta[[cm]]
      # get Rhat and ESS
      rhat.a = rhat.b = rhat.s = rhat.eta = c()
      for (j0 in 1:ncol(A.posts)) {
        rhat.a[j0] = Rhat(matrix(A.posts[,j0], ncol =4))
        rhat.b[j0] = Rhat(matrix(B.posts[,j0], ncol =4))
        rhat.s[j0] = Rhat(matrix(S.posts[,j0], ncol =4))
        rhat.eta[j0] = Rhat(matrix(Eta.posts[,j0], ncol =4))
      }
      warns.count.r = warns.count.r + sum(rhat.a>1.05, na.rm = T) + sum(rhat.b>1.05, na.rm = T) + sum(rhat.s>1.05, na.rm = T) + sum(rhat.eta>1.05, na.rm = T)
      
      ess.a = ESS(A.posts)
      ess.b = ESS(B.posts)
      ess.s = ESS(S.posts)
      ess.eta = ess.a*NA
      if(cm!=1) ess.eta[2:11] = ESS(Eta.posts[,2:11]) 
      warns.count.es = warns.count.es + sum(ess.a<200, na.rm = T) + sum(ess.b<200, na.rm = T) + sum(ess.s<200, na.rm = T) + sum(ess.eta<200, na.rm = T)
      
      
      smr.df = data.frame("ESS a"=ess.a, "Rhat a"=rhat.a, "ESS b"=ess.b, "Rhat b"=rhat.b, "ESS s"=ess.s, "Rhat s"=rhat.s, "ESS eta.out"=ess.b, "Rhat eta.out"=rhat.b)
      smr.tables.list[[e0]][[cm]] = smr.df
      if(print.table) print(kableExtra::kable(smr.df, digits = 4, caption = paste0("Convergence check for ", names.mymodels.stan[cm], " model, ", names(ABEreg.exp.all)[e0]), format = "markdown"))
      
      # Plot
      vioplot::vioplot(A.posts, side = "right", col = "gray", xaxt = 'n', ylim = range(A.posts,B.posts), ylab = "posterior reg coeff", xlab = "outlier discrepancy index", main = names.mymodels.stan[cm], cex.main = 1.5, cex.lab=1.2)
      vioplot::vioplot((A.posts[,1]%*%matrix(1, nrow =1, ncol=11)), side = "right", col = rgb(1, 1, 1, alpha =0), add = T, lty=2) # Reference no out
      abline(h = ABEreg.exp.all[[e0]][["Data"]][["true.coeff"]]$a, col= "black", lty = 2)
      axis(4, at = ABEreg.exp.all[[e0]][["Data"]][["true.coeff"]]$a, col= "black", labels = expression(""~a[true]~""), las=2)  #  "a.true"
      vioplot::vioplot(B.posts, side = "left", col = "orange", add = T)
      vioplot::vioplot((B.posts[,1]%*%matrix(1, nrow =1, ncol=11)), side = "left", col = rgb(1, 1, 1, alpha =0), add = T, lty =2) # Reference no out
      abline(h = ABEreg.exp.all[[e0]][["Data"]][["true.coeff"]]$b, col= "red", lty = 2)
      axis(4, at = ABEreg.exp.all[[e0]][["Data"]][["true.coeff"]]$b, col= "red", labels = expression(""~b[true]~""), las=2) #  "b.true"
      axis(1, at = 1:11, 0:10)
      if(cm==1) legend("topleft", fill = c("gray", "orange"), legend = c("a","b"))
      
      # Plot s post (prop outliers)
      prop.outs = round(1/(1+nrow(ABEreg.exp.all[[e0]][["Data"]]$data)) , 2)
      vioplot::vioplot((S.posts), side = "right", col = "lightgreen", xaxt = 'n', ylab = expression("posterior s (prop. outliers)"), xlab = "outlier discrepancy index", main = names.mymodels.stan[cm], cex.main = 1.5, cex.lab=1.2)
      abline(h  = prop.outs, col= "darkgreen", lty = 2,  pch = 4)
      axis(4, at = prop.outs, col= "darkgreen", labels = expression(""~s[true]~""), las=2) #  "s.true"
      axis(1, at = 1:11, 0:10)
      
      
      # Plot log.eta posts
      if(cm!=1) {
        vioplot::vioplot(log(Eta.posts[,2:11]), side = "right", col = "lightblue", xaxt = 'n', ylab = expression("posterior log("~eta[out]~")"), xlab = "outlier discrepancy index", main = names.mymodels.stan[cm], cex.main = 1.5, cex.lab=1.2)
        points(1:10, ABEreg.exp.all[[]][["Data"]]$logDiscrep, col= "blue", lty = 2, "b", pch = 4)
        if(cm==2) legend("bottomleft",legend = expression("log("~y[out]~"/"~lambda[out]~")"), col ="blue", pch = 4 ) #"log(y.out/lambda.out)"
        
        axis(1, at = 1:10, 1:10)
      } else {
        # Plot Data or Exp specifics in top-right plot
        if(plot.data){
          x = ABEreg.exp.all[[e0]][["Data"]][["data"]]$x
          y = ABEreg.exp.all[[e0]][["Data"]][["data"]]$y
          x.out = ABEreg.exp.all[[e0]][["Data"]][["outliers"]]$x.out
          y.out = ABEreg.exp.all[[e0]][["Data"]][["outliers"]]$y.out
          #par(pty ="s")
          plot(x,y,main = paste0(length(y)," simulated unbiased data","\n", "+1 outlier type-", out.type), pch =20, col = "gray20", cex = 1, 
               ylim = range(c(y,y.out)), xlim = range(c(x,x.out)), cex.main = 1.5, cex.lab=1.2)
          par(pty ="m")
          if(out.type=="y") out.col = "red" else out.col = "red4"
          points(x.out, y.out, col=out.col, pch =8)
          
        } else {
          plot.new()
          title(main = paste0(names(ABEreg.exp.all)[e0],"\n", "Exp rep ", exp.rep), line = -2, cex.main = 1.4 )}
      }
      
      
      
      #plot.new() # plot(0, type='n', axes=F,ann=F) # empty plot
    }
    
    
  }
  
  print(paste0("Number of parameter posteriors with Rhat>1.05: " , warns.count.r))
  print(paste0("Number of parameter posteriors with ESS<200: " , warns.count.es)) 
  
  par(mfrow = c(1,1))
  return(list("summaries" = smr.tables.list, "warnings.count" = data.frame("rhat.warns"= warns.count.r, "ess.warns" = warns.count.es) ))
}


# KL divergence #######

# KL estimates for exp with one outlier
# Returns List of 4: exp design
#   sublist of 4: count models
#     - KL divergence: matrix [nbr.out, nbr.exp.rep]
#     - Discrepancy: matrix [nbr.out, nbr.exp.rep] , if log.discrep log(lambda.out/y.out) else y.out-lambda.out

KL.experiments = function(ABreg.exp.all, prm = 'A', knn = F, log.discrep=T, disc.rel = F, outs.list = NA, my.max.k = 100){
  library(kldest) # KL.div btw kde & knn-de of MC samples (kernel density estimate)
  
  # prm: 'A' or 'B' o r 'A,B'
  if(prm!='A' & prm!='B' & prm!='A,B') print("Error: prm should equal 'A' or 'B' ! ")
  
  # Create empty list to save KL estimates
  # List of 4: exp design
  #   sublist of 4: count models
  #     KL divergence: matrix [nbr.out, nbr.exp.rep]
  #     Discrepancy: matrix [nbr.out, nbr.exp.rep] , if log.discrep log(lambda.out/y.out) else y.out-lambda.out
  
  KL.tot = vector(mode = "list", length = length(ABreg.exp.all[[1]]) ) # 4 exp design for 4 outlier types
  names(KL.tot) = names(ABreg.exp.all[[1]])
  for (e0 in 1:length(KL.tot) ) {
    KL.tot[[e0]] = vector(mode = "list", length = length(ABreg.exp.all[[1]][[1]]$A)) # 4 count models
    names(KL.tot[[e0]]) = names(ABreg.exp.all[[1]][[1]]$A)
    for (cm in 1:length(KL.tot[[e0]])) {
      KL.tot[[e0]][[cm]] = matrix(nrow = ncol(ABreg.exp.all[[1]][[1]]$A[[1]])-1, ncol = length(ABreg.exp.all)) # [nbr.out, nbr.exp.rep]
    }
  }
  # Create empty list to save Discrepancy in same order,will be  same for all cm
  Disc.tot <- KL.tot
  if(log.discrep) discrp = "logDiscrep" else discrp = "Discrep" # y.out-lambda.out or log(y.out/lambda.out) 
  warn.kl = F; inf.kl = 0 # will be set to T if we get infinite KL estimates (inf.kl = counter)
  
  
  # Load posteriors and compute KL
  for(r0 in 1:length(ABreg.exp.all)){ # for each exp.rep
    for(e0 in 1: length(ABreg.exp.all[[1]])){ # for each exp design
      for (cm in 1:length(KL.tot[[e0]])){ # for each count model
        # Load posterior from model with no outlier
        if(prm!='A,B') AB0 = ABreg.exp.all[[r0]][[e0]][[prm]][[cm]][,1]  # 1st column
        if(prm=='A,B') AB0 = cbind(ABreg.exp.all[[r0]][[e0]][[1]][[cm]][,1] , ABreg.exp.all[[r0]][[e0]][[2]][[cm]][,1]) 
        kl.vec = c()
        for(out in 1:(ncol(ABreg.exp.all[[1]][[1]]$A[[1]])-1)){
          # Load posterior from models with one/multiple outlier
          if(prm!='A,B') AB.out = ABreg.exp.all[[r0]][[e0]][[prm]][[cm]][,out+1] # 2nd to out+1th columns
          if(prm=='A,B') AB.out = cbind(ABreg.exp.all[[r0]][[e0]][[1]][[cm]][,out+1] , ABreg.exp.all[[r0]][[e0]][[2]][[cm]][,out+1])
          # Compute KL btw posterior samples
          if(!knn) kl.vec[out] = kld_est_kde1( AB0, AB.out, MC=T, bw='nrd') # kde
          if(knn) kl.vec[out] = kld_est_brnn( AB0, AB.out, max.k = my.max.k) # knn-de
          if(!is.finite(kl.vec[out])) {kl.vec[out] <- 0; inf.kl = inf.kl + 1; warn.kl = T} 
        }
        
        # Save KL
        KL.tot[[e0]][[cm]][,r0] = kl.vec
        # Save Disc
        if(is.na(outs.list[1])) { # 1 outlier
          Disc.tot[[e0]][[cm]][,r0] = ABreg.exp.all[[r0]][[e0]][["Data"]][[discrp]]  # same for all cm
          if(disc.rel & !log.discrep) Disc.tot[[e0]][[cm]][,r0] = ABreg.exp.all[[r0]][[e0]][["Data"]][["Discrep"]] / exp(ABreg.exp.all[[r0]][[e0]][["Data"]][["true.coeff"]]$a + ABreg.exp.all[[r0]][[e0]][["Data"]][["true.coeff"]]$b* ABreg.exp.all[[r0]][[e0]][["Data"]][["outliers"]]$x.out )
        } else { # Multiple outliers
          for(j0 in 1:length(outs.list)) Disc.tot[[e0]][[cm]][j0,r0] = sum(ABreg.exp.all[[r0]][[e0]][["Data"]][[discrp]][outs.list[[j0]]])
        } }
        
    }
  }
  if(warn.kl) print(paste0("Warning: there are ", inf.kl, " infinite KL estimates, which are set to 0"))
  return(list("KL" = KL.tot, "Discrep" = Disc.tot))
}

# KL estimates for exp with multiple outlier
#   load posteriors saved as R objects by default
KL.multiouts = function( prm, out.type, cm, file.name = "ABreg.exp.PoisNBlogtRSB_100obsmultiouts", file.directory = "~/Experiments/PostSamples_exp", my.max.k = 100){
  library(kldest) 
  # prm: 1,2 or A,B (A,B)
  # out.type: 1:4 (LHS1,RHS1,LHS2,RHS2)
  # cm: 1:4 (pois, nb, poislogt,poisrsb)
  
  warn.kl = F # will be set to T if we get infinite KL estimates
  KL.list = vector(mode = "list", length = 5)
  for (out.mgn in 1:5) {
    KL.mtr = matrix(ncol = 10, nrow = 20)
    setwd(file.directory)
    ABreg.exp.all <- loadRDS(paste0(file.name, out.mgn)) # get ABreg.exp.all 
    for (exp in 1:20) {
      if(prm!="A,B") P0 = ABreg.exp.all[[exp]][[out.type]][[prm]][[cm]][,1]
      if(prm=="A,B") P0 = cbind(ABreg.exp.all[[exp]][[out.type]][[1]][[cm]][,1] , ABreg.exp.all[[exp]][[out.type]][[2]][[cm]][,1])
      for (jj in 1:10) {
        if(prm!="A,B") P.out = ABreg.exp.all[[exp]][[out.type]][[prm]][[cm]][,jj+1]
        if(prm=="A,B") P.out = cbind(ABreg.exp.all[[exp]][[out.type]][[1]][[cm]][,jj+1] , ABreg.exp.all[[exp]][[out.type]][[2]][[cm]][,jj+1])
        KL.mtr[exp, jj] = kld_est_brnn( P0, P.out, max.k = my.max.k)
      }
    }
    if(!is.finite(sum(KL.mtr))) warn.kl = T
    KL.mtr[!is.finite(KL.mtr)] <- 0 #  infinite values, set to 100!!
    KL.mtr[KL.mtr<0] <- 0 # some negative values, set to 0!!
    KL.list[[out.mgn]] = KL.mtr
  }
  if(warn.kl) print("Warning: there are some infinite KL estimates, which are set to 0")
  # KL.list: 5 matrixes, KL given 1-10 outs for each increasing out, over 20 exp rep
  return(KL.list)
}


# Plot ###########
# 4 Plots for each experiment design of Discrepancy vs KL-divergence.
# Different colors used for different count models
# Different point shapes used for different repetitions of the exp.

# Plot Discrep vs KL
Experiment.plot.pretty = function(KLDelta, prm = "a,b", plot.leg=T, ylim.zoom=NA, ylim.qntls=NA, 
                                  Delta01=F, plot.spline = F, plot.reg = F,plot.bayes.reg=T, add.points=T){
  mycol = viridis::viridis(length(KLDelta[[1]][[1]])) # 4 colors for 4 count models
  mycol.pch = viridis::viridis(length(KLDelta[[1]][[1]]), alpha = .3)
  my.pch = 1:length(KLDelta$KL[[1]][[1]][1,]) # different point shape, for each exp rep.
  

  par(mfrow=c(2,2), mar = c(3,3,3,2), oma = c(1,1,1,1), mgp = c(1.7,.7,0), bty = "L")
  
  # For each experiment design
  for (e0 in 1:length(KLDelta[[1]])) {
    if(is.na(ylim.qntls[1])) y.lims = range(KLDelta$KL[[e0]]) else y.lims = ylim.qntls # ylim for logKL
    if(is.na(ylim.zoom)) y.lims = range(KLDelta$KL[[e0]]) else y.lims = c(-.1,ylim.zoom) # zoom ylim
    plot(NA , main = names(KLDelta[[1]])[e0], ylab = "KL Divergence", xlab = "Discrepancy",
         xlim = range(KLDelta$Discrep[[e0]]), ylim = y.lims )
    for (cm in 1:length(KLDelta[[1]][[1]])) { # For each count model
      for(r0 in 1:length(KLDelta$KL[[1]][[1]][1,])) { # for each exp. rep
        if(add.points) points(KLDelta$Discrep[[e0]][[cm]][,r0], KLDelta$KL[[e0]][[cm]][,r0], col = mycol.pch[cm], pch = my.pch[r0])
        
      }
      ## Interpolation btw all points for each count model
      # Spline: 
      if(plot.spline) lines(spline(c(KLDelta$Discrep[[e0]][[cm]]), c(KLDelta$KL[[e0]][[cm]]), n = 5), col = mycol[cm])
      # Polynomial 3deg reg mod: 
      if(plot.reg){
        df = data.frame("y" = c(KLDelta$KL[[e0]][[cm]]), "x1" = c(KLDelta$Discrep[[e0]][[cm]]) , "x2" = c(KLDelta$Discrep[[e0]][[cm]])^2, "x3" = c(KLDelta$Discrep[[e0]][[cm]])^3)
        mod = lm( y~., data = df) # bayesreg
        xx = seq(range(KLDelta$Discrep[[e0]])[1], range(KLDelta$Discrep[[e0]])[2], l = 10)
        lines(xx, mod$coeff[1] + xx*mod$coeff[2] + xx^2*mod$coeff[3]+ xx^3*mod$coeff[4], col = mycol[cm])}
      # Bayesian reg, polynomial 3 deg:
      if(plot.bayes.reg){
        df = data.frame("y" = c(KLDelta$KL[[e0]][[cm]]),  "x1" = c(KLDelta$Discrep[[e0]][[cm]]) , "x2" = c(KLDelta$Discrep[[e0]][[cm]])^2, "x3" = c(KLDelta$Discrep[[e0]][[cm]])^3)
        # Gaussian ridge
        rv.G <- bayesreg::bayesreg(y~., df, model = "gaussian", prior = "ridge", n.samples = 1e3)
        xx = seq(range(KLDelta$Discrep[[e0]])[1], range(KLDelta$Discrep[[e0]])[2], l = 10)
        yhat_G <- predict(rv.G, data.frame("x1"=xx, "x2"=xx^2, "x3"=xx^3), bayes.avg=TRUE) # mean, se, 95%CI
        lines(xx, yhat_G[,1], col=mycol[cm], lwd=2.5)
        lines(xx, yhat_G[,3], col=mycol[cm], lwd=1, lty="dashed")
        lines(xx, yhat_G[,4], col=mycol[cm], lwd=1, lty="dashed")}
    }
    if(e0==4&plot.leg) legend("topleft", names(mymodels.stan), col = mycol, lty = 1, bty = 'n', horiz = F, cex = 1.2)
  }
  mtext(paste0("Posterior of ", prm ),side = 3, line =-0.5, outer = T, cex=1.5, font = 2)
  par(mfrow=c(1,1),mar= c(5.1, 4.1, 4.1, 2.1))
}

# same plot, but add one line for each exp.rep
Experiment.plot.pretty1 = function(KLDelta, prm = "a,b", plot.leg=T, ylim.zoom=NA, ylim.qntls=NA, mycol=NA, mycol.pch = NA, kl.lab = NA,
                                   Delta01=F, plot.spline = F, plot.reg = F,plot.bayes.reg=F, add.points=T){
  if(is.na(mycol[1])) mycol = viridis::viridis(length(KLDelta[[1]][[1]])) # 4 colors for 4 count models
  if(is.na(mycol.pch[1])) mycol.pch = viridis::viridis(length(KLDelta[[1]][[1]]), alpha = .3)
  my.pch = 1:length(KLDelta$KL[[1]][[1]][1,]) # different point shape, for each exp rep.
  # ylab plots
  if(is.na(kl.lab)){
    if(prm == "a,b") kl.lab = expression("KL(p(a,b|y)||p(a,b|y,"~y[out]~"))")
    if(prm == "a") kl.lab = expression("KL(p(a|y)||p(a|y,"~y[out]~"))")
    if(prm == "b") kl.lab = expression("KL(p(b|y)||p(b|y,"~y[out]~"))") }
  par(mfrow=c(2,2), mar = c(3,3,3,2), oma = c(1,1,1,1), mgp = c(1.7,.7,0), bty = "L")
  # For each experiment design
  for (e0 in 1:length(KLDelta[[1]])) {
    if(is.na(ylim.qntls[1])) y.lims = range(KLDelta$KL[[e0]]) else y.lims = ylim.qntls # ylim for logKL
    if(is.na(ylim.zoom)) y.lims = range(KLDelta$KL[[e0]]) else y.lims = c(-.1,ylim.zoom) # zoom ylim
    plot(NA , main = names(KLDelta[[1]])[e0], ylab = kl.lab, xlab = "Discrepancy",
         xlim = range(KLDelta$Discrep[[e0]]), ylim = y.lims )
    for (cm in 1:length(KLDelta[[1]][[1]])) { # For each count model
      for(r0 in 1:length(KLDelta$KL[[1]][[1]][1,])) { # for each exp. rep
        if(add.points) points(KLDelta$Discrep[[e0]][[cm]][,r0], KLDelta$KL[[e0]][[cm]][,r0], col = mycol.pch[cm], pch = my.pch[r0], "b", lwd = 1, lty = r0)
      }
      ## Interpolation btw all points for each count model
      # Spline:
      if(plot.spline) lines(spline(c(KLDelta$Discrep[[e0]][[cm]]), c(KLDelta$KL[[e0]][[cm]]), n = 5), col = mycol[cm])
      # Polynomial 3deg reg mod:
      if(plot.reg){
        df = data.frame("y" = c(KLDelta$KL[[e0]][[cm]]), "x1" = c(KLDelta$Discrep[[e0]][[cm]]) , "x2" = c(KLDelta$Discrep[[e0]][[cm]])^2, "x3" = c(KLDelta$Discrep[[e0]][[cm]])^3)
        mod = lm( y~., data = df) # bayesreg
        xx = seq(range(KLDelta$Discrep[[e0]])[1], range(KLDelta$Discrep[[e0]])[2], l = 10)
        lines(xx, mod$coeff[1] + xx*mod$coeff[2] + xx^2*mod$coeff[3]+ xx^3*mod$coeff[4], col = mycol[cm])}
      # Bayesian reg, polynomial 3 deg:
      if(plot.bayes.reg){
        df = data.frame("y" = c(KLDelta$KL[[e0]][[cm]]),  "x1" = c(KLDelta$Discrep[[e0]][[cm]]) , "x2" = c(KLDelta$Discrep[[e0]][[cm]])^2, "x3" = c(KLDelta$Discrep[[e0]][[cm]])^3)
        # Gaussian ridge
        rv.G <- bayesreg::bayesreg(y~., df, model = "gaussian", prior = "ridge", n.samples = 1e3)
        xx = seq(range(KLDelta$Discrep[[e0]])[1], range(KLDelta$Discrep[[e0]])[2], l = 10)
        yhat_G <- predict(rv.G, data.frame("x1"=xx, "x2"=xx^2, "x3"=xx^3), bayes.avg=TRUE) # mean, se, 95%CI
        lines(xx, yhat_G[,1], col=mycol[cm], lwd=2.5)
        lines(xx, yhat_G[,3], col=mycol[cm], lwd=1, lty="dashed")
        lines(xx, yhat_G[,4], col=mycol[cm], lwd=1, lty="dashed")}
    }
    if(e0==4&plot.leg) legend("topleft", legend = names(mymodels.stan), col = mycol, lty = 1, bty = 'n', horiz = F, cex = 1.2)
  }
  #mtext(paste0("Posterior of ", prm ),side = 3, line =-0.5, outer = T, cex=1.5, font = 2)
  par(mfrow=c(1,1),mar= c(5.1, 4.1, 4.1, 2.1))
}

# Similar function, for Poisson-logt exp (different colors)
Experiment.plot.logt = function(KLDelta, prm = "a", leg=T, 
                                plot.spline = T, plot.reg = F, plot.bayes.reg=F){

  mycol = viridis::mako(length(KLDelta[[1]][[1]]), begin = .3, end = .9) # 4 green colors for 4 count models
  my.pch = 1:length(KLDelta$KL[[1]][[1]][1,]) # different point shape, for each exp rep.
  k.val = as.numeric(gsub("\\D", "", names(ABreg.exp.all[[1]][[1]]$A)))
  

  
  par(mfrow=c(2,2), mar = c(3,3,3,2), oma = c(1,1,1,1), mgp = c(1.7,.7,0), bty = "L")
  
  # For each experiment design
  for (e0 in 1:length(KLDelta[[1]])) {
    plot(NA , main = names(KLDelta[[1]])[e0], ylab = "KL Divergence", xlab = "Discrepancy",
         xlim = range(KLDelta$Discrep[[e0]]), ylim = range(KLDelta$KL[[e0]]) )
    for (cm in 1:length(KLDelta[[1]][[1]])) { # For each count model
      for(r0 in 1:length(KLDelta$KL[[1]][[1]][1,])) { # for each exp. rep
        points(KLDelta$Discrep[[e0]][[cm]][,r0], KLDelta$KL[[e0]][[cm]][,r0], col = mycol[cm], pch = my.pch[r0])
        
      }
      ## Interpolation btw all points for each count model
      # Spline: (could be Bayesian?)
      if(plot.spline) lines(spline(c(KLDelta$Discrep[[e0]][[cm]]), c(KLDelta$KL[[e0]][[cm]]), n = 10), col = mycol[cm])
      # Polynomial 3deg reg mod: 
      if(plot.reg){
        df = data.frame("y" = c(KLDelta$KL[[e0]][[cm]]), "x1" = c(KLDelta$Discrep[[e0]][[cm]]) , "x2" = c(KLDelta$Discrep[[e0]][[cm]])^2, "x3" = c(KLDelta$Discrep[[e0]][[cm]])^3)
        mod = lm( y~., data = df) # bayesreg
        xx = seq(range(KLDelta$Discrep[[e0]])[1], range(KLDelta$Discrep[[e0]])[2], l = 10)
        lines(xx, mod$coeff[1] + xx*mod$coeff[2] + xx^2*mod$coeff[3]+ xx^3*mod$coeff[4], col = mycol[cm])}
      # Bayesian reg, polynomial 3 deg:
      if(plot.bayes.reg){
        df = data.frame("y" = c(KLDelta$KL[[e0]][[cm]]),  "x1" = c(KLDelta$Discrep[[e0]][[cm]]) , "x2" = c(KLDelta$Discrep[[e0]][[cm]])^2, "x3" = c(KLDelta$Discrep[[e0]][[cm]])^3)
        # Gaussian ridge
        rv.G <- bayesreg::bayesreg(y~., df, model = "gaussian", prior = "ridge", n.samples = 1e3)
        xx = seq(range(KLDelta$Discrep[[e0]])[1], range(KLDelta$Discrep[[e0]])[2], l = 10)
        yhat_G <- predict(rv.G, data.frame("x1"=xx, "x2"=xx^2, "x3"=xx^3), bayes.avg=TRUE) # mean, se, 95%CI
        lines(xx, yhat_G[,1], col=mycol[cm], lwd=2.5)
        lines(xx, yhat_G[,3], col=mycol[cm], lwd=1, lty="dashed")
        lines(xx, yhat_G[,4], col=mycol[cm], lwd=1, lty="dashed")}
    }
  }
  if(leg) legend("topleft", paste0("k = ", k.val), title = "Poisson log-t",col = mycol, lty = 1, bty = 'n', horiz = F)
  mtext(paste0("Posterior of ", prm ),side = 3, line =0, outer = T, cex=1.1, font = 2)
  par(mfrow=c(1,1),mar= c(5.1, 4.1, 4.1, 2.1))
}


# 4x4 plots for different count models (column) and different outlier type (row): nbr.outs vs KL
# Different color for different outlier type : LHS/RHS
# Different point shapes used for different repetitions of the exp.
Plot.multiouts = function(prm , plot.reg = T){ # R plot window: 886 x 740
  coldiv=rev(RColorBrewer::brewer.pal(11, "RdBu"))
  out.col = cbind(coldiv[5:1], coldiv[7:11], coldiv[5:1], coldiv[7:11]) # shade of blue (LHS) or red (RHS)
  out.type.names = c("LHS1", "RHS1", "LHS2", "RHS2")
  countm.names = c("Poisson", "NegBin", "Pois-logt", "Pois-RSB")
  
  par(mfrow = c(4,4), bty = "L", mar = c(2, 2.5, 1, .5), mgp = c(2,.7,0), oma = c(1,1,4,.2))
  for (out.type in 1:4) {
    for(cm in 1:4) {
      KL.list = KL.multiouts(prm , out.type, cm)
      
      # subplot
      plot(NA, xlim = c(1,10), ylim = range(KL.list), xlab = "", ylab = "")
      for(out.mgn in 1:5) {
        for(exp in 1:20) points(1:10, KL.list[[out.mgn]][exp,], pch = exp, col = out.col[out.mgn, out.type], cex = .5)
        if(plot.reg){
          df = data.frame("y" = c(KL.list[[out.mgn]]), "x1" = sort(rep(1:10,20)) , "x2" = sort(rep(1:10,20))^2)
          mod = lm( y~., data = df) # bayesreg
          xx = 1:10
          lines(xx, mod$coeff[1] + xx*mod$coeff[2] + xx^2*mod$coeff[3], col = out.col[out.mgn, out.type])
        } }
      if(out.type==1) title(main = countm.names[cm])
      if(cm ==1) title(ylab = out.type.names[out.type], outer = F, line = 1.5)
    }
  }
  title(main = paste0("Posterior of ", prm), outer = T, line = 3, cex.main =1.6)
  title(xlab = "nbr. outliers", ylab = "KL Divergence", outer = T, line = 0, cex.lab = 1.2)
  # Legend
  par(fig = c(0, 1, 0, 1), oma = c(1, 1, .1, 1), mar = c(3, 1, 1, 1), new = TRUE)
  plot.new()
  legend("top",legend = c("low", "","","","", "zero","","","","", "high"), fill = coldiv, bty = 'n', cex = 1.2, title = "Discrepancy:", horiz = T)
  par(mfrow=c(1,1),mar= c(5.1, 4.1, 4.1, 2.1))
}


# 4 x n.cm plot : n.cm customized
Plot.multiouts1 = function(prm , plot.reg = T, countm.names=NA, myfile.name = "ABreg.exp.PoisNBlogtRSB_100obsmultiouts", myfile.dir = "~/Experiments/PostSamples_exp"){ # R plot window: 886 x 740
  coldiv=rev(RColorBrewer::brewer.pal(11, "RdBu"))
  out.col = cbind(coldiv[5:1], coldiv[7:11], coldiv[5:1], coldiv[7:11]) # shade of blue (LHS) or red (RHS)
  out.type.names = c("LHS-y", "RHS-y", "LHS-x", "RHS-x")
  if(is.na(countm.names[1])) countm.names = c("Poisson", "NegBin", "Pois-logt", "Pois-RSB", "Pois-logt-mix")
  
  # ylab plots
  if(prm == "A,B") kl.lab = expression("KL(p(a,b|y)||p(a,b|y,"~y[out]~"))")
  if(prm == "A") kl.lab = expression("KL(p(a|y)||p(a|y,"~y[out]~"))")
  if(prm == "B") kl.lab = expression("KL(p(b|y)||p(b|y,"~y[out]~"))")
  
  par(mfrow = c(4,length(countm.names)), bty = "L", mar = c(2, 2.5, 1, .5), mgp = c(2,.7,0), oma = c(1,1.2,4,.2))
  for (out.type in 1:4) {
    for(cm in 1:length(countm.names)) {
      KL.list = KL.multiouts(prm , out.type, cm, file.name = myfile.name, file.directory = myfile.dir)
      n.rep = nrow(KL.list[[1]])
      
      # subplot
      plot(NA, xlim = c(1,10), ylim = range(KL.list), xlab = "", ylab = "")
      for(out.mgn in 1:5) {
        for(exp in 1:n.rep) points(1:10, KL.list[[out.mgn]][exp,], pch = exp, col = out.col[out.mgn, out.type], cex = .5)
        if(plot.reg){
          df = data.frame("y" = c(KL.list[[out.mgn]]), "x1" = sort(rep(1:10,n.rep)) , "x2" = sort(rep(1:10,n.rep))^2)
          mod = lm( y~., data = df) # bayesreg
          xx = 1:10
          lines(xx, mod$coeff[1] + xx*mod$coeff[2] + xx^2*mod$coeff[3], col = out.col[out.mgn, out.type])
        } }
      if(out.type==1) title(main = countm.names[cm])
      if(cm ==1) title(ylab = out.type.names[out.type], outer = F, line = 1.5)
    }
  }
  #title(main = paste0("Posterior of ", prm), outer = T, line = 3, cex.main =1.6)
  title(xlab = "nbr. outliers", ylab = kl.lab, outer = T, line = 0, cex.lab = 1.2)
  # Legend
  par(fig = c(0, 1, 0, 1), oma = c(1, 1, .1, 1), mar = c(3, 1, .1, 1), new = TRUE)
  plot.new()
  legend("top",legend = c("low", "","","","", "zero","","","","", "high"), fill = coldiv, bty = 'n', cex = 1.2, title = "Discrepancy:", horiz = T)
  par(mfrow=c(1,1),mar= c(5.1, 4.1, 4.1, 2.1))
}