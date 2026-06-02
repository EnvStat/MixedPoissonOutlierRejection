##################################
# Kara Sea study: results ########
##################################

# Load Data ####
library(rstan)
library(ggplot2)
library(viridis)
library(vioplot)

set.seed(25)
setwd("~/KaraSea/Data_bear")
x = as.data.frame(read.table(file="covariates.txt", header = T))[,c( "ICE","DISTCOAST","SALT","STUDY")]
y = read.table(file="responses.txt")[,1]
nbr.covs = ncol(x)-1

# all obs
std.x = x
means = colMeans(x)
sds = apply(x, 2, sd)
for(i in 1:3){
  std.x[,i] = (x[,i]-means[i])/sds[i]
}
# No outliers 
# sites where ice=0, bears=3
outs = which(y==3 & x$ICE==0) # 349
x.noouts = x[-outs, ]
y.noouts = y[-outs]
std.x.noouts = x.noouts
means1 = colMeans(x.noouts)
sds1 = apply(x.noouts, 2, sd)
for(i in 1:3){
  std.x.noouts[,i] = (x.noouts[,i]-means1[i])/sds1[i]
}


# load posteriors from stanmodels ####
setwd("~/KaraSea/Posts_bear")
# alternative model names
model.names1 = c('pois', 'negbinom', 'pois_logt', 'pois_rsb', 'pois_rsb_smix') 
model.names2 = c("Poisson", "Negative Binomial","Poisson log Student-t", "Poisson RSB","Poisson RSB-smix")

model.list = list(readRDS('post_pois_bear_noseal526.Rda'), readRDS('post_negbinom_bear_noseal526.Rda'),
                  readRDS('post_pois_logtsdln_bear_noseal526.Rda'),readRDS('post_pois_RSB_bear_noseal526.Rda'), readRDS('post_pois_RSB_smix_bear_noseal526.Rda'))
names(model.list) = model.names2
model.list.noouts = list(readRDS('post_pois_bear_noseal_noout526.Rda'), readRDS('post_negbinom_bear_noseal_noout526.Rda'),
                         readRDS('post_pois_logtsdln_bear_noseal_noout526.Rda'),readRDS('post_pois_RSB_bear_noseal_noout526.Rda'), readRDS('post_pois_RSB_smix_bear_noseal_noout526.Rda'))
names(model.list.noouts) = model.names2



# Convergence check ####
# not in the manuscript
reg.pars = list(c( 'a[1]', 'a[2]', 'a[3]', 'beta[1]',
                   'beta[2]', 'beta[3]'), # Piosson
                c( 'a[1]', 'a[2]', 'a[3]', 'beta[1]',
                   'beta[2]', 'beta[3]', 'r'), # NB: r~Gamma(1,0.1)
                c( 'a[1]', 'a[2]', 'a[3]', 'beta[1]',
                   'beta[2]', 'beta[3]','sigma_st'), # log-st k=2  
                c( 'a[1]', 'a[2]', 'a[3]', 'beta[1]',
                   'beta[2]', 'beta[3]'), # RSB ,fix 'alpha_rsb', 'beta_rsb' = 0.5
                c( 'a[1]', 'a[2]', 'a[3]', 'beta[1]',
                   'beta[2]', 'beta[3]', 's')) # RSB ,fix 'alpha_rsb', 'beta_rsb' = 0.5
countmod.summary =  vector(mode='list', length=length(model.names1))
names(countmod.summary) = model.names2
cat("All data")
for (j in 1:length(model.names1)) {
  cat("\n")
  cat("\n")
  smr = summary(model.list[[j]], pars =reg.pars[[j]], use_cache=F, probs =c(0.025,0.975))
  countmod.summary[[j]] = round(smr$summary,4)
  print(kableExtra::kable(countmod.summary[[j]], "markdown", caption = model.names2[j]))
  quietgg(stan_trace(model.list[[j]],  inc_warmup = T, pars=reg.pars[[j]])  )       # traceplot
}
# no outlier
cat("No outlier")
for (j in 1:length(model.names1)) {
  cat("\n")
  cat("\n")
  smr = summary(model.list.noouts[[j]], pars =reg.pars[[j]], use_cache=F, probs =c(0.025,0.975))
  countmod.summary[[j]] = round(smr$summary,4)
  print(kableExtra::kable(countmod.summary[[j]], "markdown", caption = model.names2[j]))
  quietgg(stan_trace(model.list[[j]],  inc_warmup = T, pars=reg.pars[[j]])  )       # traceplot
}

# Store posteriors for eta and lambda = exp(x*beta) ##### 
W = matrix(0,ncol = length(y), nrow = 3) # [n.studies x n.obs]
for(i in 1:length(y)) W[std.x$STUDY[i],i] = 1
W.noouts = W[,-outs]

# Extract lambda & eta
# y ~ NB -> eta|y ~ Gamma(y+r,lambda+r)
lambda = eta = lambda.noouts = eta.noouts = vector(mode = "list", length = length(model.names1))

for (cm in 1:length(model.names1)) {
  lambda[[cm]] = exp(as.matrix(model.list[[cm]], "beta")%*% t(std.x[,1:3]) 
                     + as.matrix(model.list[[cm]], "a") %*% W) # [n.samp x n.obs]
  if(cm ==1) eta[[cm]] = matrix(1, nrow = nrow(lambda[[cm]]), ncol = length(y)) else if(cm ==2) {
    r = as.matrix(model.list[[cm]], "r")
    eta[[cm]] = matrix( nrow = nrow(lambda[[cm]]), ncol = length(y))
    for (j in 1:nrow(eta[[cm]])) eta[[cm]][j,] = rgamma(length(y), y + r[j], lambda[[cm]][j,] + r[j] ) 
  } else eta[[cm]] = as.matrix(model.list[[cm]], "eta")
  
}

# No outlier
for (cm in 1:length(model.names1)) {
  lambda.noouts[[cm]] = exp( as.matrix(model.list.noouts[[cm]], "beta")%*% t(std.x.noouts[,1:3]) 
                             + as.matrix(model.list.noouts[[cm]], "a") %*% W.noouts) # [n.samp x n.obs]
  if(cm ==1) eta.noouts[[cm]] = matrix(1, nrow = nrow(lambda.noouts[[cm]]), ncol = length(y.noouts)) else if(cm ==2) {
    r = as.matrix(model.list.noouts[[cm]], "r")
    eta.noouts[[cm]] = matrix( nrow = nrow(lambda.noouts[[cm]]), ncol = length(y.noouts))
    for (j in 1:nrow(eta.noouts[[cm]])) eta.noouts[[cm]][j,] = rgamma(length(y.noouts), y.noouts + r[j], lambda.noouts[[cm]][j,] + r[j] ) 
  } else eta.noouts[[cm]] = as.matrix(model.list.noouts[[cm]], "eta")
  
}

# Poisson-RSB-s.mix eta posterior ####
# For Pois-RSB smix
# Set eta|y = 1, when Z|y = 0
# Z.i ~ Ber(s) set observation i as outlier or not
PostZ = function(y,s, lambda, eta ){
  P0 = P1 = Z = matrix(nrow = nrow(lambda), ncol = ncol(lambda)) # [n.samples x n.obs]
  for (j in 1:nrow(P1)) {
    P1[j,] = s[j]*dpois(y, lambda[j,]*eta[j,])
    P0[j,] = (1-s[j])*dpois(y, lambda[j,])
    # Standardize Pr
    P1[j,] = P1[j,]/(P1[j,] + P0[j,])
    P0[j,] = P0[j,]/(P1[j,] + P0[j,])
    # samples Z|y
    Z[j,] = rbinom(length(y), 1, P1[j,]) # P1/(P1+P0)
  }
  return(list("Z"= Z,"PZ0"= P0, "PZ1"= P1))
}

Z.list = Z.list.noouts = PZ1.list = vector(mode = "list", length = length(model.names1))

for (cm in length(model.list)) {
  Z0 = PostZ(y, as.matrix(model.list[[cm]], "s"), lambda[[cm]],eta[[cm]])
  Z.list[[cm]] = Z0$Z
  PZ1.list[[cm]] = Z0$PZ1
  eta[[cm]][Z.list[[cm]]==0] = 1
}

for (cm in length(model.list)) {
  Z0 = PostZ(y.noouts, as.matrix(model.list.noouts[[cm]], "s"), lambda.noouts[[cm]],eta.noouts[[cm]])
  Z.list.noouts[[cm]] = Z0$Z
  eta.noouts[[cm]][Z.list.noouts[[cm]]==0] = 1
}


# T5: model performance WAIC ####

# WAIC all data
library(loo)
loo.mtr = matrix(nrow= length(model.names1), ncol = 2)
rownames(loo.mtr) = model.names2; colnames(loo.mtr) = c("WAIC", "SE_waic")
log.lik.list = vector(mode = "list", length = length(model.names1))

for (cm in 1:length(model.names1)) {
  log.lik = matrix(ncol = length(y), nrow = nrow(lambda[[cm]])) # [n.sample x n.obs]
  for(j in 1:nrow(lambda[[cm]])) log.lik[j,] = dpois(y, lambda = lambda[[cm]][j,]* eta[[cm]][j,], log = T)
  # WAIC
  waic.cm = loo::waic(log.lik)
  loo.mtr[cm, 1] = waic.cm$estimates['waic',1]
  loo.mtr[cm, 2] = waic.cm$estimates['waic',2]
  
  log.lik.list[[cm]] = log.lik
}

# WAIC no outlier
loo.mtr.noout = matrix(nrow= length(model.names1), ncol = 2)
rownames(loo.mtr.noout) = model.names2; colnames(loo.mtr.noout) = c("WAIC", "SE_waic")
log.lik.list.noouts = vector(mode = "list", length = length(model.names1))

for (cm in 1:length(model.names1)) {
  log.lik = matrix(ncol = length(y.noouts), nrow = nrow(lambda.noouts[[cm]])) # [n.sample x n.obs]
  for(j in 1:nrow(lambda.noouts[[cm]])) log.lik[j,] = dpois(y.noouts, lambda = lambda.noouts[[cm]][j,]* eta.noouts[[cm]][j,], log = T)
  # WAIC
  waic.cm = loo::waic(log.lik)
  loo.mtr.noout[cm, 1] = waic.cm$estimates['waic',1]
  loo.mtr.noout[cm, 2] = waic.cm$estimates['waic',2]

  log.lik.list.noouts[[cm]] = log.lik
}
# tab, only WAIC and relative change
waic.mtr = round(cbind(loo.mtr[,1:2],loo.mtr.noout[,1:2]))

waic.mtr1 = cbind(paste0(waic.mtr[,1]," (", waic.mtr[,2], ")"),
                  paste0(waic.mtr[,3]," (", waic.mtr[,4], ")"),
                  round((waic.mtr[,1]-waic.mtr[,3])/waic.mtr[,3],4))
colnames(waic.mtr1) = c("WAIC|y,y.out", "WAIC|y", "RelCh(WAIC)")
kableExtra::kable(waic.mtr1, format = "markdown", caption = "WAIC (SE), including and excluding the outlier, and WAIC relative change")



## F8.A: Response Curves ####

# Extract linear coeff
coef = vector(length = length(model.names1), mode = "list")
for (m0 in 1:length(model.names1)) {
  coef[[m0]] = as.matrix(model.list[[m0]], c( "beta")) # [n.samp x n.cov]
}


# Extract linear coeff, no out
coef.noouts = vector(length = length(model.names1), mode = "list")
for (m0 in 1:length(model.names1)) {
  coef.noouts[[m0]] = as.matrix(model.list.noouts[[m0]], c( "beta"))
}


# Plots window ratio: [946, 671] (keep same ratio, if you don't want to tune the text position)
library(Epi)
cov.names1 = c("Ice concentration", "Distance to coast", "Salinity")#, "Seal abundance") 
range.xstd = (apply(std.x, 2, range)) # matr 2x4
ylabs = c(bquote('exp(ice*('*beta[ice]*'|y))'), bquote('exp(distcoast*('*beta[distcoast]*'|y))'), bquote('exp(salt*('*beta[salt]*'|y))'))#, bquote('exp(seal*('*beta[seal]*'|y))'))

# response curves for absolute change in polar abundance
par(mfrow = c(5,nbr.covs), mar = c(2,2,1.5,1), mgp = c(2,1,0), oma = c(3,3,1,3), bty="L")
for (j in 1:length(model.names1)) {
  # for each count model
  model.coef = coef[[j]]
  model.coef.noouts = coef.noouts[[j]]
  for (p in 1:nbr.covs) {
    # for each covariate
    xtemp = seq(range.xstd[1,p],range.xstd[2,p],length=500)
    xtemp1 = xtemp-min(xtemp) # center rel.change, starting at 1
    ftemp = exp(xtemp1%*%t(model.coef[,p])) # matr n.obs x n.samples
    ytemp = cbind(apply(ftemp, 1, "median"), apply(ftemp, 1, "quantile",probs=0.1), apply(ftemp, 1, "quantile",probs=0.9 ))
    ftemp.noouts = exp(xtemp1%*%t(model.coef.noouts[,p])) # matr n.obs x n.samples
    ytemp.noouts = cbind(apply(ftemp.noouts, 1, "median"), apply(ftemp.noouts, 1, "quantile",probs=0.1), apply(ftemp.noouts, 1, "quantile",probs=0.9 ))
    
    plot(xtemp, xtemp*0,col = "white", xlab = colnames(std.x)[p], 
         ylab = ylabs[p], type = 'l',  ylim = range(c(ytemp, ytemp.noouts)), xaxt='n') #range(ytemp)
    #axis(2, at = pretty(ytemp), labels = pretty(ytemp), las=2); #cat(pretty(ytemp))
    
    matshade(xtemp, ytemp, col="gray48")
    matshade(xtemp, ytemp.noouts, col="orange")
    
    par(new=T)
    plot(xtemp, xtemp*0, col="white", axes=F, ylim=range(y))
    points(std.x[,p], y, col = rgb(0,0,0,.3), pch = 16, cex = .5)
    points(std.x[outs,p], y[outs], col = rgb(1,.5,0,.7), pch = 16, cex = 1)
    # Axes
    if(p==nbr.covs) axis(4, at = 0:5, line=0, las=2)
    if(j==length(model.names1)) axis(1, at = c(min(xtemp),min(xtemp) +diff(range(xtemp))/2, max(xtemp)), labels = round(c(min(xtemp),min(xtemp) +diff(range(xtemp))/2, max(xtemp))*sds[p]+means[p]), line = 0)
    # legend
    if(p==nbr.covs & j==1) legend("topleft",c("all data", "no outlier"),lty=1, col= c("gray48", "orange"), bty='n', cex= 1, horiz = T)
    if(p==2) title(main = model.names2[j], cex.main=1.8)
  }
  
}
mtext( "Relative change in polar bears abundance", side = 2, outer = T, at = 0.5, line = 1)
mtext( "Polar bears abundance", side = 4, outer = T, at = 0.5, line = 1)
for (p in 1:nbr.covs) mtext( cov.names1[p], side = 1, line = 1, at = .18+.33*(p-1) , outer = T)


# F8.B: Regression coeff posterior #####

cov.names = c("intercept", "Ice", "Dist.cost", "Salt") #"seals"
# Compare vioplots
mycol = c(rgb(.2,.2,.2,.4),rgb(1,.5,0,.4))
par(mfrow = c(1, 5), mar = c(3,4.1,4.1,1), bty="L")
for (cm in 1:length(model.names2)) {
  vioplot(coef[[cm]][,1:nbr.covs], xaxt = 'n', ylab = expression('p('*beta*'|x,y)'), xlab = '', side="right",col = mycol[1], las=2, main = model.names2[cm],  colMed="white", cex=2, cex.main = 1.4)
  vioplot(coef.noouts[[cm]][,1:nbr.covs], add =T,col = mycol[2], side="left", rectCol="orange3", lineCol="orange3",border="orange3",  colMed="red3", cex=2)
  axis(side=1, at=1:nbr.covs, labels = cov.names[2:(nbr.covs+1)], cex.axis = 1)  
  abline(h=0, lty=2)
}

legend("topright",c("all data", "no outlier"), fill=mycol, bty='o', cex=.8)

