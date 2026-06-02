###################################
# Experiments: results ############
###################################

# load functions
setwd("~/Experiments")
source("functions_exp.R")

# # load stan codes
# setwd('~/Experiments/StanModels_exp')

mymodels.stan = list(1,2,3,4)
names(mymodels.stan) = c("Poisson", "Negative Binomial",  "Poisson-log-t", "Poisson-RSB") 


## Set posterior samples directory 
setwd("~/Experiments/PostSamples_exp")

# Manuscript Figures ####

## F2,F3: Images of posteriors (non robustness to infinite outliers)

# Load simulated data and MC samples
n.obs = 5
ABEreg.extrmout.exp <- loadRData(paste0("ABEreg.exp.PoisNBlogtRSB_extrmouts_",n.obs,"obs")) # (or ABEreg.exp.rhs.PoisNBlogtRSB_5obs12326)

# Plot posteriors for a,b,eta.out
post.tabs.extrmout.exp = posts_plots_xy(ABEreg.extrmout.exp)


## F4: Image of Data (robustness to moderate outliers)

Data = truedata.generate(n.obs = 100)  


## F5: Image of discrepancy vs KL (robustness to moderate outliers)

# Load simulated data and MC samples
nbr.obs = 100
ABreg.exp.all <- loadRData(paste0("ABEreg.exp.PoisNBlogtRSB_",nbr.obs,"obs"))

# KL-div knn estimates
KLDelta.AB1 = KL.experiments(ABreg.exp.all, "A,B", knn = T)
# Plot Discrepancy vs KL 
Experiment.plot.pretty(KLDelta.AB1) #  default : bayes.reg, points
# legends
plot.new()
legend("left", c("Poisson", "Negative Binomial", "Poisson-log Student-t", "Poisson-RSB"), col = viridis(4), lty = 1, title =  "Count model:", cex = 1.2)
legend("top", legend = 1:20, pch = 1:20, title = "Experiment rep:", cex = 1.2)

## T3: table of true parameter coverage (moderate outliers)

# Load simulated data and MC samples
nbr.obs = 100
ABreg.exp.all <- loadRData(paste0("ABEreg.exp.PoisNBlogtRSB_",nbr.obs,"obs"))

# Coverage list
cover.l = coverage.ab(ABreg.exp.all)

# Coverage table
cover.tab = cbind(cover.l[[1]][,1], cover.l[[2]][,1],
                  cover.l[[1]][,2], cover.l[[2]][,2],
                  cover.l[[1]][,3], cover.l[[2]][,3],
                  cover.l[[1]][,4], cover.l[[2]][,4])
colnames(cover.tab) = c(paste0("LHS-y ",c("a","b")), paste0("RHS-y ",c("a","b")), paste0("LHS-x ",c("a","b")), paste0("RHS-x ",c("a","b")))
kableExtra::kable( cover.tab, caption = "Percentage of experiments, s.t. the posterior samples of a and b include the true value in the 80% CI", digits = 2, format = "markdown" )


## F6: Image of number outliers vs KL (robustness to multiple moderate outliers)

# Load simulated data and MC samples loaded while computing KL: ABreg.exp.PoisNBlogtRSB_100obsmultioutsNN, NN=1,...,5

# KL-div knn estimates
# Default post = ABreg.exp.PoisNBlogtRSB_100obsmultioutsNN
# Plot nbr. outliers vs KL 
Plot.multiouts("A,B")


## F7: Image of discrepancy vs KL for Pois-logt (robustness to moderate outliers)

# Load simulated data and MC samples
nbr.obs = 10
ABreg.exp.all <- loadRData(paste0("ABreg.exp.Poislogt_k1246_",nbr.obs,"obs"))

# KL-div knn estimates
KLDelta.AB1 = KL.experiments(ABreg.exp.all, "A,B", knn = T)
# Plot nbr. outliers vs KL 
Experiment.plot.logt(KLDelta.AB1) #  default : reg, (always shows points, leg)












