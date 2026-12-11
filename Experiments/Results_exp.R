###################################
# Experiments: results ############
###################################

# load functions
setwd("~/Experiments")
source("functions_exp.R")

# stan models names
mymodels.stan = list(1,2,3,4, 5)
names(mymodels.stan) = c("Poisson", "Negative Binomial",  "Poisson-log-t", "Poisson-RSB", "Poisson-log-t-mix") 


## Set posterior samples directory 
setwd("~/Experiments/PostSamples_exp")

# Manuscript Figures ####

## F2,F3: Images of posteriors (non robustness to infinite outliers)

# Load simulated data and MC samples
n.obs = 5
ABEreg.extrmout.exp <- loadRData(paste0("ABEreg.exp.PoisNBlogtRSB_extrmouts_",n.obs,"obs")) # (or ABEreg.exp.rhs.PoisNBlogtRSB_5obs12326)

# Plot posteriors for a,b,eta.out
post.tabs.extrmout.exp = posts_plots_xy(ABEreg.extrmout.exp)
# Run posts_plots_xy2(ABEreg.extrmout.exp) to visualize the posterior for the mixing parameter s (proportion of outlier) rather than the mixing component eta (as in FS2)

## F4.A: Image of Data (robustness to moderate outliers)

Data = truedata.generate(n.obs = 100)  


## F4.B (FS3): Image of discrepancy vs KL (robustness to moderate outliers)

# Load simulated data and MC samples
nbr.obs = 100
ABreg.exp.all <- loadRData(paste0("ABEreg.exp.PoisNBlogtRSB_",nbr.obs,"obs"))

# KL-div knn estimates
KLDelta.AB1 = KL.experiments(ABreg.exp.all, "A,B", knn = T)
# Plot Discrepancy vs KL 
Experiment.plot.pretty1(KLDelta.AB1, mycol = c(viridis(4), "orange"), mycol.pch = c(viridis(4, alpha = .6), ggplot2::alpha("orange",0.5))) #  default : bayes.reg, points
# legends
plot.new()
legend("left", c("Poisson", "Negative Binomial", "Poisson-log Student's-t", "Poisson-RSB", "Poisson-log Student's-t"), col = c(viridis(4), "orange"), lty = 1, title =  "Count model:", cex = 1.2)
legend("top", legend = 1:20, pch = 1:20, title = "Experiment rep:", cex = 1.2)

## TS1: table of true parameter coverage (moderate outliers)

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


## F5: Image of number outliers vs KL (robustness to multiple moderate outliers)

# Load simulated data and MC samples loaded while computing KL: ABreg.exp.PoisNBlogtRSB_100obsmultioutsNN, NN=1,...,5

# KL-div knn estimates
# Default post.file name = ABreg.exp.PoisNBlogtRSB_100obsmultioutsNN
# Plot nbr. outliers vs KL 
Plot.multiouts1("A,B")


## FS1: Image of discrepancy vs KL for Pois-logt (robustness to moderate outliers)

# Load simulated data and MC samples
nbr.obs = 10
ABreg.exp.all <- loadRData(paste0("ABreg.exp.Poislogt_k1246_",nbr.obs,"obs"))

# KL-div knn estimates
KLDelta.AB1 = KL.experiments(ABreg.exp.all, "A,B", knn = T)
# Plot nbr. outliers vs KL 
Experiment.plot.logt(KLDelta.AB1) #  default : reg, (always shows points, leg)












