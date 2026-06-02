######################################
# Fig 1:  Mixing component tails #####
######################################

dRSB = function(x,a,b, log = F){
  # pdf = 1/beta(a,b)* (log(x+1))^(a-1)/((1+x)*(1+log(1+x))^(a+b))
  lpdf = -(lbeta(a,b)) + (a-1)*log((log(x+1))) - log(1+x) - (a+b)*log((1+log(1+x)))
  if(!log) lpdf = exp(lpdf)
  return(lpdf)
}
# integrate(dRSB, 0,1e10, .5,.5)

n.sample = 1000
cp.names = c("Poisson", "NB", "Pois-logt", "Pois-RSB") 
n.cp = length(cp.names)
mycol = viridis::viridis(n.cp)
par(mfrow = c(1,2))
# At zero
xx = seq(0,.5, l = 1000)
plot(xx, xx, col = "white", ylim = c(0,5), main = "At the origin",xlab = bquote(''~eta~'') , ylab =  bquote(''~pi(eta)~'') )
points(xx,dgamma(xx, 100000,100000), "l",col = mycol[1])
points(xx,dgamma(xx, .5,.5), "l",col = mycol[2])
points(xx,c(1,dt(log(xx[-1]), 1))/xx, "l",col = mycol[3]) 
points(xx,dRSB((xx), .5,.5), "l",col = mycol[4])
legend("topright", c(expression(""~delta[1]~""), "Gamma(0.5,0.5)", "log Student-t(1,0,1)", "RSB(0.5,0.5)"), title = "Mixing distribution:", col = viridis::viridis(4), lty=1)

# At infinity
xx = seq(1000,2000, l = 1000)
plot(xx, xx, col = "white", ylim = c(0,0.00002), main = "At large values",xlab = bquote(''~eta~'') , ylab =  bquote(''~pi(eta)~''))
points(xx,dgamma(xx, 100000,100000), "l",col = mycol[1])
points(xx,dgamma(xx, .5,.5), "l",col = mycol[2])
points(xx,dt(log(xx), 1)/xx, "l",col = mycol[3]) # inf at 0 with rate 1/x
points(xx,dRSB((xx), .5,.5), "l",col = mycol[4])
par(mfrow = c(1,1))

