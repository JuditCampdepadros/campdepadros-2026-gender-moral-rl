# =============================================================================
# MODEL_HIER_RL_M2OUT_2hyperSepUpdate_mixedData.R
#
# Hierarchical reinforcement-learning model for Experiment 2 (within-subjects /
# mixed). Same two-outcome RL as Experiment 1, but each participant has a SEPARATE
# set of parameters per target condition ("SepUpdate"), and the group-level
# hyperparameters are defined for the 2 gender groups ("2hyper").
#
# Participant parameters (per condition): tau.<cond>, weighting.<cond>,
#   LR_M.<cond>, LR_S.<cond>. Same bounds as Experiment 1.
#
# INPUT : parsedData_JuditMixed.Rdata   (built by parser_mixedData.R)
# OUTPUT: FIT_HIER_RL_M2OUT_2hyperSepUpdate_JuditMixed.Rdata  (full posterior)
#         RHATS_<fit>.Rdata             (R-hat convergence diagnostics)
#
# Run from the terminal (Rscript); heavy and parallelised. NOTE: the seed is
# randomised (Sys.time) and cores are hard-set to 40 below -- adjust to your
# machine. MCMC quantities therefore vary at ~3rd decimal between runs.
# =============================================================================

rm(list=ls())


load(paste("parsedData_JuditMixed.Rdata",sep=""))

newSeed=Sys.time()
set.seed(as.numeric(newSeed))





## ---- Forward simulator: generate choices for given parameters
## (parameter recovery / posterior prediction; not called during fitting) ----
rdata=function(n,x,par.names,real.data) {
  names(x)=par.names
  out=list(Time=NULL,Resp=NULL,OutcomeM=NULL,OutcomeS=NULL,TotalTrialNumber=NULL,SimTrialNumber=NULL)
  
  evM=c(0,0)
  evS=c(0,0)
  for (i in 1:nBlocks) {
    evM=rep(mean(evM),2)
    evS=rep(mean(evS),2)
    for (j in 1:nTrialsPerBlock) {
      useTrial=(((i-1)*nTrialsPerBlock)+j)
      
      if (any(useTrial==real.data$TotalTrialNumber)) {
        whichCond=real.data$Cond[real.data$TotalTrialNumber==useTrial]
        useTau=x[paste("tau",whichCond,sep=".")]
        useWeighting=x[paste("weighting",whichCond,sep=".")]
        useLRM=x[paste("LR_M",whichCond,sep=".")]
        useLRS=x[paste("LR_S",whichCond,sep=".")]
        
        out$TotalTrialNumber=c(out$TotalTrialNumber,rep(useTrial,n))
        out$OutcomeM=c(out$OutcomeM,rep(real.data$OutcomeM[real.data$TotalTrialNumber==useTrial],n))
        out$OutcomeS=c(out$OutcomeS,rep(real.data$OutcomeS[real.data$TotalTrialNumber==useTrial],n))
        
        probs = useTau * ((evM) + (evS))
        probs = exp(probs) / sum(exp(probs))
        
        tmp = rcat(n,prob=probs)
        
        out$Resp=c(out$Resp,tmp)
        out$SimTrialNumber=c(out$SimTrialNumber,1:n)
        
        
        
        PEM = (real.data$OutcomeM[real.data$TotalTrialNumber==useTrial]*useWeighting) - evM[real.data$Resp[real.data$TotalTrialNumber==useTrial]]
        PES = (real.data$OutcomeS[real.data$TotalTrialNumber==useTrial]*(1-useWeighting)) - evS[real.data$Resp[real.data$TotalTrialNumber==useTrial]]
        
        evM[real.data$Resp[real.data$TotalTrialNumber==useTrial]] = evM[real.data$Resp[real.data$TotalTrialNumber==useTrial]] + (useLRM*PEM)
        evS[real.data$Resp[real.data$TotalTrialNumber==useTrial]] = evS[real.data$Resp[real.data$TotalTrialNumber==useTrial]] + (useLRS*PES)
      }
    }
  }
  
  out
}

## ---- Log-likelihood for one participant -------------------------------------
## As in Experiment 1, but parameters are chosen per trial by target condition
## (whichCond -> tau.<cond>, weighting.<cond>, LR_M.<cond>, LR_S.<cond>):
##   - evM / evS reset to running mean at each block start;
##   - choice probability = softmax( tau * (evM + evS) );
##   - PEM = OutcomeM*wf - evM[chosen]; PES = OutcomeS*(1-wf) - evS[chosen];
##   - update chosen option: evM += LR_M*PEM, evS += LR_S*PES.
## Absent trials keep probability 1; the sum floors probabilities at 1e-10.
log.dens.like=function(x,data,par.names){
  names(x)=par.names
  out=0
  
  tmp=rep(1,nBlocks*nTrialsPerBlock)
  evM=c(0,0)
  evS=c(0,0)
  for (i in 1:nBlocks) {
    evM=rep(mean(evM),2)
    evS=rep(mean(evS),2)
    for (j in 1:nTrialsPerBlock) {
      useTrial=(((i-1)*nTrialsPerBlock)+j)
      
      if (any(useTrial==data$TotalTrialNumber)) {
        whichCond=data$Cond[data$TotalTrialNumber==useTrial]
        useTau=x[paste("tau",whichCond,sep=".")]
        useWeighting=x[paste("weighting",whichCond,sep=".")]
        useLRM=x[paste("LR_M",whichCond,sep=".")]
        useLRS=x[paste("LR_S",whichCond,sep=".")]
        
        probs = useTau * ((evM) + (evS))
        probs = exp(probs) / sum(exp(probs))
        
        #tmp[(((i-1)*nTrialsPerBlock)+j)] = dcat(data$Resp[data$TotalTrialNumber==useTrial],prob=probs)
        tmp[(((i-1)*nTrialsPerBlock)+j)] = probs[data$Resp[data$TotalTrialNumber==useTrial]]
        
        PEM = (data$OutcomeM[data$TotalTrialNumber==useTrial]*useWeighting) - evM[data$Resp[data$TotalTrialNumber==useTrial]]
        PES = (data$OutcomeS[data$TotalTrialNumber==useTrial]*(1-useWeighting)) - evS[data$Resp[data$TotalTrialNumber==useTrial]]
        
        evM[data$Resp[data$TotalTrialNumber==useTrial]] = evM[data$Resp[data$TotalTrialNumber==useTrial]] + (useLRM*PEM)
        evS[data$Resp[data$TotalTrialNumber==useTrial]] = evS[data$Resp[data$TotalTrialNumber==useTrial]] + (useLRS*PES)
      }
    }
  }
  
  out=out+sum(log(pmax(tmp,1e-10)))
  out
}

## ---- Participant prior: each parameter ~ truncated normal(group mu, group sigma) ----
log.dens.prior=function(x,hyper,group){
  out=0
  for (p in names(x)) {
    out = out+dtnorm(x[p],hyper[paste(p,group,"mu",sep=".")],hyper[paste(p,group,"sigma",sep=".")],lower.bounds[p],upper.bounds[p],log=TRUE)
  }
  out
}

## ---- Hyper level: participants ~ N(mu,sigma); prior on mu (trunc. normal) and sigma (gamma) ----
log.dens.hyper=function(theta,phi,prior,p,use.groupings,group){
  out=0
  out = out+sum((dtnorm(theta[use.groupings==group],phi[paste(p,group,"mu",sep=".")],phi[paste(p,group,"sigma",sep=".")],lower.bounds[p],upper.bounds[p],log=TRUE))) +
    (dtnorm(phi[paste(p,group,"mu",sep=".")],prior$mu[1],prior$mu[2],lower.bounds[p],upper.bounds[p],log=TRUE)) + 
    (dgamma(phi[paste(p,group,"sigma",sep=".")],prior$sigma[1],prior$sigma[2],log=TRUE))
  out
}

## ---- DE-MCMC crossover proposal, participant level (one chain) ----
crossover=function(i,pars,use.theta,use.like,data,hyper,par.names,group){
  use.weight=use.like[i] + log.dens.prior(use.theta[i,],hyper[i,],group=group)
  gamma = 2.38/sqrt(2*length(pars))
  index=sample(c(1:n.chains)[-i],2,replace=F)
  theta=use.theta[i,]						
  theta[pars]=use.theta[i,pars] + gamma*(use.theta[index[1],pars]-use.theta[index[2],pars]) + runif(length(pars),-b,b)
  #  theta=matrix(theta,1,length(theta))
  prior.like=log.dens.prior(theta,hyper[i,],group=group)
  if (prior.like > -Inf & !(any(theta < lower.bounds)) & !(any(theta > upper.bounds))) {
    #print(theta)
    like=log.dens.like(theta,data,par.names=par.names)
  } else {
    like = -Inf
  }
  weight=like + prior.like
  if(!is.finite(weight))weight=-Inf
  if(runif(1) < exp(weight-use.weight)) {							
    use.theta[i,]=theta
    use.like[i]=like
  }
  c(use.like[i],use.theta[i,])
}

## ---- DE-MCMC crossover proposal, hyper (group) level ----
crossover_hyper=function(i,pars,use.theta,use.phi,prior,p,use.groupings,group){
  #require(msm)
  use.weight=log.dens.hyper(use.theta[i,],use.phi[i,pars],prior,p,use.groupings=use.groupings,group=group)
  gamma = 2.38/sqrt(2*length(pars))
  index=sample(c(1:n.chains)[-i],2,replace=F)
  phi=use.phi[i,]
  phi[pars]=use.phi[i,pars] + gamma*(use.phi[index[1],pars]-use.phi[index[2],pars]) + runif(length(pars),-b,b)
  #  phi=matrix(phi,1,length(phi))
  weight=log.dens.hyper(use.theta[i,],phi[pars],prior,p,use.groupings=use.groupings,group=group)
  if(!is.finite(weight))weight=-Inf
  if(runif(1) < exp(weight-use.weight)) use.phi[i,]=phi
  use.phi[i,]
}

## ---- DE-MCMC migration step, participant level (swaps states between chains) ----
migration.crossover=function(pars,use.theta,use.like,data,hyper,par.names,group){
  # migration step
  n.migration.chains=ceiling(runif(1,0,n.chains))
  use.chains=sample(1:n.chains,n.migration.chains)
  migration.use.weight=rep(NA,n.migration.chains)
  migration.weight=rep(NA,n.migration.chains)
  for (mi in 1:n.migration.chains) {
    migration.use.weight[mi]=use.like[use.chains[mi]] + log.dens.prior(use.theta[use.chains[mi],pars],hyper[use.chains[mi],],group=group)
    newChain = mi - 1
    if (newChain == 0) newChain = n.migration.chains
    migration.weight[mi]=use.like[use.chains[newChain]] + log.dens.prior(use.theta[use.chains[newChain],pars],hyper[use.chains[mi],],group=group)
    if(runif(1) < exp(migration.weight[mi]-migration.use.weight[mi])) {      				
      use.theta[use.chains[mi],]=use.theta[use.chains[newChain],]
      use.like[use.chains[mi]]=use.like[use.chains[newChain]]
    }
  }
  cbind(use.like,use.theta)
}

## ---- DE-MCMC migration step, hyper level ----
migration.crossover_hyper=function(pars,use.theta,use.phi,prior,p,use.groupings,group){
  # migration step
  n.migration.chains=ceiling(runif(1,0,n.chains))
  use.chains=sample(1:n.chains,n.migration.chains)
  migration.use.weight=rep(NA,n.migration.chains)
  migration.weight=rep(NA,n.migration.chains)
  for (mi in 1:n.migration.chains) {
    migration.use.weight[mi]=log.dens.hyper(use.theta[use.chains[mi],],use.phi[use.chains[mi],pars],prior,p=p,use.groupings=use.groupings,group=group)
    newChain = mi - 1
    if (newChain == 0) newChain = n.migration.chains
    migration.weight[mi]=log.dens.hyper(use.theta[use.chains[mi],],use.phi[use.chains[newChain],pars],prior,p=p,use.groupings=use.groupings,group=group)
    if(runif(1) < exp(migration.weight[mi]-migration.use.weight[mi])) {        			
      use.phi[use.chains[mi],pars]=use.phi[use.chains[newChain],pars]
    }
  }
  use.phi
}


## ---- Packages and parallel backend (cores hard-set to 40; adjust to your machine) ----
library(msm)
#library(extraDistr)
library(foreach)
library(doParallel)

registerDoParallel(cores=40)




##### Actual modelling




## ---- Model settings: condition-specific parameters, bounds, chain/iteration counts ----
## tau in [0,5]; weighting (wf), LR_M, LR_S in [0,1]. Hyper groups = 2 genders.
theta.names = c(paste("tau",conds,sep="."),
                paste("weighting",conds,sep="."),
                paste("LR_M",conds,sep="."),
                paste("LR_S",conds,sep="."))
start.points = c(rep(1,n.cond),
                 rep(0.5,n.cond),
                 rep(0.5,n.cond),
                 rep(0.5,n.cond))
lower.bounds = c(rep(0,n.cond),
                 rep(0,n.cond),
                 rep(0,n.cond),
                 rep(0,n.cond))
upper.bounds = c(rep(5,n.cond),
                 rep(1,n.cond),
                 rep(1,n.cond),
                 rep(1,n.cond))


n.pars=length(theta.names)
n.hpars=n.pars*2*2
n.chains=max(n.pars,4)*3
nmc=4000
burnin=1500

migration.start=600
migration.end=1100
migration.freq=24



b=.001

theta=array(NA,c(n.chains,n.pars,S,nmc))
phi=array(NA,c(n.chains,n.hpars,nmc))
weight=array(-Inf,c(nmc,n.chains,S))


colnames(theta) = theta.names
phi.names=paste(rep(theta.names,each=4),rep(rep(groups,2),each=2),c("mu","sigma"),sep=".")
colnames(phi) <- phi.names

names(lower.bounds) = names(upper.bounds) = theta.names





## ---- Initialise chains: draw participant start values until a finite likelihood,
## then initialise the group-level hyperparameters ----
for(i in 1:n.chains){
  temp=foreach(j=1:S, .packages=c("msm")) %dopar% {
    current.weight=weight[1,i,j]
    while (current.weight==-Inf) {
      current.thetas=rtnorm(n=n.pars,mean=start.points,sd=(start.points/5)+0.05,lower.bounds,upper.bounds)
      current.weight=log.dens.like(current.thetas,data=data[[j]],par.names=theta.names)
    }
    c(current.weight,current.thetas)
  }
  for (j in 1:S) {
    theta[i,,j,1]=temp[[j]][2:(n.pars+1)]
    weight[1,i,j]=temp[[j]][1]
  }
  
  tmp=grep("tau",phi.names)
  phi[i,tmp,1]=rtnorm(n=length(tmp),mean=1,sd=3,0,5)
  tmp=grep("weighting",phi.names)
  phi[i,tmp,1]=rtnorm(n=length(tmp),mean=0.5,sd=0.3,0,1)
  tmp=grep("LR",phi.names)
  phi[i,tmp,1]=rtnorm(n=length(tmp),mean=0.5,sd=0.3,0,1)
  
  tmp=grep("sigma",phi.names)
  phi[i,tmp,1]=rtnorm(n=length(tmp),mean=1,sd=1,0.2,Inf)
}


## ---- Hyperpriors for each parameter (group mean mu, group sd sigma) ----
prior=list()

tmp=grep("tau",theta.names,value=TRUE)
for (n in 1:length(tmp)) {
  tmp2=tmp[n]
  prior[[tmp2]]=list(mu=c(1,3),sigma=c(1,1))
}

tmp=grep("weighting",theta.names,value=TRUE)
for (n in 1:length(tmp)) {
  tmp2=tmp[n]
  prior[[tmp2]]=list(mu=c(0.5,0.2),sigma=c(1,1))
}

tmp=grep("LR",theta.names,value=TRUE)
for (n in 1:length(tmp)) {
  tmp2=tmp[n]
  prior[[tmp2]]=list(mu=c(0.5,0.2),sigma=c(1,1))
}




## ---- Output file for the full posterior ----
savefile=paste("FIT_HIER_RL_M2OUT_2hyperSepUpdate_JuditMixed.Rdata",sep="")

## ---- MAIN DE-MCMC LOOP: update hyper level then participant level each iteration
## (with periodic migration); checkpoint every 100 iterations ----
for(i in 2:nmc){
  if (i %% 200 == 0) cat(" ",round((i/nmc)*100,0),"%")
  if (i %% 100 == 0) save.image(savefile)
  phi[,,i]=phi[,,i-1]
  rand.samp=sample(1:n.chains,n.chains)
  for (p in theta.names) {
    which.theta=match(x=p,table=theta.names)
    for (group in groups) {
      which.phi=grep(paste(p,".",group,".",sep=""),phi.names,value=TRUE)
      if (i %% migration.freq == 0 & i > migration.start & i < migration.end) {
        phi[,,i]=migration.crossover_hyper(pars=which.phi,use.theta=theta[rand.samp,which.theta,,i-1],use.phi=phi[,,i],prior=prior[[p]],p=p,use.groupings=group.perSub,group=group)
      } else {
        phi[,,i]=t(sapply(1:n.chains,crossover_hyper,pars=which.phi,use.theta=theta[rand.samp,which.theta,,i-1],use.phi=phi[,,i],prior=prior[[p]],p=p,use.groupings=group.perSub,group=group))
      }
    }
  }
  rand.samp=sample(1:n.chains,n.chains)
  hyper=phi[rand.samp,,i]
  
  
  if (i %% migration.freq == 0 & i > migration.start & i < migration.end) {
    temp=foreach(j=1:S, .packages=c("msm")) %dopar% migration.crossover(pars=1:n.pars,use.theta=theta[,,j,i-1],use.like=weight[i-1,,j],data=data[[j]],hyper=hyper,par.names=theta.names,group=group.perSub[j])
  } else {
    temp=foreach(j=1:S, .packages=c("msm")) %dopar% t(sapply(1:n.chains,crossover,pars=1:n.pars,use.theta=theta[,,j,i-1],use.like=weight[i-1,,j],data=data[[j]],hyper=hyper,par.names=theta.names,group=group.perSub[j]))
  }
  
  for(j in 1:S){
    weight[i,,j]=temp[[j]][,1]
    theta[,,j,i]=temp[[j]][,2:(n.pars+1)]
  }
}


## ---- Drop burn-in, then save posterior + metadata ----
theta=theta[,,,burnin:nmc]
phi=phi[,,burnin:nmc]
weight=weight[burnin:nmc,,]


save(theta,phi,weight,data,S,burnin,nmc,n.chains,theta.names,
     nBlocks,nTrialsPerBlock,group.perSub,groups,n.group,conds,n.cond,
     file=savefile)



## ---- Convergence diagnostics: R-hat per parameter ----
library(rstan)

theta.rhats=apply(theta,2:3,function(x) Rhat(t(x)))
phi.rhats=apply(phi,2,function(x) Rhat(t(x)))
weight.rhats=apply(weight,3,Rhat)


save(theta.rhats,phi.rhats,weight.rhats,file=paste("RHATS_",savefile,sep=""))


