# =============================================================================
# parser_betweenData.R
#
# Builds the Experiment 1 (between-subjects) model input from the trial-level
# choice data: reshapes the long CSV into one per-participant list of trials
# (Resp, OutcomeM, OutcomeS, trial index) that the between model script loads.
#
# INPUT : conflict_between_subs.csv  (sub, gender, condition, blockNr, trialNr,
#         choice, rt, f_money, f_shock, ...)
# OUTPUT: parsedData_JuditBetween.Rdata
#
# Outcomes are coded +1 / -1: OutcomeM = money received (f_money==1),
#   OutcomeS = shock avoided (f_shock==0); 0 is then recoded to -1.
# =============================================================================

rm(list=ls())

## ---- Read the trial-level choice data (long format) ----
tmp=read.csv("conflict_between_subs.csv")

subs=sort(as.numeric(unique(tmp$sub)))
S=length(subs)

## ---- Task structure: 12 blocks x 10 trials ----
nBlocks=12
nTrialsPerBlock=10
nTrials=nBlocks*nTrialsPerBlock


data=NULL
group.perSub=NULL
group.perSub1=NULL
group.perSub2=NULL

## ---- Group labels: the 6 gender x condition cells ----
groups=paste(rep(sort(unique(tmp$gender)),each=3),
         rep(sort(unique(tmp$condition)),2),sep="_")
n.group=length(groups)

## ---- One per-participant trial list; absent trials stay -1 (skipped by the model) ----
for (s in 1:S) {
  cat(s," ")
  
  data[[s]]=list(Resp=rep(NA,nTrials),Time=rep(NA,nTrials),
                 OutcomeM=rep(NA,nTrials),OutcomeS=rep(NA,nTrials),
                 TotalTrialNumber=rep(-1,nTrials))
  
  group.perSub[s]=paste(tmp$gender[subs[s]==tmp$sub][1],
                        tmp$condition[subs[s]==tmp$sub][1],
                        sep="_")
  
  group.perSub1[s]=tmp$gender[subs[s]==tmp$sub][1]
  group.perSub2[s]=tmp$condition[subs[s]==tmp$sub][1]
  
  for (i in 1:nBlocks) {
    for (j in 1:nTrialsPerBlock) {
      currIndex=which(subs[s]==tmp$sub & i==tmp$blockNr & j==tmp$trialNr)
      if (length(currIndex)>0) {
        useCurrTrial=(((i-1)*nTrialsPerBlock)+j)
        data[[s]]$TotalTrialNumber[useCurrTrial]=useCurrTrial
        currIndex=which(subs[s]==tmp$sub & i==tmp$blockNr & j==tmp$trialNr)
        if (length(currIndex) != 1) stop("Indexing Error")
        data[[s]]$Resp[useCurrTrial]=as.numeric(tmp$choice[currIndex])
        data[[s]]$Time[useCurrTrial]=as.numeric(tmp$rt[currIndex])/1000
        data[[s]]$OutcomeM[useCurrTrial]=as.numeric(tmp$f_money[currIndex]==1)
        data[[s]]$OutcomeS[useCurrTrial]=as.numeric(tmp$f_shock[currIndex]==0)
      }
    }
  }
  ## ---- Recode outcomes to +1 / -1 ----
  data[[s]]$OutcomeM[data[[s]]$OutcomeM==0]=-1
  data[[s]]$OutcomeS[data[[s]]$OutcomeS==0]=-1
}

## ---- Save the structure the model script loads ----
save(data,S,subs,nBlocks,nTrialsPerBlock,group.perSub,
     groups,n.group,group.perSub1,group.perSub2,
     file=paste("parsedData_JuditBetween.Rdata",sep=""))


