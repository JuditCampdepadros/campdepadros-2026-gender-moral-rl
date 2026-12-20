# =============================================================================
# parser_mixedData.R
#
# Builds the Experiment 2 (within-subjects / mixed) model input from the
# trial-level choice data. Same per-participant trial structure as the between
# parser, but also stores the target condition per trial (Cond), since the mixed
# model uses condition-specific parameters.
#
# INPUT : conflict_within_subs.csv  (sub, gender, condition, blockNr, trialNr,
#         block_order, choice, rt, f_money, f_shock, ...)
# OUTPUT: parsedData_JuditMixed.Rdata
#
# 36 blocks (12 per target x 3 targets) x 10 trials, indexed by block_order.
# Outcomes coded +1 / -1 as in the between parser.
# =============================================================================

rm(list=ls())

## ---- Read the trial-level choice data (long format) ----
tmp=read.csv("conflict_within_subs.csv")

subs=sort(as.numeric(unique(tmp$sub)))
S=length(subs)

## ---- Task structure: 36 blocks (12 per target x 3 targets) x 10 trials ----
nBlocks=36
nTrialsPerBlock=10
nTrials=nBlocks*nTrialsPerBlock


data=NULL
group.perSub=NULL

## ---- Target conditions and gender groups ----
conds=sort(unique(tmp$condition))
n.cond=length(conds)
groups=sort(unique(tmp$gender))
n.group=length(groups)

## ---- One per-participant trial list; also records target (Cond) per trial ----
for (s in 1:S) {
  cat(s," ")
  
  data[[s]]=list(Resp=rep(NA,nTrials),Time=rep(NA,nTrials),Cond=rep(NA,nTrials),
                 OutcomeM=rep(NA,nTrials),OutcomeS=rep(NA,nTrials),
                 TotalTrialNumber=rep(-1,nTrials))
  
  group.perSub[s]=tmp$gender[subs[s]==tmp$sub][1]
  
  for (i in 1:nBlocks) {
    for (j in 1:nTrialsPerBlock) {
      currIndex=which(subs[s]==tmp$sub & i==tmp$block_order & j==tmp$trialNr)
      if (length(currIndex)>0) {
        useCurrTrial=(((i-1)*nTrialsPerBlock)+j)
        data[[s]]$TotalTrialNumber[useCurrTrial]=useCurrTrial
        currIndex=which(subs[s]==tmp$sub & i==tmp$block_order & j==tmp$trialNr)
        if (length(currIndex) != 1) stop("Indexing Error")
        data[[s]]$Resp[useCurrTrial]=as.numeric(tmp$choice[currIndex])
        data[[s]]$Time[useCurrTrial]=as.numeric(tmp$rt[currIndex])/1000
        data[[s]]$Cond[useCurrTrial]=as.character(tmp$condition[currIndex])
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
     conds,n.cond,groups,n.group,
     file=paste("parsedData_JuditMixed.Rdata",sep=""))


