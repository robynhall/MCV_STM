#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
#   Title: MCV STM - model
#   Author: Robyn Hall & Max De Kantzow
#   Contact: robyn@viroepivet.com.au
#   Version: 2.1
#   Date: 14 Oct 2025
#   Notes: Final epi units, revised RR categories. BS = fixed if larvae == N
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#### .....................set up workspace..................... ####
library(tidyverse)
library(mc2d)
library(epiR)
# library(RSurveillance)

rm(list = ls()) # clean environment
systime <- "03a.qPCRonpassive" # set output folder name if don't want to use systime
# systime <- str_sub(str_replace_all(Sys.time(),":",""),end = -8L) # create unique output folder filename to prevent overwriting results
comment <- "P_PCR = 100% fixed" # add a comment explaining the scenario details
# setwd("G:/Shared drives/Jobs/DAWR DAFF/DAF-ADS-23 Australia’s aquatic animal disease surveillance system STM/Phase 2 MCV/4_Analysis/MCV_STM") # set working directory
start.time<- proc.time()[3] # to keep track of time

source("./scripts/functions.R") # import useful functions
source("./scripts/adj_risk_sim.R")
source("./scripts/freedom_functions_2.R")
source("./scripts/freedom_functions_1.R")

set.seed(99) # set same random seed

# general model inputs
inputs <- read.csv("./model_data/inputs_other.csv") # read in general inputs

# extract general inputs
larvae <- inputs[inputs[,1] == "larvae", 2]
prior<- as.numeric(inputs[inputs[,1] == "Prior", 2])
pintro <- as.numeric(inputs[inputs[,1] == "Pintro", 2])
pstarh<- as.numeric(inputs[inputs[,1] == "PstarH", 2]) # pond-level design prevalence. make sure at least 1 infected pond e.g. 1/N_ponds
pstara<- as.numeric(inputs[inputs[,1] == "PstarA", 2]) # animal-level design prevalence
target.pfree<- as.numeric(inputs[inputs[,1] == "target.pfree", 2:3])
its <- as.numeric(inputs[inputs[,1] == "its", 2]) # set number of iterations
pc <- c(0, 0.025, 0.05, 0.5, 0.95, 0.975, 1) # percentiles to be calculated for summary statistics
summary.names<- c("Minimum", paste0(pc[2:3]*100, "% percentile"),"Median", # labels for percentiles for summary statistics
                  paste0(pc[5:6]*100, "% percentile"), "Maximum",
                  "Mean", "Standard deviation", "NA", "Count")
risknames <- c("Risk-based","Non-risk-based")

# parameter inputs
dist <- read.csv("./model_data/input_params.csv") %>% # read in parameter inputs
  dplyr::select(1:5)

# draw values from parameter distributions
se.pcr1.par<- dist[dist[,1] == "Se_PCR1", 3:5] # PCR1 sensitivity (pert) clinical
se.pcr2.par<- dist[dist[,1] == "Se_PCR2", 3:5] # PCR2 sensitivity (pert) clinical
se.pcr1b.par<- dist[dist[,1] == "Se_PCR1b", 3:5] # PCR1 sensitivity (pert) subclinical
se.pcr2b.par<- dist[dist[,1] == "Se_PCR2b", 3:5] # PCR2 sensitivity (pert) subclinical
se.histoa.par<- dist[dist[,1] == "Se_histoa", 3:5] # histo sensitivity (pert) clinical
se.histob.par<- dist[dist[,1] == "Se_histob", 3:5] # histo sensitivity (pert) subclinical
pop_BS <- dist[dist[,1] == "pop_BS", 3:4] # if BS pop size is unknown for a premises, draw from this unif dist
pop_GO <- dist[dist[,1] == "pop_GO", 3:4] # if GO pop size is unknown for a premises, draw from this unif dist
dist.vals <- array(NA, dim = c(its, length(dist$label)))
colnames(dist.vals) <- dist$label
dist.types<- c("beta", "pert", "unif", "fixed")
for (i in 1:length(dist$label)) {
  if (dist$dist[i] == "beta") {
    dist.vals[,i]<- rbeta(its, dist$Par1[i], dist$Par2[i])
  } else if (dist$dist[i] == "pert") {
    dist.vals[,i]<- mc2d::rpert(its, dist$Par1[i], dist$Par2[i], dist$Par3[i])
  } else if (dist$dist[i] == "unif") {
    dist.vals[,i]<- runif(its, dist$Par1[i], dist$Par2[i])
  } else if (dist$dist[i] == "fixed") {
    dist.vals[,i]<- dist$Par1[i]
  } else {
    dist.vals[,i]<- NA
  }
}
dist.vals <- as.data.frame(dist.vals)
if (inputs$Par1[inputs$Input == "larvae"] == "N") {dist.vals[,"RR_BS"] <- 1} # if larvae are not included, then make BS the fixed group
rm(dist, dist.types, i)

#### ..................PPr and AR..................... ####
# calculate population numbers and stratified proportions by farm and fish group
# ARi = RRi / Σ (RRi × PPri)
# farm breakdown
N2 <- read.csv("./model_data/units_sampling_data.csv") %>%
  dplyr::select(c(1:5)) %>%
  mutate(fishGroup = str_extract(Farm.ID, "(?<=\\.)[A-Za-z]+"),
         combinedGroup = paste(System, fishGroup, sep = "_"))

# remove larvae if not required
if (larvae == "N") {N2 <- N2 %>%
  filter(fishGroup != "L")}

N <- N2 %>%
  group_by(System, fishGroup) %>%
  summarise(n_units = n())

# get sector details for general reference
systems<- levels(factor(N$System))
nsystems<- length(systems)
fishgp<- levels(factor(N$fishGroup))
nfishgp<- length(fishgp)
combinedgp <- sort(levels(factor(N2$combinedGroup)))
ncombinedgp <- length(combinedgp)

# population proportion by farms
ppr.system <- N %>%
  group_by(System) %>%
  summarise(ppr.system = sum(n_units, na.rm = T)/sum(N$n_units, na.rm = T)) %>%
  arrange(System)
# check
ppr.system %>%
  rbind(colSums(.[2])) %>%
  print(n = 1000)

# population proportion by fish group by system
ppr.fish  <- expand_grid(System = systems, fishGroup = fishgp) %>%
  left_join(N, by = c("System","fishGroup")) %>%
  mutate(n_units = ifelse(is.na(n_units),0,n_units)) %>%
  group_by(System, fishGroup) %>%
  summarise(n = sum(n_units, na.rm = T)) %>%
  mutate(ppr.fish  = n/sum(n, na.rm = T)) %>%
  arrange(System) # check this - may be just fish group

# AR by system
rr.system <- array(0, dim = c(its, nsystems))
colnames(rr.system)<- systems # label columns
for(i in 1:nsystems){
  id <- systems[i]
  rr.system[,id] <- dist.vals[,paste("RR_", id, sep = "")]
}
if (!all(colnames(rr.system) == ppr.system$System)) {
  message("WARNING ERROR: Column names do not match: AR by system!")
  # Prompt user to press Y to continue
  response <- readline("Press 'Y' to continue or any other key to stop: ")
  if (toupper(response) != "Y") {
    stop("Process terminated by user.")
  }
}

ar.system<- adj.risk.sim(rr.system, ppr.system$ppr.system)
rm(i,id)

# AR by fish group within systems
rr.fish<- dist.vals[,which(colnames(dist.vals) == "RR_BS"):which(colnames(dist.vals) == "RR_GO")] %>%
  dplyr::select(paste0("RR_",fishgp)) # reorder so that cols are alphabetic i.e. same as colnames(ar.fish) below

ar.fish<- array(0, dim = c(its, nfishgp, nsystems)) # set up results array
colnames(ar.fish)<- fishgp # label columns
dimnames(ar.fish)[[3]]<- systems # label dimension 3

for (i in 1:nsystems) { # calculate adjusted risk for each fish group within each system
  id <- systems[i]
  ar.fish[,,id] <- as.matrix(adj.risk.sim(rr.fish, ppr.fish$ppr.fish[ppr.fish$System == id]))
}
rm(i,id)
#### .....................EPI..................... ####
# EPI = pstarH x AR

epi<- array(0, dim = c(its, ncombinedgp, 4))# set up results array
colnames(epi) <- combinedgp # label columns
dimnames(epi)[[3]]<- c("Adj.risk.system", "Adj.risk.fish", "Adj.risk.combined", "EPI") # label dimension 3
for (i in 1:nsystems) { # for each system
  for (j in 1:nfishgp) { # for each fish group
    id1 <- systems[i]
    id2 <- fishgp[j]
    if (paste0(id1,"_",id2) %in% unique(N2$combinedGroup)) {
      epi[,paste0(id1,"_",id2),1]<- ar.system[, id1] # ar system 
      epi[,paste0(id1,"_",id2),2]<- ar.fish[,id2, id1] # ar fish
      epi[,paste0(id1,"_",id2),3]<- epi[,paste0(id1,"_",id2),1] * epi[,paste0(id1,"_",id2),2]
    }
  }
}
epi[,,4]<- epi[,,3] * pstarh # EPI = pstarH x AR

# check that still adds up to pstar
round(sum(epi[1,,4]*N$n_units/sum(N$n_units), na.rm = T),10) == pstarh # should be TRUE (minus rounding issues)
# check epi < 1
ifelse(length(which(epi[,,4] > 1)) == 0,"OK","Problem")
rm(i,j)

#### .....................Surveillance components..................... #### 
#### passive surveillance histo - Component 1 ####
# get column numbers for start of passive surveillance probabilities
passive<- c(which(colnames(dist.vals) == "P_CS_Present"), which(colnames(dist.vals) == "P_Samp"))

# probability of testing (multiplied along the passive scenario tree)
p.tested<- apply(dist.vals[,passive[1]:passive[2]], FUN = prod, MARGIN = 1) # multiply across scenario tree for passive

# DSe: histo
# probability that one or more samples test positive: P(x ≥ 1) = 1 – (1 – USe)^n
# USe = combination of testing methodologies if more than one are used e.g. CS, ELISA, PCR
# passive surveillance suggests fish is clinical when submitted for testing
p.pos.histo<- array(0, dim = c(its, nfishgp)) # set up results array
colnames(p.pos.histo)<- fishgp # label columns

p.pos.histo[,"BS"]<- 1-(1 - dist.vals[,"Se_histoa"] * dist.vals[,"P_inf"])^round(dist.vals[,which(colnames(dist.vals) == "n_samp_BS")],0) # probability >=1 samples test positive
p.pos.histo[,"GO"]<- 1-(1 - dist.vals[,"Se_histoa"] * dist.vals[,"P_inf"])^round(dist.vals[,which(colnames(dist.vals) == "n_samp_GO")],0) # probability >=1 samples test positive
if (larvae == "Y") p.pos.histo[,"L"]<- 1-(1 - dist.vals[,"Se_histoa"] * dist.vals[,"P_inf"])^round(dist.vals[,which(colnames(dist.vals) == "n_samp_L")],0) # probability >=1 samples test positive
p.pos.histo[,"N"]<- 1-(1 - dist.vals[,"Se_histoa"] * dist.vals[,"P_inf"])^round(dist.vals[,which(colnames(dist.vals) == "n_samp_N")],0) # probability >=1 samples test positive

seh.passive.histo <- p.tested * dist.vals[,"P_histo"] * p.pos.histo # SeH by sector for passive surveillance histo


# calculate pneg, postpinf and cse for passive histo
passive.histo.results<- array(0, dim = c(its, 3, ncombinedgp, 2)) # set up results array
colnames(passive.histo.results)<- c("seh_passive", "p_neg", "post_p_inf") # label columns
dimnames(passive.histo.results)[[3]] <- combinedgp
dimnames(passive.histo.results)[[4]]<- risknames # label dimension 4

for (x in 1:ncombinedgp) { # for each risk strata
  gp <- str_extract(combinedgp[x], "(?<=_)[A-Za-z]+")
  id <- combinedgp[x]
  # seh for strata (rb and non-rb)
  passive.histo.results[, 1, id,]<- seh.passive.histo[,gp] # seh calculated above, p.tested * p.pos
  # pneg for strata rb
  passive.histo.results[, 2, id, 1]<- (1 - passive.histo.results[, 1, id, 1])^(as.numeric(N[x, "n_units"]) * epi[,id,4]) # pneg rb
  # posterior probability of a pond being infected (rb): PostP(infected) = 1 – (1 – EPIs)/(1 – EPIs × SeHs)
  passive.histo.results[, 3, id, 1]<- 1-(1-epi[,id,4])/(1-epi[,id,4]*passive.histo.results[, 1, id, 1]) # postpinf rb
  # pneg and postpinf for strata non-risk-based
  passive.histo.results[, 2, id, 2]<- (1 - passive.histo.results[, 1, id, 2])^(as.numeric(N[x, "n_units"]) * pstarh) # pneg nrb
  passive.histo.results[, 3, id, 2]<- 1-(1-pstarh)/(1-pstarh*passive.histo.results[, 1, id, 2]) # postpinf nrb
}
rm(x)

#### passive surveillance PCR - Component 2 ####

# DSe: pcr
# probability that one or more samples test positive: P(x ≥ 1) = 1 – (1 – USe)^n
# USe = combination of testing methodologies if more than one are used e.g. CS, ELISA, PCR
p.pos.pcr<- array(0, dim = c(its, nfishgp)) # set up results array
colnames(p.pos.pcr)<- fishgp # label columns

p.pos.pcr[,"BS"]<- 1-(1 - (1-(1-dist.vals[,"Se_PCR1"])*(1-dist.vals[,"Se_PCR2"])) * dist.vals[,"P_inf"])^round(dist.vals[,which(colnames(dist.vals) == "n_samp_BS")],0) # probability >=1 samples test positive
p.pos.pcr[,"GO"]<- 1-(1 - (1-(1-dist.vals[,"Se_PCR1"])*(1-dist.vals[,"Se_PCR2"])) * dist.vals[,"P_inf"])^round(dist.vals[,which(colnames(dist.vals) == "n_samp_GO")],0) # probability >=1 samples test positive
if (larvae == "Y") p.pos.pcr[,"L"]<- 1-(1 - (1-(1-dist.vals[,"Se_PCR1"])*(1-dist.vals[,"Se_PCR2"])) * dist.vals[,"P_inf"])^round(dist.vals[,which(colnames(dist.vals) == "n_samp_L")],0) # probability >=1 samples test positive
p.pos.pcr[,"N"]<- 1-(1 - (1-(1-dist.vals[,"Se_PCR1"])*(1-dist.vals[,"Se_PCR2"])) * dist.vals[,"P_inf"])^round(dist.vals[,which(colnames(dist.vals) == "n_samp_N")],0) # probability >=1 samples test positive

seh.passive.pcr <- p.tested * dist.vals[,"P_PCR"] * p.pos.pcr # SeH by sector for passive surveillance pcr

# calculate pneg, postpinf and cse for passive pcr
passive.pcr.results<- array(0, dim = c(its, 3, ncombinedgp, 2)) # set up results array
colnames(passive.pcr.results)<- c("seh_passive", "p_neg", "post_p_inf") # label columns
dimnames(passive.pcr.results)[[3]] <- combinedgp
dimnames(passive.pcr.results)[[4]]<- risknames # label dimension 4

for (x in 1:ncombinedgp) { # for each risk strata
  gp <- str_extract(combinedgp[x], "(?<=_)[A-Za-z]+")
  id <- combinedgp[x]
  # seh for strata (rb and non-rb)
  passive.pcr.results[, 1, id,]<- seh.passive.pcr[,gp] # seh calculated above, p.tested * p.pos
  # pneg for strata rb
  passive.pcr.results[, 2, id, 1]<- (1 - passive.pcr.results[, 1, id, 1])^(as.numeric(N[x, "n_units"]) * passive.histo.results[, 3, id, 1]) # pneg rb, use postpinf from C1 instead of epiid
  # posterior probability of a pond being infected (rb): PostP(infected) = 1 – (1 – EPIs)/(1 – EPIs × SeHs)
  passive.pcr.results[, 3, id, 1]<- 1-(1-passive.histo.results[, 3, id, 1])/(1-passive.histo.results[, 3, id, 1]*passive.pcr.results[, 1, id, 1]) # postpinf rb
  # pneg and postpinf for strata non-risk-based
  passive.pcr.results[, 2, id, 2]<- (1 - passive.pcr.results[, 1, id, 2])^(as.numeric(N[x, "n_units"]) * passive.histo.results[, 3, id, 2]) # pneg nrb, use postpinf from C1 instead of pstarh
  passive.pcr.results[, 3, id, 2]<- 1-(1-passive.histo.results[, 3, id, 2])/(1-passive.histo.results[, 3, id, 2]*passive.pcr.results[, 1, id, 2]) # postpinf nrb
}
rm(x)

#### active surveillance with histo - Component 3 ####
# read in the sampling units 
units <- N2 %>%
  dplyr::select(-c(System,fishGroup)) %>%
  mutate(sehmin = 0, # create blank columns
         sehml = 0,
         sehmax = 0,
         sph = 0, 
         Animals_tested_histo = ceiling(Animals_tested_histo),
         Animals_tested_PCR = ceiling(Animals_tested_PCR))
tmp1 <- as.character(ceiling(runif(length(N2$Animals_in_unit[N2$Animals_in_unit == "pert" & str_detect(N2$Farm.ID,"BS")]), # number of farms that need pop size estimated 
                                   as.numeric(pop_BS[1]-1), as.numeric(pop_BS[2])))) # if BS pop size is unknown, draw from unif distribution based on inputs. chr because it has to still deal with Inf
tmp2 <- as.character(ceiling(runif(length(N2$Animals_in_unit[N2$Animals_in_unit == "pert" & str_detect(N2$Farm.ID,"GO")]), # number of farms that need pop size estimated 
                                   as.numeric(pop_GO[1]-1), as.numeric(pop_GO[2])))) # if GO pop size is unknown (indoor systems because outdoor is inf), draw from unif distribution based on inputs. chr because it has to still deal with Inf
units$Animals_in_unit[units$Animals_in_unit == "pert" & str_detect(units$Farm.ID,"BS")] <- tmp1 # update animals in unit based on unif dis
units$Animals_in_unit[units$Animals_in_unit == "pert" & str_detect(units$Farm.ID,"GO")] <- tmp2 # update animals in unit based on unif dis
units$Animals_in_unit <- as.numeric(units$Animals_in_unit)
rm(tmp1,tmp2)

# sensitivity and specificity, design prevalence are as specified in inputs, while pond size and number tested are extracted from input data
for (i in 1:nrow(units)) { 
  units[i,which(colnames(units) == "sph")]<- sph.binom(n = units$Animals_tested_histo[i], sp = 1) # calculate binomial SpH using RSurveillance. sp = 1 because follow up testing of any positives
  # units[i,which(colnames(units) == "sph")]<- rsu.spp.rs(n = units$Animals_tested_histo[i], sp.u = 1) # alternative: calculate binomial SpH using epiR
  for(x in 1:3){ # for min, ml, max SeH params
    # s<- sep.freecalc(N = units$Animals_in_unit[i], n = units$Animals_tested_histo[i], se = se.histob.par[x], sp = 1, pstar = pstara) # alternative: use freecalc to calculate SeH min/ml/max. RSurveillance. This is slower. generally only beneficial if need to include sp.
    # s<- rsu.sep.rsfreecalc(N = units$Animals_in_unit[i], n = units$Animals_tested_histo[i], se.u = se.histob.par[x], sp.u = 1, pstar = pstara) # alternative: use freecalc to calculate SeH min/ml/max. epiR
    # s <- 1-(1- se.histob.par[x] * units$Animals_tested_histo[i] / units$Animals_in_unit[i]) ^ (pstara * units$Animals_in_unit[i]) # alternative: hypergeometric. 
    if (is.infinite(units$Animals_in_unit[i])) {
      s<- rsu.sep.rs(n = units$Animals_tested_histo[i], se.u = as.numeric(se.histob.par[x]), pstar = pstara) # binomial if N isn't known (i.e. Inf). active surveillance = healthy animals 
    } else {
      s<- rsu.sep.rs(N = units$Animals_in_unit[i], n = units$Animals_tested_histo[i], se.u = as.numeric(se.histob.par[x]), pstar = pstara) # hypergeometric (same as above), faster than freecalc
    }
    units[i,which(colnames(units) == "sehmin")+x-1]<-s # copy to results array
  } # close SeH calculations
} # close SeH and SpH calculations
write.csv(units, "./model_data/SeH_active_histo.csv", row.names = F) # write output file
rm(i,x,s)

# get Seh and Sph values (across x iterations) for each unit 
seh.active.histo <- array(NA, dim = c(its, length(units$Farm.ID))) # set up results array
colnames(seh.active.histo) <- units$Farm.ID # label columns
for (i in 1:length(units$Farm.ID)) { # for each epi unit
  seh.active.histo[,i]<- mc2d::rpert(its, units$sehmin[i], units$sehml[i], units$sehmax[i]) # draw from seh distribution
}
rm(i)

# set up results arrays for pneg and seh(active.histo) by risk strata (risk strata = fish group within farm)
p.neg.histo<- array(0, dim = c(its, ncombinedgp, 2)) # set up results array
colnames(p.neg.histo)<- combinedgp # label columns
dimnames(p.neg.histo)[[3]]<- risknames # label dimension 3
seh.strata.histo<- array(0, dim = c(its, ncombinedgp)) # set up results array
colnames(seh.strata.histo)<- combinedgp # label columns
postpinf.histo <- array(0, dim = c(its, ncombinedgp,2)) # set up results array
colnames(postpinf.histo)<- combinedgp # label columns
dimnames(postpinf.histo)[[3]]<- risknames # label dimension 3

# calculate pneg (active histo) by risk strata
for (i in 1:ncombinedgp) { # for each risk strata
  id <- combinedgp[i]
  dat<- seh.active.histo[, str_detect(units$combinedGroup,id)] # subset data
  # Mean herd sensitivity is calculated for each risk stratum
  if(is.null(ncol(dat)) == T) {
    seh.strata.histo[,id]<- dat # if only 1 epi unit in the strata
  } else {seh.strata.histo[,id]<- apply(dat, FUN = mean, MARGIN = 1, na.rm = F) # mean seh for risk strata if >1 epi unit, if any NAs happen to get through, want to include these
  }
  h<- length(units$Farm.ID[str_detect(units$combinedGroup, id) & units$Animals_tested_histo >0]) # number of units tested in risk strata
  H<- ppr.fish$n[str_detect(paste0(ppr.fish$System,"_",ppr.fish$fishGroup), id)] # total number of units in risk strata
  # pneg = (1-sehavg * h/H)^(epih * H) ; where epih*H = expected # of infected units in a population
  # h = number of units tested, H = number of units in the population (in the sector)
  p.neg.histo[, id, 1]<- (1 - seh.strata.histo[,id] * h / H)^(H * passive.pcr.results[, 3, id, 1]) # rb, use ppostinf from C2 instead of epi/pstarh
  p.neg.histo[, id, 2]<- (1 - seh.strata.histo[,id] * h / H)^(H * passive.pcr.results[, 3, id, 2]) # nrb, use ppostinf from C2 instead of epi/pstarh
  print(paste(id,"=", h/H, sep = " ")) # check to see proportion of units tested per sector.
  # postpinf (rb): PostP(infected) = 1 – (1 – EPIs)/(1 – EPIs × SeHs)
  postpinf.histo[,id,1] <- 1-(1-passive.pcr.results[, 3, id, 1])/(1-passive.pcr.results[, 3, id, 1]*seh.strata.histo[,i]) # postpinf rb, use ppostinf from C2 instead of epi/pstarh
  postpinf.histo[,id,2] <- 1-(1-passive.pcr.results[, 3, id, 2])/(1-passive.pcr.results[, 3, id, 2]*seh.strata.histo[,i]) # postpinf nrb, use ppostinf from C2 instead of epi/pstarh
}
rm(i,id,dat,h,H)

#### active surveillance with PCR - Component 4 ####
# read in the sampling units 
units <- read.csv("./model_data/SeH_active_histo.csv") %>% # read in the file created above but replace the seh cols ready for pcr data
  mutate(sehmin = 0, # create blank columns
         sehml = 0,
         sehmax = 0,
         sph = 0)

# for alternative scenario 4
if (str_detect(systime, "04.")) {
sampled_farms <- sample(grep("\\.N|\\.GO", units$Farm.ID), 7)
units$Animals_tested_PCR[sampled_farms] <- 3
}

# sensitivity and specificity, design prevalence are as specified in inputs, while unit size and number tested are extracted from input data
for (i in 1:nrow(units)) { 
  units[i,which(colnames(units) == "sph")]<- sph.binom(n = units$Animals_tested_PCR[i], sp = 1) # calculate binomial SpH using RSurveillance. sp = 1 because follow up testing of any positives
  # units[i,which(colnames(units) == "sph")]<- rsu.spp.rs(n = units$Animals_tested_PCR[i], sp.u = 1) # alternative: calculate binomial SpH using epiR
  for(x in 1:3){ # for min, ml, max SeH params
    # when testing for PCR, both PCRs need to be done on the same animal. Only if negative on both is an animal negative for MCVs. Thus, parallel testing.
    # s<- sep.freecalc(N = units$Animals_in_unit[i], n = units$Animals_tested_PCR[i], se = 1-(1-se.pcr1b.par[x])*(1-se.pcr2b.par[x]), sp = 1, pstar = pstara) # alternative: use freecalc to calculate SeH min/ml/max. RSurveillance. This is slower. generally only beneficial if need to include sp.
    # s<- rsu.sep.rsfreecalc(N = units$Animals_in_unit[i], n = units$Animals_tested_PCR[i], se.u = 1-(1-se.pcr1b.par[x])*(1-se.pcr2b.par[x]), sp.u = 1, pstar = pstara) # alternative: use freecalc to calculate SeH min/ml/max. epiR
    # s <- 1-(1- (1-(1-se.pcr1b.par[x])*(1-se.pcr2b.par[x])) * units$Animals_tested_PCR[i] / units$Animals_in_unit[i]) ^ (pstara * units$Animals_in_unit[i]) # alternative: hypergeometric. 
    if (is.infinite(units$Animals_in_unit[i])) {
      s<- rsu.sep.rs(n = units$Animals_tested_PCR[i], se.u = as.numeric(1-(1-se.pcr1b.par[x])*(1-se.pcr2b.par[x])), pstar = pstara) # binomial if N isn't known (i.e. Inf)
    } else {
      s<- rsu.sep.rs(N = units$Animals_in_unit[i], n = units$Animals_tested_PCR[i], se.u = as.numeric(1-(1-se.pcr1b.par[x])*(1-se.pcr2b.par[x])), pstar = pstara) # hypergeometric (same as above), faster than freecalc
    }
    units[i,which(colnames(units) == "sehmin")+x-1]<-s # copy to results array
  } # close SeH calculations
} # close SeH and SpH calculations
write.csv(units, "./model_data/SeH_active_pcr.csv", row.names = F) # write output file
rm(i,x,s)

# get Seh and Sph values (across x iterations) for each unit 
seh.active.pcr <- array(NA, dim = c(its, length(units$Farm.ID))) # set up results array
colnames(seh.active.pcr) <- units$Farm.ID # label columns
for (i in 1:length(units$Farm.ID)) { # for each epi unit
  seh.active.pcr[,i]<- mc2d::rpert(its, units$sehmin[i], units$sehml[i], units$sehmax[i]) # draw from seh distribution
}
rm(i)

# set up results arrays for pneg and seh(active.histo) by risk strata (risk strata = fish group within farm)
p.neg.pcr<- array(0, dim = c(its, ncombinedgp, 2)) # set up results array
colnames(p.neg.pcr)<- combinedgp # label columns
dimnames(p.neg.pcr)[[3]]<- risknames # label dimension 3
seh.strata.pcr<- array(0, dim = c(its, ncombinedgp)) # set up results array
colnames(seh.strata.pcr)<- combinedgp # label columns
postpinf.pcr <- array(0, dim = c(its, ncombinedgp,2)) # set up results array
colnames(postpinf.pcr)<- combinedgp # label columns
dimnames(postpinf.pcr)[[3]]<- risknames # label dimension 3

# calculate pneg (active pcr) by risk strata
for (i in 1:ncombinedgp) { # for each risk strata
  id <- combinedgp[i]
  dat<- seh.active.pcr[, str_detect(units$combinedGroup,id)] # subset data
  # Mean herd sensitivity is calculated for each risk stratum
  if(is.null(ncol(dat)) == T) {
    seh.strata.pcr[,id]<- dat # if only 1 epi unit in the strata
  } else {seh.strata.pcr[,id]<- apply(dat, FUN = mean, MARGIN = 1, na.rm = F) # mean seh for risk strata if >1 epi unit, if any NAs happen to get through, want to include these
  }
  h<- length(units$Farm.ID[str_detect(units$combinedGroup, id) & units$Animals_tested_PCR >0]) # number of units tested in risk strata
  H<- ppr.fish$n[str_detect(paste0(ppr.fish$System,"_",ppr.fish$fishGroup), id)] # total number of units in risk strata
  # pneg = (1-sehavg * h/H)^(epih * H) ; where epih*H = expected # of infected units in a population
  # h = number of units tested, H = number of units in the population (in the strata)
  p.neg.pcr[, id, 1]<- (1 - seh.strata.pcr[,id] * h / H)^(H * postpinf.histo[,id,1]) # rb
  p.neg.pcr[, id, 2]<- (1 - seh.strata.pcr[,id] * h / H)^(H * postpinf.histo[,id,2]) # nrb
  print(paste(id,"=", h/H, sep = " ")) # check to see proportion of units tested per sector.
  # postpinf (rb): PostP(infected) = 1 – (1 – EPIs)/(1 – EPIs × SeHs)
  postpinf.pcr[,id,1] <- 1-(1-postpinf.histo[,id,1])/(1-postpinf.histo[,id,1]*seh.strata.pcr[,id]) # postpinf rb
  postpinf.pcr[,id,2] <- 1-(1-postpinf.histo[,id,2])/(1-postpinf.histo[,id,2]*seh.strata.pcr[,id]) # postpinf nrb
}
rm(i,id,dat,h,H)

#### CSe #####
# component sensitivity for passive surveillance: CSe_passive = 1 - product[(1 – SeHs)^(Ns × EPIs)] = 1-product(pnegs)
# # this is by fish group, not overall component
# cse.passive.histo <- array(0, dim = c(its, nfishgp, 2)) # set up results array, for rb/nrb
# colnames(cse.passive.histo)<- fishgp # label columns
# dimnames(cse.passive.histo)[[3]]<- risknames # rb/nonrb label dimension 3
# for (i in 1:length(risknames)) { # for rb/non-rb 
#   for (x in 1:nfishgp) {
#     dat <- passive.histo.results[, 2, str_detect(combinedgp,fishgp[x]), i]
#     cse.passive.histo[,x,i] <- 1 - apply(dat, FUN = prod, MARGIN = 1) # cse = 1-product(pneg)
#   }
# }
# rm(dat)
# cse.passive.pcr <- array(0, dim = c(its, nfishgp, 2)) # set up results array, for rb/nrb
# colnames(cse.passive.pcr)<- fishgp # label columns
# dimnames(cse.passive.pcr)[[3]]<- risknames # rb/nonrb label dimension 3
# for (i in 1:length(risknames)) { # for rb/non-rb 
#   for (x in 1:nfishgp) {
#     dat <- passive.pcr.results[, 2, str_detect(combinedgp,fishgp[x]), i]
#     cse.passive.pcr[,x,i] <- 1 - apply(dat, FUN = prod, MARGIN = 1) # cse = 1-product(pneg)
#   }
# }
# rm(dat)
# pneg <- cse.passive.histo # when calculating cse by fish group, taking the pneg for each fish group and taking 1-prod(pneg_fg) is the same as taking 1-prod(pneg_all risk strata)
# pneg[,,1] <- 1-pneg[,,1]
# pneg[,,2] <- 1-pneg[,,2]
# cse.overall.rb <- 1- apply(pneg[,,1], FUN = prod, MARGIN = 1)
# cse.overall.nrb <- 1- apply(pneg[,,2], FUN = prod, MARGIN = 1)

# overall component 1 CSe
cse.passive.histo <- array(0, dim = c(its, 2)) # set up results array, for rb/nrb
dimnames(cse.passive.histo)[[2]]<- risknames # rb/nonrb label dimension 3
for (i in 1:length(risknames)) { # for rb/non-rb
  dat <- passive.histo.results[, 2, , i]
  cse.passive.histo[,i] <- 1 - apply(dat, FUN = prod, MARGIN = 1) # cse = 1-product(pneg)
}
rm(i,dat)

# overall component 2 CSe
cse.passive.pcr <- array(0, dim = c(its, 2)) # set up results array, for rb/nrb
dimnames(cse.passive.pcr)[[2]]<- risknames # rb/nonrb label dimension 3
for (i in 1:length(risknames)) { # for rb/non-rb
  dat <- passive.pcr.results[, 2, , i]
  cse.passive.pcr[,i] <- 1 - apply(dat, FUN = prod, MARGIN = 1) # cse = 1-product(pneg)
}
rm(i,dat)

# CSe for active surveillance and SSE & PFree
# CSe = 1 – product[(1 – SeHs * ns / Ns)^(Ns × EPIs)] Hypergeometric = 1-product(pneg)
cse.results<- array(0, dim = c(its, 6, 2)) # set up results array
colnames(cse.results)<- c("Passive_histo","Passive_PCR","Active_histo", "Active_PCR", "SSe", "PFree") # label columns
dimnames(cse.results)[[3]]<- risknames # rb/nrb
for (i in 1:length(risknames)) { # for rb/nrb
  cse.results[,1,i]<- cse.passive.histo[,i] # CSe passive_histo only
  cse.results[,2,i]<- cse.passive.pcr[,i] # CSe passive_pcr only
  cse.results[,3,i]<- 1 - apply(p.neg.histo[,,i], FUN = prod, MARGIN = 1, na.rm = T) # cse active histo only
  cse.results[,4,i]<- 1 - apply(p.neg.pcr[,,i], FUN = prod, MARGIN = 1) # cse active pcr only
  cse.results[,5,i]<- 1 - (1 - cse.results[,1,i]) * (1 - cse.results[,2,i]) * (1 - cse.results[,3,i])* (1 - cse.results[,4,i]) # SSe = 1 – product(1 – CSe_i)
  cse.results[,6,i]<- pfree.1(sep = cse.results[,5,i], p.intro = pintro, prior = prior)[,"PFree"] # PFree = Prior/(1 – SSe × (1 – Prior))
  # cse.results[,6,i]<- rsu.pfree.rs(se.p = cse.results[,5,i], p.intro = pintro, prior = prior, by.time = F)$PFree[,1] # alternative: pfree by epiR
} # close CSe results
rm(i)

#### Over time ####
duration <- 5 * 4 # over 5 years, quarterly intervals
pfree.time<- array(0, dim = c(its, duration+1, 2)) # set up results array
colnames(pfree.time) <- as.character(seq.Date(as.Date("2024-01-01"),as.Date("2024-01-01")+years(duration/4),"quarter")) # label columns
dimnames(pfree.time)[[3]]<- risknames
pfree.time[,1,1] <-  cse.results[,6,1] # populate first column with pfree from above
pfree.time[,1,2] <-  cse.results[,6,2] # populate first column with pfree from above
for (i in 1:length(risknames)) { # for rb/nrb
  for (x in 2:(duration+1)) { # for each time period
    pfree.time[,x,i] <- pfree.1(sep = cse.results[,5,i], p.intro = pintro, prior = pfree.time[,(x-1),i])[,"PFree"] # PFree = Prior/(1 – SSe × (1 – Prior))
  } # close time period loop 
} # close over time
rm(x, i)

#### summarise all results ####

# summarise AR/EPI results
epi.summary <- array(0, dim = c(length(pc) + 4, ncombinedgp, dim(epi)[[3]])) # set up results array
rownames(epi.summary)<- summary.names # label rows
colnames(epi.summary)<- combinedgp # label columns
dimnames(epi.summary)[[3]]<- dimnames(epi)[[3]] # label dimension 3
for (s in 1:dim(epi)[[3]]) { # for each variable to summarise 
  epi.summary[,,s]<- sim.summary(epi[,,s], pc = pc) # summarise results across iterations
}
rm(s)

# summarise seh by strata for each component
seh.summary<- array(0, dim = c(length(pc) + 4, ncombinedgp, 4)) # set up results array
rownames(seh.summary)<- summary.names # label rows
colnames(seh.summary)<- combinedgp # label colums
dimnames(seh.summary)[[3]]<- c("Passive_histo","Passive_PCR","Active_histo", "Active_PCR") # label dimension 3
for (x in 1:ncombinedgp) { # for each risk strata
  gp <- str_extract(combinedgp[x], "(?<=_)[A-Za-z]+")
  id <- combinedgp[x]
  seh.summary[,id,1]<- sim.summary(cbind(seh.passive.histo[,gp],NA), pc = pc)[,1] # summarise across iterations. the cbind let's it work on a vector
  seh.summary[,id,2]<- sim.summary(cbind(seh.passive.pcr[,gp],NA), pc = pc)[,1]
  seh.summary[,id,3]<- sim.summary(cbind(seh.strata.histo[,id],NA), pc = pc)[,1]
  seh.summary[,id,4]<- sim.summary(cbind(seh.strata.pcr[,id],NA), pc = pc)[,1]
} # close seh summary
rm(x,gp,id)

# summarise CSe, sse, pfree results
cse.summary<- array(0, dim = c(length(pc)+4, ncol(cse.results), length(risknames))) # set up results array
rownames(cse.summary)<- summary.names # label rows
colnames(cse.summary)<- colnames(cse.results) # label columns
dimnames(cse.summary)[[3]]<- risknames # label dimension 3
for (x in 1:length(risknames)) { # for rb/nrb
  cse.summary[,,x]<- sim.summary(cse.results[,,x], pc = pc) # summarise across iterations
}
rm(x)

# summarise over time
time.summary <- array(0, dim = c(length(pc)+4, ncol(pfree.time), length(risknames))) # set up results array
rownames(time.summary)<- summary.names # label rows
colnames(time.summary)<- colnames(pfree.time) # label columns
dimnames(time.summary)[[3]]<- risknames # label dimension 3
for (x in 1:length(risknames)) { # for rb/nrb
  time.summary[,,x]<- sim.summary(pfree.time[,,x], pc = pc) # summarise across iterations
}
rm(x)


#### .....................Generate outputs..................... #### 
#### csv outputs ####
dir.create(paste0("./outputs/",systime)) # create a unique outputs folder
dir.create(paste0("./outputs/",systime,"/additional outputs")) # create subdirectory
dir.create(paste0("./outputs/",systime,"/figures")) # create subdirectory
dir.create(paste0("./outputs/",systime,"/inputs")) # create subdirectory
file.copy(paste0("./model_data/",list.files("./model_data/")), paste0("./outputs/",systime,"/inputs")) # copy model inputs to outputs as a record
file.remove(c("./model_data/SeH_active_histo.csv","./model_data/SeH_active_pcr.csv")) # remove SeH file between runs. May want to comment this out if it takes a long time (and SeH file can be reused i.e. not between sensitivity analyses)
write.table(comment, file = paste0("./outputs/",systime,"/inputs/Scenario explanation.txt"), quote = F, row.names = F, col.names = F)
file.copy("./MCV_STM.R", paste0("./outputs/",systime,"/inputs")) # copy R script to outputs as a record

# write dist.vals and edsse vals
write.csv(dist.vals, paste0("./outputs/",systime,"/additional outputs/distvals.csv"), row.names = F, quote = F)

# AR/EPI csvs
for (s in 1:dim(epi)[[3]]) { # for each variable
  file.name<- paste("./outputs/",systime,"/additional outputs/AR.EPI_raw_", dimnames(epi)[[3]][s], ".csv", sep = "") # generate filename
  write.csv(epi[,,s], file.name,row.names=F) # write  AR/EPI results
  file.name<- file(paste("./outputs/",systime,"/AR.EPI__summary_", dimnames(epi.summary)[[3]][s], ".csv", sep = ""), open = "wt") # generate filename
  writeLines(c("Summary of AR and EPI distributions", dimnames(epi.summary)[[3]][s], as.character(Sys.time()), ""), con = file.name) # write header lines
  write.csv(epi.summary[,,s],file.name, row.names = T) # write summary AR/EPI results
  close(file.name) # close connection
}
rm(s)

# csvs for seh
file.name<- paste("./outputs/",systime,"/additional outputs/seh_passive_histo", ".csv", sep = "") # generate filename
write.csv(seh.passive.histo, file.name,row.names=F) # write passive seh histo results
file.name<- paste("./outputs/",systime,"/additional outputs/seh_passive_pcr", ".csv", sep = "") # generate filename
write.csv(seh.passive.pcr, file.name,row.names=F) # write passive seh pcr results
file.name<- paste("./outputs/",systime,"/additional outputs/seh_active_histo", ".csv", sep = "") # generate filename
write.csv(seh.strata.histo, file.name,row.names=F) # write active seh histo results
file.name<- paste("./outputs/",systime,"/additional outputs/seh_active_pcr", ".csv", sep = "") # generate filename
write.csv(seh.strata.pcr, file.name,row.names=F) # write active seh pcr results
for (s in 1:dim(seh.summary)[[3]]) {
  file.name<- file(paste("./outputs/",systime,"/seh_summary_",  dimnames(seh.summary)[[3]][s], ".csv", sep = ""), open = "wt") # generate filename
  writeLines(c("Summary of SeH distributions", dimnames(seh.summary)[[3]][s], as.character(Sys.time()), ""), con = file.name) # write header lines
  write.csv(seh.summary[,,s],file.name, row.names = T) # write summary seh results
  close(file.name) # close connection
}
rm(s)

# CSE and PFree Results
for (x in 1:length(risknames)) { # for rb/nrb
  file.name<- paste("./outputs/",systime,"/additional outputs/results_", dimnames(cse.summary)[[3]][x], ".csv", sep = "") # generate filename
  write.csv(cse.results[,,x], file.name,row.names=F) # write cse results
  file.name<- file(paste("./outputs/",systime,"/results_summary_", dimnames(cse.summary)[[3]][x], ".csv", sep = ""), open = "wt") # generate filename
  writeLines(c("Summary of CSe, SSe and PFree distributions", dimnames(cse.summary)[[3]][x], as.character(Sys.time()), ""), con = file.name) # write header lines
  write.csv(cse.summary[,,x],file.name, row.names = T) # write cse summary results 
  close(file.name) # close connection
}
rm(x)

# over time results
for (x in 1:length(risknames)) { # for rb/nrb
  file.name<- paste("./outputs/",systime,"/additional outputs/time_", dimnames(time.summary)[[3]][x], ".csv", sep = "") # generate filename
  write.csv(pfree.time[,,x], file.name,row.names=F) # write time results
  file.name<- file(paste("./outputs/",systime,"/time_summary_", dimnames(pfree.time)[[3]][x], ".csv", sep = ""), open = "wt") # generate filename
  writeLines(c("Summary of PFree over time", dimnames(pfree.time)[[3]][x], as.character(Sys.time()), ""), con = file.name) # write header lines
  write.csv(time.summary[,,x],file.name, row.names = T) # write cse summary results 
  close(file.name) # close connection
}
rm(x)

#### Graph outputs ####
# CSe/SSe/PFree plots
tmp <- cse.summary %>% # copy data to temporary object
  as.data.frame() %>% # convert to data frame
  t() %>% # transpose
  as.data.frame() %>% # convert to data frame again
  rownames_to_column(var = "var") %>% # make a column from the rownames
  mutate(risk = gsub("^[^.]*\\.","",var), # make a column whether rb/nrb
         var = gsub("\\..*","",var)) %>% # clean up variable name
  dplyr::select(c("var","risk",1:11)) # reorder columns
ggplot(tmp) + # generate ggplot
  geom_point(aes(x = var, y = Median)) + # median values as points
  geom_errorbar(aes(x = var, ymin = `2.5% percentile`, ymax = `97.5% percentile`), width = 0.1) + # errorbars showing 95% percentile interval
  facet_grid(rows = vars(risk)) + # facet by rb/nrb
  scale_y_continuous(limits = c(0,1), breaks = seq(0,1,0.2)) + # clean up y axis
  scale_x_discrete(name = "Surveillance component", 
                   limits = c("Passive_histo","Passive_PCR","Active_histo","Active_PCR","SSe","PFree")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank())+
  labs(y = "CSe / SSe / PFree")
ggsave(paste0("./outputs/",systime,"/figures/CSe_SSe_PFree_plot.jpg"), width = 16, height = 16, units = c("cm")) # save as jpg
ggsave(paste0("./outputs/",systime,"/figures/CSe_SSe_PFree_plot.pdf"), width = 16, height = 16, units = c("cm")) # save as pdf

tmp %>%
  filter(risk == "Risk-based") %>%
  ggplot() + # generate ggplot
  geom_point(aes(x = var, y = Median)) + # median values as points
  geom_errorbar(aes(x = var, ymin = `2.5% percentile`, ymax = `97.5% percentile`), width = 0.1) + # errorbars showing 95% percentile interval
  scale_y_continuous(limits = c(0,1), breaks = seq(0,1,0.2)) + # clean up y axis
  scale_x_discrete(name = "Surveillance component", 
                   limits = c("Passive_histo","Passive_PCR","Active_histo","Active_PCR","SSe","PFree")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank())+
  labs(y = "CSe / SSe / PFree")
ggsave(paste0("./outputs/",systime,"/figures/CSe_SSe_PFree_plot_rb.jpg"), width = 16, height = 16, units = c("cm")) # save as jpg
ggsave(paste0("./outputs/",systime,"/figures/CSe_SSe_PFree_plot_rb.pdf"), width = 16, height = 16, units = c("cm")) # save as pdf


# over time
tmp <- time.summary %>% # copy data to temporary object
  as.data.frame() %>% # convert to data frame
  t() %>% # transpose
  as.data.frame() %>% # convert to data frame again
  rownames_to_column(var = "var") %>% # make a column from the rownames
  mutate(risk = gsub("^[^.]*\\.","",var), # make a column whether rb/nrb
         var = gsub("\\..*","",var),
         var = as.Date(var)) %>% # clean up variable name
  dplyr::select(c("var","risk",1:11)) # reorder columns
ssetmp <- cse.summary[,5,] %>%
  as.data.frame() %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column(var = "risk") %>%
  cbind(var = tmp$var)
ggplot(tmp) + # generate ggplot
  geom_point(aes(x = var, y = Median, colour = "Confidence of freedom"), size = 2, shape = 16) + # median values as points
  geom_ribbon(aes(x = var, ymin = `2.5% percentile`, ymax = `97.5% percentile`), alpha = 0.5) + # errorbars showing 95% percentile interval
  geom_hline(linetype = "dashed", alpha = 0.5, aes(yintercept = 0.95, colour = "95%"))+
  geom_point(data = ssetmp, aes(x = var, y = Median, colour = "Median system sensitivity"), size = 1, shape = 3) + # Sse
  geom_ribbon(data = ssetmp, aes(x = var, ymin = `2.5% percentile`, ymax = `97.5% percentile`), fill = "blue", alpha = 0.5) + # errorbars showing 95% percentile interval
  facet_grid(rows = vars(risk)) + # facet by rb/nrb
  scale_y_continuous(limits = c(0,1), breaks = seq(0,1,0.2)) + # clean up y axis
  scale_x_date(breaks = "3 months")+
  scale_colour_manual(values = c("black","blue","red"), name = "", breaks = c("Confidence of freedom","Median system sensitivity", "95%"))+
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank())+
  labs(x = "Surveillance period", y = "PFree / SSe")
ggsave(paste0("./outputs/",systime,"/figures/PFree_over_time.jpg"), width = 16, height = 16, units = c("cm")) # save as jpg
ggsave(paste0("./outputs/",systime,"/figures/PFree_over_time.pdf"), width = 16, height = 16, units = c("cm")) # save as pdf

ssetmp <- cse.summary[,5,] %>%
  as.data.frame() %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column(var = "risk") %>%
  cbind(var = tmp$var) %>%
  filter(risk == "Risk-based")
tmp %>%
  filter(risk == "Risk-based") %>%
ggplot() + # generate ggplot
  geom_point(aes(x = var, y = Median, colour = "Confidence of freedom"), size = 2, shape = 16) + # median values as points
  geom_ribbon(aes(x = var, ymin = `2.5% percentile`, ymax = `97.5% percentile`), alpha = 0.5) + # errorbars showing 95% percentile interval
  geom_hline(linetype = "dashed", alpha = 0.5, aes(yintercept = 0.95, colour = "95%"))+
  geom_point(data = ssetmp, aes(x = var, y = Median, colour = "Median system sensitivity"), size = 1, shape = 3) + # Sse
  geom_ribbon(data = ssetmp, aes(x = var, ymin = `2.5% percentile`, ymax = `97.5% percentile`), fill = "blue", alpha = 0.5) + # errorbars showing 95% percentile interval
  scale_y_continuous(limits = c(0,1), breaks = seq(0,1,0.2)) + # clean up y axis
  scale_x_date(breaks = "3 months")+
  scale_colour_manual(values = c("black","blue","red"), name = "", breaks = c("Confidence of freedom","Median system sensitivity", "95%"))+
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(), 
        legend.position = "bottom")+
  labs(x = "Surveillance period", y = "PFree / SSe")
ggsave(paste0("./outputs/",systime,"/figures/PFree_over_time_rb.jpg"), width = 16, height = 16, units = c("cm")) # save as jpg
ggsave(paste0("./outputs/",systime,"/figures/PFree_over_time_rb.pdf"), width = 16, height = 16, units = c("cm")) # save as pdf

# calculate correlation coefficients & generate tornado plots
cor.vals<- array(0, dim = c(ncol(dist.vals), dim(cse.results)[[2]])) # set up results array
rownames(cor.vals)<- colnames(dist.vals) # label rows
colnames(cor.vals)<- colnames(cse.results) # label columns
for (x in 1:dim(cor.vals)[[2]]) { # for each column
  cor.vals[,x]<- correlations(y = cse.results[,x,1], x = dist.vals, method = "spearman") # generate correlations for each parameter using cor.test. Risk based
}
rm(x)

cleannames <- read.csv("./model_data/input_params.csv") %>% 
  dplyr::select(c(1,8))

for (x in 1:dim(cse.results)[[2]]) { # for each variable
  if (length(cor.vals[,x][!is.na(cor.vals[,x])]) >0) { # if correlations were calculated for at least one parameter
    
    title <- dimnames(cse.results)[[2]][x] # get variable name
    tmp <- cor.vals[!is.na(cor.vals[,x]),x] %>% # generate temporary object
      as.data.frame() %>% # convert to data frame
      rownames_to_column(var = "var") %>% # make a new column from row names
      setNames(c("var","value")) %>% # set column names
      filter(abs(value) >=0.05) %>% # filter to 'significance'
      left_join(y = cleannames, by = c("var"="label"))
    
    # set titles for plots
    captions<- c("Component sensitivity (Passive - histopathology)",
                 "Component sensitivity (Passive - PCR)", 
                 "Component sensitivity (Active - histopathology)", 
                 "Component sensitivity (Active - PCR)", 
                 "System sensitivity",
                 "Probability of freedom")
    colnames(cse.summary) <- c("Passive_histo","Passive_PCR","Active_histo","Active_PCR","SSe","PFree") # rewrite colnames for filename
    
    ggplot(tmp)+ # generate ggplot
      geom_col(aes(x = value, y = reorder(Clean_name, abs(value), decreasing=F)), fill = "grey", colour = "grey30", width = 0.8) + # create bar for each parameter
      scale_x_continuous(name = "Spearman correlation coefficient", limits = c(-1,1), expand = c(0,0))+ # format x axis
      scale_y_discrete(name = "")+ # remove y axis name
      theme_bw()+
      theme(panel.grid = element_blank(),
            plot.margin = margin(1,1,1,1,"cm"))+ # add margin to plot background
      ggtitle(captions[x]) # add title to plot
    
    ggsave(paste("./outputs/",systime,"/figures/PFree_Tornado_Plots_", colnames(cse.summary)[x], ".pdf", sep = ""), width = 7, height = 7, units = c("in")) # save as pdf
    ggsave(paste("./outputs/",systime,"/figures/PFree_Tornado_Plots_", colnames(cse.summary)[x], ".jpg", sep = ""), width = 7, height = 7, units = c("in")) # save as jpg
  } else { # if no correlations calculated for any parameters
    tmp <- data.frame(x = 1, y = 1, text = "All correlations are NA") # generate dummy data frame
    ggplot(tmp, aes(x = x, y = y))+ # plot dummy data frame
      geom_text(aes(label = text), size = 6)+ # set text size
      theme_void()
    ggsave(paste("./outputs/",systime,"/figures/PFree_Tornado_Plots_", colnames(cse.summary)[x], ".pdf", sep = ""), width = 7, height = 7, units = c("in")) # save as pdf
    ggsave(paste("./outputs/",systime,"/figures/PFree_Tornado_Plots_", colnames(cse.summary)[x], ".jpg", sep = ""), width = 7, height = 7, units = c("in")) # save as jpg
  }
}
rm(x,title,tmp,captions)

# csv of correlation results
file.name<- file(paste0("./outputs/",systime,"/additional outputs/correlations.csv"), open = "wt") # generate filename
writeLines(c("Summary of input correlations; method = spearman", as.character(Sys.time()), ""), con = file.name) # write header lines
write.csv(round(cor.vals[!is.na(cor.vals[,1]),],3),file.name) # write correlation values
close(file.name) # close connection
