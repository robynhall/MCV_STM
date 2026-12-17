#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
#   Title: Functions supporting Ausvet STM model
#   Author: Evan Sargeant (modified by Robyn Hall)
#   Contact: robyn.hall@ausvet.com.au
#   Version: 1
#   Date: 2 August 2023
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~


correlations<- function(y, x, method = "pearson", digits = 4) {
  # y = outcome variable (vector)
  # x = matrix or dataframe of input distributions nrow = length(y), ncol = number of distributions
  # method = one of pearson, kendall or spearman
  cor.coef<- numeric(ncol(x))
  for (i in 1:ncol(x)) {
    tmp<- cor.test(y, x[,i], method = method, exact = F)
    cor.coef[i]<- round(tmp$estimate, digits)
  }
  names(cor.coef)<- colnames(x)
  return(cor.coef)
}
# end of correlations function

tornado<- function(correlations, scenario="") {
  # correlations = vector of correlation coefficients, sorted in asccending order (output of correlations)
  # scenario = scenario name
  correlations<- correlations[order(abs(correlations), decreasing = F)]
  par(mar = c(5, 10, 4, 2) + 0.1)
  y<- barplot(correlations, horiz = T, yaxt = "n", xlim = c(-1, 1), 
              cex.axis = 0.7, cex.main = 1, las=1)
  axis(2, y, names(correlations), cex.axis = 0.7, las = 1)
  mtext(scenario, side = 3, adj=0, cex = 1, las=1)
} 
# end of tornado function

# PPV function
PPV<- function(p, se, sp) {
  # p = prior probability of infection
  # se = test unit sensitivity
  # sp = test unit specificity
  # all values are either scalar or vector
  # returns a vector of ppv values for given p, se and sp values
  ppv<- p*se/(p*se + (1 - p)*(1 - sp))
  return (ppv)
}
# end of PPV function 

sim.summary<- function(sim.data, pc = c(0, 0.025, 0.05, 0.5, 0.95, 0.975, 1)) {
  # sim.data = matrix or table of simulation results
  # returns a table of summary measures (percentiles, mean, sd, NAs and count (non NAs)), 
  # with columns as for sim.data and rows for each summary measure 
  # NAs are ignored/removed for numeric calculations
  n<- length(pc)+4
  SummaryResults<- array(0, dim = c(n, ncol(sim.data)))
  colnames(SummaryResults)<- colnames(sim.data)
  rownames(SummaryResults)<- summary.names
  SummaryResults[1:length(pc),]<- apply(sim.data, FUN = quantile, MARGIN = 2, probs = pc, na.rm = T)
  SummaryResults[length(pc)+1,]<- apply(sim.data, FUN = mean, MARGIN = 2, na.rm = T)
  SummaryResults[length(pc)+2,]<- apply(sim.data, FUN = sd, MARGIN = 2, na.rm = T)
  for (i in 1:ncol(sim.data)) {
    SummaryResults[length(pc)+3,i]<- sum(is.na(sim.data[,i]))
    SummaryResults[length(pc)+4,i]<- sum(!is.na(sim.data[,i]))
  }
  
  return(SummaryResults)
}
# end of sim summary function
