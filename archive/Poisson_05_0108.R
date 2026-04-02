## simulate small correlation 
## compare to two sample t test 
## 1 is all neg between and 
## 2 is half neg between
## 3 is within all neg
## 4 is within half neg
## 5 is power within all neg ;; all neg between 
rm(list=ls())
library(MASS)       # mvrnorm
library(tidyr)      # separate
library(corrRNASeq) # geeglm_small_samp
library(lme4)       # glmer
library(parallel)
ncores <- detectCores() - 1

###Need grandmean.shape, grandmean.rate etc, which can be 
###gained from xinliansimu.R
### Or can use the value directly below, which is gained from real data.

###Parameters can be changed below
grandmean.shape <- 3.93
grandmean.rate <- 0.0145
inter.beta1 <- 0.147
intra.beta0 <- 1.58
intra.beta1 <- 59.3

foldchange <- 1
##################################


setwd("/ocean/projects/med220007p/hcai5/out")
prefix.date=paste0(format(Sys.time(), "%b%d"),"/",format(Sys.time(), "%b%d"),"_")

dir.create(format(Sys.time(), "%b%d"))


sink(paste0(prefix.date,"R_package_info.txt"))
sessionInfo()
sink()
create_custom_matrix2 <- function(k,rho) {
  # Create an N x N matrix filled with zeros
  mat <- matrix(rho, nrow = k, ncol = k)
  diag(mat) <- 1
  return(mat)
}
create_custom_matrix3 <- function(k,rho) {
  # Create an N x N matrix filled with zeros
  mat <- matrix(0, nrow = k, ncol = k)
  mat[1:(k/2),1:(k/2)]=rho
  mat[(k/2+1):k,(k/2+1):k]=rho 
  
  mat[1:(k/2),(k/2+1):k]=-rho
  mat[(k/2+1):k,1:(k/2) ]=-rho 
  
  diag(mat) <- 1
  
  return(mat)
}
create_custom_matrix3(6,0.4)

simulate0108 <- function(ncells.per.control, ncells.per.case, 
                         foldchange, rho, sample.type) {
  grandmean <- rgamma(n=1, shape=grandmean.shape, rate=grandmean.rate)
  stddev.of.within.means <- (inter.beta1)*grandmean
  allcells <- NULL
  
  for (i in 1:length(ncells.per.control)) {
    k <- ncells.per.control[i]
    
    if (sample.type == "allneg") {
      sigma.mat <- create_custom_matrix3(k, rho)
    } 
    if (sample.type == "halfneg") {
      if (i %% 2 == 0) {
        sigma.mat <- create_custom_matrix3(k, rho)
      } else {
        sigma.mat <- create_custom_matrix2(k, rho)
      }
    }
    
    controlcells <- numeric(ncells.per.control[i])
    cop_norm <- pnorm(mvrnorm(1, mu = rep(0,k), Sigma = sigma.mat))
    controlmean.vec <- rep(c(grandmean, grandmean*foldchange), each=k/2) + 
      rnorm(n=k, mean=0, sd=stddev.of.within.means)
    
    for (m in 1:k) {
      controlmean <- controlmean.vec[m]
      controlmean <- ifelse(controlmean < 0, 0.0000001, controlmean)
      control.size <- exp(intra.beta0 + (intra.beta1/controlmean))
      controlcells[m] <- qnbinom(cop_norm[m], mu = controlmean, size = control.size)
    }
    
    sample1 <- sample(1:k, floor(k/2))
    HIVstat <- rep("neg", k)
    HIVstat[sample1] <- "pos"
    names(controlcells) <- paste0("Control_", i, "_Cell_", 1:ncells.per.control[i], "_HIV", HIVstat)
    allcells <- c(allcells, controlcells)
  }
  ##
  for (i in 1:length(ncells.per.case)) {
    k <- ncells.per.case[i]
    
    if (sample.type == "allneg") {
      sigma.mat <- create_custom_matrix3(k, rho)
    } 
    if (sample.type == "halfneg") {
      if (i %% 2 == 0) {
        sigma.mat <- create_custom_matrix3(k, rho)
      } else {
        sigma.mat <- create_custom_matrix2(k, rho)
      }
    }
    
    casecells <- numeric(ncells.per.case[i])
    cop_norm <- pnorm(mvrnorm(1, mu = rep(0,k), Sigma = sigma.mat))
    casemean.vec <- rep(c(grandmean, grandmean*foldchange), each=k/2) + 
      rnorm(n=k, mean=0, sd=stddev.of.within.means)
    
    for (m in 1:k) {
      casemean <- casemean.vec[m]
      casemean <- ifelse(casemean < 0, 0.0000001, casemean)
      case.size <- exp(intra.beta0 + (intra.beta1/casemean))
      casecells[m] <- qnbinom(cop_norm[m], mu = casemean, size = case.size)
    }
    
    sample1 <- sample(1:k, floor(k/2))
    HIVstat <- rep("neg", k)
    HIVstat[sample1] <- "pos"
    names(casecells) <- paste0("Case_", i, "_Cell_", 1:ncells.per.case[i], "_HIV", HIVstat)
    allcells <- c(allcells, casecells)
  }
  
  allcells
}

mean.number.cells.per.person <- 100
n.per.group <- 2

#WthinSubj; BetSubj

ngenes <- 1000
test.type="WthinSubj"
sample.type = "allneg"
#dd=log(1.1)
dd=0

foldchange=exp(dd)
if (dd==0) {
  sim.type="alpha"} else {
    sim.type="power"}
outname=paste0(prefix.date,test.type,"_",sim.type,"_dd",foldchange,"_",sample.type,".csv")


rate.vec=rate2.vec=c()
rate.wilcox.vec=c()
jj=1

# Store more detailed results
results_list <- list()

for (mean.number.cells.per.person in c(100,500)){
  for (n.per.group in c(50, 100)){
    ncontrols <- n.per.group
    ncases <- n.per.group
    ncells.per.control=ncells.per.case=rep(mean.number.cells.per.person,n.per.group)
    ncells <- sum(ncells.per.case) + sum(ncells.per.control)
    rho <- 0.8 ######changed to 0.8
    #sigma.mat=genCorMat(mean.number.cells.per.personk)
    
    set.seed(n.per.group+mean.number.cells.per.person+2035) ## bet for all neg and halfneg
    
    allgenes=NULL
    allgenes <- as.data.frame(replicate(ngenes, simulate0108(ncells.per.control, ncells.per.case, 
                                                             foldchange=foldchange, rho=rho, 
                                                             sample.type=sample.type)))
    
    #idlook=(mean.number.cells.per.person/2-5):(mean.number.cells.per.person/2+5)
    #set1=t(allgenes[idlook,])
    #round(cor(set1),1)
    
    #allgenes <- allgenes[which(apply(allgenes,1,mean) > 0),]
    
    colnames(allgenes) <- paste0("Gene",1:ngenes)
    allgenes <- data.frame(allgenes)
    allgenes$ToSep <- rownames(allgenes)
    allgenes$wellKey <- rownames(allgenes)
    allgenes <- separate(allgenes,ToSep,c("Group_Status","Donor_Number","Cell","Cell_Number",  "HIV_Status"),sep="_")
    allgenes$Cell_Number <- paste0("Cell_",allgenes$Cell_Number)
    allgenes$IndividualID <- paste0(allgenes$Group_Status,"_",allgenes$Donor_Number)
    allgenes <- allgenes[,c((ngenes+5),(ngenes+6),(ngenes+7),(ngenes +1),1:ngenes)]
    
    
    genecounts <- as.matrix((allgenes[,c(-1,-2,-3,-4)]))
    coldata <- allgenes[,1:4]
    
    if (test.type=="BetSubj"){coldata$Status <- as.factor(coldata$Group_Status)}  
    if (test.type=="WthinSubj"){coldata$Status <- as.factor(coldata$HIV_Status)}
    
    coldata$IndividualID <- as.factor(coldata$IndividualID)
    genecounts <- genecounts[rownames(coldata),]
    
    genecounts = log(genecounts+1)
    allcells <- cbind(coldata,genecounts)
    
    # par(mfrow=c(1,3))
    # boxplot(allcells[,14]~allcells$IndividualID)
    # boxplot(allcells[,14]~allcells$Group_Status)
    # boxplot(allcells[,14]~allcells$HIV_Status)
    
    ######## Wilcox test
    
    fitwilcox <- lapply(6:ncol(allcells), function(x){suppressMessages(wilcox.test(allcells[,x]~allcells$Status))})
    summaries.wilcox <- unlist(lapply(fitwilcox, function(x){return(x$p.value)}))
    rate.wilcox=mean(summaries.wilcox<0.05)
    rate.wilcox.vec=c(rate.wilcox.vec, rate.wilcox)
    message(paste0("n.per.group: ", n.per.group, ", and number.cells.per.person: ",mean.number.cells.per.person,", the % of rejection for Wilcox is: ", rate.wilcox))
    
    
    
    #######glmm  gaussian
    library(lme4)
    fitglmm <- lapply(6:ncol(allcells),
                      function(x){suppressMessages(lme4::glmer(allcells[,x] ~ Status+ (1 | IndividualID),
                                                               data=allcells,
                                                               #family=poisson(link = "identity")
                                                               family=gaussian(link = "identity")
                      )) })
    
    summaries <- lapply(fitglmm, summary)
    pvalues <- 2*(1-pnorm(abs(as.numeric(unlist(lapply(summaries, function(x){stats::coef(x)[2,3]}))))))
    ests <- as.numeric(unlist(lapply(summaries, function(x){stats::coef(x)[2,1]})))
    
    rate<-mean(pvalues<0.05)
    rate.vec=c(rate.vec,rate)
    message(paste0("n.per.group: ", n.per.group, ", and number.cells.per.person: ",mean.number.cells.per.person,", the % of rejection for LMER is: ", rate))
    
    #######geeglm   gaussian
    fitgee <- mclapply(6:ncol(allcells), function(x){
      dat <- data.frame(
        yy = allcells[,x], 
        Status = allcells$Status, 
        IndividualID = allcells$IndividualID
      )
      corrRNASeq::geeglm_small_samp(
        formula = yy ~ Status,
        family = gaussian, 
        data = dat, 
        id = IndividualID,
        corstr = "exchangeable",
        small.samp.method = "pan", 
        sort = TRUE
      )
    }, mc.cores = ncores)
    
    summaries2 <- lapply(fitgee, summary)
    pvalues2 <- as.numeric(unlist(lapply(summaries2, function(x){stats::coef(x)[2,4]})))
    ests2 <- as.numeric(unlist(lapply(summaries2, function(x){stats::coef(x)[2,1]})))
    
    rate2 <- mean(pvalues2<0.05)
    rate2.vec=c(rate2.vec,rate2)
    message(paste0("n.per.group: ", n.per.group, ", and number.cells.per.person: ",mean.number.cells.per.person,", the % of rejection for GEE is: ", rate2))
    
    names(rate.vec)[jj]=names(rate2.vec)[jj]=paste0("n.per.group: ", n.per.group," and number.cells.per.person: ",mean.number.cells.per.person )
    
    names(rate.wilcox.vec)[jj]=paste0("n.per.group: ", n.per.group," and number.cells.per.person: ",mean.number.cells.per.person )
    
    # Store detailed results
    results_list[[jj]] <- list(
      n.per.group = n.per.group,
      mean.number.cells.per.person = mean.number.cells.per.person,
      rho = rho,
      foldchange = foldchange,
      pvalues_lmer = pvalues,
      pvalues_gee = pvalues2,
      pvalues_wilcox = summaries.wilcox,
      ests_lmer = ests,
      ests_gee = ests2
    )
    
    jj=jj+1
  }
}

# Save summary results
dat.out=data.frame(
  n.per.group = sapply(results_list, function(x) x$n.per.group),
  mean.number.cells.per.person = sapply(results_list, function(x) x$mean.number.cells.per.person),
  rho = sapply(results_list, function(x) x$rho),
  foldchange = sapply(results_list, function(x) x$foldchange),
  wilcox = rate.wilcox.vec,
  lmer = rate.vec, 
  gee = rate2.vec)
write.csv(dat.out, outname, row.names=FALSE)

# Save detailed results (all p-values and estimates)
saveRDS(results_list, paste0(prefix.date, test.type,"_",sim.type,"_dd",foldchange,"_",sample.type,"_detailed.rds"))