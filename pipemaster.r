#################
# PipeMaster ----
#################

outpath <-  "~/proj/Hund_spnov/analisis/pipemaster/"
setwd(outpath)
library(PipeMaster)
library(doMC)
library(caret)
library(abc)
library(ggplot2)
library(gridExtra)


######## Functions #############################################
################################################################

# Plot prior distributions
plot.priors <- function(model, nsamples = 1000, mu.rates = NULL){
  param = NULL
  pb = txtProgressBar(min = 1, max = nsamples, initial = 1)
  for(j in 1:nsamples){
    param.samples <- as.numeric(PipeMaster:::msABC.commander(model, use.alpha = FALSE, arg = 1)[[2]][2, ])
    if(!(is.null(mu.rates))){
      rates <- do.call(mu.rates[[1]], args = c(1, mu.rates[2:length(mu.rates)]))
      param <- rbind(param, c(param.samples, rates))
    } else {
      rates <- PipeMaster:::sample.mu.rates(model)[[2]]
      param <- rbind(param, c(param.samples, rates))
    }
    setTxtProgressBar(pb, j)
  }
  if(!(is.null(mu.rates))){
    colnames(param) <- c(PipeMaster:::msABC.commander(model, use.alpha = FALSE, arg = 1)[[2]][1, ], "mu")
  } else {
    colnames(param) <- c(PipeMaster:::msABC.commander(model, use.alpha = FALSE, arg = 1)[[2]][1, ], "mean.mu", "sd.mu")
  }
  par(mfrow = c(3, 3))
  for(i in 1:ncol(param)){
    plot(density(param[, i]), main = colnames(param)[i], col = 2)
  }
}

# Plot model
PlotModel <- function(model, use.alpha = FALSE, average.of.priors = FALSE,
                    xlab = "Population",
                    ylab = "Time before present (generations)",
                    axes = TRUE)
  {
    model$loci <- t(data.frame(c("rate1", "1000", "1", "1e-08", "1e-08", "runif")))
    model$I <- t(data.frame(c(model$I[1, 1:3], rep(10, as.numeric(model$I[1, 3])))))
    if(average.of.priors == TRUE){
      x <- PipeMaster:::ms.commander.forplot(model, use.alpha = use.alpha)
      POPdemog::PlotMS(x[[1]], type = "ms", col.pop = c(3:(as.numeric(model$I[1, 3]) + 2)),
                      lwd.arrow = 2, size.scale = "log", log.base = 10, time.scale = "generation",
                      N4 = 4000000, axes = axes, xlab = xlab, ylab = ylab)
      } else { x <- PipeMaster:::ms.commander2(model, use.alpha = use.alpha)
              POPdemog::PlotMS(x[[1]], type = "ms", col.pop = c(3:(as.numeric(model$I[1, 3]) + 2)),
                              lwd.arrow = 2, size.scale = "log", log.base = 10, time.scale = "generation",
                              N4 = as.numeric(x[[2]][length(x[[2]])]), axes = axes, xlab = xlab, ylab = ylab)
              }
  }


# Plot PCA
plotPCs <- function (models, data) {
  # exclude missing data for pca plot
  data.PCA <- data[complete.cases(models)]
  models.PCA <- models[complete.cases(models),]
  # subsample for PCA
  x <- createDataPartition(data.PCA, p = 1000/nrow(models.PCA), list = FALSE, times = 1)
  data.PCA <- data.PCA[x]
  models.PCA <- models.PCA[x, ]
  # run PCA
  PCA <- prcomp(rbind(models.PCA, observed), center = TRUE, scale. = TRUE, retx = TRUE)
  # get scores
  scores <- data.frame(PCA$x[,1:ncol(PCA$x)])
  PC <- colnames(scores)[1:10]
  plotPCA<-function(PCS){
    PCS <- sym(PCS)
    p <- ggplot(scores, aes(x = PC1, y = !! PCS))+
      theme(legend.position = "none")+
      geom_point(aes(colour=c(data.PCA,"observed"), size = c(data.PCA,"observed")))+
      scale_shape_manual(values = 19)+
      scale_size_manual(values = c(2, 2, 2, 2, 2, 2, 8))+
      if(PCS == "PC2") theme(legend.position = "top", legend.direction = "horizontal", legend.title = element_blank())
    return(p)
    }
  P <- NULL
  for(i in 2:10){
    P[[i]]  <- plotPCA(PC[i])
    }
  grid.arrange(P[[2]], P[[3]], P[[4]], P[[5]], P[[6]], P[[7]], P[[8]], P[[9]], P[[10]], nrow = 3)
  }


# SML analysis, trainning and testing
train.test <- function(models, data, observed){
  # combine model and index
  models <- cbind(models, data)
  # define outcome
  outcomeName <- "data"
  # define predictors
  predictorsNames <- names(models)[names(models) != outcomeName]
  # split the simulations into traning (75%) and testing (25%)
  splitIndex <- createDataPartition(models[, outcomeName], p = .75, list = FALSE, times = 1)
  train <- models[ splitIndex, ]
  test  <- models[-splitIndex, ]
  # define parameters of algorithm traning
  objControl <- trainControl(method = "boot", number = 50, returnResamp = "final", classProbs = TRUE)
  # train the algorithm
  nnetModel <- train(train[, predictorsNames], train[, outcomeName],
                     method = "nnet", maxit = 2000, 
                     trControl = objControl,  
                     metric = "Accuracy",
                     preProc = c("range"))
  # calculate acuracy, test if traning went well
  predictions <- predict(object = nnetModel, test[, predictorsNames], type = "raw")
  accu <- postResample(pred = predictions, obs = as.factor(test[, outcomeName]))
  # predict outcome of the observed data
  pred <- predict(object = nnetModel, observed, type = "prob")  
  # combine results in a table
  table <- c(pred, accu)
  return(table)
  }

################################################################
################################################################

# Pops: 1) Hund; 2) Hund_spnov

######################################
#### First round: Standard models ####
######################################

# We'll use the predefined models in PipeMaster, and edit them with the menu
# priors follow the supplementary material of the PipeMaster paper
data("models", package = "PipeMaster")

fastas <- "~/proj/Hund_spnov/data_proc/under/"
# standard models
# in each edit "Gene setup" (13 loci, 5th locus scalar = 0.25)
Is <- main.menu(Is) # isolation; conditions -> join1 = t.Ne1.pop2
IM <- main.menu(IM) # isolation + migration; conditions -> join1 = t.Ne1.pop2
Isc <- main.menu(IM) # isolation + secondary contact; conditions -> join1 = t.Ne1.pop2; join1 > t.mig1.1_2; join1 > t.mig1.1_2
# For secondary contact, edit migration to be 0 in the first interval:
# Model Builder >>>>F (Setup Migration priors)
# M > Migration prior distribution:        uniform
# D > Different ancestral migration?          FALSE
# P > priors                           Min - Max
#                      1   mig0.1_2    0   2
#                      2   mig0.2_1    0   2
# B > Back to main menu
# >>>>D
# Different ancestral migration (YES or NO?): YES
# How many changes in migration for mig1_2: 1
# How many changes in migration for mig2_1: 1
# M > Migration prior distribution:        uniform
# D > Different ancestral migration?          TRUE
# P > priors                           Min - Max
#                      1   mig0.1_2    0.1   4
#                      2   mig0.2_1    0.1   4
# A >  ancestral migrations:          Min - Max
#                      1   mig1.1_2    0   0
#                      2   mig1.2_1    0   0

# and next edit "time of migration change" = 20000-500000

# explore model
get.prior.table(Is)
# plot priors
pdf("Isc_priors.pdf", width = 10, height = 8)
plot.priors(Isc , nsamples = 1000)
dev.off()
# plot model
pdf("Isc_model.pdf", width = 10, height = 8)
PlotModel(Isc, use.alpha = FALSE, average.of.priors = FALSE)
dev.off()
# save models
dput(Is, "Is_mod.txt")
dput(IM, "IM_mod.txt")
dput(Isc, "Isc_mod.txt")
# load models
Is <- dget("Is_mod.txt")
IM <- dget("IM_mod.txt")
Isc <- dget("Isc_mod.txt")

# Replicate empirical data structure
popmap <- read.csv("popmap.txt")
Is <- get.data.structure(model = Is, path.to.fasta = fastas, pop.assign = popmap, sanger = TRUE)
IM <- get.data.structure(model = IM, path.to.fasta = fastas, pop.assign = popmap, sanger = TRUE)
Isc <- get.data.structure(model = Isc, path.to.fasta = fastas, pop.assign = popmap, sanger = TRUE)

# Simulate data
sim.ms.sumstat(Is, nsim.blocks = 1, use.alpha = FALSE, output.name = "Is", append.sims = FALSE, get.moments = FALSE, sim.block.size = 1000, path = outpath)
sim.ms.sumstat(IM, nsim.blocks = 1, use.alpha = FALSE, output.name = "IM", append.sims = FALSE, get.moments = FALSE, sim.block.size = 1000, path = outpath)
sim.ms.sumstat(Isc, nsim.blocks = 1, use.alpha = FALSE, output.name = "Isc", append.sims = FALSE, get.moments = FALSE, sim.block.size = 1000, path = outpath)


# Read simulations

Is_sim <- read.table("Is_popstats_mean.txt", header = TRUE)
Is_sim <- cbind(Is_sim, read.table("Is_overallstats_mean.txt", header = TRUE)[, 1:3])

IM_sim <- read.table("IM_popstats_mean.txt", header = TRUE)
IM_sim <- cbind(IM_sim ,read.table("IM_overallstats_mean.txt", header = TRUE)[, 1:3])

Isc_sim <- read.table("Isc_popstats_mean.txt", header = TRUE)
Isc_sim <- cbind(Isc_sim, read.table("Isc_overallstats_mean.txt", header = TRUE)[, 1:3])

# Calculate summary stats for observed data

observed.sumstat(Is, path.to.fasta = fastas, get.moments = TRUE) # observed_* se generan en directorio de fastas, moverlos a dir análisis
observed <- read.table("observed_popstats_mean.txt", header = TRUE)
observed <- cbind(observed, read.table("observed_overallstats_mean.txt", header = TRUE)[1:3])

# combine models and plot PCA
models <- rbind(Is_sim, IM_sim, Isc_sim)
data <- c(rep("Is", nrow(Is_sim)), rep("IM", nrow(IM_sim)), rep("Isc", nrow(Isc_sim)))
pdf("pca_sim1.pdf", width = 10, height = 10)
plotPCs(models, data)
dev.off()

# Model classification with SML

# combine models
models <- rbind(Is_sim, IM_sim, Isc_sim)
# index of models
data <- c(rep("Is", nrow(Is_sim)),
          rep("IM", nrow(IM_sim)),
          rep("Isc", nrow(Isc_sim))
          )
# run SML
nn_res <- train.test(models, data, observed)
# run again and combine results
nn_res <- rbind(nn_res, train.test(models, data, observed))
# run one more time and combine results
nn_res <- rbind(nn_res, train.test(models, data, observed))
rownames(nn_res) <- c(paste0("round", 1:3))
nn_res
#        IM         Is           Isc        Accuracy  Kappa
# round1 0.9844813  2.300138e-19 0.01551874 0.7493333 0.624
# round2 0.04437881 2.328398e-05 0.9555979  0.7413333 0.612
# round3 0.6642304  1.084241e-28 0.3357696  0.7493333 0.624
##### Best supported model: IM



#####################################################
#### Second round: Population size change models ####
#####################################################

# In the previous round, the best model was IM, so we'll use it as a base model
IM <- dget("IM_mod.txt")
# define models of pop. size changes on both lineages
IMallExp <- main.menu(IMD) # IM and exponential growth on both; conditions -> join1 = t.Ne2.pop2
IMallBot <- main.menu(IMBot) # IM and bottleneck on both; conditions -> join1 = t.Ne3.pop2; t.Ne1.pop1 < t.Ne2.pop1; t.Ne2.pop2 > t.Ne1pop2; t.Ne2.pop1 > t.Ne1pop1
# define models of pop. size change on the candidate sp only:
# Exp: 1 change for pop 1 (ancestro)/1 change for pop 2
# Bot: 1 change for pop 1 (ancestro)/2 changes for pop 2
IMspExp <- main.menu(IMallExp) # IM and exponential growth on sp2; conditions -> join1 = t.Ne1.pop1; t.Ne1.pop2 < join1
IMspBot <- main.menu(IMallBot) # IM and bottleneck on sp2; conditions -> join1 = t.Ne1.pop1; t.Ne1.pop2 < t.Ne2.pop2; t.Ne2.pop2 > t.Ne1pop2

# explore model
get.prior.table(IMallExp)

# save models
dput(IMallExp, "IMallExp_mod.txt")
dput(IMallBot, "IMallBot_mod.txt")
dput(IMspExp, "IMspExp_mod.txt")
dput(IMspBot, "IMspBot_mod.txt")

# retrieve models
IMallExp <- dget("IMallExp_mod.txt")
IMallBot <- dget("IMallBot_mod.txt")
IMspExp <- dget("IMspExp_mod.txt")
IMspBot <- dget("IMspBot_mod.txt")

# plot models and priors
pdf("IMspExp_priors.pdf", width = 10, height = 8)
plot.priors(IMspExp, nsamples = 1000)
dev.off()
pdf("IMspExp_model.pdf", width = 10, height = 8)
PlotModel(IMspExp, use.alpha = FALSE, average.of.priors = FALSE)
dev.off()


# Replicate empirical data structure
IMallExp <- get.data.structure(model = IMallExp, path.to.fasta = fastas, pop.assign = popmap, sanger = TRUE)
IMallBot <- get.data.structure(model = IMallBot, path.to.fasta = fastas, pop.assign = popmap, sanger = TRUE)
IMspExp <- get.data.structure(model = IMspExp, path.to.fasta = fastas, pop.assign = popmap, sanger = TRUE)
IMspBot <- get.data.structure(model = IMspBot, path.to.fasta = fastas, pop.assign = popmap, sanger = TRUE)


# Simulate data
sim.ms.sumstat(IMallExp, nsim.blocks = 1, use.alpha = FALSE, output.name = "IMallExp", append.sims = FALSE, get.moments = FALSE, sim.block.size = 1000, path = outpath)
sim.ms.sumstat(IMallBot, nsim.blocks = 1, use.alpha = FALSE, output.name = "IMallBot", append.sims = FALSE, get.moments = FALSE, sim.block.size = 1000, path = outpath)
sim.ms.sumstat(IMspExp, nsim.blocks = 1, use.alpha = FALSE, output.name = "IMspExp", append.sims = FALSE, get.moments = FALSE, sim.block.size = 1000, path = outpath)
sim.ms.sumstat(IMspBot, nsim.blocks = 1, use.alpha = FALSE, output.name = "IMspBot", append.sims = FALSE, get.moments = FALSE, sim.block.size = 1000, path = outpath)

# Read simulations

IMallExp_sim <- read.table("IMallExp_popstats_mean.txt", header = TRUE)
IMallExp_sim <- cbind(IMallExp_sim, read.table("IMallExp_overallstats_mean.txt", header = TRUE)[, 1:3])

IMallBot_sim <- read.table("IMallBot_popstats_mean.txt", header = TRUE)
IMallBot_sim <- cbind(IMallBot_sim ,read.table("IMallBot_overallstats_mean.txt", header = TRUE)[, 1:3])

IMspExp_sim <- read.table("IMspExp_popstats_mean.txt", header = TRUE)
IMspExp_sim <- cbind(IMspExp_sim, read.table("IMspExp_overallstats_mean.txt", header = TRUE)[, 1:3])

IMspBot_sim <- read.table("IMspBot_popstats_mean.txt", header = TRUE)
IMspBot_sim <- cbind(IMspBot_sim, read.table("IMspBot_overallstats_mean.txt", header = TRUE)[, 1:3])

# combine models and plot PCA, include the IM model to compare
models <- rbind(IM_sim, IMallExp_sim, IMallBot_sim, IMspExp_sim, IMspBot_sim)
data <- c(rep("IM", nrow(IM_sim)), rep("IMallExp", nrow(IMallExp_sim)), rep("IMallBot", nrow(IMallBot_sim)), rep("IMspExp", nrow(IMspExp_sim)), rep("IMspBot", nrow(IMspBot_sim)))
pdf("pca_sim2.pdf", width = 10, height = 10)
plotPCs(models, data)
dev.off()

# Model classification with SML

# combine models
models <- rbind(IM_sim, IMallExp_sim, IMallBot_sim, IMspExp_sim, IMspBot_sim)
# index of models
data <- c(rep("IM", nrow(IM_sim)),
          rep("IMallExp", nrow(IMallExp_sim)),
          rep("IMallBot", nrow(IMallBot_sim)),
          rep("IMspExp", nrow(IMspExp_sim)),
          rep("IMspBot", nrow(IMspBot_sim))
          )
# run SML
nn_res <- train.test(models, data, observed)
# run again and combine results
nn_res <- rbind(nn_res, train.test(models, data, observed))
# run one more time and combine results
nn_res <- rbind(nn_res, train.test(models, data, observed))
rownames(nn_res) <- c(paste0("round", 1:3))
nn_res
#        IM           IMallBot  IMallExp    IMspBot    IMspExp      Accuracy Kappa
# round1 1.110098e-05 0.9207948 0.009943547 0.06921731 3.321115e-05 0.728    0.66
# round2 0.0001961465 0.7717435 0.1595619   0.05991209 0.008586386  0.7568   0.696
# round3 0.00138977   0.6941684 0.1488483   0.1414194  0.0141741    0.7592   0.699


#### Best model: IMallBot
