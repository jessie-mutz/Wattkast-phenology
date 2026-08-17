## Wattkast oaks spring & autumn phenology
## Data analysis
## Code written and annotated by JM (last updated 2024-10-11)

# This code in this script file:
# prepares data for analysis;

# Set working directory to 'Wattkast-phenology' repository:
setwd("Wattkast-phenology")

# Load required packages.
# install.packages("insight", "lme4", "ordinal", "glmmTMB", "reshape2",
#                  "doBy", "emmeans", "car", "vegan", "parallel", "performance",
#                  "tidyr", "dplyr")

require(insight)
require(lme4)
require(ordinal)
require(glmmTMB)
require(reshape2)
require(doBy)
#require(emmeans)
require(car)
#require(vegan)
require(parallel)
require(performance)
require(tidyr)
library(dplyr)

# Read in data.
aut_data <- read.csv("cleaned-data/autumn-leaf-discoloration.csv")
spr_data <- read.csv("cleaned-data/spring-bud-development.csv")

# Scale DOY measurement to mean and SD for use in models.
aut_data$DOY.sc <- scale(aut_data$DOY)
spr_data$DOY.sc <- scale(spr_data$DOY)

# Change variable class of Tree.ID, Tree.type, unique Branch and Shoot IDs, and 
# Early.late to factor for analysis.
aut_data[,c('Tree.ID', 'Tree.type', 'Branch.ID.new', 'Shoot.ID.new', 
            'Early.late')] <-
  lapply(aut_data[,c('Tree.ID', 'Tree.type', 'Branch.ID.new', 'Shoot.ID.new', 
                     'Early.late')], as.factor)

spr_data[,c('Tree.ID', 'Tree.type', 'Branch.ID.new', 'Early.late')] <-
  lapply(spr_data[,c('Tree.ID', 'Tree.type', 'Branch.ID.new', 
                     'Early.late')], as.factor)

spr_data$Bud.score <- as.factor(spr_data$Bud.score) #bud score needs to be an ordered factor




## =============================================================================
## Question 2: How do spring bud development and autumn leaf discoloration vary
## at hierarchical spatial scales, from shoot to landscape?
## =============================================================================

## ---- (1) Early and late spring bud development models

early_spr <- c('2019_1', '2020_4') # or 1-4 for 2020
mid_spr <- c('2019_2', '2020_6') # or 5-6 for 2020
late_spr <- c('2019_3', '2020_7') # or 3-4 for 2019

early_aut <- c('2019_1', '2020_3') # or 1-3 for 2020
mid_aut <- c('2019_2', '2020_4')
late_aut <- c('2019_3', '2020_5')

# JM 2026.08.06 Using survey closest to the 25% or 75% quantile of the DOY at which
#  trees reach the 3|4 transition or 50% leaf discoloration in a given year for
#  "early" and "late". Because there's such variation among years in the number of 
#  surveys and when they fall ("early" or "late"), this helps to standardize
#  number of observations.
# Only including Year and Tree.type as fixed effects
early_BB <- clmm(Bud.score ~ as.factor(Year) + Tree.type + 
                   (1|Tree.ID) + (1|Tree.ID:Branch.ID.new),
                 data = spr_data[which(spr_data$Year.Survey %in% early_spr),])

mid_BB <- clmm(Bud.score ~ as.factor(Year) + Tree.type + 
                 (1|Tree.ID) + (1|Tree.ID:Branch.ID.new),
               data = spr_data[which(spr_data$Year.Survey %in% mid_spr),])

late_BB <- clmm(Bud.score ~ as.factor(Year) + Tree.type + 
                  (1|Tree.ID) + (1|Tree.ID:Branch.ID.new),
                data = spr_data[which(spr_data$Year.Survey %in% late_spr),])

early_LD <- glmmTMB(Avg.color ~ as.factor(Year) + as.factor(Tree.type) +
                      (1|Tree.ID/Branch.ID.new/Shoot.ID.new),
                    family = ordbeta(),
                    data = aut_data[which(aut_data$Year.Survey %in% early_aut),])

mid_LD <- glmmTMB(Avg.color ~ as.factor(Year) + as.factor(Tree.type) +
                    (1|Tree.ID/Branch.ID.new/Shoot.ID.new),
                  family = ordbeta(),
                  data = aut_data[which(aut_data$Year.Survey %in% mid_aut),])

late_LD <- glmmTMB(Avg.color ~ as.factor(Year) + as.factor(Tree.type) +
                     (1|Tree.ID/Branch.ID.new/Shoot.ID.new),
                   family = ordbeta(),
                   data = aut_data[which(aut_data$Year.Survey %in% late_aut),])


## To obtain bootstrapped variance estimates:
## Function for simulating bud development data (ordered factors 1-7) from fitted
##  model, refitting model to simulated data, and extracting new variance estimates.
# j = simulation index
# model = model to use to simulate data

BB <- function(j, model){
  
  # Read in fitted model
  mod <- get(model)
  
  # Dataframe for generating predictions from sampled coefficient estimates
  newdat <- mod$model
  # colnames(newdat) <- c('Bud.score', 'Year', 'DOY.sc', 'Tree.type', 'Tree.ID',
  #                       'Branch.ID.new')
  colnames(newdat) <- c('Bud.score', 'Year', 'Tree.type', 'Tree.ID',
                        'Branch.ID.new')
  
  # Use row j of the 'simOrd1' dataframe to assign intercepts or year-specific
  # slope estimates
  newdat$Tree.type.int <- ifelse(newdat$Tree.type == "mother", simOrd1$'Tree.typemother'[j],
                                 ifelse(newdat$Tree.type == "obs", simOrd1$'Tree.typeobs'[j], 0))
  newdat$Year.int <- ifelse(newdat$Year == 2020, simOrd1$'as.factor(Year)2020'[j], 0)
  #  newdat$Year.DOY <- ifelse(newdat$Year == 2020, simOrd1$'as.factor(Year)2020:DOY.sc'[j], 0)
  
  # Assign random intercepts for Tree ID
  tree.var <- data.frame(
    Tree.ID = rownames(ranef(mod)$Tree.ID),
    Tree.int = rnorm(length( rownames(ranef(mod)$Tree.ID)), mean = 0, 
                     sd = sqrt(get_variance(mod)$var.intercept['Tree.ID']))
  )
  newdat$Tree.int <- tree.var[match(newdat$Tree.ID, tree.var$Tree.ID), 'Tree.int']
  
  # Assign random intercepts for Branch nested within Tree
  temp <- strsplit(rownames(ranef(mod)$'Tree.ID:Branch.ID.new'), "[:]")
  branch.var <- data.frame(
    Tree.ID = data.frame(t(sapply(temp,c)))[,1],
    Branch.ID = data.frame(t(sapply(temp,c)))[,2]
  )
  branch.var$Branch.int <- rnorm(length( rownames(ranef(mod)$'Tree.ID:Branch.ID.new')), mean = 0, 
                                 sd = sqrt(get_variance(mod)$var.intercept['Tree.ID:Branch.ID.new']))
  newdat$Branch.int <- branch.var[match(newdat$Branch.ID.new, branch.var$Branch.ID), 'Branch.int']
  
  # Use coefficient estimates to generate a prediction for each row
  # temp <- with(newdat, DOY.sc*simOrd1$DOY.sc[j] + Tree.type.int + Year.int + 
  #                DOY.sc*Year.DOY + Tree.int + Branch.int)
  temp <- with(newdat, Tree.type.int + Year.int + Tree.int + Branch.int)
  
  newdat$logit1 <- simOrd1$'1|2'[j] - temp
  newdat$logit2 <- simOrd1$'2|3'[j] - temp
  newdat$logit3 <- simOrd1$'3|4'[j] - temp
  newdat$logit4 <- simOrd1$'4|5'[j] - temp
  newdat$logit5 <- simOrd1$'5|6'[j] - temp
  newdat$logit6 <- simOrd1$'6|7'[j] - temp
  
  # Convert to from logit scale to probabilities and calculate cumulative prob.
  newdat %>%
    mutate_at(vars(contains("logit")), list(p = ~plogis(.))) %>%
    mutate(p1 = logit1_p,
           p2 = logit2_p - logit1_p,
           p3 = logit3_p - logit2_p,
           p4 = logit4_p - logit3_p,
           p5 = logit5_p - logit4_p,
           p6 = logit6_p - logit5_p,
           p7 = 1 - logit6_p,
           sump = p1 + p2 + p3 + p4 + p5 + p6 + p7) -> simOrd2
  
  # Sample a number 1-7 based on respective probabilities p1-p7. This is the "new"
  # data for bud development score.
  simOrd2$weighted <- apply(simOrd2[c('p1', 'p2', 'p3', 'p4', 'p5', 'p6', 'p7')], 
                            1, function(x) sample(1:7, size = 1, prob = x))
  simOrd2$weighted <- as.factor(simOrd2$weighted)
  
  try(
  # Refit the model using bootstrapped data.
    test2 <- clmm(weighted ~ as.factor(Year) + Tree.type + 
                    (1|Tree.ID) + (1|Tree.ID:Branch.ID.new), 
                  data = simOrd2)
  )
  
  # Save variance estimates.
  cat(j, " | ")
  return(c(j, 
           try(get_variance(test2, component = "intercept")$var.intercept[1:2]),
           try(get_variance(test2, component = "residual")$var.residual[1])))
  
  
} ### end of function ###

BB_early <- function(j, model){
  
  # Read in fitted model
  mod <- get(model)
  
  # Dataframe for generating predictions from sampled coefficient estimates
  newdat <- mod$model
  # colnames(newdat) <- c('Bud.score', 'Year', 'DOY.sc', 'Tree.type', 'Tree.ID',
  #                       'Branch.ID.new')
  colnames(newdat) <- c('Bud.score', 'Year', 'Tree.type', 'Tree.ID',
                        'Branch.ID.new')
  
  # Use row j of the 'simOrd1' dataframe to assign intercepts or year-specific
  # slope estimates
  newdat$Tree.type.int <- ifelse(newdat$Tree.type == "mother", simOrd1$'Tree.typemother'[j],
                                 ifelse(newdat$Tree.type == "obs", simOrd1$'Tree.typeobs'[j], 0))
  newdat$Year.int <- ifelse(newdat$Year == 2020, simOrd1$'as.factor(Year)2020'[j], 0)
  #  newdat$Year.DOY <- ifelse(newdat$Year == 2020, simOrd1$'as.factor(Year)2020:DOY.sc'[j], 0)
  
  # Assign random intercepts for Tree ID
  tree.var <- data.frame(
    Tree.ID = rownames(ranef(mod)$Tree.ID),
    Tree.int = rnorm(length( rownames(ranef(mod)$Tree.ID)), mean = 0, 
                     sd = sqrt(get_variance(mod)$var.intercept['Tree.ID']))
  )
  newdat$Tree.int <- tree.var[match(newdat$Tree.ID, tree.var$Tree.ID), 'Tree.int']
  
  # Assign random intercepts for Branch nested within Tree
  temp <- strsplit(rownames(ranef(mod)$'Tree.ID:Branch.ID.new'), "[:]")
  branch.var <- data.frame(
    Tree.ID = data.frame(t(sapply(temp,c)))[,1],
    Branch.ID = data.frame(t(sapply(temp,c)))[,2]
  )
  branch.var$Branch.int <- rnorm(length( rownames(ranef(mod)$'Tree.ID:Branch.ID.new')), mean = 0, 
                                 sd = sqrt(get_variance(mod)$var.intercept['Tree.ID:Branch.ID.new']))
  newdat$Branch.int <- branch.var[match(newdat$Branch.ID.new, branch.var$Branch.ID), 'Branch.int']
  
  # Use coefficient estimates to generate a prediction for each row
  # temp <- with(newdat, DOY.sc*simOrd1$DOY.sc[j] + Tree.type.int + Year.int + 
  #                DOY.sc*Year.DOY + Tree.int + Branch.int)
  temp <- with(newdat, Tree.type.int + Year.int + Tree.int + Branch.int)
  
  newdat$logit1 <- simOrd1$'1|2'[j] - temp
  newdat$logit2 <- simOrd1$'2|3'[j] - temp
  newdat$logit3 <- simOrd1$'3|4'[j] - temp
  newdat$logit4 <- simOrd1$'4|5'[j] - temp
  newdat$logit5 <- simOrd1$'5|6'[j] - temp
#  newdat$logit6 <- simOrd1$'6|7'[j] - temp
  
  # Convert to from logit scale to probabilities and calculate cumulative prob.
  # newdat %>%
  #   mutate_at(vars(contains("logit")), list(p = ~plogis(.))) %>%
  #   mutate(p1 = logit1_p,
  #          p2 = logit2_p - logit1_p,
  #          p3 = logit3_p - logit2_p,
  #          p4 = logit4_p - logit3_p,
  #          p5 = logit5_p - logit4_p,
  #          p6 = logit6_p - logit5_p,
  #          p7 = 1 - logit6_p,
  #          sump = p1 + p2 + p3 + p4 + p5 + p6 + p7) -> simOrd2
  
  newdat %>%
    mutate_at(vars(contains("logit")), list(p = ~plogis(.))) %>%
    mutate(p1 = logit1_p,
           p2 = logit2_p - logit1_p,
           p3 = logit3_p - logit2_p,
           p4 = logit4_p - logit3_p,
           p5 = logit5_p - logit4_p,
           p6 = 1 - logit5_p,
           sump = p1 + p2 + p3 + p4 + p5 + p6 ) -> simOrd2
  
  try(
  # Sample a number 1-7 based on respective probabilities p1-p7. This is the "new"
  # data for bud development score.
  simOrd2$weighted <- apply(simOrd2[c('p1', 'p2', 'p3', 'p4', 'p5', 'p6')], 
                            1, function(x) sample(1:6, size = 1, prob = x))
  )
  simOrd2$weighted <- as.factor(simOrd2$weighted)
  
  try(
  # Refit the model using bootstrapped data.
    test2 <- clmm(weighted ~ as.factor(Year) + Tree.type + 
                    (1|Tree.ID) + (1|Tree.ID:Branch.ID.new), 
                  data = simOrd2)
  )
  
  # Save variance estimates.
  cat(j, " | ")
  return(c(j, 
           try(get_variance(test2, component = "intercept")$var.intercept[1:2]),
           try(get_variance(test2, component = "residual")$var.residual[1])))
  
  
} ### end of function ###


## (1A) Get bootstrapped variance estimates for early spring model.

# Get coefficients and variance-covariance matrix from fitted model
coefOrd1 <- coef(early_BB)
vcovOrd1 <- vcov(early_BB) # vcov without state random effect
vcovOrd1 <- vcovOrd1[-c((nrow(vcovOrd1)-1):nrow(vcovOrd1)), 
                     -c((ncol(vcovOrd1)-1):ncol(vcovOrd1))]

# Use coefficient estimates and variance-covariance matrix to sample coefficients
# from multivariate normal distribution
set.seed(8675309)
simOrd1 <- MASS::mvrnorm(1000, coefOrd1, vcovOrd1) %>% as_tibble() %>%
  mutate(sim = seq(1:1000)) %>% select(sim, everything())

# NOT RUN: Run BB function for each row of 'simOrd1'
numCores <- detectCores()
early_BB_out <- mclapply(1:500, function (x) {BB_early(j = x, model = 'early_BB')}, 
                         mc.cores = 1)#numCores)

early_BB_out <- early_BB_out[-which(grepl("Error", early_BB_out) == TRUE)]

early_BB_sims <- data.frame(t(data.frame(early_BB_out)))
colnames(early_BB_sims) <- c("Rep", "Branch", "Tree", "resid")
rownames(early_BB_sims) <- NULL

# Calculate prop. variance at each scale
early_BB_sims$resid.prop <- with(early_BB_sims, resid/(Tree + Branch + resid))
early_BB_sims$Branch.prop <- with(early_BB_sims, Branch/(Tree + Branch + resid))
early_BB_sims$Tree.prop <- with(early_BB_sims, Tree/(Tree + Branch + resid))

write.csv(early_BB_sims, file = "output/early-spr-variance-1.csv",
          row.names = FALSE)

## (1B) Get bootstrapped variance estimates for early spring model.

# Get coefficients and variance-covariance matrix from fitted model
coefOrd1 <- coef(mid_BB)
vcovOrd1 <- vcov(mid_BB) # vcov without state random effect
vcovOrd1 <- vcovOrd1[-c((nrow(vcovOrd1)-1):nrow(vcovOrd1)), 
                     -c((ncol(vcovOrd1)-1):ncol(vcovOrd1))]

# Use coefficient estimates and variance-covariance matrix to sample coefficients
# from multivariate normal distribution
set.seed(8675309)
simOrd1 <- MASS::mvrnorm(1000, coefOrd1, vcovOrd1) %>% as_tibble() %>%
  mutate(sim = seq(1:1000)) %>% select(sim, everything())

# NOT RUN: Run BB function for each row of 'simOrd1'
numCores <- detectCores()
mid_BB_out <- mclapply(1:1000, function (x) {BB(j = x, model = 'mid_BB')}, 
                       mc.cores = 1)#numCores)

mid_BB_out <- mid_BB_out[-which(grepl("Error", mid_BB_out) == TRUE)]

mid_BB_sims <- data.frame(t(data.frame(mid_BB_out)))
colnames(mid_BB_sims) <- c("Rep", "Branch", "Tree", "resid")
rownames(mid_BB_sims) <- NULL

# Calculate prop. variance at each scale
mid_BB_sims$resid.prop <- with(mid_BB_sims, resid/(Tree + Branch + resid))
mid_BB_sims$Branch.prop <- with(mid_BB_sims, Branch/(Tree + Branch + resid))
mid_BB_sims$Tree.prop <- with(mid_BB_sims, Tree/(Tree + Branch + resid))

write.csv(mid_BB_sims, file = "output/mid-spr-variance-1.csv",
          row.names = FALSE)

## (1B) Get bootstrapped variance estimates for late spring model.

# Get coefficients and variance-covariance matrix from fitted model
coefOrd1 <- coef(late_BB)
vcovOrd1 <- vcov(late_BB) # vcov without state random effect
vcovOrd1 <- vcovOrd1[-c((nrow(vcovOrd1)-1):nrow(vcovOrd1)), 
                     -c((ncol(vcovOrd1)-1):ncol(vcovOrd1))]

# Use coefficient estimates and variance-covariance matrix to sample coefficients
# from multivariate normal distribution
set.seed(8675309)
simOrd1 <- MASS::mvrnorm(1500, coefOrd1, vcovOrd1) %>% as_tibble() %>%
  mutate(sim = seq(1:1500)) %>% select(sim, everything())

# NOT RUN: Run BB function for each row of 'simOrd1'
numCores <- detectCores()
late_BB_out <- mclapply(1:1500, function (x) {BB(j = x, model = 'late_BB')}, 
                        mc.cores = 1)#numCores)

late_BB_out <- late_BB_out[-which(grepl("Error", late_BB_out) == TRUE)]
late_BB_sims <- data.frame(t(data.frame(late_BB_out)))
colnames(late_BB_sims) <- c("Rep", "Branch", "Tree", "resid")
rownames(late_BB_sims) <- NULL

# Calculate prop. variance at each scale
late_BB_sims$resid.prop <- with(late_BB_sims, resid/(Tree + Branch + resid))
late_BB_sims$Branch.prop <- with(late_BB_sims, Branch/(Tree + Branch + resid))
late_BB_sims$Tree.prop <- with(late_BB_sims, Tree/(Tree + Branch + resid))

write.csv(late_BB_sims, file = "output/late-spr-variance.csv",
          row.names = FALSE)

## ---- (2) Early and late autumn leaf discoloration models

# early_LD <- glmmTMB(Avg.color ~ as.factor(Year) + DOY.sc + as.factor(Tree.type) +
#                       as.factor(Year):DOY.sc + (1|Tree.ID/Branch.ID.new/Shoot.ID.new),
#                     family = ordbeta(),
#                     data = aut_data[which(aut_data$Early.late == "early"),])
# 
# late_LD <- glmmTMB(Avg.color ~ as.factor(Year) + DOY.sc + as.factor(Tree.type) +
#                      as.factor(Year):DOY.sc + (1|Tree.ID/Branch.ID.new/Shoot.ID.new),
#                    family = ordbeta(),
#                    data = aut_data[which(aut_data$Early.late == "late"),])

## To obtain bootstrapped variance estimates:
## Function for simulating leaf discoloration data (on interval [0,1]) from fitted
##  model, refitting model to simulated data, and extracting new variance estimates.
# j = simulation index
# model = model to use to simulate data

eb.fun <- function(j, model) {
  
  # Read in fitted model
  mod <- get(model)
  
  # Get frame of fitted model
  df <- mod$frame
  df$Year <- df$'as.factor(Year)'
  df$Tree.type <- df$'as.factor(Tree.type)'
  
  # Simulate new data and refit model
  ysim <- unlist(simulate(mod))
  mod.temp <- glmmTMB( ysim ~ as.factor(Year) + as.factor(Tree.type) +
                         (1|Tree.ID/Branch.ID.new/Shoot.ID.new), 
                       family = ordbeta(), data = df)
  
  null_m <- update(mod.temp, formula = . ~  (1|Tree.ID/Branch.ID.new/Shoot.ID.new))
  
  # Save variance estimates
  cat(j, " | ")
  return(c(j, get_variance(mod.temp, null_model = null_m, component = "intercept")$var.intercept[1:3],
           get_variance(mod.temp, null_model = null_m, component = "residual")$var.residual[1]))
  
} ### end of function ###


## (2A) Get bootstrapped variance estimates for early autumn model.

# NOT RUN: Run eb.fun function for each row in 'simOrd1'
early_LD_out <- mclapply(1:1000, function (x) {eb.fun(j = x, model = 'early_LD')},
                         mc.cores = 1) #mc.cores = numCores)

early_LD_sims <- data.frame(t(data.frame(early_LD_out)))
colnames(early_LD_sims) <- c("Rep", "Shoot", "Branch", "Tree", "resid")
rownames(early_LD_sims) <- NULL

# Calculate prop. variance at each scale
early_LD_sims$resid.prop <- with(early_LD_sims, resid/(Tree + Branch + Shoot + resid))
early_LD_sims$Shoot.prop <- with(early_LD_sims, Shoot/(Tree + Branch + Shoot + resid))
early_LD_sims$Branch.prop <- with(early_LD_sims, Branch/(Tree + Branch + Shoot + resid))
early_LD_sims$Tree.prop <- with(early_LD_sims, Tree/(Tree + Branch + Shoot + resid))

write.csv(early_LD_sims, file = "output/early-aut-variance-1.csv",
          row.names = FALSE)

## (2B) Get bootstrapped variance estimates for mid autumn model.

# NOT RUN: Run eb.fun function for each row in 'simOrd1'
mid_LD_out <- mclapply(1:1000, function (x) {eb.fun(j = x, model = 'mid_LD')},
                         mc.cores = 1) #mc.cores = numCores)

mid_LD_sims <- data.frame(t(data.frame(mid_LD_out)))
colnames(mid_LD_sims) <- c("Rep", "Shoot", "Branch", "Tree", "resid")
rownames(mid_LD_sims) <- NULL

# Calculate prop. variance at each scale
mid_LD_sims$resid.prop <- with(mid_LD_sims, resid/(Tree + Branch + Shoot + resid))
mid_LD_sims$Shoot.prop <- with(mid_LD_sims, Shoot/(Tree + Branch + Shoot + resid))
mid_LD_sims$Branch.prop <- with(mid_LD_sims, Branch/(Tree + Branch + Shoot + resid))
mid_LD_sims$Tree.prop <- with(mid_LD_sims, Tree/(Tree + Branch + Shoot + resid))

write.csv(mid_LD_sims, file = "output/mid-aut-variance-1.csv",
          row.names = FALSE)

## (2C) Get bootstrapped variance estimates for late autumn model.

# NOT RUN: Run eb.fun function for each row in 'simOrd1'
late_LD_out <- mclapply(1:1000, function (x) {eb.fun(j = x, model = 'late_LD')},
                        mc.cores = 1)#numCores)

names(late_LD_out) <- seq_along(late_LD_out)
late_LD_out[sapply(late_LD_out, is.null)] <- NULL
late_LD_sims <- data.frame(t(data.frame(late_LD_out)))
colnames(late_LD_sims) <- c("Rep", "Shoot", "Branch", "Tree", "resid")
rownames(late_LD_sims) <- NULL

# Calculate prop. variance at each scale
late_LD_sims$resid.prop <- with(late_LD_sims, resid/(Tree + Branch + Shoot + resid))
late_LD_sims$Shoot.prop <- with(late_LD_sims, Shoot/(Tree + Branch + Shoot + resid))
late_LD_sims$Branch.prop <- with(late_LD_sims, Branch/(Tree + Branch + Shoot + resid))
late_LD_sims$Tree.prop <- with(late_LD_sims, Tree/(Tree + Branch + Shoot + resid))

write.csv(late_LD_sims, file = "output/late-aut-variance-1.csv",
          row.names = FALSE)



quantile(early_LD_sims[1:500,'Tree.prop'], probs = c(0.025,0.5,0.975))
quantile(mid_LD_sims[1:500,'Tree.prop'], probs = c(0.025,0.5,0.975))
quantile(late_LD_sims[1:500,'Tree.prop'], probs = c(0.025,0.5,0.975))

quantile(early_BB_sims[1:497,'resid.prop'], probs = c(0.025,0.5,0.975))
quantile(mid_BB_sims[1:500,'resid.prop'], probs = c(0.025,0.5,0.975))
quantile(late_BB_sims[1:500,'Tree.prop'], probs = c(0.025,0.5,0.975))
