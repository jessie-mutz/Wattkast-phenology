## Wattkast oaks spring & autumn phenology
## Data analysis
## Code written and annotated by JM (last updated 2024-10-11)

# This code in this script file:
# prepares data for analysis;

# Set working directory to 'Wattkast-phenology' repository:
#setwd("./Wattkast-phenology")

# Load required packages.
require(insight)
require(lme4)
require(ordinal)
require(glmmTMB)
require(reshape2)
require(doBy)
require(emmeans)
require(car)
require(vegan)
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
## Question 1: How do spring bud development and autumn leaf discoloration vary
## in rate and timing among trees and years?
## =============================================================================

## ---- (1) Autumn leaf discoloration
## Use ordered beta distribution ('ordbeta' family in glmmTMB) for continuous 
## proportional data on the interval [0,1]

# Compare models with and without effect of DOY varying randomly among trees.
LD_all_1 <- glmmTMB(Avg.color ~ DOY.sc + as.factor(Year) + #as.factor(Tree.type) +
                      DOY.sc:as.factor(Year) +
                      (1|Tree.ID/Branch.ID.new/Shoot.ID.new), 
                    family = ordbeta(), data = aut_data)
LD_all <- glmmTMB(Avg.color ~ DOY.sc + as.factor(Year) + a#s.factor(Tree.type) +
                    DOY.sc:as.factor(Year) +
                      (1|Tree.ID/Branch.ID.new/Shoot.ID.new) + (0 + DOY.sc|Tree.ID), 
                    family = ordbeta(), data = aut_data)
anova(LD_all, LD_all_1) #model with random slope improves fit
summary(LD_all)
Anova(LD_all)

rm(LD_all_1) #this is a big object and isn't needed anymore

# Estimate DOY at which trees reach 50 % leaf discoloration:
# 2018
attr(aut_data$DOY.sc, which = "scaled:center") +
((- fixef(LD_all)$cond['(Intercept)'])/
    (fixef(LD_all)$cond['DOY.sc']))*attr(aut_data$DOY.sc, which = "scaled:scale")
# 2019
attr(aut_data$DOY.sc, which = "scaled:center") +
((- fixef(LD_all)$cond['(Intercept)'] - fixef(LD_all)$cond['as.factor(Year)2019'])/
    (fixef(LD_all)$cond['DOY.sc']) + fixef(LD_all)$cond['DOY.sc:as.factor(Year)2019'])*attr(aut_data$DOY.sc, which = "scaled:scale")
# 2020
attr(aut_data$DOY.sc, which = "scaled:center") +
  ((- fixef(LD_all)$cond['(Intercept)'] - fixef(LD_all)$cond['as.factor(Year)2020'])/
     (fixef(LD_all)$cond['DOY.sc']) + fixef(LD_all)$cond['DOY.sc:as.factor(Year)2020'])*attr(aut_data$DOY.sc, which = "scaled:scale")

## ---- (2) Spring bud development
## Use cumulative link mixed model for ordered factors

# Compare models with and without effect of DOY varying randomly among trees.
BB_all_1 <- clmm(Bud.score ~ DOY.sc + as.factor(Year) + #as.factor(Tree.type) +
                   DOY.sc:as.factor(Year) +
                   (1|Tree.ID) + (1|Tree.ID:Branch.ID.new), 
                 data = spr_data)
BB_all <- clmm(Bud.score ~ DOY.sc + as.factor(Year) + #as.factor(Tree.type) +
                 DOY.sc:as.factor(Year) +
                   (1|Tree.ID) + (1|Tree.ID:Branch.ID.new) + (0 + DOY.sc|Tree.ID), 
                 data = spr_data)
anova(BB_all, BB_all_1) #model with random slope improves fit
summary(BB_all)
Anova(BB_all)

rm(BB_all_1) #this is a big object and isn't needed anymore

# Estimate DOY at which trees reach bud score of 4:
# 2019
attr(spr_data$DOY.sc, which = "scaled:center") + 
  ((coef(BB_all)['3|4'])/
     (coef(BB_all)['DOY.sc']))*attr(spr_data$DOY.sc, which = "scaled:scale")
# 2020
attr(spr_data$DOY.sc, which = "scaled:center") + 
  ((coef(BB_all)['3|4'] - coef(BB_all)['as.factor(Year)2020'])/
     (coef(BB_all)['DOY.sc'] + coef(BB_all)['DOY.sc:as.factor(Year)2020']))*attr(spr_data$DOY.sc, which = "scaled:scale")


## =============================================================================
## Question 2: How do spring bud development and autumn leaf discoloration vary
## at hierarchical spatial scales, from shoot to landscape?
## =============================================================================

quantile(output$Year_2019_BB_unsc, na.rm = T)
quantile(output$Year_2020_BB_unsc, na.rm = T)

table(spr_data$DOY, spr_data$Year.Survey)

quantile(output$Year_2018_LD_unsc, na.rm = T)
quantile(output$Year_2019_LD_unsc, na.rm = T)
quantile(output$Year_2020_LD_unsc, na.rm = T)

table(aut_data$DOY, aut_data$Year.Survey)

## ---- (1) Early and late spring bud development models

early_spr <- c('2019_1', '2020_4') # or 1-4 for 2020
mid_spr <- c('2019_2', '2020_6') # or 5-6 for 2020
late_spr <- c('2019_3', '2020_7') # or 3-4 for 2019

early_aut <- c('2019_1', '2020_3') # or 1-3 for 2020
mid_aut <- c('2019_2', '2020_4')
late_aut <- c('2019_3', '2020_5')

# # Early spring bud development model
# early_BB <- clmm(Bud.score ~ as.factor(Year) + DOY.sc + Tree.type + 
#                    as.factor(Year):DOY.sc +
#                    (1|Tree.ID) + (1|Tree.ID:Branch.ID.new),
#                  data = spr_data[which(spr_data$Early.late == "early"),])
# 
# # Late spring bud development model
# late_BB <- clmm(Bud.score ~ as.factor(Year) + DOY.sc + Tree.type + as.factor(Year):DOY.sc +
#                   (1|Tree.ID) + (1|Tree.ID:Branch.ID.new),
#                 control = list(iter.max = 1000),
#                 data = spr_data[which(spr_data$Early.late == "late"),])
# late_BB <- clmm(Bud.score ~ as.factor(Year) + DOY.sc + Tree.type + as.factor(Year):DOY.sc +
#                   (1|Tree.ID),
#               #  control = list(iter.max = 1000),
#                 data = spr_data[which(spr_data$Early.late == "late"),])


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


sigma(early_LD)
summary(early_LD)
get_variance(early_LD)


mid_LD <- glmmTMB(Avg.color ~ as.factor(Year) + as.factor(Tree.type) +
                     (1|Tree.ID/Branch.ID.new/Shoot.ID.new), 
                   family = ordbeta(), 
                   data = aut_data[which(aut_data$Year.Survey %in% mid_aut),])

late_LD <- glmmTMB(Avg.color ~ as.factor(Year) + as.factor(Tree.type) +
                     (1|Tree.ID/Branch.ID.new/Shoot.ID.new), 
                   family = ordbeta(), 
                   data = aut_data[which(aut_data$Year.Survey %in% late_aut),])

null_m <- update(early_LD, formula = . ~ (1|Tree.ID/Branch.ID.new/Shoot.ID.new))
null_m2 <- update(late_LD, formula = . ~ (1|Tree.ID/Branch.ID.new/Shoot.ID.new))
null_m3 <- update(mid_LD, formula = . ~ (1|Tree.ID/Branch.ID.new/Shoot.ID.new))
get_variance(early_LD, null_model = null_m)
get_variance(late_LD, null_model = null_m2)
get_variance(mid_LD, null_model = null_m3)


get_variance(early_BB)
get_variance(late_BB)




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
  
  # Refit the model using bootstrapped data.
  try(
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
early_BB_out <- mclapply(1:1000, function (x) {BB(j = x, model = 'mid_BB')}, mc.cores = 1)#numCores)

early_BB_out <- early_BB_out[-which(grepl("Error", early_BB_out) == TRUE)]

early_BB_sims <- data.frame(t(data.frame(early_BB_out)))
colnames(early_BB_sims) <- c("Rep", "Branch", "Tree", "resid")
rownames(early_BB_sims) <- NULL

# Calculate prop. variance at each scale
early_BB_sims$resid.prop <- with(early_BB_sims, resid/(Tree + Branch + resid))
early_BB_sims$Branch.prop <- with(early_BB_sims, Branch/(Tree + Branch + resid))
early_BB_sims$Tree.prop <- with(early_BB_sims, Tree/(Tree + Branch + resid))

write.csv(early_BB_sims, file = "output/early-spr-variance.csv",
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
simOrd1 <- MASS::mvrnorm(1000, coefOrd1, vcovOrd1) %>% as_tibble() %>%
  mutate(sim = seq(1:1000)) %>% select(sim, everything())

# NOT RUN: Run BB function for each row of 'simOrd1'
numCores <- detectCores()
late_BB_out <- mclapply(1:1000, function (x) {BB(j = x, model = 'late_BB')}, mc.cores = numCores)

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

early_LD <- glmmTMB(Avg.color ~ as.factor(Year) + DOY.sc + as.factor(Tree.type) +
                      as.factor(Year):DOY.sc + (1|Tree.ID/Branch.ID.new/Shoot.ID.new), 
                    family = ordbeta(), 
                    data = aut_data[which(aut_data$Early.late == "early"),])

late_LD <- glmmTMB(Avg.color ~ as.factor(Year) + DOY.sc + as.factor(Tree.type) +
                     as.factor(Year):DOY.sc + (1|Tree.ID/Branch.ID.new/Shoot.ID.new), 
                   family = ordbeta(), 
                   data = aut_data[which(aut_data$Early.late == "late"),])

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

early_LD_sims$resid <- 4.943255

# Calculate prop. variance at each scale
early_LD_sims$resid.prop <- with(early_LD_sims, resid/(Tree + Branch + Shoot + resid))
early_LD_sims$Shoot.prop <- with(early_LD_sims, Shoot/(Tree + Branch + Shoot + resid))
early_LD_sims$Branch.prop <- with(early_LD_sims, Branch/(Tree + Branch + Shoot + resid))
early_LD_sims$Tree.prop <- with(early_LD_sims, Tree/(Tree + Branch + Shoot + resid))

write.csv(early_LD_sims, file = "output/early-aut-variance.csv",
         row.names = FALSE)

## (2B) Get bootstrapped variance estimates for late autumn model.

# NOT RUN: Run eb.fun function for each row in 'simOrd1'
late_LD_out <- mclapply(1:1000, function (x) {eb.fun(j = x, model = 'late_LD')},
                       mc.cores = numCores)

names(late_LD_out) <- seq_along(late_LD_out)
late_LD_out[sapply(late_LD_out, is.null)] <- NULL
late_LD_sims <- data.frame(t(data.frame(late_LD_out)))
colnames(late_LD_sims) <- c("Rep", "Shoot", "Branch", "Tree", "resid")
rownames(late_LD_sims) <- NULL

late_LD_sims$resid <- 5.357448

# Calculate prop. variance at each scale
late_LD_sims$resid.prop <- with(late_LD_sims, resid/(Tree + Branch + Shoot + resid))
late_LD_sims$Shoot.prop <- with(late_LD_sims, Shoot/(Tree + Branch + Shoot + resid))
late_LD_sims$Branch.prop <- with(late_LD_sims, Branch/(Tree + Branch + Shoot + resid))
late_LD_sims$Tree.prop <- with(late_LD_sims, Tree/(Tree + Branch + Shoot + resid))

write.csv(late_LD_sims, file = "output/late-aut-variance.csv",
         row.names = FALSE)

## =============================================================================
## Estimating relative tree-specific phenology
## =============================================================================

# Using year-specific spring and autumn phenology models to estimate relative
#  tree phenology for each year-season combination. These estimates will be used
#  as the response variable (for drivers of relative phenology) or predictor variable
#  (for consequences of relative phenology) in subsequent analyses.

# From the Question 1 models, we know that allowing the effect of DOY to vary
#  randomly among tree improves model fit, so we adopt that random effects 
#  structure here, too.

# Fit models of autumn leaf discoloration separately for each year
LD2018 <- glmmTMB(Avg.color ~ DOY.sc +
                    (1|Tree.ID/Branch.ID.new/Shoot.ID.new) + (0 + DOY.sc|Tree.ID), 
                  family = ordbeta(), data = subset(aut_data, Year == 2018))
LD2019 <- glmmTMB(Avg.color ~ DOY.sc +
                    (1|Tree.ID/Branch.ID.new/Shoot.ID.new) + (0 + DOY.sc|Tree.ID), 
                  family = ordbeta(), data = subset(aut_data, Year == 2019))
LD2020 <- glmmTMB(Avg.color ~ DOY.sc +
                    (1|Tree.ID/Branch.ID.new/Shoot.ID.new) + (0 + DOY.sc|Tree.ID), 
                  family = ordbeta(), data = subset(aut_data, Year == 2020))

# Fit models of spring bud development separately for each year
BB2019 <- clmm(Bud.score ~ DOY.sc + 
                 (1|Tree.ID) + (1|Tree.ID:Branch.ID.new) + (0 + DOY.sc|Tree.ID), 
               data = subset(spr_data, Year == 2019))
BB2020 <- clmm(Bud.score ~ DOY.sc + 
                   (1|Tree.ID) + (1|Tree.ID:Branch.ID.new) + (0 + DOY.sc|Tree.ID), 
                 data = subset(spr_data, Year == 2020 & Tree.ID != 351))

# Create output dataframe with a row for each tree
output <- data.frame(cbind(
  Tree.ID = unique(c(as.numeric(as.character(aut_data$Tree.ID)), 
                     as.numeric(as.character(spr_data$Tree.ID))
  ))
))

for (year in 2018:2020) {

  # For autumn leaf discoloration, get model associated with a particular year.
  model_LD <- get(paste0("LD", year))
  
  # First, extract the tree-specific intercepts (int) and slopes (doy) from the
  # model and save to the output dataframe.
  output[,paste0('LDint_', year)] <- ranef(model_LD)$cond$Tree.ID[match(output$Tree.ID, 
                                                          rownames(ranef(model_LD)$cond$Tree.ID)),'(Intercept)']
  output[,paste0('LDdoy_', year)] <- ranef(model_LD)$cond$Tree.ID[match(output$Tree.ID, 
                                                           rownames(ranef(model_LD)$cond$Tree.ID)),'DOY.sc']
  
  # Then, use tree-specific intercepts and slopes to estimate the day of year at
  # which each tree reaches 50 % leaf discoloration.
  output[,paste0('Year_', year, '_LD_unsc')] <- attr(aut_data$DOY.sc, which = "scaled:center") + 
    ((- fixef(model_LD)$cond['(Intercept)'] - output[,paste0('LDint_', year)])/
       (fixef(model_LD)$cond['DOY.sc'] + output[,paste0('LDdoy_', year)]))*attr(aut_data$DOY.sc, which = "scaled:scale")
  
  # Relative tree-specific phenology is the estimated DOY at which a tree reaches
  # 50 % leaf discoloration - mean DOY at which all trees reach 50 % leaf discoloration
  # in that year.
  output[,paste0('Year_', year, '_LD')] <- output[,paste0('Year_', year, '_LD_unsc')] - 
                                                    mean(output[,paste0('Year_', year, '_LD_unsc')], na.rm = T)
  
  # For spring bud development, observations are from 2019 and 2020.
  if(year > 2018) {
    
    # Get the model associated with a particular year.
    model_BB <- get(paste0("BB", year))
    
    # First, extract the tree-specific intercepts (int) and slopes (doy) from the
    # model and save to the output dataframe.
    output[,paste0('BBint_', year)] <- ranef(model_BB)$Tree.ID[match(output$Tree.ID, 
                                                       rownames(ranef(model_BB)$Tree.ID)),'(Intercept)']
    output[,paste0('BBdoy_', year)] <- ranef(model_BB)$Tree.ID[match(output$Tree.ID, 
                                                        rownames(ranef(model_BB)$Tree.ID)),'DOY.sc']
    
    # Then, use tree-specific intercepts and slopes to estimate the day of year 
    # at which each tree reaches a bud development score of 4.
    output[,paste0('Year_', year, '_BB_unsc')] <- attr(spr_data$DOY.sc, which = "scaled:center") + 
      ((coef(model_BB)['3|4'] - output[,paste0('BBint_', year)])/
         (coef(model_BB)['DOY.sc'] + output[,paste0('BBdoy_', year)]))*attr(spr_data$DOY.sc, which = "scaled:scale")
    
    # Relative tree-specific phenology is the estimated DOY at which a tree reaches
    # a bud score of 4 - mean DOY at which all trees reach a bud score of 4
    # in that year.
    output[,paste0('Year_', year, '_BB')] <- output[,paste0('Year_', year, '_BB_unsc')] - 
                                                      mean(output[,paste0('Year_', year, '_BB_unsc')], na.rm = T)
  }
  
}

# A tree's leafy season length is relative tree-specific autumn phenology (DOY)
# minus relative tree-specific spring phenology (DOY)
output$Year_2019_leafy <- with(output, Year_2019_LD_unsc - Year_2019_BB_unsc)
output$Year_2020_leafy <- with(output, Year_2020_LD_unsc - Year_2020_BB_unsc)

# Save output file
write.csv(output, file = "output/tree-phenology-estimates.csv",
          row.names = FALSE)

# For each year, find the range in relative tree-specific autumn phenology (in days)
with(output, max(Year_2018_LD, na.rm = T) - min(Year_2018_LD, na.rm = T))
with(output, max(Year_2019_LD, na.rm = T) - min(Year_2019_LD, na.rm = T))
with(output, max(Year_2020_LD, na.rm = T) - min(Year_2020_LD, na.rm = T))

# For each year, find the range in relative tree-specific spring phenology (in days)
with(output, max(Year_2019_BB, na.rm = T) - min(Year_2019_BB, na.rm = T))
with(output, max(Year_2020_BB, na.rm = T) - min(Year_2020_BB, na.rm = T))

# For each year, find the range in leafy season length among trees (in days)
with(output, max(Year_2019_leafy, na.rm = T) - min(Year_2019_leafy, na.rm = T))
with(output, max(Year_2020_leafy, na.rm = T) - min(Year_2020_leafy, na.rm = T))

# For subsequent analyses, melt output dataframe into long-format, with columns 
# for year and season.
Tree.pred <- reshape2::melt(output, measure.vars = c('Year_2018_LD', 'Year_2019_LD',
                                                     'Year_2020_LD', 'Year_2019_BB',
                                                     'Year_2020_BB'))
# From new 'variable' column, extract Year and season (BB or LD) as separate columns.
Tree.pred$Year <- with(Tree.pred, substr(variable, start = 6, stop = 9)) 
Tree.pred$season <- with(Tree.pred, substr(variable, start = 11, stop = 12))
Tree.pred <- reshape2::dcast(Tree.pred, Year + Tree.ID ~ season, value.var = "value")

# Add column for tree size class ('Tree.type'), using aut_data.
Tree.type.list <- summaryBy(Avg.color ~ Tree.ID, id =~ Tree.type, data = aut_data)
Tree.pred$Tree.type <- Tree.type.list[match(Tree.pred$Tree.ID, Tree.type.list$Tree.ID),
                                      'Tree.type']

# Save Tree.pred file.
write.csv(Tree.pred, file = "output/relative-tree-phenology-long.csv",
          row.names = FALSE)

## =============================================================================
## Question 3: At the tree level, how consistent are relative spring and autumn
## phenology across years?
## =============================================================================

# Year-to-year correlation in relative autumn phenology
with(output, cor.test(Year_2018_LD, Year_2019_LD))
with(output, cor.test(Year_2019_LD, Year_2020_LD))

# Year-to-year correlation in relative spring phenology
with(output, cor.test(Year_2019_BB, Year_2020_BB))

# Year-to-year correlation in length of the leafy season
with(output, cor.test(Year_2019_leafy, Year_2020_leafy))

# Within-year correlation between spring and autumn phenology
with(output, cor.test(Year_2019_BB, Year_2019_LD))
with(output, cor.test(Year_2020_BB, Year_2020_LD))


## =============================================================================
## Question 4: What factors help to explain intraspecific variation in spring
## and autumn phenology?
## =============================================================================

## ---- (1) Tree size class

# Fit model for relative tree-specific autumn phenology as a function of tree
# size class
tree.type_LD <- lm(LD ~ as.factor(Year)*Tree.type, data = Tree.pred)
tree.type_LD2 <- lm(LD ~ as.factor(Year) + Tree.type, data = Tree.pred)
anova(tree.type_LD2, tree.type_LD)
summary(tree.type_LD2)
Anova(tree.type_LD2)
Anova(tree.type_LD, type = 3)

ee.tree.type_LD <- emmeans(tree.type_LD2, ~Tree.type)
contrast(ee.tree.type_LD, method = "pairwise")

# Fit model for relative tree-specific spring phenology as a function of tree
# size class
tree.type_BB <- lm(BB ~ as.factor(Year)*Tree.type, data = Tree.pred)
tree.type_BB2 <- lm(BB ~ as.factor(Year) + Tree.type, data = Tree.pred)
anova(tree.type_BB2, tree.type_BB)
summary(tree.type_BB2)
Anova(tree.type_BB2)
Anova(tree.type_BB, type = 3)

ee.tree.type_BB <- emmeans(tree.type_BB2, ~Tree.type)
contrast(ee.tree.type_BB, method = "pairwise")

## ---- (2) Microclimate

# Read in microclimate temperature data.
clim_dat <- read.csv("raw-data/microclimate-data.csv")

# Average the mean, minimum, and maximum temperatures by tree, across years.
clim_dat2 <- doBy::summaryBy(Temp_growing_season + Temp_nongrowing_season +
                              TMinInYear + TMaxInYear ~ TreeID,
                              data = clim_dat, 
                              keep.names = T)

# Add microclimate temperature predictors to Tree.pred dataframe (contains estimates
#  of relative tree-specific phenology).
Tree.pred[,c('Temp_growing_season', 'Temp_nongrowing_season',
              'TMinInYear', 'TMaxInYear')] <- 
  clim_dat2[match(Tree.pred[,'Tree.ID'], clim_dat2$TreeID), 
             c('Temp_growing_season', 'Temp_nongrowing_season',
               'TMinInYear', 'TMaxInYear')]

# Fit model for effects of microclimate on autumn tree-specific relative phenology 
clim_LD <- lm(LD ~ Temp_growing_season + Temp_nongrowing_season +
                       as.factor(Year) +  
                       Temp_growing_season:as.factor(Year) +
                       Temp_nongrowing_season:as.factor(Year),
                     data = Tree.pred)

Anova(clim_LD, type = 3)

# Fit model for effects of microclimate on spring tree-specific relative phenology
clim_BB <- lm(BB ~ Temp_growing_season + Temp_nongrowing_season +
                       as.factor(Year) +  
                       Temp_growing_season:as.factor(Year) +
                       Temp_nongrowing_season:as.factor(Year),
                     data = Tree.pred)

Anova(clim_BB, type = 3)

## ---- (3) Geographic distance and dissim. in relative tree-specific phenology

# Read in tree coordinates.
coor_dat <- read.csv("raw-data/Wattkast_tree_coordinates.csv")
colnames(coor_dat) <- c("Tree_number", "Easting", "Northing")

# Add tree coordinates to Tree.pred dataframe (contains estimates of relative 
#  tree-specific phenology)
Tree.pred$Easting <- coor[match(Tree.pred$Tree.ID, coor$Tree_number), 'Easting']
Tree.pred$Northing <- coor[match(Tree.pred$Tree.ID, coor$Tree_number), 'Northing']

# Use 'vegdist' function to construct matrices for geographic distance and 
#  dissimilarity in relative tree-specific autumn phenology (matrices constructed
#  separately for each year so that the set of trees match between the two matrix 
#  types).

# Columns to use for na.omit
LD_cols <- c('YearTplus1_LD', 'Easting', 'Northing')

# 2018
geo.dist_2018_LD <- vegdist(na.omit(Tree.pred[which(Tree.pred$YearTplus1 == 2018), 
                                               LD_cols])[,c('Easting', 'Northing')], 
                            method = "euclidean")
phen.dist_2018_LD <- vegdist(na.omit(Tree.pred[which(Tree.pred$YearTplus1 == 2018),
                                                LD_cols])[,'YearTplus1_LD'], 
                             method = "euclidean")
# 2019
geo.dist_2019_LD <- vegdist(na.omit(Tree.pred[which(Tree.pred$YearTplus1 == 2019),
                                               LD_cols])[,c('Easting', 'Northing')], 
                            method = "euclidean")
phen.dist_2019_LD <- vegdist(na.omit(Tree.pred[which(Tree.pred$YearTplus1 == 2019),
                                                LD_cols])[,'YearTplus1_LD'], 
                             method = "euclidean")
# 2020
geo.dist_2020_LD <- vegdist(na.omit(Tree.pred[which(Tree.pred$YearTplus1 == 2020),
                                               LD_cols])[,c('Easting', 'Northing')], 
                            method = "euclidean")
phen.dist_2020_LD <- vegdist(na.omit(Tree.pred[which(Tree.pred$YearTplus1 == 2020),
                                                LD_cols])[,'YearTplus1_LD'], 
                             method = "euclidean")

# Use 'vegdist' function to construct matrices for geographic distance and 
#  dissimilarity in relative tree-specific spring phenology (matrices constructed
#  separately for each year so that the set of trees match between the two matrix 
#  types).

# Columns to use for na.omit
BB_cols <- c('YearTplus1_BB', 'Easting', 'Northing')

# 2019
geo.dist_2019_BB <- vegdist(na.omit(Tree.pred[which(Tree.pred$YearTplus1 == 2019),
                                               BB_cols])[,c('Easting', 'Northing')], 
                            method = "euclidean")
phen.dist_2019_BB <- vegdist(na.omit(Tree.pred[which(Tree.pred$YearTplus1 == 2019),
                                                BB_cols])[,'YearTplus1_BB'], 
                             method = "euclidean")
# 2020
geo.dist_2020_BB <- vegdist(na.omit(Tree.pred[which(Tree.pred$YearTplus1 == 2020),
                                               BB_cols])[,c('Easting', 'Northing')], 
                            method = "euclidean")
phen.dist_2020_BB <- vegdist(na.omit(Tree.pred[which(Tree.pred$YearTplus1 == 2020),
                                                BB_cols])[,'YearTplus1_BB'], 
                             method = "euclidean")

# Mantel tests for relationship between geographic distance and dissimilarity in
# relative tree-specific phenology for each Year-Season combination.
mantel(phen.dist_2018_LD, geo.dist_2018_LD)
mantel(phen.dist_2019_LD, geo.dist_2019_LD)
mantel(phen.dist_2020_LD, geo.dist_2020_LD)
mantel(phen.dist_2019_BB, geo.dist_2019_BB)
mantel(phen.dist_2020_BB, geo.dist_2020_BB)

## ---- (4) Insect attack and leaf-level autumn discoloration

# Read in data on leaf discoloration after attack by different groups of insects.
leaf.ins_dat <- read.csv("raw-data/leaf-insect-attack.csv")

leaf.ins_dat$Attack.type <- factor(leaf.ins_dat$Leaf.type)
leaf.ins_dat$Attack.type <- relevel(leaf.ins_dat$Attack.type, ref = "Control")
leaf.ins_dat$Color.beta2 <- with(leaf.ins_dat, (Avg.color*(817-1) + 0.5)/817)

# Fit model for effect of attack type on leaf discoloration.
# leaf.ins_mod <- glmmTMB(Color.beta2 ~ Attack.type + (1|Tree.ID), data = leaf.ins_dat,
#                 family = beta_family())

leaf.ins_mod <- glmmTMB(Avg.color ~ Attack.type + (1|Tree.ID), data = leaf.ins_dat,
                family = ordbeta())

Anova(leaf.ins_mod)

hist(Watt.in$Avg.color)
hist(Watt.in$Color.beta)

Watt.in$Avg.color - Watt.in$Color.beta

###### Come back to this: compare using Color.beta2 (adjusted for use in standard
######  beta family using method described in Douma & Wheldon 2019) vs unadjusted
######  color scores with ordbeta family, as used in overall models


leaf.ins_res <- emmeans(leaf.ins_mod, ~ Attack.type, type = "response")

leaf.ins_means <- emmeans(leaf.ins_mod, ~ Attack.type)
contrast(leaf.ins_means, "pairwise", type = "response")
contrast(leaf.ins_means, "pairwise")

## =============================================================================
## Question 5: How do relative spring and autumn phenology affect attack by 
## herbivores and pathogens?
## =============================================================================

## ---- (1) Effects of relative tree-specific phenology on prop. leaves attacked

# Read in data on incidence of attack by insects and pathogens
attack.inc_2019 <- read.csv("raw-data/Wattkast_2019_treelevel.csv")
attack.inc_2020 <- read.csv("raw-data/Wattkast_2020_treelevel.csv")

# Add relative phenology values to 'attack.inc' dataframes
attack.inc_2019[,c('YearTplus1_LD', 'YearTplus1_BB')] <-
  output[match(attack.inc_2019$Tree_number, output$Tree.ID), 
         c('Year_2019_LD_unsc', 'Year_2019_BB_unsc')]

attack.inc_2020[,c('YearTplus1_LD', 'YearTplus1_BB')] <-
  output[match(attack.inc_2020$Tree_number, output$Tree.ID), 
         c('Year_2020_LD_unsc', 'Year_2020_BB_unsc')]
######## Come back to this --- check that these values from output are right,
######## and whether Tree.pred can be used instead.

# Fit models for prop. leaves attacked in 2019
herb_2019 <- glm(cbind(Leaves_with_herbivory,
                       (Leaves_observed - Leaves_with_herbivory)) ~ 
                   YearTplus1_BB + YearTplus1_LD, 
                 data = Watt_2019_inc, family = "binomial")

PM_2019 <- glm(cbind(Leaves_with_PM,
                     (Leaves_observed - Leaves_with_PM)) ~ 
                 YearTplus1_BB + YearTplus1_LD, 
               data = Watt_2019_inc, family = "binomial")

summary(herb_2019)
summary(PM_2019)

# Fit models for prop. leaves attacked in 2020
herb_2020 <- glm(cbind(Leaves_with_herbivory,
                       (Leaves_observed - Leaves_with_herbivory)) ~ 
                   YearTplus1_BB + YearTplus1_LD, 
                 data = Watt_2020_inc, family = "binomial")

PM_2020 <- glm(cbind(Leaves_with_PM,
                     (Leaves_observed - Leaves_with_PM)) ~ 
                 YearTplus1_BB + YearTplus1_LD, 
               data = Watt_2020_inc, family = "binomial")

summary(herb_2020)
summary(PM_2020)

## ---- (2) Effects of relative tree-specific phenology on insect community 
## diversity, richness, and composition

# Read in data on insect community composition
ins.comm_2019 <- read.csv("raw-data/Wattkast_2019_leaflevel.csv")
ins.comm_2020 <- read.csv("raw-data/Wattkast_2020_leaflevel.csv")

# Sum up attacks by tree and insect species.
# 2019
ins.comm_2019_sum <- doBy::summaryBy(Number ~ Tree + Species, 
                                      data = ins.comm_2019, 
                                      FUN = sum, keep.names = TRUE)
ins.comm_2019_long <- dcast(Tree ~ Species, value.var = "Number", 
                             data = ins.comm_2019_sum)
ins.comm_2019_long[is.na(ins.comm_2019_long)] <- 0

# 2020
ins.comm_2020_sum <- doBy::summaryBy(Number ~ Tree + Species, 
                                     data = ins.comm_2020, 
                                     FUN = sum, keep.names = TRUE)
ins.comm_2020_long <- dcast(Tree ~ Species, value.var = "Number", 
                            data = ins.comm_2020_sum)
ins.comm_2020_long[is.na(ins.comm_2020_long)] <- 0

# Add relative phenology values to 'ins.comm' dataframes
ins.comm_2019_long[,c('DOY.unsc_BB', 'DOY.unsc_LD')] <-
  output[match(ins.comm_2019_long$Tree, output$Tree.pred),
         c('Year_2019_BB_unsc', 'Year_2019_LD_unsc')]

ins.comm_2019_long$Richness <- rowSums(ins.comm_2019_long[,2:20] != 0)
ins.comm_2019_long$Diversity <- diversity(ins.comm_2019_long[,2:20])

ins.comm_2020_long[,c('DOY.unsc_BB', 'DOY.unsc_LD')] <-
  output[match(ins.comm_2020_long$Tree, output$Tree.pred),
         c('Year_2020_BB_unsc', 'Year_2020_LD_unsc')]

ins.comm_2020_long$Richness <- rowSums(ins.comm_2020_long[,2:21] != 0)
ins.comm_2020_long$Diversity <- diversity(ins.comm_2020_long[,2:21])

######## Come back to this --- check that these values from output are right,
######## and whether Tree.pred can be used instead.
# this was the original version
Watt_2019_long$DOY.unsc_LD <- Tree.pred2019[match(Watt_2019_long$Tree, 
                                                  Tree.pred2019$Tree.ID), 
                                            'DOY.unsc_LD']

## (2A) Fit models for diversity and richness.

# 2019
diversity_2019 <- lm(Diversity ~ DOY.unsc_BB + DOY.unsc_LD, 
                     data = ins.comm_2019_long)
richness_2019 <- lm(Richness ~ DOY.unsc_BB + DOY.unsc_LD, 
                    data = ins.comm_2019_long)

summary(diversity_2019)
summary(richness_2019)

# 2020
diversity_2020 <- lm(Diversity ~ DOY.unsc_BB + DOY.unsc_LD, 
                     data = ins.comm_2020_long)
richness_2020 <- lm(Richness ~ DOY.unsc_BB + DOY.unsc_LD, 
                    data = ins.comm_2020_long)

summary(diversity_2020)
summary(richness_2020)

## (2B) Fit PERMANOVA for effects of relative tree-specific phenology on insect 
##  community 

# Get species and environmental columns
ins.comm_2019_sp <- na.omit(ins.comm_2019_long)[,2:20]
ins.comm_2019_env <- na.omit(ins.comm_2019_long)[,21:22]

perm_2019 <- adonis2(ins.comm_2019_sp ~ DOY.unsc_BB + DOY.unsc_LD, 
                     data = ins.comm_2019_env, permutations = 999)

perm_2019

# Get species and environmental columns
ins.comm_2020_sp <- na.omit(ins.comm_2020_long)[,2:21]
ins.comm_2020_env <- na.omit(ins.comm_2020_long)[,21:23]

perm_2020 <- adonis2(ins.comm_2020_sp ~ DOY.unsc_BB + DOY.unsc_LD, 
                     data = ins.comm_2020_env, permutations = 999)

perm_2020

