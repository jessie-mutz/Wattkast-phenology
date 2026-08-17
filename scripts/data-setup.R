## Wattkast oaks spring & autumn phenology
## Data setup
## Code written and annotated by JM (last updated 2024-08-27)

# Set working directory to 'Wattkast-phenology' repository:
#setwd("./Wattkast-phenology")

# Load required packages.
require(reshape2)

## =============================================================================
## (A) Spring budburst data
## =============================================================================

# Read in spring budburst raw data
spring_data <- read.csv('raw-data/bud-development-all-years.csv')
tree_data <- read.csv('raw-data/leaf-drop-by-tree.csv')

# Correct inconsistencies in tree labels from data collection:
# 115 is actually 1153, 612 is actually 912, remove 1858
spring_data[which(spring_data$Tree.ID == 115), 'Tree.ID'] <- 1153
spring_data[which(spring_data$Tree.ID == 612), "Tree.ID"] <- 912
spring_data <- spring_data[-which(spring_data$Tree.ID == 1858),]

# Melt dataframe so that shoot-level observations are in long format.
spring_data_melt <- reshape2::melt(spring_data, id = 1:5)
spring_data_melt$Shoot.ID <- as.numeric(substr(spring_data_melt$variable, 
                                           start = 6, stop = 7))

# Assign branch ID to each bud based on shoot ID 
# (Shoot.IDs 1-3, 4-6, 7-9, and 10-12 are each on separate branches, 
# labeled branches 1-4, respectively)
shoot_branch <- c(rep(1,3), rep(2,3), rep(3,3), rep(4,3))
spring_data_melt$Branch.ID <- shoot_branch[spring_data_melt$Shoot.ID]

# Use tree_data to assign tree type
spring_data_melt$Tree.type <- tree_data$Tree.type[match(spring_data_melt$Tree.ID, tree_data$Tree.ID)]

# Add unique identifier for each tree-branch-survey combination
spring_data_melt$Branch.ID.new <- with(spring_data_melt, 
                                   paste("Br", Year, Survey.ID, Tree.ID, Branch.ID, 
                                         sep = "_"))

# Use 'value' column as bud score
spring_data_melt$Bud.score <- as.factor(spring_data_melt$value)

## Add unique survey IDs and early/late spring designations
# For each round of spring data collection, specify: week of year, day of year,
# and whether the survey occurred during "early" or "late" spring.
survey_WOY_spr <- data.frame(
  Year.Survey = c('2019_1','2019_2','2019_3','2019_4',
                  '2020_1','2020_2','2020_3','2020_4','2020_5','2020_6','2020_7'),
  Week.of.year = c(20, 20.5, 21, 21.5, 19.5, 20, 20.5, 21, 22, 22.5, 23),
  Day.of.year = c(133, 136, 140, 143, 
                  128, 132, 135, 139, 146, 149, 153),
  # 2026.07.20 JM: Changing early/late designation to be by whether it occurs before or after sbar,
  #  rather than by week (sbar_2019 = 136, sbar_2020 = 148)
  Early.late = c("early", "early", "late", "late", 
                 "early", "early", "early", "early", "early", "late", "late")
)

# Use the reference data frame to add week of year, day of year, and early/late
# to the main spring bud development dataset.
spring_data_melt$Year.Survey <- with(spring_data_melt, paste(Year, Survey.ID, sep = "_"))
spring_data_melt[,c('Week.of.year', 'Day.of.year', 'Early.late')] <-
  survey_WOY_spr[match(spring_data_melt$Year.Survey, survey_WOY_spr$Year.Survey), 
                 c('Week.of.year', 'Day.of.year', 'Early.late')]

## =============================================================================
## (B) Autumn leaf discoloration data
## =============================================================================

# Read in autumn leaf discoloration data
autumn_data <- read.csv('raw-data/leaf-discoloration-all-years.csv')
# Green + Yellow + Brown should add to 100; remove any observations where this
#  is not the case.
autumn_data$Color.sum <- with(autumn_data, Green + Yellow + Brown)
autumn_data <- autumn_data[-which(autumn_data$Color.sum != 100),]

# Add unique identifier for each tree-branch-survey combination
autumn_data$Branch.ID.new <- with(autumn_data, paste(Year, Survey.ID, Tree.ID, Branch.ID, sep = "_"))
# Add unique identifier for each tree-shoot-survey combination
autumn_data$Shoot.ID.new <- with(autumn_data, paste(Year, Survey.ID, Tree.ID, Shoot.ID, sep = "_"))

# View representation of trees across years
with(autumn_data, table(Tree.ID, Year))

# Remove 350, 418 (only observed 2018), 862 (only observed 2020)
autumn_data <- autumn_data[with(autumn_data,
                                -which(Tree.ID == 350 | 
                                         Tree.ID == 418 | 
                                         Tree.ID == 862)),]

# Remove observations from tree 892 from Surveys 1 and 2 of 2020 (average color
# score much lower than subsequent observations of this tree)
autumn_data <- autumn_data[with(autumn_data,
                                -which(Tree.ID == 892 &
                                         Survey.ID < 3 &
                                         Year == 2020)),]

## Add unique survey IDs and early/late autumn designations
# For each round of autumn data collection, specify: week of year, day of year,
# and whether the survey occurred during "early" or "late" autumn.
survey_WOY_aut <- data.frame(
  Year.Survey = c('2018_1','2018_2','2019_1','2019_2','2019_3',
                  '2020_1','2020_2','2020_3','2020_4','2020_5'),
  Week.of.year = c(38, 45, 40, 41, 42, 40, 41, 42, 43, 44),
  Day.of.year = c(260, 308, 
                  274, 283, 290, 
                  276, 281, 286, 292, 300),
  # 2026.08.05 JM: Changing early/late designation to be by whether it occurs before or after sbar,
  #  rather than by week (abar_2018 = 290, abar_2019 = 284, abar_2020 = 294)
  Early.late = c("early", "late", 
                 "early", "early", "late",
                 "early", "early", "early", "early", "late")
)

# Use the reference data frame to add week of year, day of year, and early/late
# to the main autumn leaf discoloration dataset.
autumn_data$Year.Survey <- with(autumn_data, paste(Year, Survey.ID, sep = "_"))
autumn_data[,c('Week.of.year', 'Day.of.year', 'Early.late')] <-
  survey_WOY_aut[match(autumn_data$Year.Survey, survey_WOY_aut$Year.Survey), 
                 c('Week.of.year', 'Day.of.year', 'Early.late')]

## =============================================================================
## (C) Save cleaned data
## =============================================================================

# Check that all trees are represented in both datasets
unique(autumn_data$Tree.ID)[!(unique(autumn_data$Tree.ID) %in% unique(spring_data_melt$Tree.ID))]
unique(spring_data_melt$Tree.ID)[!(unique(spring_data_melt$Tree.ID) %in% unique(autumn_data$Tree.ID))]

# Remove 418 from spring dataset -- only remaining tree that doesn't have 
#  both spring and autumn data
spring_data_melt <- spring_data_melt[-which(spring_data_melt$Tree.ID == 418),]

# Save cleaned data files to 'Wattkast-phenology/cleaned-data'
write.csv(autumn_data, "cleaned-data/autumn-leaf-discoloration.csv",
          row.names = FALSE)
write.csv(spring_data_melt, "cleaned-data/spring-bud-development.csv",
          row.names = FALSE)

