## Wattkast oaks spring & autumn phenology
## Figures
## Code written and annotated by JM (last updated 2024-10-11)

# This code in this script file:

# Set working directory to 'Wattkast-phenology' repository:
#setwd("./Wattkast-phenology")

# Load required packages.
require(ggplot2)
require(ggmap)
require(gridExtra)
require(reshape2)

# Function for ggplot2 theme
theme_watt <- function() {
  theme_bw() + theme(
    panel.grid = element_blank(),
    axis.title = element_text(size = 12.5),
    axis.text = element_text(size = 12.5, color = "black"),
    panel.border = element_blank(),
    axis.line = element_line(),
    plot.title = element_text(size = 12.5, margin = margin(0,0,2.5,0)),
    strip.background = element_blank(), 
    strip.text = element_text(hjust = 0, size = 12.5)
  )
}

## =============================================================================
## Figure 1: Tree-level average bud development score or leaf color score ~ DOY
## =============================================================================

# Read in data.
aut_data <- read.csv("cleaned-data/autumn-leaf-discoloration.csv")
spr_data <- read.csv("cleaned-data/spring-bud-development.csv")

# Scale DOY measurement to mean and SD for use in models.
aut_data$DOY.sc <- scale(aut_data$DOY)
spr_data$DOY.sc <- scale(spr_data$DOY)

# Get tree-level mean scores
aut_data_tree <- doBy::summaryBy(Avg.color ~ Tree.ID + Year.Survey,
                                 id = ~ DOY + DOY.sc + Early.late + Tree.type + 
                                   Year + Day.of.year,
                                 data = aut_data,
                                 FUN = mean, keep.names = TRUE)

spr_data_tree <- doBy::summaryBy(Bud.score ~ Tree.ID + Year.Survey,
                                 id = ~ DOY + DOY.sc + Early.late + Tree.type + 
                                   Year + Day.of.year,
                                 data = spr_data,
                                 FUN = mean, keep.names = TRUE)

A <- ggplot(data = spr_data_tree, 
            aes(x = as.numeric(Day.of.year), y = Bud.score))+
  geom_vline(xintercept = -Inf, size = 0.8) +
  geom_jitter(width = 0.5, size = 1, color = "limegreen") +
  geom_line(aes(group = as.factor(Tree.ID)),
            alpha = 0.2, color = "limegreen") +
  stat_summary(fun = "mean", geom = "point", size = 2.5, alpha = 0.5) +
  stat_summary(fun = "mean", geom = "line", size = 1.2, alpha = 0.5) +
  theme_watt() +
  facet_wrap(~Year) +
  scale_y_continuous(breaks = seq(1,7,by = 2))+
  scale_x_continuous(breaks = seq(130,150,by = 5))+
  labs(y = "Mean bud score", x = "Day of year",
       title = expression(paste(bold(A.), " Spring bud development")))

B <- ggplot(data = aut_data_tree, 
            aes(x = as.numeric(Day.of.year), y = Avg.color))+
  geom_vline(xintercept = -Inf, size = 0.8) +
  geom_jitter(width = 1, size = 1, color = "dodgerblue3") +
  geom_line(aes(group = as.factor(Tree.ID)),
            alpha = 0.2, color = "dodgerblue") +
  stat_summary(fun = "mean", geom = "point", size = 2.5, alpha = 0.5) +
  stat_summary(fun = "mean", geom = "line", size = 1.2, alpha = 0.5) +
  theme_watt() +
  facet_wrap(~Year) +
  scale_x_continuous(breaks = seq(265,305,by = 10))+
  labs(y = "Mean leaf color score", x = "Day of year",
       title = expression(paste(bold(B.), " Autumn leaf discoloration"))) +
  scale_y_continuous(breaks = c(0,0.5,1))

both <- gridExtra::grid.arrange(A, B, nrow = 2)

# Save (use dev.off() until 'null device 1' comes up)
#pdf(file = "figures/trees-by-DOY.pdf", width = 7.64, height = 5.93)
#run plot code
#dev.off()

## =============================================================================
## Figure 2: Variance partitioning
## =============================================================================

# Read in variance partitioning data for spring bud development.
#early_BB_var <- readRDS("2023-11-21_Wattkast_early-spring-variance-partitioning-2.RDS")
#late_BB_var <- readRDS("2023-11-21_Wattkast_late-spring-variance-partitioning-2 (1).RDS")

early_BB_var <- read.csv("output/early-spr-variance.csv")
late_BB_var <- read.csv("output/late-spr-variance.csv")

# Bind into single dataframe.
BB_var <- rbind(cbind(early_BB_var, Early.late = "early"),
                cbind(late_BB_var, Early.late = "late"))
# Keep only prop. variance columns and melt dataframe.
BB_var <- BB_var[,-(2:4)]
BB_var_melt <- melt(data = BB_var, id.vars = c('Rep', 'Early.late'))

# Read in variance partitioning data for autumn leaf discoloration.
#early_LD_var <- readRDS("2023-11-16_Wattkast_early-autumn-variance-partitioning.RDS")
#late_LD_var <- readRDS("2023-11-16_Wattkast_late-autumn-variance-partitioning.RDS")

early_LD_var <- read.csv("output/early-aut-variance.csv")
late_LD_var <- read.csv("output/late-aut-variance.csv")

# Bind into single dataframe.
LD_var <- rbind(cbind(early_LD_var, Early.late = "early"), 
                cbind(late_LD_var, Early.late = "late"))
# Keep only prop. variance columns and melt dataframe.
LD_var <- LD_var[,-(2:5)]
LD_var_melt <- melt(data = LD_var, id.vars = c('Rep', 'Early.late'))

# Figures
spr_var <- ggplot(data = BB_var_melt, 
                  aes(x = variable, y = value, color = Early.late, shape = Early.late)) +
  stat_summary(geom = "point", fun = "mean", position = position_dodge(width = 0.5), size = 2) +
  stat_summary(geom = "errorbar", fun.min = function(x) {quantile(x, prob = 0.025)}, 
               fun.max = function(x) {quantile(x, prob = 0.975)},
               position = position_dodge(width = 0.5), width = 0.4) +
  theme_watt() + theme(
    legend.position = c(0.05,1.1), legend.justification = c(0,1),
    legend.text = element_text(size = 12),
    legend.key.height = unit(1.2, "lines")
  ) +
  labs(x = "", y="Prop. variance", 
       title = expression(paste(bold(A.), " Spring bud development")), 
       color = "", shape = "") +
  scale_y_continuous(limits = c(0,1), expand = c(0,0)) +
  scale_x_discrete(limits = c("Tree.prop", "Branch.prop", "resid.prop"),
                   labels = c("Tree", "Branch", "Residual")) +
  scale_color_manual(values = c("green", "forestgreen"))

aut_var <- ggplot(data = LD_var_melt, 
                  aes(x = variable, y = value, color = Early.late, shape = Early.late)) +
  stat_summary(geom = "point", fun = "mean", position = position_dodge(width = 0.5), size = 2) +
  stat_summary(geom = "errorbar", fun.min = function(x) {quantile(x, probs = 0.025)}, 
               fun.max = function(x) {quantile(x, probs = 0.975)},
               position = position_dodge(width = 0.5), width = 0.4) +
  theme_watt() + theme(
    legend.position = c(0.05,1.1), legend.justification = c(0,1),
    legend.text = element_text(size = 12),
    legend.key.height = unit(1.2, "lines")
  ) +
  labs(x = "", y="Prop. variance", 
       title = expression(paste(bold(B.), " Autumn leaf discoloration")), 
       color = "", shape = "") +
  scale_y_continuous(limits = c(0,1), expand = c(0,0)) +
  scale_x_discrete(limits = c("Tree.prop", "Branch.prop", "Shoot.prop", "resid.prop"),
                   labels = c("Tree", "Branch", "Shoot", "Residual")) +
  scale_color_manual(values = c("dodgerblue", "dodgerblue4"))

var_fig <- gridExtra::grid.arrange(spr_var, aut_var, nrow = 2)

# Save (use dev.off() until 'null device 1' comes up)
#pdf(file = "figures/variance-partitioning.pdf", width = 3.38, height = 5.39)
#run plot code
#dev.off()

## =============================================================================
## Figure 3: Within- and between-year patterns in relative tree-specific phenology
## =============================================================================

# Read in data
tree_est <- read.csv("output/tree-phenology-estimates.csv")

# General figures for panels A-D
A <- ggplot(data = tree_est,
            aes(x = Year_2018_LD, y = Year_2019_LD)) +
  geom_point(color= "limegreen")+
  annotate("label", x = -Inf, y = Inf, label = "r = 0.63",
           hjust = 0, vjust = 1, label.padding = unit(0.5, "lines"), label.size = 0) +
  theme_watt() + theme(
    legend.position = "none"
  ) +
  labs(x = "Relative autumn phen.\n(days), 2018", 
       y = "Relative autumn phen.\n(days), 2019", 
       title = expression(paste(bold(A.), " Autumn phenology"))) 

# Panel E
D <- ggplot(data = subset(tree_est, Tree.ID != 350)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
  annotate("label", x = c(-Inf, -Inf, Inf, Inf), y = c(Inf, -Inf, Inf, -Inf), 
           hjust = c(0, 0, 1, 1), vjust = c(1, 0, 1, 0), size = 3.5,
           label = c("Early spring phen. /\nLate autumn phen.",
                     "Early spring phen. /\nEarly autumn phen.",
                     "Late spring phen. /\nLate autumn phen.",
                     "Late spring phen. /\nEarly autumn phen."),
           fontface = "italic", label.padding = unit(0.5, "lines"), label.size = 0) +
  annotate("segment", x = subset(tree_est, Tree.ID != 350)$Year_2019_BB, 
           xend = subset(tree_est, Tree.ID != 350)$Year_2020_BB,
           y = subset(tree_est, Tree.ID != 350)$Year_2019_LD, 
           yend = subset(tree_est, Tree.ID != 350)$Year_2020_LD, color = "gray",
           linewidth = 0.4) +
  geom_point(aes(x = Year_2019_BB, y = Year_2019_LD, size = Year_2019_leafy),
             color = "gray80", shape = 17) +
  geom_point(aes(x = Year_2020_BB, y = Year_2020_LD, size = Year_2020_leafy),
             color = "black", shape = 15) +
  annotate("point", x = 18, y = 20, color = "gray80", shape = 17, size = 2.5) +
  annotate("point", x = 18, y = 15, color = "black", shape = 15, size = 2.5) +
  annotate("text", x = 17, y = 25, label = "Year", hjust = 0, size = 4) +
  annotate("text", x = 19, y = 20, label = "2019", hjust = 0, size = 4) +
  annotate("text", x = 19, y = 15,  label = "2020", hjust = 0, size = 4) + 
  theme_watt() + theme(
    legend.position = "none"
  ) +
  labs(x = "Relative spring phenology (days)", 
       y = "Relative autumn phenology (days)", 
       title = expression(paste(bold(E.))),
       color = expression(paste("Year ", italic(t)))) +
  scale_size(range = c(0,3)) +
  scale_y_continuous(limits = c(-20, 42))

# All panels combined
corr_fig <- grid.arrange(
grid.arrange(
A + geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
  geom_point(color = "dodgerblue") ,

A %+% aes(x = Year_2019_BB, y = Year_2020_BB)  + 
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray")+
  geom_point(color = "limegreen") +
  labs(x = "Relative spring phen.\n(days), 2019", 
       y = "Relative spring phen.\n(days), 2020", 
       title = expression(paste(bold(B.), " Spring phenology")))+
  annotate("label", x = -Inf, y = Inf, label = "r = 0.76",
           hjust = 0, vjust = 1, label.padding = unit(0.5, "lines"), label.size = 0),

A %+% aes(x = Year_2019_LD, y = Year_2020_LD) + 
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
  geom_point(color = "dodgerblue") +
  labs(x = "Relative autumn phen.\n(days), 2019", 
       y = "Relative autumn phen.\n(days), 2020", 
       title = expression(paste(bold(C.), " Autumn phenology"))) +
  annotate("label", x = -Inf, y = Inf, label = "r = 0.61",
           hjust = 0, vjust = 1, label.padding = unit(0.5, "lines"), label.size = 0),

A %+% aes(x = Year_2019_leafy, y = Year_2020_leafy) +
  geom_point(color = "forestgreen") +
  labs(x = "Est. length of leafy\nseason (days), 2019",
       y = "Est. length of leafy\nseason (days), 2020",
       title = expression(paste(bold(D.), " Leafy season"))) +
  annotate("label", x = -Inf, y = Inf, label = "r = 0.69",
           hjust = 0, vjust = 1, label.padding = unit(0.5, "lines"), label.size = 0)

),
D,
nrow = 1, widths = c(1, 0.88))

# Save (use dev.off() until 'null device 1' comes up)
#pdf(file = "figures/phenological-correlations.pdf", 
#    width = 10.25, height = 4.68)
#run plot code
#dev.off()

## =============================================================================
## Figure 4: Leaf color score ~ insect attack
## =============================================================================

# Read in data
leaf.ins_dat <- read.csv("raw-data/leaf-insect-attack.csv")

# Figure
ggplot(data = leaf.ins_dat, 
       aes(x = Leaf.type, y = Avg.color)) +
  geom_violin(fill = "dodgerblue3", outlier.color = NA, alpha = 0.3) +
  geom_jitter(width = 0.2, height = 0, size = 0.5, color = "dodgerblue3") +
  annotate("text", x = c(1,2,3,4), y = c(1.08,1.08,1.08,1.08),
           label = c("a", "b", "c", "c"), size = 4) +
  theme_watt() + theme(
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 14, margin = margin(0,0,2.5,0))
  ) +
  labs(y = "Leaf color score", x = "Attack type") +
  scale_x_discrete(breaks = c("Control", "Abro", "Hel", "Nant"),
                   limits = c("Control", "Abro", "Hel", "Nant"),
                   labels = c("None", 
                              expression(italic("Acrocercops")), 
                              expression(italic("Neuroterus")), 
                              expression(italic("Heliozela"))), expand = c(0.12,0.12)) +
  scale_y_continuous(limits = c(0,1.1), breaks = seq(0,1, by = 0.25) ) 

# Save (use dev.off() until 'null device 1' comes up)
#pdf(file = "figures/insect-attack-violinplot.pdf", width = 4.25, height = 3.49)
#run plot code
#dev.off()

## =============================================================================
## Figure S: Relative tree phenology ~ tree size class
## =============================================================================

# Read in data
Tree.pred <- read.csv("output/relative-tree-phenology-long.csv")

grid.arrange(
  ggplot(data = Tree.pred, 
         aes(x = Tree.type, y = BB)) +
    geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
    geom_boxplot(fill = "limegreen", outlier.color = NA, alpha = 0.3) +
    geom_jitter(width = 0.15, height = 0, size = 1, color = "limegreen") +
    annotate("text", x = c(1,2,3), y = rep(25, 3),
             label = c("a", "a", "a"), size = 4) +
    theme_watt() + theme(
      axis.title = element_text(size = 14),
      plot.title = element_text(size = 14, margin = margin(0,0,2.5,0))
    ) +
    labs(y = "Relative spring phen.", x = "Tree size class") +
    scale_x_discrete(breaks = c("obs", "hier", "mother"),
                     limits = c("obs", "hier", "mother"),
                     labels = c("small", "mid", "large")),
  
ggplot(data = Tree.pred, 
       aes(x = Tree.type, y = LD)) +
  geom_hline(yintercept = 0, color = "gray", linetype = "dashed") +
  geom_boxplot(fill = "dodgerblue3", outlier.color = NA, alpha = 0.3) +
  geom_jitter(width = 0.15, height = 0, size = 1, color = "dodgerblue3") +
  annotate("text", x = c(1,2,3), y = rep(45, 3),
           label = c("a", "a", "b"), size = 4) +
  theme_watt() + theme(
    axis.title = element_text(size = 14),
    plot.title = element_text(size = 14, margin = margin(0,0,2.5,0))
  ) +
  labs(y = "Relative autumn phen.", x = "Tree size class") +
  scale_x_discrete(breaks = c("obs", "hier", "mother"),
                   limits = c("obs", "hier", "mother"),
                   labels = c("small", "mid", "large")) +
  scale_y_continuous(limits = c(-20,45) ) ,

nrow = 1)



# Save (use dev.off() until 'null device 1' comes up)
#pdf(file = "figures/relative-phenology-tree-size.pdf", width = 5.59, height = 3.47)
#run plot code
#dev.off()





## =============================================================================
## Figure S1. Geographic distance maps
## =============================================================================

require(ggmap)
library(sf)

# Read in shape data and coordinates of trees on Wattkast. Note that coordinates
#  use the Finland Uniform Coordinate System and will be translated to latitude
#  and longitude below.
watt_map <- read_sf("raw-data/Wattkast_polygon.kml")
coor <- read.csv("raw-data/Wattkast_tree_coordinates.csv")
colnames(coor) <- c("Tree_number", "Easting", "Northing")

# Read in estimates of relative tree-specific phenology
tree_pred <- read.csv("output/relative-tree-phenology-long.csv")

# Add tree coordinates to dataframe of relative tree-specific phenology
tree_pred$Easting <- coor[match(tree_pred$Tree.ID, coor$Tree_number), 'Easting']
tree_pred$Northing <- coor[match(tree_pred$Tree.ID, coor$Tree_number), 'Northing']

# Get a dataframe of just coordinates
coords <- cbind(EASTING = as.numeric(as.character(tree_pred$Easting)),
                NORTHING = as.numeric(as.character(tree_pred$Northing)))

# Make coords into a multipoint object                                   
coords_pts <- st_multipoint(na.omit(coords))
# Create geometry list, indicating that coordinates use the Finland Uniform 
#  Coordinate System (ESPG code 2393; crs = coordinate reference system)
coords_geom <- st_sfc(coords_pts, crs = 2393)

# Transform coordinates to latitude and longitude (World Geodetic System, ESPG
#  code 4326), then retrieve coordinates in matrix form
coords_latlong <- st_transform(coords_geom, crs = 4326)
coords_latlong <- as.data.frame(st_coordinates(coords_latlong))

# Add corresponding lat & long values to dataframe
tree_pred[is.na(tree_pred$Easting) == FALSE, 'longitude'] <- coords_latlong$X
tree_pred[is.na(tree_pred$Easting) == FALSE, 'latitude'] <- coords_latlong$Y

## (1) Plotting autumn phenology maps

# Get largest magnitude of relative tree-specific autumn phenology (i.e., deviance 
#  from population mean) for each year of observation
limit_2018_LD <- max(abs(subset(tree_pred, Year == 2018)$LD), na.rm = T) * c(-1, 1)
limit_2019_LD <- max(abs(subset(tree_pred, Year == 2019)$LD), na.rm = T) * c(-1, 1)
limit_2020_LD <- max(abs(subset(tree_pred, Year == 2020)$LD), na.rm = T) * c(-1, 1)

# Plot trees on map of Wattkast, with tree size class indicated by point shape
#  and relative tree-specific autumn phenology indicated by color
autumn.map <- ggplot(data = subset(tree_pred, Year == 2018)) +
  geom_sf(data = watt_map, fill = "gray98") +
  geom_point(aes(x = longitude, y = latitude, fill = LD, 
                 shape = Tree.type),size = 2, stroke = 0.1) +
  theme_bw() +theme(
    legend.position = c(0.25,0.1),
    legend.direction = "horizontal"
  ) +
  labs(x = "", y = "", fill = "Leaf discoloration\ndeviance",
       title = "Autumn 2018") +
  scale_shape_manual(values = c(21, 22, 24), guide = "none") +
  scale_fill_distiller(type = "div", palette = 1, direction = 1, limit = limit_2018_LD)

# Maps of relative tree-specific autumn phenology for each year
grid.arrange(autumn.map,
             autumn.map %+% subset(tree_pred, Year == 2019) +
               labs(x = "", y = "", fill = "Leaf discoloration\ndeviance",
                    title = "Autumn 2019") +
               scale_fill_distiller(type = "div", palette = 1, direction = 1, 
                                    limit = limit_2019_LD),
             autumn.map %+% subset(tree_pred, Year == 2020) +
               labs(x = "", y = "", fill = "Leaf discoloration\ndeviance",
                    title = "Autumn 2020")+
               scale_fill_distiller(type = "div", palette = 1, direction = 1, 
                                    limit = limit_2020_LD))


# Save (use dev.off() until 'null device 1' comes up)
#pdf(file = "figures/autumn-map.pdf", width = 7, height = 12)
#run plot code
#dev.off()

## (2) Plotting spring phenology maps

# Get largest magnitude of relative tree-specific spring phenology (i.e., deviance 
#  from population mean) for each year of observation
limit_2019_BB <- max(abs(subset(tree_pred, Year == 2019)$BB), na.rm = T) * c(-1, 1)
limit_2020_BB <- max(abs(subset(tree_pred, Year == 2020)$BB), na.rm = T) * c(-1, 1)
                                          
# Plot trees on map of Wattkast, with tree size class indicated by point shape
#  and relative tree-specific spring phenology indicated by color                     
spring.map <- ggplot(data = subset(tree_pred, Year == 2019)) +
  geom_sf(data= watt_map, fill = "gray98") +
  geom_point(aes(x = longitude, y = latitude, fill = BB, 
                 shape = Tree.type),size = 2, stroke = 0.1) +
  theme_bw() + theme(
    legend.position = c(0.25,0.1),
    legend.direction = "horizontal"
  ) +
  labs(x = "", y = "", fill = "Bud development\ndeviance",
       title = "Spring 2019") +
  scale_shape_manual(values = c(21, 22, 24), guide = "none") +
  #  scale_color_gradient2(low = "tan4", mid = "goldenrod1", high = "limegreen")+
  scale_fill_distiller(type = "div", palette = 4, limit = limit_2019_BB)

# Maps of relative tree-specific spring phenology for each year
grid.arrange(spring.map,
spring.map %+% subset(tree_pred, Year == 2020) +
  labs(x = "", y = "", fill = "Bud development\ndeviance",
       title = "Spring 2020") +
  scale_fill_distiller(type = "div", palette = 4, limit = limit_2020_BB)
)

# Save (use dev.off() until 'null device 1' comes up)
#pdf(file = "figures/spring-map.pdf", width = 7, height = 8)
#run plot code
#dev.off()

ggsave("2023-11-16_Wattkast_map-figs.png", map.figs, dpi = 600,
       width = 7.55, height = 8.5)

## =============================================================================
## Figure S1. Geographic distance maps
## =============================================================================

require(RColorBrewer)

## Herbivore or pathogen attack ~ relative phenology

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


newdat <- data.frame(expand.grid(
  YearTplus1_BB = seq(min(Watt_2019_inc$YearTplus1_BB, na.rm = T),
                      max(Watt_2019_inc$YearTplus1_BB, na.rm = T), 
                      length.out = 20),
  YearTplus1_LD = mean(Watt_2019_inc$YearTplus1_LD, na.rm = T)
))

newdat$pred <- predict(herb_2019, newdata = newdat, 
                                   type = "response", se = T)$fit
newdat$se <- predict(herb_2019, newdata = newdat, 
                       type = "response", se = T)$se.fit

diversity_2020 <- lm(Diversity ~ DOY.unsc_BB + DOY.unsc_LD, data = Watt_2020_long)
richness_2020 <- lm(Richness ~ DOY.unsc_BB + DOY.unsc_LD, data = Watt_2020_long)

summary(diversity_2020)
summary(richness_2020)

newdat2 <- data.frame(expand.grid(
  DOY.unsc_LD = seq(min(Watt_2020_long$DOY.unsc_LD, na.rm = T),
                      max(Watt_2020_long$DOY.unsc_LD, na.rm = T), 
                      length.out = 20),
  DOY.unsc_BB = mean(Watt_2020_long$DOY.unsc_BB, na.rm = T)
))

newdat2$pred <- predict(diversity_2020, newdata = newdat2, 
                                   type = "response", se = T)$fit
newdat2$se <- predict(diversity_2020, newdata = newdat2, 
                        type = "response", se = T)$se.fit


A <- ggplot() +
  geom_point(data = Watt_2020_inc, 
             aes(x = YearTplus1_BB, y = Leaves_with_herbivory/Leaves_observed), 
             shape = 15)+
  geom_point(data = Watt_2019_inc, 
             aes(x = YearTplus1_BB, y = Leaves_with_herbivory/Leaves_observed), 
             color = "dodgerblue", shape = 17)+
  geom_ribbon(data = newdat, aes(x = YearTplus1_BB, ymin = pred - se, ymax = pred + se),
              fill = "gray", alpha = 0.5) +
  geom_line(data = newdat, aes(x = YearTplus1_BB, y = pred), color = "dodgerblue",
            size = 1.2) +
  annotate("point", x = 151, y = 0.95, color = "dodgerblue", shape = 17, size = 3) +
  annotate("point", x = 151, y = 0.85,  size = 3, shape = 15) + 
  annotate("text", x = 151.8, y = 0.95, label = "2019", hjust = 0, size = 4) +
  annotate("text", x = 151.8, y = 0.85,  label = "2020", hjust = 0, size = 4) + 
  theme_watt() +
  scale_x_continuous(limits = c(132,153.5), breaks = seq(135, 150, by = 5)) +
  scale_y_continuous(limits = c(0,1)) +
  labs(x = "Day of year at bud burst", 
       y = "Prop. of leaves attacked",
       title = expression(paste(bold(A.))))



ggplot() +

  geom_point(data = Watt_2019_inc, 
             aes(x = YearTplus1_BB, y = Leaves_with_herbivory/Leaves_observed), 
             color = "limegreen", shape = 17)+
#  geom_ribbon(data = newdat, aes(x = YearTplus1_BB, ymin = pred - se, ymax = pred + se),
#              fill = "gray", alpha = 0.5) +
#  geom_line(data = newdat, aes(x = YearTplus1_BB, y = pred), color = "dodgerblue",
#            size = 1.2) +
#  annotate("point", x = 151, y = 0.95, color = "dodgerblue", shape = 17, size = 3) +
#  annotate("point", x = 151, y = 0.85,  size = 3, shape = 15) + 
#  annotate("text", x = 151.8, y = 0.95, label = "2019", hjust = 0, size = 4) +
#  annotate("text", x = 151.8, y = 0.85,  label = "2020", hjust = 0, size = 4) + 
  theme_watt() +
 # scale_x_continuous(limits = c(132,153.5), breaks = seq(135, 150, by = 5)) +
  scale_y_continuous(limits = c(0,1)) +
  labs(x = "Day of year at bud burst", 
       y = "Prop. of leaves attacked",
       title = expression(paste(bold(A.))))



C <- ggplot() +
  geom_point(data = Watt_2020_long, aes(x = DOY.unsc_LD, y = Diversity), shape = 15)+
  geom_point(data = Watt_2019_long, aes(x = DOY.unsc_LD, y = Diversity), color = "dodgerblue", shape = 17)+
  geom_ribbon(data = newdat2, aes(x = DOY.unsc_LD, ymin = pred - se, ymax = pred + se),
              fill = "gray", alpha = 0.5) +
  geom_line(data = newdat2, aes(x = DOY.unsc_LD, y = pred), 
            size = 1.2) +
  theme_watt() +
#  scale_x_continuous(limits = c(275, 300)) +
  #  scale_y_continuous(limits = c(0,1)) +
  labs(x = "Day of year at 50 % leaf senescence", 
       y = "Shannon's diversity index",
       title = expression(paste(bold(B.))))

phen.comm <- grid.arrange(A,C, nrow = 2)

ggsave("2023-11-16_Wattkast_phenology-on-insects-PM.png", phen.comm, dpi = 600,
       width = 4.12, height = 5.67)

ggplot() +
  geom_point(data = Watt_2020_inc, aes(x = YearTplus1_BB, y = Leaves_with_PM/Leaves_observed), shape = 15)+
  #  stat_smooth(data = Watt_2020_inc, aes(x = Rel.spring.phen, y = Leaves_with_herbivory/Leaves_observed),
  #              method = "glm", color = "black", family = "binomial", weights = "Leaves_observed", , linetype = "dashed") +
  geom_point(data = Watt_2019_inc, aes(x = YearTplus1_BB, y = Leaves_with_PM/Leaves_observed), color = "dodgerblue", shape = 17)+
  stat_smooth(data = Watt_2019_inc, aes(x = YearTplus1_BB, y = Leaves_with_PM/Leaves_observed),
              method = "glm", color = "dodgerblue", family = "binomial", weights = "Leaves_observed") +
  annotate("point", x = 151, y = 0.95, color = "dodgerblue", shape = 17, size = 3) +
  annotate("point", x = 151, y = 0.85,  size = 3, shape = 15) + 
  annotate("text", x = 151.8, y = 0.95, label = "2019", hjust = 0, size = 4) +
  annotate("text", x = 151.8, y = 0.85,  label = "2020", hjust = 0, size = 4) + 
  theme_watt() +
  scale_x_continuous(limits = c(132,153.5), breaks = seq(135, 150, by = 5)) +
  scale_y_continuous(limits = c(0,1)) +
  labs(x = "Day of year at bud burst", 
       y = "Prop. of leaves attacked",
       title = expression(paste(bold(A.))))

