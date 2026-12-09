# Title: Longitudinal Data Analysis for Lang R37
# Author: Keith Lohse, PhD PStat
# Date: 2026-12-08

# ---- Overview ----
# This scripts load the raw data, the results of all multivariate mixed models,
# and the bootstrapped confidence intervals for correlations between variance
# components.

# ==============================================================================
# Part 0: DEPENDENCIES & VARIABLE DEFINITIONS ----
# ==============================================================================
library(tidyverse)

# Set the directory
setwd("C:/Users/kelop/Box/LangLab/WearableSensorsForULRehab/WU_Only_WearableSensorsForULRehab/Aim2Paper/Aim2paper_analysis")
list.files()

# Read in final analytic sample raw data (from Script 06)
DATA <- read.csv("./analyticSample.csv", header=TRUE, stringsAsFactors = TRUE)

# Read in all multivariate model results (from script 06)
MODELS <- readRDS("./mv_models.rds")


# Read in correlations and boot CIs from mixed models (from script 06)
CORS <- read.csv("./mv_results_boot.csv", header=TRUE, stringsAsFactors = TRUE)


# Summary plot of Correlations ----
head(CORS)

CORS <- CORS %>% 
  mutate(
    accel = fct_relevel(accel, 
                        #Single Sensor Variables
                        "np_time", 
                        "np_magnitude", 
                        "np_magnitude_sd", 
                        #Two Sensor Variables 
                        "np_only_time", "use_ratio", 
                        "simple_magnitude_ratio", "variation_ratio",
                        #PCS
                        "PC1", "PC2"),
    accel = fct_recode(accel, 
                       #Single Sensor Variables
                       "Aff. Time" = "np_time", 
                       "Aff. Magnitude" ="np_magnitude", 
                       "Aff. Variance"="np_magnitude_sd", 
                       #Two Sensor Variables 
                       "Aff. Only Time"="np_only_time", "Use Ratio"="use_ratio", 
                       "Magnitude Ratio"="simple_magnitude_ratio", "Variation Ratio"="variation_ratio",
                       #PCS
                       "PC 1"="PC1", "PC 2"="PC2")
  )

summary(CORS$clinical)

okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
               "#0072B2", "#D55E00", "#CC79A7", "#000000")

# PROMIS UL Correlations ----
ggplot(data=CORS %>% filter(clinical=="promis_ul"), 
       aes(x=accel, y=r_slope_slope)) +
  annotate("rect", 
           xmin = 2.5, xmax = 6.5, ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.4) +
  geom_hline(yintercept = c(-1, -0.5, 0, 0.5, 1.0), 
             lty=c(1, 2, 2, 2, 1), 
             col=c("black", "grey40", "black", "grey40", "black"))+
  geom_errorbar(aes(col=type, 
                    ymin=r_slope_slope_boot_lo, 
                    ymax=r_slope_slope_boot_hi), 
                width=0.3,
                position = position_dodge(width=-0.75)) +
  geom_point(aes(fill=type), shape=21, size=2,
             position=position_dodge(width=-0.75))+
  scale_color_manual(values = okabe_ito) + 
  scale_fill_manual(values = okabe_ito) + 
  scale_x_discrete(limits=rev)+
  coord_cartesian(ylim = c(-0.25, 1)) +  
  labs(
    title    = "PROMIS Upper Extremity Slopes",
    x = NULL,
    y = "Correlation (r)",
    color="Model",
    fill="Model") + 
  theme_bw()+ coord_flip()+
  theme(axis.text.y=element_text(size=12),
        axis.text.x=element_text(size=12, angle=45, hjust=1), 
        legend.text=element_text(size=12),
        legend.title=element_text(size=12, face="bold"),
        axis.title=element_text(size=12, face="bold"),
        plot.title=element_text(size=12, face="bold", hjust=0),
        panel.grid.minor = element_blank(),
        strip.text = element_text(size=12, face="bold"),
        legend.position = "bottom")

ggsave("./fig_correlations_PROMISUL_slopes.jpeg",
       plot = last_plot(),
       scale = 1,
       width = 6,
       height = 4.5,
       dpi = 300)


ggplot(data=CORS %>% filter(clinical=="promis_ul"), 
       aes(x=accel, y=r_int_int)) +
  annotate("rect", 
           xmin = 2.5, xmax = 6.5, ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.4) +
  geom_hline(yintercept = c(-1, -0.5, 0, 0.5, 1.0), 
             lty=c(1, 2, 2, 2, 1), 
             col=c("black", "grey40", "black", "grey40", "black"))+
  geom_errorbar(aes(col=type, 
                    ymin=r_int_int_boot_lo, 
                    ymax=r_int_int_boot_hi), 
                width=0.3,
                position = position_dodge(width=-0.75)) +
  geom_point(aes(fill=type), shape=21, size=2,
             position=position_dodge(width=-0.75))+
  scale_color_manual(values = okabe_ito) + 
  scale_fill_manual(values = okabe_ito) + 
  scale_x_discrete(limits=rev)+
  coord_cartesian(ylim = c(-0.25, 1)) +  
  labs(
    title    = "PROMIS Upper Extremity Intercepts",
    x = NULL,
    y = "Correlation (r)",
    color="Model",
    fill="Model") + 
  theme_bw()+ coord_flip()+
  theme(axis.text.y=element_text(size=12),
        axis.text.x=element_text(size=12, angle=45, hjust=1), 
        legend.text=element_text(size=12),
        legend.title=element_text(size=12, face="bold"),
        axis.title=element_text(size=12, face="bold"),
        plot.title=element_text(size=12, face="bold", hjust=0),
        panel.grid.minor = element_blank(),
        strip.text = element_text(size=12, face="bold"),
        legend.position = "bottom")

ggsave("./fig_correlations_PROMISUL_intercepts.jpeg",
            plot = last_plot(),
            scale = 1,
            width = 6,
            height = 4.5,
            dpi = 300)


# ACS Global Correlations ----
ggplot(data=CORS %>% filter(clinical=="acs_globalscore"), 
       aes(x=accel, y=r_slope_slope)) +
  annotate("rect", 
           xmin = 2.5, xmax = 6.5, ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.4) +
  geom_hline(yintercept = c(-1, -0.5, 0, 0.5, 1.0), 
             lty=c(1, 2, 2, 2, 1), 
             col=c("black", "grey40", "black", "grey40", "black"))+
  geom_errorbar(aes(col=type, 
                    ymin=r_slope_slope_boot_lo, 
                    ymax=r_slope_slope_boot_hi), 
                width=0.3,
                position = position_dodge(width=-0.75)) +
  geom_point(aes(fill=type), shape=21, size=2,
             position=position_dodge(width=-0.75))+
  scale_color_manual(values = okabe_ito) + 
  scale_fill_manual(values = okabe_ito) + 
  scale_x_discrete(limits=rev)+
  coord_cartesian(ylim = c(-0.25, 1)) +  
  labs(
    title    = "ACS Global Slopes",
    x = NULL,
    y = "Correlation (r)",
    color="Model",
    fill="Model") + 
  theme_bw()+ coord_flip()+
  theme(axis.text.y=element_text(size=12),
        axis.text.x=element_text(size=12, angle=45, hjust=1), 
        legend.text=element_text(size=12),
        legend.title=element_text(size=12, face="bold"),
        axis.title=element_text(size=12, face="bold"),
        plot.title=element_text(size=12, face="bold", hjust=0),
        panel.grid.minor = element_blank(),
        strip.text = element_text(size=12, face="bold"),
        legend.position = "bottom")

ggsave("./fig_correlations_ACS_slopes.jpeg",
       plot = last_plot(),
       scale = 1,
       width = 6,
       height = 4.5,
       dpi = 300)


ggplot(data=CORS %>% filter(clinical=="acs_globalscore"), 
       aes(x=accel, y=r_int_int)) +
  annotate("rect", 
           xmin = 2.5, xmax = 6.5, ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.4) +
  geom_hline(yintercept = c(-1, -0.5, 0, 0.5, 1.0), 
             lty=c(1, 2, 2, 2, 1), 
             col=c("black", "grey40", "black", "grey40", "black"))+
  geom_errorbar(aes(col=type, 
                    ymin=r_int_int_boot_lo, 
                    ymax=r_int_int_boot_hi), 
                width=0.3,
                position = position_dodge(width=-0.75)) +
  geom_point(aes(fill=type), shape=21, size=2,
             position=position_dodge(width=-0.75))+
  scale_color_manual(values = okabe_ito) + 
  scale_fill_manual(values = okabe_ito) + 
  scale_x_discrete(limits=rev)+
  coord_cartesian(ylim = c(-0.25, 1)) +  
  labs(
    title    = "ACS Global Intercepts",
    x = NULL,
    y = "Correlation (r)",
    color="Model",
    fill="Model") + 
  theme_bw()+ coord_flip()+
  theme(axis.text.y=element_text(size=12),
        axis.text.x=element_text(size=12, angle=45, hjust=1), 
        legend.text=element_text(size=12),
        legend.title=element_text(size=12, face="bold"),
        axis.title=element_text(size=12, face="bold"),
        plot.title=element_text(size=12, face="bold", hjust=0),
        panel.grid.minor = element_blank(),
        strip.text = element_text(size=12, face="bold"),
        legend.position = "bottom")

ggsave("./fig_correlations_ACS_intercepts.jpeg",
       plot = last_plot(),
       scale = 1,
       width = 6,
       height = 4.5,
       dpi = 300)
