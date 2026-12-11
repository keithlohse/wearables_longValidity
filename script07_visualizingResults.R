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
library(tidyverse);
library(patchwork)

# Set the directory
setwd("C:/Users/kelop/Box/LangLab/WearableSensorsForULRehab/WU_Only_WearableSensorsForULRehab/Aim2Paper/Aim2paper_analysis")
list.files()

# Read in final analytic sample raw data (from Script 06)
DATA <- read.csv("./analyticSample.csv", header=TRUE, stringsAsFactors = TRUE)

# Read in all multivariate model results (from script 06)
MODELS <- readRDS("./mv_models.rds")


# Read in correlations and boot CIs from mixed models (from script 06)
CORS <- read.csv("./mv_results_boot.csv", header=TRUE, stringsAsFactors = TRUE)


# ------------------------------------------------------------------------------
# 1. Empirical Spaghetti Plots of PROMIS and Magnitude ----
# ------------------------------------------------------------------------------

# importing CB friendly WashU Color Scheme
source("C:/Users/kelop/Box/WUSTL/washu_theme.R")

head(DATA)


# select illustrative participants who show a big change
DATA %>% 
  group_by(participant_id) %>%
  summarise(promis_change = last(promis_ul) - first(promis_ul),
            mag_change = last(np_magnitude) - first(np_magnitude)) %>%
  arrange(desc(promis_change)) %>%
  print(n=180)

# set color pallette
okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
                "#0072B2", "#D55E00", "#CC79A7", "#000000")

# Promis UL
summary(DATA$dx)
summary(DATA$participant_id)

MEANS <- DATA %>% 
  filter(dx=="Shoulder Pain") %>%
  group_by(time_numeric) %>%
  summarise(
    promis_mean = mean(promis_ul, na.rm = TRUE),
    mag_mean = mean(np_magnitude, na.rm = TRUE),
    promis_se = sd(promis_ul, na.rm = TRUE) / sqrt(sum(!is.na(promis_ul))),
    promis_ci = qt(0.975, df = sum(!is.na(promis_ul)) - 1) * promis_se,
    mag_se = sd(np_magnitude, na.rm = TRUE) / sqrt(sum(!is.na(np_magnitude))),
    mag_ci = qt(0.975, df = sum(!is.na(np_magnitude)) - 1) * mag_se,
    .groups = "drop"
  )

Fig_A1 <- ggplot(data=DATA %>% filter(dx=="Shoulder Pain"), 
       aes(x=time_numeric, y=promis_ul)) +
  geom_line(aes(group=participant_id), color="grey40", alpha=0.5) +
  geom_line(data=DATA %>% filter(participant_id=="W230"), color=okabe_ito[6], 
            alpha=1, lwd=1) +
  geom_line(data=DATA %>% filter(participant_id=="W443"), color=okabe_ito[5], 
            alpha=1, lwd=1) +
  #stat_smooth(method="lm", lwd=1.5, se=FALSE, color="black")+
  geom_line(data=MEANS, aes(y=promis_mean), col="black", lwd=1.25) +
  geom_errorbar(data=MEANS, 
                aes(y=promis_mean,
                    ymin=promis_mean-promis_ci,
                    ymax=promis_mean+promis_ci), 
                col="black", width=0.1) +
  geom_point(data=MEANS, aes(y=promis_mean), col="black", shape=16, size=3)+
  scale_fill_washu()+
  scale_color_washu()+
  scale_x_continuous(breaks=c(seq(0,2,1))) +
  scale_y_continuous(limits=c(20, 70)) +
  labs(
    title    = "People with Shoulder Pain",
    #subtitle = sprintf(
    #  "MCID = %.2f m/s | SD = %.2f m/s | Baseline–Outcome r = %.2f | α = %.2f | %d simulations",
    #  mcid, sd_gait, rho_bl, alpha_level, nsims
    #),
    x = "Time Point",
    y = "PROMIS Upper Extremity"  ) + 
  theme_washu_bw()+
  theme(axis.text.y=element_text(size=12),
        axis.text.x=element_text(size=12), 
        legend.text=element_text(size=12),
        legend.title=element_text(size=12, face="bold"),
        axis.title=element_text(size=12, face="bold"),
        plot.title=element_text(size=12, face="bold", hjust=0),
        panel.grid.minor = element_blank(),
        strip.text = element_text(size=12, face="bold"),
        legend.position = "none")

getwd()

ggsave("./fig_PROMISUL_dxSP_overTime.jpeg",
       plot = Fig_A1,
       scale = 1,
       width = 4,
       height = 3.5,
       dpi = 300)



# Affected Magnitude
Fig_A2 <- ggplot(data=DATA %>% filter(dx=="Shoulder Pain"), 
       aes(x=time_numeric, y=np_magnitude)) +
  geom_line(aes(group=participant_id), color="grey40", alpha=0.5) +
  geom_line(data=DATA %>% filter(participant_id=="W230"), color=okabe_ito[6], 
            alpha=1, lwd=1) +
  geom_line(data=DATA %>% filter(participant_id=="W443"), color=okabe_ito[5], 
            alpha=1, lwd=1) +
  #stat_smooth(method="lm", lwd=1.5, se=FALSE, color="black")+
  geom_line(data=MEANS, aes(y=mag_mean), col="black", lwd=1.25) +
  geom_errorbar(data=MEANS, 
                aes(y=mag_mean,
                    ymin=mag_mean-mag_ci,
                    ymax=mag_mean+mag_ci), 
                col="black", width=0.1) +
  geom_point(data=MEANS, aes(y=mag_mean), col="black", shape=16, size=3)+
  scale_fill_washu()+
  scale_color_washu()+
  scale_x_continuous(breaks=c(seq(0,2,1))) +
  #scale_y_continuous(limits=c(20, 70)) +
  labs(
    title    = "People with Shoulder Pain",
    #subtitle = sprintf(
    #  "MCID = %.2f m/s | SD = %.2f m/s | Baseline–Outcome r = %.2f | α = %.2f | %d simulations",
    #  mcid, sd_gait, rho_bl, alpha_level, nsims
    #),
    x = "Time Point",
    y = "Aff. Magnitude"  ) + 
  scale_color_washu()+
  theme_washu_bw()+
  theme(axis.text.y=element_text(size=12),
        axis.text.x=element_text(size=12), 
        legend.text=element_text(size=12),
        legend.title=element_text(size=12, face="bold"),
        axis.title=element_text(size=12, face="bold"),
        plot.title=element_text(size=12, face="bold", hjust=0),
        panel.grid.minor = element_blank(),
        strip.text = element_text(size=12, face="bold"),
        legend.position = "none")

getwd()

ggsave("./fig_affMag_dxSP_overTime.jpeg",
       plot = Fig_A2,
       scale = 1,
       width = 4,
       height = 3.5,
       dpi = 300)


Fig_A1 | Fig_A2




# ------------------------------------------------------------------------------
# 2. Model-Based Slope Slope Correlations PROMIS and Magnitude ----
# ------------------------------------------------------------------------------
#library(ggpubr) # for easy calculation and insertion of r/p-values in plot

# 1. np_magnitude  vs. promis 

# m_06_total is the overall PROMIS to NP_Magnitude model (includes controls)
MODELS$total$promis_ul__np_magnitude
TOTAL <- nlme::ranef(MODELS$total$promis_ul__np_magnitude) %>%
  rownames_to_column() %>%
  rename(participant_id =rowname) %>%
  data.frame()

TOTAL <- merge(x=TOTAL,
      y=DATA %>% select(participant_id, dx) %>% group_by(participant_id) %>% slice(1), 
      by="participant_id")    

# m_06_within is the within group PROMS to NP_Magnitude Model (excludes controls)
MODELS$within$promis_ul__np_magnitude
nlme::ranef(MODELS$within$promis_ul__np_magnitude)

WITHIN <- nlme::ranef(MODELS$within$promis_ul__np_magnitude) %>%
  rownames_to_column() %>%
  rename(participant_id =rowname) %>%
  data.frame()

WITHIN <- merge(x=WITHIN,
               y=DATA %>% select(participant_id, dx) %>% group_by(participant_id) %>% slice(1), 
               by="participant_id") 


# Slope - Slope TOTAL correlations
head(CORS)

d <- CORS %>% 
  filter(type=="total" & clinical=="promis_ul" & accel=="np_magnitude")

FigB <- ggplot(data=TOTAL %>%
         mutate(dx = fct_recode(dx, # renaming long variables for plotting, applies to plot only
                                "Fracture - Distal" = "Fracture, Distal Radius",
                                "Fracture - Proximal" = "Fracture, Clavicle or Proximal Humerus")), 
       aes(x=outcomepromis_ul.time_numeric, y=outcomenp_magnitude.time_numeric)) +
  geom_point(aes(col=dx, shape=dx), alpha=0.5, size=2.5) +
  stat_smooth(method="lm", se=TRUE, col="black", lty=2)+
  annotate("text", x = 0.5, y = -0.5, 
           label = paste("r=", round(d$r_slope_slope, 2), 
                         ",\n95%CI=[",
                         round(d$r_slope_slope_boot_lo, 2), ",", 
                         round(d$r_slope_slope_boot_hi,2), "]", sep=""))+
  scale_color_washu()+
  scale_fill_washu()+
  scale_shape_manual(values=c(16, 17, 15, 3, 7, 8, 1))+
  scale_x_continuous(limits=c(-1,+1))+
  scale_y_continuous(limits=c(-1,+1))+
  labs(
    title    = "Total Variance (Controls Included)",
    y = "PROMIS Upper Extremity Slope",
    x = "Aff. Magnitude Slope"
  ) + theme_washu_bw()+
  theme(axis.text.y=element_text(size=12),
        axis.text.x=element_text(size=12, angle=45, hjust=1), 
        legend.text=element_text(size=10),
        legend.title=element_text(size=10, face="bold"),
        axis.title=element_text(size=12, face="bold"),
        plot.title=element_text(size=12, face="bold", hjust=0),
        panel.grid.minor = element_blank(),
        strip.text = element_text(size=12, face="bold"),
        legend.position = "right")


ggsave("./figScatter_PROMIS_v_Magnitude_slopesTOTAL.jpeg",
       plot = FigB,
       scale = 1,
       width = 7,
       height = 5,
       dpi = 300)




# Slope - Slope WITHIN correlations

d <- CORS %>% 
  filter(type=="within" & clinical=="promis_ul" & accel=="np_magnitude")

FigC <- ggplot(data=WITHIN %>%
                 mutate(dx = fct_recode(dx, # renaming long variables for plotting, applies to plot only
                                        "Fracture - Distal" = "Fracture, Distal Radius",
                                        "Fracture - Proximal" = "Fracture, Clavicle or Proximal Humerus")), 
               aes(x=outcomepromis_ul.time_numeric, y=outcomenp_magnitude.time_numeric)) +
  geom_point(aes(col=dx, shape=dx), alpha=0.5, size=2.5) +
  stat_smooth(method="lm", se=TRUE, col="black", lty=2)+
  annotate("text", x = 0.5, y = -0.5, 
           label = paste("r=", round(d$r_slope_slope, 2), 
                         ",\n95%CI=[",
                         round(d$r_slope_slope_boot_lo, 2), ",", 
                         round(d$r_slope_slope_boot_hi,2), "]", sep=""))+
  scale_color_washu()+
  scale_fill_washu()+
  scale_shape_manual(values=c(16, 17, 15, 3, 7, 8, 1))+
  scale_x_continuous(limits=c(-1,+1))+
  scale_y_continuous(limits=c(-1,+1))+
  labs(
    title    = "Within Group Variance (Controls Excluded)",
    y = "PROMIS Upper Extremity Slope",
    x = "Aff. Magnitude Slope"
  ) + theme_washu_bw()+
  theme(axis.text.y=element_text(size=12),
        axis.text.x=element_text(size=12, angle=45, hjust=1), 
        legend.text=element_text(size=10),
        legend.title=element_text(size=10, face="bold"),
        axis.title=element_text(size=12, face="bold"),
        plot.title=element_text(size=12, face="bold", hjust=0),
        panel.grid.minor = element_blank(),
        strip.text = element_text(size=12, face="bold"),
        legend.position = "right")


ggsave("./figScatter_PROMIS_v_Magnitude_slopesWITHIN.jpeg",
       plot = FigB,
       scale = 1,
       width = 7,
       height = 5,
       dpi = 300)


(Fig_A1 | Fig_A2) / (FigB | FigC)



# ------------------------------------------------------------------------------
# 3. Summary plot of Correlations ----
# ------------------------------------------------------------------------------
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
  scale_color_washu() + 
  scale_fill_washu() + 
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
  scale_color_washu() + 
  scale_fill_washu() + 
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
  scale_color_washu() + 
  scale_fill_washu() + 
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
  scale_color_washu() + 
  scale_fill_washu() + 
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
