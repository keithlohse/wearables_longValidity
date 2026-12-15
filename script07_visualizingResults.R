# Title: Longitudinal Data Analysis for Lang R37
# Author: Keith Lohse, PhD PStat
# Date: 2026-12-014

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
setwd("C:/Users/lohse/Box/LangLab/WearableSensorsForULRehab/WU_Only_WearableSensorsForULRehab/Aim2Paper/Aim2paper_analysis")
list.files()

# Read in final analytic sample raw data (from Script 06)
DATA <- read.csv("./analyticSample.csv", header=TRUE, stringsAsFactors = TRUE)

# Reorder Dx labels for plots
DATA$dx <- factor(DATA$dx, levels = c("Control", "Stroke", "Multiple Sclerosis",
                                      "Breast Cancer", "Fracture, Distal Radius", 
                                      "Fracture, Clavicle or Proximal Humerus", 
                                      "Shoulder Pain", "Spinal Cord Injury"))


# Read in all multivariate model results (from script 06)
MODELS <- readRDS("./mv_models.rds")


# Read in correlations and boot CIs from mixed models (from script 06)
CORS <- read.csv("./mv_results_boot.csv", header=TRUE, stringsAsFactors = TRUE)



# ------------------------------------------------------------------------------
# 1. Empirical Spaghetti Plots of PROMIS and Magnitude ----
# ------------------------------------------------------------------------------

# importing CB friendly WashU Color Scheme
source("C:/Users/lohse/Box/WUSTL/washu_theme.R")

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

Fig_A1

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

Fig_A2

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
       aes(y=outcomepromis_ul.time_numeric, x=outcomenp_magnitude.time_numeric)) +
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
FigB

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
               aes(y=outcomepromis_ul.time_numeric, x=outcomenp_magnitude.time_numeric)) +
  geom_point(aes(col=dx, shape=dx), alpha=0.5, size=2.5) +
  stat_smooth(method="lm", se=TRUE, col="black", lty=2)+
  annotate("text", x = 0.5, y = -0.5, 
           label = paste("r=", round(d$r_slope_slope, 2), 
                         ",\n95%CI=[",
                         round(d$r_slope_slope_boot_lo, 2), ",", 
                         round(d$r_slope_slope_boot_hi,2), "]", sep=""))+
  scale_color_washu(values = -2) + 
  scale_color_washu(values = -2) +     
  scale_shape_manual(values=c(16, 15, 3, 7, 8, 1))+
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
FigC

ggsave("./figScatter_PROMIS_v_Magnitude_slopesWITHIN.jpeg",
       plot = FigB,
       scale = 1,
       width = 7,
       height = 5,
       dpi = 300)


# 1. Top row, with a spacer between A1 and A2
top_row <- (Fig_A1 | plot_spacer() | Fig_A2) +
  plot_layout(widths = c(1, 0.15, 1),   # spacer is 15% as wide as a panel
              tag_level = "new")        # tag this row as its own level (A1, A2)

# 2. Bottom row: keep FigB's legend and remove FigC's
bottom_row <- (FigB + 
                 guides(col = guide_legend(nrow = 2),
                        shape = guide_legend(nrow = 2))) |
  (FigC + guides(col = "none", shape = "none"))

# 3. Put it together: one legend at the bottom, bold panel tags
top_row <- (Fig_A1 + labs(tag = "A")) | plot_spacer() | Fig_A2
top_row <- top_row + plot_layout(widths = c(1, 0.15, 1))

bottom_row <- (FigB + labs(tag = "B") +
                 guides(col = guide_legend(nrow = 2),
                        shape = guide_legend(nrow = 2))) |
  (FigC + labs(tag = "C") + guides(col = "none", shape = "none"))

final_fig <- (top_row / bottom_row) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 14))

final_fig
ggsave("Figure1_combined.svg", final_fig, width = 9, height = 8)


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
PROMIS_slopes <- ggplot(data=CORS %>% filter(clinical=="promis_ul"), 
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

PROMIS_slopes

ggsave("./fig_correlations_PROMISUL_slopes.jpeg",
       plot = PROMIS_slopes,
       scale = 1,
       width = 6,
       height = 4.5,
       dpi = 300)


PROMIS_ints <- ggplot(data=CORS %>% filter(clinical=="promis_ul"), 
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

PROMIS_ints

ggsave("./fig_correlations_PROMISUL_intercepts.jpeg",
            plot = PROMIS_ints,
            scale = 1,
            width = 6,
            height = 4.5,
            dpi = 300)




PROMIS <- (PROMIS_ints | PROMIS_slopes) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = c("A")) &
  theme(legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 14))

ggsave("PROMIS_combined.svg", PROMIS, width = 9, height = 4.5)






# ACS Global Correlations ----
ACS_slopes <- ggplot(data=CORS %>% filter(clinical=="acs_globalscore"), 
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
       plot = ACS_slopes,
       scale = 1,
       width = 6,
       height = 4.5,
       dpi = 300)


ACS_ints <- ggplot(data=CORS %>% filter(clinical=="acs_globalscore"), 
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
       plot = ACS_ints,
       scale = 1,
       width = 6,
       height = 4.5,
       dpi = 300)

ACS <- (ACS_ints | ACS_slopes) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = c("A")) &
  theme(legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 14))

ggsave("ACS_combined.svg", ACS, width = 9, height = 4.5)










# DASH Correlations ----
summary(CORS$clinical)
DASH_slopes <- ggplot(data=CORS %>% filter(clinical=="dash_dissym"), 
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
    title    = "DASH Slopes",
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

ggsave("./fig_correlations_DASH_slopes.jpeg",
       plot = DASH_slopes,
       scale = 1,
       width = 6,
       height = 4.5,
       dpi = 300)


DASH_ints <- ggplot(data=CORS %>% filter(clinical=="dash_dissym"), 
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
    title    = "DASH Intercepts",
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

ggsave("./fig_correlations_DASH_intercepts.jpeg",
       plot = ACS_ints,
       scale = 1,
       width = 6,
       height = 4.5,
       dpi = 300)

DASH <- (DASH_ints | DASH_slopes) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = c("A")) &
  theme(legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 14))

ggsave("DASH_combined.svg", DASH, width = 9, height = 4.5)




# MAL AOU Correlations ----
summary(CORS$clinical)
MAL_slopes <- ggplot(data=CORS %>% filter(clinical=="mal_aou"), 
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
    title    = "MAL-AOU Slopes",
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

ggsave("./fig_correlations_MAL_slopes.jpeg",
       plot = MAL_slopes,
       scale = 1,
       width = 6,
       height = 4.5,
       dpi = 300)


MAL_ints <- ggplot(data=CORS %>% filter(clinical=="mal_aou"), 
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
    title    = "MAL-AOU Intercepts",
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

ggsave("./fig_correlations_MAL_intercepts.jpeg",
       plot = MAL_ints,
       scale = 1,
       width = 6,
       height = 4.5,
       dpi = 300)

MAL <- (MAL_ints | MAL_slopes) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = c("A")) &
  theme(legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 14))

ggsave("MAL_combined.svg", MAL, width = 9, height = 4.5)





# ==============================================================================
# Primary Analysis Figures for Paper -------------------------------------------
# The figures above are for the supplementary materials comparing our primary 
# analysis (TOTAL) to the secondary analysis within dx groups (WITHIN). Below,
# we will make and export the figures for the paper showing slopes and intercepts
# rather than TOTAL versus WITHIN


# Figure 2: PROMIS Correlations Slopes and Interceps ---------------------------
# 2A: Forest plot of PROMIS with ACCELs ----
PROMIS<-CORS %>% 
  filter(clinical=="promis_ul" & type=="total") %>%
  select(clinical, accel, r_int_int, r_slope_slope, 
         r_int_int_boot_lo, r_int_int_boot_hi, 
         r_slope_slope_boot_lo, r_slope_slope_boot_hi) %>%
  # give the point estimates a suffix so all 6 names share one pattern
  rename_with(\(x) paste0(x, "_correlation"), c(r_int_int, r_slope_slope)) %>%
  pivot_longer(
    cols = starts_with("r_"),
    names_to = c("coefficient_type", ".value"),
    names_pattern = "^r_(int_int|slope_slope)_(?:boot_)?(.*)$"
  ) %>%
  rename(LL = lo, UL = hi) %>% 
  mutate(coefficient_type = recode(coefficient_type, 
                                        int_int="Intercepts",
                                        slope_slope="Slopes"))

Fig_2A <- ggplot(data=PROMIS, 
                        aes(x=accel, y=correlation)) +
  annotate("rect", 
           xmin = 2.5, xmax = 6.5, ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.4) +
  geom_hline(yintercept = c(-1, -0.5, 0, 0.5, 1.0), 
             lty=c(1, 2, 2, 2, 1), 
             col=c("black", "grey40", "black", "grey40", "black"))+
  geom_errorbar(aes(col=coefficient_type, 
                    ymin=LL, 
                    ymax=UL), 
                width=0.3,
                position = position_dodge(width=-0.75)) +
  geom_point(aes(fill=coefficient_type, shape=coefficient_type), size=2,
             position=position_dodge(width=-0.75))+
  scale_color_manual(values=okabe_ito[c(2,1)]) + 
  scale_fill_manual(values=okabe_ito[c(2,1)]) + 
  scale_shape_manual(values=c(21,24))+
  scale_x_discrete(limits=rev)+
  labs(
    title    = "PROMIS Upper Extremity Correlations",
    x = NULL,
    y = "Correlation (r)",
    color="Coefficient", fill="Coefficient", shape="Coefficient") + 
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

Fig_2A

ggsave("./Figure2A.svg",
       plot = Fig_2A,
       scale = 1,
       width = 6,
       height = 4.5)


# 2B: Scatterplot of Intercepts ----
d <- CORS %>% 
  filter(type=="total" & clinical=="promis_ul" & accel=="Aff. Magnitude")


Fig_2B <- ggplot(data=TOTAL %>%
         mutate(dx = fct_recode(dx, # renaming long variables for plotting, applies to plot only
                                "Fracture - Distal" = "Fracture, Distal Radius",
                                "Fracture - Proximal" = "Fracture, Clavicle or Proximal Humerus")), 
       aes(x=outcomenp_magnitude, y=outcomepromis_ul)) +
  geom_point(aes(col=dx, shape=dx), alpha=0.5, size=2.5) +
  stat_smooth(method="lm", se=TRUE, col="black", lty=2)+
  annotate("text", x = -1.5, y = 2.5, 
           label = paste("r=", round(d$r_int_int, 2), 
                         ",\n95%CI=[",
                         round(d$r_int_int_boot_lo, 2), ",", 
                         round(d$r_int_int_boot_hi,2), "]", sep=""))+
  scale_color_washu()+
  scale_fill_washu()+
  scale_shape_manual(values=c(16, 17, 15, 3, 7, 8, 1))+
  scale_x_continuous(limits=c(-3,+3))+
  scale_y_continuous(limits=c(-3,+3))+
  labs(
    title    = "Multivariate Intercepts",
    y = "PROMIS Upper Extremity",
    x = "Aff. Magnitude"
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


ggsave("./Figure2B.svg",
       plot = Fig_2B,
       scale = 1,
       width = 6,
       height = 4)


# 2C: Scatterplot of Slopes ----
Fig_2C <- ggplot(data=TOTAL %>%
                   mutate(dx = fct_recode(dx, # renaming long variables for plotting, applies to plot only
                                          "Fracture - Distal" = "Fracture, Distal Radius",
                                          "Fracture - Proximal" = "Fracture, Clavicle or Proximal Humerus")), 
                 aes(x=outcomenp_magnitude.time_numeric, y=outcomepromis_ul.time_numeric)) +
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
    title    = "Multivariate Slopes",
    y = "PROMIS Upper Extremity",
    x = "Aff. Magnitude"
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

Fig_2C

ggsave("./Figure2C.svg",
       plot = Fig_2C,
       scale = 1,
       width = 6,
       height = 4)


# Export Figure 2 Combined ----
Figure_2 <- (free(Fig_2A) / Fig_2B / Fig_2C) + 
  # free stretches A to the full width so plot spaced are not constrained
  plot_layout(heights = c(1.3, 1, 1)) +
  plot_annotation(tag_levels = c("A")) +
  theme(plot.tag = element_text(face = "bold", size = 14))

ggsave("./Figure2_PROMIS_correlations.svg",
       plot = Figure_2,
       scale = 1,
       width = 6,
       height = 12)





# Figure 3:  Forestplot of ACS, DASH, and MAL ----------------------------------
# Figure 3A: ACS Global Correlations ----
ACS<-CORS %>% 
  filter(clinical=="acs_globalscore" & type=="total") %>%
  select(clinical, accel, r_int_int, r_slope_slope, 
         r_int_int_boot_lo, r_int_int_boot_hi, 
         r_slope_slope_boot_lo, r_slope_slope_boot_hi) %>%
  # give the point estimates a suffix so all 6 names share one pattern
  rename_with(\(x) paste0(x, "_correlation"), c(r_int_int, r_slope_slope)) %>%
  pivot_longer(
    cols = starts_with("r_"),
    names_to = c("coefficient_type", ".value"),
    names_pattern = "^r_(int_int|slope_slope)_(?:boot_)?(.*)$"
  ) %>%
  rename(LL = lo, UL = hi) %>% 
  mutate(coefficient_type = recode(coefficient_type, 
                                   int_int="Intercepts",
                                   slope_slope="Slopes"))

Fig_3A <- ggplot(data=ACS, 
                 aes(x=accel, y=correlation)) +
  annotate("rect", 
           xmin = 2.5, xmax = 6.5, ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.4) +
  geom_hline(yintercept = c(-1, -0.5, 0, 0.5, 1.0), 
             lty=c(1, 2, 2, 2, 1), 
             col=c("black", "grey40", "black", "grey40", "black"))+
  geom_errorbar(aes(col=coefficient_type, 
                    ymin=LL, 
                    ymax=UL), 
                width=0.3,
                position = position_dodge(width=-0.75)) +
  geom_point(aes(fill=coefficient_type, shape=coefficient_type), size=2,
             position=position_dodge(width=-0.75))+
  scale_color_manual(values=okabe_ito[c(2,1)]) + 
  scale_fill_manual(values=okabe_ito[c(2,1)]) + 
  scale_shape_manual(values=c(21,24))+
  scale_x_discrete(limits=rev)+
  labs(
    title    = "ACS Global Correlations",
    x = NULL,
    y = "Correlation (r)",
    color="Coefficient", fill="Coefficient", shape="Coefficient") + 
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

Fig_3A

ggsave("./Figure3A.svg",
       plot = Fig_3A,
       scale = 1,
       width = 6,
       height = 4.5)




# Figure 3B: DASH Global Correlations ----
DASH<-CORS %>% 
  filter(clinical=="dash_dissym" & type=="total") %>%
  select(clinical, accel, r_int_int, r_slope_slope, 
         r_int_int_boot_lo, r_int_int_boot_hi, 
         r_slope_slope_boot_lo, r_slope_slope_boot_hi) %>%
  # give the point estimates a suffix so all 6 names share one pattern
  rename_with(\(x) paste0(x, "_correlation"), c(r_int_int, r_slope_slope)) %>%
  pivot_longer(
    cols = starts_with("r_"),
    names_to = c("coefficient_type", ".value"),
    names_pattern = "^r_(int_int|slope_slope)_(?:boot_)?(.*)$"
  ) %>%
  rename(LL = lo, UL = hi) %>% 
  mutate(coefficient_type = recode(coefficient_type, 
                                   int_int="Intercepts",
                                   slope_slope="Slopes"))

Fig_3B <- ggplot(data=DASH, 
                 aes(x=accel, y=correlation)) +
  annotate("rect", 
           xmin = 2.5, xmax = 6.5, ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.4) +
  geom_hline(yintercept = c(-1, -0.5, 0, 0.5, 1.0), 
             lty=c(1, 2, 2, 2, 1), 
             col=c("black", "grey40", "black", "grey40", "black"))+
  geom_errorbar(aes(col=coefficient_type, 
                    ymin=LL, 
                    ymax=UL), 
                width=0.3,
                position = position_dodge(width=-0.75)) +
  geom_point(aes(fill=coefficient_type, shape=coefficient_type), size=2,
             position=position_dodge(width=-0.75))+
  scale_color_manual(values=okabe_ito[c(2,1)]) + 
  scale_fill_manual(values=okabe_ito[c(2,1)]) + 
  scale_shape_manual(values=c(21,24))+
  scale_x_discrete(limits=rev)+
  labs(
    title    = "DASH Correlations",
    x = NULL,
    y = "Correlation (r)",
    color="Coefficient", fill="Coefficient", shape="Coefficient") + 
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

Fig_3B

ggsave("./Figure3B.svg",
       plot = Fig_3B,
       scale = 1,
       width = 6,
       height = 4.5)




# Figure 3C: MAL- AOU Correlations ----
MAL<-CORS %>% 
  filter(clinical=="mal_aou" & type=="total") %>%
  select(clinical, accel, r_int_int, r_slope_slope, 
         r_int_int_boot_lo, r_int_int_boot_hi, 
         r_slope_slope_boot_lo, r_slope_slope_boot_hi) %>%
  # give the point estimates a suffix so all 6 names share one pattern
  rename_with(\(x) paste0(x, "_correlation"), c(r_int_int, r_slope_slope)) %>%
  pivot_longer(
    cols = starts_with("r_"),
    names_to = c("coefficient_type", ".value"),
    names_pattern = "^r_(int_int|slope_slope)_(?:boot_)?(.*)$"
  ) %>%
  rename(LL = lo, UL = hi) %>% 
  mutate(coefficient_type = recode(coefficient_type, 
                                   int_int="Intercepts",
                                   slope_slope="Slopes"))

Fig_3C <- ggplot(data=MAL, 
                 aes(x=accel, y=correlation)) +
  annotate("rect", 
           xmin = 2.5, xmax = 6.5, ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.4) +
  geom_hline(yintercept = c(-1, -0.5, 0, 0.5, 1.0), 
             lty=c(1, 2, 2, 2, 1), 
             col=c("black", "grey40", "black", "grey40", "black"))+
  geom_errorbar(aes(col=coefficient_type, 
                    ymin=LL, 
                    ymax=UL), 
                width=0.3,
                position = position_dodge(width=-0.75)) +
  geom_point(aes(fill=coefficient_type, shape=coefficient_type), size=2,
             position=position_dodge(width=-0.75))+
  scale_color_manual(values=okabe_ito[c(2,1)]) + 
  scale_fill_manual(values=okabe_ito[c(2,1)]) + 
  scale_shape_manual(values=c(21,24))+
  scale_x_discrete(limits=rev)+
  labs(
    title    = "Motor Activity Log Correlations",
    x = NULL,
    y = "Correlation (r)",
    color="Coefficient", fill="Coefficient", shape="Coefficient") + 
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

Fig_3C

ggsave("./Figure3C.svg",
       plot = Fig_3B,
       scale = 1,
       width = 6,
       height = 4.5)




# Export Figure 3 Combined ----
Figure_3 <- (Fig_3A / Fig_3B / Fig_3C) + 
  # free stretches A to the full width so plot spaced are not constrained
  plot_layout(heights = c(1, 1, 1)) +
  plot_annotation(tag_levels = c("A")) +
  theme(plot.tag = element_text(face = "bold", size = 14))

ggsave("./Figure3_OtherCorrelations.svg",
       plot = Figure_3,
       scale = 1,
       width = 6,
       height = 12)









#===============================================================================
# Saving Each Model as it's Own .txt File --------------------------------------
# For ease of reading, we will next export each item from our list of  MODELS
# saving the multivariate mixed effect model output, the ANOVA table, and 
# post-hoc tests comparing groups at each time point (for the WITHIN models where
# all clinical dx groups were included, but controls were not)


# First, let's look at the structure of our list:
str(MODELS)
MODELS$total # all "TOTAL" models
MODELS$total$promis_ul__np_magnitude # pull out a specific model 

# we can use summary()
summary(MODELS$within$promis_ul__np_magnitude)
# and anova() to get summary tables
anova(MODELS$within$promis_ul__np_magnitude)


# =============================================================================
# Write one results file per model:  results_<CLINICAL>_<ACCEL>_<TOTAL|WITHIN>.txt
#
# Each file contains:
#   1. The model summary
#   2. Type III-style tests (WITHIN models) or estimated means/slopes (TOTAL)
#   3. Post hoc tests: dx groups compared at each time point (WITHIN models)
#
# No correction for multiple comparisons is applied.
#
# If the script stops with an error part-way through, run  sink()  in the
# console to send output back to the screen.
# =============================================================================

library(nlme)
library(emmeans)

exists("MODELS") # confirm that the mv results are in the enviroment as MODELS
# MODELS <- readRDS("./mv_models.rds") # if not, uncomment this line and read it in
dir.create("./model_results", showWarnings = FALSE) # making a new subfolder to 
# save all outs outputs (one for every CLINICAL - ACCEL variable pair)
options(width = 120)   # wider lines so tables don't wrap in the text files

# Print a clearly visible heading in the text file
heading <- function(text) {
  cat("\n\n", strrep("=", 80), "\n", text, "\n", strrep("=", 80), "\n\n", sep = "")
}


for (type in c("total", "within")) {
  for (pair in names(MODELS[[type]])) {
    
    # ---- Step 1: pull out the model and the data it was fit to ---------------
    m    <- MODELS[[type]][[pair]]
    d    <- m$data                            # lme keeps a copy of its data
    clin <- strsplit(pair, "__")[[1]][1]      # e.g. "promis_ul"
    acc  <- strsplit(pair, "__")[[1]][2]      # e.g. "use_ratio"
    
    
    # ---- Step 2: start sending printed output to a text file ----------------
    file_name <- paste0("./model_results/results_", clin, "_", acc, "_", toupper(type), ".txt")
    sink(file_name)
    
    cat("Clinical outcome:", clin, "\n")
    cat("Accel outcome:   ", acc, "\n")
    cat("Model type:      ", toupper(type), "\n")
    cat("Both outcomes are z-scored, so estimates are in SD units.\n")
    
    
    # ---- Step 3: model summary ----------------------------------------------
    heading("1. MODEL SUMMARY")
    print(summary(m))
    
    
    if (type == "within") {
      
      # ---- Step 4: set up emmeans -------------------------------------------
      # The model's dx variable is 'odx', which combines outcome and dx
      # (e.g. "promis_ul.Stroke"). add_grouping() tells emmeans which outcome
      # each odx level belongs to, so dx groups are only ever compared
      # within the same outcome.
      # (suppressWarnings hides a harmless warning that 'outcome' is not a
      #  fixed effect in the model.)
      outcome_of_odx <- d$outcome[match(levels(d$odx), d$odx)]
      
      grid <- suppressWarnings(
        ref_grid(m, at = list(time_numeric = c(0, 1, 2)), data = d, nesting = NULL))
      grid <- add_grouping(grid, "outcome", "odx", outcome_of_odx)
      
      slopes <- suppressWarnings(
        emtrends(m, ~ odx, var = "time_numeric", data = d, nesting = NULL))
      slopes <- add_grouping(slopes, "outcome", "odx", outcome_of_odx)
      
      means      <- emmeans(grid, ~ odx | outcome * time_numeric)  # group means at T0/T1/T2
      dx_pairs   <- pairs(means, adjust = "none")                   # every pair of dx groups
      dx_omnibus <- test(dx_pairs, joint = TRUE,                    # do ANY dx groups differ?
                         by = c("outcome", "time_numeric"))
      
      
      # ---- Step 5: Type III-style tests, for each outcome -------------------
      heading("2. TYPE III-STYLE TESTS (separately for each outcome)")
      
      cat("dx: do the dx groups differ at T0?\n\n")
      print(dx_omnibus[dx_omnibus$time_numeric == 0, ])
      
      cat("\ntime: is the average slope across dx groups different from 0?\n\n")
      print(test(emmeans(slopes, ~ outcome)))
      
      cat("\ndx x time: do the slopes differ between dx groups?\n\n")
      print(test(pairs(emmeans(slopes, ~ odx | outcome)), joint = TRUE, by = "outcome"))
      
      
      # ---- Step 6: post hoc tests -------------------------------------------
      heading("3. POST HOC: DX GROUPS COMPARED AT EACH TIME POINT")
      
      cat("Estimated means for each dx group\n\n")
      print(means)
      
      cat("\nOverall test: do any dx groups differ at this time point?\n\n")
      print(dx_omnibus)
      
      cat("\nPairwise dx comparisons (no adjustment for multiple comparisons)\n\n")
      print(summary(dx_pairs, infer = TRUE))
      
    } else {
      
      # ---- Steps 4-6 for TOTAL models ---------------------------------------
      # TOTAL models have no dx term, so dx groups cannot be compared.
      heading("2. ESTIMATED MEANS AND SLOPES (no dx in this model)")
      
      cat("Estimated mean of each outcome at T0/T1/T2\n\n")
      print(emmeans(m, ~ outcome | time_numeric, at = list(time_numeric = c(0, 1, 2)),
                    data = d, nesting = NULL))
      
      cat("\nSlope (change per visit) for each outcome\n\n")
      print(test(emtrends(m, ~ outcome, var = "time_numeric", data = d, nesting = NULL)))
    }
    
    
    # ---- Step 7: stop writing to the file and move to the next model -------
    sink()
    message("Wrote ", file_name)
  }
}
