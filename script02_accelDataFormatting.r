# Wearables R37 Data Flow Pipeline
# Script 02: Formatting/Aggregating Accelerometer Data
# Author: Keith Lohse, PhD, PStat
# Date: 2025-09-30

# Setting up the Workspace ----
#Clear existing data and graphics
rm(list=ls())
graphics.off()
# Load libraries 
library(Hmisc); library(tidyverse); library(psych)

# Set working directory to Box folder ----
# Need to set a final location for raw data to be saved
# setwd("C:/Users/kelop/Box/Collaboration/Catherine Lang/wearables_R37/data_workflow")

# set WD via a GUI:
set_working_directory <- function() {
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    folder <- rstudioapi::selectDirectory(caption = "Select folder for outputs")
    if (!is.null(folder)) {
      setwd(folder)
      message("Working directory set to:\n", folder)
    } else {
      stop("No folder selected. Script stopped.")
    }
  } else {
    stop("This function requires RStudio to use the GUI directory chooser.")
  }
}

# Set working directory via GUI to DataAnalysisPipelineScripts folder:
set_working_directory()


# Import the cleaned data from the Exports Folder----
list.files("./exports/")

load_my_data <- function() {
  message("Please select your CSV data file.")
  file_path <- file.choose()
  read.csv(file_path, header=TRUE, stringsAsFactors = TRUE)
}


# Import the cleaned data with the most recent date:
ACCEL <- load_my_data()

# ACCEL=read.csv("./exports/data_Cleaned_2025-09-30.csv",
#               header=TRUE, stringsAsFactors = TRUE)


# Mutate Accel Data from Wide to Long ----
colnames(ACCEL)
str(ACCEL)

ACCEL_LONG <- ACCEL %>% 
  select(participant_id, redcap_event_name, site, dx, dominant_side, affside, 
         d1_wear_time:d1_r_arc_length, # day 1 variables
         d2_wear_time:d2_r_arc_length # day 2 variables
         ) %>% 
  pivot_longer(cols=d1_wear_time:d2_r_arc_length,
                          names_to= "variable",
                          values_to = "value") %>%
  mutate(day = map_chr(str_split(variable, "_", n=2), 1),
         variable = map_chr(str_split(variable, "_", n=2), 2)) %>%
  pivot_wider(names_from = "variable",
              values_from = "value")


# Converting duration Variables to Hours ----
ACCEL_LONG$total_no_mvt_time <- round((ACCEL_LONG$total_no_mvt_time*ACCEL_LONG$wear_time)/60 ,3)
ACCEL_LONG$total_mvt_time <- round((ACCEL_LONG$total_mvt_time*ACCEL_LONG$wear_time)/60 ,3)
ACCEL_LONG$simultaneous_time <- round((ACCEL_LONG$simultaneous_time*ACCEL_LONG$wear_time)/60 ,3)
ACCEL_LONG$l_time <- round((ACCEL_LONG$l_time*ACCEL_LONG$wear_time)/60 ,3)
ACCEL_LONG$r_time <- round((ACCEL_LONG$r_time*ACCEL_LONG$wear_time)/60 ,3)
ACCEL_LONG$l_only_time <- round((ACCEL_LONG$l_only_time*ACCEL_LONG$wear_time)/60 ,3)
ACCEL_LONG$r_only_time <- round((ACCEL_LONG$r_only_time*ACCEL_LONG$wear_time)/60 ,3)


# Mapping L/R variables into preferred and non-preferred hands ----
# Transformations of the key variables
summary(ACCEL_LONG$dx)
CONTROL <- ACCEL_LONG %>% filter(dx=="Control") # pulling out the control participants
OTHERS <- ACCEL_LONG %>% filter(dx!="Control") # pulling out all other participants


# For control participants, we code preferred and nonpref based on dominance
CONTROL <- CONTROL %>%
  mutate(p_time = ifelse(dominant_side == "1", l_time, r_time),
         np_time = ifelse(dominant_side == "1", r_time,l_time),
         p_only_time = ifelse(dominant_side == "1", l_only_time, r_only_time),
         np_only_time = ifelse(dominant_side == "1", r_only_time, l_only_time),
         p_magnitude = ifelse(dominant_side == "1", l_magnitude, r_magnitude),
         np_magnitude = ifelse(dominant_side == "1", r_magnitude, l_magnitude),
         p_magnitude_sd = ifelse(dominant_side == "1", l_magnitude_sd,r_magnitude_sd),
         np_magnitude_sd = ifelse(dominant_side == "1", r_magnitude_sd,l_magnitude_sd),
         p_peak_magnitude = ifelse(dominant_side == "1", l_peak_magnitude,r_peak_magnitude),
         np_peak_magnitude = ifelse(dominant_side == "1", r_peak_magnitude,l_peak_magnitude),
         p_entropy = ifelse(dominant_side == "1", l_entropy,r_entropy),
         np_entropy = ifelse(dominant_side == "1", r_entropy,l_entropy),
         p_jerk_ave = ifelse(dominant_side == "1", l_jerk_avg,r_jerk_avg),
         np_jerk_ave = ifelse(dominant_side == "1", r_jerk_avg,l_jerk_avg),
         p_mean_freq = ifelse(dominant_side == "1", l_mean_freq,r_mean_freq),
         np_mean_freq = ifelse(dominant_side == "1", r_mean_freq,l_mean_freq),
         p_sd_freq = ifelse(dominant_side == "1", l_sd_freq,r_sd_freq),
         np_sd_freq = ifelse(dominant_side == "1", r_sd_freq,l_sd_freq),
         p_arc_length = ifelse(dominant_side == "1", l_arc_length,r_arc_length),
         np_arc_length = ifelse(dominant_side == "1", r_arc_length, l_arc_length)
  )

# Check coding of sides relative to use ratio
plot(x=CONTROL$p_time, y=CONTROL$np_time)
abline(0, 1, col="red", lty=2, lwd=2)

plot(x=CONTROL$p_time, y=CONTROL$use_ratio)
abline(1, 0, col="red", lty=2, lwd=2)


# For other participants, we code preferred and nonpref based on affected side
summary(OTHERS$affside)
# affside == 0 means that the left side is affected (right coded as preferred)
# affside == 1 means that the right side is affected (left coded as preferred)
# affside == 2 means that both are affected


OTHERS <- OTHERS %>%
  filter(affside == "Left" | affside == "Right") %>%
  mutate(p_time = ifelse(affside == "Right", l_time, r_time),
         np_time = ifelse(affside == "Right1", r_time,l_time),
         p_only_time = ifelse(affside == "Right", l_only_time, r_only_time),
         np_only_time = ifelse(affside == "Right", r_only_time, l_only_time),
         p_magnitude = ifelse(affside == "Right", l_magnitude, r_magnitude),
         np_magnitude = ifelse(affside == "Right", r_magnitude, l_magnitude),
         p_magnitude_sd = ifelse(affside == "Right", l_magnitude_sd,r_magnitude_sd),
         np_magnitude_sd = ifelse(affside == "Right", r_magnitude_sd,l_magnitude_sd),
         p_peak_magnitude = ifelse(affside == "Right", l_peak_magnitude,r_peak_magnitude),
         np_peak_magnitude = ifelse(affside == "Right", r_peak_magnitude,l_peak_magnitude),
         p_entropy = ifelse(affside == "Right", l_entropy,r_entropy),
         np_entropy = ifelse(affside == "Right", r_entropy,l_entropy),
         p_jerk_ave = ifelse(affside == "Right", l_jerk_avg,r_jerk_avg),
         np_jerk_ave = ifelse(affside == "Right", r_jerk_avg,l_jerk_avg),
         p_mean_freq = ifelse(affside == "Right", l_mean_freq,r_mean_freq),
         np_mean_freq = ifelse(affside == "Right", r_mean_freq,l_mean_freq),
         p_sd_freq = ifelse(affside == "Right", l_sd_freq,r_sd_freq),
         np_sd_freq = ifelse(affside == "Right", r_sd_freq,l_sd_freq),
         p_arc_length = ifelse(affside == "Right", l_arc_length,r_arc_length),
         np_arc_length = ifelse(affside == "Right", r_arc_length, l_arc_length)
  )

# Check coding of sides relative to use ratio
plot(x=OTHERS$p_time, y=OTHERS$np_time)
abline(0, 1, col="red", lty=2, lwd=2)

plot(x=OTHERS$p_time, y=OTHERS$use_ratio)
abline(1, 0, col="red", lty=2, lwd=2)


ACCEL_LONG <- rbind(CONTROL, OTHERS)



# Saving Reliability Data in Exports Folders ----
MEANS <- ACCEL_LONG %>% group_by(participant_id, redcap_event_name, site) %>% 
  filter(n() > 1) %>%
  summarize(across(.cols=wear_time:np_arc_length, 
                   ~ mean(.x, na.rm = TRUE))) %>% ungroup()

DIFFS <- ACCEL_LONG %>% group_by(participant_id, redcap_event_name, site) %>% 
  filter(n() > 1) %>%
  # changed summarize to mutate following dplyr1.1.0
  mutate(across(.cols=wear_time:np_arc_length, 
                   ~ .x-lag(.x, default = 0))) %>%
  slice(2) %>% ungroup()

getwd()
setwd("./exports/accel_reliability_data/")
list.files()


psych::describe(MEANS %>% select(wear_time:np_arc_length))
write.csv(psych::describe(MEANS %>% select(wear_time:np_arc_length)), 
          "summary_accel_means.csv", 
          row.names = FALSE)

psych::describe(DIFFS %>% select(wear_time:np_arc_length))
write.csv(psych::describe(DIFFS %>% select(wear_time:np_arc_length)), 
          "summary_accel_diffs.csv", 
          row.names = FALSE)


# Looping Plotting Day 1 to Day 2 for Key Variables ----
colnames(ACCEL_LONG)

var_list <- names(select(ACCEL_LONG, wear_time:np_arc_length))
var_list


for(v in var_list) {
  print(v)
  
  # 1.0. Density by Day ----
  head(ACCEL_LONG)
  
  print(1)
  jpeg(paste(v, "_density.jpeg", sep=""), 
       width = 5, height = 4, units = 'in', res = 72)
  
  print(ggplot(data=ACCEL_LONG, aes_string(x=v)) +
          geom_density(aes(fill=day), alpha=0.2)+
          scale_x_continuous(name = v) +
          scale_y_continuous(name = "Density") +
          #labs(fill = "Group", col="Group", shape="Estimation", lty="Estimation")+ 
          theme_bw()+
          theme(axis.text=element_text(size=10, color="black"), 
                legend.text=element_text(size=8, color="black"),
                legend.title=element_text(size=8, face="bold"),
                axis.title=element_text(size=10, face="bold"),
                plot.title=element_text(size=10, face="bold", hjust=0.5),
                panel.grid.minor = element_blank(),
                strip.text = element_text(size=10, face="bold"),
                legend.position = "bottom")
  )
  
  dev.off()
  
  # 2.0. Subjects Over Time ----
  print(2)
  
  jpeg(paste(v, ".jpeg", sep=""), 
       width = 5, height = 4, units = 'in', res = 72)
  
  print(ggplot(data=ACCEL_LONG, aes_string(x="day", y=v)) +
          geom_point(aes(group=participant_id , col=dx ), shape=16)+
          geom_line(aes(group=participant_id , col=dx ), lwd=0.5) +
          scale_x_discrete(name = "Day") +
          scale_y_continuous(name = v) +
          #labs(fill = "Group", col="Group", shape="Estimation", lty="Estimation")+ 
          theme_bw()+
          theme(axis.text=element_text(size=10, color="black"), 
                legend.text=element_text(size=8, color="black"),
                legend.title=element_text(size=8, face="bold"),
                axis.title=element_text(size=10, face="bold"),
                plot.title=element_text(size=10, face="bold", hjust=0.5),
                panel.grid.minor = element_blank(),
                strip.text = element_text(size=10, face="bold"),
                legend.position = "bottom")
  )
  
  dev.off()
  
  # 3.0. Day 1/Day 2 Scatter Plot ----
  print(3)
  
  TEMP <- ACCEL_LONG %>% select(participant_id, redcap_event_name, dx, day, all_of(v)) %>%
    pivot_wider(names_from = day, values_from = v)
  
  jpeg(paste(v, "_scatter.jpeg", sep=""), 
       width = 5, height = 4, units = 'in', res = 72)
  
  print(ggplot(data=TEMP, aes(x=d1, y=d2)) +
          geom_point(aes(group=participant_id , col=dx ), shape=16)+
          stat_smooth(method="lm", se=FALSE, col="black") +
          scale_x_continuous(name = paste(v, "Day 1")) +
          scale_y_continuous(name = paste(v, "Day 2")) +
          #labs(fill = "Group", col="Group", shape="Estimation", lty="Estimation")+ 
          theme_bw()+
          theme(axis.text=element_text(size=10, color="black"), 
                legend.text=element_text(size=8, color="black"),
                legend.title=element_text(size=8, face="bold"),
                axis.title=element_text(size=10, face="bold"),
                plot.title=element_text(size=10, face="bold", hjust=0.5),
                panel.grid.minor = element_blank(),
                strip.text = element_text(size=10, face="bold"),
                legend.position = "bottom")
  )
  
  dev.off()
  
  # 4.0. Bland-Altman Plot ----
  print(4)
  
  TEMP <- MEANS %>% select(participant_id, all_of(v))
  TEMP$v_diff <- pull(DIFFS, all_of(v))
  
  mean_diff <- mean(TEMP$v_diff, na.rm=TRUE)
  lower <- mean_diff - 1.96*sd(TEMP$v_diff, na.rm=TRUE)
  upper <- mean_diff + 1.96*sd(TEMP$v_diff, na.rm=TRUE)
  
  jpeg(paste(v, "_blandaltman.jpeg", sep=""), 
       width = 5, height = 4, units = 'in', res = 72)
  
  print(ggplot(data=TEMP, aes_string(x=v, y="v_diff")) +
          geom_point(size=2) +
          geom_hline(yintercept = mean_diff) +
          geom_hline(yintercept = lower, color = "red", linetype="dashed") +
          geom_hline(yintercept = upper, color = "red", linetype="dashed") +
          ggtitle("Bland-Altman Plot") +
          scale_x_continuous(name = "Average Measurment") +
          scale_y_continuous(name = "Difference (Day2 - Day1)") +
          theme_bw()+
          theme(axis.text=element_text(size=10, color="black"), 
                legend.text=element_text(size=8, color="black"),
                legend.title=element_text(size=8, face="bold"),
                axis.title=element_text(size=10, face="bold"),
                plot.title=element_text(size=10, face="bold", hjust=0.5),
                panel.grid.minor = element_blank(),
                strip.text = element_text(size=10, face="bold"),
                legend.position = "none")
  )
  
  dev.off()
  
}


# Calculating Correlations and ICCs ----- 
# ignore wear time, which does not change
var_list <- var_list[-1]
var_list

# Initialize output dataframe with redcap_event_name column
CORS <- data.frame(
  redcap_event_name = as.character(),
  variable = as.character(),
  pearson = as.numeric(),
  type = as.character(),
  ICC = as.numeric(),
  ICC_LL = as.numeric(),
  ICC_UL = as.numeric(),
  mean = as.numeric(),
  stdev = as.numeric(),
  CoV_mean = as.numeric(),
  mean_diff = as.numeric(),
  sd_diff = as.numeric(),
  CoV_diff = as.numeric()
)

# Extract unique REDCap event levels
event_list <- unique(ACCEL_LONG$redcap_event_name)

k <- 0
for (e in event_list) {
  for (v in var_list) {
    k <- k + 1
    
    CORS[k, "redcap_event_name"] <- as.character(e)
    CORS[k, "variable"] <- as.character(v)
    
    # Filter data by event and pivot wide across days
    TEMP <- ACCEL_LONG %>%
      filter(redcap_event_name == e) %>%
      select(participant_id, day, all_of(v)) %>%
      pivot_wider(names_from = day, values_from = all_of(v)) %>%
      mutate(
        avg = (d1 + d2) / 2,
        diff = d2 - d1
      )
    
    # Calculate statistics
    CORS[k, "pearson"] <- cor(TEMP$d1, TEMP$d2, method = "pearson", use = "complete.obs")
    
    # Run ICC explicitly on d1 and d2 columns
    X <- psych::ICC(TEMP[, c("d1", "d2")])
    
    CORS[k, "type"] <- as.character(X$results[X$results$type == "ICC2k", "type"])
    CORS[k, "ICC"] <- X$results[X$results$type == "ICC2k", "ICC"]
    CORS[k, "ICC_LL"] <- X$results[X$results$type == "ICC2k", "lower bound"]
    CORS[k, "ICC_UL"] <- X$results[X$results$type == "ICC2k", "upper bound"]
    
    CORS[k, "mean"] <- mean(TEMP$avg, na.rm = TRUE)
    CORS[k, "stdev"] <- sd(TEMP$avg, na.rm = TRUE)
    CORS[k, "CoV_mean"] <- sd(TEMP$avg, na.rm = TRUE) / abs(mean(TEMP$avg, na.rm = TRUE))
    
    CORS[k, "mean_diff"] <- mean(TEMP$diff, na.rm = TRUE)
    CORS[k, "sd_diff"] <- sd(TEMP$diff, na.rm = TRUE)
    CORS[k, "CoV_diff"] <- sd(TEMP$diff, na.rm = TRUE) / abs(mean(TEMP$avg, na.rm = TRUE))
  }
}

# Round numeric values to 3 decimal places
CORS[] <- lapply(CORS, function(x) {
  if (is.numeric(x)) {
    return(round(x, 3))
  } else {
    return(x)
  }
})

write.csv(CORS, "./exports/accel_reliability_data/output_ICCs_by_day_and_event.csv", row.names = FALSE)






  
# Exporting the Aggregated Accel Data ----
# check working directory
getwd()

# Set the working directory back to the Exports folders
set_working_directory()
list.files()

write.csv(MEANS, paste("./data_accelAggregated_", Sys.Date(), ".csv", sep=""), 
          row.names=FALSE)


