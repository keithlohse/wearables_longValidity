# Title: Longitudinal Data Analysis for Lang R37
# Author: Keith Lohse, PhD PStat
# Date: 2026-12-07

# ---- Overview ----
# This script is based on the original LongitudinalAnalysesExploration_202509
# script by CEL, which went into an abstract for ASNR in 2026. 
# I have worked through that script to retrace all of the steps and 
# expand as needed (e.g., assumptions of mixed models) and revise for final
# publication.

# This script will use data run through the general data processing pipeline
# see "DataAnalysisPipelineScript" on Box. Specifically, make sure that 
# data_allCleanCombined_2026-07-10 is saved in the working directory

# This script explores longitudinal relationships
# in the Wearables dataset, related to Aim 2.

# ==============================================================================
# Part 0: DEPENDENCIES & VARIABLE DEFINITIONS ----
# ==============================================================================
library(nlme)
library(tidyverse)

# Set the directory
#setwd("C:/Users/lohse/Box/LangLab/WearableSensorsForULRehab/WU_Only_WearableSensorsForULRehab/Aim2Paper/Aim2paper_analysis")
setwd("~/Library/CloudStorage/Box-Box/LangLab/WearableSensorsForULRehab/WU_Only_WearableSensorsForULRehab/Aim2Paper/Aim2paper_analysis")
list.files()

# load the 5th file from the Wearables Data Analysis pipeline (i.e, "data_allCleanCombined_DATE.csv")
# Read the CSV file into a data frame
Dat1 <- read.csv("data_allCleanCombined_2026-07-10.csv", stringsAsFactors = FALSE)

summary(unique(Dat1$participant_id))

# Filter out control participant ----
# W247 and W309 (control that is actually the same participant and both times only 1 or 2 timepoints of data was collected as the participant was withdrawn due to falls). Per discussion with Catherine we are going to now exclude this participant from the start.
Dat1<-Dat1 %>% 
  filter(participant_id != "W247") %>%
  filter(participant_id != "W309")

# Create Dat2 without the variables clogging up Dat1
Dat2 <- Dat1[ , !grepl("^(l_|r_)", names(Dat1))]
cols_to_remove <- c("vm_corrcoef", "p_arc_length", "np_arc_length")  
Dat2 <- Dat2[ , !(names(Dat2) %in% cols_to_remove)]
# Rename to shorter variable names, fix spelling error, make dx a factor
names(Dat2)[names(Dat2) == "promis_bank_v20_upper_extremity_tscore"] <- "promis_ul"
names(Dat2)[names(Dat2) == "promis_bank_v20_upper_extremity_std_error"] <- "promis_ul_se"
names(Dat2)[names(Dat2) == "jerk_aym"] <- "jerk_asym"
Dat2$dx <- as.factor(Dat2$dx)
Dat2$dx <- factor(Dat2$dx, levels = c("Control", "Stroke", "Multiple Sclerosis",
                                      "Breast Cancer", "Fracture, Distal Radius", 
                                      "Fracture, Clavicle or Proximal Humerus", 
                                      "Shoulder Pain", "Spinal Cord Injury"))
Dat2$redcap_event_name <-factor(Dat2$redcap_event_name)
Dat2$agebase <- as.numeric(Dat2$agebase)
Dat2$cesd_total <- as.numeric(Dat2$cesd_total)
Dat2$time_numeric <- as.numeric(as.factor(Dat2$redcap_event_name))-1 # Time = 0 is now intercept

# note for STROBE ----
# Remove SCI participants.
Dat2 <- Dat2[Dat2$dx != "Spinal Cord Injury", ]
summary(unique(Dat2$participant_id))
# Count number of time points per participant
participant_time_counts <- Dat2 %>%
  group_by(participant_id) %>%
  summarise(n_timepoints = n_distinct(time_numeric))
summary(as.factor(participant_time_counts$n_timepoints))

Dat2 %>% group_by(dx, participant_id) %>% slice(1) %>%
  group_by(dx) %>% pull(dx) %>% summary()


# One participant in the Shoulder Pain Group appears to have MAL data:
Dat2 %>% filter(dx=="Shoulder Pain" & is.na(mal_aou)==FALSE)
Dat2 %>% 
  filter(participant_id == "W254") %>%
  select(participant_id, redcap_event_name, site, dx, mal_aou)
# Set all values to NA for that participant moving forward. 
Dat2 <- Dat2 %>%
  mutate(mal_aou = if_else(participant_id == "W254", NA_real_, mal_aou))


# Check for outliers in controls
Dat3 <- Dat2[Dat2$dx == "Control", ]
# Identify numeric columns (excluding participant_id)
num_cols <- sapply(Dat3, is.numeric)
num_cols["participant_id"] <- FALSE  # ensure we don't treat ID as numeric variable
# Initialize an empty list to store outlier data
outlier_records <- list()
# Loop through each numeric column to detect outliers
for (col in names(Dat3)[num_cols]) {
  x <- Dat3[[col]]
  # Compute IQR-based thresholds
  Q1 <- quantile(x, 0.25, na.rm = TRUE)
  Q3 <- quantile(x, 0.75, na.rm = TRUE)
  IQR <- Q3 - Q1
  lower_bound <- Q1 - 1.5 * IQR
  upper_bound <- Q3 + 1.5 * IQR
  # Identify which rows contain outliers
  outlier_indices <- which(x < lower_bound | x > upper_bound)
  
  if (length(outlier_indices) > 0) {
    outlier_records[[col]] <- data.frame(
      participant_id = Dat3$participant_id[outlier_indices],
      variable = col,
      value = x[outlier_indices]
    )
  }
}
# Combine all outlier data frames into one
outlier_df <- do.call(rbind, outlier_records)
# Reset row names and pivot to wide format
rownames(outlier_df) <- NULL
# save the resulting outlier dataframe
write.csv(outlier_df, file = "outliers_controls.csv", row.names = TRUE)


# Check for outliers within clinical populations
Dat3 <- Dat2[Dat2$dx != "Control", ]
# Identify numeric columns (excluding participant_id)
num_cols <- sapply(Dat3, is.numeric)
num_cols["participant_id"] <- FALSE  # ensure we don't treat ID as numeric variable
# Initialize an empty list to store outlier data
outlier_records <- list()
# Loop through each numeric column to detect outliers
for (col in names(Dat3)[num_cols]) {
  x <- Dat3[[col]]
  # Compute IQR-based thresholds
  Q1 <- quantile(x, 0.25, na.rm = TRUE)
  Q3 <- quantile(x, 0.75, na.rm = TRUE)
  IQR <- Q3 - Q1
  lower_bound <- Q1 - 1.5 * IQR
  upper_bound <- Q3 + 1.5 * IQR
  # Identify which rows contain outliers
  outlier_indices <- which(x < lower_bound | x > upper_bound)
  
  if (length(outlier_indices) > 0) {
    outlier_records[[col]] <- data.frame(
      participant_id = Dat3$participant_id[outlier_indices],
      variable = col,
      value = x[outlier_indices]
    )
  }
}
# Combine all outlier data frames into one
outlier_df <- do.call(rbind, outlier_records)
# Reset row names and pivot to wide format
rownames(outlier_df) <- NULL
# save the resulting outlier dataframe
write.csv(outlier_df, file = "outliers_patients.csv", row.names = TRUE)





# ==============================================================================
# Part 1: Missing Data and Table 1 Demographics for Analytic Sample ------------
# ==============================================================================
# Are any participants completely missing data?
participant_time_counts
summary(as.factor(participant_time_counts$n_timepoints))
hist(participant_time_counts$n_timepoints)
# no one is missing all time points and the vast majority have at least some 
# usable data at all 3

# Table to get pattern of missingness ----
str(Dat2)
MISSING <- Dat2 %>% 
  group_by(dx, redcap_event_name) %>% 
  summarize(
    total = n(),
    promis_missing = sum(is.na(promis_ul)==TRUE),
    mal_missing = sum(is.na(mal_aou)==TRUE),
    dash_missing = sum(is.na(dash_dissym)==TRUE),
    acs_missing = sum(is.na(acs_globalscore)==TRUE),
    accel_missing = sum(is.na(wear_time)==TRUE)
    )

write.csv(MISSING, file = "missingData_byGroupAndTime.csv", row.names = TRUE)



# Table 1 Information Overall (use T0 only) ----
# Creating "Table 1" summary of categorical and continuous data ----
summarize_variable <- function(x) {
  # If the variable is numeric
  if (is.numeric(x)) {
    tibble(
      Type = "Numeric",
      # Calculate and format the mean and standard deviation
      Mean_SD = sprintf("%.2f (%.2f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE)),
      # Calculate and format the median and IQR (25th and 75th percentiles)
      Median_IQR = sprintf("%.2f (%.2f, %.2f)",
                           median(x, na.rm = TRUE),
                           quantile(x, 0.25, na.rm = TRUE),
                           quantile(x, 0.75, na.rm = TRUE))
    )
    
    # If the variable is a factor or character (i.e., categorical)
  } else if (is.factor(x) || is.character(x)) {
    x <- factor(x)  # Convert to factor if character (ensures consistency)
    
    # Create a frequency table including NAs if present
    tbl <- table(x, useNA = "ifany")
    
    # Calculate proportions
    pct <- prop.table(tbl)
    
    # Create a tibble with level names, counts, and percentages
    tibble(
      Level = names(tbl),
      Count = as.integer(tbl),
      Percent = round(100 * pct, 1)
    ) %>%
      mutate(
        # Indent levels for readability
        Level = paste0("  ", Level),
        # Combine count and percent into one summary string
        Summary = sprintf("%d (%.1f%%)", Count, Percent)
      ) %>%
      select(Level, Summary)  # Keep only necessary columns
    
    # For unsupported types (e.g., list, logical), return placeholder
  } else {
    tibble(Level = "Unsupported type", Summary = NA_character_)
  }
}

# Wrapper to apply to all variables in a dataframe
create_table1 <- function(data) {
  # Loop over each variable name in the dataset
  map_dfr(names(data), function(var) {
    
    # Call summarize_variable on each column
    out <- summarize_variable(data[[var]])
    
    # Check if it's a numeric summary (identified by "Type" column)
    if ("Type" %in% names(out)) {
      # Format numeric summary as a two-row tibble with mean/sd and median/IQR
      tibble(
        Variable = var,
        Summary = c(
          paste("Mean (SD):", out$Mean_SD),
          paste("Median (IQR):", out$Median_IQR)
        )
      )
      
    } else {
      # For categorical: first row is the variable name
      # Then add rows for each level, indented with counts and percentages
      bind_rows(
        tibble(Variable = var, Summary = NA_character_),
        tibble(Variable = "", Summary = out$Summary)
        %>% mutate(Variable = paste0("  ", out$Level))  # Indent level labels
      )
    }
  })
}


# Harmonizing Time Post Injury/Condition ----
# This field was reported in different units for different groups, represented
# by three different fields in the dataset: "years_symp", "months_symp", "days_symp"
# These were all converted to months for ease of reporting 
colnames(Dat2)
# years
ggplot(data=Dat2, aes(x=years_symp))+
  geom_histogram(aes(fill=dx), col="black", position="stack") + 
  theme_bw()
# months
ggplot(data=Dat2, aes(x=months_symp))+
  geom_histogram(aes(fill=dx), col="black", position="stack") + 
  theme_bw()
# days
ggplot(data=Dat2, aes(x=days_symp))+
  geom_histogram(aes(fill=dx), col="black", position="stack") + 
  theme_bw()

# compute new variable - total_sympDuration_months
# use coalesce() to convert NAs to 0 for arithmatic. 
Dat2 <- Dat2 %>% 
  mutate(
    total_sympDuration_months = if_else(
      is.na(years_symp) & is.na(months_symp) & is.na(days_symp),
      NA_real_,
      coalesce(years_symp, 0) * 12 + # 12 months a year
        coalesce(months_symp, 0) + # already in months
        (coalesce(days_symp, 0) / 30.42) # average month is 30.42 days
    )
  )
# total in months
ggplot(data=Dat2, aes(x=total_sympDuration_months))+
  geom_histogram(aes(fill=dx), col="black", position="stack") + 
  theme_bw()
# pull out two outlying shoulder pain participants
Dat2 %>% filter(dx=="Shoulder Pain" & total_sympDuration_months>=200)



# Export Overall Table 1 ----
table1_overall <- create_table1(Dat2 %>% 
                                  filter(redcap_event_name=="T0") %>% 
                                  select(-participant_id, -redcap_event_name))


list.files()

write.csv(table1_overall, paste("./table1_overall_", Sys.Date(), ".csv", sep=""), 
          row.names=FALSE)



# Create Table 1 by Diagnosis (use T0 only) ----
# Function to summarize a single variable for a single group
summarize_variable_by_group <- function(x, varname) {
  
  # For numeric variables: return mean (SD) and median (IQR)
  if (is.numeric(x)) {
    tibble(
      Variable = varname,
      Level = c("Mean (SD)", "Median (IQR)"),
      Value = c(
        # Format mean and standard deviation
        sprintf("%.2f (%.2f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE)),
        
        # Format median and IQR (25th, 75th percentiles)
        sprintf("%.2f (%.2f, %.2f)",
                median(x, na.rm = TRUE),
                quantile(x, 0.25, na.rm = TRUE),
                quantile(x, 0.75, na.rm = TRUE))
      )
    )
    
    # For categorical variables: return levels, counts, and percentages
  } else if (is.factor(x) || is.character(x)) {
    x <- factor(x)  # Convert to factor to ensure consistent handling
    
    # Create frequency and proportion tables
    tbl <- table(x, useNA = "ifany")
    pct <- prop.table(tbl)
    
    # Format as: "Level", "count (percentage)"
    tibble(
      Variable = varname,
      Level = paste0("  ", names(tbl)),  # Indent for readability
      Value = sprintf("%d (%.1f%%)", as.integer(tbl), round(100 * pct, 1))
    )
    
    # Handle unsupported types (e.g., lists, logicals)
  } else {
    tibble(
      Variable = varname,
      Level = "Unsupported type",
      Value = NA_character_
    )
  }
}

# Main function: group by dx and summarize
create_grouped_table1 <- function(data, group_var) {
  
  # Get unique levels of the grouping variable (e.g., "dx")
  group_levels <- unique(data[[group_var]])
  
  # For each group level (e.g., each dx category), compute summaries
  summaries <- map(group_levels, function(g) {
    
    # Subset the data for group g
    data_group <- data %>% filter(.data[[group_var]] == g)
    
    # Loop over each variable EXCEPT the grouping variable itself
    map_dfr(names(data)[names(data) != group_var], function(var) {
      
      # Summarize the current variable within group g
      summarize_variable_by_group(data_group[[var]], var) %>%
        
        # Add a column to identify which group this summary belongs to
        mutate(Group = as.character(g))
    })
  })
  
  # Combine all the summaries into a single data frame
  bind_rows(summaries) %>%
    
    # Reshape the data: one column per group (wide format)
    pivot_wider(names_from = Group, values_from = Value) %>%
    
    # Reorder columns: Variable, Level, Group1, Group2, ..., Group7
    select(Variable, Level, everything())
}



# Export Table 1 by Diagnosis ----
table1_by_group <- create_grouped_table1(Dat2 %>% 
                                           filter(redcap_event_name=="T0") %>% 
                                           select(-participant_id, -redcap_event_name),
                                         group_var = "dx")


list.files()

write.csv(table1_by_group, paste("./table1_by_group_", Sys.Date(), ".csv", sep=""), 
          row.names=FALSE)







# ==============================================================================
# Part 2: PCA and Component Extraction ----------------------
# ==============================================================================
# we want to extract the common variance from our univariate non-preferred
# accelerometry measures:
head(Dat2)

str(Dat2)

# 1. Define your 4 target accelerometer variables
pca_vars <- c("np_time", "np_only_time", "np_magnitude", "np_magnitude_sd")

# 2. Subset data to complete cases for these specific variables
# (This ensures you don't lose rows due to missingness in unrelated columns)
dat_pca_clean <- Dat2[!rowSums(is.na(Dat2[, pca_vars])), ]

# 2b. Check the correlation matrix at every time step (Stationarity Check)
# This splits the variables by your time factor and computes a correlation matrix for each
cor_by_time <- lapply(split(dat_pca_clean[, pca_vars], dat_pca_clean$redcap_event_name), cor)

# Print the matrices to your console
print(cor_by_time) 

# Confirm that the sign (+/-) and general magnitude of the correlations 
# between the 4 variables look roughly comparable across T0, T1, and T2.
# -------------------------------------------------------------------------

# 3. Run PCA on the pooled long observations
# Note: center = TRUE and scale. = TRUE are important since time (hours) 
# and magnitude (counts/acceleration) are on completely different scales.
pca_output <- prcomp(dat_pca_clean[, pca_vars], center = TRUE, scale. = TRUE)

# View the loadings to see how variables contribute to PC1 and PC2
summary(pca_output)
print(pca_output$rotation)

psych::fa.parallel(dat_pca_clean[, pca_vars])

# 4. Extract and Standardize the PC scores
# PC1 (64% of Variance): Overall Affected/Non-Preferred Limb Engagement
dat_pca_clean$PC1 <- pca_output$x[, 1] / sd(pca_output$x[, 1])
# PC2: PC2 (19% of Variance): Unilateral Compensation vs. Ballistic Bursts
# High/Positive PC2 Score (High Time, Low Magnitude)

# ---- Note that we are flipping the sign of PC 2 here -------------------------
# Flip PC2 (column 2) for both scores ($x) and loadings ($rotation)
pca_output$x[, 2]        <- -pca_output$x[, 2]
pca_output$rotation[, 2] <- -pca_output$rotation[, 2]

dat_pca_clean$PC2 <- pca_output$x[, 2] / sd(pca_output$x[, 2])

# Merge the PCs back into Dat2
head(Dat2)
head(dat_pca_clean)


Dat2 <- merge(x = Dat2,
              y = dat_pca_clean %>% select(participant_id, redcap_event_name, PC1, PC2),
              by = c("participant_id", "redcap_event_name"),
              all.x = TRUE)


# Plotting Correlation Matrix ----
library(GGally)

cbPalette <- c("#56B4E9","#E69F00", "#009E73", "#999999","#CC79A7", 
               "#0072B2", "#D55E00", "#0B6623", "#222222", "#882255",
               "#2266CC",  "#8B4000", "#4CBB17", "#666666", "#6C244C")

plot_data <- dat_pca_clean %>% 
  select(dx, all_of(pca_vars)) %>%
  mutate(dx_code=as.factor(as.numeric(dx)))

plot_data %>% 
  group_by(dx_code) %>%
  summarize(dx=dx[1])

ggpairs(
  data = plot_data,
  columns = 2:5,                           # Selects your 4 numeric variables
  mapping = aes(color = dx_code, fill = dx_code),    # Groups everything by 'dx'
  
  # Lower triangle: Bivariate scatterplots grouped by color
  lower = list(continuous = wrap("points", alpha = 0.3, size = 1.2)),
  
  # Diagonal: Density plots grouped by fill color (with transparency)
  diag = list(continuous = wrap("densityDiag", alpha = 0.3)),
  
  # Upper triangle: Correlation coefficients calculated separately per dx
  upper = list(continuous = wrap("cor", size = 5))
) +
  theme_minimal() +
  scale_fill_manual(values=cbPalette)+
  scale_color_manual(values=cbPalette)+
  theme(
    panel.grid.major = element_blank(),     # Cleans up background grid lines
    strip.text = element_text(face = "bold") # Bolds variable labels
  )

ggsave(filename = "./Output/outcomeCorrelations.jpg", 
       plot = last_plot(), 
       width = 10, 
       height = 8, 
       dpi = 150)



# Plot PCA results/loadings
pca_output

factoextra::fviz_pca_biplot(pca_output, 
                repel = TRUE,                         # Avoids overlapping text
                habillage = dat_pca_clean$dx,             # Color data points by group
                palette = cbPalette,
                col.var="black",
                addEllipses = FALSE,                   # Concentration ellipses
                label = "var")  

ggsave(filename = "./Output/outcomePCAbiplot.jpg", 
       plot = last_plot(), 
       width = 8, 
       height = 4, 
       dpi = 150)

# Define variables of interest 
clinical_vars <- c("promis_ul", "mal_aou", "dash_dissym", "acs_globalscore")

accel_vars <- c(
  # "total_mvt_time", "simultaneous_time", "bilateral_magnitude", 
  "use_ratio", "variation_ratio", "simple_magnitude_ratio", 
  # "jerk_asym", "p_time", 
  "np_time", 
  # "p_only_time", 
  "np_only_time", 
  # "p_magnitude",             
  "np_magnitude", 
  # "p_magnitude_sd", 
  "np_magnitude_sd", 
  # , "p_peak_magnitude", "np_peak_magnitude", "p_entropy", "np_entropy", 
  # "p_jerk_ave", "np_jerk_ave", "p_mean_freq", "np_mean_freq", "p_sd_freq",               
  # "np_sd_freq"
  # Include PCs
  "PC1", "PC2"
)

dv_list <- c(clinical_vars, accel_vars)

# Create output directories to keep your workspace clean
dir.create("./Output/spaghetti_plots", showWarnings = TRUE)
dir.create("./Output/association_plots_main", showWarnings = TRUE)
dir.create("./Output/association_plots_secondary", showWarnings = TRUE)


# ==============================================================================
# Part 3: AUTOMATED SPAGHETTI PLOTS (Raw Data Visualizations) ----
# ==============================================================================
cat("Generating spaghetti plots...\n")

for (dv in dv_list) {
  p <- ggplot(Dat2, aes(x = redcap_event_name, y = .data[[dv]], 
                        group = participant_id, color = participant_id)) +
    geom_line(alpha = 0.5, show.legend = FALSE) +
    stat_smooth(aes(group=dx), method="lm", se=TRUE, col="black", lty=2)+
    facet_wrap(~ dx, nrow=2) +
    labs(
      title = paste("Raw Trajectories for", dv),
      x = "Timepoint",
      y = dv
    ) +
    theme_minimal()
  
  # Save to the dedicated folder
  ggsave(
    filename = paste0("./Output/spaghetti_plots/", dv, "_spaghetti.jpg"), 
    plot = p, device = "jpeg", width = 8, height = 4, dpi = 300
  )
}


# ==============================================================================
# Part 4: MIXED MODELS & EFFECT EXTRACTION ----
# ==============================================================================

# =============================================================================
# Bivariate (multivariate) longitudinal mixed-effects models
# 4 clinical outcomes x 9 accelerometry outcomes = 36 models
#
# Each model jointly fits ONE clinical and ONE accelerometry outcome, stacked
# in long format (one row per participant x timepoint x outcome).
# Every clinical x accel pair is fit TWICE:
#
#   m_XX_total  : ALL dx groups (Controls included as an anchor), NO dx in the
#                 fixed effects. Random effects carry each person's full position
#                 on the impairment spectrum -> TOTAL (between + within group)
#                 correlations. Note these depend on the dx mix of the sample.
#
#   m_XX_within : Controls EXCLUDED, separate intercept + slope for every
#                 outcome x dx cell in the fixed effects -> POOLED WITHIN-GROUP
#                 correlations (deviations from one's own dx trajectory;
#                 assumes the same random-effect correlations in every dx group).
#
# Common structure:
#   Random:   (int_clin, int_acc, slope_clin, slope_acc) | participant_id
#             with a 4 x 4 unstructured covariance matrix
#   Residual: separate residual SD per outcome (varIdent), plus a residual
#             correlation between the two outcomes measured at the same visit
#             (corSymm within participant_id/redcap_event_name)
#
# The cross-outcome correlations among random intercepts and slopes take the
# place of our previous two-stage "correlate the BLUPs" approach, and they are 
# estimated with uncertainty, not shrunken toward zero the way BLUP correlations 
# were.
# =============================================================================


# -----------------------------------------------------------------------------
# Helper: stack one clinical + one accel variable into long format
# -----------------------------------------------------------------------------
# Both variables are z-scored (pooled over all visits) before stacking.
# Correlations are unaffected; it just puts the two outcomes on similar scales,
# which makes the optimizer much happier. Set scale_vars = FALSE for raw units.
#
# Only dx groups in which the clinical measure was actually collected are kept.
# Without this step, a group with NO clinical data (e.g., Controls for MAL and
# DASH) still entered the model through its accelerometry rows, and the model
# then treated that group's clinical scores as missing at random, effectively
# extrapolating MAL/DASH to people who were never meant to have them.
# Participants missing the clinical measure WITHIN a group that collected it
# are kept as ordinary missing data.
make_long <- function(data, clin, acc, scale_vars = TRUE) {
  id_vars <- c("participant_id", "redcap_event_name", "time_numeric", "dx")
  d <- data[, c(id_vars, clin, acc)]
  
  # Drop dx groups with no clinical data at all (before z-scoring, so the
  # z-scores describe the analysis sample)
  dx_with_clin <- unique(d$dx[!is.na(d[[clin]])])
  dropped      <- setdiff(unique(as.character(d$dx)), as.character(dx_with_clin))
  if (length(dropped) > 0) {
    message(clin, " / ", acc, ": dropping dx groups with no ", clin, " data: ",
            paste(dropped, collapse = ", "))
  }
  d <- d[d$dx %in% dx_with_clin, ]
  
  if (scale_vars) {
    d[[clin]] <- as.numeric(scale(d[[clin]]))
    d[[acc]]  <- as.numeric(scale(d[[acc]]))
  }
  long <- rbind(
    data.frame(d[id_vars], outcome = clin, value = d[[clin]]),
    data.frame(d[id_vars], outcome = acc,  value = d[[acc]])
  )
  long <- long[!is.na(long$value) & !is.na(long$dx) & !is.na(long$time_numeric), ]
  long$outcome        <- factor(long$outcome, levels = c(clin, acc))
  long$out_num        <- as.integer(long$outcome)   # position index for corSymm
  long$dx             <- droplevels(factor(long$dx))
  long$odx            <- interaction(long$outcome, long$dx, drop = TRUE)  # outcome x dx cells
  long$participant_id <- factor(long$participant_id)
  long <- long[order(long$participant_id, long$time_numeric, long$out_num), ]
  # corSymm needs each outcome at most once per participant x visit
  dup <- duplicated(long[, c("participant_id", "redcap_event_name", "outcome")])
  if (any(dup)) stop("Duplicate participant x visit x outcome rows for ", clin, " / ", acc)
  long
}

# Optimizer settings shared by all models. optim (BFGS) proved more reliable
# than the default nlminb for these 4 x 4 random-effect structures; if a model
# still fails, try opt = "nlminb" with msMaxIter = 500, msMaxEval = 5000.
ctrl <- lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200, niterEM = 50)


# #############################################################################
# 4.1 CLINICAL OUTCOME: promis_ul ----
# #############################################################################

# -----------------------------------------------------------------------------
# 4.1.1. promis_ul x use_ratio ----
# -----------------------------------------------------------------------------
# 01a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_01_total <- make_long(Dat2, clin = "promis_ul", acc = "use_ratio")

m_01_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_01_total,
  method      = "ML",
  control     = ctrl
)

VarCorr(m_01_total)

# 01b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_01_within <- make_long(subset(Dat2, dx != "Control"), clin = "promis_ul", acc = "use_ratio")

m_01_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_01_within,
  method      = "ML",
  control     = ctrl
)

VarCorr(m_01_within)


# -----------------------------------------------------------------------------
# 4.1.2. promis_ul x variation_ratio ----
# -----------------------------------------------------------------------------
# 02a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_02_total <- make_long(Dat2, clin = "promis_ul", acc = "variation_ratio")

m_02_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_02_total,
  method      = "ML",
  control     = ctrl
)

# 02b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_02_within <- make_long(subset(Dat2, dx != "Control"), clin = "promis_ul", acc = "variation_ratio")

m_02_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_02_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.1.3. promis_ul x simple_magnitude_ratio ----
# -----------------------------------------------------------------------------
# 03a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_03_total <- make_long(Dat2, clin = "promis_ul", acc = "simple_magnitude_ratio")

m_03_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_03_total,
  method      = "ML",
  control     = ctrl
)

# 03b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_03_within <- make_long(subset(Dat2, dx != "Control"), clin = "promis_ul", acc = "simple_magnitude_ratio")

m_03_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_03_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.1.4. promis_ul x np_time ----
# -----------------------------------------------------------------------------
# 04a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_04_total <- make_long(Dat2, clin = "promis_ul", acc = "np_time")

m_04_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_04_total,
  method      = "ML",
  control     = ctrl
)

# 04b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_04_within <- make_long(subset(Dat2, dx != "Control"), clin = "promis_ul", acc = "np_time")

m_04_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_04_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.1.5. promis_ul x np_only_time ----
# -----------------------------------------------------------------------------
# 05a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_05_total <- make_long(Dat2, clin = "promis_ul", acc = "np_only_time")

m_05_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_05_total,
  method      = "ML",
  control     = ctrl
)

# 05b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_05_within <- make_long(subset(Dat2, dx != "Control"), clin = "promis_ul", acc = "np_only_time")

m_05_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_05_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.1.6. promis_ul x np_magnitude ----
# -----------------------------------------------------------------------------
# 06a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_06_total <- make_long(Dat2, clin = "promis_ul", acc = "np_magnitude")

m_06_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_06_total,
  method      = "ML",
  control     = ctrl
)

VarCorr(m_06_total)


# 06b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_06_within <- make_long(subset(Dat2, dx != "Control"), clin = "promis_ul", acc = "np_magnitude")

m_06_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_06_within,
  method      = "ML",
  control     = ctrl
)


VarCorr(m_06_within)



# -----------------------------------------------------------------------------
# 4.1.7. promis_ul x np_magnitude_sd ----
# -----------------------------------------------------------------------------
# 07a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_07_total <- make_long(Dat2, clin = "promis_ul", acc = "np_magnitude_sd")

m_07_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_07_total,
  method      = "ML",
  control     = ctrl
)

# 07b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_07_within <- make_long(subset(Dat2, dx != "Control"), clin = "promis_ul", acc = "np_magnitude_sd")

m_07_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_07_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.1.8. promis_ul x PC1
# -----------------------------------------------------------------------------
# 08a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_08_total <- make_long(Dat2, clin = "promis_ul", acc = "PC1")

m_08_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_08_total,
  method      = "ML",
  control     = ctrl
)

# 08b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_08_within <- make_long(subset(Dat2, dx != "Control"), clin = "promis_ul", acc = "PC1")

m_08_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_08_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.19. promis_ul x PC2
# -----------------------------------------------------------------------------
# 09a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_09_total <- make_long(Dat2, clin = "promis_ul", acc = "PC2")

m_09_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_09_total,
  method      = "ML",
  control     = ctrl
)

# 09b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_09_within <- make_long(subset(Dat2, dx != "Control"), clin = "promis_ul", acc = "PC2")

m_09_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_09_within,
  method      = "ML",
  control     = ctrl
)


# #############################################################################
# 4.2.CLINICAL OUTCOME: mal_aou ----
# #############################################################################

# -----------------------------------------------------------------------------
# 4.2.10. mal_aou x use_ratio ----
# -----------------------------------------------------------------------------
# 10a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_10_total <- make_long(Dat2, clin = "mal_aou", acc = "use_ratio")

m_10_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_10_total,
  method      = "ML",
  control     = ctrl
)

# 10b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_10_within <- make_long(subset(Dat2, dx != "Control"), clin = "mal_aou", acc = "use_ratio")

m_10_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_10_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.2.11. mal_aou x variation_ratio
# -----------------------------------------------------------------------------
# 11a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_11_total <- make_long(Dat2, clin = "mal_aou", acc = "variation_ratio")

m_11_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_11_total,
  method      = "ML",
  control     = ctrl
)

# 11b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_11_within <- make_long(subset(Dat2, dx != "Control"), clin = "mal_aou", acc = "variation_ratio")

m_11_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_11_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.2.12. mal_aou x simple_magnitude_ratio ----
# -----------------------------------------------------------------------------
# 12a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_12_total <- make_long(Dat2, clin = "mal_aou", acc = "simple_magnitude_ratio")

m_12_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_12_total,
  method      = "ML",
  control     = ctrl
)

# 12b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_12_within <- make_long(subset(Dat2, dx != "Control"), clin = "mal_aou", acc = "simple_magnitude_ratio")

m_12_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_12_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.2.13. mal_aou x np_time ----
# -----------------------------------------------------------------------------
# 13a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_13_total <- make_long(Dat2, clin = "mal_aou", acc = "np_time")

m_13_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_13_total,
  method      = "ML",
  control     = ctrl
)

# 13b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_13_within <- make_long(subset(Dat2, dx != "Control"), clin = "mal_aou", acc = "np_time")

m_13_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_13_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.2.14. mal_aou x np_only_time ----
# -----------------------------------------------------------------------------
# 14a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_14_total <- make_long(Dat2, clin = "mal_aou", acc = "np_only_time")

m_14_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_14_total,
  method      = "ML",
  control     = ctrl
)

# 14b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_14_within <- make_long(subset(Dat2, dx != "Control"), clin = "mal_aou", acc = "np_only_time")

m_14_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_14_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.2.15. mal_aou x np_magnitude ----
# -----------------------------------------------------------------------------
# 15a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_15_total <- make_long(Dat2, clin = "mal_aou", acc = "np_magnitude")

m_15_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_15_total,
  method      = "ML",
  control     = ctrl
)

# 15b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_15_within <- make_long(subset(Dat2, dx != "Control"), clin = "mal_aou", acc = "np_magnitude")

m_15_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_15_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.2.16. mal_aou x np_magnitude_sd ----
# -----------------------------------------------------------------------------
# 16a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_16_total <- make_long(Dat2, clin = "mal_aou", acc = "np_magnitude_sd")

m_16_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_16_total,
  method      = "ML",
  control     = ctrl
)

# 16b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_16_within <- make_long(subset(Dat2, dx != "Control"), clin = "mal_aou", acc = "np_magnitude_sd")

m_16_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_16_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.2.17. mal_aou x PC1 ----
# -----------------------------------------------------------------------------
# 17a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_17_total <- make_long(Dat2, clin = "mal_aou", acc = "PC1")

m_17_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_17_total,
  method      = "ML",
  control     = ctrl
)

# 17b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_17_within <- make_long(subset(Dat2, dx != "Control"), clin = "mal_aou", acc = "PC1")

m_17_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_17_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.2.18. mal_aou x PC2 ----
# -----------------------------------------------------------------------------
# 18a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_18_total <- make_long(Dat2, clin = "mal_aou", acc = "PC2")

m_18_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_18_total,
  method      = "ML",
  control     = ctrl
)

# 18b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_18_within <- make_long(subset(Dat2, dx != "Control"), clin = "mal_aou", acc = "PC2")

m_18_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_18_within,
  method      = "ML",
  control     = ctrl
)


# #############################################################################
# 4.3. CLINICAL OUTCOME: dash_dissym ----
# #############################################################################

# -----------------------------------------------------------------------------
# 4.3.19. dash_dissym x use_ratio ----
# -----------------------------------------------------------------------------
# 19a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_19_total <- make_long(Dat2, clin = "dash_dissym", acc = "use_ratio")

m_19_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_19_total,
  method      = "ML",
  control     = ctrl
)

# 19b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_19_within <- make_long(subset(Dat2, dx != "Control"), clin = "dash_dissym", acc = "use_ratio")

m_19_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_19_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.3.20. dash_dissym x variation_ratio ----
# -----------------------------------------------------------------------------
# 20a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_20_total <- make_long(Dat2, clin = "dash_dissym", acc = "variation_ratio")

m_20_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_20_total,
  method      = "ML",
  control     = ctrl
)

# 20b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_20_within <- make_long(subset(Dat2, dx != "Control"), clin = "dash_dissym", acc = "variation_ratio")

m_20_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_20_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.3.21. dash_dissym x simple_magnitude_ratio ----
# -----------------------------------------------------------------------------
# 21a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_21_total <- make_long(Dat2, clin = "dash_dissym", acc = "simple_magnitude_ratio")

m_21_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_21_total,
  method      = "ML",
  control     = ctrl
)

# 21b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_21_within <- make_long(subset(Dat2, dx != "Control"), clin = "dash_dissym", acc = "simple_magnitude_ratio")

m_21_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_21_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.3.22. dash_dissym x np_time ----
# -----------------------------------------------------------------------------
# 22a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_22_total <- make_long(Dat2, clin = "dash_dissym", acc = "np_time")

m_22_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_22_total,
  method      = "ML",
  control     = ctrl
)

# 22b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_22_within <- make_long(subset(Dat2, dx != "Control"), clin = "dash_dissym", acc = "np_time")

m_22_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_22_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.3.23. dash_dissym x np_only_time ----
# -----------------------------------------------------------------------------
# 23a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_23_total <- make_long(Dat2, clin = "dash_dissym", acc = "np_only_time")

m_23_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_23_total,
  method      = "ML",
  control     = ctrl
)

# 23b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_23_within <- make_long(subset(Dat2, dx != "Control"), clin = "dash_dissym", acc = "np_only_time")

m_23_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_23_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.3.24. dash_dissym x np_magnitude ----
# -----------------------------------------------------------------------------
# 24a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_24_total <- make_long(Dat2, clin = "dash_dissym", acc = "np_magnitude")

m_24_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_24_total,
  method      = "ML",
  control     = ctrl
)

# 24b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_24_within <- make_long(subset(Dat2, dx != "Control"), clin = "dash_dissym", acc = "np_magnitude")

m_24_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_24_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.3.25. dash_dissym x np_magnitude_sd ----
# -----------------------------------------------------------------------------
# 25a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_25_total <- make_long(Dat2, clin = "dash_dissym", acc = "np_magnitude_sd")

m_25_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_25_total,
  method      = "ML",
  control     = ctrl
)

# 25b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_25_within <- make_long(subset(Dat2, dx != "Control"), clin = "dash_dissym", acc = "np_magnitude_sd")

m_25_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_25_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.3.26. dash_dissym x PC1 ----
# -----------------------------------------------------------------------------
# 26a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_26_total <- make_long(Dat2, clin = "dash_dissym", acc = "PC1")

m_26_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_26_total,
  method      = "ML",
  control     = ctrl
)

# 26b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_26_within <- make_long(subset(Dat2, dx != "Control"), clin = "dash_dissym", acc = "PC1")

m_26_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_26_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.3.27. dash_dissym x PC2 ----
# -----------------------------------------------------------------------------
# 27a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_27_total <- make_long(Dat2, clin = "dash_dissym", acc = "PC2")

m_27_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_27_total,
  method      = "ML",
  control     = ctrl
)

# 27b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_27_within <- make_long(subset(Dat2, dx != "Control"), clin = "dash_dissym", acc = "PC2")

m_27_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_27_within,
  method      = "ML",
  control     = ctrl
)


# #############################################################################
# 4.4. CLINICAL OUTCOME: acs_globalscore ----
# #############################################################################

# -----------------------------------------------------------------------------
# 4.4.28. acs_globalscore x use_ratio ----
# -----------------------------------------------------------------------------
# 28a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_28_total <- make_long(Dat2, clin = "acs_globalscore", acc = "use_ratio")

m_28_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_28_total,
  method      = "ML",
  control     = ctrl
)

# 28b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_28_within <- make_long(subset(Dat2, dx != "Control"), clin = "acs_globalscore", acc = "use_ratio")

m_28_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_28_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.4.29. acs_globalscore x variation_ratio ----
# -----------------------------------------------------------------------------
# 29a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_29_total <- make_long(Dat2, clin = "acs_globalscore", acc = "variation_ratio")

m_29_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_29_total,
  method      = "ML",
  control     = ctrl
)

# 29b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_29_within <- make_long(subset(Dat2, dx != "Control"), clin = "acs_globalscore", acc = "variation_ratio")

m_29_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_29_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.4.30. acs_globalscore x simple_magnitude_ratio ----
# -----------------------------------------------------------------------------
# 30a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_30_total <- make_long(Dat2, clin = "acs_globalscore", acc = "simple_magnitude_ratio")

m_30_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_30_total,
  method      = "ML",
  control     = ctrl
)

# 30b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_30_within <- make_long(subset(Dat2, dx != "Control"), clin = "acs_globalscore", acc = "simple_magnitude_ratio")

m_30_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_30_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.4.31. acs_globalscore x np_time ----
# -----------------------------------------------------------------------------
# 31a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_31_total <- make_long(Dat2, clin = "acs_globalscore", acc = "np_time")

m_31_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_31_total,
  method      = "ML",
  control     = ctrl
)

# 31b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_31_within <- make_long(subset(Dat2, dx != "Control"), clin = "acs_globalscore", acc = "np_time")

m_31_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_31_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.4.32. acs_globalscore x np_only_time ----
# -----------------------------------------------------------------------------
# 32a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_32_total <- make_long(Dat2, clin = "acs_globalscore", acc = "np_only_time")

m_32_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_32_total,
  method      = "ML",
  control     = ctrl
)

# 32b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_32_within <- make_long(subset(Dat2, dx != "Control"), clin = "acs_globalscore", acc = "np_only_time")

m_32_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_32_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.4.33. acs_globalscore x np_magnitude ----
# -----------------------------------------------------------------------------
# 33a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_33_total <- make_long(Dat2, clin = "acs_globalscore", acc = "np_magnitude")

m_33_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_33_total,
  method      = "ML",
  control     = ctrl
)

# 33b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_33_within <- make_long(subset(Dat2, dx != "Control"), clin = "acs_globalscore", acc = "np_magnitude")

m_33_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_33_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.4.34. acs_globalscore x np_magnitude_sd ----
# -----------------------------------------------------------------------------
# 34a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_34_total <- make_long(Dat2, clin = "acs_globalscore", acc = "np_magnitude_sd")

m_34_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_34_total,
  method      = "ML",
  control     = ctrl
)

# 34b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_34_within <- make_long(subset(Dat2, dx != "Control"), clin = "acs_globalscore", acc = "np_magnitude_sd")

m_34_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_34_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.4.35. acs_globalscore x PC1 ----
# -----------------------------------------------------------------------------
# 35a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_35_total <- make_long(Dat2, clin = "acs_globalscore", acc = "PC1")

m_35_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_35_total,
  method      = "ML",
  control     = ctrl
)

# 35b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_35_within <- make_long(subset(Dat2, dx != "Control"), clin = "acs_globalscore", acc = "PC1")

m_35_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_35_within,
  method      = "ML",
  control     = ctrl
)

# -----------------------------------------------------------------------------
# 4.4.36. acs_globalscore x PC2 ----
# -----------------------------------------------------------------------------
# 36a. TOTAL correlations: all dx groups, no dx in the fixed effects
d_36_total <- make_long(Dat2, clin = "acs_globalscore", acc = "PC2")

m_36_total <- lme(
  value ~ 0 + outcome + outcome:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_36_total,
  method      = "ML",
  control     = ctrl
)

# 36b. WITHIN-GROUP correlations: Controls excluded, outcome x dx fixed effects
d_36_within <- make_long(subset(Dat2, dx != "Control"), clin = "acs_globalscore", acc = "PC2")

m_36_within <- lme(
  value ~ 0 + odx + odx:time_numeric,
  random      = ~ 0 + outcome + outcome:time_numeric | participant_id,
  weights     = varIdent(form = ~ 1 | outcome),
  correlation = corSymm(form = ~ out_num | participant_id/redcap_event_name),
  data        = d_36_within,
  method      = "ML",
  control     = ctrl
)


# =============================================================================
# 5.0. Combine all models ----
# =============================================================================
mv_models_total <- list(
  "promis_ul__use_ratio" = m_01_total,
  "promis_ul__variation_ratio" = m_02_total,
  "promis_ul__simple_magnitude_ratio" = m_03_total,
  "promis_ul__np_time" = m_04_total,
  "promis_ul__np_only_time" = m_05_total,
  "promis_ul__np_magnitude" = m_06_total,
  "promis_ul__np_magnitude_sd" = m_07_total,
  "promis_ul__PC1" = m_08_total,
  "promis_ul__PC2" = m_09_total,
  "mal_aou__use_ratio" = m_10_total,
  "mal_aou__variation_ratio" = m_11_total,
  "mal_aou__simple_magnitude_ratio" = m_12_total,
  "mal_aou__np_time" = m_13_total,
  "mal_aou__np_only_time" = m_14_total,
  "mal_aou__np_magnitude" = m_15_total,
  "mal_aou__np_magnitude_sd" = m_16_total,
  "mal_aou__PC1" = m_17_total,
  "mal_aou__PC2" = m_18_total,
  "dash_dissym__use_ratio" = m_19_total,
  "dash_dissym__variation_ratio" = m_20_total,
  "dash_dissym__simple_magnitude_ratio" = m_21_total,
  "dash_dissym__np_time" = m_22_total,
  "dash_dissym__np_only_time" = m_23_total,
  "dash_dissym__np_magnitude" = m_24_total,
  "dash_dissym__np_magnitude_sd" = m_25_total,
  "dash_dissym__PC1" = m_26_total,
  "dash_dissym__PC2" = m_27_total,
  "acs_globalscore__use_ratio" = m_28_total,
  "acs_globalscore__variation_ratio" = m_29_total,
  "acs_globalscore__simple_magnitude_ratio" = m_30_total,
  "acs_globalscore__np_time" = m_31_total,
  "acs_globalscore__np_only_time" = m_32_total,
  "acs_globalscore__np_magnitude" = m_33_total,
  "acs_globalscore__np_magnitude_sd" = m_34_total,
  "acs_globalscore__PC1" = m_35_total,
  "acs_globalscore__PC2" = m_36_total
)

mv_models_within <- list(
  "promis_ul__use_ratio" = m_01_within,
  "promis_ul__variation_ratio" = m_02_within,
  "promis_ul__simple_magnitude_ratio" = m_03_within,
  "promis_ul__np_time" = m_04_within,
  "promis_ul__np_only_time" = m_05_within,
  "promis_ul__np_magnitude" = m_06_within,
  "promis_ul__np_magnitude_sd" = m_07_within,
  "promis_ul__PC1" = m_08_within,
  "promis_ul__PC2" = m_09_within,
  "mal_aou__use_ratio" = m_10_within,
  "mal_aou__variation_ratio" = m_11_within,
  "mal_aou__simple_magnitude_ratio" = m_12_within,
  "mal_aou__np_time" = m_13_within,
  "mal_aou__np_only_time" = m_14_within,
  "mal_aou__np_magnitude" = m_15_within,
  "mal_aou__np_magnitude_sd" = m_16_within,
  "mal_aou__PC1" = m_17_within,
  "mal_aou__PC2" = m_18_within,
  "dash_dissym__use_ratio" = m_19_within,
  "dash_dissym__variation_ratio" = m_20_within,
  "dash_dissym__simple_magnitude_ratio" = m_21_within,
  "dash_dissym__np_time" = m_22_within,
  "dash_dissym__np_only_time" = m_23_within,
  "dash_dissym__np_magnitude" = m_24_within,
  "dash_dissym__np_magnitude_sd" = m_25_within,
  "dash_dissym__PC1" = m_26_within,
  "dash_dissym__PC2" = m_27_within,
  "acs_globalscore__use_ratio" = m_28_within,
  "acs_globalscore__variation_ratio" = m_29_within,
  "acs_globalscore__simple_magnitude_ratio" = m_30_within,
  "acs_globalscore__np_time" = m_31_within,
  "acs_globalscore__np_only_time" = m_32_within,
  "acs_globalscore__np_magnitude" = m_33_within,
  "acs_globalscore__np_magnitude_sd" = m_34_within,
  "acs_globalscore__PC1" = m_35_within,
  "acs_globalscore__PC2" = m_36_within
)

mv_models <- list(total = mv_models_total, within = mv_models_within)


# -----------------------------------------------------------------------------
# Pull out the quantities of interest from each model into one data frame
# Random-effect order in every model:
#   1 = int_clin, 2 = int_acc, 3 = slope_clin, 4 = slope_acc
# -----------------------------------------------------------------------------
extract_mv <- function(m, get_ci = TRUE) {
  V   <- matrix(getVarCov(m), 4, 4)
  dimnames(V) <- list(c("int_clin", "int_acc", "slope_clin", "slope_acc"),
                      c("int_clin", "int_acc", "slope_clin", "slope_acc"))
  R   <- cov2cor(V)
  out <- data.frame(
    r_int_int      = R["int_clin",   "int_acc"],    # clinical int  <-> accel int
    r_slope_slope  = R["slope_clin", "slope_acc"],  # clinical slope <-> accel slope
    r_intC_slopeA  = R["int_clin",   "slope_acc"],  # clinical int  <-> accel slope
    r_slopeC_intA  = R["slope_clin", "int_acc"],    # clinical slope <-> accel int
    r_intC_slopeC  = R["int_clin",   "slope_clin"], # within clinical
    r_intA_slopeA  = R["int_acc",    "slope_acc"],  # within accel
    r_resid        = unname(coef(m$modelStruct$corStruct, unconstrained = FALSE)[1]),
    sd_int_clin    = sqrt(V["int_clin",   "int_clin"]),
    sd_int_acc     = sqrt(V["int_acc",    "int_acc"]),
    sd_slope_clin  = sqrt(V["slope_clin", "slope_clin"]),
    sd_slope_acc   = sqrt(V["slope_acc",  "slope_acc"]),
    logLik         = as.numeric(logLik(m)),
    AIC            = AIC(m),
    BIC            = BIC(m),
    n_obs          = nobs(m),
    n_participants = unname(m$dims$ngrps[1])
  )
  
  # Wald-type 95% CIs for the cross-outcome random-effect correlations.
  # intervals() can fail when the approximate Hessian is not positive definite
  # (often a sign that a variance component is near zero); NAs are returned then.
  if (get_ci) {
    re_nm <- colnames(getVarCov(m))
    pick <- function(ci, i, j) {
      nm <- c(paste0("cor(", re_nm[i], ",", re_nm[j], ")"),
              paste0("cor(", re_nm[j], ",", re_nm[i], ")"))
      row <- intersect(nm, rownames(ci))
      if (length(row) == 0) return(c(NA_real_, NA_real_))
      unlist(ci[row[1], c("lower", "upper")])
    }
    ci <- tryCatch(intervals(m, which = "var-cov")$reStruct[[1]], error = function(e) NULL)
    if (is.null(ci)) {
      out[c("r_int_int_lo", "r_int_int_hi", "r_slope_slope_lo", "r_slope_slope_hi")] <- NA_real_
    } else {
      out[c("r_int_int_lo",     "r_int_int_hi")]     <- pick(ci, 1, 2)
      out[c("r_slope_slope_lo", "r_slope_slope_hi")] <- pick(ci, 3, 4)
    }
  }
  out
}

mv_results <- do.call(rbind, lapply(names(mv_models), function(type) {
  do.call(rbind, lapply(names(mv_models[[type]]), function(nm) {
    parts <- strsplit(nm, "__")[[1]]
    cbind(type = type, clinical = parts[1], accel = parts[2],
          extract_mv(mv_models[[type]][[nm]]))
  }))
}))
rownames(mv_results) <- NULL

# Quick looks
mv_results[, c("type", "clinical", "accel", "r_int_int", "r_slope_slope",
               "r_int_int_lo", "r_int_int_hi", "r_slope_slope_lo", "r_slope_slope_hi")]


# Full output for any single model, e.g.
# summary(mv_models$total[["promis_ul__use_ratio"]])
# VarCorr(mv_models$within[["promis_ul__use_ratio"]])

saveRDS(mv_models,  "mv_models.rds")
write.csv(mv_results, "mv_results.csv", row.names = FALSE)

# Saving Analytic Sample Raw Data
write.csv(Dat2, "analyticSample.csv")







# -----------------------------------------------------------------------------
# 6.0. Subject-Level Bootstrapping for 95% CIs ----
# -----------------------------------------------------------------------------
library(future.apply)

# Use all but one core. Use plan(sequential) for no parallelism.
plan(multisession, workers = max(1, parallelly::availableCores() - 1))


boot_mv <- function(m, B = 2000, strata = "dx") {
  d <- getData(m)                                   # the data the model was fit to
  d$participant_id <- as.character(d$participant_id)
  
  # Embed the control list in the call itself, so worker sessions do not need
  # to find an object called `ctrl`
  m$call$control <- eval(m$call$control)
  
  rows_by_id <- split(seq_len(nrow(d)), d$participant_id)
  id_strata  <- unique(d[, c("participant_id", strata)])
  ids_by_str <- split(id_strata$participant_id, id_strata[[strata]], drop = TRUE)
  
  one_rep <- function(b) {
    samp <- unlist(lapply(ids_by_str, function(x) x[sample.int(length(x), length(x), replace = TRUE)]),
                   use.names = FALSE)
    rows <- rows_by_id[samp]
    d_b  <- d[unlist(rows, use.names = FALSE), ]
    d_b$participant_id <- factor(rep(seq_along(samp), lengths(rows)))  # new IDs
    fit <- tryCatch(update(m, data = d_b), error = function(e) NULL)
    if (is.null(fit)) return(rep(NA_real_, 6))
    R <- cov2cor(matrix(getVarCov(fit), 4, 4))  # order: int_C, int_A, slope_C, slope_A
    c(r_int_int     = R[1, 2], r_slope_slope = R[3, 4],
      r_intC_slopeA = R[1, 4], r_slopeC_intA = R[3, 2],
      r_intC_slopeC = R[1, 3], r_intA_slopeA = R[2, 4])
  }
  
  draws <- future_lapply(seq_len(B), one_rep,
                         future.seed = TRUE, future.packages = "nlme")
  out <- do.call(rbind, draws)
  colnames(out) <- c("r_int_int", "r_slope_slope", "r_intC_slopeA",
                     "r_slopeC_intA", "r_intC_slopeC", "r_intA_slopeA")
  out
}

# -----------------------------------------------------------------------------
# Summarise draws: percentile 95% CI, bootstrap SE, number of successful refits
# -----------------------------------------------------------------------------
summarise_boot <- function(draws) {
  ok <- complete.cases(draws)
  res <- lapply(colnames(draws), function(v) {
    x <- draws[ok, v]
    setNames(c(quantile(x, c(.025, .975), names = FALSE), sd(x)),
             paste0(v, c("_boot_lo", "_boot_hi", "_boot_se")))
  })
  data.frame(as.list(unlist(res)), n_boot_ok = sum(ok))
}

# -----------------------------------------------------------------------------
# Run for every model
# B = 1000 is a sensible final number. Try B = 50 first to check timing:
# runtime is roughly B x (seconds per fit) x 72 / number of workers.
# -----------------------------------------------------------------------------
B_boot <- 2000

boot_draws <- lapply(mv_models, function(model_list) {
  lapply(model_list, boot_mv, B = B_boot)
})
saveRDS(boot_draws, "mv_boot_draws.rds")   # keep the raw draws

boot_results <- do.call(rbind, lapply(names(boot_draws), function(type) {
  do.call(rbind, lapply(names(boot_draws[[type]]), function(nm) {
    parts <- strsplit(nm, "__")[[1]]
    cbind(type = type, clinical = parts[1], accel = parts[2],
          summarise_boot(boot_draws[[type]][[nm]]))
  }))
}))

# Attach to the point estimates from the main script
mv_results_boot <- merge(mv_results, boot_results,
                         by = c("type", "clinical", "accel"), sort = FALSE)

mv_results_boot[, c("type", "clinical", "accel",
                    "r_int_int",     "r_int_int_boot_lo",     "r_int_int_boot_hi",
                    "r_slope_slope", "r_slope_slope_boot_lo", "r_slope_slope_boot_hi",
                    "n_boot_ok")]

plan(sequential)  # close the worker sessions

saveRDS(mv_results_boot,  "mv_results_boot.rds")
write.csv(mv_results_boot, "mv_results_boot.csv", row.names = FALSE)

