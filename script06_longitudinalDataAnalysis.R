# Title: Longitudinal Data Analysis for Lang R37
# Author: Keith Lohse, PhD PStat
# Date: 2026-09-16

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
library(lme4)
library(lmerTest)
library(tidyverse)

# Set the directory
setwd("C:/Users/kelop/Box/LangLab/WearableSensorsForULRehab/WU_Only_WearableSensorsForULRehab/Aim2Paper/Aim2paper_analysis")
list.files()

# load the 5th file from the Wearables Data Analysis pipeline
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

Dat2 <- merge(x=Dat2,
      y=dat_pca_clean %>% 
        select(participant_id, redcap_event_name, PC1, PC2),
      by=c("participant_id", "redcap_event_name"))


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

################################################################################
# Note that the current code assumes that controls are the reference group and 
# the categorical dx factor is treatment coded.
# IF YOU CHANGE THE CODING OR THE REFERENCE GROUP, YOU WILL GET THE WRONG 
# SLOPES AND INTERCEPTS OUT THE BACK END.
# KRL 2026-08-16: I want to work on more flexible code that is agnostic
# to a particular coding scheme. 


# Set contrasts globally to treatment and polynomial
options(contrasts = c(unordered = "contr.treatment", ordered = "contr.poly"))

all_intercepts <- data.frame()
all_slopes     <- data.frame()
ranef_only     <- data.frame() # Holds the pure within-group deviations

# Master participant-to-dx mapping
dx_info <- Dat2 %>% 
  select(participant_id, dx) %>% 
  distinct()

cat("Fitting models and extracting metrics...\n")

for (dv in dv_list) {
  
  formula <- as.formula(paste0(dv, " ~ time_numeric * dx + (1 + time_numeric | participant_id)"))
  model   <- lmer(formula, data = Dat2, REML = FALSE)
  
  # Extract fixed effects vector
  fixef_vals <- fixef(model)
  
  # Extract random effects and map participant IDs
  ranef_vals <- ranef(model)$participant_id # extract random intercepts and slopes
  ranef_df   <- as.data.frame(ranef_vals)
  ranef_df$participant_id <- rownames(ranef_vals) # convert rownames to variable
  ranef_df   <- left_join(ranef_df, dx_info, by = "participant_id") # join slopes intercepts with IDs/DX categories
  
  # --- TRACK 1: TRACKING ABSOLUTE PERFORMANCE (MAIN ANALYSIS) ---
  # Compute full personalized intercepts (combining ranef and fixef by group)
  intercept_df <- ranef_df %>% # take our random effects data frame from above
    mutate(
      dx_fixed_effect = fixef_vals[paste0("dx", dx)], 
      dx_fixed_effect = ifelse(is.na(dx_fixed_effect), 0, dx_fixed_effect), # controls are the reference group
      # below: add a subjects random effect to the intercpt (control mean) plus a group deviate for dx category;
      # i.e, for controls dx_fixed_effect is 0, for everyone else it is a group specific +/- value.
      intercept       = `(Intercept)` + fixef_vals["(Intercept)"] + dx_fixed_effect,  
      dv              = dv
    ) %>%
    select(participant_id, dx, dv, intercept)
  
  # Compute full personalized slopes
  slope_df <- ranef_df %>%
    mutate(
      int_fixed_effect = fixef_vals[paste0("time_numeric:dx", dx)], # pull out fixed effects for dx interactions with time
      int_fixed_effect = ifelse(is.na(int_fixed_effect), 0, int_fixed_effect),
      # below: same logic as with the intercepts, we will take each persons random slope
      # (time numeric), add the fixed reference slope (time_numeric main effect)
      # and then a group specific deviate for the Time x Dx interaction (int_fixed_effect)
      slope            = time_numeric + fixef_vals["time_numeric"] + int_fixed_effect,
      dv               = dv
    ) %>%
    select(participant_id, dx, dv, slope)
  
  # --- TRACK 2: TRACKING INDIVIDUAL DEVIATIONS (SECONDARY ANALYSIS) ---
  # By keeping only random effects, all data for this secondary analysis are
  # implicitly centered on their DX specific means. We can use these values to 
  # look at correlations within a group. 
  ranef_extracted <- ranef_df %>%
    rename(ranef_int = `(Intercept)`, ranef_slope = time_numeric) %>%
    mutate(dv = dv) %>%
    select(participant_id, dx, dv, ranef_int, ranef_slope)
  
  # Append results
  all_intercepts <- bind_rows(all_intercepts, intercept_df)
  all_slopes     <- bind_rows(all_slopes, slope_df)
  ranef_only     <- bind_rows(ranef_only, ranef_extracted)
}


# ==============================================================================
# Part 5: DATA RESHAPING (Wide Formats for Pairwise Testing) ----
# ==============================================================================

head(all_intercepts)
head(all_slopes)
head(ranef_only)

# 1. Main Analysis Dataframe (Absolute Trajectories)
main_analysis_data <- left_join(
  all_intercepts %>% pivot_wider(names_from = dv, values_from = intercept, names_prefix = "abs_int_"),
  all_slopes     %>% pivot_wider(names_from = dv, values_from = slope,     names_prefix = "abs_slope_"),
  by = c("participant_id", "dx")
)

# 2. Secondary Analysis Dataframe (Pure Within-Group Deviations)
secondary_analysis_data <- left_join(
  ranef_only %>% select(-ranef_slope) %>% pivot_wider(names_from = dv, values_from = ranef_int,   names_prefix = "ran_int_"),
  ranef_only %>% select(-ranef_int)   %>% pivot_wider(names_from = dv, values_from = ranef_slope, names_prefix = "ran_slope_"),
  by = c("participant_id", "dx")
)






# --- SETUP FOLDERS ---
base_dirs <- c("./Output/association_plots_main/", "./Output/association_plots_secondary/")
metrics   <- c("int", "slope")

for (b in base_dirs) {
  for (m in metrics) {
    dir.create(paste0(b, m), recursive = TRUE, showWarnings = FALSE)
  }
}


# ==============================================================================
# Part 6: AUTOMATED CROSS-ASSOCIATIONS & VISUALIZATIONS ----
# ==============================================================================
cat("Running cross-association mappings...\n")

results <- list(main_int = list(), main_slope = list(), 
                sec_int = list(), sec_slope = list())

for (clin in clinical_vars) {
  for (acc in accel_vars) {
    pair_name <- paste0(clin, "_vs_", acc)
    
    # m is literally "int" or "slope" now
    for (m in c("int", "slope")) {
      
      # --------------------------------------------------------------------------
      # 6A. MAIN ANALYSIS: Absolute Metrics (Across Groups)
      # --------------------------------------------------------------------------
      col_clin_main <- paste0("abs_", m, "_", clin)
      col_acc_main  <- paste0("abs_", m, "_", acc)
      
      # old approach using cor... switched to cor.test to get CIs
      # r_main <- cor(main_analysis_data[[col_clin_main]], main_analysis_data[[col_acc_main]], use = "complete.obs")
      # results[[paste0("main_", m)]][[pair_name]] <- data.frame(Clinical = clin, Accel = acc, R_Value = r_main)
      
      # Run cor.test with a tryCatch safeguard for missing data/errors
      test_main <- tryCatch({
        cor.test(main_analysis_data[[col_clin_main]], main_analysis_data[[col_acc_main]], 
                 use = "complete.obs", conf.level = 0.95)
      }, error = function(e) NULL)
      
      # Extract values safely
      r_main  <- if(!is.null(test_main)) test_main$estimate else NA
      ci_low_main <- if(!is.null(test_main)) test_main$conf.int[1] else NA
      ci_upp_main <- if(!is.null(test_main)) test_main$conf.int[2] else NA
      p_val_main  <- if(!is.null(test_main)) test_main$p.value else NA
      
      # Store expanded metrics in your results list
      results[[paste0("main_", m)]][[pair_name]] <- data.frame(
        Clinical = clin, 
        Accel = acc, 
        R_Value = r_main,
        CI_Lower = ci_low_main,
        CI_Upper = ci_upp_main,
        P_Value = p_val_main
      )
      
      p_main <- ggplot(main_analysis_data, aes(x = .data[[col_acc_main]], y = .data[[col_clin_main]])) +
        geom_point(aes(color = dx), alpha = 0.7) +
        geom_smooth(method = "lm", color = "black", linetype = "dashed", se = TRUE) +
        labs(
          title = paste("Main Analysis (Absolute", m, "):", clin, "vs", acc),
          subtitle = paste("Global r =", round(r_main, 2)),
          x = paste("Absolute", m, ":", acc), y = paste("Absolute", m, ":", clin)
        ) +
        scale_fill_manual(values=cbPalette)+
        scale_color_manual(values=cbPalette)+
        theme_minimal()
      
      # Saves directly into the /int/ or /slope/ folder
      ggsave(filename = paste0("./Output/association_plots_main/", m, "/", pair_name, "_main.jpg"), 
             plot = p_main, width = 8.5, height = 5.5, dpi = 150)
      
      # --------------------------------------------------------------------------
      # 6B. SECONDARY ANALYSIS: Random Deviations (Within Groups)
      # --------------------------------------------------------------------------
      col_clin_sec <- paste0("ran_", m, "_", clin)
      col_acc_sec  <- paste0("ran_", m, "_", acc)
      
      # r_sec <- cor(secondary_analysis_data[[col_clin_sec]], secondary_analysis_data[[col_acc_sec]], use = "complete.obs")
      # results[[paste0("sec_", m)]][[pair_name]] <- data.frame(Clinical = clin, Accel = acc, R_Value = r_sec)
      
      # Run cor.test for secondary analysis
      test_sec <- tryCatch({
        cor.test(secondary_analysis_data[[col_clin_sec]], secondary_analysis_data[[col_acc_sec]], 
                 use = "complete.obs", conf.level = 0.95)
      }, error = function(e) NULL)
      
      r_sec  <- if(!is.null(test_sec)) test_sec$estimate else NA
      ci_low_sec <- if(!is.null(test_sec)) test_sec$conf.int[1] else NA
      ci_upp_sec <- if(!is.null(test_sec)) test_sec$conf.int[2] else NA
      p_val_sec  <- if(!is.null(test_sec)) test_sec$p.value else NA
      
      results[[paste0("sec_", m)]][[pair_name]] <- data.frame(
        Clinical = clin, 
        Accel = acc, 
        R_Value = r_sec,
        CI_Lower = ci_low_sec,
        CI_Upper = ci_upp_sec,
        P_Value = p_val_sec
      )
      
      p_sec <- ggplot(secondary_analysis_data, aes(x = .data[[col_acc_sec]], y = .data[[col_clin_sec]])) +
        geom_point(aes(color = dx), alpha = 0.6) +
        geom_smooth(method = "lm", color = "darkred", se = TRUE) +
        geom_vline(xintercept = 0, linetype = "dotted", alpha = 0.5) +
        geom_hline(yintercept = 0, linetype = "dotted", alpha = 0.5) +
        labs(
          title = paste("Secondary Analysis (Group Deviations for", m, "):", clin, "vs", acc),
          subtitle = paste("Pooled Within-Group r =", round(r_sec, 2)),
          x = paste("Deviation from Group", m, ":", acc), y = paste("Deviation from Group", m, ":", clin)
        ) +
        scale_fill_manual(values=cbPalette)+
        scale_color_manual(values=cbPalette)+
        theme_minimal()
      
      # Saves directly into the /int/ or /slope/ folder
      ggsave(filename = paste0("./Output/association_plots_secondary/", m, "/", pair_name, "_secondary.jpg"), 
             plot = p_sec, width = 8.5, height = 5.5, dpi = 150)
    }
  }
}

# COMPILING SUMMARY CORRELATION TABLES -----------------------------------------
# You can now easily bind these results:
write.csv(bind_rows(results$main_slope), "summary_main_slopes.csv", row.names = FALSE)
write.csv(bind_rows(results$main_int),   "summary_main_intercepts.csv", row.names = FALSE)
write.csv(bind_rows(results$sec_slope),  "summary_sec_slopes.csv", row.names = FALSE)
write.csv(bind_rows(results$sec_int),    "summary_sec_intercepts.csv", row.names = FALSE)





# ==============================================================================
# Part 7. MAJOR FIGURES FOR PUBLICATION ----
# ==============================================================================

# importing CB friendly WashU Color Scheme
source("C:/Users/kelop/Box/WUSTL/washu_theme.R")



# Spaghetti Plot of Shoulder Pain ----------------------------------------------
# Spaghetti plot of just shoulder pain group and promis with ave in thick black 
# line – going to use this with the flow diagram and your formula for a Methods
# figure, like you have on slide 19.

head(Dat2)
summary(Dat2$dx)
ggplot(data=Dat2 %>% filter(dx=="Shoulder Pain"), 
       aes(x=time_numeric+1, y=promis_ul)) +
  geom_line(aes(group=participant_id),
            color=washu_cb_palette[7], alpha=0.5) +
  stat_smooth(method="lm", lwd=1, se=FALSE, color=washu_cb_palette[4])+
  #scale_fill_washu()+
  #scale_color_washu()+
  scale_x_continuous(limits=c(1, 3), breaks=c(seq(1:3))) +
  scale_y_continuous(limits=c(20, 70)) +
  labs(
    title    = "People with Shoulder Pain",
    #subtitle = sprintf(
    #  "MCID = %.2f m/s | SD = %.2f m/s | Baseline–Outcome r = %.2f | α = %.2f | %d simulations",
    #  mcid, sd_gait, rho_bl, alpha_level, nsims
    #),
    x = "Time Point",
    y = "PROMIS Upper Extremity"
  ) + theme_washu_bw()+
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

ggsave("./fig_PROMISUL_over_time.jpeg",
       plot = last_plot(),
       scale = 1,
       width = 4,
       height = 3.5,
       dpi = 300)





# Plots of Correlations and Confidence intervals -------------------------------
# 4 separate plots of correlations between accel variables and the 
# 4 questionnaires: promis_UL, ACS global, DASH, MAL.
# On these, make the intercept values gray and the slopes value black. 
# The y-axis order and labels are: 
# time, magnitude, variance, 
# aff only time, use ratio, magnitude ratio, variation ratio, 
# PC1, PC2.

# Combine slope and intercept correlations for each analysis
# add a metric variable to each subset of the results
bind_rows(results$main_slope) %>%
  mutate(Metric = "slopes")

bind_rows(results$main_int) %>%
  mutate(Metric = "intercepts")

# bind these together into one:
RESULTS <- rbind(bind_rows(results$main_slope) %>%
                   mutate(Metric = "slopes"),
                 bind_rows(results$main_int) %>%
                   mutate(Metric = "intercepts")) %>%
  mutate(
    Clinical = factor(Clinical),
    Accel = factor(Accel),
    Accel = fct_relevel(Accel, 
                        #Single Sensor Variables
                        "np_time", 
                        "np_magnitude", 
                        "np_magnitude_sd", 
                        #Two Sensor Variables 
                        "np_only_time", "use_ratio", 
                        "simple_magnitude_ratio", "variation_ratio",
                        #PCS
                        "PC1", "PC2"),
    Accel = fct_recode(Accel, 
                        #Single Sensor Variables
                        "Aff. Time" = "np_time", 
                        "Aff. Magnitude" ="np_magnitude", 
                        "Aff. Variance"="np_magnitude_sd", 
                        #Two Sensor Variables 
                        "Aff. Only Time"="np_only_time", "Use Ratio"="use_ratio", 
                        "Magnitude Ratio"="simple_magnitude_ratio", "Variation Ratio"="variation_ratio",
                        #PCS
                        "PC 1"="PC1", "PC 2"="PC2"),
    Metric = factor(Metric)
  )

head(RESULTS)
summary(RESULTS$Clinical)

# Set Colorblind friendly pallette 
cbPalette <- c("#56B4E9","#E69F00", "#009E73", "#999999","#CC79A7", 
              "#0072B2", "#D55E00", "#0B6623", "#222222", "#882255",
              "#2266CC",  "#8B4000", "#4CBB17", "#666666", "#6C244C")


# Overall PROMIS UL Correlations ----
ggplot(data=RESULTS %>% filter(Clinical=="promis_ul"), 
       aes(x=Accel, y=R_Value)) +
  annotate("rect", 
           xmin = 2.5, xmax = 6.5, ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.4) +
  geom_hline(yintercept = c(-1, -0.5, 0, 0.5, 1.0), 
             lty=c(1, 2, 2, 2, 1), 
             col=c("black", "grey40", "black", "grey40", "black"))+
  geom_point(aes(col=Metric, shape=Metric), position = position_dodge(width=0.5),
             size=2) +
  geom_errorbar(aes(col=Metric, ymin=CI_Lower, ymax=CI_Upper), width=0.3,
                position = position_dodge(width=0.5)) +
  scale_color_manual(values=cbPalette)+
  scale_fill_manual(values=cbPalette)+
  scale_x_discrete(limits=rev)+
  scale_y_continuous(limits=c(-0.3,1), breaks=c(seq(-0.25,1,0.25))) +
  labs(
    title    = "PROMIS Upper Extremity Correlations",
    x = NULL,
    y = "Correlation (Pearson r)"
  ) + theme_bw()+ coord_flip()+
  theme(axis.text.y=element_text(size=12),
        axis.text.x=element_text(size=12, angle=45, hjust=1), 
        legend.text=element_text(size=12),
        legend.title=element_text(size=12, face="bold"),
        axis.title=element_text(size=12, face="bold"),
        plot.title=element_text(size=12, face="bold", hjust=0),
        panel.grid.minor = element_blank(),
        strip.text = element_text(size=12, face="bold"),
        legend.position = "bottom")

getwd()

ggsave("./fig_correlations_PROMISUL.jpeg",
       plot = last_plot(),
       scale = 1,
       width = 6,
       height = 4.5,
       dpi = 300)



# Overall ACS Global Correlations ----
summary(RESULTS$Clinical)
ggplot(data=RESULTS %>% filter(Clinical=="acs_globalscore"), 
       aes(x=Accel, y=R_Value)) +
  annotate("rect", 
           xmin = 2.5, xmax = 6.5, ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.4) +
  geom_hline(yintercept = c(-1, -0.5, 0, 0.5, 1.0), 
             lty=c(1, 2, 2, 2, 1), 
             col=c("black", "grey40", "black", "grey40", "black"))+
  geom_point(aes(col=Metric, shape=Metric), position = position_dodge(width=0.5),
             size=2) +
  geom_errorbar(aes(col=Metric, ymin=CI_Lower, ymax=CI_Upper), width=0.3,
                position = position_dodge(width=0.5)) +
  scale_color_manual(values=cbPalette)+
  scale_fill_manual(values=cbPalette)+
  scale_x_discrete(limits=rev)+
  scale_y_continuous(limits=c(-0.3,1), breaks=c(seq(-0.25,1,0.25))) +
  labs(
    title    = "ACS Global Correlations",
    x = NULL,
    y = "Correlation (Pearson r)"
  ) + theme_bw()+ coord_flip()+
  theme(axis.text.y=element_text(size=12),
        axis.text.x=element_text(size=12, angle=45, hjust=1), 
        legend.text=element_text(size=12),
        legend.title=element_text(size=12, face="bold"),
        axis.title=element_text(size=12, face="bold"),
        plot.title=element_text(size=12, face="bold", hjust=0),
        panel.grid.minor = element_blank(),
        strip.text = element_text(size=12, face="bold"),
        legend.position = "bottom")

getwd()

ggsave("./fig_correlations_ACSglobal.jpeg",
       plot = last_plot(),
       scale = 1,
       width = 6,
       height = 4.5,
       dpi = 300)



# Overall DASH Correlations ----
summary(RESULTS$Clinical)
ggplot(data=RESULTS %>% filter(Clinical=="dash_dissym"), 
       aes(x=Accel, y=R_Value)) +
  annotate("rect", 
           xmin = 2.5, xmax = 6.5, ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.4) +
  geom_hline(yintercept = c(-1, -0.5, 0, 0.5, 1.0), 
             lty=c(1, 2, 2, 2, 1), 
             col=c("black", "grey40", "black", "grey40", "black"))+
  geom_point(aes(col=Metric, shape=Metric), position = position_dodge(width=0.5),
             size=2) +
  geom_errorbar(aes(col=Metric, ymin=CI_Lower, ymax=CI_Upper), width=0.3,
                position = position_dodge(width=0.5)) +
  scale_color_manual(values=cbPalette)+
  scale_fill_manual(values=cbPalette)+
  scale_x_discrete(limits=rev)+
  scale_y_continuous(limits=c(-1,0.3), breaks=c(seq(-1,0.25,0.25))) +
  labs(
    title    = "DASH Correlations",
    x = NULL,
    y = "Correlation (Pearson r)"
  ) + theme_bw()+ coord_flip()+
  theme(axis.text.y=element_text(size=12),
        axis.text.x=element_text(size=12, angle=45, hjust=1), 
        legend.text=element_text(size=12),
        legend.title=element_text(size=12, face="bold"),
        axis.title=element_text(size=12, face="bold"),
        plot.title=element_text(size=12, face="bold", hjust=0),
        panel.grid.minor = element_blank(),
        strip.text = element_text(size=12, face="bold"),
        legend.position = "bottom")

getwd()

ggsave("./fig_correlations_DASH.jpeg",
       plot = last_plot(),
       scale = 1,
       width = 6,
       height = 4.5,
       dpi = 300)




# Overall MAL Correlations ----
summary(RESULTS$Clinical)
ggplot(data=RESULTS %>% filter(Clinical=="mal_aou"), 
       aes(x=Accel, y=R_Value)) +
  annotate("rect", 
           xmin = 2.5, xmax = 6.5, ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.4) +
  geom_hline(yintercept = c(-1, -0.5, 0, 0.5, 1.0), 
             lty=c(1, 2, 2, 2, 1), 
             col=c("black", "grey40", "black", "grey40", "black"))+
  geom_point(aes(col=Metric, shape=Metric), position = position_dodge(width=0.5),
             size=2) +
  geom_errorbar(aes(col=Metric, ymin=CI_Lower, ymax=CI_Upper), width=0.3,
                position = position_dodge(width=0.5)) +
  scale_color_manual(values=cbPalette)+
  scale_fill_manual(values=cbPalette)+
  scale_x_discrete(limits=rev)+
  scale_y_continuous(limits=c(-0.3,1), breaks=c(seq(-0.25,1,0.25))) +
  labs(
    title    = "Motor Activity Log Correlations",
    x = NULL,
    y = "Correlation (Pearson r)"
  ) + theme_bw()+ coord_flip()+
  theme(axis.text.y=element_text(size=12),
        axis.text.x=element_text(size=12, angle=45, hjust=1), 
        legend.text=element_text(size=12),
        legend.title=element_text(size=12, face="bold"),
        axis.title=element_text(size=12, face="bold"),
        plot.title=element_text(size=12, face="bold", hjust=0),
        panel.grid.minor = element_blank(),
        strip.text = element_text(size=12, face="bold"),
        legend.position = "bottom")

getwd()

ggsave("./fig_correlations_MALAOU.jpeg",
       plot = last_plot(),
       scale = 1,
       width = 6,
       height = 4.5,
       dpi = 300)




# Separate scatter plots -------------------------------------------------------

library(ggpubr) # for easy calculation and insertion of r/p-values in plot

# 1. np_magnitude intercepts vs. promis intercepts
head(main_analysis_data) # contains all intercepts and slopes
head(RESULTS) # contains correlation values for different comparisons

ggplot(data=main_analysis_data %>%
         mutate(dx = fct_recode(dx, # renaming long variables for plotting, applies to plot only
                                "Fracture - Distal" = "Fracture, Distal Radius",
                                "Fracture - Proximal" = "Fracture, Clavicle or Proximal Humerus")), 
       aes(y=abs_int_promis_ul, x=abs_int_np_magnitude)) +
  geom_point(aes(col=dx, shape=dx), alpha=0.5, size=2.5) +
  stat_smooth(method="lm", se=TRUE, col="black", lty=2)+
  stat_cor(method = "pearson", label.x = 15, label.y = 68)+
  scale_color_washu()+
  scale_fill_washu()+
  scale_shape_manual(values=c(16, 17, 15, 3, 7, 8, 1))+
  scale_x_continuous()+
  scale_y_continuous(limits=c(10,70), breaks=c(seq(10, 70, 10)))+
  labs(
    #title    = "Intercepts from Mixed Models",
    y = "PROMIS Upper Extremity",
    x = "Aff. Magnitude "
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


ggsave("./fig_scatter_PROMIS_v_Magnitude_intercepts.jpeg",
       plot = last_plot(),
       scale = 1,
       width = 7,
       height = 5,
       dpi = 300)




# 1. 2. np_magnitude slopes vs promis slopes
head(main_analysis_data) # contains all intercepts and slopes

ggplot(data=main_analysis_data %>%
         mutate(dx = fct_recode(dx, # renaming long variables for plotting, applies to plot only
                                "Fracture - Distal" = "Fracture, Distal Radius",
                                "Fracture - Proximal" = "Fracture, Clavicle or Proximal Humerus")), 
       aes(y=abs_slope_promis_ul, x=abs_slope_np_magnitude)) +
  geom_point(aes(col=dx, shape=dx), alpha=0.5, size=2.5) +
  stat_smooth(method="lm", se=TRUE, col="black", lty=2)+
  stat_cor(method = "pearson", label.x = 3, label.y = -4)+
  scale_color_washu()+
  scale_fill_washu()+
  scale_shape_manual(values=c(16, 17, 15, 3, 7, 8, 1))+
  scale_x_continuous(limits=c(-5, 10), breaks=c(seq(-5, 10, 2.5)))+
  scale_y_continuous(limits=c(-10, 15), breaks=c(seq(-10, 15, 5)))+
  labs(
    #title    = "Slopes from Mixed Models",
    y = "Change in PROMIS Upper Extremity",
    x = "Change in Aff. Magnitude"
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


ggsave("./fig_scatter_PROMIS_v_Magnitude_slopes.jpeg",
       plot = last_plot(),
       scale = 1,
       width = 7,
       height = 5,
       dpi = 300)




# Part 8. Full Conditional Group Models and Figure 4 --------------------------
head(Dat2)
summary(Dat2$time_numeric)

# Set contrasts globally to sum and polynomial
options(contrasts = c(unordered = "contr.sum", ordered = "contr.poly"))




# ---- Clinical Measures ----
# PROMIS - UL ----
sink("results_PROMIS_UL.txt")
cat("################### PROMIS UL - Mixed Model ###################\n")
promis_mod <- lmer( promis_ul ~ 
                      # Fixed Effects
                      time_numeric * dx + 
                      # Random Effects
                      (1 + time_numeric | participant_id), 
                    data = Dat2, REML = FALSE)
cat("--------------------------------------------------------------\n\n\n")
cat("################### Regression Table ###################\n")
cat("Note contr.sum/contr.poly used for factors; Time numeric = 0,1,2\n")
summary(promis_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("################### ANOVA Table ###################\n")
anova(promis_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("############## Estimated Marginal Means ###############\n")
# Get trends (slopes) for each dx group and test pairwise differences between them
library(emmeans)
promis_trends <- emtrends(promis_mod, 
                          trt.vs.ctrl ~ dx, # we don't want all pairwise comparisons
                          var = "time_numeric", #specify trend we want
                          adj="none", # apply no correction for multiple comparisons yet
                          ref = "Control" # everthing is compared back to the "Control" group as named in the data
                          )
cat("--------------------------------------------------------------\n\n\n")
promis_trends
cat("--------------------------------------------------------------\n\n\n")
sink()



# ACS Global ----
sink("results_ACS_global.txt")
cat("################### ACS GLOBAL - Mixed Model ###################\n")
acs_mod <- lmer(acs_globalscore ~ 
                      # Fixed Effects
                      time_numeric * dx + 
                      # Random Effects
                      (1 + time_numeric | participant_id), 
                    data = Dat2, REML = FALSE)
cat("--------------------------------------------------------------\n\n\n")
cat("################### Regression Table ###################\n")
cat("Note contr.sum/contr.poly used for factors; Time numeric = 0,1,2\n")
summary(acs_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("################### ANOVA Table ###################\n")
anova(acs_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("############### Estimated Marginal Means ##############\n")
# Get trends (slopes) for each dx group and test pairwise differences between them
acs_trends <- emtrends(acs_mod, 
                          trt.vs.ctrl ~ dx, # we don't want all pairwise comparisons
                          var = "time_numeric", #specify trend we want
                          adj="none", # apply no correction for multiple comparisons yet
                          ref = "Control" # everthing is compared back to the "Control" group as named in the data
)
cat("--------------------------------------------------------------\n\n\n")

acs_trends
cat("--------------------------------------------------------------\n\n\n")
sink()


# DASH ----
sink("results_DASH_dissym.txt")
cat("################### DASH - Mixed Model ###################\n")
dash_mod <- lmer(dash_dissym ~ 
                  # Fixed Effects
                  time_numeric * dx + 
                  # Random Effects
                  (1 + time_numeric | participant_id), 
                data = Dat2, REML = FALSE)
cat("--------------------------------------------------------------\n\n\n")

cat("################### Regression Table ###################\n")
cat("Note contr.sum/contr.poly used for factors; Time numeric = 0,1,2\n")
summary(dash_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("################### ANOVA Table ###################\n")
anova(dash_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("############### Estimated Marginal Means ##############\n")
# Get trends (slopes) for each dx group and test pairwise differences between them
dash_trends <- emtrends(dash_mod, 
                       pairwise ~ dx, # Controls do not have DASH scores
                       var = "time_numeric", #specify trend we want
                       adj="none", # apply no correction for multiple comparisons yet
                       # ref = "Control" # everthing is compared back to the "Control" group as named in the data
)
cat("--------------------------------------------------------------\n\n\n")

dash_trends

cat("--------------------------------------------------------------\n\n\n")
sink()



# MAL ----
sink("results_MAL_AOU.txt")
cat("################### MAL AOU - Mixed Model ###################\n")
mal_mod <- lmer(mal_aou ~ 
                   # Fixed Effects
                   time_numeric * dx + 
                   # Random Effects
                   (1 + time_numeric | participant_id), 
                 data = Dat2, REML = FALSE)
cat("--------------------------------------------------------------\n\n\n")

cat("################### Regression Table ###################\n")
cat("Note contr.sum/contr.poly used for factors; Time numeric = 0,1,2")
summary(mal_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("################### ANOVA Table ###################\n")
anova(mal_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("############### Estimated Marginal Means ##############\n")
# Get trends (slopes) for each dx group and test pairwise differences between them
mal_trends <- emtrends(mal_mod, 
                        pairwise ~ dx, # Controls do not have MAL scores
                        var = "time_numeric", #specify trend we want
                        adj="none", # apply no correction for multiple comparisons yet
                        # ref = "Control" # everthing is compared back to the "Control" group as named in the data
)
cat("--------------------------------------------------------------\n\n\n")

mal_trends

cat("--------------------------------------------------------------\n\n\n")
sink()




# ---- Accelerometry Measures ----
# NP Magnitude ----
sink("results_NP_Magnitude.txt")
cat("################### NP Magnitude - Mixed Model ###################\n")
mag_mod <- lmer(np_magnitude ~ 
                  # Fixed Effects
                  time_numeric * dx + 
                  # Random Effects
                  (1 + time_numeric | participant_id), 
                data = Dat2, REML = FALSE)
cat("--------------------------------------------------------------\n\n\n")

cat("################### Regression Table ###################\n")
cat("Note contr.sum/contr.poly used for factors; Time numeric = 0,1,2\n")
summary(mag_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("################### ANOVA Table ###################\n")
anova(mag_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("############### Estimated Marginal Means ##############\n")
# Get trends (slopes) for each dx group and test pairwise differences between them
mag_trends <- emtrends(mag_mod, 
                       trt.vs.ctrl ~ dx, # we don't want all pairwise comparisons
                       var = "time_numeric", #specify trend we want
                       adj="none", # apply no correction for multiple comparisons yet
                       ref = "Control" # everthing is compared back to the "Control" group as named in the data
)
cat("--------------------------------------------------------------\n\n\n")

mag_trends

cat("--------------------------------------------------------------\n\n\n")
sink()



# NP Variability ----
sink("results_NP_Magnitude_SD.txt")
cat("################### NP Mag. SD - Mixed Model ###################\n")
var_mod <- lmer(np_magnitude_sd ~ 
                  # Fixed Effects
                  time_numeric * dx + 
                  # Random Effects
                  (1 + time_numeric | participant_id), 
                data = Dat2, REML = FALSE)
cat("--------------------------------------------------------------\n\n\n")

cat("################### Regression Table ###################\n")
cat("Note contr.sum/contr.poly used for factors; Time numeric = 0,1,2")
summary(var_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("################### ANOVA Table ###################\n")
anova(var_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("############### Estimated Marginal Means ##############\n")
# Get trends (slopes) for each dx group and test pairwise differences between them
var_trends <- emtrends(var_mod, 
                       trt.vs.ctrl ~ dx, # we don't want all pairwise comparisons
                       var = "time_numeric", #specify trend we want
                       adj="none", # apply no correction for multiple comparisons yet
                       ref = "Control" # everthing is compared back to the "Control" group as named in the data
)

cat("--------------------------------------------------------------\n\n\n")
var_trends
cat("--------------------------------------------------------------\n\n\n")
sink()



# NP Time ----
sink("results_NP_Time.txt")
cat("################### NP TIME - Mixed Model ###################\n")
time_mod <- lmer(np_time ~ 
                  # Fixed Effects
                  time_numeric * dx + 
                  # Random Effects
                  (1 + time_numeric | participant_id), 
                data = Dat2, REML = FALSE)
cat("--------------------------------------------------------------\n\n\n")

cat("################### Regression Table ###################\n")
cat("Note contr.sum/contr.poly used for factors; Time numeric = 0,1,2\n")
summary(time_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("################### ANOVA Table ###################\n")
anova(time_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("############### Estimated Marginal Means ##############\n")
# Get trends (slopes) for each dx group and test pairwise differences between them
time_trends <- emtrends(time_mod, 
                       trt.vs.ctrl ~ dx, # we don't want all pairwise comparisons
                       var = "time_numeric", #specify trend we want
                       adj="none", # apply no correction for multiple comparisons yet
                       ref = "Control" # everthing is compared back to the "Control" group as named in the data
)

cat("--------------------------------------------------------------\n\n\n")
time_trends
cat("--------------------------------------------------------------\n\n\n")
sink()



# NP Only Time ----
sink("results_NP_Only_Time.txt")
cat("################### NP ONLY TIME - Mixed Model ###################\n")
timeOnly_mod <- lmer(np_only_time ~ 
                   # Fixed Effects
                   time_numeric * dx + 
                   # Random Effects
                   (1 + time_numeric | participant_id), 
                 data = Dat2, REML = FALSE)
cat("--------------------------------------------------------------\n\n\n")

cat("################### Regression Table ###################\n")
cat("Note contr.sum/contr.poly used for factors; Time numeric = 0,1,2\n")
summary(timeOnly_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("################### ANOVA Table ###################\n")
anova(timeOnly_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("############### Estimated Marginal Means ##############\n")
# Get trends (slopes) for each dx group and test pairwise differences between them
timeOnly_trends <- emtrends(timeOnly_mod, 
                        trt.vs.ctrl ~ dx, # we don't want all pairwise comparisons
                        var = "time_numeric", #specify trend we want
                        adj="none", # apply no correction for multiple comparisons yet
                        ref = "Control" # everthing is compared back to the "Control" group as named in the data
)

cat("--------------------------------------------------------------\n\n\n")
timeOnly_trends
cat("--------------------------------------------------------------\n\n\n")
sink()


# Use Ratio ----
sink("results_UseRatio.txt")
cat("################### USE RATIO - Mixed Model ###################\n")
cat("--------------------------------------------------------------\n\n\n")
useRatio_mod <- lmer(use_ratio ~ 
                       # Fixed Effects
                       time_numeric * dx + 
                       # Random Effects
                       (1 + time_numeric | participant_id), 
                     data = Dat2, REML = FALSE)
cat("################### Regression Table ###################\n")
cat("Note contr.sum/contr.poly used for factors; Time numeric = 0,1,2\n")
summary(useRatio_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("################### ANOVA Table ###################\n")
anova(useRatio_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("############### Estimated Marginal Means ##############\n")
# Get trends (slopes) for each dx group and test pairwise differences between them
useRatio_trends <- emtrends(useRatio_mod, 
                            trt.vs.ctrl ~ dx, # we don't want all pairwise comparisons
                            var = "time_numeric", #specify trend we want
                            adj="none", # apply no correction for multiple comparisons yet
                            ref = "Control" # everthing is compared back to the "Control" group as named in the data
)

cat("--------------------------------------------------------------\n\n\n")
useRatio_trends
cat("--------------------------------------------------------------\n\n\n")
sink()



# Variation Ratio ----
sink("results_VariationRatio.txt")
cat("################### VAR. RATIO - Mixed Model ###################\n")
varRatio_mod <- lmer(variation_ratio ~ 
                       # Fixed Effects
                       time_numeric * dx + 
                       # Random Effects
                       (1 + time_numeric | participant_id), 
                     data = Dat2, REML = FALSE)
cat("--------------------------------------------------------------\n\n\n")

cat("################### Regression Table ###################\n")
cat("Note contr.sum/contr.poly used for factors; Time numeric = 0,1,2\n")
summary(varRatio_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("################### ANOVA Table ###################\n")
anova(varRatio_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("############### Estimated Marginal Means ##############\n")
# Get trends (slopes) for each dx group and test pairwise differences between them
varRatio_trends <- emtrends(varRatio_mod, 
                            trt.vs.ctrl ~ dx, # we don't want all pairwise comparisons
                            var = "time_numeric", #specify trend we want
                            adj="none", # apply no correction for multiple comparisons yet
                            ref = "Control" # everthing is compared back to the "Control" group as named in the data
)

cat("--------------------------------------------------------------\n\n\n")
varRatio_trends
cat("--------------------------------------------------------------\n\n\n")
sink()



# PC1 ----
sink("results_PC1.txt")
cat("################### PC1 - Mixed Model ###################\n")
PC1_mod <- lmer(PC1 ~ 
                       # Fixed Effects
                       time_numeric * dx + 
                       # Random Effects
                       (1 + time_numeric | participant_id), 
                     data = Dat2, REML = FALSE)
cat("--------------------------------------------------------------\n\n\n")

cat("################### Regression Table ###################\n")
cat("Note contr.sum/contr.poly used for factors; Time numeric = 0,1,2\n")
summary(PC1_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("################### ANOVA Table ###################\n")
anova(PC1_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("############### Estimated Marginal Means ##############\n")
# Get trends (slopes) for each dx group and test pairwise differences between them
PC1_trends <- emtrends(PC1_mod, 
                            trt.vs.ctrl ~ dx, # we don't want all pairwise comparisons
                            var = "time_numeric", #specify trend we want
                            adj="none", # apply no correction for multiple comparisons yet
                            ref = "Control" # everthing is compared back to the "Control" group as named in the data
)
cat("--------------------------------------------------------------\n\n\n")
PC1_trends
cat("--------------------------------------------------------------\n\n\n")
sink()



# PC2 ----
sink("results_PC2.txt")
cat("################### PC2 - Mixed Model ###################\n")
PC2_mod <- lmer(PC2 ~ 
                  # Fixed Effects
                  time_numeric * dx + 
                  # Random Effects
                  (1 + time_numeric | participant_id), 
                data = Dat2, REML = FALSE)
cat("--------------------------------------------------------------\n\n\n")

cat("################### Regression Table ###################\n")
cat("Note contr.sum/contr.poly used for factors; Time numeric = 0,1,2\n")
summary(PC2_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("################### ANOVA Table ###################\n")
anova(PC2_mod)
cat("--------------------------------------------------------------\n\n\n")

cat("############### Estimated Marginal Means ##############\n")
# Get trends (slopes) for each dx group and test pairwise differences between them
PC2_trends <- emtrends(PC2_mod, 
                       trt.vs.ctrl ~ dx, # we don't want all pairwise comparisons
                       var = "time_numeric", #specify trend we want
                       adj="none", # apply no correction for multiple comparisons yet
                       ref = "Control" # everthing is compared back to the "Control" group as named in the data
)
cat("--------------------------------------------------------------\n\n\n")
PC2_trends
cat("--------------------------------------------------------------\n\n\n")
sink()






# Figure 4 Plot of Affected Magnitude ------------------------------------------
# 1. Define evaluated time points 
# 
time_grid <- seq(
  from = min(Dat2$time_numeric, na.rm = TRUE),
  to   = max(Dat2$time_numeric, na.rm = TRUE),
  length.out = 3
)

# 2. Extract Estimated Marginal Means across time points
emm_data <- emmeans(mag_mod, ~ dx * time_numeric, at = list(time_numeric = time_grid)) %>%
  as.data.frame()


# add categorical time for plotting
emm_data <- emm_data %>% 
  mutate(time = factor(ifelse(time_numeric==0, "Time 1",
                              ifelse(time_numeric==1, "Time 2",
                                     "Time 3")))) %>% 
  arrange(dx, time)

# 3. Create Figure 4
ggplot(data=emm_data %>% 
         mutate(dx = fct_recode(dx, # renaming long variables for plotting, applies to plot only
                                "Fracture - Distal" = "Fracture, Distal Radius",
                                "Fracture - Proximal" = "Fracture, Clavicle or Proximal Humerus")), 
       aes(x = time, y = emmean, color = dx, fill = dx)) +
  # 95% Confidence Interval Ribbons (translucent)
  geom_ribbon(aes(ymin = lower.CL, ymax = upper.CL, group=dx), alpha = 0.15, color = NA) +
  # Estimated mean trajectories
  geom_line(aes(group=dx), linewidth = 1) +
  # Estimated mean points
  geom_point(aes(shape=dx), size = 3) +
  # Custom color palettes (replace with your exact hex codes from Figs 2B/2C if applicable)
  scale_color_washu()+
  scale_fill_washu()+
  scale_shape_manual(values=c(16, 17, 15, 3, 7, 8, 1))+
  # Labels and publication-ready formatting
  labs(
    x = NULL,
    y = "Aff. Magnitude",
    #title = "Estimated Marginal Means by Condition"
  ) +
  theme_washu_bw()+
  theme(axis.text.y=element_text(size=14),
        axis.text.x=element_text(size=14, angle=45, hjust=1, face="bold"), 
        legend.text=element_text(size=12),
        legend.title=element_text(size=12, face="bold"),
        axis.title=element_text(size=14, face="bold"),
        plot.title=element_text(size=14, face="bold", hjust=0),
        panel.grid.minor = element_blank(),
        strip.text = element_text(size=14, face="bold"),
        legend.position = "right")


ggsave("./fig_emTrends_Magnitude_byDx.jpeg",
       plot = last_plot(),
       scale = 1,
       width = 7,
       height = 4,
       dpi = 300)









################################################################################
# Part 9: MDC for Accel Variables in the Control Group ------------------------
################################################################################

colnames(Dat2)
# we want to calculate MDCs for the following:
var_names <- c("np_magnitude", "np_time",  "np_magnitude_sd",
               "np_only_time", "use_ratio", "variation_ratio",
               "simple_magnitude_ratio")

#Models ----
cat("################### NP Magnitude - MDC ###################\n")
mag_ctl <- lmer(np_magnitude ~ 
                  # Fixed Effects
                  time_numeric + 
                  # Random Effects
                  (1 + time_numeric || participant_id), # forced to be orthogonal for this model due to boundary warning
                data = Dat2 %>% filter(dx=="Control"), 
                REML = TRUE)
mag_ctl

cat("################### NP Time - MDC ###################\n")
time_ctl <- lmer(np_time ~ 
                  # Fixed Effects
                  time_numeric + 
                  # Random Effects
                  (1 + time_numeric | participant_id),
                data = Dat2 %>% filter(dx=="Control"), 
                REML = TRUE)
time_ctl

cat("################### NP Magnitude SD - MDC ###################\n")
var_ctl <- lmer(np_magnitude_sd ~ 
                   # Fixed Effects
                   time_numeric + 
                   # Random Effects
                   (1 + time_numeric | participant_id),
                 data = Dat2 %>% filter(dx=="Control"), 
                 REML = TRUE)
var_ctl

cat("################### NP Only Time - MDC ###################\n")
onlyTime_ctl <- lmer(np_only_time ~ 
                  # Fixed Effects
                  time_numeric + 
                  # Random Effects
                  (1 + time_numeric || participant_id), # orthogonal to avoid boundary
                data = Dat2 %>% filter(dx=="Control"), 
                REML = TRUE)
onlyTime_ctl

cat("################### Use Ratio - MDC ###################\n")
useRatio_ctl <- lmer(use_ratio ~ 
                       # Fixed Effects
                       time_numeric + 
                       # Random Effects
                       (1 + time_numeric || participant_id), # orthogonal to avoid boundary
                     data = Dat2 %>% filter(dx=="Control"), 
                     REML = TRUE)
useRatio_ctl

cat("################### Variation Ratio - MDC ###################\n")
varRatio_ctl <- lmer(variation_ratio ~ 
                       # Fixed Effects
                       time_numeric + 
                       # Random Effects
                       (1 + time_numeric || participant_id), # orthogonal to avoid boundary
                     data = Dat2 %>% filter(dx=="Control"), 
                     REML = TRUE)
varRatio_ctl

cat("################### Magnitude Ratio - MDC ###################\n")
magRatio_ctl <- lmer(simple_magnitude_ratio ~ 
                       # Fixed Effects
                       time_numeric + 
                       # Random Effects
                       (1 + time_numeric || participant_id), # orthogonal to avoid boundary
                     data = Dat2 %>% filter(dx=="Control"), 
                     REML = TRUE)
magRatio_ctl





# function to extract variance components and calculate MDC ----
extract_var_components <- function(model_list) {
  
  extract_single <- function(model, model_name) {
    # Extract VarCorr data frame
    vc_df <- as.data.frame(VarCorr(model))
    
    # Extract Standard Deviations (sdcor)
    sd_int   <- vc_df$sdcor[vc_df$var1 == "(Intercept)" & is.na(vc_df$var2)]
    sd_slope <- vc_df$sdcor[vc_df$var1 == "time_numeric" & is.na(vc_df$var2)]
    sd_res   <- sigma(model)
    
    # Defaults if a component is missing
    sd_int   <- ifelse(length(sd_int) == 0, 0, sd_int)
    sd_slope <- ifelse(length(sd_slope) == 0, 0, sd_slope)
    
    tibble::tibble(
      outcome       = model_name,
      sd_intercept  = sd_int,
      sd_slope      = sd_slope,
      sd_residual   = sd_res,
      var_intercept = sd_int^2,
      var_slope     = sd_slope^2,
      var_residual  = sd_res^2
    )
  }
  
  purrr::imap_dfr(model_list, extract_single)
}



# Create a named list of your control models
control_models <- list(
  "NP Magnitude"    = mag_ctl,
  "NP Time"         = time_ctl,
  "NP Magnitude SD" = var_ctl,
  "NP Only Time"    = onlyTime_ctl,
  "Use Ratio"       = useRatio_ctl,
  "Variation Ratio" = varRatio_ctl,
  "Magnitude Ratio" = magRatio_ctl
)


# extract components and calculate MDC
# 1. Extract variance components
var_table <- extract_var_components(control_models)

# 2. Add SD_diff and MDC95 for custom time intervals (delta_t) using mutate()
mdc_results <- var_table %>%
  mutate(
    # Example: 1-week interval (delta_t = 1/6); 1-day interval (delta_t = 1/(6*7))
    sd_diff_1day   = sqrt(2 * var_residual + ((1/(6*7)) * sd_slope)^2),
    mdc95_1day     = 1.96 * sd_diff_1day,
    
    # Example: 1.5 months = 1-step interval (delta_t = 1)
    sd_diff_1step = sqrt(2 * var_residual + (1 * sd_slope)^2),
    mdc95_1step   = 1.96 * sd_diff_1step,
    
    # Example: 3 months = 2-step interval (delta_t = 2)
    sd_diff_2step = sqrt(2 * var_residual + (2 * sd_slope)^2),
    mdc95_2step   = 1.96 * sd_diff_2step
    
  )

# check values against models:
var_table 
mdc_results

write.csv(mdc_results, "./results_accel_MDCs.csv")
