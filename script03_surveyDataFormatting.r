# Wearables R37 Data Flow Pipeline
# Script 03: Formatting/Aggregating Survey Data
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
SURVEY <- load_my_data()

# SURVEY=read.csv("./exports/data_Cleaned_2025-05-30.csv",
#               header=TRUE, stringsAsFactors = TRUE)


colnames(SURVEY)
SURVEY <- SURVEY %>% select(participant_id, redcap_event_name, site,
                  cmi_tot_index:uewds10 # selecting all "survey" variables from end of demographics to beginning of accel data
                  )


# Separating the LONG and WIDE format data -----
# Given how the survey data needed to be set up in REDCAP, some survey data are in 
# long format, varying by REDCAP event name, but others in wide format, indicated 
# _t0 (baseline), _t1, and t2.

# We need to transform these two different sets of data separately, and then
# knit them back together in a single long format dataset. 

colnames(SURVEY)
# everything ending in _t0, _t1, or _t2, will go into the WIDE data frame
# everything else can stay in the long format, SURVEY data frame
wide_vars <- c("eq_mobility_hs_t0", "eq_mobility_hs_t1", "eq_mobility_hs_t2",
               "eq_selfcare_hs_t0", "eq_selfcare_hs_t1", "eq_selfcare_hs_t2",
               "eq_activities_hs_t0", "eq_activities_hs_t1", "eq_activities_hs_t2",
               "eq_pain_hs_t0", "eq_pain_hs_t1", "eq_pain_hs_t2",
               "eq_anxiety_hs_t0", "eq_anxiety_hs_t1", "eq_anxiety_hs_t2",
               "acs_globalscore_t0", "acs_globalscore_t1", "acs_globalscore_t2",
               "mal_aou_t0", "mal_aou_t1", "mal_aou_t2",
               "dash_dissym_t0", "dash_dissym_t1", "dash_dissym_t2",
               "acs_iadlscore_t0", "acs_iadlscore_t1", "acs_iadlscore_t2",
               "acs_perret_t0", "acs_perret_t1", "acs_perret_t2")

# Separate Wide Format Variables based on list above
WIDE <- SURVEY %>% 
  select(participant_id, redcap_event_name, site,
         all_of(wide_vars))


# Remove wide format variables to keep long format variables in SURVEY
SURVEY <- SURVEY %>% 
  select(participant_id, redcap_event_name, site,
         !(wide_vars))



# Reshaping the WIDE format data into LONG format data ----
head(WIDE)

LONG <- WIDE %>%
  pivot_longer(
    cols = ends_with(c("_t0", "_t1", "_t2")),
    names_to = c(".value", "timepoint"),
    names_pattern = "^(.*)_([^_]+)$"
    # ^(.*): regex to capture everything up to the last underscore.
    # ([^_]+)$: Captures the final part after the underscore (e.g., t0, t1, or t2).
  ) %>%
  mutate(timepoint=factor(timepoint),
         timepoint = fct_recode(timepoint, T0="t0", T1="t1", T2="t2")) %>% # recode Timepoint to match event name
  filter(redcap_event_name == timepoint) %>% # keep only those rows where redcap_event_name == timepoint 
  select(-timepoint ) # timepoint can now be removed because it is redundant with redcap_event_name
  
head(LONG)  

# Merging the two LONG format datasets back together ----
MERGED <- merge(x=SURVEY, y=LONG, by=c("participant_id", "redcap_event_name", "site"))

# check data type for different variables
str(MERGED)



# Exporting the Formatted Survey Data ----
# check working directory
getwd()
list.files()

write.csv(MERGED, paste("./exports/data_surveyFormatted_", Sys.Date(), ".csv", sep=""), 
          row.names=FALSE)


