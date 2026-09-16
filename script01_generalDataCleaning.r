# Wearables R37 Data Flow Pipeline
# Script 01: General Data Cleaning from REDCAP
# Author: Keith Lohse, PhD, PStat
# Date: 2025-09-30

# Setting up the Workspace ----
#Clear existing data and graphics
rm(list=ls())
graphics.off()
# Load libraries 
library(Hmisc); library(tidyverse)

# Set working directory to Box folder ----
# Need to set a final location for raw data to be saved
# manually set working directory
# setwd("C:/Users/kelop/Box/LangLab/WearableSensorsForULRehab/WU_Only_WearableSensorsForULRehab/DataAnalysisPiplineScripts")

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

# Import the data from rawDAta_fromRedcap folder ----
list.files()

load_my_data <- function() {
  message("Please select your CSV data file.")
  file_path <- file.choose()
  read.csv(file_path, header=TRUE, stringsAsFactors = TRUE, na.strings="")
}

# first we will import the LABELED, converting strings to factors:
DATA <- load_my_data()

# Hard coded import labeled data:
#DATA=read.csv("WearableSensorsForUL-WearablesDataPipelin_DATA_LABELS_2025-05-30_1206.csv",
#              header=TRUE, stringsAsFactors = TRUE, na.strings="")
# we need to set na.strings="" for R to correctly recognize the missing values in strings
# however, REDCAP does not format the labelled data names the way we want, 
# so we will replace those names with the variable names from the unlabelled data:

# select unlabeled data:
UNLABELLED <- load_my_data()

# Hard coded import of unlabeled data:
#UNLABELLED=read.csv("WearableSensorsForUL-WearablesDataPipelin_DATA_2025-05-30_1206.csv",
#                    header=TRUE)

colnames(DATA) <- colnames(UNLABELLED)

# no longer needed, we can remove the unlabelled data: 
rm("UNLABELLED")




# Filter out subjects who withdrew ----
# These participants should already be removed from REDCAP:
summary(as.factor(DATA$include))
# ... but just in case we will still filter out any who should not be included (==0)
DATA <- DATA %>% group_by(participant_id) %>%
  fill(include, .direction=c("down")) %>%
  filter(include=="Yes")

summary(as.factor(DATA$include))

# Filling in Static Variables ----
# define static variables:
static_vars = c("site",
                "include",
                "includewhy",
                "completestudy",
                "dx",
                "studycompvisits___4",
                "studycompvisits___0",
                "studycompvisits___1",
                "studycompvisits___2",
                "studycompvisits___3",
                "sex",
                "ethnicity",
                "race",
                "employment",
                "living_status",
                "dominant_side",
                "heght_feet",
                "height_inches",
                "weight",
                "years_symp",
                "months_symp",
                "days_symp",	
                "affside", 
                "agebase",
                "aget1",	
                "aget2")

DATA <- DATA %>% group_by(participant_id) %>%
  fill(all_of(static_vars), .direction=c("down")) %>% # fill static variables
  rename(height_feet=heght_feet) %>%
  mutate(height_m = height_feet*0.3048 + height_inches*0.0254,# convert imperial units to metric
         weight_kg = weight*0.453592, # convert imperial units to metric
         redcap_event_name = fct_recode(redcap_event_name,
                                        T0 = "Baseline")) %>% 
  arrange(participant_id, redcap_event_name) %>%
  ungroup()
  
hist(DATA$height_m)
hist(DATA$weight_kg)
summary(DATA$dx)
  
# Exporting the Cleaned Data ----
# check working directory
getwd()
list.files()

write.csv(DATA, paste("./exports/data_Cleaned_", Sys.Date(), ".csv", sep=""), 
          row.names=FALSE)


