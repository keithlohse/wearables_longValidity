# Wearables R37 Data Flow Pipeline
# Script 04: Formatting Demographic Data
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
DEMO <- load_my_data()

# DEMO=read.csv("./exports/data_Cleaned_2025-05-30.csv",
#               header=TRUE, stringsAsFactors = TRUE)


colnames(DEMO)
DEMO <- DEMO %>% select(participant_id, redcap_event_name, site,
                        dx:aget2, # selecting all "demographic" before "survey" variables start
                        height_m, weight_kg # making sure we get metric height and weight as well
                        )

# Reducing the data to One Row (Baseline) per Person ----
# Because these demographic variables are static, we only need to measure them 
# at enrollment/baseline

DEMO <- DEMO %>% 
  group_by(participant_id) %>%
  filter(redcap_event_name == "T0")


# Exporting the Reduced Demographic Data ----
# check working directory
getwd()
setwd("./exports/")
list.files()

write.csv(DEMO, paste("./data_demographicBaseline_", Sys.Date(), ".csv", sep=""), 
          row.names=FALSE)


