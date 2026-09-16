# Wearables R37 Data Flow Pipeline
# Script 05: Mering All Cleaned Datasets (Accels, Surveys, Demography)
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


# Import the Various Data files from the Exports Folder----
list.files("./exports/")

load_my_data <- function() {
  message("Please select your CSV data file.")
  file_path <- file.choose()
  read.csv(file_path, header=TRUE, stringsAsFactors = TRUE)
}


# Import cleaned demographic data:
DEMO <- load_my_data()

# DEMO=read.csv("./exports/data_demographicBaseline_2025-05-30.csv",
#               header=TRUE, stringsAsFactors = TRUE)

# Import formatted survey data:
SURVEY <- load_my_data()

# SURVEY=read.csv("./exports/data_surveyFormatted_2025-05-30.csv",
#               header=TRUE, stringsAsFactors = TRUE)

# Import aggregated accelerometry data:
ACCEL <- load_my_data()

# ACCEL=read.csv("./exports/data_accelAggregated_2025-05-30.csv",
#                 header=TRUE, stringsAsFactors = TRUE)


# Merging Datasets Together ----
# merge only by participant ID, as demo data only have baseline
MERGED <- merge(x=DEMO %>% select(-redcap_event_name), 
                y=SURVEY, 
                by=c("participant_id", "site")) %>%
  relocate(participant_id, redcap_event_name)

# merge by participant ID and redcap event, so that SURVEY data and ACCEL data align
MERGED <- merge(x=MERGED, y=ACCEL, by=c("participant_id", "redcap_event_name", "site")) 




# Exporting the Combined Data ----
# check working directory
getwd()
list.files()

write.csv(MERGED, paste("./exports/data_allCleanCombined_", Sys.Date(), ".csv", sep=""), 
          row.names=FALSE)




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



# Export Overall Table 1 ----
table1_overall <- create_table1(MERGED %>% 
                filter(redcap_event_name=="T0") %>% 
                select(-participant_id, -redcap_event_name))


list.files()

write.csv(table1_overall, paste("./exports/table1_overall_", Sys.Date(), ".csv", sep=""), 
          row.names=FALSE)




# Create Table 1 by Diagnosis ----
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
table1_by_group <- create_grouped_table1(MERGED %>% 
                                  filter(redcap_event_name=="T0") %>% 
                                  select(-participant_id, -redcap_event_name),
                                  group_var = "dx")


list.files()

write.csv(table1_by_group, paste("./exports/table1_by_group_", Sys.Date(), ".csv", sep=""), 
          row.names=FALSE)

