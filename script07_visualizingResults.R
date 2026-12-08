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
library(lme4)
library(lmerTest)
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



