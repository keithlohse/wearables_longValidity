# wearables_longValidity
Data management and analysis scripts for the longitudinal validity project for the Wearables R37 (PI: Lang)

The repository contains 8 total scripts, with 7 critical to the current pipeline 
and one preserved for transparency/recording. 

* Script 01: General Data Cleaning

* Script 02: Formatting of Accelerometer Data (not from REDCAP)

* Script 03: Formatting of Survey Data (from REDCAP)

* Script 04: Formatting of Demographic Data

* Script 05: Merging Cleaned Data (Accel, Survey, and Demographic)

* Script 06: Multivariate Mixed Effect Models for Every CLINICAL - ACCEL variable pair using nlme. 
In our previous analyses (see below) we applied a "two-tiered" modeling approach with which we 
fit univariate longitudinal models for every CLINICAL or ACCEL variable and then extracted the 
BLUPS for each person to calculate slope-slope or intercept-intercept correlations. However, as 
critiqued by a reviewer, this treats the slopes and intercept as directly measured quantities 
(which they are not) and therefor bias to narrow confidence intervals. Instead, we now correctly
model the correlation/covariance in multivariate models for every variable pair in two analyses:
    1. Our primary analysis that includes controls to get intercepts/slopes across the full 
    spectrum of impairment (e.g., across the full spectrum of impairment, do slopes for ACCEL 
    variable agree with slopes for CLINICAL variable?)
    2. A secondary analysis that excludes controls and uses fixed effects of diagnosis group so 
    that slopes and intercepts are relative to ones own group (e.g, given diagnosis X, does the 
    slope for ACCEL variable agree with the slope for CLINICAL varialbe?)

* Script 07: Visualizing and Exporting Results. Using the outputs from Script 06 as inputs,
this script includes code for generating the figures in the manuscript, suppplemental figures, 
and exporting the results for each multivariate model (TOTAL and WITHIN group models) including 
covariance matrixes, ANOVA tables, and post-hoc tests comparing diagnosis groups at each time point.


* Script 06 (OLD): Not Needed for Current Pipeline: In order to previous or initial approach
this script fits univariate mixed effect models 


