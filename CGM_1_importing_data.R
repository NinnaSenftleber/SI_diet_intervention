 
##################################################################################################################
##################################################################################################################
########################################     Importing CGM data files ### ########################################
##################################################################################################################
##################################################################################################################

# 1. All datasets are imported and altered to fit the IGLU package
# 2. All datasets combined (rbind)
# 3. Data merged with info on dates for each dietary period
# 4. Data saved


library(readxl)
library(tidyverse)
library(chron)
library(data.table)
library(dplyr)
library(lubridate)
library(tidyr)
library(iglu)

# https://cran.r-project.org/web/packages/iglu/iglu.pdf
# https://rdrr.io/cran/iglu/man/mage.html 



####################################################################################################
#################### Function for reading in data and
#################### handling date and time variables so it fits the IGLU package:
####################################################################################################

readCGM <- function(path)
  {
  data <- read.csv(path, skip=2,header=T)

    # make ID column
    data$id <- paste(substr(path,81,85)) ## use the first 4 characters from the file name, i.e. character no. 81-84 in path
  
  # Keep only relevant columns and name them to fit the iglu package:
  data <- data[,c("id","Device.Timestamp","Historic.Glucose.mmol.L")]
  data <- rename(data, gl = Historic.Glucose.mmol.L)
  data <- rename(data, time = Device.Timestamp)
  
  # change time column to proper time like the example:
  data$time <- paste(data$time,":00",sep="")
  data$time <- as.POSIXct(data$time, format = "%d-%m-%Y %H:%M:%S", tz = "UTC")   # UTC: standard time zone with no daylight savings. 
  data
  }


####################################################################################################
########################################   Read all data ###########################################
####################################################################################################

SIM01 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM01_glucose.csv")
SIM02 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM02_glucose_14-3-2023.csv")
SIM03 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM03_glucose_14-3-2023.csv")
SIM04 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM04_glucose_14-3-2023.csv")
SIM05 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM05_glucose_20-3-2023.csv")
SIM06 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM06_glucose_14-3-2023.csv")
SIM07 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM07_glucose_14-3-2023.csv")
SIM08 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM08_glucose_14-3-2023.csv")
SIM09 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM09_glucose_20-3-2023.csv")
SIM10 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM10_glucose_20-3-2023.csv")

SIM12 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM12_glucose_20-3-2023.csv")
SIM13 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM13_glucose_20-3-2023.csv")

SIM15 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM15_glucose_14-3-2023.csv")
SIM16 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM16_glucose_14-3-2023.csv")

SIM18 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM18_glucose_14-3-2023.csv")
SIM19 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM19_glucose_20-3-2023.csv")
SIM20 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM20_glucose_14-3-2023.csv")
SIM21 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM21_glucose_14-3-2023.csv")
SIM22 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM22_glucose_20-3-2023.csv")
SIM23 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM23_glucose_20-3-2023.csv")
SIM24 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM24_glucose_20-3-2023.csv")
SIM25 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM25_glucose_14-3-2023.csv")

SIM27 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM27_glucose_20-3-2023.csv")
SIM28 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM28_glucose_14-3-2023.csv")
SIM29 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM29_glucose_20-3-2023.csv")
SIM30 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM30_glucose_20-3-2023.csv")
SIM31 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM31_glucose_20-3-2023.csv")
SIM32 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM32_glucose_14-3-2023.csv")
SIM33 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM33_glucose_20-3-2023.csv")

SIM35 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM35_glucose_14-3-2023.csv")
SIM36 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM36_glucose_14-3-2023.csv")
SIM37 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM37_glucose_20-3-2023.csv")
SIM38 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM38_glucose_20-3-2023.csv")
SIM39 <- readCGM("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/SIM39_glucose_14-3-2023.csv")


################################################################################################################################ 

### gather all datasets

allcgm <- rbind(SIM01, SIM02, SIM03, SIM04, SIM05, SIM06, SIM07, SIM08, SIM09, SIM10,
                       SIM12, SIM13,        SIM15, SIM16,        SIM18, SIM19, SIM20,
                SIM21, SIM22, SIM23, SIM24, SIM25,        SIM27, SIM28, SIM29, SIM30,
                SIM31, SIM32, SIM33,        SIM35, SIM36, SIM37, SIM38, SIM39) 


################################################################################################################################
#### merge with info on dates on diets:
################################################################################################################################

# import date data:
date_diets <- read_excel("L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/diverse/Dates_on_diets_overview.xlsx", sheet="Diets")

head(date_diets$Date)
head(date_diets)
date_diets <- rename(date_diets, id = ID)

# make a column in cgm data and date_diets with only the date (no time or time = 00:00 like in date_diets) so 
# the two datasets can be merged on id and date
allcgm$Date <- as.Date(allcgm$time)
date_diets$Date <- as.Date(date_diets$Date)

# check intersection between dates and ID:
length(unique(date_diets$id)) # 34
length(unique(allcgm$id)) # 34
length(unique(date_diets$Date)) # 47
length(intersect(date_diets$Date,allcgm$Date)) # 47   (OBS: there are more dates in cgm data due to start and end dates not part of the intervention)

##### Merge datasets:
cgm_diet <- merge(allcgm,date_diets,by=c("id","Date"), all.x=T) 
nrow(allcgm)
nrow(date_diets)
nrow(cgm_diet)

head(cgm_diet)  

########## tjekker om de dage der har missing p? diet er korrekte i at have NA (dvs. dage vi ikke skal bruge) ################
# dates from cgm that are not found in diet overview (i.e. starting day and end day of the CGM period, where they were not on a diet)
not_in_diet <- cgm_diet[is.na(cgm_diet$Diet),]
# taking only unique dates, as there are many rows w. NA on diet as the starting and ending days are with NA on diet:
not_in_diet_uniquedates <- not_in_diet[!duplicated(not_in_diet[c('id','Date')]),]

# have checked these days and they are correctly the days where the participants are not on an intervention diet nor on wash out (i.e. it's start and ending days of the CGM)
# --> these days can be removed from the data

###### Remove days with missing diet, as we are not going to use these (starting and ending days):

cgm_diet <- cgm_diet[!is.na(cgm_diet$Diet),]
nrow(cgm_diet)

# number of observations per individual: - IDs removed from public code
table(cgm_diet$id)
# --> individuals with more or less than 96*13=1248 observations:
# SIMXX 1249 - NAs inserted due to disattached sensor and for one hour there is 1 extra observation (the one overlapping w. new sensor)
# SIMXX 1344 - had an extra WO day --> 14*96 = 1344
# SIMXX 1249 - NAs inserted due to disattached sensor and for one hour there is 1 extra observation (the one overlapping w. new sensor)
# SIMXX 1249 - NAs inserted due to disattached sensor and for one hour there is 1 extra observation (the one overlapping w. new sensor)
# SIMXX: 1148 - 1 day less on WO + sensor stopped recording 22:54:00 (12*96=1152, so last 4 measurements lacking)
# SIMXX: 1249 - NAs inserted due to disattached sensor and for one hour there is 1 extra observation (the one overlapping w. new sensor)
# SIMXX: 1344 - had an extra WO day --> 14*96 = 1344
# SIMXX: 607: - drop out early




#########################################################################################################################
#########################                     saving the data                                   #########################
#########################################################################################################################

write.csv(cgm_diet, file = "L:/LovbeskyttetMapper/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/all_cgm_wDiet_mmol_L.csv")



