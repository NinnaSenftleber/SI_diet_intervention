
#########################################################################################################################
#########################################################################################################################
#####################    Calculation of glucose measures and statistical analyses of these###############################
#########################################################################################################################
#########################################################################################################################

# 4. Data split in 3: 1 with Greenlandic (GL) diet, 1 med washout (WO), 1 with Western/Danish (DK) diet.
# 5. iglu function run on each dataset
# 6. results (CV etc) saved as a dataframe
# 7. results merged into 1 dataframe
# 8. Result df  merged with participant info, inkl. BMI
# 9. Statistical analyses

library(tidyverse)
library(chron)
library(data.table)
library(dplyr)
library(lubridate)
library(tidyr)
library(iglu)
library(Epi)
library(dplyr)
library(lubridate)
library(ggplot2)
library(ggpubr)
library(lme4)


#########################################################################################################################
########   Read in data

cgm_diet <- read.csv("L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/all_cgm_wDiet_mmol_L.csv",header=T)

cgm_diet$time <- as.POSIXct(cgm_diet$time, format = "%Y-%m-%d %H:%M:%S", tz = "UTC")   # UTC: standard time zone with no daylight savings. 



#########################################################################################################################
######################### Data split in 3 DFs: GL diet, WO, DK diet.  #########################
#########################################################################################################################

table(cgm_diet$Diet, useNA = "always")

DKdiet <- cgm_diet[cgm_diet$Diet %in% "DK",]
GLdiet <- cgm_diet[cgm_diet$Diet %in% "GL",]
WOdiet <- cgm_diet[cgm_diet$Diet %in% "WO",]
table(DKdiet$Diet)
table(GLdiet$Diet)
table(WOdiet$Diet)


# keep only variables needed
DKdiet <- DKdiet[c("id","time","gl")]
GLdiet <- GLdiet[c("id","time","gl")]
WOdiet <- WOdiet[c("id","time","gl")]


# sort by id and time:
DKdiet <- DKdiet[order(DKdiet$id,DKdiet$time),] 
GLdiet <- GLdiet[order(GLdiet$id,GLdiet$time),]
WOdiet <- WOdiet[order(WOdiet$id,WOdiet$time),]


# EXCLUDING NON-COMPLIANT DAYS:
# a dataset excluding day 2 and 3 on GL diet for SIMXX:   - ID removed from public code.
GLdiet2 <- GLdiet[! (GLdiet$id %in% "SIMXX" & GLdiet$time > ymd_hms("2022-05-04 00:00:01") ), ]

# Removing participants if they have NA for all measures (as it's creating problems later if kept in the data):   - ID removed from public code.
table(is.na(GLdiet2$gl),GLdiet2$id)  #--> SIMXX har NA på alle
table(is.na(DKdiet$gl), DKdiet$id)  #--> 0 har NA på alle
# removing SIMXX from GLdiet: 
GLdiet2 <- GLdiet2[!(GLdiet2$id %in% "SIMXX"),]


################################################################################################################################
################################## PLot raw data ##################################
################################################################################################################################

# add genotype info
info <- read.csv("L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/diverse/participant_all_general_info_wBody_admix.csv",header=TRUE)

nrow(info)
info$Carrier1_Control0 <- as.factor(info$Carrier1_Control0)
info <- rename(info, id = SIM_ID)
info$sted <- as.factor(info$sted)
length(unique(DKdiet$id))
length(intersect(DKdiet$id,info$id))

DKdiet2  <- merge(DKdiet,  info,by="id", all.x = T)
nrow(DKdiet2)
GLdiet2a <- merge(GLdiet2, info,by="id", all.x = T)
WOdiet2  <- merge(WOdiet,  info,by="id", all.x = T)


# make a time variable that starts at the same time for everyone - do this by subtracting
# the min. time (for a specific individual) from each time -> will give seconds from starting point
DKdiet2 <- DKdiet2 %>%
  group_by(id) %>%
  mutate(nytid = time - min(time)) %>%
  ungroup()

GLdiet2a <- GLdiet2a %>%
  group_by(id) %>%
  mutate(nytid = time - min(time)) %>%
  ungroup()

WOdiet2 <- WOdiet2 %>%
  group_by(id) %>%
  mutate(nytid = time - min(time)) %>%
  ungroup()

# express nytid in hours:
#DKdiet2$nytimer <- as.numeric(DKdiet2$nytid)/60/60  #will be a continous var not in sec
DKdiet2$nytimer <- DKdiet2$nytid/60/60  # will be in sec.
str(DKdiet2$nytimer)
GLdiet2a$nytimer <- GLdiet2a$nytid/60/60
WOdiet2$nytimer <- WOdiet2$nytid/60/60
#DKdiet2$nytid_h <- as.difftime(DKdiet2$nytid, units="hours")



################################################################################################################################
####################### estimate glycemic variation  #######################
################################################################################################################################

# all_metrics runs all iglu functions and returns CV, mage and more
# We are interested in the resulting variables: CV, MAGE, SD

WOres     <- as.data.frame( all_metrics(WOdiet) )
DKres     <- as.data.frame( all_metrics(DKdiet) )
# with all data (incl. non-compliant):
GLres_all <- as.data.frame( all_metrics(GLdiet) )
# only compliant days:
GLres     <- as.data.frame( all_metrics(GLdiet2) )

WOmean <- as.data.frame( mean_glu(WOdiet) )

# save data:
write.csv(DKres, file = "L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/CGM_DKres_mmol_L.csv")
write.csv(GLres, file = "L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/CGM_GLres_mmol_L.csv")
write.csv(WOres, file = "L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/CGM_WOres_mmol_L.csv")

################################################################################################################################
#########################   Data merged again to 1 dataframe, i.e. 3 rows per person - 1 for each diet
######################### meaning long format, which will be used for running the stat. models with interaction
################################################################################################################################

DKres <- read.csv("L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/CGM_DKres_mmol_L.csv")
GLres <- read.csv("L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/CGM_GLres_mmol_L.csv")
WOres <- read.csv("L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/CGM_WOres_mmol_L.csv")


DKres$Diet <- "DK"
GLres$Diet <- "GL"
WOres$Diet <- "WO"

ALL_long <- rbind(DKres,GLres,WOres)
nrow(ALL_long)


################################################################################################################################
######  Merge with participant info

############################ General info ############################

#info <- read.csv("L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/diverse/participant_all_general_info.csv",header=TRUE)
info <- read.csv("L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/diverse/participant_all_general_info_wBody_admix.csv",header=TRUE)
nrow(info)
info <- rename(info, id = SIM_ID)
info$sted <- as.factor(info$sted)

length(unique(ALL_long$id))
length(intersect(ALL_long$id,info$id))

ALL_long2 <- merge(ALL_long,info,by="id", all.x = T)
nrow(ALL_long2)

########## Some data check
# number of individuals with missing CV:
table(ALL_long2$Carrier1_Control0, !is.na(ALL_long2$CV)) # 0 missing CV

table(ALL_long2$Carrier1_Control0, ALL_long2$Diet)

# SIMXX: missing on GL diet (Sensor stopped recording before second diet)
# SIMXX: missing on DK diet (drop out halfway)
# --> the numbers fit

# Save as new dataframe, as BMI was merged on the data (--> ALL_long3) before, but is now included in general info data:
ALL_long3 <- ALL_long2

# Making a genotype variable with a shorter name and with labels:
ALL_long3$cc <- factor(ALL_long3$Carrier1_Control0,labels=c("Non-carriers","Carriers"))
table(ALL_long3$cc,ALL_long3$Carrier1_Control0)  #tjekker at den er lavet korrekt





############################# BOX PLOTS with all datapoints


# Create dot plot w. boxplot
# Get the unique levels of the Diet in the order they appear in the data
ordered_levels <- unique(ALL_long3$Diet)

# Create a factor Diet with ordered levels to get the same order in plot as in the data (otherwise it will sort alphabetically)
ALL_long3$Diet <- factor(ALL_long3$Diet, levels = ordered_levels)

# Define the order of 'Diet' levels
diet_levels <- c("GL", "DK", "WO")

# Make a 'Diet' factor with specified levels
ALL_long3$Dietf <- factor(ALL_long3$Diet, levels = diet_levels)



##################### remove WO period (if plotting with WO period - use ALL_long3):
ALL_long4 <- ALL_long3[!(ALL_long3$Diet %in% "WO"),]

# use GL diet as reference:
ALL_long4$Diet <- relevel(ALL_long4$Diet, ref = "GL")

# drop the level 'WO' for which I don't have any observations now:
ALL_long4$Diet <- droplevels(ALL_long4$Diet)
str(ALL_long4$Diet)
nrow(ALL_long4)


##################   CV
# revised according to Diabetologia style requirements
tiff(filename = "L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/Figures/CV_dot_boxplot_noWO_REVISED2.tif", 
     width = 13, height = 16, units = "cm", res=300, compression = "lzw")

# Create the boxplot with all data points
ggplot(ALL_long4, aes(x = Dietf, y = CV, fill = cc)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8), 
              size = 3, alpha = 0.7, shape = 21, color = "white") +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.2, position = position_dodge(width = 0.8)) +  # Suppress marking outliers with special symbol, since we're plotting all datapoints anyway. position_dodge: adjust distance between the pair of boxes
  labs(x = "Diet", y = "Coefficient of variation (%)", fill="Group") +  #, fill="Group" changes the header of the legend
  theme_minimal() +
  scale_fill_manual(values = c("Carriers" = "magenta3", "Non-carriers" = "mediumaquamarine")) +
  theme(panel.grid = element_blank()) +
  theme(axis.text = element_text(color = "black")) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black"),
    axis.text.x  = element_text(size = 14, color = "black"),
    axis.text.y  = element_text(size = 14, color = "black"),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 14)) +
  scale_x_discrete(labels = c("Greenlandic", "Western")) + # Change the labels here
  #ggtitle("Coefficient of variation") +
  theme(plot.title = element_text(hjust = 0.5)) +  # Center the title horizontally
  scale_y_continuous(limits = c(5, 25))

dev.off()

##################   MAGE

tiff(filename = "L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/Figures/MAGE_dot_boxplot_mmol_L_noWO.tif", 
     width = 13, height = 16, units = "cm", res=300, compression = "lzw")

# Create the boxplot with all data points
ggplot(ALL_long4, aes(x = Dietf, y = MAGE, fill = cc)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8), 
              size = 3, alpha = 0.7, shape = 21, color = "white") +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.2, position = position_dodge(width = 0.8)) +  # Suppress marking outliers with special symbol, since we're plotting all datapoints anyway. position_dodge: adjust distance between the pair of boxes
  labs(x = "Diet", y = "Mean amplitude of glucose excursion (mmol/L)", fill="Group") +  #, fill="Group" changes the header of the legend
  theme_minimal() +
  scale_fill_manual(values = c("Carriers" = "magenta3", "Non-carriers" = "mediumaquamarine")) +
  scale_x_discrete(labels = c("Greenlandic", "Western")) + # Change the labels here
  theme(plot.title = element_text(hjust = 0.5))  # Center the title horizontally

dev.off()



##################   SD

tiff(filename = "L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/Figures/SD_dot_boxplot_mmol_L_noWO.tif", 
     width = 13, height = 16, units = "cm", res=300, compression = "lzw")

# Create the boxplot with all data points
ggplot(ALL_long4, aes(x = Dietf, y = SD, fill = cc)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8), 
              size = 3, alpha = 0.7, shape = 21, color = "white") +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.2, position = position_dodge(width = 0.8)) +  # Suppress marking outliers with special symbol, since we're plotting all datapoints anyway. position_dodge: adjust distance between the pair of boxes
  labs(x = "Diet", y = "Standard deviation (mmol/L)", fill="Group") +  #, fill="Group" changes the header of the legend
  theme_minimal() +
  scale_fill_manual(values = c("Carriers" = "magenta3", "Non-carriers" = "mediumaquamarine")) +
  scale_x_discrete(labels = c("Greenlandic", "Western")) + # Change the labels here
  theme(plot.title = element_text(hjust = 0.5))  # Center the title horizontally

dev.off()




##################   mean glucose

tiff(filename = "L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/Figures/Meanglu_dot_boxplot_mmol_L_noWO.tif", 
     width = 13, height = 16, units = "cm", res=300, compression = "lzw")

# Create the boxplot with all data points
ggplot(ALL_long4, aes(x = Dietf, y = Mean, fill = cc)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8), 
              size = 3, alpha = 0.7, shape = 21, color = "white") +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.2, position = position_dodge(width = 0.8)) +  # Suppress marking outliers with special symbol, since we're plotting all datapoints anyway. position_dodge: adjust distance between the pair of boxes
  labs(x = "Diet", y = "Mean glucose (mmol/L)", fill="Group") +  #, fill="Group" changes the header of the legend
  theme_minimal() +
  scale_fill_manual(values = c("Carriers" = "magenta3", "Non-carriers" = "mediumaquamarine")) +
  scale_x_discrete(labels = c("Greenlandic", "Western")) + # Change the labels here
  theme(plot.title = element_text(hjust = 0.5))  # Center the title horizontally

dev.off()

##################   AUC

tiff(filename = "L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/Figures/AUC_dot_boxplot__noWO.tif", 
     width = 13, height = 16, units = "cm", res=300, compression = "lzw")

# Create the boxplot with all data points
ggplot(ALL_long4, aes(x = Dietf, y = AUC, fill = cc)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8), 
              size = 3, alpha = 0.7, shape = 21, color = "white") +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.2, position = position_dodge(width = 0.8)) +  # Suppress marking outliers with special symbol, since we're plotting all datapoints anyway. position_dodge: adjust distance between the pair of boxes
  labs(x = "Diet", y = "Area under the curve (mmol/L)", fill="Group") +  #, fill="Group" changes the header of the legend
  theme_minimal() +
  scale_fill_manual(values = c("Carriers" = "magenta3", "Non-carriers" = "mediumaquamarine")) +
  scale_x_discrete(labels = c("Greenlandic", "Western")) + # Change the labels here
  theme(plot.title = element_text(hjust = 0.5))  # Center the title horizontally

dev.off()





###########################################################################################
####################################       STAT        ####################################
##################################  with interaction    ###################################
################################ Without wash out period  #################################
###########################################################################################

ALL_long4$Sex <- as.factor(ALL_long4$Sex)
ALL_long4$Diet <- as.factor(ALL_long4$Diet)
str(ALL_long4$Diet)


################################# OUTCOME = CV ##########################################
# simple interaction model
CVmodel_1 <- lm(CV ~ Diet * cc, data = ALL_long4)
summary(CVmodel_1)
ci.lin(CVmodel_1)

############ interaction inlcuding covariates ############ 
CVmodel_I <- lmer(CV ~ Diet * cc + age + BMI + Sex + sted + INUadmix + (1 | id), data = ALL_long4) #including random effect
summary(CVmodel_I)
round(ci.lin(CVmodel_I),3)
# looking if model assumptions are met (residual plot):
plot(CVmodel_I)#,which=1:2)
qqnorm(resid(CVmodel_I))
qqline(resid(CVmodel_I))
# OK -> no transformation needed

############ additive including covariates ############ 
CVmodel_A <- lmer(CV ~ Diet + cc + age + BMI + Sex + sted + INUadmix + (1 | id), data = ALL_long4) # including random effect

# ----> 
############# test if interaction is significant: ############ 
CV_anova_result <- anova(CVmodel_I, CVmodel_A)
# extract p-value for reporting:
pval <- round(CV_anova_result$Pr[2], 3)

############## OBTAINING estimates of diet effect in both geno group: ############## 
############## CVmodel_I gives estimate of the effect of 
############## western diet in controls ("DietDK"). To get the effect of western diet 
############## in carriers, we need to add the interaction effect ("DtDK:ccCrrr") to that effect
############## (i.e. DietDK + DtDK:ccCrrr). In order also to get CI for the diet effect for both groups,
############## the model can be run differently to get CI in the output of that (get diet effect for both genotype):
# use for reporting: estimate + 96% CI for :
# ccControl:DietDK
# ccCarrier:DietDK
# substract numbers:

CVmodel_I2 <- lmer(CV ~ cc/Diet + age + BMI + Sex + sted + INUadmix + (1 | id), data = ALL_long4) #inlcuding random effect
CVestWT <-  round(as.data.frame(t( ci.lin(CVmodel_I2)[8, c(1,5,6)] )), 2)    
CVestHO <-  round(as.data.frame(t( ci.lin(CVmodel_I2)[9, c(1,5,6)] )), 2)  
colnames(CVestWT) <- paste("WT", colnames(CVestWT), sep="_")
colnames(CVestHO) <- paste("HO", colnames(CVestHO), sep="_")

# combine estimates and p-value for use in table:
CVres <- cbind(CVestWT, CVestHO, pval)
CVres$outcome = "CV"


################################# OUTCOME = MAGE ##########################################

############ interaction inlcuding covariates ############ 
MAGEmodel_I <- lmer(MAGE ~ Diet * cc + age + BMI + Sex + sted + INUadmix + (1 | id), data = ALL_long4) #inlcuding random effect
summary(MAGEmodel_I)
ci.lin(MAGEmodel_I)
# looking if model assumptions are met (residual plot):
plot(MAGEmodel_I)#,which=1:2)
qqnorm(resid(MAGEmodel_I))
qqline(resid(MAGEmodel_I))
# OK -> no transformation needed

############# test if interaction is significant: ############ 
MAGEmodel_A <- lmer(MAGE ~ Diet + cc + age + BMI + Sex + sted + INUadmix + (1 | id), data = ALL_long4) # including random effect
MAGE_anova_result <- anova(MAGEmodel_I, MAGEmodel_A)
# extract p-value for reporting:
pval <- round(MAGE_anova_result$Pr[2], 3)

############## OBTAINING estimates of diet effect in both geno group: ############## 
MAGEmodel_I2 <- lmer(MAGE ~ cc/Diet + age + BMI + Sex + sted + INUadmix + (1 | id), data = ALL_long4) #inlcuding random effect
MAGEestWT <-  round(as.data.frame(t( ci.lin(MAGEmodel_I2)[8, c(1,5,6)] )), 2)     
MAGEestHO <-  round(as.data.frame(t( ci.lin(MAGEmodel_I2)[9, c(1,5,6)] )), 2)    
colnames(MAGEestWT) <- paste("WT", colnames(MAGEestWT), sep="_")
colnames(MAGEestHO) <- paste("HO", colnames(MAGEestHO), sep="_")

# combine estimates and p-value for use in table:
MAGEres <- cbind(MAGEestWT, MAGEestHO, pval)
MAGEres$outcome = "MAGE"


################################# OUTCOME = SD ##########################################

############ interaction inlcuding covariates ############ 
SDmodel_I <- lmer(SD ~ Diet * cc + age + BMI + Sex + sted + INUadmix + (1 | id), data = ALL_long4) #inlcuding random effect
summary(SDmodel_I)
ci.lin(SDmodel_I)
# looking if model assumptions are met (residual plot):
plot(SDmodel_I)#,which=1:2)
qqnorm(resid(SDmodel_I))
qqline(resid(SDmodel_I))
# OK -> no transformation needed

############# test if interaction is significant: ############ 
SDmodel_A <- lmer(SD ~ Diet + cc + age + BMI + Sex + sted + INUadmix + (1 | id), data = ALL_long4) # including random effect
SD_anova_result <- anova(SDmodel_I, SDmodel_A)
# extract p-value for reporting:
pval <- round(SD_anova_result$Pr[2], 3)

############## OBTAINING estimates of diet effect in both geno group: ############## 
SDmodel_I2 <- lmer(SD ~ cc/Diet + age + BMI + Sex + sted + INUadmix + (1 | id), data = ALL_long4) #inlcuding random effect
SDestWT <-  round(as.data.frame(t( ci.lin(SDmodel_I2)[8, c(1,5,6)] )), 2)     
SDestHO <-  round(as.data.frame(t( ci.lin(SDmodel_I2)[9, c(1,5,6)] )), 2)    
colnames(SDestWT) <- paste("WT", colnames(SDestWT), sep="_")
colnames(SDestHO) <- paste("HO", colnames(SDestHO), sep="_")

# combine estimates and p-value for use in table:
SDres <- cbind(SDestWT, SDestHO, pval)
SDres$outcome = "SD"


################################# OUTCOME = mean glucose ##########################################

############ interaction inlcuding covariates ############ 
Meanmodel_I <- lmer(Mean ~ Diet * cc + age + BMI + Sex + sted + INUadmix + (1 | id), data = ALL_long4) #inlcuding random effect
summary(Meanmodel_I)
ci.lin(Meanmodel_I)
# looking if model assumptions are met (residual plot):
plot(Meanmodel_I)#,which=1:2)
qqnorm(resid(Meanmodel_I))
qqline(resid(Meanmodel_I))
# OK -> no transformation needed

############# test if interaction is significant: ############ 
Meanmodel_A <- lmer(Mean ~ Diet + cc + age + BMI + Sex + sted + INUadmix + (1 | id), data = ALL_long4) # including random effect
Mean_anova_result <- anova(Meanmodel_I, Meanmodel_A)
# extract p-value for reporting:
pval <- round(Mean_anova_result$Pr[2], 3)

############## OBTAINING estimates of diet effect in both geno group: ############## 
Meanmodel_I2 <- lmer(Mean ~ cc/Diet + age + BMI + Sex + sted + INUadmix + (1 | id), data = ALL_long4) #inlcuding random effect
MeanestWT <-  round(as.data.frame(t( ci.lin(Meanmodel_I2)[8, c(1,5,6)] )), 2)     
MeanestHO <-  round(as.data.frame(t( ci.lin(Meanmodel_I2)[9, c(1,5,6)] )), 2)    
colnames(MeanestWT) <- paste("WT", colnames(MeanestWT), sep="_")
colnames(MeanestHO) <- paste("HO", colnames(MeanestHO), sep="_")

# combine estimates and p-value for use in table:
Meanres <- cbind(MeanestWT, MeanestHO, pval)
Meanres$outcome = "Mean glu"



################################# OUTCOME = AUC ##########################################

############ interaction inlcuding covariates ############ 
AUCmodel_I <- lmer(AUC ~ Diet * cc + age + BMI + Sex + sted + INUadmix + (1 | id), data = ALL_long4) #inlcuding random effect
summary(AUCmodel_I)
ci.lin(AUCmodel_I)
# looking if model assumptions are met (residual plot):
plot(AUCmodel_I)#,which=1:2)
qqnorm(resid(AUCmodel_I))
qqline(resid(AUCmodel_I))
# OK -> no transformation needed

############# test if interaction is significant: ############ 
AUCmodel_A <- lmer(AUC ~ Diet + cc + age + BMI + Sex + sted + INUadmix + (1 | id), data = ALL_long4) # including random effect
AUC_anova_result <- anova(AUCmodel_I, AUCmodel_A)
# extract p-value for reporting:
pval <- round(AUC_anova_result$Pr[2], 3)

############## OBTAINING estimates of diet effect in both geno group: ############## 
AUCmodel_I2 <- lmer(AUC ~ cc/Diet + age + BMI + Sex + sted + INUadmix + (1 | id), data = ALL_long4) #inlcuding random effect
AUCestWT <-  round(as.data.frame(t( ci.lin(AUCmodel_I2)[8, c(1,5,6)] )), 2)     
AUCestHO <-  round(as.data.frame(t( ci.lin(AUCmodel_I2)[9, c(1,5,6)] )), 2)    
colnames(AUCestWT) <- paste("WT", colnames(AUCestWT), sep="_")
colnames(AUCestHO) <- paste("HO", colnames(AUCestHO), sep="_")

# combine estimates and p-value for use in table:
AUCres <- cbind(AUCestWT, AUCestHO, pval)
AUCres$outcome = "AUC"


################ COMBINE ABOVE RESULTS IN ONE:
allres <- rbind(CVres, MAGEres, SDres, Meanres, AUCres)

# combine lower and upper CI limits in 1 column and remove the others:
allres$WT_CI <- paste(allres$`WT_2.5%`, "-", allres$`WT_97.5%`, sep="")
allres$HO_CI <- paste(allres$`HO_2.5%`, "-", allres$`HO_97.5%`, sep="")
allres$`WT_2.5%`  <- NULL 
allres$`WT_97.5%` <- NULL
allres$`HO_2.5%`  <- NULL 
allres$`HO_97.5%` <- NULL

# reorder columns:
allres <- allres[, c("outcome", "WT_Estimate", "WT_CI", "HO_Estimate", "HO_CI", "pval")]
allres # contains all results





########################################################################
#########  plot precidted values to show interaction
########################################################################


## FUNCTION for plotting (fra LAB program)
# For plotting is used a model without random effects to get estimated with 95% CI:

# no random effect of SIM_ID:
Plot_interaction_noRandomEffect <- function(outcome, overskrift) {
  interform <- paste0(outcome, " ~ cc*Diet + age + Sex + BMI + sted + INUadmix")
  inter <- lm(as.formula(interform), data=ALL_long4)
  plot_data <- expand.grid(cc = unique(ALL_long4$cc), Diet = unique(ALL_long4$Diet),
                           age = mean(ALL_long4$age),
                           Sex = factor("F"),  # Replace with your specific values
                           BMI = mean(ALL_long4$BMI),
                           sted = factor("1"),
                           INUadmix = mean(ALL_long4$INUadmix))
  plot_data_predict <- as.data.frame (predict(inter, newdata = plot_data, interval = "confidence"))
  plot_data_predict <- cbind(plot_data, plot_data_predict) ########## warning
  
  # pd: used in the plot to add some distance between the 2 groups (not plotting on top of each other)
  pd <- position_dodge(width = 0.1) 
  
  tiff(filename = paste("L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/Figures/interaction plots/v2_", outcome, "_interaction_plot_noRandomEffect_mmol_L.tif"), width = 18, height = 23, units = "cm", res=300, compression = "lzw")
  interplot <- ggplot(plot_data_predict, aes(x = Diet, y = fit, color = cc)) +
    #geom_line(aes(group = cc), position = pd, size=1) +
    geom_point(aes(color = cc), position = pd, size=3) +
    labs(x = "Diet", y = paste0(overskrift), color = "cc", size=6) +  #title=""
    scale_x_discrete(labels = c("Greenlandic", "Western")) + # Change the labels here
    theme_minimal(base_size = 20) +
    geom_errorbar(aes(ymin = lwr, ymax = upr), position = pd, size=1,
                  width = .1) + # Reduce the width of the error bars
    #scale_color_discrete(name = "Genotype") +
    scale_color_manual(name = "Genotype", values = c("Non-carriers" = "mediumaquamarine", "Carriers" = "magenta3")) + # Manually specify colors
    theme(axis.text = element_text(size = 18),
          plot.title = element_text(hjust = 0.5),
          panel.grid = element_blank(),
          axis.line = element_line(color = "black", size = 0.5),
          axis.ticks = element_line(color = "black", size = 0.5) )
  print(interplot)
  dev.off()
}


# using the function on all outcomes:
Plot_interaction_noRandomEffect("CV", "Coefficient of variation (%)")
Plot_interaction_noRandomEffect("MAGE", "Mean amplitude of\nglucose excursion (mmol/L)")
Plot_interaction_noRandomEffect("SD", "Standard deviation (mmol/L)")
Plot_interaction_noRandomEffect("Mean", "Mean glucose (mmol/L)")







####################################################################
########### Prediction data frame
####################################################################

########### to predict CV of two individuals that are 
########### identical except for genotype
########### to estimate how much larger the (predicted) value is 
########### of the carrier compared to the control
########### (can't just use the intercept from the model, as that is the 
########### value for a person where all values of the covariates = 0,
########### i.e. a very odd person)

######## CV

(m <- paste0("CV", " ~ Diet * cc + age + BMI + Sex + sted + INUadmix + (1 | id)"))   # the model
l <- lmer(as.formula(m), data=ALL_long4)   # running the model

summary(l)

#new data frame : wanted values of covariates for the two indivifduals to be compared.
nd <- data.frame(cc  = c("Non-carriers","Carriers") , 
                 Diet = c("DK", "DK"),
                 age = c(55,55),   #median age = 54.2, so we choose 55.
                 Sex = c("F","F"), #most are females
                 BMI = c(25,25),   # close to median BMI
                 sted = c("2", "2"),
                 INUadmix = c(0.75, 0.75))

(pp <- predict(l,nd, re.form=NA))    # the predicted CV of the two
diff(pp)               # the difference in predicted CV (= beta from the model)
#How much higher (or lower) is the carriers' CV than the controls in %:
round(diff(pp)/pp[1]*100,2)  # CV is predicted 20% lower in carriers than controls.
round(diff(pp)/pp[2]*100,2)  # CV is predicted 24.5% higher in controls than in carriers.


######## MAGE

(m <- paste0("MAGE", " ~ Diet * cc + age + BMI + Sex + sted + INUadmix + (1 | id)"))   # the model
l <- lmer(as.formula(m), data=ALL_long4)   # running the model

summary(l)

#new data frame : wanted values of covariates for the two indivifduals to be compared.
nd <- data.frame(cc  = c("Non-carriers","Carriers") , 
                 Diet = c("DK", "DK"),
                 age = c(55,55),   #median age = 54.2, so we choose 55.
                 Sex = c("F","F"), #most are females
                 BMI = c(25,25),   # close to median BMI
                 sted = c("2", "2"),
                 INUadmix = c(0.75, 0.75))

(pp <- predict(l,nd, re.form=NA))    # the predicted MAGE of the two
diff(pp)               # the difference in predicted MAGE (= beta from the model)
#How much higher (or lower) is the carriers' MAGE than the controls in %:
round(diff(pp)/pp[1]*100,2)  # MAGE is predicted 18% lower in carriers than controls.
round(diff(pp)/pp[2]*100,2)  # MAGE is predicted 22% higher in controls than in carriers.



################################################
################ Lasagna plot  #################
################################################

library(ggplot2)
library(dplyr)
library(tidyr)

#### Split datasets according to genotype to plot for each genotype for each diet.

# list of IDs in the two groups:
idHO <- info$id[info$Carrier1_Control0==1]
idWT <- info$id[info$Carrier1_Control0==0]

# split datasets in genotype groups:
DKdiet_HO <- DKdiet[(DKdiet$id %in% idHO), ]
DKdiet_WT <- DKdiet[(DKdiet$id %in% idWT), ]
length(unique(DKdiet_HO$id))
length(unique(DKdiet_WT$id))

GLdiet2_HO <- GLdiet2[(GLdiet2$id %in% idHO), ]
GLdiet2_WT <- GLdiet2[(GLdiet2$id %in% idWT), ]
length(unique(GLdiet2_HO$id))
length(unique(GLdiet2_WT$id))


########### WESTERN DIET

DKdiet_HO <- DKdiet_HO %>%
  arrange(id, time) %>%
  group_by(id) %>%
  mutate(time_index = row_number())

DKdiet_WT <- DKdiet_WT %>%
  arrange(id, time) %>%
  group_by(id) %>%
  mutate(time_index = row_number())

# Specify the range of the glucose colour gradient
gl_min <- 2
gl_max <- 15
gl_mid <- 5.8

# Specify the ticks you want on the x-axis
x_breaks <- c(0, 96, 192, 288)
x_labels <- c("00:00", "24:00", "48:00", "72:00")

# Create the lasagna plot

# --> WT

tiff(filename = "L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/Figures/Lasagna_WT_DK_mmol_L.tif", 
     width = 20, height = 17, units = "cm", res=300, compression = "lzw")

ggplot(DKdiet_WT, aes(x = time_index, y = as.factor(id), fill = gl)) +
  geom_tile() +
  scale_fill_gradient2(
    low = "blue", 
    mid = "white", 
    high = "red", 
    midpoint = gl_mid, 
    limits = c(gl_min, gl_max),
    name = "Glucose level\nmmol/L"
  ) +
  scale_x_continuous(breaks = x_breaks, labels = x_labels) +
  labs(x = "Hours on the diet", y = "Participant ID", 
       title = expression("Glucose levels over time for " * italic("") * "non-carriers on the Western diet")) +
  theme_minimal() +
  theme(
    #axis.text.y = element_blank(),
    #axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5)
  )

dev.off()

# --> HO 

tiff(filename = "L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/Figures/Lasagna_HO_DK_mmol_L.tif", 
     width = 20, height = 17, units = "cm", res=300, compression = "lzw")

ggplot(DKdiet_HO, aes(x = time_index, y = as.factor(id), fill = gl)) +
  geom_tile() +
  scale_fill_gradient2(
    low = "blue", 
    mid = "white", 
    high = "red", 
    midpoint = gl_mid, 
    limits = c(gl_min, gl_max),
    name = "Glucose level\nmmol/L"
  ) +
  scale_x_continuous(breaks = x_breaks, labels = x_labels) +
  labs(x = "Hours on the diet", y = "Participant ID", 
       title = expression("Glucose levels over time for " * italic("SI") * "-carriers on the Western diet")) +
  theme_minimal() +
  theme(
    #axis.text.y = element_blank(),
    #axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5)
  )
dev.off()



########### Greenlandic DIET

GLdiet2_HO <- GLdiet2_HO %>%
  arrange(id, time) %>%
  group_by(id) %>%
  mutate(time_index = row_number())

GLdiet2_WT <- GLdiet2_WT %>%
  arrange(id, time) %>%
  group_by(id) %>%
  mutate(time_index = row_number())


# Create the lasagna plot

# --> WT

tiff(filename = "L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/Figures/Lasagna_WT_GL_mmol_L.tif", 
     width = 20, height = 17, units = "cm", res=300, compression = "lzw")

ggplot(GLdiet2_WT, aes(x = time_index, y = as.factor(id), fill = gl)) +
  geom_tile() +
  scale_fill_gradient2(
    low = "blue", 
    mid = "white", 
    high = "red", 
    midpoint = gl_mid, 
    limits = c(gl_min, gl_max),
    name = "Glucose level\nmmol/L"
  ) +
  scale_x_continuous(breaks = x_breaks, labels = x_labels) +
  labs(x = "Hours on the diet", y = "Participant ID", 
       title = expression("Glucose levels over time for " * italic("") * "non-carriers on the Greenlandic diet")) +
  theme_minimal() +
  theme(
    #axis.text.y = element_blank(),
    #axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5)
  )

dev.off()

# --> HO 

tiff(filename = "L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/Figures/Lasagna_HO_GL_mmol_L.tif", 
     width = 20, height = 17, units = "cm", res=300, compression = "lzw")

ggplot(GLdiet2_HO, aes(x = time_index, y = as.factor(id), fill = gl)) +
  geom_tile() +
  scale_fill_gradient2(
    low = "blue", 
    mid = "white", 
    high = "red", 
    midpoint = gl_mid, 
    limits = c(gl_min, gl_max),
    name = "Glucose level\nmmol/L"
  ) +
  scale_x_continuous(breaks = x_breaks, labels = x_labels) +
  labs(x = "Hours on the diet", y = "Participant ID", 
       title = expression("Glucose levels over time for " * italic("SI") * "-carriers on the Greenlandic diet")) +
  theme_minimal() +
  theme(
    #axis.text.y = element_blank(),
    #axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5)
  )
dev.off()







