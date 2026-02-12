# tables of gluvar outcomes

library(dplyr)
library(table1)

DKres <- read.csv("L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/CGM_DKres_mmol_L.csv",header=T)
GLres <- read.csv("L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/CGM_GLres_mmol_L.csv",header=T)
WOres <- read.csv("L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/cgm_data/cleaned_data/CGM_WOres_mmol_L.csv",header=T)




################################################################################################################################
################################################################################################################################
################################################################################################################################

################################################################################################################################
########       glu metrics Data merge to 1 dataframe in wide format for making tables     
################################################################################################################################

################################################################################################################################
################################################################################################################################
################################################################################################################################

# sætter et præfix på variablene, så man kan se hvilken kost de tilhører:
colnames(DKres) <- paste("DK", colnames(DKres), sep="_")
DKres <- rename(DKres, id = DK_id)

colnames(GLres) <- paste("GL", colnames(GLres), sep="_")
GLres <- rename(GLres, id = GL_id)

colnames(WOres) <- paste("WO", colnames(WOres), sep="_")
WOres <- rename(WOres, id = WO_id)

# Data merges:
DKGLres <- merge(DKres, GLres, by = "id", all=T)
ALLres <- merge (DKGLres, WOres, by = "id", all=T)
nrow(ALLres)



################################################################################################################################
######   5. Data merges med deltager info   
################################################################################################################################

############################ General info ############################

info <- read.csv("L:/AuditData/Groenlandsdata/Brugere/Ninna/SUKKER/diverse/participant_all_general_info_wBody_admix.csv",header=TRUE)

nrow(info)
info$Carrier1_Control0 <- as.factor(info$Carrier1_Control0)
info <- rename(info, id = SIM_ID)
info$sted <- as.factor(info$sted)
length(unique(ALLres$id))
length(intersect(ALLres$id,info$id))

ALLres2 <- merge(ALLres,info,by="id", all.x = T)
nrow(ALLres2)

########## Some data check
# number of individuals with missing CV:
table(ALLres2$Carrier1_Control0, !is.na(ALLres2$GL_CV)) #1 WT w. missing CV
table(ALLres2$Carrier1_Control0, !is.na(ALLres2$DK_CV)) #1 WT w. missing CV
table(ALLres2$Carrier1_Control0, !is.na(ALLres2$WO_CV)) #0 WT w. missing CV

# looking at the person with missing CV for DK or GL diet:
miss <- ALLres2[is.na(ALLres2$GL_CV) | is.na(ALLres2$DK_CV),]
# SIMXX: missing on GL diet (Sensor stopped recording before second diet)
# SIMXX: missing on DK diet (drop out halfway)
# --> the numbers fit


# Making a genotype variable with a shorter name and with labels:
ALLres2$cc <- factor(ALLres2$Carrier1_Control0,labels=c("Control","Carrier"))
table(ALLres2$cc,ALLres2$Carrier1_Control0)  #tjekker at den er lavet korrekt



################################################################################################################################
# Table w. continuous glucose metrics
################################################################################################################################

label(ALLres2$WO_CV)     <- "CV"
label(ALLres2$WO_MAGE)   <- "MAGE"
label(ALLres2$WO_SD)     <- "SD"
label(ALLres2$WO_Mean)   <- "Mean glucose"
label(ALLres2$WO_AUC)    <- "AUC"
table1(~ WO_CV + WO_MAGE + WO_SD + WO_Mean + WO_AUC | cc, data = ALLres2, render.continuous=c(.="Median [Q1, Q3]"))  # .="Mean [SD]",
table1(~ GL_CV + GL_MAGE + GL_SD + GL_Mean + GL_AUC | cc, data = ALLres2, render.continuous=c(.="Median [Q1, Q3]"))
table1(~ DK_CV + DK_MAGE + DK_SD + DK_Mean + DK_AUC | cc, data = ALLres2, render.continuous=c(.="Median [Q1, Q3]"))


