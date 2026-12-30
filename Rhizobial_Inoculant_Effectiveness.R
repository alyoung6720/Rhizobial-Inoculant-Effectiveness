
### LOAD PACKAGES ###
library(multcomp)
library(tidyverse)
library(codyn)
library(vegan)
library(abdiv)
library(lme4)
library(lmerTest)
library(emmeans)
library(DHARMa)
library(olsrr)
library(car)
library(MuMIn)
library(dplyr)


# Read in Nodule number and weight data #
Nodules <- read.csv("GreenhouseNoduleData_Su2024.csv") %>%
  mutate(NoduleNumber=ifelse(NoduleNumber=="DEAD", NA, NoduleNumber),
         TotalNoduleWeight=ifelse(TotalNoduleWeight=="DEAD"|TotalNoduleWeight=="NotDetected", NA, TotalNoduleWeight),
         # removing certain individuals according to the notes column #
         NoduleNumber = ifelse(Individual=="312"|Individual=="540"|Individual=="131"|Individual=="191"|
                                 Individual=="276"|Individual=="537"|Individual=="552"|Individual=="911"|
                                 Individual=="912"|Individual=="921"|Individual=="922"|
                                 Individual=="924"|Individual=="960"|Individual=="1000"|
                                 Individual=="1014"|Individual=="1041"|Individual=="1053"|
                                 Individual=="1126"|Individual=="1163"|Individual=="1164"|
                                 Individual=="1174"|Individual=="1006"|Individual=="1073"|
                                 Individual=="1074"|Individual=="316"|Individual=="457"|
                                 Individual=="458"|Individual=="515"|Individual=="544"|
                                 Individual=="902"|Individual=="903"|Individual=="904"|
                                 Individual=="925"|Individual=="926"|Individual=="928"|
                                 Individual=="976"|Individual=="995"|Individual=="996"|
                                 Individual=="1033"|Individual=="1034"|Individual=="1035"|
                                 Individual=="1045"|Individual=="1057"|Individual=="1058"|
                                 Individual=="1059"|Individual=="1060"|Individual=="1069"|
                                 Individual=="1070"|Individual=="1072"|Individual=="1081"|
                                 Individual=="1117"|Individual=="1118"|Individual=="1119"|
                                 Individual=="1120"|Individual=="1132", NA, NoduleNumber),
         TotalNoduleWeight = ifelse(Individual=="312"|Individual=="540"|Individual=="131"|Individual=="191"|
                                      Individual=="276"|Individual=="537"|Individual=="552"|Individual=="911"|
                                      Individual=="912"|Individual=="921"|Individual=="922"|
                                      Individual=="924"|Individual=="960"|Individual=="1000"|
                                      Individual=="1014"|Individual=="1041"|Individual=="1053"|
                                      Individual=="1126"|Individual=="1163"|Individual=="1164"|
                                      Individual=="1174"|Individual=="1006"|Individual=="1073"|
                                      Individual=="1074"|Individual=="316"|Individual=="457"|
                                      Individual=="458"|Individual=="515"|Individual=="544"|
                                      Individual=="1006"|Individual=="902"|Individual=="903"|
                                      Individual=="904"|Individual=="925"|Individual=="926"|
                                      Individual=="928"|Individual=="976"|Individual=="995"|
                                      Individual=="996"|Individual=="1033"|Individual=="1034"|
                                      Individual=="1035"|Individual=="1045"|Individual=="1057"|
                                      Individual=="1058"|Individual=="1059"|Individual=="1060"|
                                      Individual=="1069"|Individual=="1070"|Individual=="1072"|
                                      Individual=="1081"|Individual=="1117"|Individual=="1118"|
                                      Individual=="1119"|Individual=="1120"|Individual=="1132", NA, TotalNoduleWeight)) %>%
  filter(Treatment!="S2") %>%
  mutate(NoduleNumber = as.numeric(NoduleNumber)) %>%
  mutate(TotalNoduleWeight = as.numeric(TotalNoduleWeight))

# How many control individuals had nodules? #
nrow(subset(Nodules, Treatment == "Control" & NoduleNumber > 0)) # 10%


# Read in weekly CN flowering data $
Flowers<- read.csv("JennaStone_WeeklyGrowthData.csv") %>%
  select(Week, Treatment, individual, leaves, Flower) %>%
  filter(Treatment!="S2")

# In final week, which treatment had more flowers and seeds? 
Flowers2 <- Flowers %>%
  filter(Week == 8) %>%
  mutate(Flower = ifelse(is.na(Flower), 0, Flower))


# Read in ANPP data #
Biomass <- read.csv("Greenhouse_LegumeBiomass_Fall2024.csv")%>%
  dplyr::select(-Notes)

data<- merge(Nodules, Biomass, by=c("Species", "Treatment", "Individual"), all=T) %>%
  mutate(TotalNoduleWeight = ifelse(NoduleNumber==0, NA, TotalNoduleWeight))


# visualizing outliers #
ggplot(data=data, aes(x=Treatment, y=ANPP))+
  geom_boxplot(outlier.color = "red", outlier.shape = 16, outlier.size = 3) +
  facet_wrap(~Species)
ggplot(data=data2, aes(x=Treatment, y=BNPP))+
  geom_boxplot(outlier.color = "red", outlier.shape = 16, outlier.size = 3) +
  facet_wrap(~Species)
ggplot(data=data, aes(x=Treatment, y=NoduleNumber))+
  geom_boxplot(outlier.color = "red", outlier.shape = 16, outlier.size = 3)
ggplot(data=data, aes(x=Treatment, y=TotalNoduleWeight))+
  geom_boxplot(outlier.color = "red", outlier.shape = 16, outlier.size = 3)
ggplot(data=data, aes(x=Treatment, y=Soil_NO3))+
  geom_boxplot(outlier.color = "red", outlier.shape = 16, outlier.size = 3) +
  facet_wrap(~Species)
ggplot(data=data, aes(x=Treatment, y=Soil_NH4))+
  geom_boxplot(outlier.color = "red", outlier.shape = 16, outlier.size = 3) +
  facet_wrap(~Species)
ggplot(data=data, aes(x=Treatment, y=PercN))+
  geom_boxplot(outlier.color = "red", outlier.shape = 16, outlier.size = 3) +
  facet_wrap(~Species)


# Read in soil N #
SoilN <- read.csv("Soil_N_InoculantEffectiveness.csv")


# filtering out outliers for each response variable within each treatment group #
data1 <- merge(data, SoilN, by=c("Individual"), all=T) %>%
  mutate(Soil_NO3 = ifelse(Soil_NO3=="<0.1", 0.01, Soil_NO3)) 

# Read in Leaf N #
LeafN <- read.csv("Leaf_N_InoculantEffectiveness.csv")

data2 <- merge (data1, LeafN, by=c("Individual"), all=T)%>%
  filter(Treatment!="NA") %>%
  group_by(Treatment, Species, Individual) %>%
  filter(Individual!=25 & Individual!=333 & Individual!=345 & Individual!=947 & Individual!=474 & Individual!=559 & 
           Individual!=124 & Individual!=256 & Individual!=483 & Individual!=1083 & Individual!=1084 & 
           Individual!=247 & Individual!=296 & Individual!=558 & Individual!=991 & Individual!=217 & 
           Individual!=261 & Individual!=593 & Individual!=350 & Individual!=481 & Individual!=106 &
           Individual!=164 & Individual!=181 & Individual!=156 & Individual!=125 & Individual!=1167)

data2$Soil_NO3 <- as.numeric(data2$Soil_NO3)
data2$ANPP <- as.numeric(data2$ANPP)
data2$BNPP <- as.numeric(data2$BNPP)
data2$ANPP_BNPP_ratio <- data2$ANPP / data2$BNPP

# Read in GCLog #
EthAreaHeight <- read.csv("Greenhouse_GClog.csv")

# Read in trt data #
Metadata <- read.csv("Greenhouse Master_forR.csv")

#merge data #
data2.5 <- merge(EthAreaHeight, Metadata, by=c("Individual"))
data3 <- merge(data2.5, data2, by=c("Individual", "Species", "Treatment"))

# get average Ethylene area per individual #
# standard 'curve' for 100ppm ethylene is "y = 41.278x - 1.7315", so if 5ml standard (100ppm) injected, curve area is 204.6585 #
AvgIndArea <- data3 %>%
  group_by(Species, Treatment, Individual) %>%
  summarise(
    AvgEthArea = mean(Ethylene_Area, na.rm=T),
    AvgEthPPM = (100*AvgEthArea)/204.6585,
    TotalNoduleWeight = first(TotalNoduleWeight),
    .groups = "drop"
  ) %>%
  filter(Treatment!="S2") %>%
  mutate(
    EthPPM_per_g = ifelse(
      TotalNoduleWeight > 0,
      AvgEthPPM / TotalNoduleWeight,
      NA_real_
    )
  )

######################################################################################################
# Summary Statistics #
summary_table <- data2 %>%
  group_by(Treatment, Species) %>%
  summarise(
    mean_ANPP = mean(ANPP, na.rm = TRUE),
    n_ANPP = sum(!is.na(ANPP)),
    se_ANPP = sd(ANPP, na.rm = TRUE) / sqrt(n_ANPP),
    
    mean_BNPP = mean(BNPP, na.rm = TRUE),
    n_BNPP = sum(!is.na(BNPP)),
    se_BNPP = sd(BNPP, na.rm = TRUE) / sqrt(n_BNPP),
    
    mean_ratio = mean(ANPP_BNPP_ratio, na.rm = TRUE),
    n_ratio = sum(!is.na(ANPP_BNPP_ratio)),
    se_ratio = sd(ANPP_BNPP_ratio, na.rm = TRUE) / sqrt(n_ratio),
    
    mean_NoduleNumber = mean(NoduleNumber, na.rm = TRUE),
    n_NoduleNumber = sum(!is.na(NoduleNumber)),
    se_NoduleNumber = sd(NoduleNumber, na.rm = TRUE) / sqrt(n_NoduleNumber),
    
    mean_TotalNoduleWeight = mean(TotalNoduleWeight, na.rm = TRUE),
    n_TotalNoduleWeight = sum(!is.na(TotalNoduleWeight)),
    se_TotalNoduleWeight = sd(TotalNoduleWeight, na.rm = TRUE) / sqrt(n_TotalNoduleWeight),
    
    mean_Soil_NO3 = mean(Soil_NO3, na.rm = TRUE),
    n_Soil_NO3 = sum(!is.na(Soil_NO3)),
    se_Soil_NO3 = sd(Soil_NO3, na.rm = TRUE) / sqrt(n_Soil_NO3),
    
    mean_Soil_NH4 = mean(Soil_NH4, na.rm = TRUE),
    n_Soil_NH4 = sum(!is.na(Soil_NH4)),
    se_Soil_NH4 = sd(Soil_NH4, na.rm = TRUE) / sqrt(n_Soil_NH4),
    
    mean_PercN = mean(PercN, na.rm = TRUE),
    n_PercN = sum(!is.na(PercN)),
    se_PercN = sd(PercN, na.rm = TRUE) / sqrt(n_PercN),
    
    .groups = "drop"
  )

# Nitrogenase Activity Summary Statistics #
summary_ethylene <- AvgIndArea %>%
  group_by(Treatment, Species) %>%
  summarise(
    mean_EthPPM = mean(AvgEthPPM, na.rm = TRUE),
    n_EthPPM = sum(!is.na(AvgEthPPM)),
    se_EthPPM = sd(AvgEthPPM, na.rm = TRUE) / sqrt(n_EthPPM),
    
    mean_EthPPM_per_g = mean(EthPPM_per_g, na.rm = TRUE),
    n_EthPPM_per_g = sum(!is.na(EthPPM_per_g)),
    se_EthPPM_per_g = sd(EthPPM_per_g, na.rm = TRUE) / sqrt(n_EthPPM_per_g),
    
    .groups = "drop"
  )

# Combine Summary Statistics #
summary_table <- summary_table %>%
  left_join(summary_ethylene, by = c("Treatment", "Species"))

View(summary_table)


# Step 1: Select treatment means
summary_means <- summary_table %>%
  dplyr::select(Treatment, Species, starts_with("mean"))

# Step 2: Pivot longer
summary_long <- summary_means %>%
  pivot_longer(
    cols = starts_with("mean"),
    names_to = "Variable",
    values_to = "Value"
  )

# Step 3: Pivot wider
summary_wide <- summary_long %>%
  pivot_wider(
    names_from = Treatment,
    values_from = Value
  )

# Step 4: Calculate percentage differences
summary_percent <- summary_wide %>%
  mutate(
    Host_vs_Control = if_else(
      Control != 0, ((S1 - Control) / Control) * 100, NA_real_),
    Vigna_vs_Control = if_else(
      Control != 0, ((S3 - Control) / Control) * 100, NA_real_),
    Host_vs_Vigna = if_else(
      S3 != 0, ((S1 - S3) / S3) * 100, NA_real_)
  ) %>%
  arrange(Variable, Species)

View(summary_percent)

# Export both tables
write.csv(summary_table, 
          "Greenhouse_Summary_Statistics.csv", 
          row.names = FALSE)

write.csv(summary_percent, 
          "Greenhouse_Percent_Differences.csv", 
          row.names = FALSE)



summary_table3 <- Flowers2 %>%
  filter(flowered==1) %>%
  group_by(Treatment) %>%
  summarise(
    mean_flower = mean(Flower, na.rm = TRUE),
    median_flower = median(Flower, na.rm = TRUE),
    n_flower = sum(!is.na(Flower)),
    se_flower = sd(Flower, na.rm = TRUE) / sqrt(n_flower))
##############################################################################################

# Analyses #
sink("Greenhouse_Statistical_Results.txt", split = TRUE)
########################################################################################################################
# BA
hist(subset(data2, Species == "BA")$NoduleNumber)
res_nod_BA <- aov(log1p(NoduleNumber) ~ Treatment, data = subset(data2, Species=="BA"))
resnod_BA <- residuals(res_nod_BA, type="pearson")
plot(resnod_BA)
shapiro.test(residuals(res_nod_BA))
leveneTest(log1p(NoduleNumber) ~ Treatment, data = subset(data2, Species=="BA"))
plot(res_nod_BA, which = 1)
plot(res_nod_BA, which = 2)

summary(res_nod_BA)
nod_emm_BA <- emmeans(res_nod_BA, ~ Treatment)
pairs(nod_emm_BA, adjust="BH")

####

# CN
hist(subset(data2, Species == "CN ")$NoduleNumber)
res_nod_CN <- aov(log1p(NoduleNumber) ~ Treatment, data = subset(data2, Species=="CN "))
resnod_CN <- residuals(res_nod_CN, type="pearson")
plot(resnod_CN)
shapiro.test(residuals(res_nod_CN))
leveneTest(log1p(NoduleNumber) ~ Treatment, data = subset(data2, Species=="CN "))

summary(res_nod_CN)
nod_emm_CN <- emmeans(res_nod_CN, ~ Treatment)
pairs(nod_emm_CN, adjust="BH")

####

# LH
hist(subset(data2, Species == "LH")$NoduleNumber)
res_nod_LH <- aov(log1p(NoduleNumber) ~ Treatment, data = subset(data2, Species=="LH"))
resnod_LH <- residuals(res_nod_LH, type="pearson")
plot(resnod_LH)
shapiro.test(residuals(res_nod_LH))
leveneTest(log1p(NoduleNumber) ~ Treatment, data = subset(data2, Species=="LH"))

summary(res_nod_LH)
nod_emm_LH <- emmeans(res_nod_LH, ~ Treatment)
pairs(nod_emm_LH, adjust="BH")

#####################################################################################################################
# BA
hist(subset(data2, Species == "BA")$TotalNoduleWeight)
res_weight_BA <- aov(log(TotalNoduleWeight) ~ Treatment, data = subset(data2, Species=="BA"))
resweight_BA <- residuals(res_weight_BA, type="pearson")
plot(resweight_BA)
shapiro.test(residuals(res_weight_BA))
leveneTest(log(TotalNoduleWeight) ~ Treatment, data = subset(data2, Species=="BA"))

summary(res_weight_BA)
weight_emm_BA <- emmeans(res_weight_BA, ~ Treatment)
pairs(weight_emm_BA, adjust="BH")

####

# CN
hist(subset(data2, Species == "CN ")$TotalNoduleWeight)
res_weight_CN <- aov(log(TotalNoduleWeight) ~ Treatment, data = subset(data2, Species=="CN "))
resweight_CN <- residuals(res_weight_CN, type="pearson")
plot(resweight_CN)
shapiro.test(residuals(res_weight_CN))
leveneTest(log(TotalNoduleWeight) ~ Treatment, data = subset(data2, Species=="CN "))

summary(res_weight_CN)
weight_emm_CN <- emmeans(res_weight_CN, ~ Treatment)
pairs(weight_emm_CN, adjust="BH")

####

# LH
hist(subset(data2, Species == "LH")$TotalNoduleWeight)
res_weight_LH <- aov(log(TotalNoduleWeight) ~ Treatment, data = subset(data2, Species=="LH"))
resweight_LH <- residuals(res_weight_LH, type="pearson")
plot(resweight_LH)
shapiro.test(residuals(res_weight_LH))
leveneTest(log(TotalNoduleWeight) ~ Treatment, data = subset(data2, Species=="LH"))

summary(res_weight_LH)
weight_emm_LH <- emmeans(res_weight_LH, ~ Treatment)
pairs(weight_emm_LH, adjust="BH")

###########################################################################################
summary_table4 <- AvgIndArea %>%
  group_by(Treatment, Species) %>%
  summarise(
    mean_Eth = mean(AvgEthPPM, na.rm = TRUE),
    median_Eth = median(AvgEthPPM, na.rm = TRUE),
    n_Eth = sum(!is.na(AvgEthPPM)),
    se_Eth = sd(AvgEthPPM, na.rm = TRUE) / sqrt(n_Eth),
    
    mean_Eth_per_g = mean(EthPPM_per_g, na.rm = TRUE),
    median_Eth_per_g = median(EthPPM_per_g, na.rm = TRUE),
    n_Eth_per_g = sum(!is.na(EthPPM_per_g)),
    se_Eth_per_g = sd(EthPPM_per_g, na.rm = TRUE) / 
      sqrt(n_Eth_per_g),
    
    mean_Eth_per_mg = mean(EthPPM_per_mg, na.rm = TRUE),
    median_Eth_per_mg = median(EthPPM_per_mg, na.rm = TRUE),
    n_Eth_per_mg = sum(!is.na(EthPPM_per_mg)),
    se_Eth_per_mg = sd(EthPPM_per_mg, na.rm = TRUE) /
      sqrt(n_Eth_per_mg),
    
    .groups = "drop")

### Ethylene Concentration ###
# BA
hist(subset(AvgIndArea, Species == "BA")$AvgEthPPM)
res_EthPPM_BA <- aov(log1p(AvgEthPPM) ~ Treatment, data = subset(AvgIndArea, Species=="BA"))
resEthPPM_BA <- residuals(res_EthPPM_BA, type="pearson")
plot(resEthPPM_BA)
shapiro.test(residuals(res_EthPPM_BA))
leveneTest(log1p(AvgEthPPM) ~ Treatment, data = subset(AvgIndArea, Species=="BA"))

summary(res_EthPPM_BA)
EthPPM_emm_BA <- emmeans(res_EthPPM_BA, ~ Treatment)
pairs(EthPPM_emm_BA, adjust="BH")

####

# CN
hist(subset(AvgIndArea, Species == "CN ")$AvgEthPPM)
res_EthPPM_CN <- aov(log1p(AvgEthPPM) ~ Treatment, data = subset(AvgIndArea, Species=="CN "))
resEthPPM_CN <- residuals(res_EthPPM_CN, type="pearson")
plot(resEthPPM_CN)
shapiro.test(residuals(res_EthPPM_CN))
leveneTest(log1p(AvgEthPPM) ~ Treatment, data = subset(AvgIndArea, Species=="CN "))

summary(res_EthPPM_CN)
EthPPM_emm_CN <- emmeans(res_EthPPM_CN, ~ Treatment)
pairs(EthPPM_emm_CN, adjust="BH")

####

# LH
hist(subset(AvgIndArea, Species == "LH")$AvgEthPPM)
res_EthPPM_LH <- aov(log1p(AvgEthPPM) ~ Treatment, data = subset(AvgIndArea, Species=="LH"))
resEthPPM_LH <- residuals(res_EthPPM_LH, type="pearson")
plot(resEthPPM_LH)
shapiro.test(residuals(res_EthPPM_LH))
leveneTest(log1p(AvgEthPPM) ~ Treatment, data = subset(AvgIndArea, Species=="LH"))

summary(res_EthPPM_LH)
EthPPM_emm_LH <- emmeans(res_EthPPM_LH, ~ Treatment)
pairs(EthPPM_emm_LH, adjust="BH")
 #####

#### Ethylene per unit nodule biomass ####

# BA
hist(subset(AvgIndArea, Species=="BA")$EthPPM_per_g)

res_EthPPM_per_g_BA <- aov(log1p(EthPPM_per_g) ~ Treatment,
                           data = subset(AvgIndArea, Species=="BA"))

resEthPPM_per_g_BA <- residuals(res_EthPPM_per_g_BA, type="pearson")
plot(resEthPPM_per_g_BA)
shapiro.test(residuals(res_EthPPM_per_g_BA))
leveneTest(log1p(EthPPM_per_g) ~ Treatment,
           data = subset(AvgIndArea, Species=="BA"))

summary(res_EthPPM_per_g_BA)
EthPPM_per_g_emm_BA <- emmeans(res_EthPPM_per_g_BA, ~ Treatment)
pairs(EthPPM_per_g_emm_BA, adjust="BH")

# CN
hist(subset(AvgIndArea, Species=="CN ")$EthPPM_per_g)

res_EthPPM_per_g_CN <- aov(log1p(EthPPM_per_g) ~ Treatment,
                           data = subset(AvgIndArea, Species=="CN "))

resEthPPM_per_g_CN <- residuals(res_EthPPM_per_g_CN, type="pearson")
plot(resEthPPM_per_g_CN)
shapiro.test(residuals(res_EthPPM_per_g_CN))
leveneTest(log1p(EthPPM_per_g) ~ Treatment,
           data = subset(AvgIndArea, Species=="CN "))

summary(res_EthPPM_per_g_CN)
EthPPM_per_g_emm_CN <- emmeans(res_EthPPM_per_g_CN, ~ Treatment)
pairs(EthPPM_per_g_emm_CN, adjust="BH")

# LH
hist(subset(AvgIndArea, Species=="LH")$EthPPM_per_g)

res_EthPPM_per_g_LH <- aov(log1p(EthPPM_per_g) ~ Treatment,
                           data = subset(AvgIndArea, Species=="LH"))

resEthPPM_per_g_LH <- residuals(res_EthPPM_per_g_LH, type="pearson")
plot(resEthPPM_per_g_LH)
shapiro.test(residuals(res_EthPPM_per_g_LH))
leveneTest(log1p(EthPPM_per_g) ~ Treatment,
           data = subset(AvgIndArea, Species=="LH"))

summary(res_EthPPM_per_g_LH)
EthPPM_per_g_emm_LH <- emmeans(res_EthPPM_per_g_LH, ~ Treatment)
pairs(EthPPM_per_g_emm_LH, adjust="BH")
#################################################################################

# BA
hist(subset(data2, Species == "BA")$ANPP)
res_anpp_BA <- aov(log(ANPP) ~ Treatment, data = subset(data2, Species=="BA"))
resanpp_BA <- residuals(res_anpp_BA, type="pearson")
plot(resanpp_BA)
shapiro.test(residuals(res_anpp_BA))
leveneTest(log(ANPP) ~ Treatment, data = subset(data2, Species=="BA"))

summary(res_anpp_BA)
anpp_emm_BA <- emmeans(res_anpp_BA, ~ Treatment) 
pairs(anpp_emm_BA, adjust="BH")

####

hist(subset(data2, Species == "CN ")$ANPP)
res_anpp_CN <- aov(log(ANPP) ~ Treatment, data = subset(data2, Species=="CN "))
resanpp_CN <- residuals(res_anpp_CN, type="pearson")
plot(resanpp_CN)
shapiro.test(residuals(res_anpp_CN))
leveneTest(log(ANPP) ~ Treatment, data = subset(data2, Species=="CN "))

summary(res_anpp_CN)
anpp_emm_CN <- emmeans(res_anpp_CN, ~ Treatment) 
pairs(anpp_emm_CN, adjust="BH")

####

hist(subset(data2, Species == "LH")$ANPP)
res_anpp_LH <- aov(log(ANPP) ~ Treatment, data = subset(data2, Species=="LH"))
resanpp_LH <- residuals(res_anpp_LH, type="pearson")
plot(resanpp_LH)
shapiro.test(residuals(res_anpp_LH))
leveneTest(log(ANPP) ~ Treatment, data = subset(data2, Species=="LH"))

summary(res_anpp_LH)
anpp_emm_LH <- emmeans(res_anpp_LH, ~ Treatment) 
pairs(anpp_emm_LH, adjust="BH")
###########################################################################


# BA
hist(subset(data2, Species == "BA")$BNPP)
res_bnpp_BA <- aov(log(BNPP) ~ Treatment, data = subset(data2, Species=="BA"))
resbnpp_BA <- residuals(res_bnpp_BA, type="pearson")
plot(resbnpp_BA)
shapiro.test(residuals(res_bnpp_BA))
leveneTest(log(BNPP) ~ Treatment, data = subset(data2, Species=="BA"))

summary(res_bnpp_BA)
bnpp_emm_BA <- emmeans(res_bnpp_BA, ~ Treatment)
pairs(bnpp_emm_BA, adjust="BH")

####

# CN
hist(subset(data2, Species == "CN ")$BNPP)
res_bnpp_CN <- aov(log(BNPP) ~ Treatment, data = subset(data2, Species=="CN "))
resbnpp_CN <- residuals(res_bnpp_CN, type="pearson")
plot(resbnpp_CN)
shapiro.test(residuals(res_bnpp_CN))
leveneTest(log(BNPP) ~ Treatment, data = subset(data2, Species=="CN "))

summary(res_bnpp_CN)
bnpp_emm_CN <- emmeans(res_bnpp_CN, ~ Treatment)
pairs(bnpp_emm_CN, adjust="BH")

####

# LH
hist(subset(data2, Species == "LH")$BNPP)
res_bnpp_LH <- aov(log(BNPP) ~ Treatment, data = subset(data2, Species=="LH"))
resbnpp_LH <- residuals(res_bnpp_LH, type="pearson")
plot(resbnpp_LH)
shapiro.test(residuals(res_bnpp_LH))
leveneTest(log(BNPP) ~ Treatment, data = subset(data2, Species=="LH"))

summary(res_bnpp_LH)
bnpp_emm_LH <- emmeans(res_bnpp_LH, ~ Treatment)
pairs(bnpp_emm_LH, adjust="BH")

################################################################################################
# BA
hist(subset(data2, Species == "BA")$ANPP_BNPP_ratio)
res_ratio_BA <- aov(log(ANPP_BNPP_ratio) ~ Treatment, data = subset(data2, Species=="BA"))
resratio_BA <- residuals(res_ratio_BA, type="pearson")
plot(resratio_BA)
shapiro.test(residuals(res_ratio_BA))
leveneTest(log(ANPP_BNPP_ratio) ~ Treatment, data = subset(data2, Species=="BA"))

summary(res_ratio_BA)
ratio_emm_BA <- emmeans(res_ratio_BA, ~ Treatment)
pairs(ratio_emm_BA, adjust="BH")

####

# CN
hist(subset(data2, Species == "CN ")$ANPP_BNPP_ratio)
res_ratio_CN <- aov(log(ANPP_BNPP_ratio) ~ Treatment, data = subset(data2, Species=="CN "))
resratio_CN <- residuals(res_ratio_CN, type="pearson")
plot(resratio_CN)
shapiro.test(residuals(res_ratio_CN))
leveneTest(log(ANPP_BNPP_ratio) ~ Treatment, data = subset(data2, Species=="CN "))

summary(res_ratio_CN)
ratio_emm_CN <- emmeans(res_ratio_CN, ~ Treatment)
pairs(ratio_emm_CN, adjust="BH")

####

# LH
hist(subset(data2, Species == "LH")$ANPP_BNPP_ratio)
res_ratio_LH <- aov(log(ANPP_BNPP_ratio) ~ Treatment, data = subset(data2, Species=="LH"))
resratio_LH <- residuals(res_ratio_LH, type="pearson")
plot(resratio_LH)
shapiro.test(residuals(res_ratio_LH))
leveneTest(log(ANPP_BNPP_ratio) ~ Treatment, data = subset(data2, Species=="LH"))

summary(res_ratio_LH)
ratio_emm_LH <- emmeans(res_ratio_LH, ~ Treatment)
pairs(ratio_emm_LH, adjust="BH")

###################################################################################################

# BA
hist(subset(data2, Species == "BA")$PercN)
res_PercN_BA <- aov(PercN ~ Treatment, data = subset(data2, Species=="BA"))
resPercN_BA <- residuals(res_PercN_BA, type="pearson")
plot(resPercN_BA)
shapiro.test(residuals(res_PercN_BA))
leveneTest(PercN ~ Treatment, data = subset(data2, Species=="BA"))

summary(res_PercN_BA)
PercN_emm_BA <- emmeans(res_PercN_BA, ~ Treatment)
pairs(PercN_emm_BA, adjust="BH")

####

# CN
hist(subset(data2, Species == "CN ")$PercN)
res_PercN_CN <- aov(PercN ~ Treatment, data = subset(data2, Species=="CN "))
resPercN_CN <- residuals(res_PercN_CN, type="pearson")
plot(resPercN_CN)
shapiro.test(residuals(res_PercN_CN))
leveneTest(PercN ~ Treatment, data = subset(data2, Species=="CN "))

summary(res_PercN_CN)
PercN_emm_CN <- emmeans(res_PercN_CN, ~ Treatment)
pairs(PercN_emm_CN, adjust="BH")

####

# LH
hist(subset(data2, Species == "LH")$PercN)
res_PercN_LH <- aov(PercN ~ Treatment, data = subset(data2, Species=="LH"))
resPercN_LH <- residuals(res_PercN_LH, type="pearson")
plot(resPercN_LH)
shapiro.test(residuals(res_PercN_LH))
leveneTest(PercN ~ Treatment, data = subset(data2, Species=="LH"))

summary(res_PercN_LH)
PercN_emm_LH <- emmeans(res_PercN_LH, ~ Treatment)
pairs(PercN_emm_LH, adjust="BH")


#################################################################################################################
# BA
hist(subset(data2, Species == "BA")$Soil_NO3)
res_NO3_BA <- aov(Soil_NO3 ~ Treatment, data = subset(data2, Species=="BA"))
resNO3_BA <- residuals(res_NO3_BA, type="pearson")
plot(resNO3_BA)
shapiro.test(residuals(res_NO3_BA))
leveneTest(Soil_NO3 ~ Treatment, data = subset(data2, Species=="BA"))

summary(res_NO3_BA)
NO3_emm_BA <- emmeans(res_NO3_BA, ~ Treatment)
pairs(NO3_emm_BA, adjust="BH")

####

# CN
hist(subset(data2, Species == "CN ")$Soil_NO3)
res_NO3_CN <- aov(Soil_NO3 ~ Treatment, data = subset(data2, Species=="CN "))
resNO3_CN <- residuals(res_NO3_CN, type="pearson")
plot(resNO3_CN)
shapiro.test(residuals(res_NO3_CN))
leveneTest(Soil_NO3 ~ Treatment, data = subset(data2, Species=="CN "))

summary(res_NO3_CN)
NO3_emm_CN <- emmeans(res_NO3_CN, ~ Treatment)
pairs(NO3_emm_CN, adjust="BH")

####

# LH
hist(subset(data2, Species == "LH")$Soil_NO3)
res_NO3_LH <- aov(Soil_NO3 ~ Treatment, data = subset(data2, Species=="LH"))
resNO3_LH <- residuals(res_NO3_LH, type="pearson")
plot(resNO3_LH)
shapiro.test(residuals(res_NO3_LH))
leveneTest(Soil_NO3 ~ Treatment, data = subset(data2, Species=="LH"))

summary(res_NO3_LH)
NO3_emm_LH <- emmeans(res_NO3_LH, ~ Treatment)
pairs(NO3_emm_LH, adjust="BH")

############################################################################################################

# BA
hist(subset(data2, Species == "BA")$Soil_NH4)
res_NH4_BA <- aov(log(Soil_NH4) ~ Treatment, data = subset(data2, Species=="BA"))
resNH4_BA <- residuals(res_NH4_BA, type="pearson")
plot(resNH4_BA)
shapiro.test(residuals(res_NH4_BA))
leveneTest(log(Soil_NH4) ~ Treatment, data = subset(data2, Species=="BA"))

summary(res_NH4_BA)
NH4_emm_BA <- emmeans(res_NH4_BA, ~ Treatment)
pairs(NH4_emm_BA, adjust="BH")

####

# CN
hist(subset(data2, Species == "CN ")$Soil_NH4)
res_NH4_CN <- aov(log(Soil_NH4) ~ Treatment, data = subset(data2, Species=="CN "))
resNH4_CN <- residuals(res_NH4_CN, type="pearson")
plot(resNH4_CN)
shapiro.test(residuals(res_NH4_CN))
leveneTest(log(Soil_NH4) ~ Treatment, data = subset(data2, Species=="CN "))

summary(res_NH4_CN)
NH4_emm_CN <- emmeans(res_NH4_CN, ~ Treatment)
pairs(NH4_emm_CN, adjust="BH")

####

# LH
hist(subset(data2, Species == "LH")$Soil_NH4)
res_NH4_LH <- aov(log(Soil_NH4) ~ Treatment, data = subset(data2, Species=="LH"))
resNH4_LH <- residuals(res_NH4_LH, type="pearson")
plot(resNH4_LH)
shapiro.test(residuals(res_NH4_LH))
leveneTest(log(Soil_NH4) ~ Treatment, data = subset(data2, Species=="LH"))

summary(res_NH4_LH)
NH4_emm_LH <- emmeans(res_NH4_LH, ~ Treatment)
pairs(NH4_emm_LH, adjust="BH")

#####################################################
sink()
getwd()
########################################################################################
# probability of flowering - did they flower? #
Flowers2$flowered <- ifelse(Flowers2$Flower > 0, 1, 0)
glm(flowered ~ Treatment, family = binomial, data = Flowers2)
table(Flowers2$Treatment, Flowers2$flowered)
fisher.test(table(Flowers2$Treatment, Flowers2$flowered))

# intensity of flowering - if flowers, how many? #
Flowers3 <- Flowers2 %>%
  filter(flowered==1)
hist(Flowers3$Flower)
res_flower <- aov(log(Flower) ~ Treatment, data = Flowers3)
resflower <- residuals(res_flower, type="pearson")
plot(resflower)
shapiro.test(residuals(res_flower))
leveneTest(Flower ~ Treatment, data = Flowers3)

summary(res_flower)
flower_emm <- emmeans(res_flower, ~ Treatment, adjust="BH") 
pairs(flower_emm)

# Define custom colors
my_colors <- c("Control" = "#704020", "S1" = "#8B8C64", "S3" = "#d17200")

# violin #
ggplot(data = Flowers3, 
       aes(x = Treatment, y = Flower, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(
    width = 0.15,
    height = 0,
    shape = 21,
    size = 8,
    stroke = 1,
    color = "black",
    alpha = 0.8) +  
  ylab("Flower Number") +
  xlab("Inoculation Treatment")+
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8, fill = "black") + # mean
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Host",expression(italic(Vigna)))) + 
  scale_y_continuous(breaks = c(1, 2, 3)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))


#######################################################################################################
#### VIOLIN PLOTS ####
# -------------------- SETTINGS --------------------
fig_dir <- "C:/Users/alyoung6/UNCG/Dissertation/Legume Research/Projects/Inoculant Effectiveness Greenhouse Exp - Summer 2024/Results/Figures"
fig_width <- 1800
fig_height <- 1600
fig_dpi <- 96
my_colors <- c("Control" = "#704020", "S1" = "#8B8C64", "S3" = "#d17200")
treatment_levels <- c("Control", "S1", "S3")

# Install these packages once if needed:
# install.packages(c("ggplot2", "emmeans", "multcompView"))
library(ggplot2)
for (pkg in c("emmeans", "multcompView")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Install the required package first: ", pkg)
  }
}

# ASCII-only expression() labels avoid Windows encoding errors.
axis_labels <- list(
  NoduleNumber = expression("Nodule number (no. plant"^{-1} * ")"),
  TotalNoduleWeight = expression("Nodule biomass (g plant"^{-1} * ")"),
  AvgEthPPM = "Plant-level nitrogenase activity (ppm)",
  EthPPM_per_g = expression("Normalized nitrogenase activity (ppm g"^{-1} * ")"),
  ANPP = expression("Shoot biomass (g plant"^{-1} * ")"),
  BNPP = expression("Root biomass (g plant"^{-1} * ")"),
  PercN = "Leaf tissue N concentration (%)",
  ANPP_BNPP_ratio = "Shoot:root ratio",
  Soil_NO3 = "Soil nitrate (ppm)",
  Soil_NH4 = "Soil ammonium (ppm)"
)

# This table preserves the original individual panel settings.
# y_Control, y_Host, y_Vigna = preferred significance-letter heights.
# ymax = preferred top of y-axis; NA = automatic.
# accuracy = y tick-label decimal accuracy; NA = automatic.
# Letter identities are computed from the ANOVAs, not typed manually.
panel_settings <- read.table(text = "
species|variable|filename|model|y_Control|y_Host|y_Vigna|ymax|accuracy|breaks
BA|NoduleNumber|BANodNum.png|res_nod_BA|20|48|43|50|NA|auto
CN|NoduleNumber|CNNodNum.png|res_nod_CN|26|105|83|NA|NA|auto
LH|NoduleNumber|LHNodNum.png|res_nod_LH|27|52|55|60|NA|auto
BA|TotalNoduleWeight|NodWTBA.png|res_weight_BA|0.06|0.09|0.045|NA|0.01|auto
CN|TotalNoduleWeight|NodWTCN.png|res_weight_CN|0.03|0.10|0.10|NA|0.01|auto
LH|TotalNoduleWeight|NodWTLH.png|res_weight_LH|0.03|0.07|0.073|NA|0.01|auto
BA|AvgEthPPM|BAPlantNitAct.png|res_EthPPM_BA|20|160|45|NA|NA|auto
CN|AvgEthPPM|CNPlantNitAct.png|res_EthPPM_CN|15|110|90|NA|NA|auto
LH|AvgEthPPM|LHPlantNitAct.png|res_EthPPM_LH|15|165|70|NA|NA|auto
BA|EthPPM_per_g|BANormNitAct.png|res_EthPPM_per_g_BA|350|3100|2800|NA|NA|auto
CN|EthPPM_per_g|CNNormNitAct.png|res_EthPPM_per_g_CN|NA|NA|NA|NA|NA|auto
LH|EthPPM_per_g|LHNormNitAct.png|res_EthPPM_per_g_LH|1100|3300|1700|NA|NA|auto
BA|ANPP|BAANPP.png|res_anpp_BA|0.175|0.4|0.275|NA|NA|auto
CN|ANPP|CNANPP.png|res_anpp_CN|0.085|0.27|0.3|NA|NA|auto
LH|ANPP|LHANPP.png|res_anpp_LH|0.17|0.385|0.415|NA|NA|auto
BA|BNPP|BABNPP.png|res_bnpp_BA|1.25|1.250|0.5|1.25|NA|auto
CN|BNPP|CNBNPP.png|res_bnpp_CN|0.3|0.4|0.65|NA|NA|auto
LH|BNPP|LHBNPP.png|res_bnpp_LH|0.175|0.3|0.35|NA|NA|auto
BA|PercN|BALeafN.png|res_PercN_BA|3.3|4.45|4.3|5|NA|auto
CN|PercN|CNLeaf.png|res_PercN_CN|3.6|5.5|4.9|NA|NA|auto
LH|PercN|LHLeaf.png|res_PercN_LH|3.4|3.2|3.3|NA|NA|auto
BA|ANPP_BNPP_ratio|BARatio.png|res_ratio_BA|3.3|8.5|10|10|NA|ratio
CN|ANPP_BNPP_ratio|CNRatio.png|res_ratio_CN|1.8|3.4|3.4|NA|NA|auto
LH|ANPP_BNPP_ratio|LHRatio.png|res_ratio_LH|NA|NA|NA|NA|NA|auto
BA|Soil_NO3|BANO3.png|res_NO3_BA|1.00|1.10|1.14|1.25|0.01|auto
CN|Soil_NO3|CNNO3.png|res_NO3_CN|0.7|1.15|1.05|1.25|0.01|auto
LH|Soil_NO3|LHNO3.png|res_NO3_LH|1.15|1.15|1.25|1.25|0.01|auto
BA|Soil_NH4|BANH4.png|res_NH4_BA|3.7|4.40|5.6|6|0.1|ammonium_BA
CN|Soil_NH4|CNNH4.png|res_NH4_CN|5.25|4.65|4.77|6|0.1|auto
LH|Soil_NH4|LHNH4.png|res_NH4_LH|NA|NA|NA|4|0.1|auto
", header = TRUE, sep = "|", stringsAsFactors = FALSE,
                             strip.white = TRUE, na.strings = "NA")

# -------------------- SHARED THEME --------------------
panel_theme <- function(variable) {
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(colour = "black"),
    text = element_text(size = 65),
    axis.title.y = element_text(
      size = if (variable %in% c("AvgEthPPM", "EthPPM_per_g")) 55 else 65
    ),
    axis.text.x = element_text(size = 70),
    axis.text.y = element_text(size = 70),
    legend.position = "none",
    axis.ticks.length = grid::unit(0.1, "inch")
  )
}

get_panel_settings <- function(sp, variable) {
  setting <- panel_settings[panel_settings$species == sp &
                              panel_settings$variable == variable, , drop = FALSE]
  if (nrow(setting) != 1) stop("Unknown species/response combination: ", sp, " ", variable)
  setting
}

# -------------------- AUTOMATIC SIGNIFICANCE LETTERS --------------------
get_panel_letters <- function(sp, variable) {
  setting <- get_panel_settings(sp, variable)
  if (!exists(setting$model, envir = .GlobalEnv, inherits = FALSE)) {
    stop("Fit the final ANOVA first: ", setting$model)
  }
  model <- get(setting$model, envir = .GlobalEnv)
  p_anova <- summary(model)[[1]][1, "Pr(>F)"]
  
  if (!is.finite(p_anova)) stop("Could not obtain omnibus ANOVA p-value: ", setting$model)
  # Omit letters if the overall effect is not significant.
  if (p_anova >= 0.05) {
    return(setNames(rep("", length(treatment_levels)), treatment_levels))
  }
  
  emm <- emmeans::emmeans(model, ~ Treatment)
  emm_results <- as.data.frame(emm)
  # Order letters from lower to higher estimated treatment means.
  ordered_treatments <- as.character(
    emm_results$Treatment[order(emm_results$emmean)]
  )
  if (!setequal(ordered_treatments, treatment_levels)) {
    stop("Model does not contain the expected treatment levels: ", setting$model)
  }
  
  pairs <- as.data.frame(emmeans::contrast(emm, method = "pairwise", adjust = "BH"))
  pmat <- matrix(1, nrow = length(ordered_treatments),
                 ncol = length(ordered_treatments),
                 dimnames = list(ordered_treatments, ordered_treatments))
  for (i in seq_len(nrow(pairs))) {
    tr <- strsplit(as.character(pairs$contrast[i]), " - ", fixed = TRUE)[[1]]
    if (length(tr) != 2 || !all(tr %in% ordered_treatments) ||
        !is.finite(pairs$p.value[i])) {
      stop("Could not parse pairwise comparison: ", pairs$contrast[i])
    }
    pmat[tr[1], tr[2]] <- pairs$p.value[i]
    pmat[tr[2], tr[1]] <- pairs$p.value[i]
  }
  
  # Directly use the BH-adjusted p-values, avoiding CI adjustment warnings.
  labs <- multcompView::multcompLetters(pmat, threshold = 0.05)$Letters
  labs[treatment_levels]
}

# -------------------- MAKE ANY INDIVIDUAL PANEL --------------------
make_panel <- function(sp, variable) {
  setting <- get_panel_settings(sp, variable)
  data_source <- if (variable %in% c("AvgEthPPM", "EthPPM_per_g")) {
    AvgIndArea
  } else {
    data2
  }
  
  # Preserve CN's existing trailing-space convention and remove only non-finite values.
  keep <- trimws(as.character(data_source$Species)) == sp &
    is.finite(data_source[[variable]]) &
    as.character(data_source$Treatment) %in% treatment_levels
  df <- data_source[!is.na(keep) & keep, , drop = FALSE]
  df$Treatment <- factor(as.character(df$Treatment), levels = treatment_levels)
  if (!all(treatment_levels %in% as.character(df$Treatment))) {
    stop("Missing treatment data: ", sp, " ", variable)
  }
  
  # Raw observations and raw arithmetic means; jitter only along x.
  p <- ggplot(df, aes(x = Treatment, y = .data[[variable]], fill = Treatment)) +
    geom_violin(trim = TRUE, alpha = 0.5) +
    geom_point(position = position_jitter(width = 0.15, height = 0, seed = 2026),
               shape = 21, size = 8, stroke = 1, color = "black", alpha = 0.8) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 8,
                 fill = "black", color = "black") +
    ylab(axis_labels[[variable]]) +
    xlab("Inoculation Treatment") +
    scale_fill_manual(values = my_colors) +
    scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) +
    panel_theme(variable)
  
  # Preserve original rounding and selected tick breaks.
  y_labels <- if (is.na(setting$accuracy)) waiver() else
    scales::label_number(accuracy = setting$accuracy)
  y_breaks <- switch(setting$breaks,
                     ratio = c(0, 3, 6, 9),
                     ammonium_BA = 0:5,
                     auto = waiver())
  p <- p + scale_y_continuous(labels = y_labels, breaks = y_breaks)
  
  # Preserve preferred manual annotation heights; move a letter up only if a
  # real observation would overlap it. Use an automatic height if none is supplied.
  labs <- get_panel_letters(sp, variable)
  y_max_by_treatment <- tapply(df[[variable]], df$Treatment, max)
  data_range <- range(df[[variable]])
  gap <- max(diff(data_range) * 0.04, abs(data_range[2]) * 0.01, 1e-8)
  preferred_y <- as.numeric(unlist(setting[1, c("y_Control", "y_Host", "y_Vigna")],
                                   use.names = FALSE))
  letter_y <- ifelse(is.na(preferred_y),
                     unname(y_max_by_treatment[treatment_levels]) + gap,
                     pmax(preferred_y, unname(y_max_by_treatment[treatment_levels]) + gap))
  lab_data <- data.frame(
    Treatment = factor(treatment_levels, levels = treatment_levels),
    y = letter_y,
    label = unname(labs)
  )
  lab_data <- lab_data[nzchar(lab_data$label), , drop = FALSE]
  if (nrow(lab_data)) {
    p <- p + geom_text(data = lab_data, aes(x = Treatment, y = y, label = label),
                       inherit.aes = FALSE, size = 25)
  }
  
  # Coordinate limits zoom the display without changing the plotted density
  # or means. Expand any original preferred limit that would hide a real point.
  if (!is.na(setting$ymax)) {
    upper <- max(c(setting$ymax, data_range[2], lab_data$y))
    lower <- min(0, data_range[1])
    p <- p + coord_cartesian(ylim = c(lower, upper))
  }
  
  p
}

# -------------------- EXPORT --------------------
save_panels <- function(species = c("BA", "CN", "LH"),
                        variables = names(axis_labels),
                        folder = fig_dir,
                        overwrite = FALSE) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  selected <- panel_settings[panel_settings$species %in% species &
                               panel_settings$variable %in% variables, , drop = FALSE]
  if (!nrow(selected)) stop("No matching panels selected.")
  for (i in seq_len(nrow(selected))) {
    setting <- selected[i, ]
    path <- file.path(folder, setting$filename)
    if (file.exists(path) && !overwrite) {
      message("Skipped existing file: ", path, " (set overwrite = TRUE to replace)")
      next
    }
    p <- make_panel(setting$species, setting$variable)
    ggsave(filename = path, plot = p,
           width = fig_width, height = fig_height, units = "px",
           dpi = fig_dpi, bg = "white")
    message("Saved: ", path)
  }
  invisible(normalizePath(folder, mustWork = TRUE))
}

# Generate and save all 30 panels
save_panels(overwrite = TRUE)












############### VIOLIN PLOTS ########################################################################
# Define custom colors
my_colors <- c("Control" = "#704020", "S1" = "#8B8C64", "S3" = "#d17200")

#save all as 1800x1600
# NODULE NUMBER #
# BA #
ggplot(data = subset(data2, Species == "BA"), 
       aes(x = Treatment, y = NoduleNumber , fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5)+
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  ylab("Nodule number (no. plant⁻¹)") +
  xlab("Inoculation Treatment")+
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8, fill = "black") + # mean
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  ylim(0,50) + 
  annotate("text", x = 1, y = 20, label = "a", size = 25) +
  annotate("text", x = 2, y = 48, label = "b", size = 25) +
  annotate("text", x = 3, y = 43, label = "b", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# CN #
ggplot(data = subset(data2, Species == "CN "), 
       aes(x = Treatment, y = NoduleNumber, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5)+
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  ylab("Nodule number (no. plant⁻¹)") +
  xlab("Inoculation Treatment")+
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8, fill = "black") + # mean
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  annotate("text", x = 1, y = 26, label = "a", size = 25) +
  annotate("text", x = 2, y = 105, label = "c", size = 25) +
  annotate("text", x = 3, y = 83, label = "b", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# LH #
ggplot(data = subset(data2, Species == "LH"), 
       aes(x = Treatment, y = NoduleNumber, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5)+
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  ylab("Nodule number (no. plant⁻¹)") +
  xlab("Inoculation Treatment")+
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8, fill = "black") + # mean
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  annotate("text", x = 1, y = 27, label = "a", size = 25) +
  annotate("text", x = 2, y = 52, label = "c", size = 25) +
  annotate("text", x = 3, y = 55, label = "b", size = 25) +
  coord_cartesian(ylim = c(0,60)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# NODULE BIOMASS #
# BA #
ggplot(data = subset(data2, Species == "BA"), 
       aes(x = Treatment, y = TotalNoduleWeight, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5)+
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  ylab("Nodule biomass (g plant⁻¹)") +
  xlab("Inoculation Treatment")+
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8, fill = "black") + # mean
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  annotate("text", x = 1, y = 0.06, label = "b", size = 25) +
  annotate("text", x = 2, y = 0.09, label = "b", size = 25) +
  annotate("text", x = 3, y = 0.045, label = "a", size = 25) +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.01)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))


# CN #
ggplot(data = subset(data2, Species == "CN "), 
       aes(x = Treatment, y = TotalNoduleWeight, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5)+
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  ylab("Nodule biomass (g plant⁻¹)") +
  xlab("Inoculation Treatment")+
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8, fill = "black") + # mean
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  annotate("text", x = 1, y = 0.03, label = "a", size = 25) +
  annotate("text", x = 2, y = 0.10, label = "b", size = 25) +
  annotate("text", x = 3, y = 0.10, label = "b", size = 25) +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.01)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# LH #
ggplot(data = subset(data2, Species == "LH"), 
       aes(x = Treatment, y = TotalNoduleWeight, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  ylab("Nodule biomass (g plant⁻¹)") +
  xlab("Inoculation Treatment")+
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8, fill = "black") + # mean
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  annotate("text", x = 1, y = 0.03, label = "a", size = 25) +
  annotate("text", x = 2, y = 0.07, label = "b", size = 25) +
  annotate("text", x = 3, y = 0.073, label = "a", size = 25) +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.01)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))


# PLANT-LEVEL NITROGENASE ACTIVITY #
# BA #
ggplot(data = subset(AvgIndArea, Species == "BA"),
       aes(x = Treatment, y = AvgEthPPM, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  ylab("Plant-level nitrogenase activity (ppm)") +
  xlab("Inoculation Treatment")+
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  annotate("text", x = 1, y = 20, label = "a", size = 25) +
  annotate("text", x = 2, y = 160, label = "b", size = 25) +
  annotate("text", x = 3, y = 45, label = "a", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        axis.title.y = element_text(size = 55),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# CN #
ggplot(data = subset(AvgIndArea, Species == "CN "),
       aes(x = Treatment, y = AvgEthPPM, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  ylab("Plant-level nitrogenase activity (ppm)") +
  xlab("Inoculation Treatment")+
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  annotate("text", x = 1, y = 15, label = "a", size = 25) +
  annotate("text", x = 2, y = 110, label = "b", size = 25) +
  annotate("text", x = 3, y = 90, label = "ab", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        axis.title.y = element_text(size = 55),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# LH #
ggplot(data = subset(AvgIndArea, Species == "LH"),
       aes(x = Treatment, y = AvgEthPPM, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5)+
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  ylab("Plant-level nitrogenase activity (ppm)") +
  xlab("Inoculation Treatment")+
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  annotate("text", x = 1, y = 15, label = "a", size = 25) +
  annotate("text", x = 2, y = 165, label = "b", size = 25) +
  annotate("text", x = 3, y = 70, label = "b", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        axis.title.y = element_text(size = 55),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))


# BIOMASS-NORMALIZED NITROGENASE ACTIVITY #
# BA #
ggplot(data = subset(AvgIndArea, Species == "BA" & is.finite(EthPPM_per_g)), 
       aes(x = Treatment, y = EthPPM_per_g, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15, height = 0, shape = 21, size = 8,
              stroke = 1, color = "black", alpha = 0.8) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8,
               fill = "black", color = "black") +
  ylab(expression("Normalized nitrogenase activity (ppm g"^{-1}*")")) +
  xlab("Inoculation Treatment") +
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) +
  annotate("text", x = 1, y = 350, label = "a", size = 25) +
  annotate("text", x = 2, y = 3100, label = "b", size = 25) +
  annotate("text", x = 3, y = 2800, label = "a", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.title.y = element_text(size = 55),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# CN #
ggplot(data = subset(AvgIndArea, Species == "CN " & is.finite(EthPPM_per_g)), 
       aes(x = Treatment, y = EthPPM_per_g, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15, height = 0, shape = 21, size = 8,
              stroke = 1, color = "black", alpha = 0.8) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8,
               fill = "black", color = "black") +
  ylab(expression("Normalized nitrogenase activity (ppm g"^{-1}*")")) +
  xlab("Inoculation Treatment") +
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.title.y = element_text(size = 55),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# LH #
ggplot(data = subset(AvgIndArea, Species == "LH" & is.finite(EthPPM_per_g)), 
       aes(x = Treatment, y = EthPPM_per_g, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15, height = 0, shape = 21, size = 8,
              stroke = 1, color = "black", alpha = 0.8) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8,
               fill = "black", color = "black") +
  ylab(expression("Normalized nitrogenase activity (ppm g"^{-1}*")")) +
  xlab("Inoculation Treatment") +
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) +
  annotate("text", x = 1, y = 1100, label = "a", size = 25) +
  annotate("text", x = 2, y = 3300, label = "b", size = 25) +
  annotate("text", x = 3, y = 1700, label = "b", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.title.y = element_text(size = 55),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))


# SHOOT BIOMASS #
# BA #
ggplot(data = subset(data2, Species == "BA"), 
       aes(x = Treatment, y = ANPP, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15, height = 0, shape = 21, size = 8, stroke = 1, color = "black", alpha = 0.8) +    
  ylab("Shoot biomass (g)") +
  xlab("Inoculation Treatment")+
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8, fill = "black") + # mean
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  annotate("text", x = 1, y = 0.175, label = "a", size = 25) +
  annotate("text", x = 2, y = 0.4, label = "c", size = 25) +
  annotate("text", x = 3, y = 0.275, label = "b", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# CN #
ggplot(data = subset(data2, Species == "CN "), 
       aes(x = Treatment, y = ANPP, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  ylab("Shoot biomass (g)") +
  xlab("Inoculation Treatment")+
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8, fill = "black") + # mean
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  annotate("text", x = 1, y = 0.085, label = "a", size = 25) +
  annotate("text", x = 2, y = 0.27, label = "b", size = 25) +
  annotate("text", x = 3, y = 0.3, label = "b", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# LH #
ggplot(data = subset(data2, Species == "LH"), 
       aes(x = Treatment, y = ANPP, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  ylab("Shoot biomass (g)") +
  xlab("Inoculation Treatment")+
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8, fill = "black") + # mean
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  annotate("text", x = 1, y = 0.17, label = "a", size = 25) +
  annotate("text", x = 2, y = 0.385, label = "b", size = 25) +
  annotate("text", x = 3, y = 0.415, label = "b", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))


# ROOT BIOMASS #
# BA #
ggplot(data = subset(data2, Species == "BA"), 
       aes(x = Treatment, y = BNPP, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  ylab("Root biomass (g)") +
  xlab("Inoculation Treatment")+
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8, fill = "black") + # mean
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  annotate("text", x = 1, y = 1.25, label = "c", size = 25) +
  annotate("text", x = 2, y = 1.250, label = "b", size = 25) +
  annotate("text", x = 3, y = 0.5, label = "a", size = 25) +
  ylim(0.0, 1.25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# CN #
ggplot(data = subset(data2, Species == "CN "), 
       aes(x = Treatment, y = BNPP, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  ylab("Root biomass (g)") +
  xlab("Inoculation Treatment")+
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8, fill = "black") + # mean
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  annotate("text", x = 1, y = 0.3, label = "a", size = 25) +
  annotate("text", x = 2, y = 0.4, label = "b", size = 25) +
  annotate("text", x = 3, y = 0.65, label = "c", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# LH #
ggplot(data = subset(data2, Species == "LH"), 
       aes(x = Treatment, y = BNPP, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  ylab("Root biomass (g)") +
  xlab("Inoculation Treatment")+
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8, fill = "black") + # mean
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  annotate("text", x = 1, y = 0.175, label = "a", size = 25) +
  annotate("text", x = 2, y = 0.3, label = "c", size = 25) +
  annotate("text", x = 3, y = 0.35, label = "b", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))


# LEAF TISSUE NITROGEN CONCENTRATION #
# BA #
ggplot(data = subset(data2, Species == "BA"), 
       aes(x = Treatment, y = PercN, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  ylab("Leaf nitrogen concentration (%)") +
  xlab("Inoculation Treatment")+
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  coord_cartesian(ylim = c(0,5)) +
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  annotate("text", x = 1, y = 3.3, label = "a", size = 25) +
  annotate("text", x = 2, y = 4.45, label = "b", size = 25) +
  annotate("text", x = 3, y = 4.3, label = "b", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# CN #
ggplot(data = subset(data2, Species == "CN "), 
       aes(x = Treatment, y = PercN, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  ylab("Leaf nitrogen concentration (%)") +
  xlab("Inoculation Treatment")+
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  annotate("text", x = 1, y = 3.6, label = "a", size = 25) +
  annotate("text", x = 2, y = 5.5, label = "c", size = 25) +
  annotate("text", x = 3, y = 4.9, label = "b", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# LH #
ggplot(data = subset(data2, Species == "LH"), 
       aes(x = Treatment, y = PercN, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  ylab("Leaf nitrogen concentration (%)") +
  xlab("Inoculation Treatment")+
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  annotate("text", x = 1, y = 3.4, label = "a", size = 25) +
  annotate("text", x = 2, y = 3.2, label = "b", size = 25) +
  annotate("text", x = 3, y = 3.3, label = "b", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))


# SHOOT:ROOT RATIO #
# BA #
ggplot(data = subset(data2, Species == "BA"), 
       aes(x = Treatment, y = ANPP_BNPP_ratio, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  ylab("Shoot:root ratio") +
  xlab("Inoculation Treatment")+
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  scale_y_continuous(breaks = c(0, 3, 6, 9),limits = c(0, 10)) +  
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  annotate("text", x = 1, y = 3.3, label = "a", size = 25) +
  annotate("text", x = 2, y = 8.5, label = "b", size = 25) +
  annotate("text", x = 3, y = 10, label = "b", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# CN #
ggplot(data = subset(data2, Species == "CN "), 
       aes(x = Treatment, y = ANPP_BNPP_ratio, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  ylab("Shoot:root ratio") +
  xlab("Inoculation Treatment")+
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  annotate("text", x = 1, y = 1.8, label = "a", size = 25) +
  annotate("text", x = 2, y = 3.4, label = "b", size = 25) +
  annotate("text", x = 3, y = 3.4, label = "b", size = 25) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# LH #
ggplot(data = subset(data2, Species == "LH"), 
       aes(x = Treatment, y = ANPP_BNPP_ratio, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  ylab("Shoot:root ratio") +
  xlab("Inoculation Treatment")+
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))


# SOIL NITRATE #
# BA #
ggplot(data = subset(data2, Species == "BA" & !is.na(Soil_NO3)), 
       aes(x = Treatment, y = Soil_NO3, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  ylab("Soil nitrate (ppm)") +
  xlab("Inoculation Treatment")+
  stat_summary(fun = mean, geom = "point", shape = 23, size = 8, fill = "black") + # mean
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  annotate("text", x = 1, y = 1.00, label = "a", size = 25) +
  annotate("text", x = 2, y = 1.10, label = "b", size = 25) +
  annotate("text", x = 3, y = 1.14, label = "b", size = 25) +
  coord_cartesian(ylim = c(0,1.25)) +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.01)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# CN #
ggplot(data = subset(data2, Species == "CN " & !is.na(Soil_NO3)), 
       aes(x = Treatment, y = Soil_NO3, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  ylab("Soil nitrate (ppm)") +
  xlab("Inoculation Treatment")+
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  annotate("text", x = 1, y = 0.7, label = "a", size = 25) +
  annotate("text", x = 2, y = 1.15, label = "b", size = 25) +
  annotate("text", x = 3, y = 1.05, label = "b", size = 25) +
  coord_cartesian(ylim = c(0,1.25)) +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.01)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# LH #
ggplot(data = subset(data2, Species == "LH" & !is.na(Soil_NO3)), 
       aes(x = Treatment, y = Soil_NO3, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  ylab("Soil nitrate (ppm)") +
  xlab("Inoculation Treatment")+
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  annotate("text", x = 1, y = 1.15, label = "a", size = 25) +
  annotate("text", x = 2, y = 1.15, label = "b", size = 25) +
  annotate("text", x = 3, y = 1.25, label = "b", size = 25) +
  coord_cartesian(ylim = c(0,1.25)) +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.01)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))


# SOIL AMMONIUM #
# BA #
ggplot(data = subset(data2, Species == "BA" & !is.na(Soil_NH4)), 
       aes(x = Treatment, y = Soil_NH4, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  ylab("Soil ammonium (ppm)") +
  xlab("Inoculation Treatment")+
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  annotate("text", x = 1, y = 3.7, label = "a", size = 25) +
  annotate("text", x = 2, y = 4.40, label = "b", size = 25) +
  annotate("text", x = 3, y = 5.6, label = "b", size = 25) +
  scale_y_continuous(
    breaks = 0:5,
    labels = scales::label_number(accuracy = 0.1)) +
  coord_cartesian(ylim = c(0,6)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# CN #
ggplot(data = subset(data2, Species == "CN " & !is.na(Soil_NH4)), 
       aes(x = Treatment, y = Soil_NH4, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  ylab("Soil ammonium (ppm)") +
  xlab("Inoculation Treatment")+
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  annotate("text", x = 1, y = 5.25, label = "a", size = 25) +
  annotate("text", x = 2, y = 4.65, label = "a", size = 25) +
  annotate("text", x = 3, y = 4.77, label = "b", size = 25) +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.1)) +
  coord_cartesian(ylim = c(0,6)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))

# LH #
ggplot(data = subset(data2, Species == "LH" & !is.na(Soil_NH4)), 
       aes(x = Treatment, y = Soil_NH4, fill = Treatment)) +
  geom_violin(trim = TRUE, alpha = 0.5) +
  geom_jitter(width = 0.15,shape = 21,size = 8,stroke = 1,color = "black",alpha = 0.8) +
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  ylab("Soil ammonium (ppm)") +
  xlab("Inoculation Treatment")+
  scale_fill_manual(values = my_colors) +
  scale_x_discrete(labels = c("Control", "Host", expression(italic(Vigna)))) + 
  stat_summary(fun = mean,geom = "point",shape = 23,size = 8,fill = "black",color = "black") +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.1)) +
  coord_cartesian(ylim = c(0,4)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 65),
        axis.text.x = element_text(size = 70),
        axis.text.y = element_text(size = 70),
        legend.position = "none",
        axis.ticks.length = unit(0.1, "inch"))
