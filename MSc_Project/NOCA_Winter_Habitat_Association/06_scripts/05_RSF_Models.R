# Script based on Kristen Lalla, Vanessa Poirier and Barbara Frei

#.libPaths("D:/R Packages")

library(lme4)
library(ggplot2)
library(car)
library(tidyverse)
library(corrplot)
library(MuMIn)
library(cowplot)
library(ResourceSelection)
library(corrplot)
library(dplyr)
library(performance) # for Nakagawa conditional/marginal R2
library(partR2)
library(splines)
library(pROC)
library(logistf)

# =============================================================================================== #
# 1. LOADING DATA & CHECKING FOR COLINEARITY FOR ALL YEARS COMBINED                               #
# =============================================================================================== #
#### Load data and check for colinearity ####

# Anne-Marie's filepaths.
obs.2223 <- read.csv("03_processed_data/noca_obs_df_mea_sd_2223.csv")
random.2223 <- read.csv("03_processed_data/noca_ran_df_mea_sd_2223.csv")

obs.2324 <- read.csv("03_processed_data/noca_obs_df_mea_sd_2324.csv")
random.2324 <- read.csv("03_processed_data/noca_ran_df_mea_sd_2324.csv")

obs.2425 <- read.csv("03_processed_data/noca_obs_df_mea_sd_2425.csv")
random.2425 <- read.csv("03_processed_data/noca_ran_df_mea_sd_2425.csv")


random.2223 <- random.2223 %>% 
  dplyr::rename(Lat = randLat,
                Lon = randLon)
random.2324 <- random.2324 %>% 
  dplyr::rename(Lat = randLat,
                Lon = randLon)
random.2425 <- random.2425 %>% 
  dplyr::rename(Lat = randLat,
                Lon = randLon)

# Combine used and available data
obs.2223 <- obs.2223 %>% 
  mutate(Used = 1)
random.2223 <- random.2223 %>% 
  mutate(Used = 0)
# Combine used and available data
obs.2324 <- obs.2324 %>% 
  mutate(Used = 1)
random.2324 <- random.2324 %>% 
  mutate(Used = 0)
# Combine used and available data
obs.2425 <- obs.2425 %>% 
  mutate(Used = 1)
random.2425 <- random.2425 %>% 
  mutate(Used = 0)

obs.2223$ID <- as.factor(obs.2223$ID)
obs.2324$ID <- as.factor(obs.2324$ID)
obs.2425$ID <- as.factor(obs.2425$ID)

random.2223$ID <- as.factor(random.2223$ID)
random.2324$ID <- as.factor(random.2324$ID)
random.2425$ID <- as.factor(random.2425$ID)

obs.2223$Winter <- as.factor(obs.2223$Winter)
obs.2324$Winter <- as.factor(obs.2324$Winter)
obs.2425$Winter <- as.factor(obs.2425$Winter)

random.2223$Winter <- as.factor(random.2223$Winter)
random.2324$Winter <- as.factor(random.2324$Winter)
random.2425$Winter <- as.factor(random.2425$Winter)

obs.2223$Site <- as.factor(obs.2223$Site)
obs.2324$Site <- as.factor(obs.2324$Site)
obs.2425$Site <- as.factor(obs.2425$Site)

random.2223$Site <- as.factor(random.2223$Site)
random.2324$Site <- as.factor(random.2324$Site)
random.2425$Site <- as.factor(random.2425$Site)


rsf_data <- bind_rows(obs.2223, obs.2324, obs.2425, random.2223, random.2324, random.2425)

# =============================================================================================== #
# 1b. TESTING FOR CORRELATION BETWEEN BUFFER-SCALE VARIABLES                                     #
# =============================================================================================== #

# Select the key variables at each scale for correlation testing
# Do this for the full dataset and per site

buffer_vars <- rsf_data %>%
  dplyr::select(
    # Vegetation height mean
    Mean_Veg_Height_25_m, Mean_Veg_Height_50_m, Mean_Veg_Height_100_m, Mean_Veg_Height_200_m,
    # Vegetation height SD
    Sd_Veg_Height_25_m, Sd_Veg_Height_50_m, Sd_Veg_Height_100_m, Sd_Veg_Height_200_m,
    # Population density
    mean_Pop_Dens_25_m, mean_Pop_Dens_50_m, mean_Pop_Dens_100_m, mean_Pop_Dens_200_m,
    # Road length
    Road_Length_25_m, Road_Length_50_m, Road_Length_100_m, Road_Length_200_m
  )

# 1. Pearson correlation matrix
cor_matrix <- cor(buffer_vars, use = "complete.obs", method = "pearson")
print(round(cor_matrix, 2))

# 2. Visual correlation plot — look for dark red/blue blocks across scales
corrplot(cor_matrix,
         method = "color",
         type = "upper",
         tl.cex = 0.7,
         addCoef.col = "black",
         number.cex = 0.5,
         title = "Correlation between buffer-scale variables",
         mar = c(0, 0, 2, 0))

# 3. Focus on cross-scale correlations for each variable type
# This is the most targeted way to answer the reviewer

cross_scale_cor <- function(data, var_prefix, scales = c("25_m", "50_m", "100_m", "200_m"), label) {
  vars <- paste0(var_prefix, scales)
  mat <- cor(data[, vars], use = "complete.obs")
  cat("\n--- Cross-scale correlations for", label, "---\n")
  print(round(mat, 3))
}

cross_scale_cor(rsf_data, "Mean_Veg_Height_", label = "Mean Vegetation Height")
cross_scale_cor(rsf_data, "Sd_Veg_Height_",   label = "SD Vegetation Height")
cross_scale_cor(rsf_data, "mean_Pop_Dens_",    label = "Population Density")
cross_scale_cor(rsf_data, "Road_Length_",      label = "Road Length")

# 4. Repeat per site for completeness (since your models are site-specific)
for (site_name in c("MBO", "BDU", "CON")) {
  site_data <- switch(site_name,
                      MBO = rsf_data_MBO,
                      BDU = rsf_data_BDU,
                      CON = rsf_data_CON
  )
  cat("\n========== Site:", site_name, "==========\n")
  cross_scale_cor(site_data, "Mean_Veg_Height_", label = "Mean Veg Height")
  cross_scale_cor(site_data, "Sd_Veg_Height_",   label = "SD Veg Height")
  cross_scale_cor(site_data, "mean_Pop_Dens_",    label = "Population Density")
  cross_scale_cor(site_data, "Road_Length_",      label = "Road Length")
}


# # Let's first try with all the data for all the years.
# rsf_model_25 <- glm(Used ~ Mean_Veg_Height_25_m + 
#                       Sd_Veg_Height_25_m + 
#                       mean_Pop_Dens_25_m + 
#                       Road_Length_25_m + 
#                       Dist_to_Nearest_Feeder_m, family = binomial(link = "logit"), data = rsf_data)
# rsf_model_50 <- glm(Used ~ Mean_Veg_Height_50_m + 
#                       Sd_Veg_Height_50_m + 
#                       mean_Pop_Dens_50_m + 
#                       Road_Length_50_m + 
#                       Dist_to_Nearest_Feeder_m, family = binomial(link = "logit"), data = rsf_data)
# rsf_model_100 <- glm(Used ~ Mean_Veg_Height_100_m + 
#                        Sd_Veg_Height_100_m + 
#                        mean_Pop_Dens_100_m + 
#                        Road_Length_100_m + 
#                        Dist_to_Nearest_Feeder_m, family = binomial(link = "logit"), data = rsf_data)
# rsf_model_200 <- glm(Used ~ Mean_Veg_Height_200_m + 
#                        Sd_Veg_Height_200_m + 
#                        mean_Pop_Dens_200_m + 
#                        Road_Length_200_m + 
#                        Dist_to_Nearest_Feeder_m, family = binomial(link = "logit"), data = rsf_data)
# 
# summary(rsf_model_25) # AIC = 2472.4 <---
# summary(rsf_model_50) # AIC = 2523.3
# summary(rsf_model_100) # AIC = 2557
# summary(rsf_model_200) # AIC = 2552
# # Best model is the 25 meters model.
# vif(rsf_model_25) 
# vif(rsf_model_50)
# vif(rsf_model_100)
# vif(rsf_model_200) # All VIF < 10.
# 
# 
# 
# 
# ## prepare data by scaling
# noca_data_scaled.df <- rsf_data
# noca_data_scaled.df[,c(8:76)]  <-  scale(noca_data_scaled.df[,c(8:76)], center = TRUE, scale = TRUE)
# noca_data_scaled.df$ID <- as.factor(noca_data_scaled.df$ID)
# noca_data_scaled.df$Winter <- as.factor(noca_data_scaled.df$Winter)
# noca_data_scaled.df$Site <- as.factor(noca_data_scaled.df$Site)
# 
# # Candidate models for all of the data, using 25m buffer.
# noca_data_full_25 <- glmer(Used ~ Mean_Veg_Height_25_m + 
#                              Sd_Veg_Height_25_m + 
#                              mean_Pop_Dens_25_m + 
#                              Road_Length_25_m + 
#                              Dist_to_Nearest_Feeder_m +
#                              (1|Winter) + 
#                              (1|ID) + 
#                              (1|Site), family = binomial(link = "logit"), data = noca_data_scaled.df)
# 
# noca_tree_height <- glmer(Used ~ Mean_Veg_Height_25_m + 
#                             (1|Winter) + 
#                             (1|ID) + 
#                             (1|Site), family = binomial(link = "logit"), data = noca_data_scaled.df)
# 
# noca_tree_div <- glmer(Used ~ Sd_Veg_Height_25_m + 
#                          (1|Winter) + 
#                          (1|ID) + 
#                          (1|Site), family = binomial(link = "logit"), data = noca_data_scaled.df)
# 
# noca_human_model <- glmer(Used ~ mean_Pop_Dens_25_m + 
#                             Road_Length_25_m + 
#                             Dist_to_Nearest_Feeder_m +
#                             (1|Winter) + 
#                             (1|ID) + 
#                             (1|Site), family = binomial(link = "logit"), data = noca_data_scaled.df)
# 
# noca_data_null_25 <- glmer(Used ~ (1|Winter) + 
#                              (1|ID) + 
#                              (1|Site), family = binomial(link = "logit"), data = noca_data_scaled.df)
# 
# # Comparing candidate set - the full model is the best one.
# noca_data_AIC <- AIC(noca_data_full_25, noca_tree_height, noca_tree_div, noca_human_model, noca_data_null_25)
# noca_data_AIC
# # Full model is the best with AIC = 2451.912
# summary(noca_data_full_25)
# 
# 
# # summary of each model
# summary(noca_data_full_25)
# summary(noca_tree_height)
# summary(noca_tree_div)
# summary(noca_data_null_25)
# 
# # compare marginal vs conditional
# r.squaredGLMM(noca_data_full_25, nullfx =noca_data_null_25)
# 
# #H-S GOF test 
# hoslem.test(rsf_data$Used, fitted(noca_data_full_25), g = 10)
# hoslem.test(rsf_data$Used, fitted(noca_tree_height), g = 10)
# hoslem.test(rsf_data$Used, fitted(noca_tree_div), g = 10)
# hoslem.test(rsf_data$Used, fitted(noca_human_model), g = 10)
# # Every p-value < 0.05 meaning no model fits the data.


# =============================================================================================== #
# 2. INVESTIGATING HABITAT SELECTION SCALE FOR 3 SITES                                            #
# =============================================================================================== #
# Prepare 4 models for each of the scale and each site including the vegetation variables.

rsf_data_MBO <- rsf_data %>% 
  filter(Site %in% c(1,2))

rsf_data_BDU <- rsf_data %>% 
  filter(Site %in% c(3,4))

rsf_data_CON <- rsf_data %>% 
  filter(Site %in% c(5,6))

# MBO.
# Creating models including all the variables, at the 4 different scales.

rsf_model_MBO_25 <- glm(Used ~ Mean_Veg_Height_25_m + 
                          Sd_Veg_Height_25_m + 
                          mean_Pop_Dens_25_m + 
                          Road_Length_25_m +
                          Dist_to_Nearest_Feeder_m, family = binomial(link = "logit"), data = rsf_data_MBO)
rsf_model_MBO_50 <- glm(Used ~ Mean_Veg_Height_50_m + 
                          Sd_Veg_Height_50_m + 
                          mean_Pop_Dens_50_m + 
                          Road_Length_50_m +
                          Dist_to_Nearest_Feeder_m, family = binomial(link = "logit"), data = rsf_data_MBO)
rsf_model_MBO_100 <- glm(Used ~ Mean_Veg_Height_100_m + 
                           Sd_Veg_Height_100_m + 
                           mean_Pop_Dens_100_m + 
                           Road_Length_100_m +
                           Dist_to_Nearest_Feeder_m, family = binomial(link = "logit"), data = rsf_data_MBO)
rsf_model_MBO_200 <- glm(Used ~ Mean_Veg_Height_200_m + 
                           Sd_Veg_Height_200_m + 
                           mean_Pop_Dens_200_m + 
                           Road_Length_200_m +
                           Dist_to_Nearest_Feeder_m, family = binomial(link = "logit"), data = rsf_data_MBO)

# Comparing AICs for all of the models.
noca_MBO_AIC <- AIC(rsf_model_MBO_25, rsf_model_MBO_50, rsf_model_MBO_100, rsf_model_MBO_200)
noca_MBO_AIC
# 25 meters = 1456.957
# 50 meters = 1439.941 <--- Over 10 AIC point difference.
# 100 meters = 1493.194
# 200 meters = 1486.899

library(AICcmodavg) # more info AICc

models <- list(rsf_model_MBO_25, rsf_model_MBO_50, rsf_model_MBO_100, rsf_model_MBO_200) #define list of models
mod.names <- c('25 m', '50 m', '100 m', '200 m') #specify model names

aictab(cand.set = models, modnames = mod.names)

model_list <- list(rsf_model_MBO_25, rsf_model_MBO_50, rsf_model_MBO_100, rsf_model_MBO_200)
model_names <- c('25 m', '50 m', '100 m', '200 m')

aic_values <- sapply(model_list, AIC)

aic_table <- data.frame(
  Model = model_names,
  AIC = aic_values
)

aic_table <- aic_table %>%
  arrange(AIC) %>%
  mutate(Delta_AIC = AIC - min(AIC))

# Build AIC table
aic_table <- data.frame(
  Model = model_names,
  AIC = sapply(model_list, AIC)
) %>%
  arrange(AIC) %>%
  mutate(
    Delta_AIC = AIC - min(AIC),
    Substantial = Delta_AIC <= 2
  )

# Preserve original plotting order
aic_table$Model <- factor(aic_table$Model, levels = model_names)

# Identify best model
min_aic <- min(aic_table$AIC)
best_model <- aic_table$Model[which.min(aic_table$AIC)]

# Plot
aic_scale_mbo <- ggplot(aic_table, aes(x = Model, y = AIC)) +
  # Grey shaded substantial-support area
  annotate("rect",
           xmin = 0.5, xmax = length(model_names) + 0.5,
           ymin = min_aic, ymax = min_aic + 2,
           alpha = 0.2, fill = "grey") +
  # Black line and points
  geom_line(group = 1, color = "black") +
  geom_point(size = 2, color = "black") +
  # Labels
  labs(
    title = "AIC Comparison of Habitat Association Scale Models",
    y = "AIC",
    x = "Model"
  ) +
  theme_minimal(base_size = 14)
aic_scale_mbo

# summary(rsf_model_MBO_25)
summary(rsf_model_MBO_50) # <---
# summary(rsf_model_MBO_100)
# summary(rsf_model_MBO_200)
# The best model is the 50 meters one.

# vif(rsf_model_MBO_25)
vif(rsf_model_MBO_50) # For the best model, the 50 meters one, all VIFs < 10.
# vif(rsf_model_MBO_100)
# vif(rsf_model_MBO_200)


# BDU
rsf_model_BDU_25 <- glm(Used ~ Mean_Veg_Height_25_m + 
                          Sd_Veg_Height_25_m + 
                          mean_Pop_Dens_25_m + 
                          Road_Length_25_m +
                          Dist_to_Nearest_Feeder_m, family = binomial(link = "logit"), data = rsf_data_BDU)
rsf_model_BDU_50 <- glm(Used ~ Mean_Veg_Height_50_m + 
                          Sd_Veg_Height_50_m + 
                          mean_Pop_Dens_50_m + 
                          Road_Length_50_m +
                          Dist_to_Nearest_Feeder_m, family = binomial(link = "logit"), data = rsf_data_BDU)
rsf_model_BDU_100 <- glm(Used ~ Mean_Veg_Height_100_m + 
                           Sd_Veg_Height_100_m + 
                           mean_Pop_Dens_100_m + 
                           Road_Length_100_m +
                           Dist_to_Nearest_Feeder_m, family = binomial(link = "logit"), data = rsf_data_BDU)
rsf_model_BDU_200 <- glm(Used ~ Mean_Veg_Height_200_m + 
                           Sd_Veg_Height_200_m + 
                           mean_Pop_Dens_200_m + 
                           Road_Length_200_m +
                           Dist_to_Nearest_Feeder_m, family = binomial(link = "logit"), data = rsf_data_BDU)

# Comparing AICs for all of the models.
noca_BDU_AIC <- AIC(rsf_model_BDU_25, rsf_model_BDU_50, rsf_model_BDU_100, rsf_model_BDU_200)
noca_BDU_AIC
# 25 meters = 604.1074 <--- Over 10 AIC point difference.
# 50 meters = 688.6257 
# 100 meters = 700.4956
# 200 meters = 711.8367

models <- list(rsf_model_BDU_25, rsf_model_BDU_50, rsf_model_BDU_100, rsf_model_BDU_200) #define list of models
mod.names <- c('25 m', '50 m', '100 m', '200 m') #specify model names

aictab(cand.set = models, modnames = mod.names)

model_list <- list(rsf_model_BDU_25, rsf_model_BDU_50, rsf_model_BDU_100, rsf_model_BDU_200)
model_names <- c('25 m', '50 m', '100 m', '200 m')

aic_values <- sapply(model_list, AIC)

aic_table <- data.frame(
  Model = model_names,
  AIC = aic_values
)

aic_table <- aic_table %>%
  arrange(AIC) %>%
  mutate(Delta_AIC = AIC - min(AIC))

# Build AIC table
aic_table <- data.frame(
  Model = model_names,
  AIC = sapply(model_list, AIC)
) %>%
  arrange(AIC) %>%
  mutate(
    Delta_AIC = AIC - min(AIC),
    Substantial = Delta_AIC <= 2
  )

# Preserve original plotting order
aic_table$Model <- factor(aic_table$Model, levels = model_names)

# Identify best model
min_aic <- min(aic_table$AIC)
best_model <- aic_table$Model[which.min(aic_table$AIC)]

# Plot
aic_scale_bdu <- ggplot(aic_table, aes(x = Model, y = AIC)) +
  # Grey shaded substantial-support area
  annotate("rect",
           xmin = 0.5, xmax = length(model_names) + 0.5,
           ymin = min_aic, ymax = min_aic + 2,
           alpha = 0.2, fill = "grey") +
  # Black line and points
  geom_line(group = 1, color = "black") +
  geom_point(size = 2, color = "black") +
  # Labels
  labs(
    title = "AIC Comparison of Habitat Association Scale Models",
    y = "AIC",
    x = "Model"
  ) +
  theme_minimal(base_size = 14)
aic_scale_bdu

summary(rsf_model_BDU_25) # <---
# summary(rsf_model_BDU_50) 
# summary(rsf_model_BDU_100) 
# summary(rsf_model_BDU_200) 


vif(rsf_model_BDU_25) # For the best model, the 25 meters one, all VIFs < 10.
# vif(rsf_model_BDU_50)
# vif(rsf_model_BDU_100)
# vif(rsf_model_BDU_200)


# CON
rsf_model_CON_25 <- glm(Used ~ Mean_Veg_Height_25_m + 
                          Sd_Veg_Height_25_m + 
                          mean_Pop_Dens_25_m + 
                          Road_Length_25_m +
                          Dist_to_Nearest_Feeder_m, family = binomial(link = "logit"), data = rsf_data_CON)
rsf_model_CON_50 <- glm(Used ~ Mean_Veg_Height_50_m + 
                          Sd_Veg_Height_50_m + 
                          mean_Pop_Dens_50_m + 
                          Road_Length_50_m +
                          Dist_to_Nearest_Feeder_m, family = binomial(link = "logit"), data = rsf_data_CON)
rsf_model_CON_100 <- glm(Used ~ Mean_Veg_Height_100_m + 
                           Sd_Veg_Height_100_m + 
                           mean_Pop_Dens_100_m + 
                           Road_Length_100_m +
                           Dist_to_Nearest_Feeder_m, family = binomial(link = "logit"), data = rsf_data_CON)
rsf_model_CON_200 <- glm(Used ~ Mean_Veg_Height_200_m + 
                           Sd_Veg_Height_200_m + 
                           mean_Pop_Dens_200_m + 
                           Road_Length_200_m +
                           Dist_to_Nearest_Feeder_m, family = binomial(link = "logit"), data = rsf_data_CON)

# Comparing AICs for all of the models.
noca_CON_AIC <- AIC(rsf_model_CON_25, rsf_model_CON_50, rsf_model_CON_100, rsf_model_CON_200)
noca_CON_AIC
# 25 meters = 434.1834 <--- Over 10 AIC point difference.
# 50 meters = 463.2899 
# 100 meters = 460.0303
# 200 meters = 469.5799

models <- list(rsf_model_CON_25, rsf_model_CON_50, rsf_model_CON_100, rsf_model_CON_200) #define list of models
mod.names <- c('25 m', '50 m', '100 m', '200 m') #specify model names

aictab(cand.set = models, modnames = mod.names)

model_list <- list(rsf_model_CON_25, rsf_model_CON_50, rsf_model_CON_100, rsf_model_CON_200)
model_names <- c('25 m', '50 m', '100 m', '200 m')

aic_values <- sapply(model_list, AIC)

aic_table <- data.frame(
  Model = model_names,
  AIC = aic_values
)

aic_table <- aic_table %>%
  arrange(AIC) %>%
  mutate(Delta_AIC = AIC - min(AIC))

# Build AIC table
aic_table <- data.frame(
  Model = model_names,
  AIC = sapply(model_list, AIC)
) %>%
  arrange(AIC) %>%
  mutate(
    Delta_AIC = AIC - min(AIC),
    Substantial = Delta_AIC <= 2
  )

# Preserve original plotting order
aic_table$Model <- factor(aic_table$Model, levels = model_names)

# Identify best model
min_aic <- min(aic_table$AIC)
best_model <- aic_table$Model[which.min(aic_table$AIC)]

# Plot
aic_scale_con <- ggplot(aic_table, aes(x = Model, y = AIC)) +
  # Grey shaded substantial-support area
  annotate("rect",
           xmin = 0.5, xmax = length(model_names) + 0.5,
           ymin = min_aic, ymax = min_aic + 2,
           alpha = 0.2, fill = "grey") +
  # Black line and points
  geom_line(group = 1, color = "black") +
  geom_point(size = 2, color = "black") +
  # Labels
  labs(
    title = "AIC Comparison of Habitat Association Scale Models",
    y = "AIC",
    x = "Model"
  ) +
  theme_minimal(base_size = 14)
aic_scale_con

summary(rsf_model_CON_25) # <---
# summary(rsf_model_CON_50)
# summary(rsf_model_CON_100)
# summary(rsf_model_CON_200)

vif(rsf_model_CON_25) # For the best model, the 25 meters one, all VIFs < 10.
# vif(rsf_model_CON_50)
# vif(rsf_model_CON_100)
# vif(rsf_model_CON_200)

# |
# | In summary, for MBO the best scale is 50 meters, and for both BDU and CON the best scale is
# | 25 meters.
# |

# =============================================================================================== #
# 3. INVESTIGATING CANDIDATE MODELS FOR EACH LOCATIONS                                            #
# =============================================================================================== #

## prepare data by scaling
noca_MBO_scaled.df <- rsf_data_MBO
noca_MBO_scaled.df[,c(8:76)]  <-  scale(noca_MBO_scaled.df[,c(8:76)], center = TRUE, scale = TRUE)
noca_MBO_scaled.df$ID <- as.factor(noca_MBO_scaled.df$ID)

noca_BDU_scaled.df <- rsf_data_BDU
noca_BDU_scaled.df[,c(8:76)]  <-  scale(noca_BDU_scaled.df[,c(8:76)], center = TRUE, scale = TRUE)
noca_BDU_scaled.df$ID <- as.factor(noca_BDU_scaled.df$ID)

noca_CON_scaled.df <- rsf_data_CON
noca_CON_scaled.df[,c(8:76)]  <-  scale(noca_CON_scaled.df[,c(8:76)], center = TRUE, scale = TRUE)
noca_CON_scaled.df$ID <- as.factor(noca_CON_scaled.df$ID)

# Candidate models for MBO using 50m buffer:
noca_MBO_full_50 <- glmer(Used ~ Mean_Veg_Height_50_m + 
                            Sd_Veg_Height_50_m +
                            mean_Pop_Dens_50_m + 
                            Road_Length_50_m + 
                            Dist_to_Nearest_Feeder_m +
                            (1|Winter) + 
                            (1|ID) + 
                            (1|Site), family = binomial(link = "logit"), data = noca_MBO_scaled.df)

noca_tree_height_MBO <- glmer( Used ~ Mean_Veg_Height_50_m + 
                                 (1|Winter) + 
                                 (1|ID) + 
                                 (1|Site), family = binomial(link = "logit"), data = noca_MBO_scaled.df)

noca_tree_div_MBO <- glmer( Used ~ Sd_Veg_Height_50_m + 
                              (1|Winter) + 
                              (1|ID) + 
                              (1|Site), family = binomial(link = "logit"), data = noca_MBO_scaled.df)

noca_human_MBO <- glmer(Used ~ mean_Pop_Dens_50_m + 
                          Road_Length_50_m + 
                          Dist_to_Nearest_Feeder_m +
                          (1|Winter) + 
                          (1|ID) + 
                          (1|Site), family = binomial(link = "logit"), data = noca_MBO_scaled.df)

noca_MBO_null_50 <- glmer(Used ~ (1|Winter) + (1|ID) + (1|Site), data = noca_MBO_scaled.df, family = binomial)

# Comparing candidate set - the full model is the best one.
noca_MBO_AIC <- AIC(noca_MBO_full_50, noca_tree_height_MBO, noca_tree_div_MBO, noca_human_MBO, noca_MBO_null_50)
noca_MBO_AIC
# Full = 1445.941 <---
# Tree height = 1584.254
# Tree div = 1598.544
# Human = 1586.486
# Null = 1616.101

model_list <- list(noca_MBO_full_50, noca_tree_height_MBO, noca_tree_div_MBO, noca_human_MBO, noca_MBO_null_50)
model_names <- c('Full_50m', 'Tree_Height_50m', 'Tree_Diversity_50m', 'Human_50m', 'Null_50m')

aic_values <- sapply(model_list, AIC)

aic_table <- data.frame(
  Model = model_names,
  AIC = aic_values
)

aic_table <- aic_table %>%
  arrange(AIC) %>%
  mutate(Delta_AIC = AIC - min(AIC))

# Build AIC table
aic_table <- data.frame(
  Model = model_names,
  AIC = sapply(model_list, AIC)
) %>%
  arrange(AIC) %>%
  mutate(
    Delta_AIC = AIC - min(AIC),
    Substantial = Delta_AIC <= 2
  )

# Preserve original plotting order
aic_table$Model <- factor(aic_table$Model, levels = model_names)

# Identify best model
min_aic <- min(aic_table$AIC)
best_model <- aic_table$Model[which.min(aic_table$AIC)]

# Plot
aic_candidate_mbo <- ggplot(aic_table, aes(x = Model, y = AIC)) +
  # Grey shaded substantial-support area
  annotate("rect",
           xmin = 0.5, xmax = length(model_names) + 0.5,
           ymin = min_aic, ymax = min_aic + 2,
           alpha = 0.2, fill = "grey") +
  # Black line and points
  geom_line(group = 1, color = "black") +
  geom_point(size = 2, color = "black") +
  # Labels
  labs(
    title = "AIC Comparison of Candidate Models MBO",
    y = "AIC",
    x = "Model"
  ) +
  theme_minimal(base_size = 14)
aic_candidate_mbo

# summary of each model
summary(noca_MBO_full_50)
# summary(noca_tree_height_MBO)
# summary(noca_tree_div_MBO)
# summary(noca_MBO_null_50)

# Get a null model to calculate deviance explained.
noca_MBO_null <- glmer(
  Used ~ 1 + (1 | Winter) + (1 | ID) + (1 | Site),
  family = binomial,
  data = noca_MBO_scaled.df
)
1-deviance(noca_MBO_full_50)/deviance(noca_MBO_null)

# compare marginal vs conditional
r.squaredGLMM(noca_MBO_full_50, nullfx =noca_MBO_null_50)

#H-S GOF test 
hoslem.test(rsf_data_MBO$Used, fitted(noca_MBO_full_50), g = 10) # p-value < 0.05, doesn't fit data.
# hoslem.test(rsf_data_MBO$Used, fitted(noca_tree_height_MBO), g = 10)
# hoslem.test(rsf_data_MBO$Used, fitted(noca_tree_div_MBO), g = 10)
# hoslem.test(rsf_data_MBO$Used, fitted(noca_human_MBO), g = 10)

# Candidate models for BDU using 25 m buffer:
noca_BDU_full_25 <- glmer(Used ~ Mean_Veg_Height_25_m + 
                            Sd_Veg_Height_25_m +
                            mean_Pop_Dens_25_m + 
                            Road_Length_25_m + 
                            Dist_to_Nearest_Feeder_m +
                            (1|Winter) + 
                            (1|ID) + 
                            (1|Site),
                          family = binomial(link = "logit"), data = noca_BDU_scaled.df)

noca_tree_height_BDU <- glmer(Used ~ Mean_Veg_Height_25_m + 
                                (1|Winter) + 
                                (1|ID) + 
                                (1|Site), family = binomial(link = "logit"), data = noca_BDU_scaled.df)

noca_tree_div_BDU <- glmer( Used ~ Sd_Veg_Height_25_m + 
                              (1|Winter) + 
                              (1|ID) + 
                              (1|Site), family = binomial(link = "logit"), data = noca_BDU_scaled.df)

noca_human_BDU <- glmer(Used ~ mean_Pop_Dens_25_m + 
                          Road_Length_25_m + 
                          Dist_to_Nearest_Feeder_m +
                          (1|Winter) + 
                          (1|ID) + 
                          (1|Site), family = binomial(link = "logit"), data = noca_BDU_scaled.df)

noca_BDU_null_25 <- glmer(Used ~ (1|Winter) + (1|ID) + (1|Site), data = noca_BDU_scaled.df, family = binomial)

# Comparing candidate set - the tree height model is the best one.
noca_BDU_AIC <- AIC(noca_BDU_full_25, noca_tree_height_BDU, noca_tree_div_BDU, noca_human_BDU, noca_BDU_null_25)
noca_BDU_AIC
# Full = 596.6455 <-
# Tree height = 727.5336
# Tree div = 724.9683
# Human = 596.0550 <---
# Null = 726.1005

model_list <- list(noca_BDU_full_25, noca_tree_height_BDU, noca_tree_div_BDU, noca_human_BDU, noca_BDU_null_25)
model_names <- c('Full_25m', 'Tree_Height_25m', 'Tree_Diversity_25m', 'Human_25m', 'Null_25m')

aic_values <- sapply(model_list, AIC)

aic_table <- data.frame(
  Model = model_names,
  AIC = aic_values
)

aic_table <- aic_table %>%
  arrange(AIC) %>%
  mutate(Delta_AIC = AIC - min(AIC))

# Build AIC table
aic_table <- data.frame(
  Model = model_names,
  AIC = sapply(model_list, AIC)
) %>%
  arrange(AIC) %>%
  mutate(
    Delta_AIC = AIC - min(AIC),
    Substantial = Delta_AIC <= 2
  )

# Preserve original plotting order
aic_table$Model <- factor(aic_table$Model, levels = model_names)

# Identify best model
min_aic <- min(aic_table$AIC)
best_model <- aic_table$Model[which.min(aic_table$AIC)]

# Plot
aic_candidate_bdu <- ggplot(aic_table, aes(x = Model, y = AIC)) +
  # Grey shaded substantial-support area
  annotate("rect",
           xmin = 0.5, xmax = length(model_names) + 0.5,
           ymin = min_aic, ymax = min_aic + 2,
           alpha = 0.2, fill = "grey") +
  # Black line and points
  geom_line(group = 1, color = "black") +
  geom_point(size = 2, color = "black") +
  # Labels
  labs(
    title = "AIC Comparison of Candidate Models BDU",
    y = "AIC",
    x = "Model"
  ) +
  theme_minimal(base_size = 14)
aic_candidate_bdu

# Less than 1 AICc point difference, we may consider doing a model average.

# Average parameter estimates across top models
avg_model <- model.avg(noca_BDU_full_25, noca_human_BDU)

# summary of each model
summary(noca_BDU_full_25)
# summary(noca_tree_height_BDU)
# summary(noca_tree_div_BDU)
summary(noca_human_BDU)

# Get a null model to calculate deviance explained.
noca_BDU_null <- glmer(
  Used ~ 1 + (1 | Winter) + (1 | ID) + (1 | Site),
  family = binomial,
  data = noca_BDU_scaled.df
)
1-deviance(noca_human_BDU)/deviance(noca_BDU_null)

# summary(noca_BDU_null_25)
summary(avg_model)

# compare marginal vs conditional
r.squaredGLMM(noca_human_BDU, nullfx =noca_BDU_null_25)
r.squaredGLMM(noca_BDU_full_25, nullfx =noca_BDU_null_25)

#H-S GOF test 
hoslem.test(rsf_data_BDU$Used, fitted(noca_BDU_full_25), g = 10)
hoslem.test(rsf_data_BDU$Used, fitted(noca_tree_height_BDU), g = 10)
hoslem.test(rsf_data_BDU$Used, fitted(noca_tree_div_BDU), g = 10)
hoslem.test(rsf_data_BDU$Used, fitted(noca_human_BDU), g = 10) 
# Human model has p-value = 0.5791 > 0.05 so it does fit the data.

# Candidate models for CON using 25m buffer:
noca_CON_full_25 <- glmer(Used ~ Mean_Veg_Height_25_m + 
                            Sd_Veg_Height_25_m +
                            mean_Pop_Dens_25_m + 
                            Road_Length_25_m + 
                            Dist_to_Nearest_Feeder_m +
                            (1|Winter) + 
                            (1|ID) + 
                            (1|Site), family = binomial(link = "logit"), data = noca_CON_scaled.df)

noca_tree_height_CON <- glmer( Used ~ Mean_Veg_Height_25_m + 
                                 (1|Winter) + 
                                 (1|ID) + 
                                 (1|Site), family = binomial(link = "logit"), data = noca_CON_scaled.df)

noca_tree_div_CON <- glmer( Used ~ Sd_Veg_Height_25_m + 
                              (1|Winter) + 
                              (1|ID) + 
                              (1|Site), family = binomial(link = "logit"), data = noca_CON_scaled.df)

noca_human_CON <- glmer(Used ~ mean_Pop_Dens_25_m + 
                          Road_Length_25_m + 
                          Dist_to_Nearest_Feeder_m + 
                          (1|Winter) + 
                          (1|ID) + 
                          (1|Site), family = binomial(link = "logit"), data = noca_CON_scaled.df)

noca_CON_null_25 <- glmer(Used ~ (1|Winter) + (1|ID) + (1|Site), data = noca_CON_scaled.df, family = binomial)

# Comparing candidate set - the full model is the best one.
noca_CON_AIC <- AIC(noca_CON_full_25, noca_tree_height_CON, noca_tree_div_CON, noca_human_CON, noca_CON_null_25)
noca_CON_AIC
# Full = 440.1834 <--- Over 2 AICc point difference.
# Tree height = 486.8834
# Tree div = 485.9206
# Human = 442.6474 <-
# Null = 484.8853

model_list <- list(noca_CON_full_25, noca_tree_height_CON, noca_tree_div_CON, noca_human_CON, noca_CON_null_25)
model_names <- c('Full_25m', 'Tree_Height_25m', 'Tree_Diversity_25m', 'Human_25m', 'Null_25m')

aic_values <- sapply(model_list, AIC)

aic_table <- data.frame(
  Model = model_names,
  AIC = aic_values
)

aic_table <- aic_table %>%
  arrange(AIC) %>%
  mutate(Delta_AIC = AIC - min(AIC))

# Build AIC table
aic_table <- data.frame(
  Model = model_names,
  AIC = sapply(model_list, AIC)
) %>%
  arrange(AIC) %>%
  mutate(
    Delta_AIC = AIC - min(AIC),
    Substantial = Delta_AIC <= 2
  )

# Preserve original plotting order
aic_table$Model <- factor(aic_table$Model, levels = model_names)

# Identify best model
min_aic <- min(aic_table$AIC)
best_model <- aic_table$Model[which.min(aic_table$AIC)]

# Plot
aic_candidate_con <- ggplot(aic_table, aes(x = Model, y = AIC)) +
  # Grey shaded substantial-support area
  annotate("rect",
           xmin = 0.5, xmax = length(model_names) + 0.5,
           ymin = min_aic, ymax = min_aic + 2,
           alpha = 0.2, fill = "grey") +
  # Black line and points
  geom_line(group = 1, color = "black") +
  geom_point(size = 2, color = "black") +
  # Labels
  labs(
    title = "AIC Comparison of Candidate Models CON",
    y = "AIC",
    x = "Model"
  ) +
  theme_minimal(base_size = 14)
aic_candidate_con

# Plot all AIC graphs
(aic_scale_mbo|aic_scale_bdu|aic_scale_con)

(aic_candidate_mbo|aic_candidate_bdu|aic_candidate_con)

# summary of each model
summary(noca_CON_full_25)
# Get a null model to calculate deviance explained.
noca_CON_null <- glmer(
  Used ~ 1 + (1 | Winter) + (1 | ID) + (1 | Site),
  family = binomial,
  data = noca_CON_scaled.df
)
1-deviance(noca_CON_full_25)/deviance(noca_CON_null)

# summary(noca_tree_height_CON)
# summary(noca_tree_div_CON)
# summary(noca_human_CON)
# summary(noca_CON_null_25)

# compare marginal vs conditional
r.squaredGLMM(noca_CON_full_25, nullfx =noca_CON_null_25)

#H-S GOF test 
hoslem.test(rsf_data_CON$Used, fitted(noca_CON_full_25), g = 10) # p-value < 0.05, doesn't fit data.
# hoslem.test(rsf_data_CON$Used, fitted(noca_tree_height_CON), g = 10)
# hoslem.test(rsf_data_CON$Used, fitted(noca_tree_div_CON), g = 10)
# hoslem.test(rsf_data_CON$Used, fitted(noca_human_CON), g = 10)

# =============================================================================================== #
# 4. CREATING PREDICTION PLOTS FOR EACH MODEL AT EACH LOCATION                                    #
# =============================================================================================== #

library(lme4)
library(ggplot2)
library(grid)
library(ragg)

stopifnot(packageVersion("lme4") == "1.1.38")

# Create one panel, holding other predictors at their site means.
make_panel <- function(model, raw_data, scaled_data, variable,
                       x_title, panel_letter, line_colour, band_colour) {
  
  predictors <- names(fixef(model))[-1]
  
  new_data <- scaled_data[rep(1, 500), predictors, drop = FALSE]
  
  for (name in predictors) {
    new_data[[name]] <- 0
  }
  
  new_data[[variable]] <- seq(
    min(scaled_data[[variable]]),
    max(scaled_data[[variable]]),
    length.out = 500
  )
  
  # Both predictions and SEs are already on the probability scale.
  prediction <- predict(
    model,
    newdata = new_data,
    type = "response",
    re.form = NA,
    se.fit = TRUE
  )
  
  # Restore the original units for the x-axis.
  x_values <- new_data[[variable]] * sd(raw_data[[variable]]) +
    mean(raw_data[[variable]])
  
  # A central 67% interval uses this multiplier.
  z <- qnorm((1 + 0.67) / 2)
  
  plot_data <- data.frame(
    x = x_values,
    probability = as.numeric(prediction$fit),
    lower = as.numeric(prediction$fit - z * prediction$se.fit),
    upper = as.numeric(prediction$fit + z * prediction$se.fit)
  )
  
  points <- data.frame(
    x = raw_data[[variable]],
    Used = raw_data$Used
  )
  
  ggplot(plot_data, aes(x = x, y = probability)) +
    geom_point(
      data = points,
      aes(x = x, y = Used),
      inherit.aes = FALSE,
      colour = "#636363",
      alpha = 0.50,
      size = 0.76
    ) +
    geom_ribbon(
      aes(ymin = lower, ymax = upper),
      fill = band_colour,
      alpha = 1
    ) +
    geom_line(colour = line_colour, linewidth = 0.90) +
    scale_x_continuous(
      breaks = scales::breaks_pretty(n = 4),
      expand = expansion(mult = 0.025)
    ) +
    scale_y_continuous(
      breaks = c(0, 1),
      labels = c("0", "1"),
      expand = expansion(mult = 0)
    ) +
    coord_cartesian(
      xlim = c(0, max(points$x)),
      ylim = c(-0.035, 1.035)
    ) +
    labs(
      title = paste0(panel_letter, ")"),
      x = x_title,
      y = "Probability of habitat use"
    ) +
    theme_classic(base_size = 10, base_family = "Arial") +
    theme(
      plot.title = element_text(
        size = 10.5, face = "plain", margin = margin(b = 5)
      ),
      axis.title.x = element_text(size = 9, margin = margin(t = 7)),
      axis.title.y = element_text(size = 10, margin = margin(r = 5)),
      axis.text = element_text(size = 8.5, colour = "#363636"),
      axis.line = element_line(linewidth = 0.4),
      axis.ticks = element_line(linewidth = 0.35),
      plot.margin = margin(t = 4, r = 11, b = 13, l = 8)
    )
}

# Create the three panels belonging to one site.
make_site_plots <- function(model, raw_data, scaled_data, variables,
                            x_titles, panel_letters,
                            line_colour, band_colour) {
  
  lapply(seq_along(variables), function(i) {
    make_panel(
      model, raw_data, scaled_data,
      variable = variables[i],
      x_title = x_titles[i],
      panel_letter = panel_letters[i],
      line_colour = line_colour,
      band_colour = band_colour
    )
  })
}

# Peri-urban: Full model at 50 m.
mbo_plots <- make_site_plots(
  model = noca_MBO_full_50,
  raw_data = rsf_data_MBO,
  scaled_data = noca_MBO_scaled.df,
  variables = c(
    "Mean_Veg_Height_50_m",
    "Sd_Veg_Height_50_m",
    "Dist_to_Nearest_Feeder_m"
  ),
  x_titles = c(
    "Mean vegetation height (m)",
    "Standard deviation of mean vegetation height",
    "Distance to nearest feeder (m)"
  ),
  panel_letters = LETTERS[1:3],
  line_colour = "#B8A645",
  band_colour = "#EDE8CA"
)

# Suburban: Human model at 25 m.
bdu_plots <- make_site_plots(
  model = noca_human_BDU,
  raw_data = rsf_data_BDU,
  scaled_data = noca_BDU_scaled.df,
  variables = c(
    "mean_Pop_Dens_25_m",
    "Road_Length_25_m",
    "Dist_to_Nearest_Feeder_m"
  ),
  x_titles = c(
    "Mean population density (person/km²)",
    "Mean road length (m)",
    "Distance to nearest feeder (m)"
  ),
  panel_letters = LETTERS[4:6],
  line_colour = "#D86670",
  band_colour = "#F4D0D2"
)

# Urban: Full model at 25 m.
con_plots <- make_site_plots(
  model = noca_CON_full_25,
  raw_data = rsf_data_CON,
  scaled_data = noca_CON_scaled.df,
  variables = c(
    "Sd_Veg_Height_25_m",
    "Road_Length_25_m",
    "Dist_to_Nearest_Feeder_m"
  ),
  x_titles = c(
    "Standard deviation of mean vegetation height",
    "Mean road length (m)",
    "Distance to nearest feeder (m)"
  ),
  panel_letters = LETTERS[7:9],
  line_colour = "#903B65",
  band_colour = "#DFC3D2"
)

# Arrange the nine panels with a heading above each site.
plot_rows <- list(mbo_plots, bdu_plots, con_plots)

row_titles <- c(
  "Peri-urban site prediction plots",
  "Suburban site prediction plots",
  "Urban site prediction plots"
)

draw_nine_plots <- function() {
  
  grid.newpage()
  
  page_layout <- grid.layout(
    nrow = 6,
    ncol = 3,
    heights = unit(c(0.33, 3, 0.33, 3, 0.33, 3), "null")
  )
  
  pushViewport(viewport(layout = page_layout))
  
  for (row in 1:3) {
    
    pushViewport(viewport(
      layout.pos.row = row * 2 - 1,
      layout.pos.col = 1:3
    ))
    
    grid.text(
      row_titles[row],
      x = 0.016,
      y = 0.45,
      just = "left",
      gp = gpar(
        fontfamily = "Arial",
        fontsize = 16,
        fontface = "bold",
        col = "#151515"
      )
    )
    
    popViewport()
    
    for (column in 1:3) {
      print(
        plot_rows[[row]][[column]],
        newpage = FALSE,
        vp = viewport(
          layout.pos.row = row * 2,
          layout.pos.col = column
        )
      )
    }
  }
  
  popViewport()
}

# Save at the same dimensions and resolution as the supplied figure.
agg_png(
  "nine_prediction_plots.png",
  width = 12,
  height = 12,
  units = "in",
  res = 300,
  background = "white"
)

draw_nine_plots()
dev.off()

# Also display the figure in RStudio.
draw_nine_plots()