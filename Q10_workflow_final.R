## *******************************************************
##  Q10 Workflow #########################################
## *******************************************************

setwd("YOUR/WORKING/DIRECTORY")

custom_palette <- c("#F12A91", "#7CE630", "#F5F500", "#18F1EE",
                "#FF8400", "#A314EB", "#433BB8", "#EC0909")

sample_data <- read.csv("Q10_Sample_Data.csv")

library(tidyverse)
library(readxl)
library(vegan)
library(ggpubr)
library(ggsignif)
library(ggpmisc)
library(ggthemes)
library(car)
library(EcolUtils)
library(biomformat)
library(indicspecies)
library(ggplot2)
library(dplyr)
library(datasets)
library(multcompView)
library(broom)
library(janitor)
library(plotrix)


####################### Q10 Calculation ###########################

# Function to calculate Q10 from the slope
calculate_Q10_from_slope <- function(slope) {
  Q10 <- exp(10 * slope)
  return(Q10)
}

final_data <- sample_data %>%
  group_by(Q10_id, Study, Soil_temp_depth, Study_id, Plant_cover_final, decimal_long, decimal_lat,
           Abs_Latitude, MA_temp, MA_rainfall, Soil_pH, Soil_CN, Year_collection_began) %>%
  summarize(
    regression_model = list(lm(log(Respiration) ~ Temperature)),
    slope = coef(regression_model[[1]])[2],
    R2 = summary(regression_model[[1]])$r.squared,
    SE_slope = summary(regression_model[[1]])$coefficients[2, 2], # Standard error of the slope
    Q10 = calculate_Q10_from_slope(slope),
    T_mean_measure = mean(Temperature, na.rm = TRUE),
    T_min = min(Temperature, na.rm = TRUE),
    T_max = max(Temperature, na.rm = TRUE),
    T_range = T_max - T_min,
    num_measurements = n()
  ) %>%
  ungroup()


# Specify weights
final_data <- final_data %>%
  mutate(
    Weight = R2
  )

####### Weighted average Q10 based on R2
Q10_weighted_avg <- final_data %>%
  summarise(weighted_avg_Q10 = weighted.mean(Q10, w = Weight, na.rm = TRUE),
            weighted_se_Q10 = sqrt(sum(Weight * (Q10 - 2.60)^2, na.rm = TRUE) / sum(Weight)^2))


######### World Map  #############

library(maps)

# Load world map data
world_map <- map_data("world")

# Plot 
ggplot() +
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group),
               fill = "#e8f8ff", color = "#7b9ead") +
  geom_jitter(data = final_data, aes(x = as.numeric(decimal_long), y = as.numeric(decimal_lat), color = Plant_cover_final),
              alpha = 4/5, size = 3, width = 0.5, height = 0.5) +
  labs(title = "",
       x = "Longitude (°)", y = "Latitude (°)", color = "Plant cover") +
  theme_minimal() +
  scale_color_manual(values = custom_palette)+
  theme(axis.title = element_text(size = 16),
        legend.title = element_text(size = 16),
        legend.text  = element_text(size = 14),
        axis.text  = element_text(size = 14),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1))


######### Individual factor regressions and plotting #############


###### Temperature measurements ==========

regression_weighted_Tmean <- lmer(Q10 ~ T_mean_measure + (1 | Study_id), weights=Weight, data=final_data, na.action=na.omit)
summary(regression_weighted_Tmean)
r.squaredGLMM(regression_weighted_Tmean)

regression_weighted_Tmin <- lmer(Q10 ~ T_min + (1 | Study_id), weights=Weight, data=final_data, na.action=na.omit)
summary(regression_weighted_Tmin)
r.squaredGLMM(regression_weighted_Tmin)

regression_weighted_Tmax <- lmer(Q10 ~ T_max + (1 | Study_id), weights=Weight, data=final_data, na.action=na.omit)
summary(regression_weighted_Tmax)
r.squaredGLMM(regression_weighted_Tmax)

regression_weighted_Trange <- lmer(Q10 ~ T_range + (1 | Study_id), weights=Weight, data=final_data, na.action=na.omit)
summary(regression_weighted_Trange)
r.squaredGLMM(regression_weighted_Trange)

cor.test(final_data$R2, final_data$num_measurements, method = "pearson")

###### Climate and soil variables with plots 

######### pH =========

regression_weighted <- lmer(Q10 ~ Soil_pH + (1 | Study_id), weights=Weight, data=final_data, na.action=na.omit)
summary(regression_weighted)
r.squaredGLMM(regression_weighted)

pH_plot <- ggplot(final_data, aes(x=Soil_pH, y=Q10)) +
  geom_point(aes(size = Weight), shape=16, alpha = 0.5, color = "#4a83ed") + 
  geom_smooth(method=lm, color = "#433BB8", linetype = "solid")+
  ylab(expression(Q[10] ~ "(unitless)")) +
  xlab("pH (unitless)")+
  ggtitle("")+
  scale_color_manual(values=custom_palette)+
  scale_size(range = c(1, 4)) +
  geom_jitter(aes(size = Weight), color = "darkblue", alpha = 0.5)+
  theme_classic() +
  theme(axis.title = element_text(size = 16),
        legend.title = element_text(size = 16),
        legend.text  = element_text(size = 14),
        axis.text  = element_text(size = 14)) 

pH_plot

##### Mean annual temperature =======

regression_weighted <- lmer(Q10 ~ MA_temp + (1 | Study_id), weights=Weight, data=final_data, na.action=na.omit)
summary(regression_weighted)
r.squaredGLMM(regression_weighted)

MAT_plot <- ggplot(final_data, aes(x=MA_temp, y=Q10)) +
  geom_point(aes(size = Weight), shape=16, alpha = 0.5, color = "#4a83ed") + 
  geom_smooth(method=lm, color = "#433BB8", linetype = "solid")+
  ylab(expression(Q[10] ~ "(unitless)")) +
  xlab("Mean annual temperature  (°C)")+
  ggtitle("")+
  scale_color_manual(values=custom_palette)+
  scale_size(range = c(1, 4), breaks = c(0.10, 0.50, 0.90), labels = c("0.10", "0.50", "0.90")) +
  geom_jitter(aes(size = Weight), color = "darkblue", alpha = 0.5)+
  theme_classic() +
  theme(legend.position = "top")

MAT_plot

#### Mean annual precipitation =======

regression_weighted <- lmer(Q10 ~ MA_rainfall + (1 | Study_id), weights=Weight, data=final_data, na.action=na.omit)
summary(regression_weighted)
r.squaredGLMM(regression_weighted)

MAP_plot <- ggplot(final_data, aes(x=MA_rainfall, y=Q10)) +
  geom_point(aes(size = Weight), shape=16, alpha = 0.5, color = "#4a83ed") + 
  geom_smooth(method=lm, color = "#433BB8", linetype = "solid")+
  ylab(expression(Q[10] ~ "(unitless)")) +
  xlab("Mean annual precipitation (mm)")+
  ggtitle("")+
  scale_color_manual(values=custom_palette)+
  scale_size(range = c(1, 4), breaks = c(0.10, 0.50, 0.90), labels = c("0.10", "0.50", "0.90")) +
  geom_jitter(aes(size = Weight), color = "darkblue", alpha = 0.5)+
  theme_classic() +
  theme(legend.position = "top")

MAP_plot

#### Soil C:N ratio ==========

regression_weighted <- lmer(Q10 ~ Soil_CN + (1 | Study_id), weights=Weight, data=final_data, na.action=na.omit)
summary(regression_weighted)
r.squaredGLMM(regression_weighted)

CN_plot <-  ggplot(final_data, aes(x=Soil_CN, y=Q10)) +
  geom_point(aes(size = Weight), shape=16, alpha = 0.5, color = "#4a83ed") + 
  geom_smooth(method=lm, color = "#433BB8", linetype = "solid")+
  ylab(expression(Q[10] ~ "(unitless)")) +
  xlab("Soil C:N (unitless)")+
  ggtitle("")+
  scale_color_manual(values=custom_palette)+
  scale_size(range = c(1, 4)) +
  geom_jitter(aes(size = Weight), color = "darkblue", alpha = 0.5)+
  theme_classic()

CN_plot

### Soil depth of temperature measurement 

regression_weighted <- lmer(Q10 ~ Soil_temp_depth + (1 | Study_id), weights=Weight, data=final_data, na.action=na.omit)
summary(regression_weighted)
r.squaredGLMM(regression_weighted)

SDT_plot <-  ggplot(final_data, aes(x=Soil_temp_depth, y=Q10)) +
  #geom_point(size=2, shape=16) + 
  geom_smooth(method=lm, color = "#433BB8", linetype = "solid")+
  ylab(expression(Q[10] ~ "(unitless)")) +
  xlab("Depth of soil temperature collection (cm)")+
  ggtitle("")+
  scale_color_manual(values=custom_palette)+
  geom_jitter(size=2, shape=16)+
  theme_classic()

SDT_plot

##### Latitude ===========

regression_weighted <- lmer(Q10 ~ Abs_Latitude + (1 | Study_id), weights=Weight, data=final_data, na.action=na.omit)
summary(regression_weighted)
r.squaredGLMM(regression_weighted)

Lat_plot <- ggplot(final_data, aes(x=Abs_Latitude, y=Q10)) +
  geom_point(aes(size = Weight), shape=16, alpha = 0.5, color = "#4a83ed") + 
  geom_smooth(method=lm, color = "#433BB8", linetype = "solid")+
  ylab(expression(Q[10] ~ "(unitless)")) +
  xlab("Absolute decimal latitude (°)")+
  ggtitle("")+
  scale_color_manual(values=custom_palette)+
  scale_size(range = c(1, 4)) +
  geom_jitter(aes(size = Weight), color = "darkblue", alpha = 0.5)+
  theme_classic()

Lat_plot

### Multi-panel figure 

multi_Q10_fig<-ggarrange(pH_plot, MAT_plot, MAP_plot, Lat_plot, CN_plot, 
                         labels = c("A", "B", "C", "D", "E" ),
                         # ncol = 1, nrow = 3, 
                         widths = c(3, 3, 3, 3),
                         common.legend = TRUE)
# legend = "right")
multi_Q10_fig


############# Plant cover analysis and plotting ##############

avg_Q10_plantcover <- final_data %>%
  group_by(Plant_cover_final) %>%
  summarize(Average_Q10 = mean(Q10, na.rm = TRUE),  # Calculate mean Q10
            SD_Q10 = sd(Q10, na.rm = TRUE),  
            weighted_avg_Q10_plantcover = weighted.mean(Q10, w = Weight, na.rm = TRUE),
            weighted_se_Q10_plantcover = sqrt(sum(Weight * (Q10 - 2.60)^2, na.rm = TRUE) / sum(Weight)^2),
            Average_Temp = mean(MA_temp, na.rm = TRUE),
            Average_Precip = mean(MA_rainfall, na.rm = TRUE),
            SE_Q10 = std.error(Q10, na.rm = TRUE),   # need plotrix package
            Count = n())    


anova_model <- lmer(Q10 ~ Plant_cover_final + (1 | Study_id), weights=Weight, data = final_data, REML=TRUE)
anova_PC <- anova(anova_model)
anova_PC

### Pairwise testing 

pairwise_PC <- subset(final_data, Plant_cover_final == "Cover type 1" | Plant_cover_final == "Cover type 2")                   

anova <-aov(Q10 ~ Plant_cover_final + (1 | Study_id),
            data = pairwise_PC)
summary(anova)
TukeyHSD(anova, conf.level=.95)

######## Weighted averages plot 

ggplot(avg_Q10_plantcover, aes(x = Plant_cover_final, y = weighted_avg_Q10_plantcover)) +
  geom_bar(stat = "identity", fill = "#433BB8", color = "black") +
  geom_errorbar(aes(ymin = weighted_avg_Q10_plantcover, ymax = weighted_avg_Q10_plantcover + weighted_se_Q10_plantcover), width = 0.2) +
  labs(x = "Plant Cover Type", y = "Q10 (unitless)") +
  theme_classic() +
  theme(legend.text=element_text(size=12), legend.title=element_text(size=12),
        axis.text.x = element_text(size=14), axis.text.y = element_text(size=14),
        axis.title.x = element_text(size = 14),  axis.title.y = element_text(size = 14),
        plot.title = element_text(hjust = 0.5, size=18)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

## MMRT Comparison #########

library(nlstools)

# Set constants that will be needed for the MMRT equation

T0 = 293.8 #K 
kB = 1.3806e-26 #kJ/K
h = 6.6261e-37 #kJ s
R = 0.008314 #kJ/(mol K)

## MMRT model

MMRT_model <- sample_data_filtered   %>% 
  do(model = try(nls(log(Respiration_umol)~log(kB*(Temperature+273)/h) - (H+C*((Temperature+273)-T0))/(R*(Temperature+273)) + (S+C*(log((Temperature+273))-log(T0)))/R,data=.,start=list(H = 0, S = 0, C = -1))))

MMRT_model_nls <- MMRT_model$model[[1]]

summary(MMRT_model)

coef(MMRT_model$model[[1]])

# Extract MMRT parameters
params <- coef(MMRT_model$model[[1]])
H <- -3.192
S <- -0.250
C <- -3.687

# Compute Topt using MMRT equation

Topt=(((H-(C*T0))/((-C)-R))-273)

Topt

# Q10 model to compare
Q10_model <- lm(log(Respiration_umol) ~ Temperature, data = sample_data)
Q10_model
summary(Q10_model)

## Compare models with Akaike's information criterion (AIC) from stats pakage

MMRT_AIC <- AIC(MMRT_model_nls) # result 3052.47
Q10_AIC <- AIC(Q10_model) # result 3139.38


## Plotting temp. and resp. all studies + overall Q10 statistics #####


# Define Q10
Q10_value <- 2.60 # From weighted average calculation in earlier section

# Compute slope
slope <- log(Q10_value) / 10  # natural log

# Estimate intercept at mean temperature
mean_temp <- mean(sample_data$Temperature, na.rm = TRUE)
mean_log_resp <- mean(log(sample_data$Respiration_umol), na.rm = TRUE)
intercept <- mean_log_resp - slope * mean_temp

# Make a dataframe for the line
line_data <- data.frame(
  Temperature = seq(min(sample_data$Temperature), 
                    max(sample_data$Temperature), length.out = 100)
)
line_data$logRespiration <- intercept + slope * line_data$Temperature
line_data$Respiration_umol <- exp(line_data$logRespiration) 

ggplot(sample_data, aes(x = Temperature, y = Respiration_umol)) +
  geom_point(alpha = 0.8) +
  geom_line(data = line_data, aes(x = Temperature, y = Respiration_umol),
            color = "#433BB8", size = 1.2) +
  labs(y = expression("Respiration (mol CO"[2] * " m"^{-2} * " s"^{-1} * ")"), x = "Temperature (°C)") +
  theme_classic()

## ERA5 analysis and mapping ###############


library(terra)
library(ncdf4)
library(ggplot2)
library(rasterVis)
library(sf)
library(viridis)


#### ERA5 MAT ======

# Load as SpatRaster 
t2m <- terra::rast("ERA5_MAT_data.nc")

# Coarsen resolution by a given factor
t2m_lowres <- terra::aggregate(t2m, fact = 5, fun = mean)

# Convert to Celsius
t2m_celsius_lowres <- t2m_lowres - 273.15

mean_annual_temp <- terra::mean(t2m_celsius_lowres)

### Plot with ggplot 

era_mat_df <- as.data.frame(mean_annual_temp, xy = TRUE)
colnames(era_mat_df) <- c("lon", "lat", "temp")

## Make long from -360 to -180-180

era_mat_df$lon <- ifelse(era_mat_df$lon > 180, era_mat_df$lon - 360, era_mat_df$lon)

MAT_ERA_plot <- ggplot(era_mat_df, aes(x = lon, y = lat, fill = temp)) +
  geom_tile() +
  scale_fill_viridis(name = "°C                       ", option = "D") +
  coord_fixed() +
  theme_minimal() +
  labs(title = "Mean Annual Temperature",
       x = "Longitude", y = "Latitude") +
  theme(
    axis.title  = element_text(size = 14),
    axis.text   = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 14),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  )

MAT_ERA_plot

## Extract coordinates from author sample data 

obs_data <- final_data
coords <- obs_data %>%
  select(decimal_long, decimal_lat)

# Extract ERA5 MAT at those locations

obs_data$era5_MAT <- terra::extract(mean_annual_temp, coords)[,2] 

## Public model 
MAT_model_era5 <- lm(Q10 ~ era5_MAT, data = obs_data)
summary(MAT_model_era5)
r.squaredGLMM(MAT_model_era5)

## Author model 
MAT_model <- lmer(Q10 ~ MA_temp + (1 | Study_id), weights=Weight, data=final_data, na.action=na.omit)
summary(MAT_model)
r.squaredGLMM(MAT_model)

# Extract model coefficients
## Author coefs
intercept <- 3.2248
slope <- -0.0558

## Public coefs 
era5_MAT_intercept <- 2.8053
era5_MAT_slope <- -0.0331

# Predict Q10 from MAT using raster algebra
## Author
predicted_q10_MAT <- intercept + slope * mean_annual_temp

## Public 
predicted_q10_MAT_era5 <- era5_MAT_intercept + era5_MAT_slope * mean_annual_temp

## Plot ERA5 MAT vs author MAT 

a_v_p_MAT_plot <- ggplot(obs_data, aes(x = MA_temp, y = era5_MAT)) +
  geom_point(size = 2, alpha = 0.7, color = "#377EB8") +
  geom_smooth(method = "lm", se = TRUE, color = "#433BB8", linetype = "solid") + # trend line
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray40") + # 1:1 line
  labs(
    x = "Author provided MAT (°C)",
    y = "ERA5 MAT (°C)",
  ) +
  theme_classic() +
  ggtitle("")+
  coord_equal()+
  theme(
    axis.title  = element_text(size = 14),
    axis.text   = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 14)
  )

a_v_p_MAT_plot

#### ERA5 MAP =====

precip_ERA <- terra::rast("precip_ERA5_data.nc")

precip_lowres <- terra::aggregate(precip_ERA, fact = 5, fun = mean)

## Convert to mm
precip_mm <- precip_lowres * 1000 * 30.5

## Calculate mean annual precipitation from total precipitation 
map <- tapp(precip_mm, fun = sum, index = rep(1:(nlyr(precip_mm)/12), each = 12))

mean_precip <- terra::mean(map)

## Plot with ggplot 

era_map_df <- as.data.frame(mean_precip, xy = TRUE)
colnames(era_map_df) <- c("lon", "lat", "temp")

## Make long from -360 to -180-180

era_map_df$lon <- ifelse(era_map_df$lon > 180, era_map_df$lon - 360, era_map_df$lon)

library(scales)

MAP_ERA_plot <- ggplot(era_map_df, aes(lon, lat, fill = temp)) +
  geom_raster() +
  scale_fill_viridis_c(
    name = "MAP (mm/yr)      ",
    limits = c(0, 7000),              
    oob = scales::squish,             
    labels = label_comma()
  ) +
  coord_fixed() + theme_minimal() +
  labs(title = "Mean Annual Precipitation",
       x = "Longitude", y = "Latitude") +
  theme(
    axis.title  = element_text(size = 14),
    axis.text   = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 14),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  )

MAP_ERA_plot

# Extract ERA5 MAP at those locations
obs_data$era5_MAP <- terra::extract(mean_precip, coords)[,2] 

MAP_model_era5 <- lm(Q10 ~ era5_MAP, data = obs_data)
summary(MAP_model_era5)
r.squaredGLMM(MAP_model_era5)

## Plot ERA5 MAP vs author MAP 

a_v_p_MAP_plot <- ggplot(obs_data, aes(x = MA_rainfall, y = era5_MAP)) +
  geom_point(size = 2, alpha = 0.7, color = "#377EB8") +
  geom_smooth(method = "lm", se = TRUE, color = "#433BB8", linetype = "solid") + # trend line
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray40") + # 1:1 line
  labs(
    x = "Author provided MAP (mm/yr)",
    y = "ERA5 MAP (mm/yr)",
  ) +
  theme_classic() +
  coord_equal()+
  ggtitle("")+
  theme(
    axis.title  = element_text(size = 14),
    axis.text   = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 14)
  )

a_v_p_MAP_plot


#### Soilgrids pH =====

library(geodata)

ph_raster <- geodata::soil_world(path = "/YOUR/WORKING/DIRECTORY",
                                 var = "phh2o", stat = "mean", depth = 5, res = 0.9)

# Convert to data frame for ggplot
ph_df <- as.data.frame(ph_raster, xy = TRUE, na.rm = TRUE)
colnames(ph_df) <- c("x", "y", "pH")

# Plot with ggplot
pH_soilgrids_plot <- ggplot(ph_df, aes(x = x, y = y, fill = pH)) +
  geom_raster() +
  scale_fill_viridis_c(name = "Soil pH (0–5 cm)", option = "viridis") +
  coord_equal() +
  labs(title = "Soil pH", x = "Longitude", y = "Latitude") +
  theme_minimal()+
  theme(
    axis.title  = element_text(size = 14),
    axis.text   = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 14),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  )

pH_soilgrids_plot

# Extract soil_grids pH at author locations
obs_data$soil_grids_pH <- terra::extract(ph_raster, coords)[,2] 

PH_model_public <- lm(Q10 ~ soil_grids_pH, data = obs_data)
summary(PH_model_public)
r.squaredGLMM(PH_model_public)

## Plot soilgrids pH vs author pH 

a_v_p_pH_plot <- ggplot(obs_data, aes(x = Soil_pH, y = soil_grids_pH)) +
  geom_point(size = 2, alpha = 0.7, color = "#377EB8") +
  geom_smooth(method = "lm", se = TRUE, color = "#433BB8", linetype = "solid") + # trend line
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray40") + # 1:1 line
  labs(
    x = "Author provided pH",
    y = "Soilgrids pH",
  ) +
  theme_classic() +
  ggtitle("")+
  coord_equal(
    xlim = c(3.8, max(obs_data$Soil_pH, obs_data$soil_grids_pH, na.rm = TRUE)),
    ylim = c(3.8, max(obs_data$Soil_pH, obs_data$soil_grids_pH, na.rm = TRUE))
  )+
  theme(
    axis.title  = element_text(size = 14),
    axis.text   = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 14)
  )

a_v_p_pH_plot

#### Multipanel geographic figure =====

library(ggpubr)

multi_var_fig <- ggarrange(
  MAT_ERA_plot, MAP_ERA_plot, pH_soilgrids_plot,
  ncol = 1,   
  nrow = 3,  
  labels = c("A", "B", "C"),
  align = "v"
)

multi_var_fig

#### Multipanel public vs author comparison  =====
 
a_v_p_multi_fig <- ggarrange(
  a_v_p_MAT_plot, a_v_p_MAP_plot, a_v_p_pH_plot,
  ncol = 1,   # number of columns
  nrow = 3,   # number of rows
  labels = c("A", "B", "C"),
  align = "v"# optional panel labels
)

a_v_p_multi_fig

## Combined models and Q10 predictions ############


###### Author ======

MAT_MAP_ph_model <- lmer(Q10 ~ MA_temp + MA_rainfall + Soil_pH + (1 | Study_id), weights=Weight, data=final_data)
summary(MAT_MAP_ph_model)

# Extract model coefficients
combined_intercept <- 1.2996
MAP_est <- 0.00019
MAT_est <- -0.0315
ph_est <- 0.2589

# Make pH raster match mean annual temp and precip 
ph_raster   <- terra::resample(ph_raster, mean_annual_temp, method = "bilinear")

# Predict Q10 using raster math
q10_combined_rast <- combined_intercept + MAT_est * mean_annual_temp + MAP_est * mean_precip + ph_est * ph_raster

# Plot Q10 prediction 

## Make long from -360 to -180-180

df_q10_combined_rast <- as.data.frame(q10_combined_rast, xy = TRUE)
colnames(df_q10_combined_rast) <- c("lon", "lat", "Q10")

Q10_author_predict_map <-ggplot() +
  geom_raster(data = df_q10_combined_rast, aes(x = lon, y = lat, fill = Q10)) +
  geom_point(data = final_data,
             aes(x = decimal_long, y = decimal_lat, fill = Q10),
             shape = 21, color = "black", stroke = 0.5, size = 2) +
  scale_fill_viridis(name = expression(Q[10]), option = "D", limits = c(1.5, 5), oob = scales::squish) +
  geom_text_repel(data = final_data,
                  aes(x = decimal_long, y = decimal_lat, label = round(Q10, 1)),
                  color = "black", fontface = "bold", max.overlaps = 10, size = 3.6) +
  labs(title = "",
       x = "Longitude", y = "Latitude") +
  coord_fixed() +
  theme_minimal()+
  theme(
    axis.title  = element_text(size = 14),
    axis.text   = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 14),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  )

Q10_author_predict_map


####### Public =============

combined_public_model <- lm(Q10 ~ era5_MAT + era5_MAP + soil_grids_pH, data = obs_data)
summary(combined_public_model)

# Extract model coefficients
combined_intercept_public <- 0.1093
era5_MAP_est <- 0.0002
era5_MAT_est <- -0.0315
soilgrids_ph_est <- 0.4112

# Predict Q10 using raster math
q10_combined_rast_public <- combined_intercept_public + era5_MAT_est * mean_annual_temp + era5_MAP_est * mean_precip + soilgrids_ph_est * ph_raster

# Plot Q10 prediction 

df_q10_combined_rast_public <- as.data.frame(q10_combined_rast_public, xy = TRUE)
colnames(df_q10_combined_rast_public) <- c("lon", "lat", "Q10")

Q10_public_predict_map <- ggplot() +
  geom_raster(data = df_q10_combined_rast_public, aes(x = lon, y = lat, fill = Q10)) +
  geom_point(data = final_data,
             aes(x = decimal_long, y = decimal_lat, fill = Q10),
             shape = 21, color = "black", stroke = 0.5, size = 2) +
  scale_fill_viridis(name = expression(Q[10]), option = "D", limits = c(1.5, 5), oob = scales::squish) +
  geom_text_repel(data = final_data,
                  aes(x = decimal_long, y = decimal_lat, label = round(Q10, 1)),
                  color = "black", fontface = "bold", max.overlaps = 10, size = 3.6) +
  labs(title = "",
       x = "Longitude", y = "Latitude") +
  coord_fixed() +
  theme_minimal() +
  theme(
    axis.title  = element_text(size = 14),
    axis.text   = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text  = element_text(size = 14),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  )


Q10_public_predict_map


















