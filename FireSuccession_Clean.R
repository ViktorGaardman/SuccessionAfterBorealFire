#Step 1. Load packages
library(tidyverse)
library(car)
library(patchwork)
library(emmeans)
library(splines)
library(glmmTMB)
library(brms)
library(ggeffects)
library(DHARMa)
library(patchwork)
library(mgcv)

set.seed(123)

rm(list=ls())

options(contrasts = c("contr.sum", "contr.poly"))


#Step 2. Load raw data and divide into metadata and species matrix
df <- read.csv2("Clean_Data.csv", fileEncoding = "latin1")

df$Fire_Int_Groups <- factor(
  df$Fire_Int_Groups,
  levels = c("Low", "Medium", "High")
)

#Figure 1

DataPlot <- ggplot(df, aes(x = Years_since_fire)) +
  geom_bar(aes(fill = Fire_Int_Groups), 
           position = position_dodge2(preserve = "single")) +
  facet_wrap(~Continent, 
             labeller = labeller(
               Continent = c(
                 "Eurasia" = "Eurasia",
                 "North_America" = "North America"))) +
  scale_fill_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) +
  theme_bw() +
  geom_vline(xintercept = 10.5,
             linetype = "dashed",
             color = "black",
             linewidth = 0.8) +
  labs(
    x = "Years since fire",
    y = "Datapoints",
    fill = "Fire intensity"
  ) +
  scale_x_continuous(limits = c(0,22), n.breaks= 12) +
  scale_y_continuous(limits = c(0, 10), n.breaks = 6) +
  theme(
    legend.position = "right",
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 16),
    legend.direction = "vertical",
    axis.title.y = element_text(size = 16),
    axis.title.x = element_blank(),
    axis.text = element_text(size = 14),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    strip.text = element_text(size = 16),
    strip.background = element_rect(fill = "white", colour = "NA")
  )

df_studies <- df %>%
  group_by(Years_since_fire, Fire_Int_Groups, Continent) %>%
  summarise(n_unique = n_distinct(StudyID), .groups = "drop")

StudyPlot <- ggplot(df_studies, aes(x = Years_since_fire,
                                    y = n_unique)) +
  geom_col(aes(fill = Fire_Int_Groups), 
           position = position_dodge2(preserve = "single")) +
  facet_wrap(~Continent, 
             labeller = labeller(
               Continent = c(
                 "Eurasia" = "Eurasia",
                 "North_America" = "North America"))) +
  scale_fill_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) +
  theme_bw() +
  geom_vline(xintercept = 10.5,
             linetype = "dashed",
             color = "black",
             linewidth = 0.8) +
  labs(
    x = "Years since fire",
    y = "Studies",
    fill = "Fire intensity"
  ) +
  scale_x_continuous(limits = c(0,22), n.breaks= 12) +
  scale_y_continuous(limits = c(0, 10), n.breaks = 6) +
  theme(
    legend.position = "none",
    axis.title.y = element_text(size = 16),
    axis.title.x = element_blank(),
    axis.text = element_text(size = 14),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    strip.text = element_blank(),
    strip.background = element_rect(fill = "white", colour = "NA")
  )

StudyPlot

#Size investigated
df_sizes <- df %>%
  mutate(
    studysize = as.numeric(Plot_size) * Sample_size
  )

df_sizes <- df_sizes %>%
  group_by(Years_since_fire, Fire_Int_Groups, Continent) %>%
  summarise(SumSize = sum(studysize), .groups = "drop")

df_sizes$Fire_Int_Groups <- factor(
  df_sizes$Fire_Int_Groups,
  levels = c("High", "Medium", "Low")
)

IndSizePlot <- ggplot(df_sizes, aes(x = Years_since_fire,
                                    y = log10(SumSize))) +
  geom_col(aes(fill = Fire_Int_Groups), 
           position = position_dodge2(preserve = "single")) +
  facet_wrap(~Continent, 
             labeller = labeller(
               Continent = c(
                 "Eurasia" = "Eurasia",
                 "North_America" = "North America"))) +
  scale_fill_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) +
  theme_bw() +
  geom_vline(xintercept = 10.5,
             linetype = "dashed",
             color = "black",
             linewidth = 0.8) +
  labs(
    x = "Years since fire",
    y = expression("Area studied"~(m^2))
  ) +
  scale_x_continuous(limits = c(0,21), n.breaks= 12) +
  scale_y_continuous(
    labels = scales::label_math(10^.x)
  )+
  theme(
    legend.position = "none",
    axis.title.y = element_text(size = 16),
    axis.title.x = element_text(size = 16),
    axis.text = element_text(size = 14),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    strip.text = element_blank(),
    strip.background = element_rect(fill = "white", colour = "NA")
  )

IndSizePlot

Figure1Plots <- (StudyPlot / DataPlot / IndSizePlot) + plot_annotation(tag_levels = "A")
Figure1Plots

ggsave(Figure1Plots, filename = "Fig1.png",
       dpi = 300, height = 9, width = 12)

#Summary stats related to figure 1
df_summary <- df |>
  mutate(
    Time_since_fire = case_when(
      Years_since_fire >= 0 & Years_since_fire <= 5 ~ "0-5",
      Years_since_fire > 5 & Years_since_fire <= 10 ~ "6-10",
      Years_since_fire > 10 ~ "10+",
      TRUE ~ NA_character_
    )
  ) |>
  group_by(Continent, Time_since_fire) |>
  summarise(
    n_studies = n_distinct(StudyID, na.rm = TRUE),
    n_datapoints = n_distinct(RowID, na.rm = TRUE),
    .groups = "drop"
  )

df_summary2 <- df |>
  group_by(Continent, StudyID) |>
  summarise(
    sqrm = sum(Sample_size * as.numeric(Plot_size)),
    .groups = "drop"
  ) |> 
  group_by(Continent) |> 
  summarise(
    max = max(sqrm),
    min= min(sqrm),
    Q95 = quantile(sqrm, probs = 0.95, na.rm =TRUE),
    lQ0.5 = quantile(sqrm, probs = 0.05, na.rm =TRUE)
  )

#####################################
#Cover across time models
#####################################
#create long-format dataset

metadata <- df %>%
  select(-contains("postfire"))

#Select only a subset of the metadata
metadata <- metadata[,1:20]

species_raw <- df %>%
  select(StudyID, RowID, contains("postfire")) %>%
  select(
    StudyID, RowID,
    matches("_postfire$|_postfire_cover$")
  )


species_names <- species_raw %>%
  select(RowID, StudyID, matches("_postfire$")) %>%
  pivot_longer(
    cols = matches("_postfire$"),
    names_to = "base",
    names_pattern = "(.*)_postfire$",
    values_to = "species"
  )

species_cover <- species_raw %>%
  select(RowID, StudyID, matches("_postfire_cover$")) %>%
  pivot_longer(
    cols = matches("_postfire_cover$"),
    names_to = "base",
    names_pattern = "(.*)_postfire_cover$",
    values_to = "cover"
  )

species_long <- left_join(
  species_names,
  species_cover,
  by = c("RowID", "StudyID", "base")
)

species_long <- species_long %>%
  mutate(cover = as.numeric(unlist(cover)))

#Drop zeros
species_long <- subset(species_long, !species == 0)

#Add metadata
species_long_meta <- species_long %>%
  left_join(metadata, by = c("RowID", "StudyID"))


#Step 3. Load climate data

Perc_Data <- read.csv("site_climatological_percipitation_WorldClim_v2.csv",
                      sep = ";")

Temp_Data <- read.csv("site_climatological_temperature_WorldClim_v2.csv",
                      sep = ";")

species_long_Temp <- species_long_meta %>%
  left_join(Temp_Data, by = "Title")

species_long_Perc <- species_long_Temp %>%
  left_join(Perc_Data, by = "Title")

species_long_Perc <- species_long_Perc %>% 
  mutate(across(c("Fire_Int_Groups", "Continent", "StudyID"), as.factor))

#Create a plantgroup column 
df_long <- species_long_Perc %>%
  mutate(
    PlantGroup = str_extract(base, "(?<=_)[^_]+(?=_)")
  )

#Scale and center percipitation and temperature
df_long$Temp_sc <- as.numeric(scale(df_long$Avg_Temp, center = TRUE, scale = TRUE))
df_long$Per_sc <- as.numeric(scale(df_long$AvgPer, center = TRUE, scale = TRUE))

#Create a column of total size of study
df_long <- df_long %>%
  mutate(
    studysize = as.numeric(Plot_size) * Sample_size
  )

#scale studysize by mean studysize
df_long <- df_long %>%
  mutate(
    area_sc = studysize / mean(studysize)
  )

#Use only first 10 years after fire
df_long <- df_long %>%
  filter(Years_since_fire >= 1, Years_since_fire <= 10)

#Sum cover per plantgroup
summed_df <- df_long %>%
  group_by(StudyID, Years_since_fire, Fire_Int_Groups,
           Continent, PlantGroup, Per_sc, Temp_sc, area_sc, Sample_size) %>%
  summarize(
    Total_cov = sum(cover),
    .groups = "drop"
  )

summed_df <- summed_df %>%
  mutate(
    sample_weight = Sample_size / mean(Sample_size, na.rm = TRUE)
  )

#Fit linear mixed models

#Herbs

herb_df <- summed_df %>%
  filter(PlantGroup == "herb")

ggplot(herb_df, aes(x = Years_since_fire, y = Total_cov)) +
  geom_smooth(aes(color = Fire_Int_Groups)) +
  geom_point(aes(color = Fire_Int_Groups)) +
  facet_wrap(~Continent)

herb_mod <- glmmTMB(log(Total_cov) ~
                      Years_since_fire * Continent * Fire_Int_Groups +
                      (1 | StudyID),
                    data = herb_df,
                    dispformula = ~ Continent)  

#adding weights causes dispersion and uniformity issues
herb_mod2 <- glmmTMB(log(Total_cov) ~
                       Years_since_fire * Continent * Fire_Int_Groups +
                       (1 | StudyID),
                     data = herb_df)    

AIC_vals <- AIC(herb_mod, herb_mod2)
AIC_vals$delta <- AIC_vals$AIC - min(AIC_vals$AIC)
AIC_vals

sum <- summary(herb_mod)
Anova(herb_mod2, type = 'III')

res <- simulateResiduals(herb_mod)
plot(res)

testDispersion(res)
testUniformity(res)
testOutliers(res)
plotResiduals(res, herb_df$Continent)

#Plot predictions!
herb_pred <- emmeans(
  herb_mod,
  ~ Years_since_fire | Fire_Int_Groups * Continent,
  at = list(
    Years_since_fire = seq(
      min(herb_df$Years_since_fire, na.rm = TRUE),
      max(herb_df$Years_since_fire, na.rm = TRUE),
      length.out = 40
    )
  ),
  weights = 'proportional'
) |> 
  as.data.frame() |> 
  mutate(
    fit   = exp(emmean),
    lower = exp(asymp.LCL),
    upper = pmin(exp(asymp.UCL), 100)
  )

herb_pred$Fire_Int_Groups <- factor(
  herb_pred$Fire_Int_Groups,
  levels = c("Low", "Medium", "High")
)

predherbplot <- ggplot(herb_pred,
                       aes(x = Years_since_fire,
                           y = fit,
                           color = Fire_Int_Groups)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Fire_Int_Groups),
              alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) + 
  scale_fill_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) + 
  labs(
    x = "Years since fire",
    y = "Predicted cover",
    color = "Fire intensity"
  ) +
  scale_x_continuous(limits = c(1,10), n.breaks = 6) +
  theme_bw() +
  facet_wrap(~ Continent,
             labeller = labeller(
               Continent = c(
                 "Eurasia" = "Eurasia",
                 "North_America" = "North America"))) +
  ggtitle("Herbs")+
  theme(legend.position="none",
        legend.text=element_text(size=16),
        legend.title=element_text(size=18),
        legend.direction='vertical',
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 16),
        axis.text = element_text(size = 14),
        strip.text = element_text(size=16),
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(),
        plot.title = element_text(size = 18, hjust = 0.5),
        strip.background = element_rect(fill = "white", colour = "NA")) 

predherbplot



#Dwarfshrubs

dwarf_df <- summed_df %>%
  filter(PlantGroup == "dwarfshrub")

ggplot(dwarf_df, aes(x = Years_since_fire, y = Total_cov)) +
  geom_smooth(aes(color = Fire_Int_Groups)) +
  geom_point(aes(color = Fire_Int_Groups)) +
  facet_wrap(~Continent)

dwarf_mod <- glmmTMB(log(Total_cov) ~
                       Years_since_fire * Continent *Fire_Int_Groups+
                       (1 | StudyID),
                     data = dwarf_df)  

dwarf_mod2 <- glmmTMB(log(Total_cov) ~
                        Years_since_fire * Continent *Fire_Int_Groups+
                        (1 | StudyID),
                      data = dwarf_df)     

AIC_vals <- AIC(dwarf_mod, dwarf_mod2)
AIC_vals$delta <- AIC_vals$AIC - min(AIC_vals$AIC)
AIC_vals

summary(dwarf_mod)
Anova(dwarf_mod, type = 'III')

res <- simulateResiduals(dwarf_mod)
plot(res)

testDispersion(res)
testUniformity(res)
testOutliers(res)
plotResiduals(res, dwarf_df$Continent)

#Plot predictions!
dwarf_pred <- emmeans(
  dwarf_mod,
  ~ Years_since_fire | Fire_Int_Groups * Continent,
  at = list(
    Years_since_fire = seq(
      min(herb_df$Years_since_fire, na.rm = TRUE),
      max(herb_df$Years_since_fire, na.rm = TRUE),
      length.out = 40
    )
  ),
  weights = 'proportional'
) |> 
  as.data.frame() |> 
  mutate(
    fit   = exp(emmean),
    lower = exp(asymp.LCL),
    upper = pmin(exp(asymp.UCL), 100)
  )


dwarf_pred$Fire_Int_Groups <- factor(
  dwarf_pred$Fire_Int_Groups,
  levels = c("Low", "Medium", "High")
)

preddwarfplot <- ggplot(dwarf_pred,
                        aes(x = Years_since_fire,
                            y = fit,
                            color = Fire_Int_Groups)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Fire_Int_Groups),
              alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) + 
  scale_fill_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) + 
  labs(
    x = "Years since fire",
    y = "Predicted cover",
    color = "Fire intensity"
  ) +
  scale_x_continuous(limits = c(1,10), n.breaks = 6) +
  theme_bw() +
  facet_wrap(~ Continent,
             labeller = labeller(
               Continent = c(
                 "Eurasia" = "Eurasia",
                 "North_America" = "North America"))) +
  ggtitle("Dwarfshrubs")+
  theme(legend.position="right",
        legend.text=element_text(size=16),
        legend.title=element_text(size=18),
        legend.direction='vertical',
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text = element_text(size = 14),
        strip.text = element_text(size=16),
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(),
        plot.title = element_text(size = 18, hjust = 0.5),
        strip.background = element_rect(fill = "white", colour = "NA")) 

preddwarfplot



#Graminoid

grass_df <- summed_df %>%
  filter(PlantGroup == "graminoid")

ggplot(grass_df, aes(x = Years_since_fire, y = Total_cov)) +
  geom_smooth(aes(color = Fire_Int_Groups)) +
  geom_point(aes(color = Fire_Int_Groups)) +
  facet_wrap(~Continent)

grass_mod <- glmmTMB(log(Total_cov) ~
                       Years_since_fire * Continent *Fire_Int_Groups +
                       (1 | StudyID),
                     dispformula = ~ Continent,
                     data = grass_df)  

grass_mod2 <- glmmTMB(log(Total_cov) ~
                        Years_since_fire * Continent *Fire_Int_Groups +
                        (1 | StudyID),
                      data = grass_df)     

AIC_vals <- AIC(grass_mod, grass_mod2)
AIC_vals$delta <- AIC_vals$AIC - min(AIC_vals$AIC)
AIC_vals

summary(grass_mod)
Anova(grass_mod, type = 'III')

res <- simulateResiduals(grass_mod)
plot(res)

testDispersion(res)
testUniformity(res)
testOutliers(res)
plotResiduals(res, grass_df$Fire_Int_Groups)


#Plot predictions!
grass_pred <- emmeans(
  grass_mod,
  ~ Years_since_fire | Fire_Int_Groups * Continent,
  at = list(
    Years_since_fire = seq(
      min(herb_df$Years_since_fire, na.rm = TRUE),
      max(herb_df$Years_since_fire, na.rm = TRUE),
      length.out = 40
    )
  ),
  weights = 'proportional'
) |> 
  as.data.frame() |> 
  mutate(
    fit   = exp(emmean),
    lower = exp(asymp.LCL),
    upper = pmin(exp(asymp.UCL), 100)
  )

grass_pred$Fire_Int_Groups <- factor(
  grass_pred$Fire_Int_Groups,
  levels = c("Low", "Medium", "High")
)

predgrassplot <- ggplot(grass_pred,
                        aes(x = Years_since_fire,
                            y = fit,
                            color = Fire_Int_Groups)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Fire_Int_Groups),
              alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) + 
  scale_fill_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) + 
  labs(
    x = "Years since fire",
    y = "Predicted cover",
    color = "Fire intensity"
  ) +
  scale_x_continuous(limits = c(1,10), n.breaks = 6) +
  theme_bw() +
  facet_wrap(~ Continent,
             labeller = labeller(
               Continent = c(
                 "Eurasia" = "Eurasia",
                 "North_America" = "North America"))) +
  ggtitle("Graminoids")+
  theme(legend.position="none",
        legend.text=element_text(size=16),
        legend.title=element_text(size=18),
        legend.direction='vertical',
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        axis.text = element_text(size = 14),
        strip.text = element_text(size=16),
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(),
        plot.title = element_text(size = 18, hjust = 0.5),
        strip.background = element_rect(fill = "white", colour = "NA")) 

predgrassplot


#Mosses

moss_df <- summed_df %>%
  filter(PlantGroup == "bryophyte")

ggplot(moss_df, aes(x = Years_since_fire, y = Total_cov)) +
  geom_smooth(aes(color = Fire_Int_Groups)) +
  geom_jitter(aes(color = Fire_Int_Groups)) +
  facet_wrap(~Continent)

moss_mod <- glmmTMB(log(Total_cov) ~
                      Years_since_fire * Continent *Fire_Int_Groups +
                      (1 | StudyID),
                    data = moss_df)  

moss_mod2 <- glmmTMB(log(Total_cov) ~
                       Years_since_fire * Continent *Fire_Int_Groups +
                       (1 | StudyID),
                     data = moss_df)     

AIC_vals <- AIC(moss_mod, moss_mod2)
AIC_vals$delta <- AIC_vals$AIC - min(AIC_vals$AIC)
AIC_vals

summary(moss_mod)
Anova(moss_mod, type = 'III')


res <- simulateResiduals(moss_mod)
plot(res)

testDispersion(res)
testUniformity(res)
testOutliers(res)
plotResiduals(res, moss_df$Fire_Int_Groups)

#Plot predictions!
moss_pred <- emmeans(
  moss_mod,
  ~ Years_since_fire | Fire_Int_Groups * Continent,
  at = list(
    Years_since_fire = seq(
      min(herb_df$Years_since_fire, na.rm = TRUE),
      max(herb_df$Years_since_fire, na.rm = TRUE),
      length.out = 40
    )
  ),
  weights = 'proportional'
) |> 
  as.data.frame() %>%
  mutate(
    fit   = pmin(exp(emmean), 100),
    lower = exp(asymp.LCL),
    upper = pmin(exp(asymp.UCL), 100)
  )


moss_pred$Fire_Int_Groups <- factor(
  moss_pred$Fire_Int_Groups,
  levels = c("Low", "Medium", "High")
)

predmossplot <- ggplot(moss_pred,
                       aes(x = Years_since_fire,
                           y = fit,
                           color = Fire_Int_Groups)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Fire_Int_Groups),
              alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) + 
  scale_fill_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) + 
  labs(
    x = "Years since fire",
    y = "Predicted cover",
    color = "Fire intensity"
  ) +
  scale_x_continuous(limits = c(1,10), n.breaks = 6) +
  theme_bw() +
  facet_wrap(~ Continent,
             labeller = labeller(
               Continent = c(
                 "Eurasia" = "Eurasia",
                 "North_America" = "North America"))) +
  ggtitle("Mosses")+
  theme(legend.position="none",
        legend.text=element_text(size=16),
        legend.title=element_text(size=18),
        legend.direction='vertical',
        axis.title.x = element_text(size = 18),
        axis.title.y = element_blank(),
        axis.text = element_text(size = 14),
        strip.text = element_text(size=16),
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(),
        plot.title = element_text(size = 18, hjust = 0.5),
        strip.background = element_rect(fill = "white", colour = "NA")) 

predmossplot

