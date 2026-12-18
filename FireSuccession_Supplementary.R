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

#Use only first 10 years after fire
df_long <- df_long %>%
  filter(Years_since_fire >= 1, Years_since_fire <= 10)

#Sum cover per plantgroup
summed_df <- df_long %>%
  group_by(StudyID, Years_since_fire, Fire_Int_Groups,
           Continent, PlantGroup, Per_sc, Temp_sc, Sample_size) %>%
  summarize(
    Total_cov = sum(cover),
    .groups = "drop"
  )

#Remove zero entries if no positive entries exists for that
#plant group and study
summed_df <- summed_df %>%
  group_by(StudyID, PlantGroup) %>%
  filter(Total_cov > 0 | any(Total_cov > 0, na.rm = TRUE)) %>%
  ungroup()

#Make cover non-zero ang log
summed_df <- summed_df |> 
  mutate(
    log_cov = log(Total_cov + 0.1)
  )

#Fit linear mixed models

#We here do reduced models as complement to full models
#Remember to use REML = TRUE while comparing
#But standard ML for final model

#Herbs

herb_df <- summed_df %>%
  filter(PlantGroup == "herb")

ggplot(herb_df, aes(x = Years_since_fire, y = Total_cov)) +
  geom_smooth(aes(color = Fire_Int_Groups)) +
  geom_point(aes(color = Fire_Int_Groups)) +
  facet_wrap(~Continent)

herb_mod <- glmmTMB(log_cov~
                      Years_since_fire * Continent +
                      Years_since_fire * Fire_Int_Groups +
                      (1 | StudyID),
                    data = herb_df,
                    dispformula = ~ Continent)  

herb_mod2 <- glmmTMB(log_cov ~
                       Years_since_fire * Continent +
                       Years_since_fire * Fire_Int_Groups +
                       (1 | StudyID),
                     data = herb_df,
                     REML = TRUE)    

AIC_vals <- AIC(herb_mod, herb_mod2)
AIC_vals$delta <- AIC_vals$AIC - min(AIC_vals$AIC)
AIC_vals

sum <- summary(herb_mod)
Anova(herb_mod, type = 'III')

res <- simulateResiduals(herb_mod)
plot(res)

testDispersion(res)
testUniformity(res)
testOutliers(res)
plotResiduals(res, herb_df$Fire_Int_Groups)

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

sig_label_herb <- "Years since fire * Continent (p=0.004)\nYears since fire * Fire intensity (p=0.005)"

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
  geom_text_npc(
    data = data.frame(
      Continent = "Eurasia",
      label = sig_label_herb),
    aes(npcx = 0.02, npcy = 0.98, label = label),
    hjust = 0,
    vjust = 1,
    size = 3,
    inherit.aes = FALSE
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
  filter(PlantGroup == "dwarfshrub") |> 
  filter(!is.na(log_cov))

ggplot(dwarf_df, aes(x = Years_since_fire, y = Total_cov)) +
  geom_smooth(aes(color = Fire_Int_Groups)) +
  geom_point(aes(color = Fire_Int_Groups)) +
  facet_wrap(~Continent)

dwarf_mod <- glmmTMB(log_cov ~
                       Years_since_fire  +
                       Continent * Fire_Int_Groups +
                       (1 | StudyID),
                     data = dwarf_df)  

dwarf_mod2 <- glmmTMB(log_cov ~
                        Years_since_fire  +
                        Continent * Fire_Int_Groups +
                        (1 | StudyID),
                      data = dwarf_df,
                      REML = TRUE)     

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

sig_label_dwarf <- "Continent * Fire intensity (p=0.02)\nYears since fire (p=0.001)"

preddwarfplot <- ggplot(dwarf_pred,
                        aes(x = Years_since_fire,
                            y = fit,
                            color = Fire_Int_Groups)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Fire_Int_Groups),
              alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) + 
  scale_fill_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) + 
  geom_text_npc(
    data = data.frame(
      Continent = "Eurasia",
      label = sig_label_dwarf),
    aes(npcx = 0.02, npcy = 0.98, label = label),
    hjust = 0,
    vjust = 1,
    size = 3,
    inherit.aes = FALSE
  ) +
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
  filter(PlantGroup == "graminoid") |> 
  filter(!is.na(log_cov))

ggplot(grass_df, aes(x = Years_since_fire, y = Total_cov)) +
  geom_smooth(aes(color = Fire_Int_Groups)) +
  geom_point(aes(color = Fire_Int_Groups)) +
  facet_wrap(~Continent)

grass_mod <- glmmTMB(log_cov ~
                       Years_since_fire + 
                       Continent  +
                       Fire_Int_Groups +
                       (1 | StudyID),
                     data = grass_df)  

grass_mod2 <- glmmTMB(log_cov ~
                        Years_since_fire * Continent +
                        Years_since_fire * Fire_Int_Groups +
                        (1 | StudyID),
                      dispformula = ~ Continent,
                      data = grass_df,
                      REML = TRUE)     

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
plotResiduals(res, grass_df$Continent)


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

sig_label_grass <- "Years since fire (p=0.002)"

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
  geom_text_npc(
    data = data.frame(
      Continent = "Eurasia",
      label = sig_label_grass),
    aes(npcx = 0.02, npcy = 0.98, label = label),
    hjust = 0,
    vjust = 1,
    size = 3,
    inherit.aes = FALSE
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
  filter(PlantGroup == "bryophyte") |> 
  filter(!is.na(log_cov))

ggplot(moss_df, aes(x = Years_since_fire, y = Total_cov)) +
  geom_smooth(aes(color = Fire_Int_Groups)) +
  geom_jitter(aes(color = Fire_Int_Groups)) +
  facet_wrap(~Continent)

moss_mod <- glmmTMB(log_cov ~
                      Years_since_fire * Continent *Fire_Int_Groups +
                      (1 | StudyID),
                    data = moss_df)  

moss_mod2 <- glmmTMB(log_cov ~
                       Years_since_fire * Continent *Fire_Int_Groups +
                       (1 | StudyID),
                     data = moss_df,
                     REML = TRUE)     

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

sig_label_moss <- "Years since fire * Continent * \nFire intensity (p=0.007)"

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
  geom_text_npc(
    data = data.frame(
      Continent = "Eurasia",
      label = sig_label_moss),
    aes(npcx = 0.02, npcy = 0.98, label = label),
    hjust = 0,
    vjust = 1,
    size = 3,
    inherit.aes = FALSE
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


#Trees

#Split data by continent due to large difference in data-amounts
tree_NA <- summed_df %>%
  filter(PlantGroup == "tree") %>%
  filter(Continent == "North_America") |> 
  filter(!is.na(log_cov))

ggplot(tree_NA, aes(x = Years_since_fire, y = Total_cov)) +
  geom_smooth(aes(color = Fire_Int_Groups)) +
  geom_jitter(aes(color = Fire_Int_Groups))

tree_mod_NA <- glmmTMB(log_cov ~
                         Years_since_fire +
                         Fire_Int_Groups +
                         (1 | StudyID),
                       data = tree_NA)  

tree_mod_NA2 <- glmmTMB(log_cov ~
                          Years_since_fire +
                          Fire_Int_Groups +
                          (1 | StudyID),
                        data = tree_NA)   

AIC_vals <- AIC(tree_mod_NA, tree_mod_NA2)
AIC_vals$delta <- AIC_vals$AIC - min(AIC_vals$AIC)
AIC_vals

summary(tree_mod_NA)
Anova(tree_mod_NA, type = 'III')


res <- simulateResiduals(tree_mod_NA2)
plot(res)

testDispersion(res)
testUniformity(res)
testOutliers(res)
plotResiduals(res, tree_NA$Fire_Int_Groups)

#Plot predictions!
tree_pred_NA <- emmeans(
  tree_mod_NA,
  ~ Years_since_fire | Fire_Int_Groups,
  at = list(
    Years_since_fire = seq(
      min(tree_NA$Years_since_fire, na.rm = TRUE),
      max(tree_NA$Years_since_fire, na.rm = TRUE),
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

tree_pred_NA$Fire_Int_Groups <- factor(
  tree_pred_NA$Fire_Int_Groups,
  levels = c("Low", "Medium", "High")
)

sig_label_treeNA <- "Fire intensity (p<0.0001)\nYears since fire (p<0.001)"

predtreeplot_NA <- ggplot(tree_pred_NA,
                          aes(x = Years_since_fire,
                              y = fit,
                              color = Fire_Int_Groups)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Fire_Int_Groups),
              alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  scale_y_continuous(limits = c(0,100), n.breaks = 5) +
  scale_color_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) + 
  scale_fill_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) + 
  labs(
    x = "Years since fire",
    y = "Predicted cover",
    color = "Fire intensity"
  ) +
  geom_text_npc(
    data = data.frame(
      label = sig_label_treeNA),
    aes(npcx = 0.02, npcy = 0.98, label = label),
    hjust = 0,
    vjust = 1,
    size = 3,
    inherit.aes = FALSE
  ) +
  scale_x_continuous(limits = c(1,10), n.breaks = 6) +
  theme_bw() +
  ggtitle("Trees North America")+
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

predtreeplot_NA


tree_EU <- summed_df %>%
  filter(PlantGroup == "tree") %>%
  filter(Continent == "Eurasia") |> 
  filter(!is.na(log_cov))

ggplot(tree_EU, aes(x = Years_since_fire, y = Total_cov)) +
  geom_smooth(aes(color = Fire_Int_Groups)) +
  geom_jitter(aes(color = Fire_Int_Groups))

#few datapoints more than five years postfire, only use first five
#Few datapoints for low - use only medium and high intensity
tree_EU <- tree_EU %>%
  filter(Years_since_fire >= 1, Years_since_fire <= 5)

tree_mod_EU <- glmmTMB(log_cov ~
                         Years_since_fire +
                         Fire_Int_Groups +
                         (1 | StudyID),
                       data = tree_EU)   

tree_mod_EU2 <- glmmTMB(log_cov ~
                          Years_since_fire +
                          Fire_Int_Groups +
                          (1 | StudyID),
                        data = tree_EU)   

AIC_vals <- AIC(tree_mod_EU, tree_mod_EU2)
AIC_vals$delta <- AIC_vals$AIC - min(AIC_vals$AIC)
AIC_vals

summary(tree_mod_EU)
Anova(tree_mod_EU, type = 'III')

res <- simulateResiduals(tree_mod_EU)
plot(res)

testDispersion(res)
testUniformity(res)
testOutliers(res)
plotResiduals(res, tree_EU$Fire_Int_Groups)

#Plot predictions!
tree_pred_EU <- emmeans(
  tree_mod_EU,
  ~ Years_since_fire | Fire_Int_Groups,
  at = list(
    Years_since_fire = seq(
      min(tree_EU$Years_since_fire, na.rm = TRUE),
      max(tree_EU$Years_since_fire, na.rm = TRUE),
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

tree_pred_EU$Fire_Int_Groups <- factor(
  tree_pred_EU$Fire_Int_Groups,
  levels = c("Low", "Medium", "High")
)

sig_label_treeEU <- "Fire intensity (p<0.001)\nYears since fire (p=0.03)"

predtreeplot_EU <- ggplot(tree_pred_EU,
                          aes(x = Years_since_fire,
                              y = fit,
                              color = Fire_Int_Groups)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Fire_Int_Groups),
              alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  labs(
    x = "Years since fire",
    y = "Predicted cover",
    color = "Fire intensity"
  ) +
  geom_text_npc(
    data = data.frame(
      label = sig_label_treeEU),
    aes(npcx = 0.02, npcy = 0.98, label = label),
    hjust = 0,
    vjust = 1,
    size = 3,
    inherit.aes = FALSE
  ) +
  scale_x_continuous(limits = c(1,5), n.breaks = 6) +
  theme_bw() +
  scale_color_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) + 
  scale_fill_manual(values = c("#56B4E9", "#E69F00", "#D55E00")) + 
  ggtitle("Trees Europe")+
  theme(legend.position="none",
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

predtreeplot_EU

#Shrubs

#Keep only shrubs from North America
shrub_df <- summed_df %>%
  filter(PlantGroup == "shrub") %>%
  filter(Continent == "North_America") |> 
  filter(!is.na(log_cov))

ggplot(shrub_df, aes(x = Years_since_fire, y = Total_cov)) +
  geom_smooth(aes(color = Fire_Int_Groups)) +
  geom_jitter(aes(color = Fire_Int_Groups)) +
  scale_y_continuous(limits = c(0,10))

shrub_mod <- glmmTMB(log_cov ~
                       Years_since_fire * Fire_Int_Groups +
                       (1 | StudyID),
                     data = shrub_df)  

shrub_mod2 <- glmmTMB(log_cov ~
                        Years_since_fire + Fire_Int_Groups +
                        (1 | StudyID),
                      data = shrub_df,
                      REML = TRUE)    

AIC_vals <- AIC(shrub_mod, shrub_mod2)
AIC_vals$delta <- AIC_vals$AIC - min(AIC_vals$AIC)
AIC_vals

summary(shrub_mod)
Anova(shrub_mod, type = 'III')

res <- simulateResiduals(shrub_mod)
plot(res)

testDispersion(res)
testUniformity(res)
testOutliers(res)
plotResiduals(res, shrub_df$Fire_Int_Groups)

#Plot predictions!
shrub_pred <- emmeans(
  shrub_mod,
  ~ Years_since_fire | Fire_Int_Groups,
  at = list(
    Years_since_fire = seq(
      min(shrub_df$Years_since_fire, na.rm = TRUE),
      max(shrub_df$Years_since_fire, na.rm = TRUE),
      length.out = 40
    )
  ),
  weights = 'proportional'
) |> 
  as.data.frame() |> 
  mutate(
    fit   = exp(emmean),
    lower = exp(asymp.LCL),
    upper = exp(asymp.UCL)
  )

sig_label_shrub <- "Years since fire * \n Fire Intensity (p<0.0001)"

predshrubplot <- ggplot(shrub_pred,
                        aes(x = Years_since_fire,
                            y = fit,
                            color = Fire_Int_Groups)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Fire_Int_Groups),
              alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  geom_text_npc(
    data = data.frame(label = sig_label_shrub),
    aes(npcx = 0.02, npcy = 0.98, label = label),
    hjust = 0,
    vjust = 1,
    size = 4,
    inherit.aes = FALSE
  ) +
  labs(
    x = "Years since fire",
    y = "Predicted cover"
  ) +
  scale_x_continuous(limits = c(1,10), n.breaks = 6) +
  scale_y_continuous(limits = c(0,100), n.breaks = 5) +
  scale_color_manual(values = c("#56B4E9","#E69F00", "#D55E00")) + 
  scale_fill_manual(values = c("#56B4E9","#E69F00", "#D55E00")) + 
  theme_bw() +
  ggtitle("Shrubs North America")+
  theme(legend.position="none",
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

predshrubplot


totalcoverplot <- ( (predtreeplot_NA|predtreeplot_EU|predshrubplot)/
                      (predherbplot|preddwarfplot)/(predgrassplot|predmossplot) ) + 
  plot_annotation(tag_levels = "A")

totalcoverplot

ggsave(totalcoverplot, filename = "TotalCover_lmm_reduced.png", 
       dpi = 300, height = 10.52, width =13)
