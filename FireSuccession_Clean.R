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
library(mgcv)
library(ggpp)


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

#We here do full three way interactions
#Reduced models are found in appendix (Supplementary analysis script)

#Herbs

herb_df <- summed_df %>%
  filter(PlantGroup == "herb")

ggplot(herb_df, aes(x = Years_since_fire, y = Total_cov)) +
  geom_smooth(aes(color = Fire_Int_Groups)) +
  geom_point(aes(color = Fire_Int_Groups)) +
  facet_wrap(~Continent)

herb_mod <- glmmTMB(log_cov ~
                      Years_since_fire * Continent * Fire_Int_Groups +
                      (1 | StudyID),
                    data = herb_df,
                    dispformula = ~ Continent)  

herb_mod2 <- glmmTMB(log_cov ~
                       Years_since_fire * Continent * Fire_Int_Groups +
                       (1 | StudyID),
#                     dispformula = ~ Continent,
                     data = herb_df)    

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

sig_label_herb <- "Years since fire *\n Continent (p=0.01)"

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
    size = 4,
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
                       Years_since_fire * Continent *Fire_Int_Groups+
                       (1 | StudyID),
                     data = dwarf_df)  

dwarf_mod2 <- glmmTMB(log_cov ~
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
      min(dwarf_df$Years_since_fire, na.rm = TRUE),
      max(dwarf_df$Years_since_fire, na.rm = TRUE),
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

sig_label_dwarf <- "Years since fire (p=0.002)"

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
    size = 4,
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
  filter(PlantGroup == "graminoid")

ggplot(grass_df, aes(x = Years_since_fire, y = Total_cov)) +
  geom_smooth(aes(color = Fire_Int_Groups)) +
  geom_point(aes(color = Fire_Int_Groups)) +
  facet_wrap(~Continent)

grass_mod <- glmmTMB(log_cov ~
                       Years_since_fire * Continent *Fire_Int_Groups +
                       (1 | StudyID),
                     data = grass_df)  

grass_mod2 <- glmmTMB(log_cov ~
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

sig_label_grass <- "Years since fire (p=0.004)"

predgrassplot <- ggplot(grass_pred,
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
      label = sig_label_grass),
    aes(npcx = 0.02, npcy = 0.98, label = label),
    hjust = 0,
    vjust = 1,
    size = 4,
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

moss_mod <- glmmTMB(log_cov ~
                      Years_since_fire * Continent *Fire_Int_Groups +
                      (1 | StudyID),
                    data = moss_df)  

moss_mod2 <- glmmTMB(log_cov ~
                       Years_since_fire * Continent *Fire_Int_Groups +
                       (1 | StudyID),
                     dispformula = ~ Fire_Int_Groups,
                     data = moss_df)     

AIC_vals <- AIC(moss_mod, moss_mod2)
AIC_vals$delta <- AIC_vals$AIC - min(AIC_vals$AIC)
AIC_vals

summary(moss_mod)
Anova(moss_mod, type = 'III')


res <- simulateResiduals(moss_mod2)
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

sig_label_moss <- "Years since fire *\n Fire intensity *\n Continent (p=0.004)"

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
    size = 4,
    inherit.aes = FALSE
  ) +
  scale_x_continuous(limits = c(1,10), n.breaks = 6) +
  theme_bw() +
  facet_wrap(~ Continent,
             labeller = labeller(
               Continent = c(
                 "Eurasia" = "Eurasia",
                 "North_America" = "North America"))) +
  ggtitle("Bryophytes")+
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
  filter(Continent == "North_America")

ggplot(tree_NA, aes(x = Years_since_fire, y = Total_cov)) +
  geom_smooth(aes(color = Fire_Int_Groups)) +
  geom_jitter(aes(color = Fire_Int_Groups))

tree_mod_NA <- glmmTMB(log_cov ~
                            Years_since_fire *
                         Fire_Int_Groups +
                         (1 | StudyID),
                       data = tree_NA)  

tree_mod_NA2 <- glmmTMB(log_cov ~
                          Years_since_fire *
                          Fire_Int_Groups +
                          (1 | StudyID),
                        data = tree_NA)   

AIC_vals <- AIC(tree_mod_NA, tree_mod_NA2)
AIC_vals$delta <- AIC_vals$AIC - min(AIC_vals$AIC)
AIC_vals

summary(tree_mod_NA)
Anova(tree_mod_NA, type = 'III')


res <- simulateResiduals(tree_mod_NA)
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

sig_label_treeNA <- "Years since fire (p<0.001)"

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
    data = data.frame(label = sig_label_treeNA),
    aes(npcx = 0.02, npcy = 0.98, label = label),
    hjust = 0,
    vjust = 1,
    size = 4,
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
  filter(Continent == "Eurasia")

ggplot(tree_EU, aes(x = Years_since_fire, y = Total_cov)) +
  geom_smooth(aes(color = Fire_Int_Groups)) +
  geom_jitter(aes(color = Fire_Int_Groups))

#few datapoints more than five years postfire, only use first five
#Few datapoints for low - use only medium and high intensity
tree_EU <- tree_EU %>%
  filter(Years_since_fire >= 1, Years_since_fire <= 5)

tree_mod_EU <- glmmTMB(log_cov ~
                         Years_since_fire *
                         Fire_Int_Groups +
                         (1 | StudyID),
                       data = tree_EU)   

tree_mod_EU2 <- glmmTMB(log_cov) ~
                          Years_since_fire *
                          Fire_Int_Groups +
                          (1 | StudyID),
                        dispformula = ~ Fire_Int_Groups,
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

sig_label_treeEU <- "Fire Intensity (p=0.03)"

predtreeplot_EU <- ggplot(tree_pred_EU,
                          aes(x = Years_since_fire,
                              y = fit,
                              color = Fire_Int_Groups)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Fire_Int_Groups),
              alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  geom_text_npc(
    data = data.frame(label = sig_label_treeEU),
    aes(npcx = 0.02, npcy = 0.98, label = label),
    hjust = 0,
    vjust = 1,
    size = 4,
    inherit.aes = FALSE
  ) +
  labs(
    x = "Years since fire",
    y = "Predicted cover",
    color = "Fire intensity"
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
  scale_x_continuous(limits = c(0,10))

shrub_mod <- glmmTMB(log_cov ~
                       Years_since_fire * Fire_Int_Groups +
                       (1 | StudyID),
                     data = shrub_df)  

shrub_mod2 <- glmmTMB(log_cov) ~
                        Years_since_fire * Fire_Int_Groups +
                        (1 | StudyID),
                      data = shrub_df)    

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

shrub_pred$Fire_Int_Groups <- factor(
  shrub_pred$Fire_Int_Groups,
  levels = c("Low", "Medium", "High")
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

ggsave(totalcoverplot, filename = "TotalCover_lmm.png", 
       dpi = 300, height = 10.52, width =13)



##################################
#Trait models
#################################



#Load trait data
TRY_Traits <- read.csv("TRY_Clean.csv", sep = ";")

traits_wide <- TRY_Traits %>%
  select(-c("n_obs", "trait_SE", "trait_SD")) %>%
  pivot_wider(
    names_from = TraitName,
    values_from = "trait_mean"
  ) 

trait_cols <- c("Dispersal_unit_dry_mass", "Seed_longevity")

#Filter out bryophytes
df_traits <- df_long %>%
  filter(! PlantGroup %in% "bryophyte")

df_traits <- df_traits |> 
  left_join(traits_wide, by = "species")

species_summary <- df_traits %>%
  group_by(PlantGroup, species) %>%
  summarise(
    freq = n(),
    across(all_of(trait_cols), \(x) mean(x, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  arrange(PlantGroup, desc(freq))

plantgroup_dfs <- species_summary %>%
  select(-freq) %>%   # optional: remove frequency column
  group_split(PlantGroup, .keep = FALSE)

species_sp_freq <- df_traits %>%
  filter(str_detect(species, "_sp\\.$")) %>%
  count(species, sort = TRUE)


species_sp_freq <- df_traits %>%
  # keep only genus-level species
  filter(str_detect(species, "_sp\\.$")) %>%
  
  # extract genus
  mutate(genus = str_remove(species, "_sp\\.$")) %>%
  
  # count frequency
  count(species, genus, sort = TRUE) %>%
  
  # for each genus, find matching full species
  rowwise() %>%
  mutate(
    species_names = paste(
      unique(
        df_traits$species[
          str_detect(df_traits$species, paste0("^", genus, "_")) &
            !str_detect(df_traits$species, "_sp\\.$")
        ]
      ),
      collapse = "; "
    )
  ) %>%
  ungroup() %>%
  select(-genus)


writexl::write_xlsx(species_sp_freq, "Species_sp_freq.xlsx")

# Names of species in each dataset
species_try <- unique(TRY_Traits$species)
species_df <- unique(df_long$species)

# Species in TRY_clean that are not in df_long
missing_species <- setdiff(species_try, species_df)

missing_species

#Add average genera level trait values to species_sp
#1. Define traits
traits <- c(
  "Seed_dry_mass",
  "Seed_longevity",
  "Plant_height_vegetative",
  "Leaf_nitrogen",
  "Leaf_area_PI"
)


#2. Define genus/species info
df_traits <- df_traits %>%
  mutate(
    genus = str_extract(species, "^[^_]+"),
    species2 = str_extract(species, "(?<=_).+"),
    is_genus_level = species2 %in% c("sp.", "sp")
  )

#3. Calculate genus level mean trait values for all genera
#that has data for more than 1 species
genus_traits <- df_traits %>%
  filter(!is_genus_level) %>%
  group_by(genus) %>%
  summarise(
    across(
      all_of(traits),
      ~ mean(.x, na.rm = TRUE),
      .names = "{.col}_genus_mean"
    ),
    n_species = n_distinct(species2),
    .groups = "drop"
  ) %>%
  filter(n_species >= 2)


#4. Add to dataset
df_filled <- df_traits %>%
  left_join(genus_traits, by = "genus") %>%
  mutate(
    across(
      all_of(traits),
      ~ if_else(
        is_genus_level & is.na(.x),
        get(paste0(cur_column(), "_genus_mean")),
        .x
      )
    )
  ) %>%
  select(-ends_with("_genus_mean"))

df_filled$species <- as.factor(df_filled$species)

#Drop, Corydalis. sp, Rubus. sp as these genera
#are too morphologically variable to use mean values from

df_filled <- df_filled %>%
  filter(! species %in% c("Corydalis.sp", "Rubus.sp"))

#Remove cover = 0 as that is not relevant here
df_filled <- df_filled |> 
  filter(!cover %in% 0)

#Group into ground/treeshrub layer
Ground_df <-df_filled %>%
  filter(PlantGroup %in% c("dwarfshrub" ,"herb", "graminoid"))

#Group into ground layer
Tree_df <-df_filled %>%
  filter(PlantGroup %in% c("tree", "shrub"))

#Calculate community weighted means
ground.cwm <-   # New dataframe where we can inspect the result
  Ground_df %>%   # First step in the next string of statements
  group_by(StudyID, RowID, Temp_sc, Per_sc, Fire_Int_Groups,
           Years_since_fire, Continent) %>%   # Groups the summary file by Plot number
  summarize(           # Coding for how we want our CWMs summarized
    Height_cwm = weighted.mean(Plant_height_vegetative, cover, na.rm = TRUE),   # Actual calculation of CWMs
    Mass_cwm = weighted.mean(Seed_dry_mass, cover, na.rm = TRUE),
    Nitrogen_cwm = weighted.mean(Leaf_nitrogen, cover, na.rm = TRUE),
    Area_cwm = weighted.mean(Leaf_area_PI, cover, na.rm = TRUE),
    Long_cwm = weighted.mean(Seed_longevity, cover, na.rm = TRUE),
    Disp_cwm = weighted.mean(Dispersal_unit_dry_mass, cover, na.rm = TRUE)
  )

#Same for trees
tree.cwm <-   # New dataframe where we can inspect the result
  Tree_df %>%   # First step in the next string of statements
  group_by(StudyID, RowID, Temp_sc, Per_sc, Fire_Int_Groups,
           Years_since_fire, Continent) %>%   # Groups the summary file by Plot number
  summarize(           # Coding for how we want our CWMs summarized
    Height_cwm = weighted.mean(Plant_height_vegetative, cover, na.rm = TRUE),   # Actual calculation of CWMs
    Mass_cwm = weighted.mean(Seed_dry_mass, cover, na.rm = TRUE),
    Nitrogen_cwm = weighted.mean(Leaf_nitrogen, cover, na.rm = TRUE),
    Area_cwm = weighted.mean(Leaf_area_PI, cover, na.rm = TRUE),
    Long_cwm = weighted.mean(Seed_longevity, cover, na.rm = TRUE),
    Disp_cwm = weighted.mean(Dispersal_unit_dry_mass, cover, na.rm = TRUE)
  )


#Ground level seed mass

seed_mass_mod <- glmmTMB(log(Mass_cwm) ~
                           Years_since_fire * Continent * Fire_Int_Groups +
                           Per_sc + 
                           (1 | StudyID),
                         dispformula = ~ Fire_Int_Groups,
                         data = ground.cwm
)

seed_mass_mod2 <- glmmTMB(log(Mass_cwm) ~
                           Years_since_fire * Continent * Fire_Int_Groups +
                           (1 | StudyID),
                         dispformula = ~ Fire_Int_Groups,
                         data = ground.cwm
)

AIC_vals <- AIC(seed_mass_mod, seed_mass_mod2)
AIC_vals$delta <- AIC_vals$AIC - min(AIC_vals$AIC)
AIC_vals

summary(seed_mass_mod)
Anova(seed_mass_mod, type = 'III')

res <- simulateResiduals(seed_mass_mod2)
plot(res)

testDispersion(res)
testUniformity(res)
testOutliers(res)
plotResiduals(res, ground.cwm$Continent)

#Plot predictions!
seedmass_pred <- emmeans(
  seed_mass_mod,
  ~ Years_since_fire | Fire_Int_Groups * Continent,
  at = list(
    Years_since_fire = seq(
      min(ground.cwm$Years_since_fire, na.rm = TRUE),
      max(ground.cwm$Years_since_fire, na.rm = TRUE),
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

seedmass_pred$Fire_Int_Groups <- factor(
  seedmass_pred$Fire_Int_Groups,
  levels = c("Low", "Medium", "High")
)

sig_label_seedmass <- "Years since fire * \nFire intensity (p=0.02)\nContinent * \nFire intensity (p=0.04)"

seedmassplot <- ggplot(seedmass_pred,
                        aes(x = Years_since_fire,
                            y = fit,
                            color = Fire_Int_Groups)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Fire_Int_Groups),
              alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  facet_wrap(~ Continent,
             labeller = labeller(
               Continent = c(
                 "Eurasia" = "Eurasia",
                 "North_America" = "North America"))) +
  geom_text_npc(
    data = data.frame(
      Continent = "Eurasia",
      label = sig_label_seedmass),
    aes(npcx = 0.02, npcy = 0.98, label = label),
    hjust = 0,
    vjust = 1,
    size = 3.5,
    inherit.aes = FALSE
  ) +
  labs(
    x = "Years since fire",
    y = "mg"
  ) +
  scale_x_continuous(limits = c(1,10), n.breaks = 6) +
  scale_color_manual(values = c("#56B4E9","#E69F00", "#D55E00")) + 
  scale_fill_manual(values = c("#56B4E9","#E69F00", "#D55E00")) + 
  theme_bw() +
  ggtitle("Seed dry mass")+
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

seedmassplot

#Ground level plant height

ggplot(ground.cwm, aes(x = Years_since_fire, y = Height_cwm, 
                       by = Fire_Int_Groups))+
  geom_point(aes(color= Fire_Int_Groups))+
  geom_smooth(aes(color = Fire_Int_Groups))+
  facet_wrap(~Continent)

plant_height_mod <- glmmTMB(log(Height_cwm) ~
                           Years_since_fire * Continent * Fire_Int_Groups +
                           (1 | StudyID),
                         data = ground.cwm
)

plant_height_mod2 <- glmmTMB(log(Height_cwm) ~
                            Years_since_fire * Continent * Fire_Int_Groups +
                            (1 | StudyID),
                          data = ground.cwm
)

AIC_vals <- AIC(plant_height_mod, plant_height_mod2)
AIC_vals$delta <- AIC_vals$AIC - min(AIC_vals$AIC)
AIC_vals

summary(plant_height_mod)
Anova(plant_height_mod, type = 'III')

res <- simulateResiduals(plant_height_mod)
plot(res)

testDispersion(res)
testUniformity(res)
testOutliers(res)
plotResiduals(res, height.cwm$Fire_Int_Groups)

#Plot predictions!
plantheight_pred <- emmeans(
  plant_height_mod,
  ~ Years_since_fire | Fire_Int_Groups * Continent,
  at = list(
    Years_since_fire = seq(
      min(ground.cwm$Years_since_fire, na.rm = TRUE),
      max(ground.cwm$Years_since_fire, na.rm = TRUE),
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

plantheight_pred$Fire_Int_Groups <- factor(
  plantheight_pred$Fire_Int_Groups,
  levels = c("Low", "Medium", "High")
)

sig_label_plantheight <- "Years since fire * \nContinent (p=0.02)\nFire intensity (p<0.0001)"

plantheightplot <- ggplot(plantheight_pred,
                       aes(x = Years_since_fire,
                           y = fit,
                           color = Fire_Int_Groups)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Fire_Int_Groups),
              alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  facet_wrap(~ Continent,
             labeller = labeller(
               Continent = c(
                 "Eurasia" = "Eurasia",
                 "North_America" = "North America"))) +
  geom_text_npc(
    data = data.frame(
      Continent = "Eurasia",
      label = sig_label_plantheight),
    aes(npcx = 0.02, npcy = 0.98, label = label),
    hjust = 0,
    vjust = 1,
    size = 3.5,
    inherit.aes = FALSE
  ) +
  labs(
    x = "Years since fire",
    y = "m"
  ) +
  scale_x_continuous(limits = c(1,10), n.breaks = 6) +
  scale_color_manual(values = c("#56B4E9","#E69F00", "#D55E00")) + 
  scale_fill_manual(values = c("#56B4E9","#E69F00", "#D55E00")) + 
  theme_bw() +
  ggtitle("Plant height") +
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

plantheightplot

#Ground level leaf nitrogen


ggplot(ground.cwm, aes(x = Years_since_fire, y = Nitrogen_cwm, 
                       by = Fire_Int_Groups))+
  geom_point(aes(color= Fire_Int_Groups))+
  geom_smooth(aes(color = Fire_Int_Groups))+
  facet_wrap(~Continent)

nitrogen_mod <- glmmTMB(Nitrogen_cwm ~
                              Years_since_fire * Continent * Fire_Int_Groups +
                              (1 | StudyID),
                            data = ground.cwm
)

nitrogen_mod2 <- glmmTMB(log(Nitrogen_cwm) ~
                               Years_since_fire * Continent * Fire_Int_Groups +
                               (1 | StudyID),
                             data = ground.cwm,
                         REML = FALSE
)

AIC_vals <- AIC(nitrogen_mod, nitrogen_mod2)
AIC_vals$delta <- AIC_vals$AIC - min(AIC_vals$AIC)
AIC_vals

summary(nitrogen_mod)
Anova(nitrogen_mod, type = 'III')

res <- simulateResiduals(nitrogen_mod)
plot(res)

testDispersion(res)
testUniformity(res)
testOutliers(res)
plotResiduals(res, ground.cwm$Fire_Int_Groups)

#Plot predictions!
nitrogen_pred <- emmeans(
  nitrogen_mod,
  ~ Years_since_fire | Fire_Int_Groups * Continent,
  at = list(
    Years_since_fire = seq(
      min(ground.cwm$Years_since_fire, na.rm = TRUE),
      max(ground.cwm$Years_since_fire, na.rm = TRUE),
      length.out = 40
    )
  ),
  weights = 'proportional'
) |> 
  as.data.frame() |> 
  mutate(
    fit   = emmean,
    lower = asymp.LCL,
    upper = asymp.UCL
  )

nitrogen_pred$Fire_Int_Groups <- factor(
  nitrogen_pred$Fire_Int_Groups,
  levels = c("Low", "Medium", "High")
)

sig_label_leafnitrogen <- "Years since fire * \nContinent *\nFire intensity (p=0.03)"

leafnitrogenplot <- ggplot(nitrogen_pred,
                          aes(x = Years_since_fire,
                              y = fit,
                              color = Fire_Int_Groups)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Fire_Int_Groups),
              alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  facet_wrap(~ Continent,
             labeller = labeller(
               Continent = c(
                 "Eurasia" = "Eurasia",
                 "North_America" = "North America"))) +
  geom_text_npc(
    data = data.frame(
      Continent = "Eurasia",
      label = sig_label_leafnitrogen),
    aes(npcx = 0.02, npcy = 0.98, label = label),
    hjust = 0,
    vjust = 1,
    size = 3.5,
    inherit.aes = FALSE
  ) +
  labs(
    x = "Years since fire",
    y = "mg/g"
  ) +
  scale_x_continuous(limits = c(1,10), n.breaks = 6) +
  scale_color_manual(values = c("#56B4E9","#E69F00", "#D55E00")) + 
  scale_fill_manual(values = c("#56B4E9","#E69F00", "#D55E00")) + 
  theme_bw() +
  ggtitle("Leaf nitrogen")+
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

leafnitrogenplot

#Ground level SLA

ggplot(ground.cwm, aes(x = Years_since_fire, y = Area_cwm, 
                       by = Fire_Int_Groups))+
  geom_point(aes(color= Fire_Int_Groups))+
  geom_smooth(aes(color = Fire_Int_Groups))+
  facet_wrap(~Continent)

SLA_mod <- glmmTMB(log(Area_cwm) ~
                          Years_since_fire * Continent * Fire_Int_Groups +
                          (1 | StudyID),
                        data = ground.cwm
)

SLA_mod2 <- glmmTMB(log(Area_cwm) ~
                           Years_since_fire * Continent * Fire_Int_Groups +
                      Temp_sc +
                           (1 | StudyID),
                         data = ground.cwm,
                    REML = FALSE
)

AIC_vals <- AIC(SLA_mod, SLA_mod2)
AIC_vals$delta <- AIC_vals$AIC - min(AIC_vals$AIC)
AIC_vals

summary(SLA_mod)
Anova(SLA_mod, type = 'III')

res <- simulateResiduals(SLA_mod)
plot(res)

testDispersion(res)
testUniformity(res)
testOutliers(res)
plotResiduals(res, ground.cwm$Fire_Int_Groups)

#Plot predictions!
SLA_pred <- emmeans(
  SLA_mod,
  ~ Years_since_fire | Fire_Int_Groups * Continent,
  at = list(
    Years_since_fire = seq(
      min(ground.cwm$Years_since_fire, na.rm = TRUE),
      max(ground.cwm$Years_since_fire, na.rm = TRUE),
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

SLA_pred$Fire_Int_Groups <- factor(
  SLA_pred$Fire_Int_Groups,
  levels = c("Low", "Medium", "High")
)

sig_label_SLA <- "Years since fire * \nContinent *\nFire intensity (p=0.02)"

SLAplot <- ggplot(SLA_pred,
                           aes(x = Years_since_fire,
                               y = fit,
                               color = Fire_Int_Groups)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Fire_Int_Groups),
              alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  facet_wrap(~ Continent,
             labeller = labeller(
               Continent = c(
                 "Eurasia" = "Eurasia",
                 "North_America" = "North America"))) +
  geom_text_npc(
    data = data.frame(
      Continent = "Eurasia",
      label = sig_label_SLA),
    aes(npcx = 0.02, npcy = 0.98, label = label),
    hjust = 0,
    vjust = 1,
    size = 3.5,
    inherit.aes = FALSE
  ) +
  labs(
    x = "Years since fire",
    y = expression(mm^2/mg)
  ) +
  scale_x_continuous(limits = c(1,10), n.breaks = 6) +
  scale_color_manual(values = c("#56B4E9","#E69F00", "#D55E00")) + 
  scale_fill_manual(values = c("#56B4E9","#E69F00", "#D55E00")) + 
  theme_bw() +
  ggtitle("SLA")+
  theme(legend.position="none",
        legend.text=element_text(size=16),
        legend.title=element_text(size=18),
        legend.direction='vertical',
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16),
        axis.text = element_text(size = 14),
        strip.text = element_text(size=16),
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(),
        plot.title = element_text(size = 18, hjust = 0.5),
        strip.background = element_rect(fill = "white", colour = "NA")) 

SLAplot

combinedtraitplot_ground <- ( (plantheightplot|seedmassplot)/
  (SLAplot|leafnitrogenplot) ) + plot_annotation(tag_levels = "A")

combinedtraitplot_ground

ggsave(plot = combinedtraitplot_ground, filename = "traitplots_ground.png",
       dpi = 300, height = 8.45, width = 13)


#Tree layer SLA
#One for Eurasia, one for North America

ggplot(tree.cwm, aes(x = Years_since_fire, y = Area_cwm, 
                       by = Fire_Int_Groups))+
  geom_point(aes(color= Fire_Int_Groups))+
  geom_smooth(aes(color = Fire_Int_Groups))+
  facet_wrap(~Continent)

tree.eu <- tree.cwm |> 
  filter(Continent == "Eurasia") |> 
  filter(Years_since_fire >= 1, Years_since_fire <= 5)

tree.na <- tree.cwm |> 
  filter(Continent == "North_America")

SLA.eu <- tree.eu |> 
  filter(!is.na(Area_cwm))

SLA_tree_eu <- glmmTMB(log(Area_cwm) ~
                     Years_since_fire * Fire_Int_Groups +
                     (1 | StudyID),
                     dispformula = ~ Fire_Int_Groups,
                   data = SLA.eu
)

SLA_tree_eu2 <- glmmTMB(log(Area_cwm) ~
                      Years_since_fire * Fire_Int_Groups +
                        Temp_sc +
                      (1 | StudyID),
                    data = tree.eu,
                    REML = FALSE
)

AIC_vals <- AIC(SLA_tree_eu, SLA_tree_eu2)
AIC_vals$delta <- AIC_vals$AIC - min(AIC_vals$AIC)
AIC_vals

summary(SLA_tree_eu)
Anova(SLA_tree_eu, type = 'III')

res <- simulateResiduals(SLA_tree_eu)
plot(res)

testDispersion(res)
testUniformity(res)
testOutliers(res)
plotResiduals(res, SLA.eu$Fire_Int_Groups)

#Plot predictions!
SLA_tree_eu_pred <- emmeans(
  SLA_tree_eu,
  ~ Years_since_fire | Fire_Int_Groups,
  at = list(
    Years_since_fire = seq(
      min(tree.eu$Years_since_fire, na.rm = TRUE),
      max(tree.eu$Years_since_fire, na.rm = TRUE),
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

SLA_tree_eu_pred$Fire_Int_Groups <- factor(
  SLA_tree_eu_pred$Fire_Int_Groups,
  levels = c("Low", "Medium", "High")
)

sig_label_SLA_teu <- "Years since fire * \nContinent *\nFire intensity (p=0.03)"

SLA_tree_eu_plot <- ggplot(SLA_tree_eu_pred,
                  aes(x = Years_since_fire,
                      y = fit,
                      color = Fire_Int_Groups)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Fire_Int_Groups),
              alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  facet_wrap(~ Continent,
             labeller = labeller(
               Continent = c(
                 "Eurasia" = "Eurasia",
                 "North_America" = "North America"))) +
  geom_text_npc(
    data = data.frame(
      Continent = "Eurasia",
      label = sig_label_SLA_teu),
    aes(npcx = 0.02, npcy = 0.98, label = label),
    hjust = 0,
    vjust = 1,
    size = 3.5,
    inherit.aes = FALSE
  ) +
  labs(
    x = "Years since fire",
    y = expression(mm^2/mg)
  ) +
  scale_x_continuous(limits = c(1,5), n.breaks = 4) +
  scale_y_continuous(limits= c(4, 20), n.breaks = 4) +
  scale_color_manual(values = c("#56B4E9","#E69F00", "#D55E00")) + 
  scale_fill_manual(values = c("#56B4E9","#E69F00", "#D55E00")) + 
  theme_bw() +
  ggtitle("SLA")+
  theme(legend.position="none",
        legend.text=element_text(size=16),
        legend.title=element_text(size=18),
        legend.direction='vertical',
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16),
        axis.text = element_text(size = 14),
        strip.text = element_text(size=16),
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(),
        plot.title = element_text(size = 18, hjust = 0.5),
        strip.background = element_rect(fill = "white", colour = "NA")) 

SLA_tree_eu_plot

SLA.na <- tree.na |> 
  filter(!is.na(Area_cwm))

SLA_tree_na <- glmmTMB(log(Area_cwm) ~
                         Years_since_fire * Fire_Int_Groups +
                         Per_sc + Temp_sc +
                         (1 | StudyID),
                       data = SLA.na
)

SLA_tree_na2 <- glmmTMB(log(Area_cwm) ~
                          Years_since_fire * Fire_Int_Groups +
                          Temp_sc + Per_sc +
                          (1 | StudyID),
                        data = SLA.na,
                        REML = FALSE
)

AIC_vals <- AIC(SLA_tree_na, SLA_tree_na2)
AIC_vals$delta <- AIC_vals$AIC - min(AIC_vals$AIC)
AIC_vals

summary(SLA_tree_na)
Anova(SLA_tree_na, type = 'III')

res <- simulateResiduals(SLA_tree_na)
plot(res)

testDispersion(res)
testUniformity(res)
testOutliers(res)
plotResiduals(res, SLA.na$Fire_Int_Groups)

#Plot predictions!
SLA_tree_na_pred <- emmeans(
  SLA_tree_na,
  ~ Years_since_fire | Fire_Int_Groups,
  at = list(
    Years_since_fire = seq(
      min(tree.eu$Years_since_fire, na.rm = TRUE),
      max(tree.eu$Years_since_fire, na.rm = TRUE),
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

SLA_tree_na_pred$Fire_Int_Groups <- factor(
  SLA_tree_na_pred$Fire_Int_Groups,
  levels = c("Low", "Medium", "High")
)

sig_label_SLA_tna <- "Years since fire * \nContinent *\nFire intensity (p=0.03)"

SLA_tree_na_plot <- ggplot(SLA_tree_na_pred,
                           aes(x = Years_since_fire,
                               y = fit,
                               color = Fire_Int_Groups)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = Fire_Int_Groups),
              alpha = 0.2, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.2) +
  geom_text_npc(
    data = data.frame(
      label = sig_label_SLA_tna),
    aes(npcx = 0.02, npcy = 0.98, label = label),
    hjust = 0,
    vjust = 1,
    size = 3.5,
    inherit.aes = FALSE
  ) +
  labs(
    x = "Years since fire",
    y = expression(mm^2/mg)
  ) +
  scale_x_continuous(limits = c(1,5), n.breaks = 4) +
  scale_y_continuous(limits= c(4, 20), n.breaks = 4) +
  scale_color_manual(values = c("#56B4E9","#E69F00", "#D55E00")) + 
  scale_fill_manual(values = c("#56B4E9","#E69F00", "#D55E00")) + 
  theme_bw() +
  ggtitle("SLA")+
  theme(legend.position="none",
        legend.text=element_text(size=16),
        legend.title=element_text(size=18),
        legend.direction='vertical',
        axis.title.x = element_text(size=16),
        axis.title.y = element_text(size=16),
        axis.text = element_text(size = 14),
        strip.text = element_text(size=16),
        panel.grid.minor = element_blank(), 
        panel.grid.major = element_blank(),
        plot.title = element_text(size = 18, hjust = 0.5),
        strip.background = element_rect(fill = "white", colour = "NA")) 

SLA_tree_na_plot

