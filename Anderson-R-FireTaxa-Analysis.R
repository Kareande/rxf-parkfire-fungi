# KAT ANDERSON OTU ANALYSIS WITH R
# Last updated 2026: 

#----------------------------------------------------------------------------------------------------------------------#
#------------------------------------------------- PREPPING WORKSPACE -------------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Install/load packages
#install.packages("tidyverse")
#install.packages("vegan")
#install.packages("indicspecies")
#install.packages("ggrepel")
#install.packages("viridis")
#install.packages("emmeans")
#install.packages("multcomp")
#install.packages("UpSetR")
#install.packages("ggvenn")
#install.packages("patchwork")
#install.packages("cowplot")
#install.packages("glmmTMB")
#install.packages("DHARMa")
#devtools::install_github("r-lib/conflicted")
library(vegan)          # microbio diversity
library(indicspecies)   # indicator species analysis
library(ggrepel)        # label text overlap
library(viridis)        # plot colors
library(emmeans)        # generating sig group labels
library(multcomp)       # compact lettering
library(UpSetR)         # overlap graph
library(ggvenn)         # venn diagram
library(patchwork)      # combine plots (for gg)
library(cowplot)        # combine plots (also non gg)
library(glmmTMB)        # mixed models
library(DHARMa)         # checking glmm residuals
library(conflicted)     # detect conflicting packages
library(tidyverse)      # data manipulation + ggplot2 ***load last to prevent masking***
conflicts_prefer(dplyr::select, dplyr::filter, dplyr::summarize, .quiet = T)

## Set working directory
# wd <- "C://Users//Kat//VS_Code//rxf-parkfire-fungi"
# wd <- "C://Users//mulle//VS_Code//rxf-parkfire-fungi"
setwd(wd)

## Set seed for reproducability
set.seed(03312022)

## Git repo
#git clone https://github.com/Kareande/rxf-parkfire-fungi.git
#git status
#git checkout septimelata
#git add .
#git reset HEAD
#git commit -m "comment message"    #-am skips stage step
#git commit --amend
#git push
#git pull origin septimelata


#----------------------------------------------------------------------------------------------------------------------#
#---------------------------------------------------- TIDY DATASET ----------------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Create function to extract metadata from sample name
sample_lookup <- function(df, sampleid) {
  df |> mutate(site = factor(str_extract(df[[sampleid]], "(?<=_)\\d+"),     # extract after "_" through digits
                             levels = c("2", "4", "5", "7",
                                        "10", "12", "1", "3",
                                         "6", "8", "9", "11")),             # order sites, NoRxF before RxF
               subsite = str_extract(df[[sampleid]], "(?<=_)\\d+\\w"),      # after "_" through digits and one word char
               month = factor(str_extract(df[[sampleid]], "(\\d+)$"),            # extract all digits from end of string
                              levels = c("1", "7"),
                              labels = c("1" = "January", "7" = "July")),                # format months
               pair = factor(str_replace_all(site, c("10" = "PairY", "9" = "PairY",      # designate pairs
                                                     "12" = "PairZ", "11" = "PairZ",     # double-digit #'s first
                                                     "2" = "PairT", "1" = "PairT",
                                                     "4" = "PairV", "3" = "PairV",
                                                     "5" = "PairW", "6" = "PairW",
                                                     "7" = "PairX", "8" = "PairX"))),
               treatment = factor(str_replace_all(site, c("10" = "NoRxF", "9" = "RxF",   # designate treatments
                                                          "12" = "NoRxF", "11" = "RxF",  # double-digit #'s first
                                                          "2" = "NoRxF", "1" = "RxF",
                                                          "4" = "NoRxF", "3" = "RxF",
                                                          "5" = "NoRxF", "6" = "RxF",
                                                          "7" = "NoRxF", "8" = "RxF")),
                                  levels = c("NoRxF", "RxF"),
                                  labels = c("Wildfire Only", "RxF + Wildfire")),
               tmntmonth = factor(paste0(treatment, ", ", month),                         # combine tmnt and month
                                  levels = c("Wildfire Only, January",                   # label tmnt months
                                             "Wildfire Only, July",
                                             "RxF + Wildfire, January",
                                             "RxF + Wildfire, July")))
}

## Load in taxonomy/function data
trait_tbl <- read.delim("Data/taxa_traits_otus.tsv", sep = "\t", check.names = FALSE) |>
  as.data.frame() |>
  rename(otu = "feature-id",
         taxonomy = "taxon",
         genus = "fungal_traits_genus") |>
  rename_with(~ str_replace_all(.x, "_template", "")) |>
  select(-confidence, -c(8:9, 11:33)) |>
  slice(-1)
glimpse(trait_tbl)
names(trait_tbl)

## Load in rarefied data
rarified_tble <- read.delim("Data/feat_freq_rarefied.tsv", sep = "\t", check.names = FALSE, skip = 1) |>
  as.data.frame() |>
  rename_with(~ paste0("sample_", .x, recycle0 = TRUE)) |>            # rename columns to not begin w/ integer
  rename(otu = "sample_#OTU ID") |>                                   # rename OTU column to OTU
  pivot_longer(-otu, values_to = "obs", names_to = "sample") |>       # make tidy with one row per OTU-Sample
  select(sample, otu, obs)                                            # re-order desired columns
glimpse(rarified_tble)
length(unique(rarified_tble$otu)) # 1197 OTU, rarefied


#----------------------------------------------------------------------------------------------------------------------#
#-------------------------------------------- CALCULATE DIVERSITY INDEXES ---------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Join filter OTU table for functional groups of interest
lifestyles <- unique(trait_tbl$primary_lifestyle)[c(1, 3, 7:9, 11:19)]  # list undesirable lifestyles
rarefied_trait_tbl <- rarified_tble |>                                  # start w/ rarefied table
  left_join(trait_tbl, by = c("otu")) |>                                # join taxonomy using otu and sample
  filter(!primary_lifestyle %in% lifestyles)
glimpse(rarefied_trait_tbl)
unique(rarefied_trait_tbl$primary_lifestyle)
unique(rarefied_trait_tbl$secondary_lifestyle)
unique(rarefied_trait_tbl$comment_on_lifestyle)
unique(rarefied_trait_tbl$decay_substrate)
length(unique(rarefied_trait_tbl$otu)) # 297 OTU

## Make taxa diversity index table (w/ rabnd and diversity indexes)
smpl_div <- rarefied_trait_tbl |>                               # tbl w/ obs per taxa within each sample
  summarize(.by = c(sample),                                    # calc per whole smpl
         smpl.abnd = sum(obs),                                  # total obs per smpl
         smpl.rich = specnumber(obs),                           # no of unique OTU per smpl
         smpl.shan = diversity(obs, index = "shannon"),         # Shannon diversity per smpl
         smpl.simp = diversity(obs, index = "simpson"),         # Simpson diversity per smpl
         smpl.insimp = diversity(obs, index = "invsimpson")) |> # 1/Simpson per smpl
  sample_lookup("sample") |>                                    # add metadata
  select(sample, smpl.abnd, smpl.rich, smpl.shan, smpl.simp,
        smpl.insimp, site, pair, subsite, treatment, month, tmntmonth)  # re-order desired columns
glimpse(smpl_div)

smpl_rabnd <- rarefied_trait_tbl |>                               # tbl w/ obs per taxa within each sample
  mutate(.by = c(sample, otu), obs = sum(obs)) |>
  mutate(.by = c(sample),                                       # calc per whole smpl
         smpl.abnd = sum(obs),                                  # total obs per smpl
         smpl.rich = specnumber(obs)) |>                           # no of unique OTU per smpl
  mutate(smpl.rabnd = (obs / smpl.abnd) * 100) |>               # rel abnd (%) of each OTU within each smpl
  sample_lookup("sample") |>                                    # add metadata
  select(sample, genus, primary_lifestyle, obs, smpl.abnd,
         smpl.rabnd, subsite, site, pair, treatment, month,
         tmntmonth, everything())                               # re-order desired columns
glimpse(smpl_rabnd)


#----------------------------------------------------------------------------------------------------------------------#
#------------------------------------------ VISUALIZE FUNGAL OTU PROPORTIONS ------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#
dev.off()

## Total number of OTUs
length(unique(smpl_rabnd$otu))      # 297 unique fungal OTU
length(unique(smpl_rabnd$taxonomy)) # 240 unique fungal taxa
length(smpl_rabnd$otu)              # 36234 total fungal OTU obs

## View unique OTUs per tmnt
metric <- "Unique Filtered OTU Treatment"
plt_type <- "upset"

png(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, ".png"),
    width = 1500, height = 1000)

smpl_rabnd |>
  filter(obs > 0) |>
  arrange(treatment) |>
  group_by(treatment, otu) |>
  summarize(present = n(), .groups = "drop") |>
  filter(present > 0) |>
  select(treatment, otu) |>
  distinct() |>
  with(split(otu, treatment)) |>
  fromList() |>
  upset(nintersects = NA,
        sets = unique(smpl_div$treatment),
        sets.x.label = "Number of Unique OTU Treatments",
        text.scale = c(1.4,                   # main title text scaling
                       1.4,                   # subtitle text scaling
                       1.4,                   # axis label text scaling
                       1.4,                   # tick label text scaling
                       1.4,                   # set label size (treatment)
                       1.4))                  # intersection label size
dev.off()

## View unique OTUs per month
metric <- "Unique Filtered OTU Month"
plt_type <- "upset"

png(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, ".png"),
    width = 1500, height = 1000)

smpl_rabnd |>
  filter(obs > 0) |>
  arrange(month) |>
  group_by(month, otu) |>
  summarize(present = n(), .groups = "drop") |>
  filter(present > 0) |>
  select(month, otu) |>
  distinct() |>
  with(split(otu, month)) |>
  fromList() |>
  upset(nintersects = NA,
        sets = unique(smpl_div$month),
        sets.x.label = "Number of Unique OTU Months",
        text.scale = c(1.4,                   # main title text scaling
                       1.4,                   # subtitle text scaling
                       1.4,                   # axis label text scaling
                       1.4,                   # tick label text scaling
                       1.4,                   # set label size (month)
                       1.4))                  # intersection label size
dev.off()

## View unique OTUs per tmntmonth
metric <- "Unique Filtered OTU TreatmentMonth"
plt_type <- "upset"

png(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, ".png"),
    width = 1400, height = 1000)

smpl_rabnd |>
  filter(obs > 0) |>
  arrange(tmntmonth) |>
  group_by(tmntmonth, otu) |>
  summarize(present = n(), .groups = "drop") |>
  filter(present > 0) |>
  select(tmntmonth, otu) |>
  distinct() |>
  with(split(otu, tmntmonth)) |>
  fromList() |>
  upset(nintersects = NA,
        sets = unique(smpl_div$tmntmonth),
        mainbar.y.max = 300,
        sets.x.label = "OTUs per Treatment / Sampling Time",
        text.scale = c(1.4,                   # main title text scaling
                       1.4,                   # subtitle text scaling
                       1.4,                   # axis label text scaling
                       1.4,                   # tick label text scaling
                       1.4,                   # set label size (tmntmonth)
                       1.4))                  # intersection label size
dev.off()

#----------------------------------------------------------------------------------------------------------------------#
#--------------------------------- DOES OTU RICHNESS DIFFER B/T TREATMENTS, MONTHS? -----------------------------------#
#----------------------------------------------------------------------------------------------------------------------#
## NOTE:
# Testing treatment, month, treatment:month and must consider the pseudoreplication of samples and resampling over the
# months. Fixed effects are treatment and month. Random effects are the samples/subsites nested within each site, sites
# nested within pairs, and resampling over months. The most complictaed model would account for:
# Treatment:  2 levels,   fixed
# Month:      2 levels,   fixed
# Pair:       6 levels,   random
# Site:       12 levels,  random, nested in pair, would account for months resampling
# Sample:     122 levels, random, nested in site
# After doubting the valdiity of paired soil fungal sites that are 10 to 75m apart, I conducted spatial autocorrelation
# analysis on the paired sites as neighbors and confirmed there is no association between paired sites for any of the
# diversity metrics. I am justified using a paired or unpaired statistical approach.

## Test for difference in richness across treatment and time (count data: negative binomial)
fit_rich_fullnest <- glmmTMB(smpl.rich ~ treatment * month + (1 | pair/site/subsite),
                     family = nbinom2,
                     data = smpl_div)
fit_rich_nestp <- glmmTMB(smpl.rich ~ treatment * month + (1 | pair/site),
                     family = nbinom2,
                     data = smpl_div)
fit_rich_nests <- glmmTMB(smpl.rich ~ treatment * month + (1 | site/subsite),
                     family = nbinom2,
                     data = smpl_div)           
fit_rich_site <- glmmTMB(smpl.rich ~ treatment * month + (1 | site),
                     family = nbinom2,
                     data = smpl_div)
fit_rich_pair <- glmmTMB(smpl.rich ~ treatment * month + (1 | pair),
                     family = nbinom2,
                     data = smpl_div)

## Compare models
AIC(fit_rich_fullnest, fit_rich_nestp, fit_rich_nests, fit_rich_site, fit_rich_pair) # compare estimated fit
fit_rich <- fit_rich_site   # assign best, most justified model

## Check residuals
residuals <- simulateResiduals(fit_rich, nSim = 1000)
plot(residuals)
testUniformity(residuals)
testDispersion(residuals)
testQuantiles(residuals)

## View test significance
summary <- summary(fit_rich)
summary  # fail to reject null hypothesis

## Compare treatment effect
fit_null_tmnt <- glmmTMB(smpl.rich ~ month + (1 | site),
                         family = nbinom2,
                         data = smpl_div)
anova(fit_null_tmnt, fit_rich) # null hypothesis supported

## Extract n and p values
n_obs <- summary(fit_rich)$nobs
p_tmnt_rich <- round(summary$coefficients$cond["treatmentRxF + Wildfire", "Pr(>|z|)"], digits = 2)
p_month_rich <- round(summary$coefficients$cond["monthJuly", "Pr(>|z|)"], digits = 2)
p_tmntmonth_rich <- round(summary$coefficients$cond["treatmentRxF + Wildfire:monthJuly", "Pr(>|z|)"], digits = 2)

## Get estimated marginal means adjusted for pairwise comparisons
emm_rich <- emmeans(fit_rich, ~ treatment * month)
pairs(emm_rich, adjust = "tukey")                                               # adjusted p-vals
emm_rich_resp <- emmeans(fit_rich, ~ treatment * month, type = "response")      # back transform
summary(emm_rich_resp)                                                          # means and conf intervals

## Get significance group lettering from emmeans
grp_rich <- cld(emm_rich, alpha = 0.05, Letters = letters)

# ## Test change in rich over months between and treatments (treatment:month)
# #difference in months approach
# rich_dtbl <- smpl_div |>
#   summarize(.by = c(site, month, treatment, pair), mean_rich = mean(smpl.rich)) |>
#   pivot_wider(names_from = month, values_from = mean_rich) |> # seperate columns for month counts
#   mutate(rich_change = July - January) |>
#   select(-January, -July)
# fit_diff <- t.test(rich_dtbl$rich_change, mu = 0) # is mean diff from 0?
# fit_diff <- t.test(rich_dtbl$rich_change ~ rich_dtbl$treatment) #does change differ by month?
# summary(fit_diff)

## Visualize sample richness per treatment and month
ctheme <- c("#807d7d", "#920202")                                 # designate fill colors for treatments
ctheme2 <- c("#008080", "#CC5500")                                # designate fill colors for months
ccap <- "#4b4a4a"                                                   # designate caption font color
plt_type <- "brplt"
metric <- "Mean Richness "
subject <- "Saprotroph and ECM OTU "
design <- ""
plttit <- paste0(metric, "of ", subject, " \n")            # designate plot title
ytit <- paste0(metric, "(± SE) \n")
capt <- paste0("\nSample richness (n = ", n_obs, "): Treatment (p = ", p_tmnt_rich, "), Month (p = ",
               p_month_rich, "), Treatment*Month (p = ", p_tmntmonth_rich, " )",
               "\nBars sharing the same letter are not significantly different ",
               "(Tukey-adjusted pairwise comparisons from emmeans; α = 0.05).")
smpl_div |>                                                    # start with per-sample OTU table
  summarize(.by = c(treatment, month),             # group by treatment, month
            n = n(),                                          # count number of "samples" involved in calculations
            mean = mean(smpl.rich),                                # no of unique OTU per site
            se   = sd(smpl.rich, na.rm = TRUE) / sqrt(n)) |>       # standard error (not paired so can combine site)
  left_join(grp_rich[, c("treatment", "month", ".group")],     # join sig diff group letters
            by = c("treatment", "month")) |>
  ggplot(aes(x = month, y = mean, fill = treatment)) +
  geom_col(width = 0.7, position = position_dodge(width = 0.7), alpha = 0.8) +
  geom_errorbar(aes(ymin = mean - se,
                    ymax = mean + se),
                width = 0.2,
                position = position_dodge(width = 0.7)) +
  geom_text(aes(label = .group),                              # add sig diff group letters
            position = position_dodge(width = 0.7),
            vjust = -1,
            hjust = -2,
            size = 4) +
  scale_fill_manual(values = ctheme) +                        # bar fill colors
  labs(title = paste0(plttit),                                # plot title
       subtitle = NULL,                                       # plot subtitle
       x = NULL,                                              # x-axis label
       y = paste0(ytit),                                      # y-axis label
       caption = capt,                                        # caption title
       #tag = "Figure X \n",                                  # tag label
       fill = NULL) +                                         # legend title
  theme(text = element_text(size = 16),                       # Overall text size
        plot.title.position = "plot",                         # align title to plot
        plot.title = element_text(hjust = 0.5,                # title justification
                                  size = rel(1.2),            # title font size
                                  face = "bold"),             # title font
        axis.title.x = element_text(face = "bold",            # x-axis font face
                                    size = rel(1)),           # x-axis font size
        axis.title.y = element_text(face = "bold",            # y-axis font face
                                    size = rel(1)),           # y-axis font size
        plot.caption.position = "plot",                       # align caption to plot
        plot.caption = element_text(hjust = 0,                # caption justification (markdown for HTML)
                                        size = rel(0.65),     # caption font size
                                        color = ccap),        # caption font color
        legend.title = element_text(face = "bold",            # legend face
                                    size = rel(1)),           # legend font size
        strip.background = element_rect(fill = ctheme[1],     # strip background color
                                        colour = "white"),    # strip border color
        strip.text = element_text(face = "bold",              # strip font face
                                  size = rel(0.8),            # strip font size
                                  colour = "white"))          # strip font color
ggsave(paste0("figures/",
              str_replace_all(metric, c(" and" = "", " " = "_")),
              str_replace_all(subject, c(" and" = "", " " = "_")),
              str_replace_all(design, c(" and" = "", " " = "_")),
              plt_type, ".png", bg = "white"))

## 2-way Venn Diagram for Treatment
ctheme <- c("#807d7d", "#920202")                                 # designate fill colors for treatments
ctheme2 <- c("#008080", "#CC5500")                                # designate fill colors for months
ccap <- "#4b4a4a"                                                   # designate caption font color
plt_type <- "venn"
metric <- "Presence "
subject <- "Saprotroph and ECM OTU "
design <- "Treatment "
plttit <- paste0(metric, "of ", subject, "\n")            # designate plot title
capt <- paste0("\nSample richness (n = ", n_obs, "): Treatment*Month (p = ", p_tmnt_rich, ")")
smpl_rabnd |>
  summarize(.by = c(otu, treatment),
            obs = sum(obs)) |>
  pivot_wider(names_from = treatment, values_from = obs) |>
  mutate(across(where(is.numeric),
                ~ ifelse(.x > 0, TRUE, FALSE))) |>
  ggvenn(fill_color = c("#3f3f3f", "#c90000"),
         fill_alpha = 0.50,
         stroke_size = 1.2,
         text_size = 11,
         set_name_size = 10) +
    coord_fixed() +
    labs(title = plttit,
         caption = capt) +
    theme(text = element_text(size = 20),
          plot.title = element_text(hjust = 0.5, size = rel(1.2), face = "bold", vjust = -1.4),
          plot.caption = element_text(hjust = 0.5, size = 17, vjust = 10),
          legend.position = "none")
ggsave(paste0("figures/",
              str_replace_all(metric, c(" and" = "", " " = "_")),
              str_replace_all(subject, c(" and" = "", " " = "_")),
              str_replace_all(design, c(" and" = "", " " = "_")),
              plt_type, ".png"))

## 2-way Venn Diagram for Month
ctheme <- c("#807d7d", "#920202")                                 # designate fill colors for treatments
ctheme2 <- c("#008080", "#CC5500")                                # designate fill colors for months
ccap <- "#4b4a4a"                                                   # designate caption font color
plt_type <- "venn"
metric <- "Presence "
subject <- "Saprotroph and ECM OTU "
design <- "Month "
plttit <- paste0(metric, "of ", subject, "\n")            # designate plot title
capt <- paste0("\nSample richness (n = ", n_obs, "): Treatment*Month (p = ", p_month_rich, ")")
smpl_rabnd |>
  summarize(.by = c(otu, month),
            obs = sum(obs)) |>
  pivot_wider(names_from = month, values_from = obs) |>
  mutate(across(where(is.numeric),
                ~ ifelse(.x > 0, TRUE, FALSE))) |>
  ggvenn(fill_color = c("#008080", "#CC5500"),
         fill_alpha = 0.50,
         stroke_size = 1.2,
         text_size = 11,
         set_name_size = 10) +
    coord_fixed() +
    labs(title = plttit,
         caption = capt) +
    theme(text = element_text(size = 20),
          plot.title = element_text(hjust = 0.5, size = rel(1.2), face = "bold", vjust = -1.4),
          plot.caption = element_text(hjust = 0.5, size = 17, vjust = 10),
          legend.position = "none")
ggsave(paste0("figures/",
              str_replace_all(metric, c(" and" = "", " " = "_")),
              str_replace_all(subject, c(" and" = "", " " = "_")),
              str_replace_all(design, c(" and" = "", " " = "_")),
              plt_type, ".png"), bg = "white")

## Treatment and Month 2x 2-way Venn
ctheme <- c("#807d7d", "#920202")                                 # designate fill colors for treatments
ctheme2 <- c("#008080", "#CC5500")                                # designate fill colors for months
ccap <- "#4b4a4a"                                                   # designate caption font color
plt_type <- "venn"
metric <- "Presence "
subject <- "Saprotroph and ECM OTU "
design <- "Treatment and Month "
plttit <- paste0(metric, "of ", subject)            # designate plot title
capt <- paste0("Sample richness (n = ", n_obs, "): Treatment (p = ", p_tmnt_rich, "), Month (p = ",
               p_month_rich, "), Treatment*Month (p = ", p_tmntmonth_rich, " )")
jul_venn <- smpl_rabnd |>
  filter(month == "July") |>
  summarize(.by = c(otu, treatment),
            obs = sum(obs)) |>
  pivot_wider(names_from = treatment, values_from = obs) |>
  mutate(across(where(is.numeric),
                ~ ifelse(.x > 0, TRUE, FALSE))) |>
  ggvenn(fill_color = c("#3f3f3f", "#c90000"),
         fill_alpha = 0.50,
         stroke_size = 1.2,
         text_size = 6,
         set_name_size = 7) +
    labs(title = "July") +
    theme(text = element_text(size = 16),
          plot.title = element_text(hjust = 0.5, size = rel(1.2), face = "bold"),
          legend.position = "none")
jan_venn <- smpl_rabnd |>
  filter(month == "January") |>
  summarize(.by = c(otu, treatment),
            obs = sum(obs)) |>
  pivot_wider(names_from = treatment, values_from = obs) |>
  mutate(across(where(is.numeric),
                ~ ifelse(.x > 0, TRUE, FALSE))) |>
  ggvenn(fill_color = c("#3f3f3f", "#c90000"),
         fill_alpha = 0.50,
         stroke_size = 1.2,
         text_size = 6,
         set_name_size = 7) +
    labs(title = "January") +
    theme(text = element_text(size = 16),
          plot.title = element_text(hjust = 0.5, size = rel(1.2), face = "bold"),
          legend.position = "none")
ggdraw() +
  draw_plot(jan_venn + jul_venn +
  plot_layout(ncol = 2)) +
  draw_label(plttit, x = 0.5, y = 0.98, size = 17, vjust = 1.2, fontface = "bold") +
  draw_label(capt, x = 0.5, y = 0.02, size = 10, hjust = 0.5, vjust = -1.1)
ggsave(paste0("figures/",
              str_replace_all(metric, c(" and" = "", " " = "_")),
              str_replace_all(subject, c(" and" = "", " " = "_")),
              str_replace_all(design, c(" and" = "", " " = "_")),
              plt_type, ".png"), bg = "white")

## 4-way Venn Diagram for Treatment * Month
ctheme <- c("#807d7d", "#920202")                                 # designate fill colors for treatments
ctheme2 <- c("#008080", "#CC5500")                                # designate fill colors for months
ccap <- "#4b4a4a"                                                   # designate caption font color
plt_type <- "venn2"
metric <- "Presence "
subject <- "Saprotroph and ECM OTU "
design <- "Treatment and Month "
plttit <- paste0(metric, "of ", subject, "\n")            # designate plot title
capt <- paste0("\nSample richness (n = ", n_obs, "): Treatment (p = ", p_tmnt_rich, "), Month (p = ",
               p_month_rich, "), Treatment*Month (p = ", p_tmntmonth_rich, " )")
smpl_rabnd |>
  summarize(.by = c(otu, tmntmonth),
            obs = sum(obs)) |>
  pivot_wider(names_from = tmntmonth, values_from = obs) |>
    mutate(across(where(is.numeric),
                  ~ ifelse(.x > 0, TRUE, FALSE))) |>
  ggvenn(fill_color = c("#920202", "#423100", "#d4983d", "#4ebb1b"),
         fill_alpha = 0.50,
         stroke_size = 1.2,
         text_size = 6,
         set_name_size = 7) +
    theme_void() +
    coord_fixed() +
    labs(title = plttit,
        caption = capt) +
    theme(text = element_text(size = 20),
          plot.title = element_text(hjust = 0.5, size = rel(1.2), face = "bold", vjust = -1.4),
          plot.caption = element_text(hjust = 0.5, size = rel(0.7), vjust = 10),
          legend.position = "none")
ggsave(paste0("figures/",
              str_replace_all(metric, c(" and" = "", " " = "_")),
              str_replace_all(subject, c(" and" = "", " " = "_")),
              str_replace_all(design, c(" and" = "", " " = "_")),
              plt_type, ".png"), bg = "white")


#----------------------------------------------------------------------------------------------------------------------#
#-------------------- DOES SHANNON, SIMPSON, INV SIMP DIVERSITY DIFFER B/T TREATMENTS, MONTHS? ------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Test for difference in Shannon diversity across treatment and time (continuous: gaussian)
fit_shan <- glmmTMB(smpl.shan ~ treatment * month + (1 | site),
                     family = gaussian,
                     data = smpl_div)

## Check residuals
residuals <- simulateResiduals(fit_shan, nSim = 1000)
plot(residuals)
testUniformity(residuals) 
testDispersion(residuals)
testQuantiles(residuals)

## Check significance
summary <- summary(fit_shan)
summary  # fail to reject null hypothesis
n_obs <- summary(fit_shan)$nobs
p_tmnt_shan <- round(summary$coefficients$cond["treatmentRxF + Wildfire", "Pr(>|z|)"], digits = 2)
p_month_shan <- round(summary$coefficients$cond["monthJuly", "Pr(>|z|)"], digits = 2)
p_tmntmonth_shan <- round(summary$coefficients$cond["treatmentRxF + Wildfire:monthJuly", "Pr(>|z|)"], digits = 2)

## Get estimated marginal means adjusted for pairwise comparisons
emm_shan <- emmeans(fit_shan, ~ treatment * month)
pairs(emm_shan, adjust = "tukey")                                               # adjusted p-vals
emm_shan_resp <- emmeans(fit_shan, ~ treatment * month, type = "response")      # back transform
summary(emm_shan_resp)                                                          # means and conf intervals

## Get significance group lettering from emmeans
grp_shan <- cld(emm_shan, alpha = 0.05, Letters = letters)

## Visualize Shannon per treatment and month
ctheme <- c("#807d7d", "#920202")                                 # designate fill colors for treatments
ctheme2 <- c("#008080", "#CC5500")                                # designate fill colors for months
ccap <- "#4b4a4a"                                                   # designate caption font color
plt_type <- "brplt"
metric <- "Mean Shannon Diversity "
subject <- "Saprotroph and ECM OTU "
design <- ""
plttit <- paste0(metric, "of ", subject, " \n")            # designate plot title
ytit <- paste0(metric, "(± SE) \n")
capt <- paste0("\nMean sample Shannon diversity (n = ", n_obs, "): Treatment (p = ", p_tmnt_shan, "), Month (p = ",
               p_month_shan, "), Treatment*Month (p = ", p_tmntmonth_shan, " )",
               "\nBars sharing the same letter are not significantly different ",
               "(Tukey-adjusted pairwise comparisons from emmeans; α = 0.05).")
smpl_div |>                                       # start with per-sample OTU table
  summarize(.by = c(treatment, month),                     # group per site level
            n = n(),
            mean = mean(smpl.shan),
            se = sd(smpl.shan, na.rm = TRUE) / sqrt(n)) |>   # calculate standard error
  left_join(grp_shan[, c("treatment", "month", ".group")], # join sig diff group letters
            by = c("treatment", "month")) |>
  ggplot(aes(x = month, y = mean, fill = treatment)) +
  geom_col(width = 0.7, position = position_dodge(width = 0.7), alpha = 7.5) +
  geom_errorbar(aes(ymin = mean - se,                                # add error bars
                    ymax = mean + se),
                width = 0.2,
                position = position_dodge(width = 0.7)) +
  geom_text(aes(label = .group),                                     # add sig diff group letters
            position = position_dodge(width = 0.7),
            vjust = -0.5,                                            # sig diff letter y-position
            hjust = -1.5,                                            # sig diff letter x-position
            size = 4) +                                              # sig diff letter size
  scale_fill_manual(values = ctheme) +                               # bar fill colors
  labs(title = paste0(plttit),                                       # plot title
       subtitle = NULL,                                              # plot subtitle
       x = NULL,                                                     # x-axis label
       y = paste0(ytit),                                             # y-axis label
       caption = capt,                                               # caption
       #tag = "Figure X \n",                                         # tag label
       fill = NULL) +                                                # legend title
  theme(text = element_text(size = 14),                              # Overall text size
        plot.title.position = "plot",                                # align title to plot
        plot.title = element_text(hjust = 0.5,                       # title justification
                                  size = rel(1.2),                   # title font size
                                  face = "bold"),                    # title font
        axis.title.x = element_text(face = "bold",                   # x-axis font face
                                    size = rel(1)),                  # x-axis font size
        axis.title.y = element_text(face = "bold",                   # y-axis font face
                                    size = rel(1)),                  # y-axis font size
        plot.caption.position = "plot",                              # align caption to plot
        plot.caption = element_text(hjust = 0,                   # caption justification (markdown for HTML)
                                        size = rel(0.6),             # caption font size
                                        color = ccap),               # caption font color
        legend.title = element_text(face = "bold",                   # legend face
                                    size = rel(1)),                  # legend font size
        strip.background = element_rect(fill = ctheme[1],            # strip background color
                                        colour = "white"),           # strip border color
        strip.text = element_text(face = "bold",                     # strip font face
                                  size = rel(0.8),                   # strip font size
                                  colour = "white"))                 # strip font color
ggsave(paste0("figures/",
              str_replace_all(metric, c(" and" = "", " " = "_")),
              str_replace_all(subject, c(" and" = "", " " = "_")),
              str_replace_all(design, c(" and" = "", " " = "_")),
              plt_type, ".png"))

## Test for difference in Simpson diversity across treatment and time (bounded: beta)
fit_simp <- glmmTMB(smpl.simp ~ treatment * month + (1 | site), # Uniformity poor (p = 0.037)
                    beta_family(link = "logit"),
                    data = smpl_div)
fit_simp2 <- glmmTMB(smpl.simp ~ treatment * month + (1 | site), # Error
                    beta_family(link = "log"),
                    data = smpl_div)

## Check residuals
residuals <- simulateResiduals(fit_simp, nSim = 1000)
plot(residuals)
testUniformity(residuals) # assumption weak (p = 0.037)
testDispersion(residuals)
testQuantiles(residuals)

## Check significance
fit_simp <- fit_simp1     # assign better model
summary <- summary(fit_simp)
summary  # fail to reject null hypothesis
n_obs <- summary(fit_simp)$nobs
p_tmnt_simp <- round(summary$coefficients$cond["treatmentRxF + Wildfire", "Pr(>|z|)"], digits = 2)
p_month_simp <- round(summary$coefficients$cond["monthJuly", "Pr(>|z|)"], digits = 2)
p_tmntmonth_simp <- round(summary$coefficients$cond["treatmentRxF + Wildfire:monthJuly", "Pr(>|z|)"], digits = 2)

## Get estimated marginal means adjusted for pairwise comparisons
emm_simp <- emmeans(fit_simp, ~ treatment * month)
pairs(emm_simp, adjust = "tukey")                                               # adjusted p-vals
emm_simp_resp <- emmeans(fit_simp, ~ treatment * month, type = "response")      # back transform
summary(emm_simp_resp)                                                          # means and conf intervals

## Get significance group lettering from emmeans
grp_simp <- cld(emm_simp, alpha = 0.05, Letters = letters)

## Visualize Simpson per treatment and month
ctheme <- c("#807d7d", "#920202")                                 # designate fill colors for treatments
ctheme2 <- c("#008080", "#CC5500")                                # designate fill colors for months
ccap <- "#4b4a4a"                                                   # designate caption font color
plt_type <- "brplt"
metric <- "Mean Simpson Diversity "
subject <- "Saprotroph and ECM OTU "
design <- ""
plttit <- paste0(metric, "of ", subject, " \n")            # designate plot title
ytit <- paste0(metric, "(± SE) \n")
capt <- paste0("\nMean sample Simpson diversity (n = ", n_obs, "): Treatment (p = ", p_tmnt_simp, "), Month (p = ",
               p_month_simp, "), Treatment*Month (p = ", p_tmntmonth_simp, " )",
               "\nBars sharing the same letter are not significantly different ",
               "(Tukey-adjusted pairwise comparisons from emmeans; α = 0.05).")
smpl_div |>                                                        # start w/ diversity table
  summarize(.by = c(treatment, month),
            n = n(),                                              # count number of "samples" involved in calculations
            mean = mean(smpl.simp, na.rm = TRUE),                  # sum across sites
            se = sd(smpl.simp, na.rm = TRUE) / sqrt(n)) |>             # calculate standard error for error bars
  left_join(grp_simp[, c("treatment", "month", ".group")],         # join sig diff group letters
            by = c("treatment", "month")) |>
  ggplot(aes(x = month, y = mean, fill = treatment)) +
  geom_col(width = 0.7, position = position_dodge(width = 0.7)) +
  geom_errorbar(aes(ymin = mean - se,
                    ymax = mean + se),
                width = 0.2,
                position = position_dodge(width = 0.7)) +
  geom_text(aes(label = .group),                                     # add sig diff group letters
            position = position_dodge(width = 0.7),
            vjust = -0.5,
            hjust = -1.5,
            size = 4) +
  scale_fill_manual(values = ctheme) +                                # bar fill colors
  labs(title = paste0(plttit),                                       # plot title
       subtitle = NULL,                                              # plot subtitle
       x = NULL,                                                     # x-axis label
       y = paste0(ytit),                                             # y-axis label
       caption = capt,
       #tag = "Figure X \n",                                         # tag label
       fill = NULL) +                                                # legend title
  theme(text = element_text(size = 14),                              # Overall text size
        plot.title.position = "plot",                                # align title to plot
        plot.title = element_text(hjust = 0.5,                       # title justification
                                  size = rel(1.2),                   # title font size
                                  face = "bold"),                    # title font
        axis.title.x = element_text(face = "bold",                   # x-axis font face
                                    size = rel(1)),                  # x-axis font size
        axis.title.y = element_text(face = "bold",                   # y-axis font face
                                    size = rel(1)),                  # y-axis font size
        plot.caption.position = "plot",                              # align caption to plot
        plot.caption = element_text(hjust = 0,                   # caption justification (markdown for HTML)
                                        size = rel(0.6),             # caption font size
                                        color = ccap),               # caption font color
        legend.title = element_text(face = "bold",                   # legend face
                                    size = rel(1)),                  # legend font size
        strip.background = element_rect(fill = ctheme[1],            # strip background color
                                        colour = "white"),           # strip border color
        strip.text = element_text(face = "bold",                     # strip font face
                                  size = rel(0.8),                   # strip font size
                                  colour = "white"))                 # strip font color
ggsave(paste0("figures/",
              str_replace_all(metric, c(" and" = "", " " = "_")),
              str_replace_all(subject, c(" and" = "", " " = "_")),
              str_replace_all(design, c(" and" = "", " " = "_")),
              plt_type, ".png"))

## Test for difference in Shannon diversity across treatment and time (continuous: gaussian)
fit_insimp <- glmmTMB(smpl.insimp ~ treatment * month + (1 | site), # outliers significant
                     family = gaussian,
                     data = smpl_div)

## Check residuals
residuals <- simulateResiduals(fit_insimp, nSim = 1000)
plot(residuals)
testUniformity(residuals) 
testDispersion(residuals)
testQuantiles(residuals)

## Log transform Shannon diversity and re-test
smpl_div <- smpl_div |>
  mutate(log.insimp = log(smpl.insimp))
fit_insimp <- glmmTMB(log.insimp ~ treatment * month + (1 | site),
                     family = gaussian,
                     data = smpl_div)

## Re-check residuals
residuals <- simulateResiduals(fit_insimp, nSim = 1000)
plot(residuals)
testUniformity(residuals) 
testDispersion(residuals)
testQuantiles(residuals)

## Check significance
summary <- summary(fit_insimp)
summary  # fail to reject null hypothesis
n_obs <- summary(fit_insimp)$nobs
p_tmnt_insimp <- round(summary$coefficients$cond["treatmentRxF + Wildfire", "Pr(>|z|)"], digits = 2)
p_month_insimp <- round(summary$coefficients$cond["monthJuly", "Pr(>|z|)"], digits = 2)
p_tmntmonth_insimp <- round(summary$coefficients$cond["treatmentRxF + Wildfire:monthJuly", "Pr(>|z|)"], digits = 2)

## Get estimated marginal means adjusted for pairwise comparisons
emm_insimp <- emmeans(fit_insimp, ~ treatment * month)
pairs(emm_insimp, adjust = "tukey")                                               # adjusted p-vals
emm_insimp_resp <- emmeans(fit_insimp, ~ treatment * month, type = "response")    # back transform
summary(emm_insimp_resp)                                                          # means and conf intervals

## Get significance group lettering from emmeans
grp_insimp <- cld(emm_insimp, alpha = 0.05, Letters = letters)

## Visualize 1/Simpson per treatment and month
ctheme <- c("#807d7d", "#920202")                                 # designate fill colors for treatments
ctheme2 <- c("#008080", "#CC5500")                                # designate fill colors for months
ccap <- "#4b4a4a"                                                   # designate caption font color
plt_type <- "brplt"
metric <- "Mean Inverse Simpson Diversity "
subject <- "Saprotroph and ECM OTU "
design <- ""
plttit <- paste0(metric, "of ", subject, " \n")            # designate plot title
ytit <- paste0(metric, "(± SE) \n")
capt <- paste0("\nMean sample Inverse Simpson diversity (n = ", n_obs, "): Treatment (p = ", p_tmnt_insimp, "), Month (p = ",
               p_month_insimp, "), Treatment*Month (p = ", p_tmntmonth_insimp, " )",
               "\nBars sharing the same letter are not significantly different ",
               "(Tukey-adjusted pairwise comparisons from emmeans; α = 0.05).")
smpl_div |>                                                # start w/ diversity table
  summarize(.by = c(treatment, month),
            n = n(),                                      # count number of "samples" involved in calculations
            mean = mean(smpl.insimp, na.rm = TRUE),           # average across sites
            se   = sd(smpl.insimp, na.rm = TRUE) / sqrt(n)) |>   # calculate standard error
  left_join(grp_insimp[, c("treatment", "month", ".group")], # join sig diff group letters
            by = c("treatment", "month")) |>
  ggplot(aes(x = month, y = mean, fill = treatment)) +
  geom_col(width = 0.7, position = position_dodge(width = 0.7)) +
  geom_errorbar(aes(ymin = mean - se,                                # add error bars
                    ymax = mean + se),
                width = 0.2,
                position = position_dodge(width = 0.7)) +
  geom_text(aes(label = .group),                                     # add sig diff group letters
            position = position_dodge(width = 0.7),
            vjust = -0.5,                                            # sig diff letter y-position
            hjust = -1.5,                                            # sig diff letter x-position
            size = 4) +                                              # sig diff letter size
  scale_fill_manual(values = ctheme) +                                 # bar fill colors
  labs(title = paste0(plttit),                                       # plot title
       subtitle = NULL,                                              # plot subtitle
       x = NULL,                                                     # x-axis label
       y = paste0(ytit),                                             # y-axis label
       caption = capt,                                               # caption
       #tag = "Figure X \n",                                         # tag label
       fill = NULL) +                                                # legend title
  theme(text = element_text(size = 14),                              # Overall text size
        plot.title.position = "plot",                                # align title to plot
        plot.title = element_text(hjust = 0.5,                       # title justification
                                  size = rel(1.2),                   # title font size
                                  face = "bold"),                    # title font
        axis.title.x = element_text(face = "bold",                   # x-axis font face
                                    size = rel(1)),                  # x-axis font size
        axis.title.y = element_text(face = "bold",                   # y-axis font face
                                    size = rel(1)),                  # y-axis font size
        plot.caption.position = "plot",                              # align caption to plot
        plot.caption = element_text(hjust = 0,                   # caption justification (markdown for HTML)
                                        size = rel(0.6),             # caption font size
                                        color = ccap),               # caption font color
        legend.title = element_text(face = "bold",                   # legend face
                                    size = rel(1)),                  # legend font size
        strip.background = element_rect(fill = ctheme[1],            # strip background color
                                        colour = "white"),           # strip border color
        strip.text = element_text(face = "bold",                     # strip font face
                                  size = rel(0.8),                   # strip font size
                                  colour = "white"))                 # strip font color
ggsave(paste0("figures/",
              str_replace_all(metric, c(" and" = "", " " = "_")),
              str_replace_all(subject, c(" and" = "", " " = "_")),
              str_replace_all(design, c(" and" = "", " " = "_")),
              plt_type, ".png"))


#----------------------------------------------------------------------------------------------------------------------#
#----------------------------------------------- RELATIVE ABUNDANCE NMDS ----------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#
# https://github.com/vegandevs/vegan/discussions/807
# use e.g., ALDEx2, ANCOM for rel abund (compositional)
# 12 sites, 122 samples, 1197 otu, ~146,034 rows of otu per sample
#study design:
# 2 treatment levels (RxF, NoRxF)
# 6 sites per treatment
# 2 months sampled at (Jan, July)
# varying number of samples within each site (8:12)
# treatment varies at site level, treatment effect between sites
# varying number of samples are subsamples of site
# permutations should shuffle sites between treatments

## Format relative abundance matrix
rabnd_mat <- smpl_rabnd |>
  summarize(.by = c(site, otu, month), mean.rabnd = mean(smpl.rabnd)) |>
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  select(sample, otu, mean.rabnd) |> 
  pivot_wider(names_from = "otu", values_from = "mean.rabnd") |> 
  arrange(sample) |>
  column_to_rownames("sample")
rabnd_mat[1:20, 1:3] # peek at matrix
n_obs <- dim(rabnd_mat)

rabnd_meta <- smpl_rabnd |>   # save metadata seperately
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>
  select(sample, site, treatment, pair, month, tmntmonth) |>
  distinct() |> 
  arrange(sample)

## Generate Bray-Curtis Dissimilarity matrix
bray <- vegdist(rabnd_mat, method = "bray")

## Test rel abundance between treatment, month, treatment:month, PAIRED design
perm_pt <- how(blocks = rabnd_meta$pair,                                # constrain the shuffling within its pair
              plots = Plots(strata = rabnd_meta$site, type = "free"),   # swap sites between treatment
              within = Within(type = "none"),                           # disable shuffling within site
              maxperm = 1e6-1)                                          # increase resolution of p-value
set.seed(03312022)
test_pt <- adonis2(bray ~ treatment,
                   data = rabnd_meta,
                   permutations = perm_pt)                              # 63 permutations
p_apt <- test_pt$"Pr(>F)"[1]                                            # fail to reject null hypothesis

perm_pm <- how(plots = Plots(strata = rabnd_meta$site, type = "none"),  # constrain shuffling within site
              within = Within(type = "free"),                           # permute/shuffle month within site
              maxperm = 1e6-1)                                          # increase resolution of p-value
set.seed(03312022)
test_pm <- adonis2(bray ~ month,
                   data = rabnd_meta,
                   permutations = perm_pm)                              # 4095 permutations
p_apm <- test_pm$"Pr(>F)"[1]                                            # fail to reject null hypothesis

perm_ptm <- how(blocks = rabnd_meta$pair,                               # constrain shuffling within pairs
               plots = Plots(strata = rabnd_meta$site, type = "free"),  # swap sites between treatments
               within = Within(type = "free"),                          # shuffle months within sites
               maxperm = 1e6-1)                                          # increase resolution
set.seed(03312022)
test_ptm <- adonis2(bray ~ treatment * month,
                    data = rabnd_meta,
                    permutations = perm_ptm, by = "term")               # 199 permutations
p_aptm <- test_ptm$"Pr(>F)"[1:3]                                        # fail to reject null hypothesis

## Test rel abundance between treatment, month, treatment:month, indepdendent design
perm_t <- how(plots = Plots(strata = rabnd_meta$site, type = "free"),   # swap sites between treatment
              within = Within(type = "none"),                           # disable shuffling within site
              maxperm = 1e6-1)                                          # increase resolution of p-value
set.seed(03312022)
test_t <- adonis2(bray ~ treatment,
                  data = rabnd_meta,
                  permutations = perm_t)                                # 199 permutations
p_at <- test_t$"Pr(>F)"[1]                                              # fail to reject null hypothesis

perm_m <- how(blocks = rabnd_meta$site,                                 # shuffles Jan/Jul within each site
              maxperm = 1e6-1)                                          # increase resolution of p-value
set.seed(03312022)
test_m <- adonis2(bray ~ month,
                  data = rabnd_meta,
                  permutations = perm_m)                                # 4095 permutations
p_am <- test_m$"Pr(>F)"[1]                                              # fail to reject null hypothesis

perm_tm <- how(plots = Plots(strata = rabnd_meta$site, type = "free"),  # swap sites between treatments
               within = Within(type = "free"),                          # shuffle months within sites
               maxperm = 1e6-1)                                          # increase resolution
set.seed(03312022)
test_tm <- adonis2(bray ~ treatment * month,
                   data = rabnd_meta,
                   permutations = perm_tm, by = "term")                 # 199 permutations
p_atm <- test_tm$"Pr(>F)"[1:3]                                          # fail to reject null hypothesis

## Test dispersion of rel abundance between treatment
set.seed(03312022)
test <- betadisper(bray, rabnd_meta$treatment) |>
  permutest(pairwise = TRUE)
test$pairwise$observed                                                  # fail to reject null hypothesis

## Get NMDS scores and add metadata
nmdsb <- metaMDS(bray, k = 2, try = 20, trymax = 100)
stressb <- nmdsb$stress
nmds_pos <- scores(nmdsb) |>              # use scores from NMDS section above
  as_tibble(rownames = "sample") |>       # convert to tibble df
  sample_lookup(sampleid = "sample")  |>  # use function defined in NMDS section
  select(-subsite)

## Get the correlation value for rabnd of OTU and NMDS x-coordinate
nmds_cor_x <- smpl_rabnd |>                                                 # use rabnd table
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  inner_join(nmds_pos, by = "sample") |>                                    # join table w/ nmds scores
  nest(data = -otu) |>                                                      # nest data by OTU
  mutate(valid = map_lgl(data, ~ {                                          # check each OTU has enough valid data
           d <- drop_na(.x, smpl.rabnd, NMDS1)                              # remove rows with missing data
           nrow(d) >= 3 && sd(d$smpl.rabnd) > 0 && sd(d$NMDS1) > 0          # remove OTU w/ zero variance or <3 obs
         }),
         cor_x = map2(data, valid, ~ if (.y) {
           d <- drop_na(.x, smpl.rabnd, NMDS1)                              # extract filtered data (remove NAs)
           ct <- cor.test(d$smpl.rabnd, d$NMDS1,
                          method = "spearman",
                          exact = FALSE,
                          perm = 99999)                                     # compute spearmen correlation for x vals
             tibble(estimate = ct$estimate,
                    p.value = ct$p.value)                                   # convert to tibble w/ full p precision
         } else {
           tibble(estimate = NA_real_, p.value = NA_real_)                  # return NA for OTU instead of causing error
         })) |>
  unnest(cor_x) |>                                                          # unnest OTU
  select(otu, estimate, p.value)

## Get the correlation value for smpl.rabnd of OTU and NMDS y-coordinate
nmds_cor_y <- smpl_rabnd |>                                                 # use rabnd table
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  inner_join(nmds_pos, by = "sample") |>                                    # join table w/ nmds scores
  nest(data = -otu) |>                                                      # nest data by OTU
  mutate(valid = map_lgl(data, ~ {                                          # check each OTU has enough valid data
           d <- drop_na(.x, smpl.rabnd, NMDS1)                              # remove rows with missing data
           nrow(d) >= 3 && sd(d$smpl.rabnd) > 0 && sd(d$NMDS1) > 0          # remove OTU w/ zero variance or <3 obs
         }),
         cor_y = map2(data, valid, ~ if (.y) {
           d <- drop_na(.x, smpl.rabnd, NMDS1)                              # extract filtered data (remove NAs)
           ct <- cor.test(d$smpl.rabnd, d$NMDS1,
                          method = "spearman",
                          exact = FALSE,
                          perm = 99999)                                     # compute spearmen correlation for x vals
             tibble(estimate = ct$estimate,
                    p.value = ct$p.value)                                   # convert to tibble w/ full p precision
         } else {
           tibble(estimate = NA_real_, p.value = NA_real_)                  # return NA for OTU instead of causing error
         })) |>
  unnest(cor_y) |>                                                          # unnest OTU
  select(otu, estimate, p.value)

## Join NMDS correlation x and y values
nmds_cors <- inner_join(nmds_cor_x, nmds_cor_y, by = "otu") |>  # add correlation
  left_join(trait_tbl, by = c("otu")) |>
  mutate(abs_r = pmax(abs(estimate.x), abs(estimate.y))) |>     # add significance column
  filter(p.value.x < 0.05 | p.value.y < 0.05) |>                # filter for high significance
  arrange(desc(abs_r)) |>                                       # arrange by correlation
  slice_head(n = 5)                                             # top 5 most correlated OTUs

## Plot NDMS ordination colored by treatment and month with OTU correlation vectors
ctheme <- c("#807d7d", "#920202")                                 # designate fill colors for treatments
ccap <- "#4b4a4a"                                                   # designate caption font color
plt_type <- "ordntn"
metric <- "NMDS "
subject <- "Saprotroph and ECM Community Composition "
design <- "BrayCurtis"
plttit <- paste0(metric, "of ", subject)            # designate plot title
subtit <- paste0("Bray-Curtis Distance on Relative Abundance\nStress = ", round(stressb, 3))
capt <- paste0("\nMean site relative abundance (n = ", n_obs, "): Treatment (p = ", p_atm[1], "), Month (p = ",
               p_atm[2], "), Treatment*Month (p = ", p_atm[3], " )", "\nVectors show highest Spearman correlations",
               "between OTU abundance and NMDS axes (|r| > 0.75, p < 0.05).")
meta_nmdsb <- scores(nmdsb) |>   # by tmntmonth
  as_tibble(rownames = "samples") |>
  sample_lookup(sampleid = "samples")
centroid <- meta_nmdsb |>
  summarize(.by = c(treatment, month, tmntmonth),
            NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))
ggplot() +
  stat_ellipse(data = meta_nmdsb,         # add ellipses around treatment-month groups
               aes(x = NMDS1, y = NMDS2,
                   color = tmntmonth),
               level = 0.95,
               linewidth = 0.3,
               alpha = 0.7,
               show.legend = FALSE) +     # remove ellipses from legend
  geom_segment(data = nmds_cors,          # add OTU vectors
               aes(x = 0, y = 0,
                   xend = estimate.x,
                   yend = estimate.y),
               arrow = arrow(length = unit(0.15, "cm")),
               color = "#000000",
               linewidth = 0.6,
               linetype = 6,
               alpha = 0.45,
               inherit.aes = FALSE,       # make indepdendent of previous aesthetics
               show.legend = FALSE) +     # remove vectors from legend
  geom_point(data = meta_nmdsb,           # add sample points
             aes(x = NMDS1, y = NMDS2,
                 color = tmntmonth,
                 shape = treatment),
             size = 3,
             alpha = 0.9) +
  scale_shape_manual(values = c(16, 17),  # make circle and triangle
                     labels = c("NoRxF", "RxF")) +
  geom_point(data = centroid,             # add centroid
             aes(x = NMDS1, y = NMDS2,
                 fill = tmntmonth),
             size = 5,
             shape = 21,                  # make shape w/ outline
             color = "black",
             show.legend = FALSE) +       # remove centroid from legend
  geom_text_repel(data = nmds_cors,       # add OTU labels
                  aes(x = estimate.x,
                      y = estimate.y,
                      label = genus),
                  size = 3,
                  color = "#333333",
                  inherit.aes = FALSE,
                  hjust = 0.5,
                  vjust = 0.8
                  ) +
  labs(title = plttit,
       subtitle = subtit,
       x = paste0("NMDS1"#, " (", round(nmdsb$stress * 100, 1), "% stress)"
                 ),
       y = paste0("NMDS2"),
       color = "Treatment × Month",
       shape = "Treatment",
       caption = capt) +
  scale_color_manual(values = c("#363636", "#a3a3a3", "#920202", "#ff9797"),
                     labels = c("NoRxF Jan", "RxF Jan", "NoRxF Jul", "RxF Jul")) +
  scale_fill_manual(values = c("#363636", "#a3a3a3", "#920202", "#ff9797")) +
  theme_minimal(base_size = 12, base_family = "") +
  theme(text = element_text(size = 12),                               # overall text size
        plot.title = element_text(size = rel(1.2),
                                  face = "bold",
                                  hjust = 0.5),
        plot.subtitle = element_text(size = rel(0.8),
                                     hjust = 0.5,
                                     color = "#555555"),
        plot.caption = element_text(size = rel(0.7),
                                    hjust = 0,
                                    color = "#555555",
                                    margin = margin(t = 10)),
        plot.caption.position = "plot",
        axis.title = element_text(face = "bold",
                                  size = rel(1)),
        axis.text = element_text(size = rel(0.8)),
        axis.ticks = element_line(color = "#cccccc"),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = rel(0.8),
                                    face = "bold"),
        legend.text = element_text(size = rel(0.7)),
        legend.key.size = unit(0.5, "cm")) +
  coord_cartesian(xlim = c(-1.25, 1.25),
                  ylim = c(-1.1, 1.1))
ggsave(paste0("figures/",
              str_replace_all(metric, c(" and" = "", " " = "_")),
              str_replace_all(subject, c(" and" = "", " " = "_")),
              str_replace_all(design, c(" and" = "", " " = "_")),
              plt_type, ".png"))


#----------------------------------------------------------------------------------------------------------------------#
#----------------------------------------------- PRESENCE/ABSENCE NMDS ------------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Format abundance matrix
abnd_mat <- smpl_rabnd |>
  summarize(.by = c(site, otu, month), obs = sum(obs)) |>
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  select(sample, otu, obs) |> 
  pivot_wider(names_from = "otu", values_from = "obs") |> 
  arrange(sample) |>
  column_to_rownames("sample")
abnd_mat[1:20, 1:3] # peek at matrix
n_obs <- dim(abnd_mat)

abnd_meta <- smpl_rabnd |>   # save metadata seperately
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>
  select(sample, site, treatment, pair, month, tmntmonth) |>
  distinct() |> 
  arrange(sample)

## Repeat on Jaccard distance matrix
jacc <- vegdist(abnd_mat, method = "jaccard", binary = TRUE, na.rm = TRUE)  # jacc distance matrix

## Test rel abundance PAIRED between treatment, month, treatment:month
perm_pt <- how(blocks = abnd_meta$pair,                                # constrain the shuffling within its pair
              plots = Plots(strata = abnd_meta$site, type = "free"),   # swap sites between treatment
              within = Within(type = "none"),                           # disable shuffling within site
              maxperm = 1e6-1)                                          # increase resolution of p-value
set.seed(03312022)
test_pt <- adonis2(jacc ~ treatment,
                   data = abnd_meta,
                   permutations = perm_pt)                              # 63 permutations
p_apt <- test_pt$"Pr(>F)"[1]                                            # fail to reject null hypothesis

perm_pm <- how(plots = Plots(strata = abnd_meta$site, type = "none"),  # constrain shuffling within site
              within = Within(type = "free"),                           # permute/shuffle month within site
              maxperm = 1e6-1)                                          # increase resolution of p-value
set.seed(03312022)
test_pm <- adonis2(jacc ~ month,
                   data = abnd_meta,
                   permutations = perm_pm)                              # 4095 permutations
p_apm <- test_pm$"Pr(>F)"[1]                                            # fail to reject null hypothesis

perm_ptm <- how(blocks = abnd_meta$pair,                               # constrain shuffling within pairs
               plots = Plots(strata = abnd_meta$site, type = "free"),  # swap sites between treatments
               within = Within(type = "free"),                          # shuffle months within sites
               maxperm = 1e6-1)                                          # increase resolution
set.seed(03312022)
test_ptm <- adonis2(jacc ~ treatment * month,
                    data = abnd_meta,
                    permutations = perm_ptm, by = "term")               # 199 permutations
p_aptm <- test_ptm$"Pr(>F)"[1:3]                                        # fail to reject null hypothesis

## Test dispersion of rel abundance between treatment
set.seed(03312022)
test <- betadisper(jacc, abnd_meta$treatment) |>
  permutest(pairwise = TRUE)
test$pairwise$observed                                                  # fail to reject null hypothesis

## Get NMDS scores and add metadata
set.seed(03312022)
nmdsj <- metaMDS(jacc, k = 2, try = 10000, trymax = 10000)
stressj <- nmdsj$stress # too high

## Format abundance matrix from conservativly filtered rarefied data
lifestyles <- unique(trait_tbl$primary_lifestyle)[c(1, 3, 7:9, 11:19)]  # list undesirable lifestyles
site_abnd_filt <- read.delim("Data/feat_freq_rarefied_Rfilt.tsv", sep = "\t", check.names = FALSE) |>
  as.data.frame() |>
  sample_lookup("sample") |>                                    # add metadata
  left_join(trait_tbl, by = c("otu")) |>                                # join taxonomy using otu and sample
  filter(!primary_lifestyle %in% lifestyles) |>
  summarize(.by = c(otu, site, month, pair, treatment, tmntmonth), obs = sum(obs))
glimpse(site_abnd_filt)

abnd_mat_filt <- site_abnd_filt |>
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  select(sample, otu, obs) |> 
  pivot_wider(names_from = "otu", values_from = "obs") |> 
  arrange(sample) |>
  column_to_rownames("sample")
abnd_mat_filt[1:20, 1:3] # peek at matrix
n_obs <- dim(abnd_mat_filt)

abnd_meta_filt <- site_abnd_filt |>   # save metadata seperately
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>
  select(sample, site, treatment, pair, month, tmntmonth) |>
  distinct() |> 
  arrange(sample)

## Repeat on Jaccard distance matrix
jacc <- vegdist(abnd_mat_filt, method = "jaccard", binary = TRUE, na.rm = TRUE)  # jacc distance matrix

## Test rel abundance PAIRED between treatment, month, treatment:month
perm_pt <- how(blocks = abnd_meta_filt$pair,                                # constrain the shuffling within its pair
              plots = Plots(strata = abnd_meta_filt$site, type = "free"),   # swap sites between treatment
              within = Within(type = "none"),                           # disable shuffling within site
              maxperm = 1e6-1)                                          # increase resolution of p-value
set.seed(03312022)
test_pt <- adonis2(jacc ~ treatment,
                   data = abnd_meta_filt,
                   permutations = perm_pt)                              # 63 permutations
p_apt <- test_pt$"Pr(>F)"[1]                                            # fail to reject null hypothesis

perm_pm <- how(plots = Plots(strata = abnd_meta_filt$site, type = "none"),  # constrain shuffling within site
              within = Within(type = "free"),                           # permute/shuffle month within site
              maxperm = 1e6-1)                                          # increase resolution of p-value
set.seed(03312022)
test_pm <- adonis2(jacc ~ month,
                   data = abnd_meta_filt,
                   permutations = perm_pm)                              # 4095 permutations
p_apm <- test_pm$"Pr(>F)"[1]                                            # fail to reject null hypothesis

perm_ptm <- how(blocks = abnd_meta_filt$pair,                               # constrain shuffling within pairs
               plots = Plots(strata = abnd_meta_filt$site, type = "free"),  # swap sites between treatments
               within = Within(type = "free"),                          # shuffle months within sites
               maxperm = 1e6-1)                                          # increase resolution
set.seed(03312022)
test_ptm <- adonis2(jacc ~ treatment * month,
                    data = abnd_meta_filt,
                    permutations = perm_ptm, by = "term")               # 199 permutations
p_aptm <- test_ptm$"Pr(>F)"[1:3]                                        # fail to reject null hypothesis

## Test dispersion of rel abundance between treatment
set.seed(03312022)
test <- betadisper(jacc, abnd_meta_filt$tmntmonth) |>
  permutest(pairwise = TRUE)
test$pairwise$observed                                                  # fail to reject null hypothesis

## Get NMDS scores and add metadata
set.seed(03312022)
nmdsj <- metaMDS(jacc, k = 2, try = 10000, trymax = 10000)
stressj <- nmdsj$stress
nmds_pos <- scores(nmdsj) |>              # use scores from NMDS section above
  as_tibble(rownames = "sample") |>       # convert to tibble df
  sample_lookup(sampleid = "sample")  |>  # use function defined in NMDS section
  select(-subsite)

## Get the correlation value for abnd of OTU and NMDS x-coordinate
nmds_cor_x <- site_abnd_filt |>                                                  # use abnd table
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  inner_join(nmds_pos, by = "sample") |>                                    # join table w/ nmds scores
  nest(data = -otu) |>                                                      # nest data by OTU
  mutate(valid = map_lgl(data, ~ {                                          # check each OTU has enough valid data
           d <- drop_na(.x, obs, NMDS1)                               # remove rows with missing data
           nrow(d) >= 3 && sd(d$obs) > 0 && sd(d$NMDS1) > 0           # remove OTU w/ zero variance or <3 obs
         }),
         cor_x = map2(data, valid, ~ if (.y) {
           d <- drop_na(.x, obs, NMDS1)                               # extract filtered data (remove NAs)
           ct <- cor.test(d$obs, d$NMDS1,
                          method = "spearman",
                          exact = FALSE,
                          perm = 99999)                                     # compute spearmen correlation for x vals
             tibble(estimate = ct$estimate,
                    p.value = ct$p.value)                                   # convert to tibble w/ full p precision
         } else {
           tibble(estimate = NA_real_, p.value = NA_real_)                  # return NA for OTU instead of causing error
         })) |>
  unnest(cor_x) |>                                                          # unnest OTU
  select(otu, estimate, p.value)

## Get the correlation value for abnd of OTU and NMDS y-coordinate
nmds_cor_y <- site_abnd_filt |>                                                  # use abnd table
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  inner_join(nmds_pos, by = "sample") |>                                    # join table w/ nmds scores
  nest(data = -otu) |>                                                      # nest data by OTU
  mutate(valid = map_lgl(data, ~ {                                          # check each OTU has enough valid data
           d <- drop_na(.x, obs, NMDS2)                               # remove rows with missing data
           nrow(d) >= 3 && sd(d$obs) > 0 && sd(d$NMDS2) > 0           # remove OTU w/ zero variance or <3 obs
         }),
         cor_y = map2(data, valid, ~ if (.y) {
           d <- drop_na(.x, obs, NMDS2)                               # extract filtered data (remove NAs)
           ct <- cor.test(d$obs, d$NMDS2,
                          method = "spearman",
                          exact = FALSE,
                          perm = 99999)                                     # compute spearmen correlation for x vals
             tibble(estimate = ct$estimate,
                    p.value = ct$p.value)                                   # convert to tibble w/ full p precision
         } else {
           tibble(estimate = NA_real_, p.value = NA_real_)                  # return NA for OTU instead of causing error
         })) |>
  unnest(cor_y) |>                                                          # unnest OTU
  select(otu, estimate, p.value)

## Join NMDS correlation x and y values
nmdsj_cors <- inner_join(nmds_cor_x, nmds_cor_y, by = "otu") |>  # 1,197 OTU
  left_join(trait_tbl, by = c("otu")) |>
  mutate(abs_r = pmax(abs(estimate.x), abs(estimate.y))) |>     # add significance column
  filter(p.value.x < 0.05 | p.value.y < 0.05) |>                # filter for high significance
  arrange(desc(abs_r)) |>                                       # arrange by correlation
  slice_head(n = 5)                                             # top 5 most correlated OTUs

## Plot NDMS ordination colored by treatment and month with OTU correlation vectors
ctheme <- c("#807d7d", "#920202")                                 # designate fill colors for treatments
ccap <- "#4b4a4a"                                                   # designate caption font color
plt_type <- "ordntn"
metric <- "NMDS "
subject <- "Saprotroph and ECM Fungal Community Composition "
design <- "Jaccard "
plttit <- paste0(metric, "of ", subject)                       # designate plot title
subtit <- paste0("Jaccard Distance on Binary Abundance\nStress = ", round(stressj, 3))
capt <- paste0("\nPrescence/Absence Abundance (n = ", n_obs, "): Treatment (p = ", p_aptm[1], "), Month (p = ",
               p_aptm[2], "), Treatment*Month (p = ", p_aptm[3], " )", "\nVectors show highest Spearman correlations",
               "between OTU abundance and NMDS axes (|r| > 0.75, p < 0.05).")
meta_nmdsj <- scores(nmdsj) |>
  as_tibble(rownames = "samples") |>
  sample_lookup(sampleid = "samples")
centroid <- meta_nmdsj |>
  summarize(.by = c(treatment, month, tmntmonth),
            NMDS1 = mean(NMDS1), NMDS2 = mean(NMDS2))
ggplot() +
  stat_ellipse(data = meta_nmdsj,         # add ellipses around treatment-month groups
               aes(x = NMDS1, y = NMDS2,
                   color = tmntmonth),
               level = 0.95,
               linewidth = 0.3,
               alpha = 0.7,
               show.legend = FALSE) +     # remove ellipses from legend
  geom_segment(data = nmdsj_cors,          # add OTU vectors
               aes(x = 0, y = 0,
                   xend = estimate.x,
                   yend = estimate.y),
               arrow = arrow(length = unit(0.15, "cm")),
               color = "#000000",
               linewidth = 0.6,
               linetype = 6,
               alpha = 0.45,
               inherit.aes = FALSE,       # make indepdendent of previous aesthetics
               show.legend = FALSE) +     # remove vectors from legend
  geom_point(data = meta_nmdsj,           # add sample points
             aes(x = NMDS1, y = NMDS2,
                 color = tmntmonth,
                 shape = treatment),
             size = 3,
             alpha = 0.9) +
  scale_shape_manual(values = c(16, 17),  # make circle and triangle
                     labels = c("NoRxF", "RxF")) +
  geom_point(data = centroid,             # add centroid
             aes(x = NMDS1, y = NMDS2,
                 fill = tmntmonth),
             size = 5,
             shape = 21,                  # make shape w/ outline
             color = "black",
             show.legend = FALSE) +       # remove centroid from legend
  geom_text_repel(data = nmdsj_cors,       # add OTU labels
                  aes(x = estimate.x,
                      y = estimate.y,
                      label = genus),
                  size = 3,
                  color = "#333333",
                  inherit.aes = FALSE,
                 # hjust = 1.5,
                  vjust = -1.4
                  ) +
  labs(title = plttit,
       subtitle = subtit,
       x = paste0("NMDS1"
                 ),
       y = paste0("NMDS2"),
       color = "Treatment × Month",
       shape = "Treatment",
       caption = capt) +
  scale_color_manual(values = c("#363636", "#a3a3a3", "#920202", "#ff9797"),
                     labels = c("NoRxF Jan", "RxF Jan", "NoRxF Jul", "RxF Jul")) +
  scale_fill_manual(values = c("#363636", "#a3a3a3", "#920202", "#ff9797")) +
  theme_minimal(base_size = 12, base_family = "") +
  theme(text = element_text(size = 12),                               # overall text size
        plot.title = element_text(size = rel(1.2),
                                  face = "bold",
                                  hjust = 0.5),
        plot.subtitle = element_text(size = rel(0.8),
                                     hjust = 0.5,
                                     color = "#555555"),
        plot.caption = element_text(size = rel(0.7),
                                    hjust = 0,
                                    color = "#555555",
                                    margin = margin(t = 10)),
        plot.caption.position = "plot",
        axis.title = element_text(face = "bold",
                                  size = rel(1)),
        axis.text = element_text(size = rel(0.8)),
        axis.ticks = element_line(color = "#cccccc"),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = rel(0.8),
                                    face = "bold"),
        legend.text = element_text(size = rel(0.7)),
        legend.key.size = unit(0.5, "cm")) +
  coord_cartesian(xlim = c(-1.25, 1.3),
                  ylim = c(-1.3, 1.3))
ggsave(paste0("figures/",
              str_replace_all(metric, c(" and" = "", " " = "_")),
              str_replace_all(subject, c(" and" = "", " " = "_")),
              str_replace_all(design, c(" and" = "", " " = "_")),
              plt_type, ".png"))
