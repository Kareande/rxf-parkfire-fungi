# KAT ANDERSON OTU ANALYSIS WITH R
# Last updated 2026:

#----------------------------------------------------------------------------------------------------------------------#
#------------------------------------------------- PREPPING WORKSPACE -------------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Install/load packages
#install.packages("tidyverse")
#install.packages("vegan")
#install.packages("UpSetR")
#install.packages("emmeans")
#install.packages("multcomp")
#install.packages("ggvenn")
#install.packages("patchwork")
#install.packages("cowplot")
#install.packages("glmmTMB")
#install.packages("DHARMa")
#install.packages("ggrepel")
#install.packages("indicspecies")
#devtools::install_github("r-lib/conflicted")
library(vegan)          # microbio diversity
library(UpSetR)         # overlap graph
library(emmeans)        # generating sig group labels
library(multcomp)       # compact lettering
library(ggvenn)         # venn diagram
library(patchwork)      # combine plots (for gg)
library(cowplot)        # combine plots (also non gg)
library(glmmTMB)        # mixed models
library(DHARMa)         # checking glmm residuals
library(ggrepel)        # label text overlap
library(indicspecies)   # indicator species analysis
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
               month = factor(str_replace_all(str_extract(df[[sampleid]], "(\\d+)$"),           # all digits from end of string
                                       c("1" = "January", "7" = "July"))),                # format months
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

## Load in data
trait_tbl <- read.delim("Data/taxa_traits_otus.tsv", sep = "\t", check.names = FALSE) |>
  as.data.frame() |>
  rename(otu = "feature-id") |>
  rename_with(~ str_replace_all(.x, "_template", "")) |>
  select(-confidence, -c(15:33))
head(trait_tbl)
names(trait_tbl)

## Load in rarefied data
rar_tbl <- read.delim("Data/feat_freq_rarefied.tsv", sep = "\t", check.names = FALSE, skip = 1) |>
  as.data.frame() |>
  rename_with(~ paste0("sample_", .x, recycle0 = TRUE)) |>            # rename columns to not begin w/ integer
  rename(otu = "sample_#OTU ID") |>                                   # rename OTU column to OTU
  pivot_longer(-otu, values_to = "obs", names_to = "sample") |>       # make tidy with one row per OTU-Sample
  select(sample, otu, obs)                                            # re-order desired columns
rar_tbl
length(unique(rar_tbl$otu)) # 1197 OTU, rarefied

#----------------------------------------------------------------------------------------------------------------------#
#------------------------------------------------- COMPOSITE DATASET --------------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Collapse by functional group
func_tbl <- rar_tbl |>
  left_join(trait_tbl, by = "otu") |>
  filter(fungal_traits_genus != "") |>
  select(-fungal_traits_genus) |>
  summarize(.by = c(sample, primary_lifestyle), obs = sum(obs))
func_tbl
unique(func_tbl$primary_lifestyle)

## Make function div index tbl (w/ rabnd and diversity indexes)
smpl_func_div <- func_tbl |>                                     # tbl w/ obs per function within each smpl
  mutate(.by = c(sample),                                       # calc per whole smpl
         smpl.abnd = sum(obs),                                  # total obs per smpl
         smpl.rich = specnumber(obs),                           # no of unique function per smpl
         smpl.shan = diversity(obs, index = "shannon"),         # Shannon diversity per smpl
         smpl.simp = diversity(obs, index = "simpson"),         # Simpson diversity per smpl
         smpl.insimp = diversity(obs, index = "invsimpson")) |> # 1/Simpson per smpl
  mutate(smpl.rabnd = (obs / smpl.abnd) * 100) |>               # rel abnd (%) of each function within each smpl
  sample_lookup("sample") |>                                    # add metadata
  select(sample, primary_lifestyle, obs, smpl.abnd, smpl.rabnd, smpl.rich,
         smpl.shan, smpl.simp, smpl.insimp, subsite,
         site, pair, treatment, month, tmntmonth) |>            # re-order desired columns
  arrange(primary_lifestyle)                                                  # order dataset by function
glimpse(smpl_func_div)

## Make per function within each site tbl (rel abund)
site_rabnd_tbl <- smpl_func_div |>                 # start with per-sample function table
  summarize(.by = c(primary_lifestyle, site, pair, treatment,   # calc per function per smp
                    month, tmntmonth),            
            obs = sum(obs),                       # obs per function per site
            mn.smpl.rabnd = mean(smpl.rabnd)) |>  # mean rel abnd (%) of each function within each site (over sample)
  mutate(.by = c(site, pair, treatment,           # calc per whole site
                 month, tmntmonth),
         site.abnd = sum(obs)) |>                 # total obs per site
  mutate(site.rabnd = (obs / site.abnd) * 100) |> # rel abnd (%) of each function within each site
  select(site, primary_lifestyle, obs, site.abnd, site.rabnd,
         mn.smpl.rabnd, pair, treatment, month,
         tmntmonth) |>                            # re-order desired columns
  arrange(primary_lifestyle)                                    # order dataset by function
glimpse(site_rabnd_tbl)

## Make per site table (H diversity indexes)
div_tbl <- smpl_func_div |>                                          # start with per-sample function table
  mutate(.by = c(primary_lifestyle, site, pair, treatment,                        # calc per function per smp
                    month, tmntmonth),            
            obs = sum(obs)) |>                                      # obs per function per site     
  summarize(.by = c(site, pair, treatment,                          # calc per function per smp
                    month, tmntmonth),
            site.abnd = sum(obs),                                   # total obs per site
            site.rich = specnumber(obs),                            # no of unique function per site
            mn.smpl.rich = mean(smpl.rich),
            site.shan = diversity(obs, index = "shannon"),          # Shannon diversity for each site
            site.simp = diversity(obs, index = "simpson"),          # Simpson diversity for each site
            site.insimp = diversity(obs, index = "invsimpson")) |>  # 1/Simpson diversity for each site
  select(site, site.abnd, site.rich, mn.smpl.rich, site.shan,
         site.simp, site.insimp, pair, treatment, month,
         tmntmonth) |>                                              # re-order desired columns
  arrange(pair)                                                     # order dataset by function
glimpse(div_tbl)


#----------------------------------------------------------------------------------------------------------------------#
#------------------------------------------ VISUALIZE FUNGAL OTU PROPORTIONS ------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Total number of functional groups
length(unique(site_rabnd_tbl$primary_lifestyle)) # 16 unique fungal OTU
length(site_rabnd_tbl$primary_lifestyle) # 384 total fungal OTU obs

## View unique OTUs per pair
metric <- "Unique Functional Pair"
plt_type <- "upset"

png(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, ".png"),
    width = 1500, height = 1000)

site_rabnd_tbl |>
  filter(obs > 0) |>
  arrange(pair) |>
  summarize(.by = c(pair, primary_lifestyle),
            present = n()) |>
  filter(present > 0) |>
  select(pair, primary_lifestyle) |>
  distinct() |>
  with(split(primary_lifestyle, pair)) |>
  fromList() |>
  upset(nintersects = NA,
        sets = unique(site_rabnd_tbl$pair),
        sets.x.label = "Number of Unique Functional Pairs",
        text.scale = c(1.4,                   # main title text scaling
                       1.4,                   # subtitle text scaling
                       1.4,                   # axis label text scaling
                       1.4,                   # tick label text scaling
                       1.4,                   # set label size (pairs)
                       1.4))                  # intersection label size
dev.off()

## View unique Functional Groups per tmntmonth
metric <- "Unique Functional TreatmentMonth"
plt_type <- "upset"

png(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, ".png"),
    width = 1400, height = 1000)

site_rabnd_tbl |>
  filter(obs > 0) |>
  arrange(tmntmonth) |>
  summarize(.by = c(tmntmonth, primary_lifestyle),
            present = n()) |>
  filter(present > 0) |>
  select(tmntmonth, primary_lifestyle) |>
  distinct() |>
  with(split(primary_lifestyle, tmntmonth)) |>
  fromList() |>
  upset(nintersects = NA,
        sets = unique(site_rabnd_tbl$tmntmonth),
        mainbar.y.max = 300,
        sets.x.label = "Functional Groups per Treatment / Sampling Time",
        text.scale = c(1.4,                   # main title text scaling
                       1.4,                   # subtitle text scaling
                       1.4,                   # axis label text scaling
                       1.4,                   # tick label text scaling
                       1.4,                   # set label size (tmntmonth)
                       1.4))                  # intersection label size
dev.off()

## What are those groups?
a <- site_rabnd_tbl |>
  filter(month == "January", treatment == "RxF + Wildfire", obs > 0) |>
  distinct(primary_lifestyle)
a # missing moss symbiont
b <- site_rabnd_tbl |>
  filter(month == "January", treatment == "Wildfire Only", obs >0) |>
  distinct(primary_lifestyle)
b # missing lichen parasite
a==b
b==a
c <- site_rabnd_tbl |>
  filter(month == "July", treatment == "RxF + Wildfire", obs > 0) |>
  distinct(primary_lifestyle)
c # same as b and d, missing lichen parasite from a
d <- site_rabnd_tbl |>
  filter(month == "July", treatment == "Wildfire Only", obs > 0) |>
  distinct(primary_lifestyle)
c==d
d==c
c==a
c==b
d==a
d==b
#----------------------------------------------------------------------------------------------------------------------#
#--------------------------------- DOES OTU RICHNESS DIFFER B/T TREATMENTS, MONTHS? -----------------------------------#
#----------------------------------------------------------------------------------------------------------------------#
## Tests: aggregate sum, paired vs unpaired
# - site.rich     treatment + month
# - site.rich     treatment + month + pairs

## Test TOTAL site richness UNpaired (treatment between sites and month, and interaction within sites)
fit1 <- aov(site.rich ~ treatment * month + Error(site), data = div_tbl)
summary(fit1) # null accepted: 0.692, 0.909, 0.128
p_tmnt1 <- round(summary(fit1)[["Error: site"]][[1]][ , "Pr(>F)"][1], digits = 2)
p_month1 <- round(summary(fit1)[["Error: Within"]][[1]][ , "Pr(>F)"][1], digits = 2)
p_tmntmonth1 <- round(summary(fit1)[["Error: Within"]][[1]][ , "Pr(>F)"][2], digits = 2)

cld_df1 <- emmeans(fit1, ~ treatment | month) |>              # generate letters for sig diff groups
  cld(adjust = "holm", Letters = letters)

## Graph residuals vs fitted & Q-Q Plot
resid1 <- data.frame(fitted = fitted(fit1$`Within`),
                     residuals = residuals(fit1$`Within`))

ggplot(resid1, aes(x = fitted, y = residuals)) +
  geom_point() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "Fitted Values", y = "Residuals", title = "Residuals vs Fitted") +
  theme_minimal()

ggplot(resid1, aes(sample = residuals)) +
  stat_qq() +
  stat_qq_line() +
  labs(title = "Q-Q Plot", x = "Theoretical Quantiles", y = "Sample Quantiles") +
  theme_minimal()

## Visualize TOTAL site richness per treatment and month, UNpaired
ctheme <- c("#807d7d", "#920202")                                 # designate fill colors for treatments
ctheme2 <- c("#008080", "#CC5500")                                # designate fill colors for months
ccap <- "#4b4a4a"                                                   # designate caption font color
metric <- "Functional Richness"
plttit <- paste(metric, "Across Treatments and Months \n")            # designate plot title
ytit <- paste(metric, "(± SE) \n")
capt <- paste0("\n Treatment (p=", p_tmnt1, "), Month (p=", p_month1, "), Treatment*Month (p=", p_tmntmonth1,
               ")\nLetters above bars indicate significant differences between groups ",
               "(Holm-adjusted pairwise comparisons from emmeans).")
plt_type <- "brplt"

div_tbl |>                                                    # start with per-sample OTU table
  summarize(.by = c(treatment, month),             # group by treatment, month
            n = n(),                                          # count number of "samples" involved in calculations
            mean = mean(site.rich),                                # no of unique OTU per site
            se   = sd(site.rich, na.rm = TRUE) / sqrt(n)) |>       # standard error (not paired so can combine site)
  left_join(cld_df1[, c("treatment", "month", ".group")],     # join sig diff group letters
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
ggsave(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, ".png"))

## 2-way Venn Diagram for Treatment
metric <- "Functional Group Presence"
desgn <- "Treatment"
plttit <- paste0(metric, " Across ", desgn, "s")
capt <- paste0("Treatment (p=", p_tmnt1, ")")
plt_type <- "venn"

site_rabnd_tbl |>
  summarize(.by = c(primary_lifestyle, treatment),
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
ggsave(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, "_", desgn, ".png"),
       bg = "white")

## 2-way Venn Diagram for Month
metric <- "Functional Group Presence"
desgn <- "Month"
plttit <- paste0(metric, " Across ", desgn, "s")
capt <- paste0("Month (p=", p_month1, ")")
plt_type <- "venn"

site_rabnd_tbl |>
  summarize(.by = c(primary_lifestyle, month),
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
ggsave(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, "_", desgn, ".png"),
       bg = "white")

## Treatment and Month 2x 2-way Venn
metric <- "Functional Group Presence"
desgn <- "Treatment and Time Point"
plttit <- paste0(metric, " Across ", desgn, "s")
capt <- paste0("Treatment (p=", p_tmnt1, "), ", "Month (p=", p_month1, "), ", "Treatment*Month (p=", p_tmntmonth1, ")")
plt_type <- "venn2"

jul_venn <- site_rabnd_tbl |>
  filter(month == "July") |>
  select(-month) |>
  summarize(.by = c(primary_lifestyle, treatment),
            obs = sum(obs)) |>
  pivot_wider(names_from = treatment, values_from = obs) |>
  mutate(across(where(is.numeric),
                ~ ifelse(.x > 0, TRUE, FALSE))) |>
  select(-primary_lifestyle) |>
  as.data.frame() |>
  ggvenn(fill_color = c("#3f3f3f", "#c90000"),
         fill_alpha = 0.50,
         stroke_size = 1.2,
         text_size = 6,
         set_name_size = 7) +
    labs(title = "July") +
    theme(text = element_text(size = 16),
          plot.title = element_text(hjust = 0.5, size = rel(1.2), face = "bold"),
          legend.position = "none")
jan_venn <- site_rabnd_tbl |>
  filter(month == "January") |>
  summarize(.by = c(primary_lifestyle, treatment),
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
ggsave(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, "_", str_replace_all(desgn, " ", "_"), ".png"),
       width = 12, height = 6, units = "in", dpi = 300, bg = "white")

## 4-way Venn Diagram for Treatment * Month
metric <- "Functional Group Presence"
desgn <- "Treatment and Time Point"
plttit <- paste0(metric, " Across ", desgn, "s")
capt <- paste0("Treatment*Month (p=", p_tmntmonth1, ")")
plt_type <- "venn"

site_rabnd_tbl |>
  summarize(.by = c(primary_lifestyle, tmntmonth),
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
ggsave(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, "_", str_replace_all(desgn, " ", "_"), ".png"),
       bg = "white")

## Test TOTAL site richness PAIRED (treatment between sites and month, and interaction within pairs)
fit2 <- aov(site.rich ~ treatment * month + Error(pair), data = div_tbl)
summary(fit2) # null accepted: 0.594, 0.938, 0.277
p_tmnt2 <- round(summary(fit2)[["Error: Within"]][[1]][ , "Pr(>F)"][1], digits = 2)
p_month2 <- round(summary(fit2)[["Error: Within"]][[1]][ , "Pr(>F)"][2], digits = 2)
p_tmntmonth2 <- round(summary(fit2)[["Error: Within"]][[1]][ , "Pr(>F)"][3], digits = 2)

cld_df2 <- emmeans(fit2, ~ treatment | month, random = ~ pair) |> # generate letters for sig diff groups
  cld(adjust = "holm", Letters = letters)

## GLMM better for overdispersion
fit2b <- glmmTMB(site.rich ~ treatment * month + (1 | pair),
                    family = nbinom2, data = div_tbl)
summary(fit2b) #null accepted (0.275, 0.187, 0.124), dispersion >1 so NB appropriate

## Graph residuals & QQ plot
sim_res <- simulateResiduals(fit2b)
plot(sim_res)

## Visualize site richness per treatment and month, PAIRED
ctheme <- c("#807d7d", "#920202")                                 # designate fill colors for treatments
ctheme2 <- c("#008080", "#CC5500")                                # designate fill colors for months
ccap <- "#4b4a4a"                                                 # designate caption font color
metric <- "Functional Richness"
xtit <- "\n Site Pair"                                             # designate x-title
plttit <- paste(metric, "Across Treatments and Months \n")         # designate plot title
ytit <- paste(metric, "\n")
capt <- paste0("\nTreatment (p=", p_tmnt2, "), Month (p=", p_month2, "), Treatment*Month (p=", p_tmntmonth2,
               ")\nLetters above bars indicate significant differences between groups ",
               "(Holm-adjusted pairwise comparisons from emmeans).")
desgn <- "paired"
plt_type <- "brplt"

div_tbl |>                                       # start with per-sample OTU table
  summarize(.by = c(pair, treatment, month),
            n = n(),
            count = mean(site.rich)) |>     # standard error
  left_join(cld_df2[, c("treatment", "month", ".group")],   # join sig diff group letters
            by = c("treatment", "month")) |>
  ggplot(aes(x = pair, y = count, fill = treatment)) +
  geom_col(width = 0.7, position = position_dodge(width = 0.7), alpha = 0.8) +
  geom_text(aes(label = .group),                            # add sig diff group letters
            position = position_dodge(width = 0.7),
            vjust = -1,
            hjust = 0,
            size = 4) +
  facet_grid(. ~ month)  +
  scale_fill_manual(values = ctheme) +                      # bar fill colors
  labs(title = paste0(plttit),                              # plot title
       subtitle = NULL,                                     # plot subtitle
       x = paste0(xtit),                                    # x-axis label
       y = paste0(ytit),                                    # y-axis label
       caption = capt,
       #tag = "Figure X \n",                                # tag label
       fill = NULL) +                                       # legend title
  theme(text = element_text(size = 14),                     # Overall text size
        plot.title.position = "plot",                       # align title to plot
        plot.title = element_text(hjust = 0.5,              # title justification
                                  size = rel(1.2),          # title font size
                                  face = "bold"),           # title font
        axis.title.x = element_text(face = "bold",          # x-axis font face
                                    size = rel(1)),         # x-axis font size
        axis.title.y = element_text(face = "bold",          # y-axis font face
                                    size = rel(1)),         # y-axis font size
        plot.caption.position = "plot",                     # align caption to plot
        plot.caption = element_text(hjust = 0,              # caption justification (markdown for HTML)
                                        size = rel(0.65),   # caption font size
                                        color = ccap),      # caption font color
        legend.title = element_text(face = "bold",          # legend face
                                    size = rel(1)),         # legend font size
        strip.background = element_rect(fill = ctheme[1],   # strip background color
                                        colour = "white"),  # strip border color
        strip.text = element_text(face = "bold",            # strip font face
                                  size = rel(0.8),          # strip font size
                                  colour = "white"))        # strip font color
ggsave(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, "_", desgn, ".png"))

#----------------------------------------------------------------------------------------------------------------------#
#-------------------- DOES SHANNON, SIMPSON, INV SIMP DIVERSITY DIFFER B/T TREATMENTS, MONTHS? ------------------------#
#----------------------------------------------------------------------------------------------------------------------#
## Tests: site vals, paired vs unpaired
# - Shannon       treatment + month         se from mean(site rich)
# - Simpson       treatment + month         se from mean(site rich)
# - 1/Simpson     treatment + month         se from mean(site rich)

## Test Shannon UNpaired (treatment between sites and month, and interaction within sites)
fit3 <- aov(site.shan ~ treatment * month + Error(site), data = div_tbl)
summary(fit3) # null accepted: 0.588, 0.684, 0.536
p_tmnt3 <- round(summary(fit3)[["Error: site"]][[1]][ , "Pr(>F)"][1], digits = 2)
p_month3 <- round(summary(fit3)[["Error: Within"]][[1]][ , "Pr(>F)"][1], digits = 2)
p_tmntmonth3 <- round(summary(fit3)[["Error: Within"]][[1]][ , "Pr(>F)"][2], digits = 2)

cld_df3 <- emmeans(fit3, ~ treatment | month, random = ~ pair) |> # generate letters for sig diff groups
  cld(adjust = "holm", Letters = letters)

## Graph residuals vs fitted & Q-Q Plot
resid3 <- data.frame(fitted = fitted(fit3$`Within`),
                     residuals = residuals(fit3$`Within`))

ggplot(resid3, aes(x = fitted, y = residuals)) +
  geom_point() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "Fitted Values", y = "Residuals", title = "Residuals vs Fitted") +
  theme_minimal()

ggplot(resid3, aes(sample = residuals)) +
  stat_qq() +
  stat_qq_line() +
  labs(title = "Q-Q Plot",
       x = "Theoretical Quantiles",
       y = "Sample Quantiles") +
  theme_minimal()

## Graph site Shannon diversity per treatment and month, UNpaired
ctheme <- c("#807d7d", "#920202")                         # designate fill colors for treatments
ccap <- "#4b4a4a"                                         # designate caption font color
metric <- "Functional Shannon Diversity"
plttit <- paste(metric, "Across Treatments and Months \n")
ytit <- paste(metric, "(± SE) \n")
capt <- paste0("\nTreatment (p=", p_tmnt3, "), Month (p=", p_month3, "), Treatment*Month (p=", p_tmntmonth3,
               ")\nLetters above bars indicate significant differences between groups ",
               "(Holm-adjusted pairwise comparisons from emmeans).")
plt_type <- "brplt"
desgn <- ""

div_tbl |>                                       # start with per-sample OTU table
  summarize(.by = c(treatment, month),                     # group per site level
            n = n(),
            mean = mean(site.shan),
            se = sd(site.shan, na.rm = TRUE) / sqrt(n)) |>   # calculate standard error
  left_join(cld_df3[, c("treatment", "month", ".group")], # join sig diff group letters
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
ggsave(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, "_", desgn, ".png"))

## Test Shannon PAIRED
fit4 <- aov(site.shan ~ treatment * month + Error(pair), data = div_tbl)
summary(fit4) # null rejected: 0.566, 0.709, 0.570
p_tmnt4 <- round(summary(fit4)[["Error: Within"]][[1]][ , "Pr(>F)"][1], digits = 2)
p_month4 <- round(summary(fit4)[["Error: Within"]][[1]][ , "Pr(>F)"][2], digits = 2)
p_tmntmonth4 <- round(summary(fit4)[["Error: Within"]][[1]][ , "Pr(>F)"][3], digits = 2)

cld_df4 <- emmeans(fit4, ~ treatment | month, random = ~ pair) |> # generate letters for sig diff groups
  cld(adjust = "holm", Letters = letters)

## Graph residuals vs fitted & Q-Q Plot
resid4 <- data.frame(fitted = fitted(fit4$`Within`),
                     residuals = residuals(fit4$`Within`))
ggplot(resid1, aes(x = fitted, y = residuals)) +
  geom_point() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "Fitted Values", y = "Residuals", title = "Residuals vs Fitted") +
  theme_minimal()
ggplot(resid1, aes(sample = residuals)) +
  stat_qq() +
  stat_qq_line() +
  labs(title = "Q-Q Plot", x = "Theoretical Quantiles", y = "Sample Quantiles") +
  theme_minimal()

## glmm better for overdispersion
fit4b <- glmmTMB(site.rich ~ treatment * month + (1 | site),
                    family = nbinom2, data = div_tbl)
summary(fit4b) #null accepted (0.275, 0.187, 0.124), dispersion >1 so NB appropriate

## Graph residuals & QQ plot
sim_res <- simulateResiduals(fit4b)
plot(sim_res)

## Visualize mean Shannon per paired site across timepoints
ctheme <- c("#807d7d", "#920202")                                 # designate fill colors for treatments
ctheme2 <- c("#008080", "#CC5500")                                # designate fill colors for months
ccap <- "#4b4a4a"                                                   # designate caption font color
metric <- "Functional Shannon Diversity"
xtit <- "\n Site Pair"                                                # designate x-title
plttit <- paste(metric, "Across Treatments and Months \n")            # designate plot title
ytit <- paste(metric, "\n")
capt <- paste0("Treatment (p=", p_tmnt4, "), Month (p=", p_month4, "), Treatment*Month (p=", p_tmntmonth4, ")")
desgn <- "paired"
plt_type <- "brplt"

div_tbl |>                                       # start with per-sample OTU table
  summarize(.by = c(pair, treatment, month),
            n = n(),
            count = mean(site.shan)) |>     # standard error
  left_join(cld_df2[, c("treatment", "month", ".group")],   # join sig diff group letters
            by = c("treatment", "month")) |>
  ggplot(aes(x = pair, y = count, fill = treatment)) +
  geom_col(width = 0.7, position = position_dodge(width = 0.7), alpha = 0.8) +
  geom_text(aes(label = .group),                            # add sig diff group letters
            position = position_dodge(width = 0.7),
            vjust = -1,
            hjust = 0,
            size = 4) +
  facet_grid(. ~ month)  +
  scale_fill_manual(values = ctheme) +                      # bar fill colors
  labs(title = paste0(plttit),                              # plot title
       subtitle = NULL,                                     # plot subtitle
       x = paste0(xtit),                                    # x-axis label
       y = paste0(ytit),                                    # y-axis label
       caption = capt,
       #tag = "Figure X \n",                                # tag label
       fill = NULL) +                                       # legend title
  theme(text = element_text(size = 14),                     # Overall text size
        plot.title.position = "plot",                       # align title to plot
        plot.title = element_text(hjust = 0.5,              # title justification
                                  size = rel(1.2),          # title font size
                                  face = "bold"),           # title font
        axis.title.x = element_text(face = "bold",          # x-axis font face
                                    size = rel(1)),         # x-axis font size
        axis.title.y = element_text(face = "bold",          # y-axis font face
                                    size = rel(1)),         # y-axis font size
        plot.caption.position = "plot",                     # align caption to plot
        plot.caption = element_text(hjust = 0,              # caption justification (markdown for HTML)
                                        size = rel(0.65),   # caption font size
                                        color = ccap),      # caption font color
        legend.title = element_text(face = "bold",          # legend face
                                    size = rel(1)),         # legend font size
        strip.background = element_rect(fill = ctheme[1],   # strip background color
                                        colour = "white"),  # strip border color
        strip.text = element_text(face = "bold",            # strip font face
                                  size = rel(0.8),          # strip font size
                                  colour = "white"))        # strip font color
ggsave(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, "_", desgn, ".png"))

## Test Simpson UNnpaired (treatment between sites and month, and interaction within sites)
fit5 <- aov(site.simp ~ treatment * month + Error(site), data = div_tbl)
summary(fit5) # null accepted: 0.587, 0.466, 0.934
p_tmnt5 <- round(summary(fit5)[["Error: site"]][[1]][ , "Pr(>F)"][1], digits = 2)
p_month5 <- round(summary(fit5)[["Error: Within"]][[1]][ , "Pr(>F)"][1], digits = 2)
p_tmntmonth5 <- round(summary(fit5)[["Error: Within"]][[1]][ , "Pr(>F)"][2], digits = 2)

cld_df5 <- emmeans(fit5, ~ treatment | month) |>                  # generate letters for sig diff groups
  cld(adjust = "holm", Letters = letters)

## Graph residuals & QQ Plot
resid5 <- data.frame(fitted = fitted(fit5$`Within`),
                     residuals = residuals(fit5$`Within`))
ggplot(resid5, aes(x = fitted, y = residuals)) +
  geom_point() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "Fitted Values", y = "Residuals", title = "Residuals vs Fitted") +
  theme_minimal()
ggplot(resid5, aes(sample = residuals)) +
  stat_qq() +
  stat_qq_line() +
  labs(title = "Q-Q Plot", x = "Theoretical Quantiles", y = "Sample Quantiles") +
  theme_minimal()

## Visualize Simpson per treatment and month, UNpaired
ctheme <- c("#807d7d", "#920202")                                 # designate fill colors for treatments
ctheme2 <- c("#008080", "#CC5500")                                # designate fill colors for months
ccap <- "#4b4a4a"                                                   # designate caption font color
metric <- "Functional Simpson Diversity"
plttit <- paste(metric, "Across Treatments and Months \n")            # designate plot title
ytit <- paste(metric, "(± SE) \n")
capt <- paste0("\nTreatment (p=", p_tmnt5, "), Month (p=", p_month5, "), Treatment*Month (p=", p_tmntmonth5,
               ")\nLetters above bars indicate significant differences between groups ",
               "(Holm-adjusted pairwise comparisons from emmeans).")
plt_type <- "brplt"

div_tbl |>                                                        # start w/ diversity table
  summarize(.by = c(treatment, month),
            n = n(),                                              # count number of "samples" involved in calculations
            mean = mean(site.simp, na.rm = TRUE),                  # sum across sites
            se = sd(site.simp, na.rm = TRUE) / sqrt(n)) |>             # calculate standard error for error bars
  left_join(cld_df5[, c("treatment", "month", ".group")],         # join sig diff group letters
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
  theme(text = element_text(size = 18),                              # Overall text size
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
ggsave(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, ".png"))

## Test Simpson PAIRED (treatment between sites and month, and interaction within pairs)
fit6 <- aov(site.simp ~ treatment * month + Error(pair), data = div_tbl)
summary(fit6) # null accepted: 0.562, 0.480, 0.937
p_tmnt6 <- round(summary(fit6)[["Error: Within"]][[1]][ , "Pr(>F)"][1], digits = 2)
p_month6 <- round(summary(fit6)[["Error: Within"]][[1]][ , "Pr(>F)"][2], digits = 2)
p_tmntmonth6 <- round(summary(fit6)[["Error: Within"]][[1]][ , "Pr(>F)"][3], digits = 2)

cld_df6 <- emmeans(fit6, ~ treatment | month, random = ~ pair) |> # generate letters for sig diff groups
  cld(adjust = "holm", Letters = letters)

## Visualize mean Shannon per paired site across timepoints
ctheme <- c("#807d7d", "#920202")                                 # designate fill colors for treatments
ctheme2 <- c("#008080", "#CC5500")                                # designate fill colors for months
ccap <- "#4b4a4a"                                                   # designate caption font color
metric <- "Functional Simpson Diversity"
xtit <- "\n Site Pair"                                                # designate x-title
plttit <- paste(metric, "Across Treatments and Months \n")            # designate plot title
ytit <- paste(metric, "(± SE) \n")
capt <- paste0("\nTreatment (p=", p_tmnt6, "), Month (p=", p_month6, "), Treatment*Month (p=", p_tmntmonth6, ")")
desgn <- "paired"
plt_type <- "brplt"

div_tbl |>                                       # start with per-sample OTU table
  summarize(.by = c(pair, treatment, month),
            n = n(),
            count = mean(site.simp)) |>     # standard error
  left_join(cld_df2[, c("treatment", "month", ".group")],   # join sig diff group letters
            by = c("treatment", "month")) |>
  ggplot(aes(x = pair, y = count, fill = treatment)) +
  geom_col(width = 0.7, position = position_dodge(width = 0.7), alpha = 0.8) +
  geom_text(aes(label = .group),                            # add sig diff group letters
            position = position_dodge(width = 0.7),
            vjust = -1,
            hjust = 0,
            size = 4) +
  facet_grid(. ~ month)  +
  scale_fill_manual(values = ctheme) +                      # bar fill colors
  labs(title = paste0(plttit),                              # plot title
       subtitle = NULL,                                     # plot subtitle
       x = paste0(xtit),                                    # x-axis label
       y = paste0(ytit),                                    # y-axis label
       caption = capt,
       #tag = "Figure X \n",                                # tag label
       fill = NULL) +                                       # legend title
  theme(text = element_text(size = 14),                     # Overall text size
        plot.title.position = "plot",                       # align title to plot
        plot.title = element_text(hjust = 0.5,              # title justification
                                  size = rel(1.2),          # title font size
                                  face = "bold"),           # title font
        axis.title.x = element_text(face = "bold",          # x-axis font face
                                    size = rel(1)),         # x-axis font size
        axis.title.y = element_text(face = "bold",          # y-axis font face
                                    size = rel(1)),         # y-axis font size
        plot.caption.position = "plot",                     # align caption to plot
        plot.caption = element_text(hjust = 0,              # caption justification (markdown for HTML)
                                        size = rel(0.65),   # caption font size
                                        color = ccap),      # caption font color
        legend.title = element_text(face = "bold",          # legend face
                                    size = rel(1)),         # legend font size
        strip.background = element_rect(fill = ctheme[1],   # strip background color
                                        colour = "white"),  # strip border color
        strip.text = element_text(face = "bold",            # strip font face
                                  size = rel(0.8),          # strip font size
                                  colour = "white"))        # strip font color
ggsave(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, "_", desgn, ".png"))

## Test Inv Simpson UNpaired (treatment between sites and month, and interaction within sites)
fit7 <- aov(site.insimp ~ treatment * month + Error(site), data = div_tbl)
summary(fit7) # null accepted, 0.683, 0.925, 0.529
p_tmnt7 <- round(summary(fit7)[["Error: site"]][[1]][ , "Pr(>F)"][1], digits = 2)
p_month7 <- round(summary(fit7)[["Error: Within"]][[1]][ , "Pr(>F)"][1], digits = 2)
p_tmntmonth7 <- round(summary(fit7)[["Error: Within"]][[1]][ , "Pr(>F)"][2], digits = 2)

cld_df7 <- emmeans(fit7, ~ treatment | month) |>          # generate letters for sig diff groups
  cld(adjust = "holm", Letters = letters)

## Graph residuals & QQ Plot
resid7 <- data.frame(fitted = fitted(fit7$`Within`),
                     residuals = residuals(fit7$`Within`))
ggplot(resid7, aes(x = fitted, y = residuals)) +
  geom_point() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "Fitted Values", y = "Residuals", title = "Residuals vs Fitted") +
  theme_minimal()
ggplot(resid7, aes(sample = residuals)) +
  stat_qq() +
  stat_qq_line() +
  labs(title = "Q-Q Plot",
       x = "Theoretical Quantiles",
       y = "Sample Quantiles") +
  theme_minimal()

## Graph mean Inverse Simpson per site
ctheme <- c("#807d7d", "#920202")                      # designate fill colors for treatments
ccap <- "#4b4a4a"                                        # designate caption font color
metric <- "Functional Inverse Simpson Diversity"
plttit <- paste(metric, "Across Treatments and Months \n")
ytit <- paste(metric, "(± SE) \n")
capt <- paste0("\nTreatment (p=", p_tmnt7, "), Month (p=", p_month7, "), Treatment*Month (p=", p_tmntmonth7,
               ")\nLetters above bars indicate significant differences between groups ",
               "(Holm-adjusted pairwise comparisons from emmeans).")
plt_type <- "brplt"

div_tbl |>                                                # start w/ diversity table
  summarize(.by = c(treatment, month),
            n = n(),                                      # count number of "samples" involved in calculations
            mean = mean(site.insimp, na.rm = TRUE),           # average across sites
            se   = sd(site.insimp, na.rm = TRUE) / sqrt(n)) |>   # calculate standard error
  left_join(cld_df5[, c("treatment", "month", ".group")], # join sig diff group letters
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
  theme(text = element_text(size = 18),                              # Overall text size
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
ggsave(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, ".png"))

## Test Simpson PAIRED (treatment between sites and month, and interaction within sites)
fit8 <- aov(site.insimp ~ treatment * month + Error(pair), data = div_tbl)
summary(fit8) # null accepted: 0.646, 0.936, 0.591
p_tmnt8 <- round(summary(fit8)[["Error: Within"]][[1]][ , "Pr(>F)"][1], digits = 2)
p_month8 <- round(summary(fit8)[["Error: Within"]][[1]][ , "Pr(>F)"][2], digits = 2)
p_tmntmonth8 <- round(summary(fit8)[["Error: Within"]][[1]][ , "Pr(>F)"][3], digits = 2)

cld_df8 <- emmeans(fit8, ~ treatment | month, random = ~ pair) |> # generate letters for sig diff groups
  cld(adjust = "holm", Letters = letters)

## Visualize 1/Simpson per paired site across timepoints
ctheme <- c("#807d7d", "#920202")                                 # designate fill colors for treatments
ctheme2 <- c("#008080", "#CC5500")                                # designate fill colors for months
ccap <- "#4b4a4a"                                                   # designate caption font color
metric <- "Functional Inverse Simpson Diversity"
xtit <- "\n Site Pair"                                                # designate x-title
plttit <- paste(metric, "Across Treatments and Months \n")            # designate plot title
ytit <- paste(metric, "(± SE) \n")
capt <- paste0("\nTreatment (p=", p_tmnt8, "), Month (p=", p_month8, "), Treatment*Month (p=", p_tmntmonth8, ")")
desgn <- "paired"
plt_type <- "brplt"

div_tbl |>                                       # start with per-sample OTU table
  summarize(.by = c(pair, treatment, month),
            n = n(),
            count = mean(site.insimp)) |>     # standard error
  left_join(cld_df2[, c("treatment", "month", ".group")],   # join sig diff group letters
            by = c("treatment", "month")) |>
  ggplot(aes(x = pair, y = count, fill = treatment)) +
  geom_col(width = 0.7, position = position_dodge(width = 0.7), alpha = 0.8) +
  geom_text(aes(label = .group),                            # add sig diff group letters
            position = position_dodge(width = 0.7),
            vjust = -1,
            hjust = 0,
            size = 4) +
  facet_grid(. ~ month)  +
  scale_fill_manual(values = ctheme) +                      # bar fill colors
  labs(title = paste0(plttit),                              # plot title
       subtitle = NULL,                                     # plot subtitle
       x = paste0(xtit),                                    # x-axis label
       y = paste0(ytit),                                    # y-axis label
       caption = capt,
       #tag = "Figure X \n",                                # tag label
       fill = NULL) +                                       # legend title
  theme(text = element_text(size = 14),                     # Overall text size
        plot.title.position = "plot",                       # align title to plot
        plot.title = element_text(hjust = 0.5,              # title justification
                                  size = rel(1.2),          # title font size
                                  face = "bold"),           # title font
        axis.title.x = element_text(face = "bold",          # x-axis font face
                                    size = rel(1)),         # x-axis font size
        axis.title.y = element_text(face = "bold",          # y-axis font face
                                    size = rel(1)),         # y-axis font size
        plot.caption.position = "plot",                     # align caption to plot
        plot.caption = element_text(hjust = 0,              # caption justification (markdown for HTML)
                                        size = rel(0.65),   # caption font size
                                        color = ccap),      # caption font color
        legend.title = element_text(face = "bold",          # legend face
                                    size = rel(1)),         # legend font size
        strip.background = element_rect(fill = ctheme[1],   # strip background color
                                        colour = "white"),  # strip border color
        strip.text = element_text(face = "bold",            # strip font face
                                  size = rel(0.8),          # strip font size
                                  colour = "white"))        # strip font color
ggsave(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, "_", desgn, ".png"))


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

## Generate relative abundance Bray Curtis dissimilarity distance matrix
rabnd <- site_rabnd_tbl |>                                                  # use rabnd table
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  select(-obs, -site.abnd, -mn.smpl.rabnd) |>   # remove other metrics
  pivot_wider(names_from = "primary_lifestyle",       # generate matrix table of rel abundance
              values_from = "site.rabnd",
              values_fill = 0)
rabnd_meta <- rabnd |>                  # save metadata seperately
  select(sample, site, treatment, pair, month, tmntmonth)
rabnd_mat <- rabnd |>                   # convert to matrix df (sample x Func)
  select(-site, -treatment, - pair, -month, -tmntmonth) |>
  column_to_rownames("sample") |>
  as.matrix()
rabnd_mat[1:20, 1:2]
bray <- vegdist(rabnd_mat, method = "bray") # bray distance matrix

## Test rel abundance PAIRED between treatment, month, treatment:month
perm_pt <- how(blocks = rabnd_meta$pair,                                  # constrain the shuffling within its pair
              plots = Plots(strata = rabnd_meta$site, type = "free"),    # swap sites between treatment
              within = Within(type = "none"),                     # disable shuffling within site
              maxperm = 1e4-1)                                    # increase resolution of p-value
set.seed(03312022)
test_pt <- adonis2(bray ~ treatment, data = rabnd_meta, permutations = perm_pt)  # tests difference in treatment across sites
p_apt <- test_pt$"Pr(>F)"[1] # 63 permutations, null accepted

perm_pm <- how(plots = Plots(strata = rabnd_meta$site, type = "none"), # constrain shuffling within site
              within = Within(type = "free"),                         # permute/shuffle month within site
              maxperm = 1e4-1)                                        # increase resolution of p-value
set.seed(03312022)
test_pm <- adonis2(bray ~ month, data = rabnd_meta, permutations = perm_pm)
p_apm <- test_pm$"Pr(>F)"[1] # 4095 permutations, null accepted

perm_ptm <- how(blocks = rabnd_meta$pair,                               # constrain shuffling within pairs
               plots = Plots(strata = rabnd_meta$site, type = "free"), # treatment varies at site level, swap sites between treatments
               within = Within(type = "free"),                  # month varies within site, shuffle months within sites
               maxperm = 9999)                                  # increase resolution
set.seed(03312022)
test_ptm <- adonis2(bray ~ treatment * month, data = rabnd_meta, permutations = perm_ptm, by = "term")
p_aptm <- test_ptm$"Pr(>F)"[1:3] # 199 permutations, null accepted

#for unpaired sites and repeated measures by months
perm_t <- how(plots = Plots(strata = rabnd_meta$site, type = "free"),    # swap sites between treatment
              within = Within(type = "none"),                     # disable shuffling within site
              maxperm = 1e4-1)                                    # increase resolution of p-value
set.seed(03312022)
test_t <- adonis2(bray ~ treatment, data = rabnd_meta, permutations = perm_t)  # tests difference in treatment across sites
p_at <- test_t$"Pr(>F)"[1] # 199 permutations, null accepted

perm_m <- how(blocks = rabnd_meta$site,   # shuffles Jan/Jul within each site
              maxperm = 1e4-1)            # increase resolution of p-value
set.seed(03312022)
test_m <- adonis2(bray ~ month, data = rabnd_meta, permutations = perm_m)
p_am <- test_m$"Pr(>F)"[1] # 4095 permutations, null accepted

perm_tm <- how(plots = Plots(strata = rabnd_meta$site, type = "free"), # treatment varies at site level, swap sites between treatments
               within = Within(type = "free"),                  # month varies within site, shuffle months within sites
               maxperm = 9999)                                  # increase resolution
set.seed(03312022)
test_tm <- adonis2(bray ~ treatment * month, data = rabnd_meta, permutations = perm_tm, by = "term")
p_atm <- test_tm$"Pr(>F)"[1:3] # 199 permutations, null accepted

## Test dispersion of rel abundance between treatment
set.seed(03312022)
test <- betadisper(bray, rabnd_meta$treatment) |>
  permutest(pairwise = TRUE)
test$pairwise$observed  #null accepted
test$pairwise$observed[unlist(test$pairwise$observed) < 0.05] #none

## NMDS ordination using Bray-Curtis distance matrix
nmdsb <- metaMDS(bray, k = 2, try = 20, trymax = 100)
stressb <- nmdsb$stress
test <- "Bray Curtis Distance"
metric <- "Functional Relative Abundance"
captit <- paste0("Method: <i>", test, "</i>, Stress: <i>", stressb, "</i>")
plttit <- paste0("NMDS Ordination Plot for Bray Curtis Distance on ", metric)
ccap <- "#363535"
plt_type <- "ordntn"
desgn <- ""

## Get NMDS scores and add metadata
nmds_pos <- scores(nmdsb) |>              # use scores from NMDS section above
  as_tibble(rownames = "sample") |>       # convert to tibble df
  sample_lookup(sampleid = "sample")  |>  # use function defined in NMDS section
  select(-subsite)

## Get the correlation value for site.rabnd of OTU and NMDS x-coordinate
nmds_cor_x <- site_rabnd_tbl |>                                                  # use rabnd table
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  inner_join(nmds_pos, by = "sample") |>                                    # join table w/ nmds scores
  nest(data = -primary_lifestyle) |>                                                      # nest data by OTU
  mutate(valid = map_lgl(data, ~ {                                          # check each OTU has enough valid data
           d <- drop_na(.x, site.rabnd, NMDS1)                               # remove rows with missing data
           nrow(d) >= 3 && sd(d$site.rabnd) > 0 && sd(d$NMDS1) > 0           # remove OTU w/ zero variance or <3 obs
         }),
         cor_x = map2(data, valid, ~ if (.y) {
           d <- drop_na(.x, site.rabnd, NMDS1)                               # extract filtered data (remove NAs)
           ct <- cor.test(d$site.rabnd, d$NMDS1,
                          method = "spearman",
                          exact = FALSE,
                          perm = 99999)                                     # compute spearmen correlation for x vals
             tibble(estimate = ct$estimate,
                    p.value = ct$p.value)                                   # convert to tibble w/ full p precision
         } else {
           tibble(estimate = NA_real_, p.value = NA_real_)                  # return NA for OTU instead of causing error
         })) |>
  unnest(cor_x) |>                                                          # unnest OTU
  select(primary_lifestyle, estimate, p.value)

## Get the correlation value for site.rabnd of OTU and NMDS y-coordinate
nmds_cor_y <- site_rabnd_tbl |>                                                  # use rabnd table
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  inner_join(nmds_pos, by = "sample") |>                                    # join table w/ nmds scores
  nest(data = -primary_lifestyle) |>                                                      # nest data by OTU
  mutate(valid = map_lgl(data, ~ {                                          # check each OTU has enough valid data
           d <- drop_na(.x, site.rabnd, NMDS1)                               # remove rows with missing data
           nrow(d) >= 3 && sd(d$site.rabnd) > 0 && sd(d$NMDS1) > 0           # remove OTU w/ zero variance or <3 obs
         }),
         cor_y = map2(data, valid, ~ if (.y) {
           d <- drop_na(.x, site.rabnd, NMDS1)                               # extract filtered data (remove NAs)
           ct <- cor.test(d$site.rabnd, d$NMDS1,
                          method = "spearman",
                          exact = FALSE,
                          perm = 99999)                                     # compute spearmen correlation for x vals
             tibble(estimate = ct$estimate,
                    p.value = ct$p.value)                                   # convert to tibble w/ full p precision
         } else {
           tibble(estimate = NA_real_, p.value = NA_real_)                  # return NA for OTU instead of causing error
         })) |>
  unnest(cor_y) |>                                                          # unnest OTU
  select(primary_lifestyle, estimate, p.value)

## Join NMDS correlation x and y values
nmds_cors <- inner_join(nmds_cor_x, nmds_cor_y, by = "primary_lifestyle") |>  # 1,197 OTU
  mutate(abs_r = pmax(abs(estimate.x), abs(estimate.y))) |>     # add significance column
  filter(p.value.x < 0.05 | p.value.y < 0.05) |>                # filter for high significance
  arrange(desc(abs_r)) |>                                       # arrange by correlation
  slice_head(n = 5)                                             # top 5 most correlated OTUs

## Plot NDMS ordination colored by treatment and month with OTU correlation vectors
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
                      label = str_replace_all(primary_lifestyle, "_", " ")),
                  size = 2.5,
                  color = "#333333",
                  inherit.aes = FALSE,
                 # hjust = 1.5,
                  vjust = -1.4
                  ) +
  labs(title = "NMDS Ordination of Community Composition",
       subtitle = paste0("Bray-Curtis distance on relative abundance\nStress = ", round(stressb, 3)),
       x = paste0("NMDS1"#, " (", round(nmdsb$stress * 100, 1), "% stress)"
                 ),
       y = paste0("NMDS2"),
       color = "Treatment × Month",
       shape = "Treatment",
       caption = paste0("Vectors show highest Spearman correlations between OTU abundance and NMDS axes (|r| > 0.75, p < 0.05). ")) +
  scale_color_manual(values = c("#363636", "#a3a3a3", "#920202", "#ff9797"),
                     labels = c("NoRxF Jan", "RxF Jan", "NoRxF Jul", "RxF Jul")) +
  scale_fill_manual(values = c("#363636", "#a3a3a3", "#920202", "#ff9797")) +
  theme_minimal(base_size = 12, base_family = "") +
  theme(text = element_text(size = 10),                               # overall text size
        plot.title = element_text(size = rel(1.2),
                                  face = "bold",
                                  hjust = 0.5),
        plot.subtitle = element_text(size = rel(0.8),
                                     hjust = 0.5,
                                     color = "#555555"),
        plot.caption = element_text(size = rel(0.6),
                                    hjust = 0,
                                    color = "#666666",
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
  coord_cartesian(xlim = extendrange(c(min(meta_nmdsb$NMDS1),         # extend range by 30% each direction
                                       max(meta_nmdsb$NMDS1)),
                                     f = 0.5) |>
                         extendrange(c(min(nmds_cors$estimate.x, na.rm = TRUE),
                                       max(nmds_cors$estimate.x, na.rm = TRUE)),
                                     f = 0.5),
                  ylim = extendrange(c(min(meta_nmdsb$NMDS2),
                                       max(meta_nmdsb$NMDS2)),
                                     f = 0.5) |>
                         extendrange(c(min(nmds_cors$estimate.y, na.rm = TRUE),
                                       max(nmds_cors$estimate.y, na.rm = TRUE)),
                                     f = 0.5))
ggsave(paste0("figures/", str_replace_all(metric, " ", "_"), "_", str_replace_all(test, " ", "_"), "_", plt_type, "_", desgn, ".png"),
  width = 8, height = 6, dpi = 300, bg = "white")

## Repeat on Jaccard distance matrix
jacc <- vegdist(rabnd_mat, binary = TRUE, method = "jaccard") # jacc distance matrix

## Test rel abundance PAIRED between treatment, month, treatment:month
perm_pt <- how(blocks = rabnd_meta$pair,                                  # constrain the shuffling within its pair
              plots = Plots(strata = rabnd_meta$site, type = "free"),    # swap sites between treatment
              within = Within(type = "none"),                     # disable shuffling within site
              maxperm = 1e4-1)                                    # increase resolution of p-value
set.seed(03312022)
test_pt <- adonis2(jacc ~ treatment, data = rabnd_meta, permutations = perm_pt)  # tests difference in treatment across sites
p_apt <- test_pt$"Pr(>F)"[1] # 63 permutations, null accepted

perm_pm <- how(plots = Plots(strata = rabnd_meta$site, type = "none"), # constrain shuffling within site
              within = Within(type = "free"),                         # permute/shuffle month within site
              maxperm = 1e4-1)                                        # increase resolution of p-value
set.seed(03312022)
test_pm <- adonis2(jacc ~ month, data = rabnd_meta, permutations = perm_pm)
p_apm <- test_pm$"Pr(>F)"[1] # 4095 permutations, null accepted

perm_ptm <- how(blocks = rabnd_meta$pair,                               # constrain shuffling within pairs
               plots = Plots(strata = rabnd_meta$site, type = "free"), # treatment varies at site level, swap sites between treatments
               within = Within(type = "free"),                  # month varies within site, shuffle months within sites
               maxperm = 9999)                                  # increase resolution
set.seed(03312022)
test_ptm <- adonis2(jacc ~ treatment * month, data = rabnd_meta, permutations = perm_ptm, by = "term")
p_aptm <- test_ptm$"Pr(>F)"[1:3] # 199 permutations, null accepted

## Test dispersion of rel abundance between treatment
set.seed(03312022)
test <- betadisper(jacc, rabnd_meta$treatment) |>
  permutest(pairwise = TRUE)
test$pairwise$observed  #null accepted
test$pairwise$observed[unlist(test$pairwise$observed) < 0.05] #none

## NMDS ordination using Jaccard distance matrix
nmdsj <- metaMDS(jacc, k = 2, try = 20, trymax = 100)
stressj <- nmdsj$stress
test <- "Jaccard Distance"
metric <- "Functional Relative Abundance"
captit <- paste0("Method: <i>", test, "</i>, Stress: <i>", stressj, "</i>")
plttit <- "NMDS Ordination Plot for Jaccard Distance on Relative Abundance"
ccap <- "#363535"
plt_type <- "ordntn"
desgn <- ""

## Get NMDS scores and add metadata
nmds_pos <- scores(nmdsj) |>              # use scores from NMDS section above
  as_tibble(rownames = "sample") |>       # convert to tibble df
  sample_lookup(sampleid = "sample")  |>  # use function defined in NMDS section
  select(-subsite)

## Get the correlation value for site.rabnd of OTU and NMDS x-coordinate
nmds_cor_x <- site_rabnd_tbl |>                                                  # use rabnd table
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  inner_join(nmds_pos, by = "sample") |>                                    # join table w/ nmds scores
  nest(data = -primary_lifestyle) |>                                                      # nest data by OTU
  mutate(valid = map_lgl(data, ~ {                                          # check each OTU has enough valid data
           d <- drop_na(.x, site.rabnd, NMDS1)                               # remove rows with missing data
           nrow(d) >= 3 && sd(d$site.rabnd) > 0 && sd(d$NMDS1) > 0           # remove OTU w/ zero variance or <3 obs
         }),
         cor_x = map2(data, valid, ~ if (.y) {
           d <- drop_na(.x, site.rabnd, NMDS1)                               # extract filtered data (remove NAs)
           ct <- cor.test(d$site.rabnd, d$NMDS1,
                          method = "spearman",
                          exact = FALSE,
                          perm = 99999)                                     # compute spearmen correlation for x vals
             tibble(estimate = ct$estimate,
                    p.value = ct$p.value)                                   # convert to tibble w/ full p precision
         } else {
           tibble(estimate = NA_real_, p.value = NA_real_)                  # return NA for OTU instead of causing error
         })) |>
  unnest(cor_x) |>                                                          # unnest OTU
  select(primary_lifestyle, estimate, p.value)

## Get the correlation value for site.rabnd of OTU and NMDS y-coordinate
nmds_cor_y <- site_rabnd_tbl |>                                                  # use rabnd table
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  inner_join(nmds_pos, by = "sample") |>                                    # join table w/ nmds scores
  nest(data = -primary_lifestyle) |>                                                      # nest data by OTU
  mutate(valid = map_lgl(data, ~ {                                          # check each OTU has enough valid data
           d <- drop_na(.x, site.rabnd, NMDS2)                               # remove rows with missing data
           nrow(d) >= 3 && sd(d$site.rabnd) > 0 && sd(d$NMDS2) > 0           # remove OTU w/ zero variance or <3 obs
         }),
         cor_y = map2(data, valid, ~ if (.y) {
           d <- drop_na(.x, site.rabnd, NMDS2)                               # extract filtered data (remove NAs)
           ct <- cor.test(d$site.rabnd, d$NMDS2,
                          method = "spearman",
                          exact = FALSE,
                          perm = 99999)                                     # compute spearmen correlation for x vals
             tibble(estimate = ct$estimate,
                    p.value = ct$p.value)                                   # convert to tibble w/ full p precision
         } else {
           tibble(estimate = NA_real_, p.value = NA_real_)                  # return NA for OTU instead of causing error
         })) |>
  unnest(cor_y) |>                                                          # unnest OTU
  select(primary_lifestyle, estimate, p.value)

## Join NMDS correlation x and y values
nmdsj_cors <- inner_join(nmds_cor_x, nmds_cor_y, by = "primary_lifestyle") |>  # 1,197 OTU
  mutate(abs_r = pmax(abs(estimate.x), abs(estimate.y))) |>     # add significance column
  filter(p.value.x < 0.05 | p.value.y < 0.05) |>                # filter for high significance
  arrange(desc(abs_r)) |>                                       # arrange by correlation
  slice_head(n = 5)                                             # top 5 most correlated OTUs

## Plot NDMS ordination colored by treatment and month with OTU correlation vectors
meta_nmdsj <- scores(nmdsj) |>   # by tmntmonth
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
                      label = str_replace_all(primary_lifestyle, "_", " ")),
                  size = 2.5,
                  color = "#333333",
                  inherit.aes = FALSE,
                 # hjust = 1.5,
                  vjust = -1.4
                  ) +
  labs(title = "NMDS Ordination of Community Composition",
       subtitle = paste0("Jaccard distance on relative abundance\nStress = ", round(stressj, 3)),
       x = paste0("NMDS1"#, " (", round(nmdsj$stress * 100, 1), "% stress)"
                 ),
       y = paste0("NMDS2"),
       color = "Treatment × Month",
       shape = "Treatment",
       caption = paste0("Vectors show highest Spearman correlations between OTU abundance and NMDS axes (|r| > 0.75, p < 0.05). ")) +
  scale_color_manual(values = c("#363636", "#a3a3a3", "#920202", "#ff9797"),
                     labels = c("NoRxF Jan", "RxF Jan", "NoRxF Jul", "RxF Jul")) +
  scale_fill_manual(values = c("#363636", "#a3a3a3", "#920202", "#ff9797")) +
  theme_minimal(base_size = 12, base_family = "") +
  theme(text = element_text(size = 10),                               # overall text size
        plot.title = element_text(size = rel(1.2),
                                  face = "bold",
                                  hjust = 0.5),
        plot.subtitle = element_text(size = rel(0.8),
                                     hjust = 0.5,
                                     color = "#555555"),
        plot.caption = element_text(size = rel(0.6),
                                    hjust = 0,
                                    color = "#666666",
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
  coord_cartesian(xlim = c(-1.35, 1.35),
                  ylim = c(-.85, .85))
ggsave(paste0("figures/", str_replace_all(metric, " ", "_"), "_", str_replace_all(test, " ", "_"), "_", plt_type, "_", desgn, ".png"),
  width = 8, height = 6, dpi = 300, bg = "white")
