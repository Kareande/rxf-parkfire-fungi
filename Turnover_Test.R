# KAT ANDERSON OTU ANALYSIS WITH R
# Last updated 2026:

#----------------------------------------------------------------------------------------------------------------------#
#------------------------------------------------- PREPPING WORKSPACE -------------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Install/load packages
#install.packages("tidyverse")
#install.packages("betapart")
#devtools::install_github("r-lib/conflicted")
# if (!requireNamespace("BiocManager", quietly=TRUE))
#     install.packages("BiocManager")
# BiocManager::install("phyloseq")
library(betapart)       # 
library(vegan)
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
#---------------------------------------------------- PREPARE DATA ----------------------------------------------------#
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

## Load in OTU table
lifestyles <- unique(trait_tbl$primary_lifestyle)[c(1, 3, 7:9, 11:19)]  # list undesirable lifestyles
freq_tbl <- read.delim("Data/feat_freq_rarefied.tsv", sep = "\t", check.names = FALSE, skip = 1) |>
  as.data.frame() |>
  rename_with(~ paste0("sample_", .x, recycle0 = TRUE)) |>            # rename columns to not begin w/ integer
  rename(otu = "sample_#OTU ID") |>                                    # rename OTU column to OTU
  pivot_longer(-otu, names_to = "sample", values_to = "obs") |>
  sample_lookup("sample") |>
  left_join(trait_tbl, by = "otu") |>
  filter(!primary_lifestyle %in% lifestyles) |>
  summarize(.by = c(sample, otu), obs = sum(obs)) |>
  pivot_wider(names_from = otu, values_from = obs) |>
  column_to_rownames("sample")                                   # make tax rownames
head(freq_tbl)

## Make binary table
binary_tbl <- freq_tbl |>                                   # make tax rownames
  apply(2, function(x) ifelse(x >= 1, 1, 0))
head(binary_tbl)

## Make metadata table
#rows are sites and columns are otu
metadata_tbl <- read.delim("Data/feat_freq_rarefied.tsv", sep = "\t", check.names = FALSE, skip = 1) |>
  as.data.frame() |>
  rename_with(~ paste0("sample_", .x, recycle0 = TRUE)) |>            # rename columns to not begin w/ integer
  rename(otu = "sample_#OTU ID") |>                                    # rename OTU column to OTU
  pivot_longer(-otu, names_to = "sample", values_to = "obs") |>
  sample_lookup("sample") |>
  left_join(trait_tbl, by = "otu") |>
  filter(!primary_lifestyle %in% lifestyles) |>
  distinct(otu, sample, site, month, pair, treatment, tmntmonth)
head(metadata_tbl)


#----------------------------------------------------------------------------------------------------------------------#
#------------------------------------------------------ TURNOVER ------------------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Calculate turnover and nestedness
beta_multi <- beta.multi.abund(freq_tbl, index.family = "bray")
turnover <- beta_multi$beta.BRAY.BAL    # proxy for turnover, variation in abnd
nestedness <- beta_multi$beta.BRAY.GRA  # nestedness, abundance gradients

## Calculate turnover and nestedness
beta_multi_pa <- beta.multi(binary_tbl, index.family = "sorensen")
turnover_pa <- beta_multi_pa$beta.SIM
nestedness_pa <- beta_multi_pa$beta.SNE

## Calculate turnover and nestedness
beta_pair <- beta.pair.abund(freq_tbl, index.family = "bray")
turnover_mat <- beta_pair$beta.bray.bal
nestedness_mat <- beta_pair$beta.bray.gra

## Convert to long format
turnover_long <- as.matrix(turnover_mat) |>
  as.table() |>
  as.data.frame() |>
  mutate(Var1 = as.character(Var1),
         Var2 = as.character(Var2)) |>
  filter(Var1 < Var2) |>
  rename(turnover = Freq,
         sample1 = "Var1",
         sample2 = "Var2") |>
  sample_lookup("sample1") |>
  rename_with(~ paste0(.x, "1"), c(site, subsite, month, pair, treatment, tmntmonth)) |>
  sample_lookup("sample2") |>
  rename_with(~ paste0(.x, "2"), c(site, subsite, month, pair, treatment, tmntmonth))
glimpse(turnover_long)

nestedness_long <- as.matrix(nestedness_mat) |>
  as.table() |>
  as.data.frame() |>
  mutate(Var1 = as.character(Var1),
         Var2 = as.character(Var2)) |>
  filter(Var1 < Var2) |>
  rename(nestedness = Freq,
         sample1 = "Var1",
         sample2 = "Var2") |>
  sample_lookup("sample1") |>
  rename_with(~ paste0(.x, "1"), c(site, subsite, month, pair, treatment, tmntmonth)) |>
  sample_lookup("sample2") |>
  rename_with(~ paste0(.x, "2"), c(site, subsite, month, pair, treatment, tmntmonth))
glimpse(nestedness_long)

## Compare across groups
turnover_long$same_treatment <- turnover_long$treatment1 == turnover_long$treatment2
turnover_long$same_month <- turnover_long$month1 == turnover_long$month2
nestedness_long$same_treatment <- nestedness_long$treatment1 == nestedness_long$treatment2
nestedness_long$same_month <- nestedness_long$month1 == nestedness_long$month2

ggplot(turnover_long, aes(x = turnover, fill = same_treatment)) +
  geom_density(alpha = 0.6) +
  labs(x = "Turnover (Bray-Curtis)",
       y = "Density",
       fill = "Same Treatment") +
  theme_minimal()
ggplot(turnover_long, aes(x = turnover, fill = same_month)) +
  geom_density(alpha = 0.6) +
  labs(x = "Turnover (Bray-Curtis)",
       y = "Density",
       fill = "Same Treatment") +
  theme_minimal()

ggplot(nestedness_long, aes(x = nestedness, fill = same_treatment)) +
  geom_density(alpha = 0.6) +
  labs(x = "Nestedness (Bray-Curtis)",
       y = "Density",
       fill = "Same Treatment") +
  theme_minimal()
ggplot(nestedness_long, aes(x = nestedness, fill = same_month)) +
  geom_density(alpha = 0.6) +
  labs(x = "Nestedness (Bray-Curtis)",
       y = "Density",
       fill = "Same Treatment") +
  theme_minimal()




total <- turnover + nestedness
data.frame(Component = c("Turnover", "Nestedness"),
           Value = c(turnover, nestedness),
           Proportion = c(turnover / total, nestedness / total))

