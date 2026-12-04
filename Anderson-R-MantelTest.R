# KAT ANDERSON OTU ANALYSIS WITH R
# Last updated 2026:

#----------------------------------------------------------------------------------------------------------------------#
#------------------------------------------------- PREPPING WORKSPACE -------------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Install/load packages
#install.packages("tidyverse")
#install.packages("vegan")
#devtools::install_github("r-lib/conflicted")
# if (!requireNamespace("BiocManager", quietly=TRUE))
#     install.packages("BiocManager")
# BiocManager::install("ANCOMBC")
library(vegan)        # ANCOM-BC, DESeq2, or MaAsLin2 (mixed model)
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

## Load in rarefied data
lifestyles <- unique(trait_tbl$primary_lifestyle)[c(1, 3, 7:9, 11:19)]  # list undesirable lifestyles
rarified_tble <- read.delim("Data/feat_freq_rarefied.tsv", sep = "\t", check.names = FALSE, skip = 1) |>
  as.data.frame() |>
  rename_with(~ paste0("sample_", .x, recycle0 = TRUE)) |>            # rename columns to not begin w/ integer
  rename(otu = "sample_#OTU ID") |>                                   # rename OTU column to OTU
  pivot_longer(-otu, values_to = "obs", names_to = "sample") |>       # make tidy with one row per OTU-Sample
  left_join(trait_tbl, by = c("otu")) |>                                # join taxonomy using otu and sample
  filter(!primary_lifestyle %in% lifestyles)
glimpse(rarified_tble)
length(unique(rarified_tble$otu))


#----------------------------------------------------------------------------------------------------------------------#
#------------------------------------------------ DISSIMILARITY MATRICES ----------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Format metadata
smpl_rabnd <- rarified_tble |>                               # tbl w/ obs per taxa within each sample
  mutate(.by = c(sample, otu), obs = sum(obs)) |>
  mutate(.by = c(sample),                                       # calc per whole smpl
         smpl.abnd = sum(obs),                                  # total obs per smpl
         smpl.rich = specnumber(obs)) |>                           # no of unique OTU per smpl
  mutate(smpl.rabnd = (obs / smpl.abnd) * 100) |>               # rel abnd (%) of each OTU within each smpl
  sample_lookup("sample") |>                                    # add metadata
  select(sample, genus, primary_lifestyle, obs, smpl.abnd,
         smpl.rabnd, subsite, site, pair, treatment, month,
         tmntmonth, everything())                               # re-order desired columns
rabnd_meta <- smpl_rabnd |>   # save metadata seperately
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>
  select(sample, site, treatment, pair, month, tmntmonth) |>
  distinct() |> 
  arrange(sample)

## Format dissimilarity matrices by treatment
rabnd_mat_rxf <- smpl_rabnd |>
  filter(treatment == "RxF + Wildfire") |>
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  summarize(.by = c(sample, otu), mean.rabnd = mean(smpl.rabnd)) |>
  select(sample, otu, mean.rabnd) |>
  pivot_wider(names_from = "otu", values_from = "mean.rabnd") |> 
  arrange(sample) |>
  column_to_rownames("sample")
rabnd_mat_rxf[1:5, 1:2] # peek at matrix
n_obs_rja <- dim(rabnd_mat_rxf)

rabnd_mat_wld <- smpl_rabnd |>
  filter(treatment == "Wildfire Only") |>
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  summarize(.by = c(sample, otu), mean.rabnd = mean(smpl.rabnd)) |>
  select(sample, otu, mean.rabnd) |> 
  pivot_wider(names_from = "otu", values_from = "mean.rabnd") |> 
  arrange(sample) |>
  column_to_rownames("sample")
rabnd_mat_wld[1:5, 1:2] # peek at matrix
n_obs_wja <- dim(rabnd_mat_wld)

## Format dissimilarity matrices by month
rabnd_mat_jan <- smpl_rabnd |>
  filter(month == "January") |>
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  summarize(.by = c(sample, otu), mean.rabnd = mean(smpl.rabnd)) |>
  select(sample, otu, mean.rabnd) |>
  pivot_wider(names_from = "otu", values_from = "mean.rabnd") |> 
  arrange(sample) |>
  column_to_rownames("sample")
rabnd_mat_jan[1:5, 1:2] # peek at matrix
n_obs_ja <- dim(rabnd_mat_jan)

rabnd_mat_july <- smpl_rabnd |>
  filter(month == "July") |>
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  summarize(.by = c(sample, otu), mean.rabnd = mean(smpl.rabnd)) |>
  select(sample, otu, mean.rabnd) |> 
  pivot_wider(names_from = "otu", values_from = "mean.rabnd") |> 
  arrange(sample) |>
  column_to_rownames("sample")
rabnd_mat_july[1:5, 1:2] # peek at matrix
n_obs_ju <- dim(rabnd_mat_july)

## Format dissimilarity matrices by month and tmnt
rabnd_mat_rxfjan <- smpl_rabnd |>
  filter(month == "January", treatment == "RxF + Wildfire") |>
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  summarize(.by = c(sample, otu), mean.rabnd = mean(smpl.rabnd)) |>
  select(sample, otu, mean.rabnd) |>
  pivot_wider(names_from = "otu", values_from = "mean.rabnd") |> 
  arrange(sample) |>
  column_to_rownames("sample")
rabnd_mat_rxfjan[1:5, 1:2] # peek at matrix
n_obs_rja <- dim(rabnd_mat_rxfjan)

rabnd_mat_wldjan <- smpl_rabnd |>
  filter(month == "January", treatment == "Wildfire Only") |>
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  summarize(.by = c(sample, otu), mean.rabnd = mean(smpl.rabnd)) |>
  select(sample, otu, mean.rabnd) |> 
  pivot_wider(names_from = "otu", values_from = "mean.rabnd") |> 
  arrange(sample) |>
  column_to_rownames("sample")
rabnd_mat_wldjan[1:5, 1:2] # peek at matrix
n_obs_wja <- dim(rabnd_mat_wldjan)

rabnd_mat_rxfjul <- smpl_rabnd |>
  filter(month == "July", treatment == "RxF + Wildfire") |>
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  summarize(.by = c(sample, otu), mean.rabnd = mean(smpl.rabnd)) |>
  select(sample, otu, mean.rabnd) |> 
  pivot_wider(names_from = "otu", values_from = "mean.rabnd") |> 
  arrange(sample) |>
  column_to_rownames("sample")
rabnd_mat_rxfjul[1:5, 1:2] # peek at matrix
n_obs_rju <- dim(rabnd_mat_rxfjul)

rabnd_mat_wldjul <- smpl_rabnd |>
  filter(month == "July", treatment == "Wildfire Only") |>
  mutate(month = str_replace_all(month, c("January" = "1", "July" = "7")),  # mutate month for "sample"
         sample = paste0("sample_", site, "X", month)) |>                   # create "sample" column w/ dummy letter
  summarize(.by = c(sample, otu), mean.rabnd = mean(smpl.rabnd)) |>
  select(sample, otu, mean.rabnd) |> 
  pivot_wider(names_from = "otu", values_from = "mean.rabnd") |> 
  arrange(sample) |>
  column_to_rownames("sample")
rabnd_mat_wldjul[1:5, 1:2] # peek at matrix
n_obs_wju <- dim(rabnd_mat_wldjul)

## Generate Bray-Curtis Dissimilarity matrices
bray_r <- vegdist(rabnd_mat_rxf, method = "bray")
bray_w <- vegdist(rabnd_mat_wld, method = "bray")

bray_ja <- vegdist(rabnd_mat_jan, method = "bray")
bray_ju <- vegdist(rabnd_mat_july, method = "bray")

bray_rja <- vegdist(rabnd_mat_rxfjan, method = "bray")
bray_wja <- vegdist(rabnd_mat_wldjan, method = "bray")
bray_rju <- vegdist(rabnd_mat_rxfjul, method = "bray")
bray_wju <- vegdist(rabnd_mat_wldjul, method = "bray")


#----------------------------------------------------------------------------------------------------------------------#
#------------------------------------------------ DISSIMILARITY MATRICES ----------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

tmnt_diff <- mantel(bray_r, bray_w, method="pearson", permutations=999, strata = NULL,
     na.rm = FALSE, parallel = 1)

mo_diff <- mantel(bray_ja, bray_ju, method="pearson", permutations=999, strata = NULL,
     na.rm = FALSE, parallel = 1)

rxf_diff <- mantel(bray_rja, bray_rju, method="pearson", permutations=999, strata = NULL,
     na.rm = FALSE, parallel = 1)

wld_diff <- mantel(bray_wja, bray_wju, method="pearson", permutations=999, strata = NULL,
     na.rm = FALSE, parallel = 1)

jan_diff <- mantel(bray_wja, bray_rja, method="pearson", permutations=999, strata = NULL,
     na.rm = FALSE, parallel = 1)

july_diff <- mantel(bray_wju, bray_rju, method="pearson", permutations=999, strata = NULL,
     na.rm = FALSE, parallel = 1)