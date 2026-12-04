# KAT ANDERSON OTU ANALYSIS WITH R
# Last updated 2026:

#----------------------------------------------------------------------------------------------------------------------#
#------------------------------------------------- PREPPING WORKSPACE -------------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Install/load packages
#install.packages("tidyverse")
#devtools::install_github("r-lib/conflicted")
# if (!requireNamespace("BiocManager", quietly=TRUE))
#     install.packages("BiocManager")
# BiocManager::install("ANCOMBC")
library(ANCOMBC)        # ANCOM-BC, DESeq2, or MaAsLin2 (mixed model)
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

## Format taxa matrix
#row names must be taxa and column names must be samples
lifestyles <- unique(trait_tbl$primary_lifestyle)[c(1, 3, 7:9, 11:19)]  # list undesirable lifestyles
tax_tbl <- read.delim("Data/feat_freq_rarefied.tsv", sep = "\t", check.names = FALSE, skip = 1) |>
  as.data.frame() |>
  rename_with(~ paste0("sample_", .x, recycle0 = TRUE)) |>            # rename columns to not begin w/ integer
  rename(otu = "sample_#OTU ID") |>                                   # rename OTU column to OTU
  pivot_longer(-otu, values_to = "obs", names_to = "sample") |>       # make tidy with one row per OTU-Sample
  left_join(trait_tbl, by = "otu") |>                                 # add taxonomy and trait data
  filter(!primary_lifestyle %in% lifestyles) |>
  sample_lookup("sample")

tax_mat <- tax_tbl |>
  mutate(taxonomy = str_replace_all(taxonomy, " ", "")) |>            # remove spaces in taxonomy column
  summarize(.by = c(sample, taxonomy), obs = sum(obs)) |>
  pivot_wider(names_from = "sample", values_from = "obs") |>          # make sample columns
  column_to_rownames("taxonomy") |>                                   # make tax rownames
  mutate(across(starts_with("sample_"), as.numeric)) |>                  # make numeric
  as.matrix()                                                  # convert from tibble to df
tax_mat[1:6, 1:2]

## Format metadata table
#column names must be samples, must filter out samples not in feature table
metadata_tbl <- tax_mat |>
  as_tibble(rownames = "taxonomy") |>                                 # get taxonomy colmn
  pivot_longer(-taxonomy, values_to = "obs", names_to = "sample") |>  # make tidy with one row per OTU-Sample
  distinct(sample) |>
  sample_lookup("sample") |>                                          # add metadata
  column_to_rownames("sample") |>                                     # make smpl rownames
  as.data.frame()|>                                                   # convert from tibble to df
  mutate(across(everything(), as.character))                          # convert from factor
head(metadata_tbl)

## Format genus matrix
#row names must be genus and column names must be samples
gen_mat  <- tax_tbl |>                                          # add metadata
  summarize(.by = c(sample, genus), obs = sum(obs)) |>
  pivot_wider(names_from = "sample", values_from = "obs") |>          # make sample columns
  column_to_rownames("genus") |>                                      # make tax rownames
  mutate(across(starts_with("sample_"), as.numeric)) |>                  # make numeric
  as.matrix()                                                  # convert from tibble to df
row.names(gen_mat)

gen_mat_jan <- tax_tbl |>                                          # add metadata
  filter(month == "January") |>
  summarize(.by = c(sample, genus), obs = sum(obs)) |>
  pivot_wider(names_from = "sample", values_from = "obs") |>          # make sample columns
  column_to_rownames("genus") |>                                      # make tax rownames
  mutate(across(starts_with("sample_"), as.numeric)) |>                  # make numeric
  as.matrix()                                                  # convert from tibble to df
row.names(gen_mat_jan)

gen_mat_july <- tax_tbl |>                                          # add metadata
  filter(month == "July") |>
  summarize(.by = c(sample, genus), obs = sum(obs)) |>
  pivot_wider(names_from = "sample", values_from = "obs") |>          # make sample columns
  column_to_rownames("genus") |>                                      # make tax rownames
  mutate(across(starts_with("sample_"), as.numeric)) |>                  # make numeric
  as.matrix()                                                  # convert from tibble to df
row.names(gen_mat_july)

## Format metadata table
#column names must be samples, must filter out samples not in feature table
metadata_gtbl <- gen_mat |>
  as_tibble(rownames = "genus") |>                                 # get taxonomy colmn
  pivot_longer(-genus, values_to = "obs", names_to = "sample") |>  # make tidy with one row per OTU-Sample
  distinct(sample) |>
  sample_lookup("sample") |>                                          # add metadata
  column_to_rownames("sample") |>                                     # make smpl rownames
  as.data.frame()                                                     # convert from tibble to df
head(metadata_gtbl)

#----------------------------------------------------------------------------------------------------------------------#
#----------------------------------------------- DIFFERENTIAL ABUNDANCE -----------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#
## NOTE:
# Testing treatment, month, treatment:month and must consider the pseudoreplication of samples and resampling over the
# months. Fixed effects are treatment and month. Random effects are the samples/subsites nested within each site, sites
# nested within pairs, and resampling over months. The most complictaed model would account for:
# Treatment:  2 levels,   fixed
# Month:      2 levels,   fixed
# Pair:       6 levels,   random
# Site:       12 levels,  random, nested in pair, would account for months resampling
# Sample/subsite:     122 levels, random, nested in site

## Run ANCOM-BC2 w/ nested sites in pair rand
diff_abnd <- ancombc2(data = gen_mat,
                      meta_data = metadata_gtbl,
                      fix_formula = "treatment * month",    # fixed effects
                      rand_formula = "1 | pair/site",         # random effects
                      p_adj_method = "BH",                  # BH = benj hotch
                      mdfdr_control = list(B = 200))        # improve p resolution

## Run ANCOM-BC2 w/ site as rand
diff_abnd <- ancombc2(data = gen_mat,
                      meta_data = metadata_gtbl,
                      fix_formula = "treatment * month",    # fixed effects
                      rand_formula = "1 | site",         # random effects
                      p_adj_method = "BH",                  # BH = benj hotch
                      mdfdr_control = list(B = 200))        # improve p resolution

## Run ANCOM-BC2 w/ fixed as rand-- WORKS
diff_abnd <- ancombc2(data = gen_mat,
                      meta_data = metadata_gtbl,
                      fix_formula = "pair + treatment * month",
                      p_adj_method = "BH",                  # BH = benj hotch
                      mdfdr_control = list(B = 200))        # improve p resolution

## Run ANCOM-BC2 over months
diff_abnd_jan <- ancombc2(data = gen_mat_jan,
                      meta_data = metadata_gtbl,
                      fix_formula = "pair + treatment",
                      p_adj_method = "BH",                  # BH = benj hotch
                      mdfdr_control = list(B = 200))        # improve p resolution
diff_abnd_july <- ancombc2(data = gen_mat_july,
                      meta_data = metadata_gtbl,
                      fix_formula = "pair + treatment",
                      p_adj_method = "BH",                  # BH = benj hotch
                      mdfdr_control = list(B = 200))        # improve p resolution

## Get log-fold change, test stats, and difference for sig diff taxa
tmnt_res <- diff_abnd$res |>
  select(taxon, "lfc_treatmentRxF + Wildfire", "W_treatmentRxF + Wildfire",
         "p_treatmentRxF + Wildfire", "q_treatmentRxF + Wildfire",
         "diff_treatmentRxF + Wildfire") |>
  rename(lfc = "lfc_treatmentRxF + Wildfire",
         W = "W_treatmentRxF + Wildfire",
         p = "p_treatmentRxF + Wildfire",
         q = "q_treatmentRxF + Wildfire",
         diff = "diff_treatmentRxF + Wildfire")
month_res <- diff_abnd$res |>
  select(taxon, "lfc_monthJuly", "W_monthJuly",
         "p_monthJuly", "q_monthJuly",
         "diff_monthJuly") |>
  rename(lfc = "lfc_monthJuly",
         W = "W_monthJuly",
         p = "p_monthJuly",
         q = "q_monthJuly",
         diff = "diff_monthJuly")
tmntmonth_res <- diff_abnd$res |>
  select(taxon,
         "lfc_treatmentRxF + Wildfire:monthJuly",
         "W_treatmentRxF + Wildfire:monthJuly",
         "p_treatmentRxF + Wildfire:monthJuly",
         "q_treatmentRxF + Wildfire:monthJuly",
         "diff_treatmentRxF + Wildfire:monthJuly") |>
  rename(lfc = "lfc_treatmentRxF + Wildfire:monthJuly",
         W = "W_treatmentRxF + Wildfire:monthJuly",
         p = "p_treatmentRxF + Wildfire:monthJuly",
         q = "q_treatmentRxF + Wildfire:monthJuly",
         diff = "diff_treatmentRxF + Wildfire:monthJuly")

tmnt_res_jan <- diff_abnd_jan$res |>
  select(taxon, "lfc_treatmentRxF + Wildfire", "W_treatmentRxF + Wildfire",
         "p_treatmentRxF + Wildfire", "q_treatmentRxF + Wildfire",
         "diff_treatmentRxF + Wildfire") |>
  rename(lfc = "lfc_treatmentRxF + Wildfire",
         W = "W_treatmentRxF + Wildfire",
         p = "p_treatmentRxF + Wildfire",
         q = "q_treatmentRxF + Wildfire",
         diff = "diff_treatmentRxF + Wildfire")
tmnt_res_july <- diff_abnd_july$res |>
  select(taxon, "lfc_treatmentRxF + Wildfire", "W_treatmentRxF + Wildfire",
         "p_treatmentRxF + Wildfire", "q_treatmentRxF + Wildfire",
         "diff_treatmentRxF + Wildfire") |>
  rename(lfc = "lfc_treatmentRxF + Wildfire",
         W = "W_treatmentRxF + Wildfire",
         p = "p_treatmentRxF + Wildfire",
         q = "q_treatmentRxF + Wildfire",
         diff = "diff_treatmentRxF + Wildfire")

# Taxa significantly different by treatment, month, tmntmonth
sig_treatment <- tmnt_res |>
  filter(q < 0.05) |>
  arrange(q)
sig_month <- month_res |>
  filter(q < 0.05) |>
  arrange(q)
sig_tmntmonth <- tmntmonth_res |>
  filter(q < 0.05) |>
  arrange(q)

sig_treatment_jan <- tmnt_res_jan |>
  filter(q < 0.05) |>
  arrange(q)
sig_treatment_july <- tmnt_res_july |>
  filter(q < 0.05) |>
  arrange(q)

## Visualize diff across tmnt, volcano plot
ggplot(tmnt_res, aes(x = lfc, y = -log10(q))) +
  geom_point(alpha = 0.9) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_text(data = filter(tmnt_res, q < 0.05 & abs(lfc) > 1),
            aes(label = taxon), vjust = -1, size = 3) +
  labs(x = "Log Fold Change (Wildfire Only vs RxF)",
       y = "-log10(q-value)")

## Visualize diff across tmnt, lollipop plot                                             # designate caption font color
plt_type <- "llp"
metric <- "Differentially Abundant "
subject <- "Saprotroph and ECM Taxa "
design <- "Treatment "
plttit <- paste0(metric, subject, "by ", design)            # designate plot title
subtit <- NULL
  capt <- NULL
tmnt_res |>
  filter(q < 0.05) |>
  mutate(taxon = factor(taxon, levels = taxon[order(lfc)])) |>
  ggplot(aes(x = taxon, y = lfc, fill = lfc > 0)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  scale_fill_manual(values = c("TRUE" = "#e41a1c", "FALSE" = "#377eb8"),
                    name = "Direction", labels = c("Decreased", "Increased")) +
  coord_flip() +
  labs(x = NULL,
       y = "Log Fold Change (RxF compared to Wildfire Only)",
       title = plttit) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        axis.text.y = element_text(size = 10)) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 6))
ggsave(paste0("figures/",
              str_replace_all(metric, c(" and" = "", " " = "_")),
              str_replace_all(subject, c(" and" = "", " " = "_")),
              str_replace_all(design, c(" and" = "", " " = "_")),
              plt_type, ".png"))

design <- "Treatment for January "
plttit <- paste0(metric, subject, "by ", design)            # designate plot title
subtit <- NULL
  capt <- NULL
tmnt_res_jan |>
  filter(q < 0.05) |>
  mutate(taxon = factor(taxon, levels = taxon[order(lfc)])) |>
  ggplot(aes(x = taxon, y = lfc, fill = lfc > 0)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  scale_fill_manual(values = c("TRUE" = "#e41a1c", "FALSE" = "#377eb8"),
                    name = "Direction", labels = c("Decreased", "Increased")) +
  coord_flip() +
  labs(x = NULL,
       y = "Log Fold Change (RxF compared to Wildfire Only)",
       title = plttit) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        axis.text.y = element_text(size = 10)) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 6))
ggsave(paste0("figures/",
              str_replace_all(metric, c(" for" = "", " and" = "", " " = "_")),
              str_replace_all(subject, c(" for" = "", " and" = "", " " = "_")),
              str_replace_all(design, c(" for" = "", " and" = "", " " = "_")),
              plt_type, ".png"))

design <- "Treatment for July "
plttit <- paste0(metric, subject, "by ", design)            # designate plot title
subtit <- NULL
  capt <- NULL
tmnt_res_july |>
  filter(q < 0.05) |>
  mutate(taxon = factor(taxon, levels = taxon[order(lfc)])) |>
  ggplot(aes(x = taxon, y = lfc, fill = lfc > 0)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  scale_fill_manual(values = c("TRUE" = "#e41a1c", "FALSE" = "#377eb8"),
                    name = "Direction", labels = c("Decreased", "Increased")) +
  coord_flip() +
  labs(x = NULL,
       y = "Log Fold Change (RxF compared to Wildfire Only)",
       title = plttit) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        axis.text.y = element_text(size = 10)) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 6))
ggsave(paste0("figures/",
              str_replace_all(metric, c(" for" = "", " and" = "", " " = "_")),
              str_replace_all(subject, c(" for" = "", " and" = "", " " = "_")),
              str_replace_all(design, c(" for" = "", " and" = "", " " = "_")),
              plt_type, ".png"))

## Visualize diff across month, volcano plot
tmnt_res |>
  filter(q < 0.05) |>
  ggplot(aes(x = lfc, y = -log10(q))) +
  geom_point(alpha = 0.9) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_text(data = filter(tmnt_res, q < 0.05 & abs(lfc) > 1),
            aes(label = taxon), vjust = -1, size = 3) +
  labs(x = "Log Fold Change (Wildfire Only vs RxF)",
       y = "-log10(q-value)")

## Visualize diff across month, lollipop plot
plt_type <- "llp"
metric <- "Differentially Abundant "
subject <- "Saprotroph and ECM Taxa "
design <- "Month "
plttit <- paste0(metric, subject, "by ", design)            # designate plot title
subtit <- NULL
  capt <- NULL
month_res |>
  filter(q < 0.05) |>
  mutate(taxon = factor(taxon, levels = taxon[order(lfc)])) |>
  ggplot(aes(x = taxon, y = lfc, fill = lfc > 0)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  scale_fill_manual(values = c("TRUE" = "#e41a1c", "FALSE" = "#377eb8"),
                    name = "Direction", labels = c("Decreased", "Increased")) +
  coord_flip() +
  labs(x = NULL,
       y = "Log Fold Change (January compared to July)",
       title = plttit) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        axis.text.y = element_text(size = 10)) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 6))
ggsave(paste0("figures/",
              str_replace_all(metric, c(" and" = "", " " = "_")),
              str_replace_all(subject, c(" and" = "", " " = "_")),
              str_replace_all(design, c(" and" = "", " " = "_")),
              plt_type, ".png"))

## Visualize diff across tmnt and month, volcano plot
ggplot(tmnt_res, aes(x = lfc, y = -log10(q))) +
  geom_point(alpha = 0.9) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_text(data = filter(tmnt_res, q < 0.05 & abs(lfc) > 1),
            aes(label = taxon), vjust = -1, size = 3) +
  labs(x = "Log Fold Change (Wildfire Only vs RxF)",
       y = "-log10(q-value)")

## Visualize diff across tmnt and month, lollipop plot
plt_type <- "llp"
metric <- "Differentially Abundant "
subject <- "Saprotroph and ECM Taxa "
design <- "Treatment and Month "
plttit <- paste0(metric, subject, "by ", design)            # designate plot title
subtit <- NULL
  capt <- NULL
tmntmonth_res |>
  filter(q < 0.05) |>
  mutate(taxon = factor(taxon, levels = taxon[order(lfc)])) |>
  ggplot(aes(x = taxon, y = lfc, fill = lfc > 0)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  scale_fill_manual(values = c("TRUE" = "#e41a1c", "FALSE" = "#377eb8"),
                    name = "Direction", labels = c("Decreased", "Increased")) +
  coord_flip() +
  labs(x = NULL,
       y = "Log Fold Change (RxF compared to Wildfire Only)",
       title = plttit) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        axis.text.y = element_text(size = 10)) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 6))
ggsave(paste0("figures/",
              str_replace_all(metric, c(" and" = "", " " = "_")),
              str_replace_all(subject, c(" and" = "", " " = "_")),
              str_replace_all(design, c(" and" = "", " " = "_")),
              plt_type, ".png"))
