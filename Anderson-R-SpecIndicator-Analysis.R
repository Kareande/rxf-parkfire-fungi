# KAT ANDERSON OTU ANALYSIS WITH R
# Last updated 2026: 

#----------------------------------------------------------------------------------------------------------------------#
#------------------------------------------------- PREPPING WORKSPACE -------------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Install/load packages
#install.packages("tidyverse")
#install.packages("vegan")
#install.packages("indicspecies")
#devtools::install_github("r-lib/conflicted")
library(vegan)          # microbio diversity
library(indicspecies)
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
  df |>
    mutate(
      site = factor(
        str_extract(df[[sampleid]], "(?<=_)\\d+"),                # extract after "_" through digits
        levels = c("2", "4", "5", "7", "10", "12",
                   "1", "3", "6", "8", "9", "11")                 # order sites, NoRxF before RxF
      ),
      subsite = factor(
        str_extract(df[[sampleid]],"(?<=_)\\d+\\w"),              # extract after "_" through digits and one letter
      ),
      month = factor(
        str_extract(df[[sampleid]], "(\\d+)$"),                   # extract all digits from end of string
        levels = c("1", "7"),
        labels = c("1" = "January", "7" = "July")
      ),
      pair = factor(                                              # double-digit #'s first
        str_replace_all(site, c("10" = "PairY", "9" = "PairY",
                                "12" = "PairZ", "11" = "PairZ",
                                "2" = "PairT", "1" = "PairT",
                                "4" = "PairV", "3" = "PairV",
                                "5" = "PairW", "6" = "PairW",
                                "7" = "PairX", "8" = "PairX")),
      ),
      treatment = factor(                                         # double-digit #'s first
        str_replace_all(site, c("10" = "NoRxF", "9" = "RxF",
                                "12" = "NoRxF", "11" = "RxF",
                                "2" = "NoRxF", "1" = "RxF",
                                "4" = "NoRxF", "3" = "RxF",
                                "5" = "NoRxF", "6" = "RxF",
                                "7" = "NoRxF", "8" = "RxF")),
        levels = c("NoRxF", "RxF"),
        labels = c("Wildfire Only", "RxF + Wildfire")
      ),
      tmntmonth = factor(                                         # combine tmnt and month
        paste0(treatment, ", ", month),
        levels = c("Wildfire Only, January", "Wildfire Only, July",
                   "RxF + Wildfire, January", "RxF + Wildfire, July")
      )
    )
}

## Load in rarefied data
rar_tbl <- read.delim("Data/feat_freq_rarefied.tsv", sep = "\t", check.names = FALSE, skip = 1) |>
  as.data.frame() |>
  rename_with(~ paste0("sample_", .x, recycle0 = TRUE)) |>            # rename columns to not begin w/ integer
  rename(otu = "sample_#OTU ID") |>                                   # rename OTU column to OTU
  pivot_longer(-otu, values_to = "obs", names_to = "sample") |>       # make tidy with one row per OTU-Sample
  select(sample, otu, obs) |>                                            # re-order desired columns
  sample_lookup("sample")
glimpse(rar_tbl)
length(unique(rar_tbl$otu)) # 1197 OTU, rarefied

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


#----------------------------------------------------------------------------------------------------------------------#
#-------------------------------------------- CALCULATE DIVERSITY INDEXES ---------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Make OTU div index tbl (w/ rabnd and diversity indexes)
lifestyles <- unique(trait_tbl$primary_lifestyle)[c(1, 3, 7:9, 11:19)]  # list undesirable lifestyles
smpl_otu_div <- rar_tbl |>                                      # tbl w/ obs per OTU within each smpl
  left_join(trait_tbl, by = "otu") |>
  filter(!primary_lifestyle %in% lifestyles) |>
  mutate(.by = c(sample),                                       # calc per whole smpl
         smpl.abnd = sum(obs),                                  # total obs per smpl
         smpl.rich = specnumber(obs),                           # no of unique OTU per smpl
         smpl.shan = diversity(obs, index = "shannon"),         # Shannon diversity per smpl
         smpl.simp = diversity(obs, index = "simpson"),         # Simpson diversity per smpl
         smpl.insimp = diversity(obs, index = "invsimpson")) |> # 1/Simpson per smpl
  mutate(smpl.rabnd = (obs / smpl.abnd) * 100) |>               # rel abnd (%) of each OTU within each smpl
  sample_lookup("sample") |>                                    # add metadata
  select(sample, otu, obs, smpl.abnd, smpl.rabnd, smpl.rich,
         smpl.shan, smpl.simp, smpl.insimp, subsite,
         site, pair, treatment, month, tmntmonth) |>            # re-order desired columns
  arrange(otu)                                                  # order dataset by otu
glimpse(smpl_otu_div)


#----------------------------------------------------------------------------------------------------------------------#
#--------------------------------------------- OTU SPECIES INDICATOR ANALYSIS ---------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Get matrix and metadata for multipatt()
otu_mat <- smpl_otu_div |>
  left_join(trait_tbl, by = "otu") |>
  select(sample, otu, obs) |> 
  pivot_wider(names_from = "otu", values_from = "obs") |> 
  column_to_rownames("sample")
otu_mat[1:5, 1:2] # peek at matrix

## Get vector of one tmntmonth per sample
tmntmonth <- smpl_otu_div |> 
    distinct(sample, tmntmonth) |>
    arrange(sample) |>
    pull(tmntmonth)

## Run multipatt indicator analysis
ind <- multipatt(otu_mat,
                 tmntmonth, 
                 func = "IndVal.g",
                 control = how(nperm = 999))
summary(ind)

## Extract significant OTU/taxa
pvals <- ind$sign$p.value                                 # list of p values
sig_mask <- pvals < 0.05                                  # sig threshold
sig_otus <- rownames(ind$sign)[sig_mask]                  # otus meet threshold
sig_results <- data.frame(otu = sig_otus,                 # combine otus & pvals into df
                          stat = ind$sign$stat[sig_mask],
                          p.value = pvals[sig_mask],
                          stringsAsFactors = FALSE)

## Add significant groups to df
sig_cols <- grep("^s\\.", colnames(ind$sign), value = TRUE)     # get groups w/ sig results
sig_results$groups <- sapply(1:nrow(sig_results), function(i) { # extract per row of sig otus/taxa
  otu_name <- sig_results$otu[i]
  otu_vals <- ind$sign[otu_name, sig_cols]
  sig_groups <- sig_cols[!is.na(otu_vals) & otu_vals == 1]
  paste(sig_groups, collapse = " | ")                           # add "|" between combo groups
})
sig_results$groups <- gsub("s\\.", "", sig_results$groups)      # remove "s." from labels
sig_results <- sig_results[!is.na(sig_results$p.value), ] |>    # remove NAs
  arrange(p.value)                                              # arrange by most significant
glimpse(sig_results)

## Add taxa/function to df
sig_taxa <- sig_results |>
  left_join(trait_tbl, by = "otu") |>
  mutate(groups = str_replace_all(groups, c("Wildfire Only, January \\| RxF \\+ Wildfire, January" = "January",
                                            "RxF \\+ Wildfire, January \\| Wildfire Only, January" = "January",
                                            "RxF \\+ Wildfire, January \\| RxF \\+ Wildfire, July" = "RxF + Wildfire",
                                            "RxF \\+ Wildfire, July \\| RxF \\+ Wildfire, January" = "RxF + Wildfire",
                                            "Wildfire Only, July \\| RxF \\+ Wildfire, July" = "July",
                                            "RxF \\+ Wildfire, July \\| Wildfire Only, July" = "July",
                                            "Wildfire Only, January \\| Wildfire Only, July" = "Wildfire Only",
                                            "Wildfire Only, July \\| Wildfire Only, January" = "Wildfire Only")))
glimpse(sig_taxa, n = 10)
unique(sig_taxa$groups)
nrow(sig_taxa)

## Summarize into table
summary_df <- sig_results |>
  group_by(groups) |>
  summarize(n_otus = n(),
            mean_stat = mean(stat),
            min_p = min(p.value),
            max_p = max(p.value),
            .groups = "drop") |>
  arrange(desc(groups))
print(summary_df)

## View genus counts per group
plt_type <- "brchrt"
metric <- "Indicator "
subject <- "Saprotroph and ECM Genus "
design <- "Genus "
plttit <- paste0(metric, subject, "by Group\n")  
ggplot(sig_taxa, aes(x = fct_infreq(groups), fill = as.factor(genus))) +
  geom_bar() +
  labs(title = plttit,
       x = "Treatment-Time Group\n",
       y = "Genus Count",
       fill = "Genus") +
  theme_minimal() +
  coord_flip() +
  theme(axis.text.y = element_text(angle = 10, hjust = 1))
ggsave(paste0("figures/",
              str_replace_all(metric, c(" and" = "", " " = "_")),
              str_replace_all(subject, c(" and" = "", " " = "_")),
              str_replace_all(design, c(" and" = "", " " = "_")),
              plt_type, ".png"))

## View proportional genus per group
ggplot(sig_taxa, aes(x = groups, fill = genus)) +
  geom_bar(position = "fill") +
  labs(title = "Proportion of Indicator Genus by Group",
       x = "Treatment-Time Group\n",
       y = "Proportion of Genus",
       fill = "Genus") +
  theme_minimal() +
  coord_flip() +
  theme(axis.text.y = element_text(angle = 10, hjust = 1))

## View genus counts per group
plt_type <- "brchrt"
metric <- "Indicator "
subject <- "Saprotroph and ECM Genus "
design <- "Function "
plttit <- paste0(metric, subject, "by Group\n")  
ggplot(sig_taxa, aes(x = fct_infreq(groups), fill = primary_lifestyle)) +
  geom_bar() +
  labs(title = plttit,
       x = "Treatment-Time Group\n",
       y = "Genus Count",
       fill = "Function") +
  theme_minimal() +
  coord_flip() +
  scale_fill_brewer(palette = "Dark2") +  # Set3 has 12 colors
  theme(axis.text.y = element_text(angle = 10, hjust = 1))
ggsave(paste0("figures/",
              str_replace_all(metric, c(" and" = "", " " = "_")),
              str_replace_all(subject, c(" and" = "", " " = "_")),
              str_replace_all(design, c(" and" = "", " " = "_")),
              plt_type, ".png"))

#----------------------------------------------------------------------------------------------------------------------#
#--------------------------------------------- OTU SPECIES INDICATOR ANALYSIS ---------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Get matrix and metadata for multipatt()
tax_mat <- smpl_otu_div |>
  summarize(.by = c(sample, month, treatment, taxonomy), obs = sum(obs)) |>
  select(sample, taxonomy, obs) |>
  pivot_wider(names_from = "taxonomy", values_from = "obs") |> 
  column_to_rownames("sample")
tax_mat[1:5, 1:2] # peek at matrix

## Get vector of one tmntmonth per sample
tmntmonth <- smpl_otu_div |> 
    distinct(sample, tmntmonth) |>
    arrange(sample) |>
    pull(tmntmonth)

## Run multipatt indicator analysis
ind <- multipatt(tax_mat,
                 tmntmonth, 
                 func = "IndVal.g",
                 control = how(nperm = 999))
summary(ind)

## Extract significant OTU/taxa
pvals <- ind$sign$p.value                                 # list of p values
sig_mask <- pvals < 0.05                                  # sig threshold
sig_otus <- rownames(ind$sign)[sig_mask]                  # otus meet threshold
sig_results <- data.frame(otu = sig_otus,                 # combine otus & pvals into df
                          stat = ind$sign$stat[sig_mask],
                          p.value = pvals[sig_mask],
                          stringsAsFactors = FALSE)

## Add significant groups to df
sig_cols <- grep("^s\\.", colnames(ind$sign), value = TRUE)     # get groups w/ sig results
sig_results$groups <- sapply(1:nrow(sig_results), function(i) { # extract per row of sig otus/taxa
  otu_name <- sig_results$otu[i]
  otu_vals <- ind$sign[otu_name, sig_cols]
  sig_groups <- sig_cols[!is.na(otu_vals) & otu_vals == 1]
  paste(sig_groups, collapse = " | ")                           # add "|" between combo groups
})
sig_results$groups <- gsub("s\\.", "", sig_results$groups)      # remove "s." from labels
sig_results <- sig_results[!is.na(sig_results$p.value), ] |>    # remove NAs
  arrange(p.value)                                              # arrange by most significant
glimpse(sig_results)

## Summarize into table
summary_df <- sig_results |>
  group_by(groups) |>
  summarize(
    n_otus = n(),
    mean_stat = mean(stat),
    min_p = min(p.value),
    max_p = max(p.value),
    .groups = "drop"
  ) |>
  mutate(groups = str_replace_all(groups, "Wildfire Only, January \\| RxF \\+ Wildfire, January", "January"),
         groups = str_replace_all(groups, "RxF \\+ Wildfire, January \\| RxF \\+ Wildfire, July", "RxF + Wildfire")) |>
  arrange(desc(groups))
print(summary_df)

## View genus counts per group
ggplot(sig_taxa, aes(x = fct_infreq(groups), fill = genus)) +
  geom_bar() +
  labs(
    title = "Indicator Genus by Group",
    x = "Treatment-Time Group",
    y = "Genus Count",
    fill = NULL
  ) +
  theme_minimal() +
  coord_flip()
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

## View proportional genus per group
ggplot(sig_taxa, aes(x = groups, fill = genus)) +
  geom_bar(position = "fill") +
  labs(
    title = "Proportion of Indicator Genus by Group",
    x = "Treatment-Time Group",
    y = "Proportion of Genus",
    fill = NULL
  ) +
  theme_minimal() +
  coord_flip() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


# ## Extract taxa from taxonomy
# taxon_code <- "g"
# taxon_name <- function(taxon_code) {
#   if (taxon_code == "s") {
#     return("Species")
#   } else if (taxon_code == "g") {
#     return("Genus")
#   } else if (taxon_code == "f") {
#     return("Family")
#   } else if (taxon_code == "o") {
#     return("Order")
#   } else if (taxon_code == "c") {
#     return("Class")
#   } else if (taxon_code == "p") {
#     return("Phylum")
#   } else {
#     return("Kingdom")
#   }
# }

# taxa_levels <- c("k", "p", "c", "o", "f", "g", "s")
# for (t in taxa_levels) {

#   taxon <- taxon_name(t)

#   sig_tax <- sig_tax |> 
#     mutate(!!taxon := str_extract(taxonomy, paste0("(?<=", t, "__)[^;]+")))

# }
# rm(list = c("taxon", "t", "taxa_levels"), envir = .GlobalEnv)