# KAT ANDERSON OTU ANALYSIS WITH R
# Last updated 2026: 

#----------------------------------------------------------------------------------------------------------------------#
#------------------------------------------------- PREPPING WORKSPACE -------------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Install/load packages
#devtools::install_github("r-lib/conflicted")
#install.packages("tidyverse")
#install.packages("vegan")
#install.packages("spdep")
#install.packages("sfdep")
library(conflicted)     					# detect conflicting packages
library(vegan)          					# microbio diversity
library(sfdep)										# spatial autocorrelation
library(spdep)										# spatial autocorrelation
library(sp)												# spatial autocorrelation
library(tidyverse)      					# LOAD LIBRARY LAST TO PREVENT MASKING OF FUNCTIONS
conflicts_prefer(dplyr::select,		# Default choise for conflicting functions
								 dplyr::filter,
								 dplyr::summarize,
								 .quiet = T)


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


#----------------------------------------------------------------------------------------------------------------------#
#-------------------------------------------- CALCULATE DIVERSITY INDEXES ---------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Make OTU div index tbl (w/ rabnd and diversity indexes)
smpl_otu_div <- rar_tbl |>                                      # tbl w/ obs per OTU within each smpl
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

## Make per OTU within each site tbl (rel abund)
site_rabnd_tbl <- smpl_otu_div |>                 # start with per-sample OTU table
  summarize(.by = c(otu, site, pair, treatment,   # calc per OTU per smp
                    month, tmntmonth),            
            obs = sum(obs),                       # obs per OTU per site
            mn.smpl.rabnd = mean(smpl.rabnd)) |>  # mean rel abnd (%) of each OTU within each site (over sample)
  mutate(.by = c(site, pair, treatment,           # calc per whole site
                 month, tmntmonth),
         site.abnd = sum(obs)) |>                 # total obs per site
  mutate(site.rabnd = (obs / site.abnd) * 100) |> # rel abnd (%) of each OTU within each site
  select(site, otu, obs, site.abnd, site.rabnd,
         mn.smpl.rabnd, pair, treatment, month,
         tmntmonth) |>                            # re-order desired columns
  arrange(otu)                                    # order dataset by OTU
glimpse(site_rabnd_tbl)

#----------------------------------------------------------------------------------------------------------------------#
#--------------------------------------- SPATIAL AUTOCORRELATION BETWEEN SITES ----------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Upload site coordinates
site_coords_df <- as.data.frame(read.delim("Data/SiteCoords.txt", sep = "\t", check.names = FALSE))  
names(site_coords_df) <- c("site", "lat", "lon")

## Make SpatialPointsDataFrame
coords_mat <- as.matrix(site_coords_df[, c("lon", "lat")])
coords_sp <- site_coords_df
coordinates(coords_sp) <- ~lon + lat
summary(coords_sp)

## Determine nearest neighbors of sites
nb <- dnearneigh(coords_mat, d1 = 0, d2 = .08, longlat = TRUE)  # provide window of neighborhood in km
listw <- nb2listw(nb, style = "W")
sapply(nb, function(x) site_coords_df$site[x])

## Perform Moran's 1 test on diversity indexes
mor_div <- site_rabnd_tbl |>
  summarize(.by = site, shannon = diversity(obs, index = "shannon"))
moran.test(mor_div$shannon, listw)
mor_div <- site_rabnd_tbl |>
  summarize(.by = site, richness = specnumber(obs))
moran.test(mor_div$richness, listw)
mor_div <- site_rabnd_tbl |>
  summarize(.by = site, abundance = sum(obs))
moran.test(mor_div$abundance, listw)

## Create relative abundance matrix
abnd_mat <- smpl_otu_div |>                       # start with per-sample OTU table
  summarize(.by = c(otu, site),
            obs = sum(obs)) |>                    # sum observations of each OTU per site
  mutate(.by = c(site),
         site.abnd = sum(obs)) |>                 # calculate total site abundance
  mutate(site.rabnd = (obs / site.abnd) * 100) |> # rel abnd (%) of each OTU within each site
  select(-site.abnd, -obs) |>
  pivot_wider(names_from = "otu",
              values_from = "site.rabnd",
              values_fill = 0) |>                 # generate matrix table of rel abundance
  column_to_rownames("site") |>                   # make the sample id the rownames
  as.matrix()
abnd_mat[1:12, 1:2]

## Perform Mantel test on spatial and bray distance matrices
spatial_dist <- dist(site_coords_df[, c("lon", "lat")])   # spatial distance matrix
bray <- vegdist(abnd_mat, method = "bray")                # bray distance matrix
mantel(bray, spatial_dist, permutations = 999)

## NOTE:
# Moran’s I on alpha diversity metrics did not detect spatial autocorrelation between/across paired sites
# Mantel tests on beta diversity did not detect spatial autocorrelation between/across paired sites.
# No significant spatial structure was detected (all p > 0.05), supporting treatment of sites as statistically
# independent with respect to fungal diversity and community composition.