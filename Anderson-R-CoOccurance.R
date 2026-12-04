# KAT ANDERSON OTU ANALYSIS WITH R
# Last updated 2026:

#----------------------------------------------------------------------------------------------------------------------#
#------------------------------------------------- PREPPING WORKSPACE -------------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Install/load packages
#install.packages("tidyverse")
#install.packages("phyloseq")
#devtools::install_github("r-lib/conflicted")
# if (!requireNamespace("BiocManager", quietly=TRUE))
#     install.packages("BiocManager")
# BiocManager::install("phyloseq")
library(phyloseq)       # 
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
freq_tbl <- read.delim("Data/feat_freq_rarefied.tsv", sep = "\t", check.names = FALSE, skip = 1) |>
  as.data.frame() |>
  rename_with(~ paste0("sample_", .x, recycle0 = TRUE)) |>            # rename columns to not begin w/ integer
  rename(otu = "sample_#OTU ID")                                    # rename OTU column to OTU
glimpse(freq_tbl)


#----------------------------------------------------------------------------------------------------------------------#
#----------------------------------------------- CO-OCCURANCE NETWORKS ------------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#
library(corrplot)
library(igraph)
library(Hmisc)
library(ggraph)
library(netcutter)
library(ggClusterNet)
library(igraph)

## Filter out rare OTUs
# Keep OTUs present in at least 10% of samples
otu_keep <- freq_tbl |>
  mutate_if(is.numeric, ~1 * (. != 0)) |>
  pivot_longer(-otu, values_to = "smps", names_to = "sample") |>
  summarize(.by = otu, smps = sum(smps)) |>
  filter(smps > (0.1 * (length(names(freq_tbl)) - 1)))  # 132 unique OTU
otu_filt <- freq_tbl |>
  pivot_longer(-otu, values_to = "obs", names_to = "sample") |>
  sample_lookup("sample") |>
  left_join(trait_tbl, by = "otu") |>  # 1197 unique OTU
  filter(otu %in% otu_keep$otu)

## Add pseudocount to handle zeros
otu_pseudo <- transform_sample_counts(otu_filt, function(x) log(x + 1))

## Calculate Correlation Matrix
cor_mat <- cor(as.matrix(otu_clr), method = "spearman")

## Convert to p-values to test significance of each correlation
rcorr_result <- rcorr(as.matrix(otu_clr), type = "spearman")
cor_mat <- rcorr_result$r
p_mat <- rcorr_result$P

## Keep correlations with |r| > 0.6 and adjusted p < 0.01
p_adj <- p.adjust(p_mat[upper.tri(p_mat)], method = "BH")
# Create adjacency matrix
adj_mat <- matrix(0, nrow = ncol(otu_clr), ncol = ncol(otu_clr))
adj_mat[upper.tri(adj_mat)] <- ifelse(p_mat[upper.tri(p_mat)] < 0.01 & abs(cor_mat[upper.tri(cor_mat)]) > 0.6, 1, 0)
adj_mat[lower.tri(adj_mat)] <- t(adj_mat)[lower.tri(adj_mat)]
diag(adj_mat) <- 0

## Graph
g <- graph_from_adjacency_matrix(adj_mat, mode = "undirected", weighted = TRUE)

## Remove self-loops and isolate nodes
g <- simplify(g)
g <- delete.vertices(g, degree(g) == 0)

## Calculate network metrics
degree <- degree(g)
betweenness <- betweenness(g)
closeness <- closeness(g)

## Add node attributes
V(g)$degree <- degree
V(g)$betweenness <- betweenness

## Graph network
ggraph(g, layout = "fr") +
  geom_edge_link(aes(edge_width = weight, edge_color = weight), alpha = 0.5) +
  geom_node_point(aes(size = degree, color = degree)) +
  geom_node_text(aes(label = name), repel = TRUE, size = 2) +
  scale_edge_width(range = c(0.1, 2)) +
  theme_void() +
  theme(legend.position = "right")

## Find modules based on edge weights
nc_result <- netcutter(adj_mat,
                       min_size = 5,
                       max_size = 50,
                       n_iter = 100)
modules <- nc_result$modules

## Plot each module as a subgraph
for (i in 1:length(modules)) {
  sub_g <- induced_subgraph(g, modules[[i]])
  ggraph(sub_g, layout = "fr") +
    geom_edge_link() +
    geom_node_point() +
    ggtitle(paste("Module", i))
}

## Cluster nodes
clusters <- cluster_louvain(g)
V(g)$cluster <- membership(clusters)

## Convert igraph to data frame
edge_df <- as_data_frame(g, what = "edges")
node_df <- as_data_frame(g, what = "vertices")

## Add cluster info
node_df$cluster <- V(g)$cluster

## Graph clusters
ggClusterNet(edge_df = edge_df,
             node_df = node_df,
             node_size = "degree",
             edge_width = "weight",
             node_color = "cluster",
             layout = "fr")

## Get network metrics
network_metrics <- data.frame(num_nodes = vcount(g),
                              num_edges = ecount(g),
                              density = edge_density(g),
                              average_degree = mean(degree(g)),
                              clustering_coefficient = transitivity(g))

## Identify Hub Taxa
hub_taxa <- V(g)[degree(g) > quantile(degree(g), 0.9)] # Top 10%
print(hub_taxa$name)

## Build separate networks for RxF and Wildfire
# compare density and clustering coefficient

