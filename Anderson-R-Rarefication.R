# KAT ANDERSON OTU ANALYSIS WITH R
# Last updated 2026: 

#----------------------------------------------------------------------------------------------------------------------#
#------------------------------------------------- PREPPING WORKSPACE -------------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Install/load packages
#install.packages("tidyverse")
#install.packages("vegan")
#install.packages("parrallel")
#devtools::install_github("r-lib/conflicted")
library(conflicted)     # detect conflicting packages
library(vegan)          # microbio diversity
library(parallel)       # parallel processing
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
#------------------------------------------------- ALPHA RAREFACTION --------------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Load in data
frq_tbl <- read.delim("Data/feat_freq_taxonomy.tsv", sep = "\t", check.names = FALSE, skip = 1) |>
  as.data.frame() |>
  rename_with(~ paste0("sample_", .x, recycle0 = TRUE)) |>                  # rename columns to not begin w/ integer
  rename(otu = "sample_#OTU ID", taxonomy = "sample_taxonomy") |>          # rename OTU column to OTU
  pivot_longer(-c(otu, taxonomy),
               values_to = "obs",
               names_to = "sample") |>  # make tidy with one row per OTU-Sample
  select(sample, otu, taxonomy, obs)
frq_tbl
length(unique(frq_tbl$otu)) # 2619 OTU

## Make unrarefied, per-OTU sample tbl
smpl_otu_unrar <- frq_tbl |>                                      # tbl w/ obs per OTU within each smpl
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
glimpse(smpl_otu_unrar)

## Filter out low-abundance OTUs (those less than 10% of their maximum)
smpl_otu_filt <- smpl_otu_unrar |>
  mutate(.by = otu,
         max.count = max(obs),
         thresh = max.count * 0.001) |>  # 0.1% of max
  filter(obs >= thresh) |>
  select(-max.count, -thresh)

## Filter OTUs that appear in <3 samples or have <10 reads
min_smpl <- 3
min_obs <- 10
smpl_otu_filt <- smpl_otu_filt |>
  mutate(.by = otu,
        prvlnc = length(obs != 0)) |>
  filter(prvlnc >= min_smpl) |>
  filter(obs >= min_obs) |>
  select(-prvlnc)

## Filter out OTUs with less than 0.1% relative abundance
min_rabnd <- 0.001 * 100
smpl_otu_filt <- smpl_otu_filt |>
  filter(smpl.rabnd >= min_rabnd)
otu_matrix <- smpl_otu_filt |>
  select(sample, otu, obs) |>
  pivot_wider(
    names_from = otu,
    values_from = obs,
    values_fill = 0
  ) |>
  column_to_rownames(var = "sample")

## Determine diversity as a function of sampling depth
cl <- makeCluster(detectCores() - 1)                            # use cluster for parallel computation
clusterExport(cl, c("otu_matrix"))                              # export workspace object to cluster
clusterEvalQ(cl, library(vegan))                                # load vegan package on workers

min_depth <- min(colSums(otu_matrix))                           # define min sampling depth
max_depth <- 5000                                               # provide max sampling depth
depths <- seq(min_depth, max_depth, by = 50)                    # produce depths and steps
n_iter <- 100                                                   # subsample this many times per depth per sample

alpha_data <- lapply(seq_len(nrow(otu_matrix)), function(s) {   # calc diversity at each depth per sample
  sample_counts <- unname(as.numeric(otu_matrix[s, ]))          # get obs per OTU within sample
  results <- vector("list", length(depths))                     # allocate list to hold df per depth
  for (i in seq_along(depths)) {                                # subsample and calculate diversity
    d <- depths[i]
    if (d > sum(sample_counts)) {                               # NA if depth exceeds sample reads
      results[[i]] <- data.frame(
        sample = rownames(otu_matrix)[s],
        depth = d,
        richness = NA,
        shannon = NA,
        simpson = NA
      )
      next                                                      # skip to next depth
    }
    non_zero_idx <- which(sample_counts > 0)                    # find non-zero OTUs
    n_nonzero <- length(non_zero_idx)                           # number of non-zero OTUs
    if (n_nonzero == 0) {                                       # NA if no OTUs
      results[[i]] <- data.frame(
        sample = rownames(otu_matrix)[s],
        depth = d,
        richness = NA,
        shannon = NA,
        simpson = NA
      )
      next                                                      # skip to next depth
    }
    probs <- sample_counts[non_zero_idx] / sum(sample_counts[non_zero_idx])       # probabilities sum to 1
    rich_vals <- numeric(n_iter)                                # Monte Carlo, average over many times
    shan_vals <- numeric(n_iter)
    simp_vals <- numeric(n_iter)
    for (j in seq_len(n_iter)) {                                                    # iterate over Monte Carlo draws
      subsample_pos <- sample.int(n_nonzero, d, prob = probs, replace = TRUE)       # subsample 'd' reads WITH replacement from non-zero OTUs
      rich_vals[j] <- length(unique(subsample_pos))                                 # count unique OTUs in this read draw
      subsample_counts <- table(factor(subsample_pos, levels = seq_len(n_nonzero))) # reconstruct count vector from read draws for Shannon/Simpson
      subsample_counts <- as.numeric(subsample_counts)
      shan_vals[j] <- diversity(subsample_counts, index = "shannon")
      simp_vals[j] <- diversity(subsample_counts, index = "simpson")
    }
    results[[i]] <- data.frame(                                 # return averaged alpha diversity metrics
      sample = rownames(otu_matrix)[s],
      depth = d,
      richness = mean(rich_vals),                               # expected richness (Monte Carlo average)
      shannon = mean(shan_vals),                                # expected Shannon (Monte Carlo average)
      simpson = mean(simp_vals)                                 # expected Simpson (Monte Carlo average)
    )
  }
  do.call(rbind, results)                                       # combine depth, diversities, and sample
})
alpha_df <- bind_rows(alpha_data)

samples_lost <- sapply(depths, function(d) {                    # count samples lost at each depth
  sum(rowSums(otu_matrix) < d)                                  # samples with fewer reads than depth
})
samples_remaining <- nrow(otu_matrix) - samples_lost            # samples retained at each depth
smpl_loss_df <- data.frame(depth = depths,
                           samples_lost = samples_lost,
                           samples_remaining = samples_remaining)

threshold_10pct <- nrow(otu_matrix) * 0.1                                 # 10% of total samples
loss_10pct_idx <- which(smpl_loss_df$samples_lost >= threshold_10pct)[1]  # first depth at/above 10%
depth_10pct <- smpl_loss_df$depth[loss_10pct_idx]                         # corresponding depth value

threshold_25pct <- nrow(otu_matrix) * 0.25                                # 25% of total samples
loss_25pct_idx <- which(smpl_loss_df$samples_lost >= threshold_25pct)[1]  # first depth at/above 25%
depth_25pct <- smpl_loss_df$depth[loss_25pct_idx]                         # corresponding depth value

threshold_50pct <- nrow(otu_matrix) * 0.50                                # 50% of total samples
loss_50pct_idx <- which(smpl_loss_df$samples_lost >= threshold_50pct)[1]  # first depth at/above 50%
depth_50pct <- smpl_loss_df$depth[loss_50pct_idx]                         # corresponding depth value

features_detected <- sapply(depths, function(d) {               # avg OTUs detected per sample at each depth
  per_sample_detected <- sapply(1:nrow(otu_matrix), function(s) {
    sample_counts <- otu_matrix[s, ]
    non_zero_idx <- which(sample_counts > 0)
    n_nonzero <- length(non_zero_idx)
    if (n_nonzero == 0) return(0)
    probs <- sample_counts[non_zero_idx] / sum(sample_counts[non_zero_idx])
    detected_counts <- sapply(1:n_iter, function(j) {
      subsample_pos <- sample.int(n_nonzero, d, prob = probs, replace = TRUE)
      length(unique(subsample_pos))
    })
    mean(detected_counts)                                       # avg detected OTUs across iterations
  })
  mean(per_sample_detected)                                     # avg OTUs detected per sample
})
total_unique_otus <- sum(colSums(otu_matrix > 0) > 0)  # count OTUs present in at least one sample
features_lost <- total_unique_otus - features_detected   # total non-zero OTUs - detected
otu_loss_df <- data.frame(depth = depths,                       # total OTUs - lost
                          features_lost = features_lost,
                          features_detected = features_detected)

## Function to find depth where slope becomes negligible
find_plateau <- function(depths, values, step = 10, threshold = 0.01, window = 3) {
  slopes <- diff(values) / step                   # calculate slopes between consecutive points
  n <- length(slopes)
  avg_slopes <- numeric(n)                        # avg abs slope over preceeding 'window'
  for (i in 1:n) {                                # look at current and the previous (window-1) slopes
    start_idx <- max(1, i - window + 1)
    end_idx <- i
    avg_slopes[i] <- mean(abs(slopes[start_idx:end_idx]))
  }
  rel_slopes <- avg_slopes / (values[-1] + 1e-10) # slopes[i] corresponds to the segment ending at values[i+1]
  plateau_idx <- which(rel_slopes < threshold)[1] # find first point where average relative slope drops below threshold
  if (!is.na(plateau_idx)) {
    return(depths[plateau_idx + 1])               # return depth at plateau point
  } else {
    return(max(depths))                           # no plateau found, return max depth
  }
}

## Find plateau for diversity metrics
all_plateaus <- list()
for (metric in c("richness", "shannon", "simpson")) {
  metric_df <- alpha_df |> select(sample, depth, any_of(metric))
  
  sample_plateaus <- sapply(unique(metric_df$sample), function(samp) {
    sample_data <- metric_df |> filter(sample == samp) |> arrange(depth)
    if (nrow(sample_data) < 3) return(NA)
    find_plateau(sample_data$depth,
                 sample_data[[metric]],
                 step = 50,
                 threshold = 0.001,
                 window = 3)
  })
  all_plateaus[[metric]] <- sort(unique(sample_plateaus))
  n <- length(all_plateaus[[metric]])
  all_plateaus[[metric]] <- max(all_plateaus[[metric]][1:n-1])
}
plateaus_df <- all_plateaus |>                                         # alpha diversity rarefaction curves
as.data.frame() |>
  pivot_longer(c(richness, shannon, simpson),
               names_to = "metric", values_to = "plateau")
plateau <- max(plateaus_df$plateau)

## Graph diversity as a function of sampling depth
# Panel 1: Alpha diversity rarefaction curves with plateau line
div_plot <- alpha_df |>
  pivot_longer(c(richness, shannon, simpson),
               names_to = "metric", values_to = "value") |>
  filter(!is.na(value)) |>
  ggplot(aes(x = depth, y = value, group = sample)) +
  geom_line(alpha = 0.1, color = "gray") +
  geom_line(linewidth = 0.3, color = "steelblue") +
  facet_wrap(~ metric, scales = "free_y") +
  geom_vline(xintercept = plateau, linetype = "dotted",
             color = "red", linewidth = 0.8) +
  annotate("text", x = plateau, y = Inf,
           label = paste0("Plateau at depth = ", plateau),
           hjust = -0.1, vjust = 1.5, size = 3, color = "red") +
  labs(x = "Sequencing Depth (reads)",
       y = "Alpha Diversity",
       title = "Expected Alpha Diversity") +
  theme_classic()

smpl_plot <- smpl_loss_df |>                                         # samples lost vs retained
  ggplot(aes(x = depth, y = count, color = status)) +
  geom_line(aes(y = samples_lost, color = "samples_lost"), linewidth = 1) +
  geom_line(aes(y = samples_remaining, color = "samples_remaining"), linewidth = 1) +
  scale_color_manual(values = c("samples_lost" = "red", "samples_remaining" = "green")) +
  geom_vline(xintercept = depth_10pct, linetype = "dashed", color = "black", linewidth = 0.8) +
  annotate("text", x = depth_10pct+20, y = -50,
           label = paste0("10% loss at depth = ", depth_10pct),
           hjust = -0.1, vjust = 1.2, size = 3) +
  geom_vline(xintercept = depth_25pct, linetype = "dashed", color = "black", linewidth = 0.8) +
  annotate("text", x = depth_25pct+20, y = -50,
           label = paste0("25% loss at depth = ", depth_25pct),
           hjust = -0.1, vjust = -1.2, size = 3) +
  geom_vline(xintercept = depth_50pct, linetype = "dashed", color = "black", linewidth = 0.8) +
  annotate("text", x = depth_50pct+10, y = -50,
           label = paste0("50% loss at depth = ", depth_50pct),
           hjust = -0.1, vjust = -1.2, size = 3) +
  labs(x = "Sequencing Depth (reads)",
       y = "Number of Samples",
       title = "Samples Lost vs Retained") +
  theme_classic()

otu_plot <- otu_loss_df |>
  pivot_longer(c(features_lost, features_detected),
               names_to = "status", values_to = "count") |>
  ggplot(aes(x = depth, y = count, color = status)) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = c("features_lost" = "purple", "features_detected" = "green")) +
  labs(x = "Sequencing Depth (reads)",
       y = "Number of OTUs",
       title = "Features (OTUs) Lost vs Detected") +
  theme_classic()
  
mean_plot <- alpha_df |>                                      # mean richness with SD ribbon
  summarize(.by = depth,
            mean_richness = mean(richness, na.rm = TRUE),
            sd_richness = sd(richness, na.rm = TRUE)) |>
  ggplot(aes(x = depth, y = mean_richness)) +
  geom_ribbon(aes(ymin = mean_richness - sd_richness,
                  ymax = mean_richness + sd_richness),
              alpha = 0.2, fill = "steelblue") +
  geom_line(color = "steelblue", linewidth = 1) +
  labs(x = "Sequencing Depth (reads)",
       y = "Expected Richness",
       title = "Mean Richness ± SD") +
  theme_classic()

metric <- "Alpha Rarefaction"
plt_type <- "lngrph"
desgn <- paste(max_depth)

(div_plot / smpl_plot) / (otu_plot / mean_plot) +
  plot_layout(heights = c(2, 1, 1))                           # combine plots

ggsave(paste0("figures/", str_replace_all(metric, " ", "_"), "_", plt_type, "_", desgn, ".png"),
  width = 9, height = 11, dpi = 300, bg = "white")

stopCluster(cl)                                               # stop cluster

## Rarify and save df
otu_matrix <- smpl_otu_filt |>
  select(sample, otu, obs) |>
  pivot_wider(
    names_from = otu,
    values_from = obs,
    values_fill = 0
  ) |>
  column_to_rownames(var = "sample") |>
  as.matrix()
otu_matrix <- otu_matrix[rowSums(otu_matrix) >= 2000, ] |>
  rrarefy(sample = 2000) |>
  as.data.frame() |>
  rownames_to_column(var = "sample")
rarified_tbl <- otu_matrix |>
  pivot_longer(-sample, names_to = "otu", values_to = "obs")
write.table(rarified_tbl, file="Data/feat_freq_rarefied_Rfilt.tsv", quote=FALSE, sep='\t')
