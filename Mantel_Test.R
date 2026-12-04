# 1. Bray-Curtis Dissimilarity Matrix
bray_dist <- vegdist(comm_mat, method = "bray")

# 2. Temporal Distance Matrix
# Create a matrix where 1 = different months, 0 = same month
temporal_dist <- as.matrix(dist(meta$month))
temporal_dist[temporal_dist > 0] <- 1 # Binary: same vs different time

# 3. Mantel Test
mantel_result <- mantel(bray_dist, temporal_dist, permutations = 9999)
print(mantel_result)






# Subset by treatment
wfo <- comm_mat[meta$treatment == "Wildfire Only", ]
meta_wfo <- meta[meta$treatment == "Wildfire Only", ]

rxw <- comm_mat[meta$treatment == "RxF + Wildfire", ]
meta_rxw <- meta[meta$treatment == "RxF + Wildfire", ]

# Mantel for Wildfire Only
mantel_wfo <- mantel(vegdist(wfo, method = "bray"), 
                     as.matrix(dist(meta_wfo$month)) > 0, 
                     permutations = 9999)

# Mantel for RxF + Wildfire
mantel_rxw <- mantel(vegdist(rxw, method = "bray"), 
                     as.matrix(dist(meta_rxw$month)) > 0, 
                     permutations = 9999)

print(mantel_wfo)
print(mantel_rxw)




# Create distance matrices
treat_dist <- as.matrix(dist(meta$treatment)) # 0 if same, 1 if different
time_dist <- as.matrix(dist(meta$month))      # 0 if same, 1 if different
pair_dist <- as.matrix(dist(meta$pair))       # Control for pairing

# MRM
mrm_result <- mrm(bray_dist ~ treat_dist + time_dist + pair_dist, 
                  permutations = 9999)
print(mrm_result)
