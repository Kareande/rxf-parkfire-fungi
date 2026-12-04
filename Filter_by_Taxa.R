

#----------------------------------------------------------------------------------------------------------------------#
#-------------------------------------------- CALCULATE DIVERSITY INDEXES ---------------------------------------------#
#----------------------------------------------------------------------------------------------------------------------#

## Choose taxa of interest (k, p, c, o, f, g, or s)
taxa_levels <- c("k", "p", "c", "o", "f", "g", "s")
taxon_code <- "g"

## Determine taxon based on code above
taxon_name <- function(taxon_code) {
  if (taxon_code == "s") {
    return("Species")
  } else if (taxon_code == "g") {
    return("Genus")
  } else if (taxon_code == "f") {
    return("Family")
  } else if (taxon_code == "o") {
    return("Order")
  } else if (taxon_code == "c") {
    return("Class")
  } else if (taxon_code == "p") {
    return("Phylum")
  } else {
    return("Kingdom")
  }
}

## Make taxonomy diversity index table (w/ rabnd and diversity indexes)
smpl_div <- rar_tbl |>                                          # tbl w/ obs per taxa within each sample
  left_join(frq_tbl, by = c("otu", "sample")) |>                # join taxonomy using otu and sample
  summarize(.by = -otu, obs = sum(obs)) |>
  mutate(.by = c(sample),                                       # calc per whole smpl
         smpl.abnd = sum(obs),                                  # total obs per smpl
         smpl.rich = specnumber(obs),                           # no of unique taxonomy per smpl
         smpl.shan = diversity(obs, index = "shannon"),         # Shannon diversity per smpl
         smpl.simp = diversity(obs, index = "simpson"),         # Simpson diversity per smpl
         smpl.insimp = diversity(obs, index = "invsimpson")) |> # 1/Simpson per smpl
  mutate(smpl.rabnd = (obs / smpl.abnd) * 100) |>               # rel abnd (%) of each taxonomy within each smpl
  sample_lookup("sample") |>                                    # add metadata
  select(sample, taxonomy, obs, smpl.abnd, smpl.rabnd, smpl.rich,
         smpl.shan, smpl.simp, smpl.insimp, subsite,
         site, pair, treatment, month, tmntmonth) |>            # re-order desired columns
  arrange(taxonomy)                                             # order dataset by taxonomy
glimpse(smpl_div)

## Extract each taxa to column
for (t in taxa_levels) {

  taxon <- taxon_name(t)

  smpl_div <- smpl_div |> 
    mutate(!!taxon := str_extract(taxonomy, paste0("(?<=", t, "__)[^;]+")))

}
rm(list = c("taxon", "t", "taxa_levels"), envir = .GlobalEnv)

## Collapse by taxa
regx <- paste0("(?<=", taxon_code, "__)[^;]+")
smpl_taxa_div <- smpl_div |> 
  mutate(taxa = str_extract(taxonomy, regx)) |>
  na.omit() |>
  summarize(.by = -taxonomy, obs = sum(obs)) |>
  select(sample, taxa, obs, smpl.abnd, smpl.rabnd, smpl.rich,
         smpl.shan, smpl.simp, smpl.insimp, subsite,
         site, pair, treatment, month, tmntmonth)
length(unique(smpl_taxa_div$taxa)) # 342 unique taxa
unique(sort(smpl_taxa_div$taxa))

## Make per OTU within each site tbl (rel abund)
site_rabnd_tbl <- smpl_taxa_div |>                 # start with per-sample OTU table
  summarize(.by = c(taxa, site, pair, treatment,   # calc per OTU per smp
                    month, tmntmonth),            
            obs = sum(obs),                       # obs per OTU per site
            mn.smpl.rabnd = mean(smpl.rabnd)) |>  # mean rel abnd (%) of each OTU within each site (over sample)
  mutate(.by = c(site, pair, treatment,           # calc per whole site
                 month, tmntmonth),
         site.abnd = sum(obs)) |>                 # total obs per site
  mutate(site.rabnd = (obs / site.abnd) * 100) |> # rel abnd (%) of each OTU within each site
  select(site, taxa, obs, site.abnd, site.rabnd,
         mn.smpl.rabnd, pair, treatment, month,
         tmntmonth) |>                            # re-order desired columns
  arrange(taxa)                                    # order dataset by OTU
glimpse(site_rabnd_tbl)

## Make per site table (H diversity indexes)
div_tbl <- smpl_taxa_div |>                                          # start with per-sample OTU table
  mutate(.by = c(taxa, site, pair, treatment,                        # calc per OTU per smp
                    month, tmntmonth),            
            obs = sum(obs)) |>                                      # obs per OTU per site     
  summarize(.by = c(site, pair, treatment,                          # calc per OTU per smp
                    month, tmntmonth),
            site.abnd = sum(obs),                                   # total obs per site
            site.rich = specnumber(obs),                            # no of unique OTU per site
            mn.smpl.rich = mean(smpl.rich),
            site.shan = diversity(obs, index = "shannon"),          # Shannon diversity for each site
            site.simp = diversity(obs, index = "simpson"),          # Simpson diversity for each site
            site.insimp = diversity(obs, index = "invsimpson")) |>  # 1/Simpson diversity for each site
  select(site, site.abnd, site.rich, mn.smpl.rich, site.shan,
         site.simp, site.insimp, pair, treatment, month,
         tmntmonth) |>                                              # re-order desired columns
  arrange(pair)                                                     # order dataset by OTU
glimpse(div_tbl)