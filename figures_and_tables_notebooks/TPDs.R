rm(list = ls(all = TRUE))

# ============================================================
# Trait probability density plots by biome and origin status
# ============================================================

weighted = F
more_than_50 = T


# install.packages("tidyverse")
# install.packages("TPD")
library(tidyverse)
library(TPD)

# -----------------------------
# 1. Define biome labels and order
# -----------------------------

biome_labels <- c(
  `4`  = "Temperate broadleaf",
  `5`  = "Temperate conifer",
  `6`  = "Boreal",
  `8`  = "Temperate savanna",
  `12` = "Mediterranean"
)

biome_order <- c(
  "Boreal",
  "Temperate conifer",
  "Temperate broadleaf",
  "Temperate savanna",
  "Mediterranean"
)

# -----------------------------
# 2. Load and clean data
# -----------------------------

dat_tpd <- read.csv("../data/to_share/species_with_invstat_biome_continent_filtered_50obs_200bs.csv") %>%
  filter(BIOME_NUM %in% as.integer(names(biome_labels))) %>%
  mutate(
    biome = biome_labels[as.character(BIOME_NUM)],
    biome = factor(biome, levels = biome_order),
    
    origin_status = case_when(
      inv_stat == "native" ~ "Native",
      inv_stat == "non_native" ~ "Non-native",
      inv_stat == "invasive" ~ "Non-native",
      TRUE ~ as.character(inv_stat)
    ),
    
    tpd_group = paste(biome, origin_status, sep = " | ")
  ) %>%
  filter(
    !is.na(tau_20),
    !is.na(LE_10),
    !is.na(tpd_group)
  )

if (more_than_50) { 
dat_tpd = dat_tpd %>% 
  filter(
    count >= 50
  )
}
# -----------------------------
# 3. Estimate TPDs
# -----------------------------
if (weighted) {
  tpd_all <- TPDs(
    species = dat_tpd$tpd_group,
    traits = dat_tpd[, c("tau_20", "LE_10")],
    n_divisions = 400,
    weight = dat_tpd$count,
    trait_ranges = list(c(0, 150), c(0, 2500))
  )
} else {
  tpd_all <- TPDs(
    species = dat_tpd$tpd_group,
    traits = dat_tpd[, c("tau_20", "LE_10")],
    n_divisions = 400,
    trait_ranges = list(c(0, 150), c(0, 2500))
    # trait_ranges = c(
    #   LE_10 = c(0, 100),
    #   tau_20 = c(0, 100)
    # )
  )
}


res = data.frame(REND(TPDs = tpd_all, )) %>% 
  rownames_to_column("group") %>% 
  separate(group, into = c("biome", "inv"), sep = "\\|") %>% 
  mutate(
    biome = str_trim(biome),
    inv = str_trim(inv)
  ) %>% 
  arrange(biome, )


write.csv(res, "../data/FRic.csv")
# -----------------------------
# 4. Plot all biome × origin groups together
# -----------------------------
lab = res %>% arrange(inv, biome) %>% mutate(
  label = sprintf(
    "%s | %s \nFRic = %.2f",
    biome,
    inv,
    species.FRichness
  )
)
lab = lab$label

plot_order <- c(
  "Boreal | Native",
  "Temperate conifer | Native",
  "Temperate broadleaf | Native",
  "Temperate savanna | Native",
  "Mediterranean | Native",
  "Boreal | Non-native",
  "Temperate conifer | Non-native",
  "Temperate broadleaf | Non-native",
  "Temperate savanna | Non-native",
  "Mediterranean | Non-native"
)


plotTPD(tpd_all, nRowCol = c(2, 5), whichPlot = plot_order, leg.text =  lab, 
)
res

func_dissim <- dissim(tpd_all) 
dissim_df <- data.frame(func_dissim[["populations"]][["dissimilarity"]])
write.csv(dissim_df, "../data/dissimilarity.csv")
