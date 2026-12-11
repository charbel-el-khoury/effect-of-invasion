library(tidyverse)
library(TPD)
library(purrr)

# CHOOSE WHAT TRAIT TO GENERATE 
trait = "LE_10"
# trait = "Lifespan.size"

biome_labels <- c(
  `4`  = "Temperate broadleaf",
  `5`  = "Temperate conifer",
  `6`  = "Boreal",
  `8`  = "Temperate savanna",
  `12` = "Mediterranean"
)
orig_data <- read.csv("./data/to_share/species_with_invstat_biome_continent.csv") 

cleaned_data <- orig_data%>% 
  mutate(biome_name = biome_labels[as.character(BIOME_NUM)]) %>% 
  group_by(species.name, inv_stat, biome_name) %>%
  summarise(tau_20 = mean(tau_20, na.rm = TRUE),
            count = sum(count, na.rm = TRUE),
            LE_10 = mean(LE_10, na.rm=TRUE),
            Lifespan.size = mean(Lifespan.size, na.rm=TRUE),
            BIOME_NUM = first(BIOME_NUM),
            .groups="drop") %>%
  ungroup() %>%
  filter(!is.na(tau_20),
         !is.na(LE_10),
         !is.na(Lifespan.size),
         biome_name %in% biome_labels,
         count >= 50
         )


create_data_for_null <- function(data, i = 1) {
  non_native_sample <- data %>% 
    filter(inv_stat == "non_native") %>% 
    group_by(biome_name) %>%
    slice_sample(n = 200, replace = TRUE) %>% 
    ungroup() %>%
    mutate(group = "inv_null")
  
  all_sample <- data %>%
    group_by(biome_name) %>%
    slice_sample(n = 200, replace = TRUE) %>% 
    ungroup() %>% 
    mutate(group = "all_null")
  
  data_tpd = bind_rows(non_native_sample, all_sample) %>% 
    mutate(tpd_group = paste(biome_name, group, sep = " | "))
  
  tpd_null = TPDs(
    species = data_tpd$tpd_group,
    traits = data_tpd[, c("tau_20", trait)],
    n_divisions = 100
  )
  
  res = data.frame(REND(TPDs = tpd_null, )) %>% 
    rownames_to_column("group") %>% 
    separate(group, into = c("biome", "inv"), sep = "\\|") %>% 
    mutate(
      biome = str_trim(biome),
      inv = str_trim(inv),
      i = i
    ) %>% 
    arrange(biome, )

  
  return(res)
}


set.seed(123)

res_list <- vector("list", 100)

for (i in 1:100) {
  res_list[[i]] <- create_data_for_null(cleaned_data, i)
}

df_all <- bind_rows(res_list)
df_all

df_all_clean <- df_all %>%
  mutate(
    biome = factor(
      biome,
      levels = c(
        "Boreal",
        "Temperate conifer",
        "Temperate broadleaf",
        "Temperate savanna",
        "Mediterranean"
      )
    ),
    inv = recode(
      inv,
      "inv_null" = "Non-native sample",
      "all_null" = "Full biome pool"
    ),
    inv = factor(inv, levels = c("Full biome pool", "Non-native sample"))
  )

df_diff <- df_all_clean %>%
  select(i, biome, inv, species.FRichness) %>%
  pivot_wider(
    names_from = inv,
    values_from = species.FRichness
  ) %>%
  mutate(
    delta_FRichness = `Non-native sample` - `Full biome pool`
  )

library(ggplot2)

p_diff <- ggplot(df_diff, aes(x = delta_FRichness, y = biome)) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.4,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_boxplot(
    width = 0.45,
    outlier.shape = NA,
    linewidth = 0.4,
    fill = "grey85",
    colour = "grey20"
  ) +
  geom_jitter(
    height = 0.12,
    width = 0,
    size = 1.1,
    alpha = 0.35,
    colour = "grey20"
  ) +
  labs(
    x = expression(Delta~"functional richness (non-native - full pool)"),
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(colour = "black"),
    axis.title.x = element_text(margin = margin(t = 8)),
    panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.25),
    panel.grid.minor = element_blank()
  )

p_diff
ggsave(
  filename = paste0("./figures/functional_richness_delta_", trait, ".png"),
  dpi = 600,
  plot = p_diff,
  width = 7,
  height = 3.5,
  units = "in",
  # device = cairo_pdf
)

df_diff_summary <- df_diff %>%
  group_by(biome) %>%
  summarise(
    median_delta = median(delta_FRichness, na.rm = TRUE),
    lower = quantile(delta_FRichness, 0.025, na.rm = TRUE),
    upper = quantile(delta_FRichness, 0.975, na.rm = TRUE),
    .groups = "drop"
  )

p_diff_summary <- ggplot(df_diff_summary, aes(x = median_delta, y = biome)) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.4,
    linetype = "dashed",
    colour = "grey40"
  ) +
  geom_errorbarh(
    aes(xmin = lower, xmax = upper),
    height = 0.18,
    linewidth = 0.5,
    colour = "grey20"
  ) +
  geom_point(
    size = 2.5,
    colour = "black"
  ) +
  labs(
    x = expression(Delta~"functional richness (non-native - full pool)"),
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text = element_text(colour = "black"),
    axis.title.x = element_text(margin = margin(t = 8)),
    panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.25),
    panel.grid.minor = element_blank()
  )

p_diff_summary

a <- ggplot(
  df_all_clean,
  aes(x = species.FRichness, fill = inv)
) +
  geom_histogram(alpha = 0.5, position = "identity") + 
  facet_grid(.~biome)
a
