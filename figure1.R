setwd("D:/project/blaKPC/")

library(tidyverse)
library(data.table)

plasmid <- fread("source_data_fig1_blaKPC-profile.tsv")

# Figure1B ---------
pb_data <- plasmid |> 
  distinct(genome_name,.keep_all = T) |> 
  count(molecule_type) |>
  rename(Type=molecule_type,Count=n) |>
  mutate(Type = str_to_title(Type),
         Pct = Count/sum(Count) * 100,
         ymax = cumsum(Count),
         ymin = c(0, head(ymax, 1)))

center_label <- paste0(sprintf("%.1f", pb_data$Pct[pb_data$Type == "Plasmid"]), "%\nPlasmid")

pb <- pb_data %>%
  ggplot(aes(ymax = ymax, ymin = ymin, xmax = 5, xmin = 3.5, fill = Type)) +
  geom_rect(color = "white", linewidth = 0.8) +
  coord_polar(theta = "y") +
  xlim(c(0.5, 5.5)) +
  scale_fill_manual(values = c("#457B9D","#A8DADC"),
                    labels = paste0(pb_data$Type, " (n=", pb_data$Count, ")")) +
  annotate("text", x = 0.5, y = 0, label = center_label,
           size = 4, fontface = "bold", color = "#457B9D") +
  theme_void(base_size = 9) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        legend.text = element_text(size = 7)) +
  guides(fill = guide_legend(nrow = 1))
pb

# Figure1C ---------
plasmid <- openxlsx::read.xlsx("Supplementary Table.xlsx",sheet = "S2")

pc_data <- data.frame(
  MGE_type = c("IS element", "Transposon", "Integron", "ICE"),
  Count = c(
    sum(!is.na(plasmid$is_family) & plasmid$is_family != ""),
    sum(!is.na(plasmid$tn_name) & plasmid$tn_name != ""),
    sum(!is.na(plasmid$integron_type) & plasmid$integron_type != ""),
    sum(plasmid$ice == "ICE", na.rm = TRUE)
  ),
  stringsAsFactors = FALSE
) %>%
  mutate(Pct = Count / nrow(plasmid) * 100,
         label = paste0(Count, "/", nrow(plasmid)," (", sprintf("%.1f", Pct), "%)"),
         MGE_type = factor(MGE_type,levels = rev(c("IS element","Transposon","Integron","ICE"))))

pc <- pc_data %>%
  ggplot(aes(x = Pct, y = MGE_type, fill = MGE_type)) +
  geom_col(width = 0.55) +
  geom_text(aes(label = label), hjust = -0.05, size = 2.5) +
  scale_fill_manual(values = c("IS element" = "#FDB863", "Transposon" = "#4393C3",
                               "Integron" = "#B2DF8A", "ICE" = "#A6761D"), guide = "none") +
  scale_x_continuous(limits = c(0, 115), expand = c(0, 0)) +
  labs(x = "Prevalence (%)", y = NULL) +
  theme_classic(base_size = 12) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
pc

# Figure1D&E ---------
plasmid <- openxlsx::read.xlsx("Supplementary Table.xlsx",sheet = "S2")

ctx_colors <- c("Tn4401-dependent" = "#D95F02", "non-Tn4401-dependent" = "#1B9E77")

has_is <- function(x, family) {grepl(paste0("(^|;)", family, "(;|$)"), x)}

pd_data <- plasmid %>%
  mutate(
    Context = if_else(
      grepl("Tn4401", tn_name, fixed = TRUE),
      "Tn4401-dependent",
      "non-Tn4401-dependent"
    ),
    Context = factor(Context, levels = names(ctx_colors)),
    st_short = str_extract(sequencing_type, "ST\\d+")
  )

pd_data <- pd_data %>%
  group_by(Context) %>%
  summarise(
    n_total = n(),
    `blaKPC variant` = list(c(
      `blaKPC-2` = sum(gene %in% "blaKPC-2"),
      `blaKPC-3` = sum(gene %in% "blaKPC-3"),
      Other      = sum(!gene %in% c("blaKPC-2", "blaKPC-3"))
    )),
    `Dominant ST` = list(c(
      ST258  = sum(st_short %in% "ST258"),
      ST512  = sum(st_short %in% "ST512"),
      ST2502 = sum(st_short %in% "ST2502"),
      ST11   = sum(st_short %in% "ST11")
    )),
    Geography = list(c(
      Europe          = sum(continent %in% "Europe"),
      `North America` = sum(continent %in% "North America"),
      Asia            = sum(continent %in% "Asia"),
      `South America` = sum(continent %in% "South America")
    )),
    `IS element` = list(c(
      IS481  = sum(grepl("IS481", is_family, fixed = TRUE)),
      IS6    = sum(has_is(is_family, "IS6")),
      IS5    = sum(has_is(is_family, "IS5")),
      IS21   = sum(has_is(is_family, "IS21"))
    )),
    Integron = list(c(
      Integron = sum(integron_type != "", na.rm = TRUE)
    )),
    Replicon = list(c(
      `IncFII/rep_2183` = sum(grepl("rep_cluster_2183", `rep_type(s)`, fixed = TRUE)),
      IncU             = sum(grepl("IncU", `rep_type(s)`, fixed = TRUE)),
      IncN             = sum(grepl("^IncN", `rep_type(s)`))
    )),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = -c(Context, n_total),
    names_to = "Category",
    values_to = "counts"
  ) %>%
  unnest_longer(counts, values_to = "Count", indices_to = "Feature") %>%
  mutate(
    Feature = factor(Feature, levels = unique(Feature)),
    Category = factor(Category, levels = c("IS element", "Integron", "Replicon",
                                           "blaKPC variant", "Dominant ST", "Geography")),
    prop = Count / n_total
  )

legend_data <- distinct(pd_data, Context, n_total)

pd <- ggplot(pd_data, aes(Feature, prop, fill = Context)) +
  geom_col(position = "dodge", width = 0.7) +
  geom_vline(
    aes(xintercept = intercept),
    data = tibble(Category = "IS element", intercept = 0)
  ) +
  geom_hline(yintercept = 0) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), labels = scales::label_percent()) +
  scale_x_discrete(expand = expansion(mult = c(0.05, 0.05))) +
  facet_grid(. ~ factor(Category), scales = "free_x", space = "free_x") +
  scale_fill_manual(
    values = ctx_colors,
    breaks = as.character(legend_data$Context),
    labels = sprintf("%s (n=%d)", legend_data$Context, legend_data$n_total)
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text = element_text(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.placement = "outside",
    panel.spacing = grid::unit(0.3, "lines"),
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.title = element_blank() 
  ) +
  labs(x = NULL, y = "Proportion")

pd
