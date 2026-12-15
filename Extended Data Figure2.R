rm(list=ls());gc()

library(tidyverse)
library(data.table)
library(openxlsx)
library(ggtree)
library(treeio)
library(ggtreeExtra)
library(ggnewscale)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)
library(grid)

# Extended Data Figure2a -------------------------------------------------------
blast <- fread("source_data_ef2_blakpc-blast.tsv")

mat <- unclass(with(blast, table(genome_name, gene))) > 0
genes <- blast %>%
  distinct(gene, class) %>%
  arrange(class, desc(colSums(mat)[gene]), desc(gene))
mat <- ifelse(mat[, genes$gene, drop = FALSE], "Present", "Absent")

species <- NULL
species_colors <- c("K. pneumoniae" = "#DE8542", "E. hormaechei_A" = "#5378A0",
                    "K. michiganensis" = "#5F9D58", "Other" = "#97989C")

species <- blast %>%
  count(genome_name, Species = case_when(
    lineage == "Klebsiella pneumoniae" ~ "K. pneumoniae",
    lineage == "Enterobacter hormaechei_A" ~ "E. hormaechei_A",
    lineage == "Klebsiella_A michiganensis" ~ "K. michiganensis",
    TRUE ~ "Other"
  )) %>%
  arrange(genome_name, desc(n), Species) %>%
  distinct(genome_name, .keep_all = TRUE) %>%
  mutate(Species = factor(Species, levels = names(species_colors))) %>%
  arrange(Species, genome_name)
mat <- mat[species$genome_name, , drop = FALSE]
species <- species$Species

ht <- Heatmap(
  mat, name = "Presence", col = c(Absent = "white", Present = "#EE2A29"),
  cluster_rows = FALSE, cluster_columns = FALSE,
  row_split = species, column_split = factor(genes$class, levels = unique(genes$class)),
  row_title = NULL, column_title = NULL,
  row_gap = grid::unit(0.6, "mm"), column_gap = grid::unit(0.6, "mm"),
  show_row_names = FALSE,
  column_labels = parse(text = sprintf("italic(bla)[plain('%s')]", sub("^bla", "", genes$gene))),
  column_names_rot = 45, column_names_gp = grid::gpar(fontsize = 10),
  border = TRUE, rect_gp = grid::gpar(col = NA),
  top_annotation = HeatmapAnnotation(
    Antibiotic = genes$class,
    col = list(Antibiotic = c(CARBAPENEM = "#65AE45",
                              `CEFIDEROCOL/CEPHALOSPORIN` = "#B93286")),
    annotation_legend_param = list(Antibiotic = list(at = unique(genes$class))),
    simple_anno_size = grid::unit(1.5, "mm"), show_annotation_name = FALSE
  ),
  left_annotation = if (!is.null(species)) {
    rowAnnotation(Species = species, col = list(Species = species_colors),
                  simple_anno_size = grid::unit(1.5, "mm"), show_annotation_name = FALSE)
  }
)

draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "bottom", merge_legend = TRUE)

# Extended Data Figure2b -------------------------------------------------------
## 1. import 
tr = read.tree("source_data_ef2b_blakpc-iso.tree")

## 2. group info 
isolates <- openxlsx::read.xlsx("Supplementary Table.xlsx",sheet = "S1")
isolates <- isolates %>% 
  dplyr::filter(genome_name %in% tr$tip.label) %>% 
  dplyr::select(genome_name,study,lineage,continent,country)
isolates$study[1] <- "Other"

blast <- fread("source_data_ef2_blakpc-blast.tsv")
blast <- blast %>%
  distinct(genome_name, gene) %>% mutate(value = gene) %>%
  tidyr::pivot_wider(names_from = gene, values_from = value)

country2subregion <- fread("source_data_ef2_blakpciso-geometry.tsv") %>% distinct(country_key, subregion)

pd <- isolates %>%
  tidyr::separate(lineage, into = c(NA, NA, NA, "Order", "Family", "Genus", "Species"), sep = ";") %>%
  mutate(
    country = case_when(
      study == "PRJNA438769" ~ "China", study == "PRJNA431724" ~ "Italy",
      study == "PRJNA337953" ~ "Brazil", study == "PRJNA307517" ~ "Greece",
      TRUE ~ as.character(country)
    ),
    continent = case_when(
      study == "PRJNA438769" ~ "Asia", study == "PRJNA337953" ~ "South America",
      study %in% c("PRJNA431724", "PRJNA307517") ~ "Europe", TRUE ~ as.character(continent)
    )
  ) %>%
  left_join(country2subregion, by = c("country" = "country_key"), relationship = "many-to-one") %>%
  left_join(blast,by = "genome_name", relationship = "one-to-one")

pb <- ape::root(tr, outgroup = "GENOME065159", edgelabel = TRUE) %>%
  left_join(pd, by = c("label" = "genome_name")) %>%
  ggtree() + layout_fan(angle = 180) +
  geom_aline(aes(color = Species), linetype = "solid", size = 1) +
  scale_color_manual(values = c(
    "s__Aeromonas hydrophila" = "#BCBD22", "s__Alistipes shahii" = "#7F7F7F",
    "s__Citrobacter_A farmeri" = "#C5B0D5", "s__Citrobacter_B koseri" = "#9467BD",
    "s__Enterobacter asburiae_B" = "#1F77B4", "s__Enterobacter hormaechei_C" = "#AEC7E8",
    "s__Escherichia coli" = "#98DF8A", "s__Klebsiella aerogenes" = "#D62728",
    "s__Klebsiella michiganensis" = "#FF9896", "s__Klebsiella ornithinolytica" = "#C49C94",
    "s__Klebsiella oxytoca" = "#E377C2", "s__Klebsiella planticola" = "#8C564B",
    "s__Klebsiella pneumoniae" = "#FF7F0E", "s__Klebsiella quasipneumoniae" = "#FFBB78",
    "s__Phytobacter ursingii" = "#393B79", "s__Serratia nevei" = "#17BECF"
  ), name = "Species") +
  theme_tree()

ring_colors <- list(
  Genus = c(
    "g__Alistipes" = "#7F7F7F", "g__Aeromonas" = "#BCBD22", "g__Citrobacter_A" = "#C5B0D5",
    "g__Citrobacter_B" = "#9467BD", "g__Enterobacter" = "#1F77B4", "g__Escherichia" = "#2CA02C",
    "g__Klebsiella" = "#FF7F0E", "g__Phytobacter" = "#393B79", "g__Serratia" = "#17BECF"
  ),
  Family = c("f__Rikenellaceae" = "#7F7F7F", "f__Aeromonadaceae" = "#BCBD22",
             "f__Enterobacteriaceae" = "#1F77B4"),
  Order = c("o__Bacteroidales" = "#7F7F7F", "o__Enterobacterales" = "#1F77B4"),
  country = c(
    "United States" = "#1F77B4", "China" = "#D62728", "Canada" = "#66A6D2",
    "Brazil" = "#2CA02C", "United Kingdom" = "#6A3D9A", "Italy" = "#8040BF",
    "Switzerland" = "#994EDD", "Netherlands" = "#AB63FA", "Greece" = "#BA55D3",
    "Norway" = "#9370DB", "Australia" = "#FF7F0E", "Portugal" = "#C71585"
  ),
  subregion = c(
    "Northern America" = "#1F77B4", "Eastern Asia" = "#D62728", "South America" = "#2CA02C",
    "Northern Europe" = "#6A3D9A", "Western Europe" = "#994EDD", "Southern Europe" = "#C71585",
    "Australia and New Zealand" = "#FF7F0E"
  ),
  continent = c("North America" = "#1F77B4", "Asia" = "#D62728", "South America" = "#2CA02C",
                "Europe" = "#6A3D9A", "Oceania" = "#FF7F0E"),
  `blaKPC-2` = c("blaKPC-2" = "#DB5540"),
  `blaKPC-3` = c("blaKPC-3" = "#4FB5CC"),
  `blaKPC-4` = c("blaKPC-4" = "#309E88"),
  `blaKPC-31` = c("blaKPC-31" = "#445B89"),
  `blaKPC-40` = c("blaKPC-40" = "#EB9C83")
)

ring_data <- pd %>%
  select(genome_name, any_of(names(ring_colors))) %>%
  tibble::column_to_rownames("genome_name")
ring_offsets <- c(0, 0.12, 0.24, 0.4, 0.52, 0.64, 0.82, 0.94, 1.06, 1.18, 1.3)

for (ring in names(ring_colors)) {
  if (!ring %in% names(ring_data)) ring_data[[ring]] <- NA_character_
  pb <- gheatmap(
    pb + ggnewscale::new_scale_fill(), ring_data[ring],
    offset = ring_offsets[match(ring, names(ring_colors))], width = 0.1,
    colnames_angle = 0, colnames_offset_y = 1
  ) +
    scale_fill_manual(
      values = ring_colors[[ring]],
      name = switch(ring, country = "Country", continent = "Continent",
                    if (startsWith(ring, "blaKPC-")) waiver() else ring),
      na.value = if (startsWith(ring, "blaKPC-")) NA else "grey50"
    )
}

pb <- rotate_tree(pb, angle = 90)
pb

# Extended Data Figure2c -------------------------------------------------------
country2subregion <- fread("投稿/nature microbiology/source_data_ef2_blakpciso-geometry.tsv")
country2subregion <- country2subregion %>% 
  transmute(country = if_else(country_key == "United States of America", "United States", country_key),
            subregion) %>%
  distinct()

isolates <- openxlsx::read.xlsx("投稿/20261208_blaKPC/table_20261030.xlsx",sheet = "S2")
isolates <- isolates %>% 
  merge(country2subregion, by="country") %>%
  distinct(genome_name, .keep_all = T)

isolates_cluster <- isolates %>%
  group_by(KPC_cluster) %>%
  filter(n() > 1) %>%
  ungroup() %>%
  distinct(sequencing_type, species_gtdbv226, KPC_cluster)

isolates <- isolates %>% semi_join(isolates_cluster, by = "sequencing_type")
order_st <- isolates %>% count(sequencing_type, sort = TRUE) %>% filter(n > 1) %>% pull(sequencing_type)

isolates <- isolates %>% mutate(st_plot = factor(sequencing_type, levels = rev(order_st)))
isolates_cluster <- isolates_cluster %>% mutate(st_plot = factor(sequencing_type, levels = rev(order_st)))

pc_l <- ggplot(isolates, aes(y = st_plot, fill = species_gtdbv226)) +
  geom_bar(width = 0.8, show.legend = FALSE) +
  geom_bar(data = isolates_cluster, fill = "black", alpha = 0.7,
           width = 0.8, show.legend = FALSE) +
  scale_x_continuous(expand = expansion(c(0, 0.1))) +
  scale_fill_manual(values = c("s__Klebsiella pneumoniae" = "#F28E2B",
                               "s__Enterobacter hormaechei_C" = "#4E79A7")) +
  theme_bw(base_size = 12) +
  theme(axis.text = element_text(colour = "black"), panel.grid.major.y = element_blank()) +
  labs(x = "No. of genomes", y = "")

pc_m <- ggplot(isolates, aes(y = st_plot, fill = gene)) +
  geom_bar(width = 0.8, position = "fill", show.legend = FALSE) +
  scale_x_continuous(expand = expansion(c(0, 0))) +
  scale_fill_manual(values = c("blaKPC-2" = "#DB5540", "blaKPC-3" = "#4FB5CC",
                               "blaKPC-31" = "#445B89", "blaKPC-40" = "#EB9C83")) +
  theme_bw(base_size = 12) +
  theme(axis.text = element_blank(), axis.ticks = element_blank()) +
  labs(x = "Proportion", y = "")

pc_r <- isolates %>%
  add_count(country, sequencing_type, name = "cell") %>%
  distinct(country, continent, sequencing_type, st_plot, cell) %>%
  ggplot(aes(x = country, y = st_plot, fill = cell)) +
  geom_tile() +
  scale_x_discrete(expand = expansion(c(0, 0))) +
  scale_y_discrete(expand = expansion(c(0, 0))) +
  scale_fill_gradientn(colours = RColorBrewer::brewer.pal(9, "Spectral")[9:2], name = "Number") +
  facet_grid(. ~ continent, space = "free", scales = "free") +
  theme_bw(base_size = 12) +
  theme(axis.text = element_text(colour = "black"), axis.text.y = element_blank(),
        axis.text.x = element_text(angle = 90, vjust = 1, hjust = 1), axis.ticks.y = element_blank(),
        panel.spacing.x = grid::unit(0, "cm"), strip.background = element_blank(),
        panel.grid = element_blank()) +
  labs(x = "", y = "")

pc <- pc_l %>%
  aplot::insert_right(pc_m) %>%
  aplot::insert_right(pc_r)

pc
