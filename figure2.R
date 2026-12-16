rm(list=ls());gc()
library(tidyverse)
library(data.table)
library(patchwork)
library(ggpattern)

# Figure2A ---------------------------------------------------------------------
pa_data <- fread("source_data_fig2a_cpe-metadata.tsv")

visits <- sprintf("V%02d", 0:9)
individuals <- sort(unique(pa_data$Individual.Code))
n_isolates <- sum(pa_data$source == "isolate", na.rm = TRUE)

iso <- pa_data %>%
  filter(source == "isolate", !is.na(type), type != "") %>%
  distinct(Individual.Code, Visit.ID, type)

meta <- pa_data %>%
  filter(source == "metagenomic") %>%
  distinct(Individual.Code, Visit.ID, not_detected)

cells <- bind_rows(iso, meta) %>% 
  distinct(Individual.Code, Visit.ID) %>%
  mutate(x = match(Visit.ID, sprintf("V%02d", 0:9)), 
         y = match(Individual.Code, individuals))

iso <- inner_join(iso, cells, by = c("Individual.Code", "Visit.ID")) %>%
  arrange(type) %>% 
  group_by(x, y) %>%
  mutate(n = n(), part = row_number()) %>% 
  ungroup() %>%
  mutate(polygon = row_number())

# 生成多边形顶点：n==1 画正方形；n==2 画沿反对角线切开的两个三角形
polys <- iso %>%
  uncount(if_else(n == 1L, 4L, 3L), .id = "vertex") %>%
  mutate(
    xv = x + case_when(n == 1L ~ c(-.5, .5, .5, -.5)[vertex],
                       part == 1L ~ c(-.5, .5, -.5)[vertex],
                       TRUE ~ c(.5, .5, -.5)[vertex]),
    yv = y + case_when(n == 1L ~ c(-.5, -.5, .5, .5)[vertex],
                       part == 1L ~ c(-.5, -.5, .5)[vertex],
                       TRUE ~ c(-.5, .5, .5)[vertex])
  )

meta <- inner_join(meta, cells)

no_isolates <- anti_join(meta, iso)
not_detected <- filter(meta, not_detected)

status <- bind_rows(
  mutate(no_isolates, status = "none"),
  mutate(not_detected, status = "stripe")
)

species_colors <- c(
  "Citrobacter amalonaticus" = "#D72E2E",
  "Enterobacter cloacae" = "#55AA57",
  "Escherichia coli" = "#3D7CAD",
  "Klebsiella pneumoniae" = "#F47D31"
)

species_labels <- expression(italic("C. amalonaticus"), italic("E. cloacae"),
                             italic("E. coli"), italic("K. pneumoniae"))

patterns <- c("No isolates" = "none", "Not detected" = "stripe")

pa <- ggplot(cells, aes(x, y)) +
  geom_tile(data = no_isolates, fill = "grey80", width = 1, height = 1) +
  geom_polygon(data = polys, aes(xv, yv, fill = type, group = polygon), show.legend = TRUE) +
  ggpattern::geom_tile_pattern(
    data = status, aes(pattern = status), fill = NA, color = NA, width = 1, height = 1,
    pattern_fill = "black", pattern_colour = NA, pattern_angle = 135,
    pattern_spacing = 0.03, pattern_density = 0.11, show.legend = TRUE
  ) +
  geom_tile(fill = NA, color = "black", width = 1, height = 1, linewidth = 0.45) +
  scale_fill_manual(
    name = sprintf("Isolates (n = %d)", n_isolates), values = species_colors,
    limits = names(species_colors), labels = species_labels, guide = guide_legend(order = 1)
  ) +
  ggpattern::scale_pattern_manual(
    name = NULL, values = patterns, limits = names(patterns),
    guide = guide_legend(order = 2, override.aes = list(fill = c("grey80", "white"), colour = c(NA, "black")))
  ) +
  scale_x_continuous(breaks = seq_along(visits), labels = visits,
                     limits = c(0.5, length(visits) + 0.5), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq_along(individuals), labels = sub("-T$", "", individuals),
                     limits = c(0.5, length(individuals) + 0.5), expand = c(0, 0)) +
  coord_fixed() +
  labs(x = "Visit ID", y = "Individual") +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(), axis.text = element_text(colour = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.key.size = grid::unit(5, "mm"), 
        legend.spacing.y = grid::unit(2, "mm"))

# Figure2B ---------------------------------------------------------------------
pb_data <- fread("source_data_fig2b_cpe-contig-level-analysis.tsv")

get_rows <- function(type) pb_data[pb_data$record_type %in% type, ]
meta <- get_rows("metadata")
focus_start <- meta$focus_start
ref_end <- meta$ref_end

cohort_colors <- c(Isolates = "#7399B5", Metagenomes = "#43A19A")
feature_colors <- c(Tn = "#729FB5", IS = "#DDA75B", ARG = "#C9564F")
text_color <- "#263F54"
panel_theme <- theme(
  axis.line.y = element_blank(), axis.ticks.y = element_blank(),
  axis.text.y = element_blank(), legend.position = "none"
)

segments <- get_rows("segment")
segments$cohort <- factor(segments$cohort, levels = names(cohort_colors))
role_colors <- c(Long = "#31546B", Isolate = cohort_colors[["Isolates"]],
                 Metagenome = cohort_colors[["Metagenomes"]], `blaKPC-2` = feature_colors[["ARG"]])
a_breaks <- c(0, 15, 30, 45, 60)

pb_left <- ggplot(segments, aes(x, y)) +
  annotate("rect", xmin = focus_start, xmax = ref_end,
           ymin = -Inf, ymax = Inf, fill = "pink", alpha = 0.3) +
  geom_segment(aes(xend = xend, yend = y, color = role, alpha = segment,
                   linewidth = segment), na.rm = TRUE) +
  scale_alpha_manual(values = c(full = 0.38, aligned = 1, gene = 1)) +
  scale_linewidth_manual(values = c(full = 0.65, aligned = 0.9, gene = 1.3)) +
  scale_color_manual(values = role_colors) +
  scale_x_continuous(breaks = 1000 * c(0, 15, 30, 45, 60, 74),
                     labels = function(x) as.character(x / 1000)) +
  scale_y_continuous(expand = c(0.03, 0.03)) +
  coord_cartesian(xlim = c(0, 74000)) +
  facet_grid(rows = vars(cohort), scales = "free_y", space = "free_y", switch = "y") +
  labs(x = "Contig / reference position (kb)", y = NULL) +
  theme_bw(base_size = 12) + panel_theme +
  theme(
    panel.grid = element_blank(),
    panel.grid.major.x = element_line(color = "#E7ECEF", linewidth = 0.3),
    axis.text.x = element_text(color = "black"),
    strip.background = element_rect(fill = "white", color = NA),
    strip.text.y.left = element_text(face = "bold", size = 12), strip.placement = "outside"
  )

boundaries <- get_rows("boundary")
peaks <- boundaries[boundaries$high, ]
ticks <- get_rows("tick")
track_labels <- get_rows("track_label")
mge_labels <- get_rows("mge_label")
tn_y <- mge_labels$y[mge_labels$label == "Tn"]
grid_x <- focus_start + 2500 * (0:5)
grid_x <- grid_x[grid_x < ref_end]

pb_right <- ggplot(boundaries, aes(x, y)) +
  annotate("rect", xmin = focus_start, xmax = ref_end, ymin = c(4.07, 0.85),
           ymax = c(5.93, 2.70), fill = c("#F5F8FA", "#F4F9F8")) +
  geom_vline(xintercept = grid_x, color = "#EBF0F2", linewidth = 0.3) +
  geom_hline(yintercept = c(mge_labels$y, 6.81, 3.56), color = "#DFE7EC", linewidth = 0.3) +
  geom_segment(data = ticks, aes(x = focus_start, xend = ref_end, yend = y),
               color = "#E6EBEF", linewidth = 0.25) +
  geom_segment(data = peaks, aes(xend = x, yend = tn_y, color = cohort),
               linetype = "dashed", alpha = 0.45, linewidth = 0.4) +
  geom_polygon(data = get_rows("arrow"), aes(group = feature_id, fill = layer),
               color = "white", linewidth = 0.25) +
  geom_line(aes(color = cohort), linewidth = 0.85) +
  geom_text(data = peaks, aes(y = y + 0.22, label = n),
            color = text_color, fontface = "bold", size = 2.9) +
  geom_text(data = get_rows("feature_label"), aes(y = y + 0.28, label = label),
            color = text_color, size = 2.7) +
  geom_text(data = mge_labels, aes(x = focus_start - 200, label = label),
            hjust = 1, color = text_color, fontface = "bold", size = 3.2) +
  geom_text(data = ticks, aes(x = focus_start - 200, label = label),
            hjust = 1, color = "#6D8190", size = 2.5) +
  geom_text(data = get_rows("track_label"),
            aes(x = focus_start + 150, y = y + 0.26, label = cohort, color = cohort),
            hjust = 0, fontface = "bold", size = 3.3) +
  scale_color_manual(values = cohort_colors) +
  scale_fill_manual(values = feature_colors) +
  scale_size_identity() +
  scale_x_continuous(breaks = c(grid_x, ref_end),
                     labels = c(sprintf("%.1f", grid_x / 1000), sprintf("%.3f", ref_end / 1000))) +
  coord_cartesian(xlim = c(focus_start, ref_end), ylim = c(0.25, 10.4),
                  clip = "off", expand = FALSE) +
  labs(x = "Position (kb)", y = NULL) +
  theme_classic(base_size = 9) + panel_theme +
  theme(plot.title = element_text(face = "bold", size = 13), plot.subtitle = element_text(size = 8))

pb <- (pb_left | pb_right) + plot_layout(widths = c(1, 1.1))
pb

# figure2C ------------
cpe_metag <- fread("source_data_fig2c,d_cpe-metagenome-detection.tsv")

pc_data <- cpe_metag %>% 
  transmute(
    Read = if_else(Template_Identity>=75 & Template_Coverage>=75,1,0,missing = 0),
    Contig = if_else(alignment_length > 800,1,0,missing = 0),
    Bin = 0
  ) %>% 
  reshape2::melt() %>% 
  group_by(level = variable) %>% 
  summarise(positive = sum(value),
            total = 35,
            rate = positive / total * 100)


pc <- ggplot(pc_data, aes(x = level, y = rate, fill = level)) +
  geom_col(width = 0.7, color = "grey30", linewidth = 0.3) +
  geom_text(aes(label = paste0(positive, "/", total)),
            vjust = -0.4, size = 4, fontface = "bold") +
  scale_fill_manual(values = c("#4393C3", "#2166AC", "#B2182B")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = NULL, y = "Detection rate (%)") +
  theme_classic(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black"),
    strip.text = element_text(size=12),
    strip.background = element_blank(),
    legend.position = "none"
  )

# figure2D -----
cpe_metag <- fread("source_data_fig2c,d_Cpecohort-metagenome-detection.tsv")

pd_data <- cpe_metag %>% 
  transmute(
    Individual.Code,Visit.ID,
    Read = if_else(Template_Identity>=75 & Template_Coverage>=75, T, F, missing = F),
    Contig = if_else(alignment_length/slen>0.99, T, F, missing = F)
  ) %>% 
  mutate(
    detect_status = case_when(
      Read & Contig  ~ "Read + Contig",
      Read & !Contig ~ "Read only",
      !Read & Contig ~ "Contig only",
      TRUE ~ "Not detected"
    ),
    detect_status = factor(detect_status, levels = c("Read + Contig", "Read only", "Contig only", "Not detected"))
  )

pal_detect <- c("Read + Contig" = "#2166AC", "Read only" = "#92C5DE", "Not detected" = "#F0F0F0")

pd <- ggplot(pd_data, aes(x = Visit.ID, y = Individual.Code)) +#fct_rev(ind_label)
  geom_tile(aes(fill = detect_status), color = "white", linewidth = 0.5) +
  scale_fill_manual(values = pal_detect, name = "Detection")+
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "black"),
    legend.position = "right",
    legend.key.size = unit(0.35, "cm"),
    axis.text = element_text(colour = "black",size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# Figure2E ---------------------------------------------------------------------
pe_data <- fread("source_data_fig2e_cpe-metag-read-level-detection.tsv")

pe <- pe_data %>%
  pivot_longer(Template_Coverage:Depth, names_to = "parameter", values_to = "value") %>% 
  mutate(value = ifelse(parameter=="Depth", log10(value+1), value),
         parameter = ifelse(parameter=="Depth", "log10(Depth+1)", parameter)) %>% 
  
  ggplot(aes(sample_type,value))+
  geom_boxplot(aes(fill = sample_type),outliers = F)+
  geom_jitter(aes(fill = sample_type), alpha=0.7,size=3,shape=21, color="black")+
  scale_fill_manual(values = c("#E41A1C", "#377EB8"),name="")+
  facet_wrap(.~parameter,nrow=1,scales="free_y",strip.position = "left")+
  theme_classic(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth = 0.3, color = "grey90"),
    axis.text = element_text(color = "black"),
    panel.grid.major.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.background = element_blank(),
    strip.placement = "outside"
  )+
  labs(x="",y="")

# Figure2F ---------------------------------------------------------------------
pf_data <- fread("source_data_fig2f_contig-annnotation.tsv")

pf <- pf_data |>
  ggplot(aes(rank,qseqid)) +
  geom_tile(aes(fill=`Scientific Name`),color="white")+
  scale_fill_manual(values = pal_species_nt, name = "Predicted hosts")+
  scale_x_discrete(expand = expansion(c(0,0))) +
  scale_y_discrete(expand = expansion(c(0,0))) +
  facet_grid(~db,scales="free_x",space="free_x")+
  theme_minimal(base_size = 12) +
  theme(axis.text = element_text(color = "black"),
        axis.text.x = element_text(angle = 45,hjust = 1),
        axis.text.y = element_blank(),
        strip.text = element_blank())+
  xlab("")+ylab("")

