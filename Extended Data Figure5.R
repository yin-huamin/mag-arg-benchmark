rm(list=ls()); gc()
library(tidyverse)
library(data.table)
library(openxlsx)
library(RColorBrewer)
library(rstatix)
library(scales)

theme_paper <- theme_classic(base_size = 12, base_family = "Arial") + # , base_family = "Arial"
  theme(
    panel.grid = element_blank(),
    axis.line        = element_line(linewidth = 0.4, color = "black"),
    axis.ticks       = element_line(linewidth = 0.4, color = "black"),
    axis.text        = element_text(color = "black"),
    axis.title       = element_text(color = "black"),
    plot.title       = element_text(size = 12, face = "bold", color = "black"),
    plot.tag         = element_text(size = 12, face = "bold")
  )

# Extended Data Figure5a -------------------------------------------------------
pa_data <- read.xlsx("Supplementary Table.xlsx",sheet = "S14",startRow = 2)
colnames(pa_data)[1] <- "sample"

pa_data <- pa_data |> 
  mutate(type = ifelse(Template_Coverage>75 & Template_Identity >75,"Detected","Undetected")) |> 
  select(sample, type,Depth,Template_Coverage,Template_Identity) |> 
  pivot_longer(cols = c(Depth,Template_Coverage,Template_Identity),names_to = "attr",values_to = "value")

pa <- pa_data |> 
  ggplot(aes(type,value))+
  geom_boxplot(aes(fill=type))+
  ggsci::scale_fill_npg()+ 
  facet_wrap(.~attr,scales = "free_y",strip.position = "left")+
  theme_bw(base_size = 12)+
  theme(axis.text = element_text(colour = "black"),
        strip.background = element_blank())+
  labs(x="",y="")

# Extended Data Figure5b -------------------------------------------------------
pb_data <- fread("source_data_ef5b_spikein-contigdepthcomp.tsv")

pb <- pb_data |> 
  ggplot(aes(isolate,depthfc))+
  geom_boxplot(aes(fill=isolate),width=0.7,show.legend = F)+
  annotate("text",x=1.5, y=80,
           label = pb_data %>% wilcox_test(depthfc ~ isolate) %>% pull(p) %>% round(.,3)
  )+
  ggsci::scale_fill_d3()+
  theme_classic(base_size = 12)+
  theme(axis.text = element_text(colour = "black"),
        panel.grid = element_blank())+
  labs(x="",y="Depth (blaKPC+ / meidan(blaKPC-))")

pb
# Extended Data Figure5c -------------------------------------------------------
pc_data <- tibble(
  isolate = c("Isolate A (IncU)", "Isolate A (IncU)", "Isolate B (IncFII)", "Isolate B (IncFII)"),
  state   = c("Original", "Co-assembly", "Original", "Co-assembly"),
  y       = c(3.5, 2.5, 1, 0),  
  start   = c(0, 0, 0, 0),
  end     = c(13.5, 6.5, 27.2, 33.0), 
  label_range = c("13,580 bp", "3,188 - 6,595 bp", "27,293 bp", "18,568 - 33,090 bp"),
  color   = c("#C44E52", "#C44E52", "#4C72B0", "#4C72B0") 
)

pc <- ggplot() +
  # contig line
  geom_segment(data = pc_data,
               aes(x = start, xend = end, y = y, yend = y, color = color),
               linewidth = 4, lineend = "round", alpha = 0.8) +
  # KPC
  geom_segment(data = pc_data,
               aes(x = end/2 - 0.4, xend = end/2 + 0.4, y = y, yend = y),
               linewidth = 5, color = "#FFD700", lineend = "butt") +
  # Contig 长度和范围
  geom_text(data = pc_data,
            aes(x = end + 1, y = y, label = label_range),
            hjust = 0, size = 3, family = "Arial", color = "black", fontface = "bold") +
  # Original vs Co-assembly
  geom_text(data = pc_data,
            aes(x = -1, y = y, label = state),
            hjust = 1, size = 3, family = "Arial", color = "black") +
  # arrow
  annotate("segment", x = 13.5/2, xend = 6.5/2, y = 3.3, yend = 2.7,
           arrow = arrow(length = unit(1.5, "mm")), color = "black", linewidth = 0.5) +
  annotate("segment", x = 27.2/2, xend = 33.0/2, y = 0.8, yend = 0.2,
           arrow = arrow(length = unit(1.5, "mm")), color = "black", linewidth = 0.5) +
  # 分界线和标题
  annotate("segment", x = -8, xend = 45, y = 1.8, yend = 1.8, linetype = "dashed", color = "#D3D3D3") +
  annotate("text", x = -8, y = 4.2, label = "Isolate A: IncU plasmids", 
           hjust = 0, size = 3, fontface = "bold", color = "black", family = "Arial") +
  annotate("text", x = -8, y = 1.6, label = "Isolate B: IncFII, rep_cluster_2183 plasmids", 
           hjust = 0, size = 3, fontface = "bold", color = "black", family = "Arial") +
  scale_color_identity() +
  scale_x_continuous(limits = c(-8, 45), breaks = seq(0, 40, 10), 
                     labels = function(x) paste0(x, " kb")) +
  scale_y_continuous(limits = c(-1.5, 4.5)) +
  labs(x = "Assembled Contig Length (kb)", y = NULL
  ) +
  theme_paper +
  theme(
    axis.line.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    axis.line.x = element_line(linewidth = 0.3, color = "black"),
    axis.ticks.x = element_line(linewidth = 0.3, color = "black")
  )

pc

# Extended Data Figure5d -------------------------------------------------------
pd_data <- fread("source_data_ef5d_spikein-mgecover.tsv")
pw <- pd_data %>% rstatix::wilcox_test(mge_coverage ~ isolate)
pw <- pw %>% mutate(p_label = paste0("P = ", format(p, scientific = TRUE, digits = 2)))

pd <- pd_data |> 
  ggplot(aes(isolate,mge_coverage))+
  geom_boxplot(aes(fill=isolate),width=0.7,show.legend = F)+
  annotate("text",x=1.5, y=1,label=pw$p_label)+
  ggsci::scale_fill_d3()+
  scale_y_continuous(labels = scales::label_percent())+
  theme_classic(base_size = 12)+
  theme(axis.text = element_text(colour = "black"),
        panel.grid = element_blank())+
  labs(x="",y="MGE coverage")

pd

# Extended Data Figure5e -------------------------------------------------------
pe_data <- fread("source_data_ef5e_spikein-mge-contig-distance.tsv")

pe_data_range <- pe_data |> 
  group_by(isolate,dis_type) |> 
  summarise(dis_min = min(distance),
            dis_max = max(distance),
            .groups = "drop")

pe <- pe_data |> 
  ggplot()+
  geom_errorbar(
    data = pe_data_range,
    aes(x = isolate, ymin = dis_min + 1, ymax = dis_max + 1, color = dis_type, group = dis_type),
    width = 0.5, linewidth = 1, position = position_dodge(width = 0.6)
  ) +
  geom_jitter(aes(x=isolate, y=distance+1,color=dis_type),alpha=0.8,size=2,position = position_jitterdodge())+
  scale_y_log10(
    breaks = c(1, 11, 101, 1001, 10001, 20001),
    labels = c(0, 10, 100, 1000, 10000, 20000) %>% as.character(),
    limit = c(1,20001)
  ) +
  ggsci::scale_color_d3()+
  theme_classic(base_size = 12)+
  theme(axis.text = element_text(colour = "black"),
        panel.grid = element_blank(),
        legend.title = element_blank())+
  labs(x="",y="Distance to contig edge")

pe

# Extended Data Figure5f -------------------------------------------------------
pf_data <- fread("source_data_ef5f_mge-pos.tsv")

pf <- ggplot(pf_data, aes(y = sample)) +
  geom_segment(aes(x = 0, xend = contig_len, yend = sample),
               linewidth = 1, colour = "grey80", lineend = "butt") +
  geom_segment(aes(x = mge_start, xend = mge_end, yend = sample),
               linewidth = 4.5, colour = "#C44E52", lineend = "butt", alpha = 0.8) +
  geom_text(
    data = bind_rows(
      transmute(pf_data, isolate, sample, x = mge_start, label = paste0(dis_start, " bp"), hjust = 1.08),
      transmute(pf_data, isolate, sample, x = mge_end, label = paste0(dis_end, " bp"), hjust = -0.08)
    ),
    aes(x, label = label, hjust = hjust), vjust = -0.75, size = 3, colour = "black"
  ) +
  geom_point(
    data = bind_rows(transmute(pf_data, isolate, sample, x = 0),
                     transmute(pf_data, isolate, sample, x = contig_len)),
    aes(x), shape = 124, size = 4, stroke = 0.7, colour = "black"
  ) +
  facet_wrap(~ isolate, ncol = 2, scales = "free", labeller = as_labeller(c(
    isolate_A = "Isolate A (IncU)", isolate_B = "Isolate B (IncFII)"
  ))) +
  scale_x_continuous(breaks = scales::breaks_width(5000),
                     labels = scales::label_number(scale = 1 / 1000, accuracy = 1),
                     expand = expansion(mult = c(0.04, 0.10))) +
  scale_y_discrete(labels = ~ stringr::str_remove(.x, "isolate_\\w_")) +
  coord_cartesian(clip = "off") +
  labs(x = "Contig position (kb)", y = NULL) +
  theme_classic(base_size = 11) +
  theme(axis.text = element_text(colour = "black"), axis.text.y = element_text(size = 8),
        axis.title.x = element_text(size = 11), strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 11),
        panel.spacing.x = grid::unit(1.2, "cm"),
        plot.margin = margin(10, 20, 10, 10))
pf

