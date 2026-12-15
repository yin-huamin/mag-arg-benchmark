library(tidyverse)
library(data.table)
library(patchwork)
library(scales)
library(ggtext)
library(ggalluvial)

PALETTE <- list(
  isoA   = "#C44E52",   # 红 - isolate_A (IncU)
  isoB   = "#4C72B0",   # 蓝 - isolate_B (IncFII)
  read   = "#1F77B4",   # 蓝 - read-level
  contig = "#FF7F0E",   # 橙 - contig-level
  mag    = "#D62728",   # 红 - MAG-level
  floor  = "black",   # 深灰 - detection floor
  cpe    = "#7F7F7F",   # 中灰 - CPE missed annotation
  screen = "#2CA02C"    # 绿 - 1/1945 positive annotation
)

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

binner <- fread("source_data_fig4d_spikein-multi-binner.tsv")

# Figure4B -------------------------
pb_data <- fread("source_data_fig4b_kma-and-donor-spikein-ratio.tsv")

pb <- pb_data |>
  mutate(depth_plot = Depth_norm + 0.01) |>
  ggplot(aes(x = ratio, y = depth_plot, color = isolate, group = isolate)) +
  geom_smooth(
    method = "loess",
    formula = y ~ x,
    se = FALSE,
    span = 0.6,
    method.args = list(degree = 2),
    linewidth = 0.7
  ) +
  geom_point(aes(shape = isolate),size=3,alpha = 0.8) +
  scale_color_manual(values = c("isolate_A" = "#C44E52", "isolate_B" = "#4C72B0")) +
  scale_shape_manual(values = c("isolate_A" = 17, "isolate_B" = 16)) +
  scale_y_log10(breaks = c(0.01, 0.1, 1, 10, 100, 1000), 
                labels = trans_format("log10", math_format(10^.x))) +
  labs(x = "Spike-in ratio", y = expression("Normalized " * italic("bla")[KPC] * " KMA depth")) +
  theme_paper +
  theme(
    legend.position = c(0.15, 0.8),
    legend.background = element_blank(),
    legend.title = element_blank()
  )

p_b

# Figure4C --------------------------
pc_data <- fread("source_data_fig4c_depth-and-detections.tsv")
pc <- ggplot() +
  ## Only show vertical lines in isolate_A
  geom_vline(
    data = data.frame(isolate = "isolate_A", xintercept = 5.31),
    aes(xintercept = xintercept), inherit.aes = FALSE,linetype = 2, colour = "grey45"
  ) +
  geom_point(data = pc_data,
             aes(x = depth_safe, y = as.numeric(rate) * 100, color = method, shape = method),
             alpha = 0.8, size = 3) +
  geom_smooth(data = pc_data, se = FALSE, linewidth = 0.7,
              method = "loess", span=0.4,method.args = list(degree = 1),
              aes(x = depth_safe, y = as.numeric(rate) * 100, color = method))+
  geom_text(
    data = data.frame(
      isolate = "isolate_A",
      x = 80,
      y = 110,
      label = "Depth = 5.31"
    ),
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    size = 3.5, color = "black", family = "Arial"
  )+
  scale_x_log10(
    breaks = c(0.1, 1, 10, 100, 1000),
    labels = c(0.1, 1, 10, 100, 1000) %>% as.character(),
    limits = c(0.1, 5000),expand = expansion(c(0.05, 0))
  ) +
  scale_y_continuous(limits = c(-5, 115), breaks = seq(0, 100, 25)) +
  scale_color_manual(values = c("#1f77b4", "#ff7f0e", "#d62728")) +
  facet_grid(.~isolate)+
  labs(x = expression(" " * italic("bla")[KPC] * " abundance"), y = "Detection rate (%)") +
  guides(
    color = guide_legend(order = 1, override.aes = list(alpha = 1, size = 2)),
    shape = "none", linewidth = "none"
  ) +
  theme_classic() + 
  theme(strip.background = element_blank(),
        axis.line = element_line(colour = "black"))+
  coord_cartesian(xlim = c(0.3,1000))

# Figure4D ------------------------------------------------------------------
pd_data <- binner %>% 
  mutate(ratio = factor(format(ratio, scientific=TRUE))) %>% 
  count(has_blakpc,ratio,binner,bin_type) %>% 
  mutate(bin_type=factor(bin_type,levels=c("LQ","MQ","HQ"))) %>% 
  mutate(
    binner = factor(
      binner, 
      levels = c("metabat2","maxbin2", "concoct","semibin2", "vamb","dastool"),
      labels = c("MetaBAT2","MaxBin2", "CONCOCT","SemiBin2", "VAMB","DAS_Tool")
    )
  ) %>% 
  mutate(has_blakpc = ifelse(has_blakpc,"blaKPC+","blaKPC-(>200kb)")) %>% 
  mutate(has_blakpc = factor(has_blakpc, levels = c("blaKPC+","blaKPC-(>200kb)")))

pd <- pd_data |> 
  ggplot(aes(binner,n))+
  geom_hline(yintercept = 0,linetype = 1)+
  geom_bar(aes(fill=bin_type),stat = "identity")+
  scale_fill_manual(values = c("#BDDEBD",
                               "#7CD1D1",
                               "#4192E5"))+
  scale_y_continuous(expand = expansion(c(0,0.01)))+
  facet_grid(has_blakpc~ratio,scales = "free_y")+
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "top",
    panel.spacing.y = unit(1,"cm"),
    strip.background = element_blank(), # 可选：去除分面标签背景
    strip.text = element_text(margin = margin(0,0,2,0)) # 调整标签边距
  ) +
  labs(x = "", y = "Count", fill = "Bin Type")
pd

# Figure4E ---------------------------------------------------------------------
binner_colors <- c(
  "MetaBAT2" = "#D62728", "MaxBin2" = "#2CA02C", "CONCOCT" = "#9467BD",
  "SemiBin2" = "#1F77B4", "VAMB" = "#17BECF", "DAS_Tool" = "#FF7F0E"
)

pe_data <- binner %>%
  filter(has_blakpc) %>%
  mutate(
    ratio = factor(ratio),
    binner = factor(
      binner,
      levels = c("metabat2", "maxbin2", "concoct", "semibin2", "vamb", "dastool"),
      labels = names(binner_colors)
    )
  )

p_e_pie <- pe_data %>%
  filter(between(genome_size, 4e6, 6e6)) %>%
  count(binner) %>%
  ggplot(aes(x = "", y = n, fill = binner)) +
  geom_col(width = 1, colour = "white", linewidth = 0.35) +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 3.5) +
  coord_polar(theta = "y") +
  scale_fill_manual(values = binner_colors, guide = "none") +
  theme_void() +
  theme(plot.margin = margin(0, 0, 0, 0))

p_e <- ggplot(pe_data, aes(genome_size, n_contigs)) +
  annotate("rect", xmin = 4e6, xmax = 6e6, ymin = -Inf, ymax = Inf,
           fill = "grey65", alpha = 0.5) +
  annotate("text", x = sqrt(4e6 * 6e6), y = Inf, label = "4 - 6 Mb",
           vjust = -0.35, size = 3.5) +
  geom_point(aes(colour = binner, shape = ratio), size = 3) +
  scale_colour_manual(values = binner_colors, name = "Tool",
                      guide = guide_legend(order = 2)) +
  scale_shape_discrete(name = "Spike-in ratio", guide = guide_legend(order = 1)) +
  scale_x_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  coord_cartesian(clip = "off") +
  labs(x = "Bin size", y = "Contig numbers") +
  theme_bw(base_size = 12) +
  theme(axis.text = element_text(colour = "black"), panel.grid = element_blank(),
        plot.margin = margin(12, 6, 6, 6)) +
  patchwork::inset_element(p_e_pie, left = 0.04, bottom = 0.56,
                           right = 0.44, top = 0.96, align_to = "panel")

p_e

# Figure4F ---------------------------------------------------------------------
pf_data <- binner %>% 
  filter(has_blakpc) |> 
  mutate(ratio = factor(ratio)) %>% 
  mutate(
    binner = factor(
      binner, 
      levels = c("metabat2","maxbin2", "concoct","semibin2", "vamb","dastool"),
      labels = names(binner_colors)
    )
  ) |> 
  count(binner,bin_type)

pf_data <- rbind(
  pf_data |>  group_by(binner) |>  summarise(n = sum(n)) |> mutate(bin_type = "≥LQ"),
  pf_data |> filter(bin_type!="LQ") |> group_by(binner) |> summarise(n = sum(n)) |> mutate(bin_type = "≥MQ"),
  pf_data |> filter(bin_type == "HQ") |> mutate(bin_type="HQ") |> select(1,3,2)
)

pf_data <- rbind(pf_data,
                 data.frame(binner="MetaBAT2",bin_type=c("≥LQ","≥MQ","HQ"),n=0)) %>% 
  mutate(binner = factor(binner, levels = names(binner_colors)))

pf_data <- pf_data |> 
  mutate(bin_type=factor(bin_type,levels=c("≥LQ","≥MQ","HQ"))) |> 
  mutate(ratio = n/108*100)

pf <- ggplot(pf_data, aes(x = bin_type, y = ratio, group = binner, color = binner)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.3) +
  scale_color_manual(values = binner_colors, name = "Binner") +
  theme_classic(base_size = 12)+
  theme(panel.grid = element_blank())+
  labs(x = NULL, y = "Detection Ratio (%)", color = "Binner") 

# Figure 4G ----------------
plot_data <- tribble(
  ~alluvium,    ~flow_fill,      ~axis,          ~stratum,         ~Freq,
  
  "r1_MQHQ",    "MQ/HQ",         "Ratio",        "1e-1",           12,
  "r1_MQHQ",    "MQ/HQ",         "Detection",    "Detected",         12,
  "r1_MQHQ",    "MQ/HQ",         "Bin quality",  "MQ/HQ",            12,
  
  "r1_NotRet",  "LQ",  "Ratio",        "1e-1",            6,
  "r1_NotRet",  "LQ",  "Detection",    "Detected",          6,
  "r1_NotRet",  "LQ",  "Bin quality",  "LQ",      6,
  
  "r2_MQHQ",    "MQ/HQ",         "Ratio",        "1e-2",           18,
  "r2_MQHQ",    "MQ/HQ",         "Detection",    "Detected",         18,
  "r2_MQHQ",    "MQ/HQ",         "Bin quality",  "MQ/HQ",            18,
  
  "r3_MQHQ",    "MQ/HQ",         "Ratio",        "1e-3",            2,
  "r3_MQHQ",    "MQ/HQ",         "Detection",    "Detected",          2,
  "r3_MQHQ",    "MQ/HQ",         "Bin quality",  "MQ/HQ",             2,
  
  "r3_Undet",   "Undetected",    "Ratio",        "1e-3",           16,
  "r3_Undet",   "Undetected",    "Detection",    "Undetected",       16,
  
  "r4_Undet",   "Undetected",    "Ratio",        "1e-4",           18,
  "r4_Undet",   "Undetected",    "Detection",    "Undetected",       18,
  
  "r5_Undet",   "Undetected",    "Ratio",        "1e-5",           18,
  "r5_Undet",   "Undetected",    "Detection",    "Undetected",       18,
  
  "r6_Undet",   "Undetected",    "Ratio",        "1e-6",           18,
  "r6_Undet",   "Undetected",    "Detection",    "Undetected",       18
) |>
  mutate(
    axis = factor(axis, levels = c("Ratio", "Detection", "Bin quality")),
    stratum = factor(
      stratum,
      levels = c(
        "1e-1", "1e-2", "1e-3", "1e-4", "1e-5", "1e-6",
        "Detected", "Undetected",
        "MQ/HQ", "LQ"
      )
    )
  )

p_l <- plot_data |>
  ggplot(aes(x = axis, y = Freq, stratum = stratum, alluvium = alluvium)) +
  geom_alluvium(
    aes(fill = flow_fill),
    width = 0.25,
    alpha = 0.65,
    curve_type = "xspline"
  ) +
  geom_stratum(
    aes(fill = stratum),
    width = 0.25,
    color = "black",
    linewidth = 0.4
  ) +
  geom_text(
    stat = "stratum",
    size = 3.5,
    lineheight = 0.9,
    aes(
      label = paste0(
        after_stat(stratum),
        "\n(n = ",
        after_stat(count),
        ")"
      )
    )
  ) +
  scale_x_discrete(
    limits = c("Ratio", "Detection", "Bin quality"),
    expand = c(0.12, 0.12)
  ) +
  scale_fill_manual(
    values = c(
      "1e-1" = "#006d2c",
      "1e-2" = "#31a354",
      "1e-3" = "#74c476",
      "1e-4" = "#a1d99b",
      "1e-5" = "#c7e9c0",
      "1e-6" = "#e5f5e0",
      
      "Detected" = "#F28E2B",
      "Undetected" = "#BDBDBD",
      
      "MQ/HQ" = "#C44E52",
      "LQ" = "pink"
    )
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text = element_text(colour = "black"),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.position = "none"
  ) +
  labs(x = NULL, y = NULL)
