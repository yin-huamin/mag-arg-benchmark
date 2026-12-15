rm(list=ls()); gc()

library(tidyverse)
library(data.table)

binner <- fread("投稿/nature microbiology/source_data_fig4d_spikein-multi-binner.tsv")
binner <- binner |> 
  mutate(bin_type=factor(bin_type,levels=c("LQ","MQ","HQ"))) %>% 
  mutate(
    binner = factor(
      binner, 
      levels = rev(c("metabat2","maxbin2", "concoct","semibin2", "vamb","dastool")),
      labels = rev(c("MetaBAT2","MaxBin2", "CONCOCT","SemiBin2", "VAMB","DAS_Tool"))
    )
  ) 

# Extended Data Figure6a -------------------------------------------------------
pa_data <- binner |> 
  arrange(desc(has_blakpc)) |> 
  distinct(isolate,background,binner,ratio,rep,.keep_all = T) |> 
  group_by(isolate,binner,ratio) |> 
  summarise(
    n         = n(),
    n_bin     = sum(has_blakpc),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    bin_rate    = n_bin / n
  ) %>%
  ungroup() |> 
  mutate(text = paste0(n_bin,"/",n)) %>% 
  mutate(ratio = factor(format(ratio, scientific=TRUE)))

pa <- pa_data |> 
  ggplot(aes(factor(ratio),binner))+
  geom_tile(aes(fill=bin_rate),color="black",show.legend = F)+
  geom_text(aes(label=text))+
  scale_fill_distiller(type = "seq",palette = 1,direction = 1)+
  facet_wrap(~isolate)+
  theme_minimal(base_size = 12)+
  theme(panel.grid = element_blank(),
        axis.text = element_text(colour = "black"))+
  labs(x="Ratio",y="")
pa

# Extended Data Figure6b -------------------------------------------------------
pb_data <- rbind(
  binner |> filter(has_blakpc) |> dplyr::count(binner,bin_type),
  tribble(
    ~binner, ~bin_type, ~n,
    "MetaBAT2","HQ",0
  )
)

pb <- pb_data |> 
  ggplot(aes(factor(binner, levels = c("MetaBAT2","MaxBin2", "CONCOCT","SemiBin2", "VAMB","DAS_Tool")),n))+
  geom_bar(aes(fill=bin_type),stat = "identity",width=0.7)+
  scale_y_continuous(expand = expansion(0,0.05))+
  scale_fill_manual(values = c("#BDDEBD",
                               "#7CD1D1",
                               "#4192E5"))+
  theme_classic(base_size = 12)+
  theme(axis.text = element_text(colour = "black"),
        panel.grid.major.y = element_line(colour = "grey90"))+
  xlab("")+ylab("")

# Extended Data Figure6c -------------------------------------------------------
plot_sankey <- function(bin_method){
  binner_filt <- binner |> filter(has_blakpc) |> filter(binner == bin_method)
  
  ratio_summary <- binner_filt |>
    mutate(outcome = ifelse(bin_type == "LQ", "Not retained", "MQ/HQ")) |>
    group_by(ratio) |>
    summarise(
      mqhq = n_distinct(sample[outcome == "MQ/HQ"]),
      notret = n_distinct(sample[outcome == "Not retained"]),
      detected = n_distinct(sample),
      .groups = "drop"
    ) |>
    complete(
      ratio = c(1e-1, 1e-2, 1e-3,1e-4, 1e-5, 1e-6),
      fill = list(mqhq = 0,notret = 0,detected = 0)
    ) |>
    mutate(
      undetected = 18 - detected,
      ratio_lab = case_when(
        ratio == 1e-1 ~ "1e-1",
        ratio == 1e-2 ~ "1e-2",
        ratio == 1e-3 ~ "1e-3",
        ratio == 1e-4 ~ "1e-4",
        ratio == 1e-5 ~ "1e-5",
        ratio == 1e-6 ~ "1e-6"
      )
    )
  
  plot_data <- bind_rows(
    
    # MQ/HQ flows
    ratio_summary |>
      filter(mqhq > 0) |>
      transmute(
        alluvium = paste0(ratio_lab, "_MQHQ"),
        flow_fill = "MQ/HQ",
        ratio_lab,
        Freq = mqhq
      ) |>
      crossing(axis = c("Ratio", "Detection", "Bin quality")) |>
      mutate(
        stratum = case_when(
          axis == "Ratio" ~ ratio_lab,
          axis == "Detection" ~ "Detected",
          axis == "Bin quality" ~ "MQ/HQ"
        )
      ),
    
    # Not retained flows
    ratio_summary |>
      filter(notret > 0) |>
      transmute(
        alluvium = paste0(ratio_lab, "_NotRet"),
        flow_fill = "Not retained",
        ratio_lab,
        Freq = notret
      ) |>
      crossing(axis = c("Ratio", "Detection", "Bin quality")) |>
      mutate(
        stratum = case_when(
          axis == "Ratio" ~ ratio_lab,
          axis == "Detection" ~ "Detected",
          axis == "Bin quality" ~ "Not retained"
        )
      ),
    
    # Undetected flows
    ratio_summary |>
      filter(undetected > 0) |>
      transmute(
        alluvium = paste0(ratio_lab, "_Undet"),
        flow_fill = "Undetected",
        ratio_lab,
        Freq = undetected
      ) |>
      crossing(axis = c("Ratio", "Detection")) |>
      mutate(
        stratum = case_when(
          axis == "Ratio" ~ ratio_lab,
          axis == "Detection" ~ "Undetected"
        )
      )
  ) |>
    mutate(
      axis = factor(
        axis,
        levels = c("Ratio", "Detection", "Bin quality")
      ),
      stratum = factor(
        stratum,
        levels = c(
          "1e-1", "1e-2", "1e-3",
          "1e-4", "1e-5", "1e-6",
          "Detected", "Undetected",
          "MQ/HQ", "Not retained"
        )
      )
    )
  
  plot_data |>
    ggplot(aes(x = axis, y = Freq, stratum = stratum, alluvium = alluvium)) +
    geom_alluvium(aes(fill = flow_fill), width = 0.25, alpha = 0.65, curve_type = "xspline") +
    geom_stratum(aes(fill = stratum), width = 0.25, color = "black", linewidth = 0.4) +
    geom_text(
      stat = "stratum", size = 3.5, lineheight = 0.9,
      aes(
        label = paste0(
          after_stat(stratum),
          "\n(n = ",
          after_stat(count),
          ")"
        )
      )
    ) +
    scale_x_discrete(limits = c("Ratio", "Detection", "Bin quality"), expand = c(0.12, 0.12)) +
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
        "Not retained" = "#BDBDBD"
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
    labs(x = NULL, y = NULL) +
    ggtitle(bin_method)
  
}

pc <- list()
for (i in c("MetaBAT2","MaxBin2", "CONCOCT","SemiBin2", "VAMB","DAS_Tool")) {
  pc[[i]] <- plot_sankey(i)
}

pc <- wrap_plots(pc)

# Extended Data Figure6d -------------------------------------------------------
cpe <- fread("投稿/nature microbiology/source_data_ef6def_cpe-bin.tsv")

pd_data <- cpe %>% 
  dplyr::count(binner,bin_type) %>% 
  mutate(bin_type=factor(bin_type,levels=c("LQ","MQ","HQ")))

pd_data <- rbind(
  pd_data,
  data.frame(binner="MetaBAT2",bin_type=c("LQ","MQ","HQ"),n=0)
) %>% 
  mutate(binner = factor(binner, levels = c("MetaBAT2","MaxBin2", "CONCOCT","SemiBin2", "VAMB","DAS_Tool")))

pd <- pd_data %>% 
  ggplot(aes(binner,n))+
  geom_bar(aes(fill=bin_type),stat = "identity",width=0.7)+
  scale_fill_manual(values = c("#BDDEBD", "#7CD1D1", "#4192E5"))+
  scale_y_continuous(expand = expansion(c(0,0.01)))+
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "", y = "Count", fill = "Bin Type")

pd

# Extended Data Figure6e -------------------------------------------------------
cpe <- fread("投稿/nature microbiology/source_data_ef6def_cpe-bin.tsv")

binner_colors <- c(
  "MetaBAT2" = "#D62728", "SemiBin2" = "#1F77B4", "DAS_Tool" = "#FF7F0E",
  "MaxBin2"  = "#2CA02C", "CONCOCT"  = "#9467BD", "VAMB"     = "#17BECF"
)

binner_data <- cpe |> 
  filter(`Genome size (bp)`>=4000000 & `Genome size (bp)`<=6000000) |> 
  dplyr::count(binner) |> 
  mutate(proportion = n / sum(n))

pe <- cpe %>%
  ggplot(aes(x = `Genome size (bp)`, y = `# contigs`,
             color = binner, shape = bin_type)) +
  geom_point(size = 3, alpha = 0.85) +
  annotate("rect",xmin=4000000, xmax = 6000000, ymin = -Inf, ymax= Inf,fill = "grey65",alpha=0.5)+
  annotate("text",x = 3000000,y = 1500,label="4-6 Mb")+
  scale_x_log10(labels = label_number(scale_cut = cut_short_scale())) +
  scale_color_manual(values = binner_colors, name = "Binner") +
  scale_shape_discrete(name = "Spike-in Ratio") +
  labs(x = "Bin size", y = "Contig Numbers") +
  theme_bw(base_size = 12)+
  theme(axis.text = element_text(colour = "black"),
        panel.grid = element_blank())

pe_pie <- ggplot(binner_data, aes(x = "", y = n, fill = binner)) +
  geom_col(width = 1, color = "white", linewidth = 0.5) +
  coord_polar(theta = "y") +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 3.5) +
  scale_fill_manual(values =  c(
    "SemiBin2" = "#1F77B4", "DAS_Tool" = "#FF7F0E",
    "MaxBin2"  = "#2CA02C", "CONCOCT"  = "#9467BD", "VAMB"     = "#17BECF"
  ))+
  theme_void(base_size = 12) +
  theme(
    legend.title = element_blank(),
    legend.text = element_text(size = 11)
  )

pe <- pe + patchwork::inset_element(pe_pie, left = 0.04, bottom = 0.56,
                              right = 0.44, top = 0.96, align_to = "panel")

pe

# Extended Data Figure5f -------------------------------------------------------
bin_spikein <- fread("投稿/nature microbiology/source_data_fig4d_spikein-multi-binner.tsv") %>% filter(has_blakpc)
bin_cpe <- fread("投稿/nature microbiology/source_data_ef6def_cpe-bin.tsv")

pf_data <- rbind(
  bin_spikein %>% select(Marker_lineage,binner) %>% mutate(dataset="spike-in"),
  bin_cpe %>% select(Marker_lineage=`Marker lineage`,binner) %>% mutate(dataset="CPE cohort")
) |> 
  mutate(
    binner = toupper(binner),
    binner = ifelse(binner == "DASTOOL", "DAS_TOOL", binner),
    binner = factor(
      binner,
      levels = c("METABAT2", "MAXBIN2", "CONCOCT", "SEMIBIN2", "VAMB", "DAS_TOOL"),
      labels = c("MetaBAT2", "MaxBin2", "CONCOCT", "SemiBin2", "VAMB", "DAS_Tool")
    )
  ) 

binner_colors <- c(
  "MetaBAT2" = "#D62728", "SemiBin2" = "#1F77B4", "DAS_Tool" = "#FF7F0E",
  "MaxBin2"  = "#2CA02C", "CONCOCT"  = "#9467BD", "VAMB"     = "#17BECF"
)

pf <- pf_data %>% 
  ggplot(aes(y=Marker_lineage))+
  geom_bar(aes(fill = binner),width=0.7)+
  geom_hline(yintercept = 0,linetype = 1)+
  geom_vline(xintercept = 0,linetype = 1)+
  scale_x_continuous(expand = expansion(c(0,0.01)))+
  scale_fill_manual(values = binner_colors)+
  facet_grid(~dataset)+
  theme_minimal(base_size = 12) +
  theme(
    axis.text = element_text(colour = "black"),
    legend.position = "bottom",
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    #panel.spacing = unit(0, "lines"), # 去除分面间距，使看起来像一个整体
    strip.background = element_blank(), # 可选：去除分面标签背景
    strip.text = element_text(margin = margin(0,0,2,0)) # 调整标签边距
  ) 
pf
