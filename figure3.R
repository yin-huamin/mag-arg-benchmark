rm(list=ls())
rm(list=ls());gc()
library(tidyverse)
library(data.table)
library(openxlsx)

# Figure3A -------------------------
pa_data <- openxlsx::read.xlsx("Supplementary Table.xlsx",sheet = "S10",startRow = 2)

pa_data <- pa_data %>% 
  mutate(database = case_when(
    str_detect(Download_url, "gcMeta") ~ "gcMeta",
    str_detect(Download_url, "HRGM2") ~ "HRGM2",
    TRUE ~ "UHGG2"
  )) %>% 
  select(genome_name,database,`blaCTX-M-1`:blaTEM) 

pa_data <- pa_data %>% 
  pivot_longer(`blaCTX-M-1`:blaTEM,names_to = "Product",values_to = "existence") %>% 
  filter(!is.na(existence))

x_order <- pa_data %>% dplyr::count(Product,sort = T) %>% pull(Product)
x_order <- c(x_order,"blaKPC")
text_df <- pa_data %>% dplyr::count(Product) %>% dplyr::mutate(prop = paste0(round(n/2700*100,2),"%")) %>% as.data.frame()
text_df <- rbind(text_df,
                 data.frame(Product="blaKPC",n=0,prop="0%")
)

pa <- rbind(pa_data,
            data.frame(genome_name="none",database="UHGG2",Product="blaKPC",existence="")) %>% 
  ggplot(aes(y=factor(Product,levels = rev(x_order))))+
  geom_bar(aes(fill=database),width=0.7)+
  scale_x_continuous(expand = expansion(c(0,0.2)))+
  ggsci::scale_fill_d3()+
  geom_text(aes(x=n,y=Product,label = prop),data = text_df,hjust= -0.05)+
  theme_classic(base_size = 12)+
  labs(x="Genomes", y="")
pa

# Figure3C -------------------------
library(scales)

pc_data <- openxlsx::read.xlsx("Supplementary Table.xlsx",sheet = "S12")

pc_data <- pc_data |>
  mutate(category = ifelse(is.na(blaKPC),"Lost","Detected"))|>
  distinct(genome_name,category) |>
  distinct(genome_name,.keep_all = T) |>
  count(category) |>
  mutate(pct = n / sum(n), 
         label = percent(pct, accuracy = 0.1)) 
  
pc <- pc_data |>
  ggplot(aes(x = "", y = n, fill = category)) +
  geom_col(width = 1, color = "white",show.legend = F) +
  scale_fill_manual(values = c("#FB8072","#80B1D3"))+
  coord_polar(theta = "y",start = 0.83) +
  theme_void() +
  geom_text(aes(label = paste0(category," (N=",n,")\n",label)), 
            position = position_stack(vjust = 0.5), size = 5) +
  labs(title = "", fill = NULL)

# Figure3D ---------------------------------------------------------------------
group_levels <- c(
  "Detected: within blaKPC Bin",
  "Detected: within isolate",
  "Lost: within isolate"
)

pd_data <- fread("source_data_fig3d_isobin-gc.tsv")

pd_data <- pd_data %>%
  mutate(group = factor(group, levels = group_levels), 
         gc_diff_med = abs(as.numeric(gc_diff_med))) 

pd_data_filt <- pd_data %>%
  filter(group!="Lost: within isolate") %>%
  select(genome_name, group, gc_diff_med) 
pd_data_filt <- tidyr::pivot_wider(pd_data_filt, names_from = group, values_from = gc_diff_med)

pd_data_p <- tibble(
  group1 = group_levels[c(1, 2, 1)],
  group2 = group_levels[c(2, 3, 3)],
  p = c(
    wilcox.test(pd_data_filt$`Detected: within blaKPC Bin`, pd_data_filt$`Detected: within isolate`,
                paired = TRUE,exact = F)$p.value,
    wilcox.test(gc_diff_med ~ group, data = pd_data %>% filter(group!="Detected: within blaKPC Bin"),
                exact = FALSE)$p.value,
    wilcox.test(gc_diff_med ~ group, data = pd_data %>% filter(group!="Detected: within isolate"),
                exact = FALSE)$p.value
  ),
  y.position = max(pd_data$gc_diff_med) +
    c(0.03, 0.23, 0.43) * max(diff(range(pd_data$gc_diff_med)), 0.005),
  p_label = if_else(p < 0.01, sprintf("P = %.2e", p), sprintf("P = %.2f", p))
)

pd <- ggplot(pd_data, aes(group, gc_diff_med)) +
  geom_boxplot(aes(fill = group), alpha = 0.70, width = 0.7,
               outlier.shape = NA, color = "black", linewidth = 0.7) +
  geom_jitter(aes(color = group), width = 0.08, height = 0, size = 1.8) +
  scale_fill_manual(values = setNames(c("#D62728", "#FF7F0E", "#1F77B4"), group_levels),
                    aesthetics = c("fill", "colour"), guide = "none") +
  ggpubr::stat_pvalue_manual(pd_data_p, label = "p_label", tip.length = 0.01,
                             bracket.size = 0.4, size = 3.3) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.10))) +
  labs(x = NULL, y = expression(Delta * GC)) +
  theme_classic(base_size = 12) +
  theme(axis.text = element_text(colour = "black"), axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

# Figure3E ---------------------------------------------------------------------
pe_data <- fread("source_data_fig3e_isobin-tnf.tsv")
pe_data <- pe_data %>%
  mutate(group = factor(group, levels = group_levels),
         dist_med = as.numeric(dist_med))

pe_data_filt <- pe_data %>%
  filter(group!="Lost: within isolate") %>%
  transmute(genome_name, group, dist_med = abs(dist_med))
pe_data_filt <- tidyr::pivot_wider(pe_data_filt, names_from = group, values_from = dist_med)

pe_data_p <- tibble(
  group1 = group_levels[c(1, 2, 1)],
  group2 = group_levels[c(2, 3, 3)],
  p = c(
    wilcox.test(pe_data_filt$`Detected: within blaKPC Bin`, pe_data_filt$`Detected: within isolate`,
                paired = TRUE, exact = FALSE)$p.value,
    wilcox.test(dist_med ~ group, data = pe_data %>% filter(group!="Detected: within blaKPC Bin"),
                exact = FALSE)$p.value,
    wilcox.test(dist_med ~ group, data = pe_data %>% filter(group!="Detected: within isolate"),
                exact = FALSE)$p.value
  ),
  p.adj = p.adjust(p, method = "BH"),
  y.position = max(pe_data$dist_med, na.rm = TRUE) +
    c(0.03, 0.23, 0.43) * max(diff(range(pe_data$dist_med, na.rm = TRUE)), 0.005),
  p_label = if_else(p < 0.001, sprintf("P = %.1e", p), sprintf("P = %.3f", p))
)
print(pe_data_p)


pe <- ggplot(pe_data, aes(group, dist_med)) +
  geom_boxplot(aes(fill = group), alpha = 0.70, width = 0.7,
               outlier.shape = NA, color = "black", linewidth = 0.7) +
  geom_jitter(aes(color = group), width = 0.08, height = 0, size = 1.8) +
  scale_fill_manual(values = setNames(c("#D62728", "#FF7F0E", "#1F77B4"), group_levels),
                    aesthetics = c("fill", "colour")) +
  ggpubr::stat_pvalue_manual(pe_data_p, label = "p_label", tip.length = 0.01,
                             bracket.size = 0.4, size = 3.3) +
  coord_cartesian(ylim = c(0.005, max(0.03, pe_data_p$y.position + 0.001))) +
  labs(x = NULL, y = "ΔTNF Euclidean distance") +
  theme_classic(base_size = 12) +
  theme(axis.text = element_text(colour = "black"), axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

pe

# Figure3F ---------------------------------------------------------------------
pf_data <- fread("source_data_fig3f_isobin-depth.tsv")
pf_data <- pf_data %>%
  mutate(group = factor(group, levels = group_levels), 
         log2depthFC = as.numeric(log2depthFC))

pf_data_filt <- pf_data %>%
  filter(group!="Lost: within isolate") %>%
  transmute(genome_name, group, log2depthFC = abs(log2depthFC))
pf_data_filt <- tidyr::pivot_wider(pf_data_filt, names_from = group, values_from = log2depthFC)

pf_data_p <- tibble(
  group1 = group_levels[c(1, 2, 1)],
  group2 = group_levels[c(2, 3, 3)],
  p = c(
    wilcox.test(pf_data_filt$`Detected: within blaKPC Bin`, pf_data_filt$`Detected: within isolate`,
                paired = TRUE,exact = F)$p.value,
    wilcox.test(log2depthFC ~ group, data = pf_data %>% filter(group!="Detected: within blaKPC Bin"),
                exact = FALSE)$p.value,
    wilcox.test(log2depthFC ~ group, data = pf_data %>% filter(group!="Detected: within isolate"),
                exact = FALSE)$p.value
  ),
  y.position = max(pf_data$log2depthFC) +
    c(0.03, 0.23, 0.43) * max(diff(range(pf_data$log2depthFC)), 0.005),
  p_label = if_else(p < 0.0001, sprintf("P = %.1e", p), sprintf("P = %.3f", p))
)
pf_data_p

pf <- ggplot(pf_data, aes(group, log2depthFC)) +
  geom_boxplot(aes(fill = group), alpha = 0.70, width = 0.7,
               outlier.shape = NA, color = "black", linewidth = 0.7) +
  geom_jitter(aes(color = group), width = 0.08, height = 0, size = 1.8) +
  scale_fill_manual(values = setNames(c("#D62728", "#FF7F0E", "#1F77B4"), group_levels),
                    aesthetics = c("fill", "colour")) +
  ggpubr::stat_pvalue_manual(pf_data_p, label = "p_label", tip.length = 0.01,
                             bracket.size = 0.4, size = 3.3) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.10))) +
  labs(x = NULL, y = "\u0394Depth") +
  theme_classic(base_size = 12) +
  theme(axis.text = element_text(colour = "black"), axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

# Figure3G,H,I -----------------------------------------------------------------------------------------
bin_comp <- fread("source_data_fig3g-j_isobin-bincompare.tsv")

pghi_data <- bin_comp %>%
  pivot_longer(cols = c(BinLength, NumContigs, CV), names_to = "attribute", values_to = "value") %>%
  mutate(attribute = factor(attribute, levels = c("BinLength", "NumContigs", "CV"),
                            labels = c("Bin length", "No. of contigs", "Depth CV")),
         blakpc = factor(blakpc, levels = c("blaKPC+ Bin", "blaKPC- Bin"))) %>%
  filter(!is.na(blakpc), is.finite(value))

pghi_data_p <- pghi_data %>%
  group_by(attribute) %>%
  summarise(p = wilcox.test(value ~ blakpc, exact = FALSE)$p.value, .groups = "drop") %>%
  mutate(p_label = case_when(
    is.na(p) ~ "P = NA",
    p < 0.0001 ~ sprintf("P = %.1e", p),
    TRUE ~ paste0("P = ", signif(p, 2))
  ))
pghi_data_p

pghi <- ggplot(pghi_data, aes(blakpc, value)) +
  geom_boxplot(aes(fill = blakpc), outliers = FALSE, show.legend = FALSE) +
  facet_wrap(. ~ attribute, scales = "free_y",
             labeller = labeller(attribute = setNames(pghi_data_p$p_label, pghi_data_p$attribute))) +
  ggsci::scale_fill_npg() +
  scale_y_continuous(labels = scales::label_number()) +
  theme_bw(base_size = 12) +
  theme(axis.text = element_text(colour = "black"),
        axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1),
        strip.background = element_blank()) +
  labs(x = NULL, y = NULL)

# Figure 3J ---------------------------------------------------------------------
bin_comp <- fread("source_data_fig3g-j_isobin-bincompare.tsv")

pj_data <- bin_comp %>%
  filter(blakpc == "blaKPC+ Bin") %>%
  mutate(quality = factor(
    case_when(Completeness > 50 & Contamination < 10 ~ "MQ/HQ Bins",
              TRUE ~ "LQ Bins"),
    levels = c("MQ/HQ Bins", "LQ Bins")
  )) %>%
  count(quality, name = "Freq", .drop = FALSE) %>%
  mutate(xmin = 1, xmax = 1.36, ymax = cumsum(Freq), ymin = ymax - Freq)

pj_data <- bind_rows(
  tibble(quality = "blaKPC+ Bins", Freq = sum(pj_data$Freq),
         xmin = 0, xmax = 0.36, ymin = 0, ymax = Freq),
  pj_data
) %>%
  mutate(label = sprintf("bold(atop(%s, '(n = %d)'))",
                         if_else(quality == "blaKPC+ Bins", "bolditalic(bla)[KPC]^'+'~Bins",
                                 sprintf("'%s'", quality)), Freq))

pj <- ggplot(pj_data) +
  geom_polygon(
    data = tibble(x = c(0.36, 1, 1, 0.36),
                  y = c(0, 0, pj_data$Freq[pj_data$quality == "MQ/HQ Bins"], max(pj_data$Freq))),
    aes(x, y), fill = "#73A5C7"
  ) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = quality),
            colour = "#BCBDC0", linewidth = 0.4) +
  geom_text(data = filter(pj_data, Freq > 0),
            aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = label),
            parse = TRUE, size = 4.2) +
  scale_fill_manual(values = c("blaKPC+ Bins" = "#319C87", "LQ Bins" = "#A8A9AD",
                               "MQ/HQ Bins" = "#2B77AA"), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0.07, 0.12))) +
  scale_y_continuous(expand = expansion(mult = 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Bin quality assessment", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), axis.text = element_blank(),
        axis.ticks = element_blank(), axis.title.x = element_text(margin = margin(t = 7)),
        plot.margin = margin(5, 12, 8, 12))

pj