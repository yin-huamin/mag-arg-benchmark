library(tidyverse)
library(data.table)
library(RColorBrewer)

# Extended Data Figure4a -------------------------------------------------------
kma_read <- openxlsx::read.xlsx("Supplementary Table.xlsx",sheet = "S7",startRow = 2)
colnames(kma_read)[1:3] <- c("Individual.Code","Visit.ID","run_accession")

pa_data <- kma_read %>% 
  select(Individual.Code,Visit.ID,run_accession,
         Template_Coverage,Template_Identity,Depth) %>% 
  mutate(
    across(c(Template_Coverage, Template_Identity, Depth),
           ~ tidyr::replace_na(.x, 0)),
    sample_type = if_else(
      Template_Coverage > 75 | Template_Identity > 75,
      "Detected","Undetected"
    )
  )

pa <- pa_data %>% 
  ggplot(aes(Template_Coverage,Template_Identity))+
  geom_point(aes(size = log10(Depth+1), 
                 fill = factor(sample_type, levels = c("Undetected","Detected"))), 
             color="black",shape=21, alpha = 0.85) +
  ggsci::scale_fill_aaas(name="")+
  scale_size_continuous(name = "log10(Depth+1)") +
  theme_bw(base_size = 12)+
  theme(axis.text = element_text(colour = "black"))+
  labs(x = "Template coverage (%)", y = "Template identity (%)", color = NULL)
pa

# Extended Data Figure4b -------------------------------------------------------
pb_data <- crossing(
  id_thr  = seq(0, 100, by = 5),
  cov_thr = seq(0, 100, by = 5)
) %>%
  mutate(n_detected = map2_int(id_thr, cov_thr, ~ kma_read %>%
                                 filter(Template_Identity >= .x,
                                        Template_Coverage >= .y) %>%
                                 distinct(run_accession) %>% nrow()),
         min_depth = map2_dbl(id_thr, cov_thr, ~ kma_read %>%
                                filter(Template_Identity >= .x,
                                       Template_Coverage >= .y) %>%
                                slice_min(Depth,n = 1) %>% 
                                pull(Depth) %>% min())
  ) %>% 
  mutate(depth = case_when(min_depth>5~">5",
                           min_depth>1~"1-5",
                           TRUE ~ "≤1")
  ) %>% 
  mutate(depth = factor(depth,levels = c(">5","1-5","≤1")))

pb <- ggplot(pb_data, aes(id_thr, cov_thr, fill = depth)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = n_detected), size = 3) +
  # scale_fill_gradient(low = "#F6EFE9", high = "#A23B72",
  #                     limits = c(0, N_TOTAL)) +
  scale_fill_manual(values = c("#FC8D62","#E5C494","#B3B3B3"))+
  scale_x_continuous(expand = expansion(c(0,0)), breaks = seq(0, 100, 10)) +
  scale_y_continuous(expand = expansion(c(0,0)), breaks = seq(0, 100, 10)) +
  theme_bw(base_size = 12)+
  theme(axis.text = element_text(colour = "black"))+
  labs(x = "Template Identity ≥ (%)",
       y = "Template Coverage ≥ (%)",
       fill = "Depth")

# Extended Data Figure4c -------------------------------------------------------
pc_data <- fread("source_data_ef4c_short-long-plasmid-compare.tsv")

pal_ind <- c(
  "fam0457-T" = "#E64B35FF", "fam0509-T" = "#4DBBD5FF", "fam0511-T" = "#00A087FF",
  "fam0512-T" = "#3C5488FF", "fam0513-T" = "#F39B7FFF", "fam0528-T" = "#8491B4FF",
  "fam1674-T" = "#91D1C2FF"
)

pc <- ggplot(pc_data, aes(factor(position), Count, fill = individual)) +
  geom_point(colour = "black", shape = 25, size = 6) +
  scale_fill_manual(values = pal_ind, name = "Individual") +
  facet_wrap(~ cohort + boundary, ncol = 4, scales = "free") +
  labs(x = NULL, y = "Count") +
  theme_bw(base_size = 12) +
  theme(axis.text = element_text(colour = "black"),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        panel.grid = element_blank(),
        strip.background = element_blank())

pc
# Extended Data Figure4d -------------------------------------------------------
pd_data <- fread("source_data_ef4d_cpemeta-contig-nt-blastn.tsv")

pal_species_nt <- c("Klebsiella pneumoniae"    = "#E41A1C",
                    "Klebsiella quasipneumoniae" = "#FB9A99",
                    "Serratia marcescens"        = "#377EB8",
                    "Pseudomonas aeruginosa"     = "#4DAF4A",
                    "Citrobacter freundii"       = "#FF7F00",
                    "Morganella morganii"        = "#984EA3")

pd <- ggplot(pd_data, aes(x = contig, y = count, fill = species)) +
  geom_col(width = 0.8, color = "grey30", linewidth = 0.2) +
  scale_fill_manual(values = pal_species_nt, name = "Species (NT top20 hits)") +
  scale_y_continuous(expand = expansion(c(0,0.01)))+
  labs(x = "Contig", y = "Hit count") +
  coord_flip() +
  theme_classic(base_size = 12, base_family = "Arial") +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth = 0.3, color = "grey90"),
    axis.text = element_text(size = 12, color = "black"),
    plot.title = element_text(size = 12, face = "bold", hjust = 0)
  )+
  theme(axis.text.y = element_text(size = 12),
        legend.position = "bottom",
        legend.key.size = unit(0.3, "cm"))
pd

# Extended Data Figure4e -------------------------------------------------------
pe_data <- fread("source_data_ef4e_cpemeta-contig-compare-with-globiso.tsv")

pe <- pe_data %>% 
  ggplot(aes(sseqid,qseqid))+
  geom_tile(aes(fill=pident),color="white")+
  scale_x_discrete(expand = expansion(c(0,0)))+
  scale_y_discrete(expand = expansion(c(0,0)))+
  scale_fill_distiller(type = "seq",palette = 7,direction = 1)+
  theme_bw(base_size = 12)+
  theme(axis.text = element_text(size = 10,color = "black"),
        axis.text.x = element_text(angle = 45,hjust = 1))+
  labs(y="CPE blaKPC Contigs", x="KP IncU plasmid")

pe
