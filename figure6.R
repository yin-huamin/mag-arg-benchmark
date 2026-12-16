rm(list=ls());gc()
library(tidyverse)
library(data.table)
library(openxlsx)
library(scales)
library(ggpubr)
library(patchwork)

# Figure6A ----
pa_data_pop <- openxlsx::read.xlsx("Supplementary Table.xlsx",sheet = "S19",startRow = 2)
pa_data_balf <- openxlsx::read.xlsx("Supplementary Table.xlsx",sheet = "S20")

pa_data <- rbind(
  pa_data_pop |> select(Template_Identity,Template_Coverage,Depth) |> mutate(dataset = "population"),
  pa_data_balf |> select(Template_Identity,Template_Coverage,Depth,dataset =study_accession)
)

pa <- pa_data |>
  mutate(across(c(Template_Identity, Template_Coverage, Depth), ~ tidyr::replace_na(.x, 0))) |>
  mutate(category = case_when(
    Template_Identity >= 90 & Template_Coverage >= 90 ~ case_when(
      Depth >= 5 ~ "High-confidence",
      Depth >= 3 ~ "Probable",
      TRUE       ~ "Low-depth"
    ),
    Template_Identity >= 75 | Template_Coverage >= 75 ~ "Candidate",
    TRUE ~ "Negative"
  )) |>
  count(dataset,category) %>% 
  mutate(pct = n / sum(n), 
         label = percent(pct, accuracy = 0.1)) %>% 
  ggplot(aes(x = "", y = n, fill = category)) +
  geom_col(width = 1, color = "white") +
  scale_fill_manual(values = c("Negative"="#1f77b4", "Probable"="#A65628","Candidate"="#ff7f0e","High-confidence"="#E41A1C")) +
  coord_polar(theta = "y",start = 0.83) +
  facet_wrap(.~dataset,scales="free") +
  theme_void() +
  geom_text(aes(label = paste0("n = ",n)), 
            position = position_stack(vjust = 0.5), size = 5) +
  labs(title = "", fill = NULL)

pa


# Figure6B ---------------------------------------------------------------------
arg_sum = fread("source_data_fig6bcd_populationARG-screen.tsv")

pb_data <- rbind(
  arg_sum %>% filter(n_mag>50 & n_contig>50) %>% arrange(desc(n_mag)) %>% mutate(x_facet = "MAG & Contig"),
  arg_sum %>% filter(n_contig_only_plas>50) %>% arrange(desc(n_contig_only_plas)) %>% filter(row_number()<=10) %>% mutate(x_facet = "Contig")
) %>% unique()

pb_data <- rbind(
  pb_data,
  arg_sum %>% 
    filter(n_neither>1900) %>% 
    filter(Class %in% pb_data$Class) %>% 
    mutate(firstl = substr(ARG,1,1), .before=ARG) %>% group_by(firstl) %>% filter(row_number()<=1) %>% ungroup() %>% select(-firstl) %>% 
    dplyr::slice_sample(n = 5) %>% arrange(desc(n_mag)) %>% mutate(x_facet = "Both Loss")
) %>% unique()

class_order <- pb_data %>%
  group_by(Class) %>%
  summarise(total = sum(n_mag, na.rm = TRUE)) %>%
  arrange(desc(total)) %>%
  pull(Class)
pb_data$Class <- factor(pb_data$Class, levels = class_order)
pb_data$ARG <- factor(pb_data$ARG, levels = pb_data$ARG)
pb_data$x_facet <- factor(pb_data$x_facet, levels = c("MAG & Contig", "Contig", "Both Loss"))

pb_up <- pb_data %>% 
  ggplot(aes(ARG,n_mag))+
  geom_bar(aes(fill=Class), stat = "identity",width=0.7,colour = "black", linewidth = 0.15)+
  scale_y_continuous(expand = expansion(c(0,0.05)))+
  scale_fill_manual(values = c(
    "EFFLUX" = "#8C564BFF",
    "NITROFURAN/PHENICOL/QUINOLONE/TETRACYCLINE" = "#4DAF4A",
    "FOSFOMYCIN" = "#9467BDFF",
    "BETA-LACTAM" = "#D62728FF",
    "PHENICOL/QUINOLONE" = "#17BECFFF",
    
    "SULFONAMIDE" = "#AEC7E8FF",
    "TETRACYCLINE" = "#FFBB78FF",
    "TRIMETHOPRIM" = "#98DF8AFF",
    "AMINOGLYCOSIDE" = "#FF9896FF",
    "AMINOGLYCOSIDE/QUINOLONE" = "#C5B0D5FF",
    "QUINOLONE" = "#C49C94FF"
  ), breaks = class_order)+
  facet_wrap(.~x_facet, scales="free_x",space="free_x")+
  theme_classic(base_size = 12)+
  theme(axis.text = element_text(color = "black"),
        axis.text.x = element_text(angle=90,hjust = 1,vjust = 0.5),
        strip.background = element_blank(),
        strip.text = element_blank())+
  labs(x="",y="Detection on MAGs")

pb_down <- pb_data %>% 
  select(ARG,n_contig_chr,n_contig_plas,x_facet) %>% 
  pivot_longer(n_contig_chr:n_contig_plas,names_to = "type",values_to = "number") %>% 
  mutate(type = ifelse(str_detect(type,"plas"),"Plasmid","Chromosome"),
         ARG = factor(ARG, levels = pb_data$ARG)) %>% 
  ggplot(aes(ARG,number))+
  geom_bar(aes(fill=type), stat = "identity",width=0.7)+
  scale_y_continuous(breaks = seq(0,2000,500),
                     labels = as.character(seq(0,2000,500)),
                     expand = expansion(c(0,0.05)),)+
  coord_cartesian(ylim = c(0,2000))+
  facet_wrap(.~x_facet, scales="free_x",space="free_x")+
  ggsci::scale_fill_d3()+
  theme_classic(base_size = 12)+
  theme(axis.text = element_text(color = "black"),
        axis.text.x = element_text(angle=90,hjust = 1,vjust = 0.5),
        strip.background = element_blank(),
        strip.text = element_blank())+
  labs(x="",y="Detection on Contigs")

pb <- (pb_up / pb_down) + plot_layout(guides = "collect")
pb

# Figure6C ---------------------------------------------------------------------
pc <- arg_sum %>% 
  ggplot(aes(n_mag, n_contig))+
  geom_point(fill="grey80", color="black",pch=21,size=5)+
  geom_point(fill="red", color="black",pch=21,size=5.5,
             data = function(data){data %>% filter(n_mag<30,n_contig>50)})+
  coord_cartesian(xlim = c(0,2000),ylim = c(0,2000))+
  theme_bw(base_size = 12)+
  theme(axis.text = element_text(color = "black"),panel.grid = element_blank())+
  labs(x="MAG-level detections", y="Contig-level detections")
pc

# Figure6D ------------------------------------------------------------------------
pd_data <- arg_sum |>
  mutate(
    ratio_plas = if_else(n_contig > 0, n_contig_plas / n_contig, NA),
    loss_ratio = if_else(n_contig > 0, n_contig_only / n_contig, NA)
  )

pd <- ggscatter(pd_data %>% filter(n_contig>0), 
                x = "ratio_plas", y = "loss_ratio", 
                color = "black", fill = "grey",size = 3,shape = 21,
                add = "reg.line", conf.int = TRUE, 
                add.params = list( color = "black",fill = "lightblue"),
                cor.coef = T,
                cor.coeff.args = list(),
                cor.method = "spearman")+
  coord_cartesian(xlim = c(0,1),ylim = c(0,1))+
  scale_x_continuous(labels = scales::label_percent())+
  scale_y_continuous(labels = scales::label_percent())+
  theme_bw(base_size = 12)+
  theme(axis.text = element_text(color = "black"))+
  labs(
    x = "Plasmid localization proportion",
    y = "MAG non-detection rate"
  ) 

pd

cat("P-value:",
    sprintf("%.15e", 
            cor.test(
              pd_data$ratio_plas,
              pd_data$loss_ratio,
              method = "spearman",
              exact = FALSE
            )$p.value), 
    "\n")
