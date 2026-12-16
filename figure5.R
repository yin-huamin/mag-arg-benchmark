rm(list=ls())
rm(list=ls());gc()
library(tidyverse)
library(data.table)
library(openxlsx)

# Figure5A ---------------------------------------------------------------------
pa_data <- fread("source_data_fig5a_otherARG.tsv")
pa_data <- pa_data %>% filter(dataset=="CPE")

amr_keep <- pa_data$`Element symbol`[pa_data$molecule_type=="plasmid"] %>% unique()

pa <- pa_data %>% 
  filter(`Element symbol` %in% amr_keep) %>%
  group_by(`Element symbol`) %>%
  mutate(count = n()) %>%
  #filter(count>10) %>% 
  ggplot(aes(x=reorder(`Element symbol`,count,decreasing = T)))+
  geom_bar(aes(fill=molecule_type),width=0.7)+
  scale_y_continuous(expand = expansion(c(0, 0.05)))+
  ggsci::scale_fill_d3()+
  #facet_grid(Class~dataset,scales = "free_y",space = "free")+
  facet_grid(. ~ Class, scales = "free", space = "free")+
  theme_classic(base_size = 12)+
  theme(axis.text = element_text(color = "black"),
        axis.text.x = element_text(angle = 90,vjust = 0.5,hjust = 1),
        strip.background = element_rect(color = NA),
        panel.grid.major.y = element_line(colour = "grey90"),
        panel.spacing = unit(c(0.1),"cm"))+
  labs(x="", y= "ARG positive samples")
pa

# Figure5B ---------------------------------------------------------------------
pb_data <- openxlsx::read.xlsx("Supplementary Table.xlsx", sheet = "S18")

pb_data <- pb_data %>% 
  pivot_longer(Read:DAS_Tool,names_to = "method",values_to = "count")

pb <- pb_data %>% 
  filter(method %in% c("Read","Contig")) %>% 
  mutate(method = factor(method,levels=c("Read","Contig","MAG"))) %>% 
  group_by(ARG,method) %>% 
  summarise(total = n(),
            number = sum(count),
            ratio = number / total) %>% 
  ggplot(aes(ARG,number))+
  geom_bar(aes(fill=method),stat = "identity",position = position_dodge2(),width=0.7)+
  scale_fill_manual(values = c("#1f77b4", "#ff7f0e", "#d62728")) +
  scale_y_continuous(expand = expansion(c(0,0.05)))+#,labels = scales::label_percent()
  theme_classic(base_size = 12)+
  theme(axis.text = element_text(colour = "black"),
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
  labs(x="",y="")

# Figure5C ---------------------------------------------------------------------
pc_data <- openxlsx::read.xlsx("Supplementary Table.xlsx", sheet = "S18")

pc_data <- pc_data %>% 
  pivot_longer(Read:DAS_Tool,names_to = "method",values_to = "count")

pc <- pc_data %>% 
  filter(method!="MAG") %>% 
  group_by(ARG, method) %>% 
  summarise(ratio = sum(count) / n()) %>% 
  mutate(
    method = factor(
      method,
      levels = c("DAS_Tool","SemiBin2","VAMB","CONCOCT","MaxBin2","MetaBAT2","Contig","Read"),
      labels = c("DAS_Tool","SemiBin2","VAMB","CONCOCT","MaxBin2","MetaBAT2","Contig","Read")
    ),
    level = case_when(
      method=="Read" ~ "Read-level",
      method=="Contig" ~ "Contig-level",
      TRUE ~ "Bin-level"
    ),
    level = factor(level, levels = c("Read-level","Contig-level","Bin-level"))
  ) %>% 
  ggplot(aes(ARG,method))+
  geom_tile(aes(fill=ratio),color="black")+
  geom_text(aes(label=round(ratio,2)))+
  scale_fill_distiller(type = "seq",palette = 1,direction = 1)+
  #facet_grid(level~., scale="free",space="free", switch="y")+
  facet_wrap(level~., scale="free_y",space="free_y",strip.position = "left")+
  theme_minimal(base_size = 12)+
  theme(panel.grid = element_blank(),
        axis.text = element_text(colour = "black"),
        axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),
        strip.placement = "outside")+
  labs(x="",y="")

# Figure5D --------------------------------------------------------------------
pd_data <- fread("source_data_fig5d_otherARG-multibin.tsv")

pd <- pd_data %>% 
  ggplot(aes(x = 1, y = n, fill = bin_type)) +
  geom_col(
    width = 1,
    color = "white",
    linewidth = 0.3,
    position = position_fill(reverse = TRUE)
  ) +
  coord_polar(theta = "y", start = 0) +
  facet_grid(method ~ arg, drop = FALSE,scales="free") +
  scale_fill_manual(
    values = c(
      "Undetected" = "#F0F0F0",
      "LQ"         = "#CBE6CB",
      "MQ/HQ"      = "#3F8F5B"
    )
  ) +
  xlim(0.5, 1.5) +
  theme_void() +
  theme(
    strip.text = element_text(size = 12),
    legend.title = element_blank(),
    legend.text = element_text(size = 12),
  )
pd
