library(tidyverse)
library(data.table)

arg_kma <- fread("投稿/nature microbiology/source_data_ef7_otherARG-kma.tsv")
arg_stat <- openxlsx::read.xlsx("投稿/20261208_blaKPC/table_20261030.xlsx",sheet = "S18")

read_only <- arg_stat %>%
  filter(Read>0 & Contig==0) %>%
  left_join(arg_kma %>% select(sample,arg,Template_Identity,Template_Coverage,Depth))

both <- arg_stat %>%
  filter(Read>0 & Contig>0) %>%
  left_join(arg_kma %>% select(sample,arg,Template_Identity,Template_Coverage,Depth))

read_contig <- rbind(
  read_only %>% mutate(type = "Read only"),
  both %>% mutate(type = "Read & contig")
)

# Extended Data Figure7a -------------------------------------------------------
pa_data <- rbind(
  read_contig %>% dplyr::count(type) %>% mutate(arg="Total",.before = n),
  read_contig %>% dplyr::count(type,arg) 
) %>% 
  group_by(arg) %>% 
  mutate(ymax = cumsum(n),
         ymin = c(0, head(ymax, -1)),
         ymid = (ymin + ymax) / 2
  )

pa_left <- pa_data %>% 
  filter(arg=="Total") %>% 
  ggplot() +
  geom_rect(
    aes(xmin = 1.35,xmax = 2, ymin = ymin, ymax = ymax, fill = type),
    color = "white",linewidth = 0.7
  ) +
  geom_text(
    aes(x = 1.675, y = ymid, label = n),
    color = "black", size = 4.8, fontface = "bold",
  ) +
  coord_polar(theta = "y", start = 0) +
  xlim(0.45, 2.05) +
  scale_fill_manual(values = c("Read & contig" = "#539AF8", "Read only" = "#6BC67F")) +
  facet_wrap(.~arg,scales="free")+
  theme_void(base_size = 12) +
  theme(
    legend.position = "right",
    legend.title = element_blank(),
    legend.text = element_text(size = 11, color = "black"),
    plot.background = element_rect(fill = "white",color = NA),
    plot.margin = margin(5, 5, 5, 5)
  )

pa_right <- pa_data %>% 
  filter(arg!="Total") %>% 
  ggplot() +
  geom_rect(
    aes(xmin = 1.35,xmax = 2, ymin = ymin, ymax = ymax, fill = type),
    color = "white",linewidth = 0.7
  ) +
  geom_text(
    aes(x = 1.675, y = ymid, label = n),
    color = "black", size = 4.8, fontface = "bold",
  ) +
  coord_polar(theta = "y", start = 0) +
  xlim(0.45, 2.05) +
  scale_fill_manual(values = c("Read & contig" = "#539AF8", "Read only" = "#6BC67F")) +
  facet_wrap(.~arg,scales="free",ncol = 8)+
  theme_void(base_size = 12) +
  theme(
    legend.position = "right",
    legend.title = element_blank(),
    legend.text = element_text(size = 11, color = "black"),
    plot.background = element_rect(fill = "white",color = NA),
    plot.margin = margin(5, 5, 5, 5)
  )

(pa_left | pa_right) + plot_layout(widths = c(1,6),guides = "collect")

# Extended Data Figure7b -------------------------------------------------------
pb <- read_contig %>%
  mutate(type = factor(type,levels = c("Read only","Read & contig"))) %>%
  ggplot(aes(type,Depth))+
  geom_boxplot(aes(fill=type))+
  scale_fill_manual(values = c("Read & contig" = "#539AF8", "Read only" = "#6BC67F")) +
  facet_wrap(.~arg,scales="free_y",nrow=2)+
  theme_bw(base_size = 12)+
  theme(axis.text = element_text(colour = "black"),
        axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),
        strip.background = element_blank())+
  xlab("")+ylab("Depth")

# Extended Data Figure7c -------------------------------------------------------
pc_left <- read_contig %>%
  mutate(type_depth = ifelse(Depth <=5,"≤5",">5")) %>%
  dplyr::count(type,type_depth) %>% 
  mutate(
    type = factor(type, levels = c("Read only","Read & contig")),
    type_depth = factor(type_depth, levels = c(">5", "≤5"))
  ) %>%
  ggplot(aes(type,n))+
  geom_bar(aes(fill=type_depth),stat = "identity",width=0.7,position = position_dodge())+
  scale_y_continuous(expand = expansion(c(0,0)))+
  scale_fill_manual(values = c(">5" = "lightblue", "≤5" = "#FF9F4A")) + #AF8DCE
  theme_classic(base_size = 12)+
  theme(axis.text = element_text(colour = "black"),
        axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),
        strip.background = element_blank())+
  xlab("")+ylab("Samples")

pc_right <- read_contig %>%
  mutate(type_depth = ifelse(Depth <=5,"≤5",">5")) %>%
  dplyr::count(type,arg,type_depth) %>%
  mutate(type = factor(type,levels = c("Read only","Read & contig"))) %>%
  ggplot(aes(type,n))+
  geom_bar(aes(fill=type_depth), width=0.7,stat="identity")+
  scale_y_continuous(expand = expansion(c(0,0)))+
  scale_fill_manual(values = c(">5" = "lightblue", "≤5" = "#FF9F4A")) + #AF8DCE
  facet_grid(.~arg)+
  theme_classic(base_size = 12)+
  theme(axis.text = element_text(colour = "black"),
        axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),
        strip.background = element_blank())+
  xlab("")+ylab("Samples")

(pc_left | pc_right) + plot_layout(widths = c(1,6),guides = "collect")
