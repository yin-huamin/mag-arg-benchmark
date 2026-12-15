rm(list=ls());gc()

library(tidyverse)
library(data.table)
library(ggpubr)
library(patchwork)

arg_sum <- fread("投稿/nature microbiology/source_data_fig6bcd_populationARG-screen.tsv")

# Extended Data Figure8a -------------------------------------------------------
pa_data <- rbind(
  # MAG & Contig massive
  arg_sum %>% filter(n_mag>50 & n_contig>50) %>% arrange(desc(n_mag)) %>% mutate(x_facet = "MAG & Contig"),
  # MAG loss & Contig massive
  arg_sum %>% filter(n_contig>=5 & n_contig_only_plas>50) %>% arrange(desc(n_contig_only_plas)) %>% filter(row_number()<=10) %>% mutate(x_facet = "Contig")
) %>% unique()

class_order <- pa_data %>%
  group_by(Class) %>%
  summarise(total = sum(n_mag, na.rm = TRUE)) %>%
  arrange(desc(total)) %>%
  pull(Class)
pa_data$Class <- factor(pa_data$Class, levels = class_order)
pa_data$ARG <- factor(pa_data$ARG, levels = pa_data$ARG)
pa_data$x_facet <- factor(pa_data$x_facet, levels = c("MAG & Contig", "Contig", "Both Loss"))

pa_up <- pa_data %>% 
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

pa_down <- pa_data %>% 
  select(ARG,n_contig_chr,n_contig_plas,x_facet) %>% 
  pivot_longer(n_contig_chr:n_contig_plas,names_to = "type",values_to = "number") %>% 
  mutate(type = ifelse(str_detect(type,"plas"),"Plasmid","Chromosome"),
         ARG = factor(ARG, levels = pa_data$ARG)) %>% 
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

pa <- (pa_up / pa_down) + plot_layout(guides = "collect")
pa

# Extended Data Figure8b -------------------------------------------------------
pb_data <- arg_sum |>
  filter(n_contig > 4) |>
  mutate(
    ratio_plas = if_else(
      n_contig > 0,
      n_contig_plas / n_contig,
      NA_real_
    ),
    loss_ratio = if_else(
      n_contig > 0,
      n_contig_only / n_contig,
      NA_real_
    )
  )


cat("P-value:",
    sprintf("%.15e", 
            cor.test(
              pb_data$ratio_plas,
              pb_data$loss_ratio,
              method = "spearman",
              exact = FALSE
            )$p.value), 
    "\n")

pb <- ggpubr::ggscatter(pb_data %>% filter(n_contig>=5), 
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
pb

# Extended Data Figure8c -------------------------------------------------------
pc_data <- arg_sum |>
  mutate(
    ratio_plas = if_else(
      n_contig > 0,
      n_contig_plas / n_contig,
      NA_real_
    ),
    loss_ratio = if_else(
      n_contig > 0,
      n_contig_only / n_contig,
      NA_real_
    )
  )

cor_res <- c()
for (i in 0:5) {
  cor_res[i+1] <- with(cor.test(ratio_plas,loss_ratio,method = "spearman",exact = F)$estimate,
                       data = pc_data %>% filter(n_contig>=i))
}

pc <- data.frame(x=0:5,
                 spearman=unname(cor_res)) %>% 
  ggplot(aes(x,spearman))+
  geom_line(colour = "darkgreen", linewidth = 1)+
  #scale_x_continuous(breaks = seq(0,50,5),labels = paste0(">",seq(0,50,5)))+
  coord_cartesian(ylim = c(0.5,1))+
  theme_classic(base_size = 15)+
  theme(axis.text = element_text(color = "black"))+
  labs(x= "No. of detected sample on Contig", y = "Spearman correlation")

pc
