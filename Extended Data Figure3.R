rm(list=ls());gc()

library(tidyverse)
library(data.table)
library(openxlsx)
library(ggsci)
library(patchwork)
library(mclust)
library(ggalluvial)

rm(list=ls());gc()
setwd("D:/project/blaKPC/")

cols <- c(
  "blaKPC-2"="#DB5540",
  "blaKPC-3"="#4FB5CC",
  "blaKPC-4"="#445B89",
  "blaKPC-40"="#EB9C83",
  "blaKPC-31"="#309E88",
  "North America" = "#1F77B4",
  "Asia" = "#D62728",
  "South America" = "#2CA02C",
  "Europe"  = "#6A3D9A",
  "Oceania" = "#FF7F0E",
  "A. hydrophila"="#7F7F7F",
  "C. farmeri"="#C5B0D5",
  "C. koseri"="#9467BD",
  "P. ursingii"="#393B79",
  "E. asburiae_B"="#1F77B4",
  "E. hormaechei_C"="#AEC7E8",
  "E. coli"="#98DF8A",
  "S. nevei"="#BCBD22",
  "K. pneumoniae"="#FF7F0E",
  "K. aerogenes"="#D62728",
  "K. quasipneumoniae"="#FFBB78",
  "K. michiganensis"="#FF9896",
  "K. oxytoca"="#E377C2",
  "K. ornithinolytica"="#8C564B",
  "K. planticola"="#C49C94"
)

mge_cols <- c("Integron/IS/Transposon/ICE" = "#66C2A5",
              "Integron/IS/Transposon" = "#FC8D62",
              "Integron/Transposon" = "#8DA0CB",
              "Integron/IS" = "#E78AC3",
              "IS/Transposon" = "#A6D854",
              "Integron" = "#FCCDE5",
              "IS" = "#FFD92F",
              "Transposon" = "#E5C494",
              "Unclassifed" = "#B3B3B3")

mge <- openxlsx::read.xlsx("Supplementary Table.xlsx",sheet = "S2")

# Extended Data Figure3a -------------------------------------------------------
## 1. import data
df_all <- openxlsx::read.xlsx("Supplementary Table.xlsx",sheet = "S1")
df_kpc <- openxlsx::read.xlsx("Supplementary Table.xlsx",sheet = "S2")
df_kpc <- df_all %>% 
  filter(genome_name %in% df_kpc$genome_name) %>% 
  distinct(genome_name,.keep_all = T)

## 2. gmm
### 2.1. 拟合 GMM
df_kpc <- df_kpc %>% dplyr::rename(n_contig=`#.contigs`)
fit_kpc <- Mclust(log10(df_kpc$n_contig), G = 2)

### 2.2. 寻找两个分布的均值
means <- fit_kpc$parameters$mean
print(10^means)

### 2.3. 寻找分类阈值
cutoff_log <- mean(fit_kpc$parameters$mean)
natural_cutoff_kpc <- 10^cutoff_log

df_kpc$Type <- ifelse(df_kpc$n_contig < natural_cutoff_kpc, "Long", "Short")

pa <- ggplot(df_kpc, aes(x = n_contig, fill = Type)) +
  geom_density(alpha = 0.7)+
  ggsci::scale_fill_d3()+
  scale_x_log10() +
  scale_y_continuous(expand = expansion(c(0,0.1)))+
  geom_vline(xintercept = round(natural_cutoff_kpc), linetype = "dashed", color = "black") +
  theme_bw(base_size = 12) +
  theme(axis.text = element_text(colour = "black"),
        panel.grid.minor = element_blank()
  )+
  labs(x = "Number of Contigs (Log10 scale)",
       y = "Density")

# Extended Data Figure3b -------------------------------------------------------
pb <- ggplot(df_kpc, aes(x = n_contig, y = N50, fill = Type)) +
  geom_point(alpha = 0.5, size = 3,shape=21,show.legend = F) +
  scale_x_log10() +
  scale_y_log10(labels = function(x) { paste0(x/1000, "k") }) +
  geom_vline(xintercept = round(natural_cutoff_kpc), linetype = "dashed", color = "black") +
  ggsci::scale_fill_d3()+
  stat_ellipse() + 
  theme_bw(base_size = 12) +
  theme(axis.text = element_text(colour = "black"),
        panel.grid.minor = element_blank())+
  labs(x="Number of Contigs (Log10 scale)", y="N50 (Log10 scale)")

# Extended Data Figure3c -------------------------------------------------------
pc_data <- fread("source_data_ef3c_plasmid-pred.tsv")
pc_data <- pc_data %>% dplyr::count(yaxis)

pc <- pc_data %>%
  ggplot(aes(x = n, y = reorder(yaxis,n))) +
  geom_col(fill = "#457B9D", alpha = 0.85, width = 0.6) +
  geom_text(aes(label = n), hjust = -0.3, size = 2.5, fontface = "bold") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Number of contigs", y = NULL) +
  theme_classic(base_size = 12) +
  theme(panel.grid = element_blank())

# Extended Data Figure3d -------------------------------------------------------
pd_data <- openxlsx::read.xlsx("Supplementary Table.xlsx",sheet = "S2")
pd_data <- pd_data %>%
  rename(rep_types = `rep_type(s)`) %>%
  mutate(rep_simple = case_when(
    rep_types == "-" ~ "Unknown Rep",
    rep_types == "IncFII,rep_cluster_2183" ~ "IncFII,rep_2183",
    rep_types == "IncN" ~ "IncN",
    rep_types == "IncU" ~ "IncU",
    rep_types == "IncR" ~ "IncR",
    grepl("IncFII", rep_types)~ "IncFII(other)",
    TRUE ~ "Other"
  )) %>%
  mutate(rep_simple = factor(rep_simple,levels = rev(c("IncFII,rep_2183","IncU","IncN","IncR","IncFII(other)","Other","Unknown Rep"))))

pd_data <- rbind(
  pd_data %>% dplyr::count(rep_simple, gene, name = "n") %>%
    rename(element = gene) %>% mutate(type="blaKPC Variant"),
  pd_data %>% dplyr::count(rep_simple, continent, name = "n") %>%
    rename(element = continent) %>% mutate(type="Continent"),
  pd_data %>% dplyr::count(rep_simple, species_gtdbv226, name = "n") %>%
    mutate(species_gtdbv226 = gsub("s__","",species_gtdbv226)) %>%
    mutate(species_gtdbv226 = paste0(substr(species_gtdbv226,1,1),". ",gsub(".* ","",species_gtdbv226))) %>%
    rename(element = species_gtdbv226) %>% mutate(type="Taxonomy")
) %>%
  mutate(type = factor(type,levels = c("blaKPC Variant","Continent","Taxonomy")))

pd <- pd_data %>% 
  ggplot(aes(x=element,y=rep_simple))+
  geom_point(aes(size=n,color=element))+
  scale_color_manual(values = cols)+
  scale_size(range = c(3,7),name="Count")+
  facet_grid(.~type,scale="free",space="free")+
  theme_bw(base_size = 12)+
  theme(axis.text = element_text(colour = "black"),
        strip.text = element_text(colour = "black"),
        axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1),
        strip.background = element_blank())+
  guides(color="none")+
  labs(x="",y="")

# Extended Data Figure3e -------------------------------------------------------
pe_data <- mge %>%
  mutate(is_family = ifelse(is_family=="",NA,is_family),
         integron_type = ifelse(integron_type=="",NA,integron_type),
         tn_name = ifelse(tn_name=="",NA,tn_name)) %>%
  dplyr::mutate(
    mge_distribution = case_when(
      !is.na(integron_type) & !is.na(is_family) & !is.na(tn_name) ~ "Integron/IS/Transposon",
      !is.na(integron_type) & is.na(is_family) & !is.na(tn_name) ~ "Integron/Transposon",
      !is.na(integron_type) & !is.na(is_family) & is.na(tn_name) ~ "Integron/IS",
      is.na(integron_type) & !is.na(is_family) & !is.na(tn_name) ~ "IS/Transposon",
      !is.na(integron_type) & is.na(is_family) & is.na(tn_name) ~ "Integron",
      is.na(integron_type) & !is.na(is_family) & is.na(tn_name) ~ "IS",
      is.na(integron_type) & is.na(is_family) & !is.na(tn_name) ~ "Transposon",
      TRUE ~ "Unclassifed"
    )
  )
pe_data$mge_distribution[pe_data$contig_id=="MGYG000045952_4"] <- "Integron/IS/Transposon/ICE"

pe_data <- pe_data %>%
  dplyr::mutate(mge_distribution = factor(mge_distribution,
                                          levels=c("Integron/IS/Transposon/ICE",
                                                   "Integron/IS/Transposon",
                                                   "Integron/Transposon",
                                                   "Integron/IS",
                                                   "IS/Transposon",
                                                   "Integron",
                                                   "IS",
                                                   "Transposon",
                                                   "Unclassifed")))

pe <- pe_data %>%
  ggplot(aes(y=factor(gene,levels=rev(paste0("blaKPC-",c(2,3,4,31,40))))))+
  geom_bar(aes(fill=mge_distribution),stat = "count",width=0.7,position = position_fill())+
  theme_bw(base_size = 12)+
  scale_x_continuous(expand = expansion(c(0,0)),labels = scales::percent_format())+
  scale_fill_manual(values = mge_cols,name="MGE")+
  theme(axis.text = element_text(colour = "black"))+
  xlab("Proportion of Genomes")+ylab("")
pe

# Extended Data Figure3f -------------------------------------------------------
pf_data <- rbind(
  mge %>%
    dplyr::select(contig_id,gene,element=is_family) %>%
    separate_rows(element,sep = ";") %>%
    unique() %>%
    dplyr::count(element,gene) %>%
    dplyr::mutate(type2 = "IS element"),
  mge %>%
    dplyr::select(contig_id,gene,element=tn_name) %>%
    separate_rows(element,sep = ";") %>%
    unique() %>%
    dplyr::count(element,gene) %>%
    dplyr::mutate(type2 = "Transposon")
) %>% as.data.frame() %>%
  filter(element!="")

pf_left <- pf_data %>%
  ggplot(aes(gene,element))+
  geom_point(aes(size = n, fill=gene),pch=21,color="black",show.legend = F)+
  geom_text(aes(label=n),color="white")+
  #facet_grid(.~type2,space="free",scale="free")+
  scale_fill_npg()+
  scale_size(range = c(5,10))+
  theme_bw(base_size = 12)+
  theme(axis.text = element_text(colour = "black"),
        axis.text.x = element_text(angle = 90,vjust = 0.5,hjust = 1),
        panel.spacing.x = unit(0,"cm"),
        strip.background = element_rect(fill=NA))+
  labs(x=NULL,y=NULL)

pf_right <- pf_data %>%
  group_by(type2,element) %>%
  summarise(n=sum(n)) %>%
  ggplot(aes(y=element,x=n))+
  geom_bar(stat = "identity",width=0.7,fill="darkorange")+
  scale_x_continuous(expand = expansion(c(0,0.05)))+
  #facet_grid(.~type2,space="free",scale="free")+
  theme_classic(base_size = 12)+
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid.minor.x = element_line(colour = "grey80"),
        #panel.grid.major.y = element_line(colour = "grey"),
        panel.spacing.y = unit(0,"cm"),
        strip.background = element_blank()
  )+
  labs(x=NULL,y=NULL)

pf <- pf_left | pf_right

# Extended Data Figure3g -------------------------------------------------------
all_elem <- tibble::tribble(
  ~panel, ~xmin, ~xmax, ~fill,     ~label,
  "A",    0.5,   2.5,   "#FDB863", "IS6",
  "A",    3.0,   5.0,   "#FDB863", "IS5",
  "A",    5.5,   7.5,   "#FDB863", "ISAS1",
  "A",    8.0,  10.0,   "#FDB863", "IS1182",
  "A",   10.5,  14.5,   "#E31A1C", "blaKPC",
  "A",   15.0,  19.0,   "#4393C3", "Tn4401a",
  "A",   19.5,  23.0,   "#2166AC", "Tn4401b/d",
  "A",   23.5,  26.5,   "#88B5D4", "Tn5403",
  "A",   27.0,  30.0,   "#B2DF8A", "intI1\n(In0)",
  "B",    2.0,   5.5,   "#984EA3", "IS481",
  "B",    6.0,   8.5,   "#FDB863", "IS1182",
  "B",    9.0,  13.0,   "#E31A1C", "blaKPC",
  "B",   13.5,  17.0,   "#984EA3", "IS481",
  "B",   17.5,  20.0,   "#FDB863", "IS1182"
)

pg <- ggplot(all_elem) +
  geom_segment(
    data = tibble::tibble(panel = c("A", "B"), x = c(-0.5, 0.5), xend = c(31.5, 22)),
    aes(x = x, xend = xend, y = 1, yend = 1),
    linewidth = 2, colour = "grey75", lineend = "round"
  ) +
  geom_rect(aes(xmin = xmin, xmax = xmax, fill = fill), ymin = 0.65, ymax = 1.35,
            colour = "grey30", linewidth = 0.4) +
  geom_text(
    aes(x = (xmin + xmax) / 2, y = 1, label = label,
        colour = ifelse(label %in% c("blaKPC", "IS481", "Tn4401a", "Tn4401b/d"), "white", "black"),
        size = ifelse(label == "blaKPC", 3.5, 2.8)),
    fontface = "bold"
  ) +
  geom_path(
    data = tibble::tibble(panel = "A", x = c(10.5, 10.5, 26.5, 26.5),
                          y = c(1.42, 1.52, 1.52, 1.42)),
    aes(x, y), linewidth = 0.7, colour = "#2166AC"
  ) +
  geom_text(
    data = tibble::tribble(
      ~panel, ~x,   ~y,  ~label,                          ~colour,   ~size, ~fontface,    ~hjust,
      "A",   18.5, 1.65, "Tn4401 transposon unit",        "#2166AC", 3.5,   "bold.italic", 0.5,
      "A",   30.0, 0.45, "IncFII,rep_cluster_2183 plasmid", "grey50", 3,    "italic",      1,
      "B",   20.5, 0.45, "IncU plasmid",                 "grey50",  3,     "italic",      1,
      "B",   22.0, 1.55, "No integron / No Tn4401",       "#984EA3", 3,     "italic",      1
    ),
    aes(x, y, label = label, colour = colour, size = size, fontface = fontface, hjust = hjust)
  ) +
  scale_fill_identity() +
  scale_colour_identity() +
  scale_size_identity() +
  facet_wrap(~ panel, ncol = 1, scales = "free_x", labeller = as_labeller(c(
    A = "Tn4401-dependent (European/N. American: ST258, ST512, ST2502)",
    B = "non-Tn4401-dependent (Asian: ST11)"
  ))) +
  scale_y_continuous(limits = c(0.2, 1.8)) +
  theme_void(base_size = 12) +
  theme(strip.text = element_text(face = "bold", size = 12, hjust = 0,
                                  margin = margin(b = 5, t = 12)),
        panel.spacing = grid::unit(1.5, "lines"),
        plot.margin = margin(15, 25, 10, 25))

# Extended Data Figure3g -------------------------------------------------------
ph_data <- mge %>%
  rename(rep_types = `rep_type(s)`) %>%
  mutate(
    Tn4401 = grepl("Tn4401", tn_name, fixed = TRUE),
    ST_group = case_when(
      Tn4401  & grepl("ST258", sequencing_type)  ~ "ST258",
      Tn4401  & grepl("ST512", sequencing_type)  ~ "ST512",
      Tn4401  & grepl("ST2502", sequencing_type) ~ "ST2502",
      Tn4401  & grepl("ST101", sequencing_type)  ~ "ST101",
      Tn4401  & grepl("ST340", sequencing_type)  ~ "ST340",
      Tn4401  & grepl("ST307", sequencing_type)  ~ "ST307",
      !Tn4401 & grepl("ST11", sequencing_type)   ~ "ST11",
      !Tn4401 & grepl("ST37", sequencing_type)   ~ "ST37",
      TRUE ~ "Other"
    ),
    Replicon_group = case_when(
      Tn4401  & grepl("rep_cluster_2183", rep_types) ~ "IncFII/rep_2183",
      Tn4401  & grepl("^IncN", rep_types)            ~ "IncN",
      Tn4401  & grepl("^IncR", rep_types)            ~ "IncR",
      Tn4401  & grepl("IncFII", rep_types)           ~ "IncFII(other)",
      !Tn4401 & grepl("^IncU", rep_types)            ~ "IncU",
      !Tn4401 & grepl("IncU", rep_types)             ~ "IncU(other)",
      rep_types %in% c(NA_character_, "", "-")     ~ "Unknown_Rep",
      TRUE ~ "Other"
    )
  ) %>%
  dplyr::count(Tn4401, blaKPC = gene, Replicon_group, ST_group, name = "Freq")

ph_colors <- c(
  "ST258" = "#80B1D3", "ST512" = "#8DD3C7", "ST2502" = "#FDB462",
  "ST101" = "#E31A1C", "ST340" = "#BEBADA", "ST307" = "#A6CEE3",
  "ST11" = "#FDB462", "ST37" = "#80B1D3", "Other" = "#A6D854",
  "IncFII/rep_2183" = "#1F78B4", "IncN" = "#FB8072", "IncR" = "#FFD92F",
  "IncFII(other)" = "#8DA0CB", "Unknown_Rep" = "#D9D9D9",
  "IncU" = "#1F78B4", "IncU(other)" = "#8DA0CB",
  "blaKPC-2" = "#DB5540", "blaKPC-3" = "#4FB5CC", "blaKPC-4" = "#445B89",
  "blaKPC-40" = "#EB9C83", "blaKPC-31" = "#309E88"
)

ph_plots <- vector("list", 2)
for (i in seq_along(ph_plots)) {
  ph_plots[[i]] <- ph_data %>%
    filter(Tn4401 == (i == 1)) %>%
    mutate(
      across(c(ST_group, Replicon_group),
             ~ forcats::fct_reorder(.x, Freq, .fun = sum, .desc = TRUE)),
      blaKPC = factor(blaKPC, levels = if (i == 1) {
        c("blaKPC-2", "blaKPC-3", "blaKPC-4", "blaKPC-40")
      } else c("blaKPC-2", "blaKPC-31"))
    ) %>%
    ggplot(aes(axis1 = blaKPC, axis2 = Replicon_group, axis3 = ST_group, y = Freq)) +
    geom_alluvium(aes(fill = ST_group), width = 1/4, alpha = 0.65, curve_type = "sigmoid") +
    geom_stratum(aes(fill = after_stat(stratum)), width = 1/4, color = "black", linewidth = 0.4) +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
    scale_fill_manual(
      values = ph_colors,
      breaks = if (i == 1) {
        c("ST258", "ST512", "ST2502", "ST101", "ST340", "ST307", "Other")
      } else c("ST11", "ST37", "Other"),
      name = "Sequence Type"
    ) +
    scale_x_discrete(limits = c("blaKPC Variant", "Replicon Type", "Sequence Type"),
                     expand = c(0.15, 0.05)) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "bottom", legend.title = element_text(face = "bold"),
          axis.text.x = element_text(face = "bold", size = 12),
          axis.text.y = element_blank(), panel.grid = element_blank(),
          plot.title = element_text(face = "bold", size = 14, hjust = 0.5)) +
    labs(y = "", title = if (i == 1) "Tn4401-Dependent Contigs" else "Tn4401-Independent Contigs")
}

ph <- patchwork::wrap_plots(ph_plots, nrow = 1)

