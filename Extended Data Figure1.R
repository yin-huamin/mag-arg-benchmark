library(sf)
library(ggplot2)
library(dplyr)
library(openxlsx)
library(ggnewscale)
library(tidyverse)
library(rnaturalearth)
library(rnaturalearthdata)
library(scatterpie)
library(scales)

rm(list=ls());gc()

World <- ne_countries(scale ="large", returnclass ="sf")
isolates <- openxlsx::read.xlsx("Supplementary Table.xlsx",sheet = "S1")

# Extended Data Figure1a -------------------------------------------------------
isolates$country[isolates$country=="United States"]<-"United States of America"
isolates$country[isolates$country=="Dominican Republic"]<-"Dominican Rep."
isolates$country[isolates$country=="Scotland"]<-"United Kingdom"
isolates$country[isolates$country=="United Republic of Tanzania"]<-"Tanzania"
isolates$country[isolates$country=="Czech Republic"]<-"Czechia"
isolates$country[isolates$country=="French Guiana"]<-"Guyana"

isol_count <- isolates %>% group_by(country) %>% count() %>% dplyr::filter(country!="")
World <- merge(World,isol_count %>% dplyr::select(1,number = 2),by.x="name",by.y="country",all.x=T)
World$number[is.na(World$number)] <- 0

# 统计每个国家每个菌种的 genome 数
tab_long <- isolates %>%
  dplyr::mutate(Phylum = gsub("p__|;","",str_extract(lineage,"p__.*?;"))) %>% 
  filter(!country %in% c("","not provided","Europe","Asia","North America","South America","Africa","Oceania"),
         !is.na(country), !is.na(Phylum)) %>%
  count(country, Phylum, name = "n")
tab_long$Phylum <- factor(tab_long$Phylum, levels = sort(unique(tab_long$Phylum)))

# 每个国家总 genome 数（用于饼图大小）
tot <- tab_long %>% group_by(country) %>% summarise(total = sum(n), .groups = "drop")

tab_wide <- tab_long %>%
  pivot_wider(names_from = Phylum, values_from = n, values_fill = 0) %>%
  left_join(tot, by = "country")

world_sf2 <- World %>% rename(country_key = name)

pts <- world_sf2 %>% st_make_valid() %>% st_point_on_surface()

coords <- st_coordinates(pts)

world_pts <- pts %>%
  st_drop_geometry() %>%
  mutate(lon = coords[,1], lat = coords[,2]) %>%
  select(country_key, lon, lat)

pie_df <- tab_wide %>%
  rename(country_key = country) %>%
  inner_join(world_pts, by = "country_key")

pie_df <- pie_df %>% mutate(r = sqrt(total) / max(sqrt(total)) * 2) 

species_cols <- setdiff(names(pie_df), c("country_key", "total", "lon", "lat", "r"))
sp <- sort(species_cols)

phylum_cols_A <- c(
  Actinomycetota="#E41A1C", Bacillota="#377EB8",Bacteroidota="#4DAF4A", 
  Campylobacterota="#984EA3", Desulfobacterota_I="#66C2A5", Fusobacteriota="#FFFF33", 
  Halobacteriota="#A65628",Methanobacteriota="#F781BF", 
  Pseudomonadota="#FF7F00", Synergistota="#FC8D62",
  Thermoplasmatota="#8DA0CB", Verrucomicrobiota="#FB8072"
)

pa <- ggplot() +
  geom_sf(data = world_sf2, aes(fill = log(number+1)), color ="grey90", linewidth = 0.2) + 
  scale_fill_gradient(low = "#C7D2D9", 
                      high = "#515B71",
                      na.value = "grey50",
                      name =  "Isolate Number",
                      breaks = log(c(0,10,100,1000)+1),
                      labels = c(0,10,100,1000)
  )+
  theme_minimal() +
  new_scale_fill()+
  geom_scatterpie(
    data = pie_df,
    aes(x = lon, y = lat, r = r*5),
    cols = sp,
    color = NA, alpha = 0.95
  ) +
  scale_fill_manual(values = phylum_cols_A, name="Phylum") +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        legend.position = "bottom") +
  labs(x = NULL, y = NULL)

# Extended Data Figure1b -------------------------------------------------------
top5strain <- isolates %>% 
  dplyr::mutate(strain = gsub("s__","",str_extract(lineage,"s__.*"))) %>% 
  group_by(strain) %>% 
  count() %>% 
  ungroup() %>% 
  arrange(desc(n)) %>% 
  na.omit() %>%
  dplyr::filter(row_number()<6) %>% 
  dplyr::pull(strain) 

pb <- isolates %>% 
  dplyr::mutate(strain = gsub("s__","",str_extract(lineage,"s__.*"))) %>% 
  dplyr::filter(strain %in% top5strain) %>%   
  ggplot(aes(factor(strain,levels=top5strain),fill=strain))+
  geom_bar(stat = "count",show.legend = F,width = 0.7)+
  scale_y_continuous(expand = expansion(c(0,0.1)))+
  ggsci::scale_fill_npg()+
  theme_classic(base_size = 12)+
  theme(axis.text = element_text(colour = 'black'),
        axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
  xlab("")+ylab("Genomes")
pb

# Extended Data Figure1C -------------------------------------------------------
isolates$country[isolates$country=="United States of America"]<-"USA"
isolates$country[isolates$country=="United Kingdom"]<-"UK"

top5country <- isolates %>% 
  group_by(country) %>% 
  count() %>% 
  ungroup() %>% 
  arrange(desc(n)) %>% 
  na.omit() %>% 
  dplyr::filter(country!="",country!="not provided",country!="North America") %>% 
  dplyr::filter(row_number()<6) %>% 
  dplyr::pull(country) 

pc <- isolates %>% 
  dplyr::filter(country %in% top5country) %>%   
  ggplot(aes(factor(country,levels=top5country),fill=country))+
  geom_bar(stat = "count",show.legend = F,width = 0.7)+
  scale_y_continuous(expand = expansion(c(0,0.1)))+
  ggsci::scale_fill_d3()+
  theme_classic(base_size = 12)+
  theme(axis.text = element_text(colour = 'black'),
        axis.text.x = element_text(angle = 45,vjust = 1,hjust = 1))+
  xlab("")+ylab("Genomes")
pc


# Extended Data Figure1D -------------------------------------------------------
pd <- isolates %>% 
  ggplot(aes(x=`#.contigs`))+
  geom_histogram(aes(y=after_stat(count/sum(count))),
                 fill="#8ea0cc",
                 bins=40,
                 color="black",linewidth = 0.1)+
  scale_y_continuous(expand=expansion(mult=c(0,0)),
                     labels = scales::percent_format())+
  coord_cartesian(xlim = c(-100,1500))+
  theme_bw(base_size = 12)+
  theme(axis.text = element_text(colour = "black"),
        panel.grid = element_blank())+
  labs(x="Contig number",y="Frequency (%)")
pd

# Extended Data Figure1E -------------------------------------------------------
pe <- isolates %>% 
  ggplot(aes(x=`Total.length`))+
  geom_histogram(aes(y=after_stat(count/sum(count))),
                 fill="#8ea0cc",
                 bins=40,
                 color="black",linewidth = 0.1)+
  scale_y_continuous(expand=expansion(mult=c(0,0)),
                     labels = scales::percent_format())+
  scale_x_continuous(labels = function(x){x/1000000})+
  theme_bw(base_size = 12)+
  theme(axis.text = element_text(colour = "black"),
        panel.grid = element_blank())+
  labs(x="Genome Length (Mb)",y="Frequency (%)")
pe

# Extended Data Figure1F -------------------------------------------------------
pf <-isolates %>% 
  ggplot(aes(x=`GC.(%)`))+
  geom_histogram(aes(y=after_stat(count/sum(count))),
                 fill="#8ea0cc",
                 bins=30,
                 color="black",linewidth = 0.1)+
  scale_y_continuous(expand=expansion(mult=c(0,0)),
                     labels = scales::percent_format())+
  coord_cartesian(xlim = c(20,70))+
  theme_bw(base_size = 12)+
  theme(axis.text = element_text(colour = "black"),
        panel.grid = element_blank())+
  labs(x="GC (%)",y="Frequency (%)")
pf

library(patchwork)

design = "
1111122
1111133
"

fig_up <- pa+pb+pc + plot_layout(design = design,guides = "auto")+plot_annotation(tag_levels = "a")
fig_down <- pd | pe | pf
fig_up / fig_down + plot_layout(heights = c(1.5,1))

