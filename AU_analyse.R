## Core
library(tidyverse)
library(DESeq2)
library(edgeR)
library(vegan)
library(phyloseq)
library(readr)
library(stringr)
library(dplyr)
library(venn)
library(tidyr)
library(ggvenn)
library(ggVennDiagram)
library(car)
library(knitr)    
library(kableExtra)
library(tibble)

## Figures
library(ggplot2)
library(pheatmap)
library(ggalluvial)
library(patchwork)
library(RColorBrewer)

## Phylogeny
library(ape)
library(ggtree)

## Sequences (optional)
library(Biostrings)

### Load in data ###
counts <- read_tsv("C:/Users/au810188/Downloads/all_contigs.tsv")
meta   <- read.csv2("C:/Users/au810188/Downloads/sample_metadata.csv", stringsAsFactors = FALSE)
tax    <- read_tsv("C:/Users/au810188/Downloads/merged_viral_contigs.tsv")  # optional
coverage    <- read_delim("C:/Users/au810188/Downloads/coverage_table.tsv", delim=" ")
fasta <- readAAStringSet("C:/Users/au810188/Downloads/all_RdRp_sequences.fasta")
coverage_REAL <- read_tsv("C:/Users/au810188/Downloads/viral_coverage_matrix.tsv")
cov_count <- read_tsv("C:/Users/au810188/Downloads/viral_readcount_matrix.tsv")

## cov_count cleaning
cov_count$cdhit <- NULL
cov_count$genomad <- NULL
colnames(cov_count) <- sub("^CCZB1_(CC\\d+)_S\\d+$", "\\1", colnames(cov_count))


## quick cleaning of the fasta headers:
fasta_ids <- sub("_\\d+$", "", sapply(strsplit(names(fasta), " "), `[`, 1))

## add pH-category based on pH-value
meta$pH_cat <- cut(
     meta$pH,
     breaks = c(-Inf, 5.5, 7, Inf),
     labels = c("acidic", "neutral", "alkaline")
)

## phylum adjustments
tax$Group[tax$Group %in% c("PH6","PH24","PH23","PH17","PH8","PH1",".","PH29","PH5","PH2","PH15","PH14","PH26","RT2","PH30","PH12","PH9","PH19","PH17","PH29","PH15","PH28","PH11","PH10","PH3","PH25","PH30","PH12")] <- "unassigned"
tax$Group[tax$Group %in% c("Kitrino","Nodamuvirales","Tolivirales")]<-"Kitrinoviricota"
tax$Group[tax$Group %in% c("Picornavirales","Durnavirales","Pisu","Sobelivirales")]<-"Pisuviricota"
tax$Group[tax$Group %in% c("Levivirales","Ourlivirales","Lena")]<-"Lenarviricota"
tax$Group[tax$Group %in% c("Negarna","Bunyavirales","Mononegavirales")]<-"Negarnaviricota"
tax$Group[tax$Group == "Duplorna"]<-"Duplornaviricota"

tax$Group2[tax$Group2 %in% c("PH6","PH24","PH23","PH17","PH8","PH1",".","PH29","PH5","PH2","PH15","PH14","PH26","RT2","PH30","PH12","PH9","PH19","PH17","PH29","PH15","PH28","PH11","PH10","PH3","PH25","PH30","PH12")] <- "unassigned"
tax$Group2[tax$Group2 %in% c("Kitrino","Nodamuvirales","Tolivirales")]<-"Kitrinoviricota"
tax$Group2[tax$Group2 %in% c("Picornavirales","Durnavirales","Pisu","Sobelivirales")]<-"Pisuviricota"
tax$Group2[tax$Group2 %in% c("Levivirales","Ourlivirales","Lena")]<-"Lenaviricota"
tax$Group2[tax$Group2 %in% c("Negarna","Bunyavirales","Mononegavirales")]<-"Negarnaviricota"
tax$Group2[tax$Group2 == "Duplorna"]<-"Duplornaviricota"

tax$phylum <- tax$Group
tax <- tax %>%
  mutate(
    phylum = as.character(phylum),
    Group2 = as.character(Group2),
    phylum = case_when(
      phylum == "unassigned" ~ Group2,
      TRUE ~ phylum
    )
  )
############# these are only relevant for the phylogenetic tree ###################
tax <- tax %>%
  mutate(phylum_color_code = case_when(
    phylum == "Ambiviricota" ~ "#FF0000",
    phylum == "Artimaviricota" ~ "#FFC000",
    phylum == "Duplornaviricota" ~ "#FFFF00",
    phylum == "Kitrinoviricota" ~ "#00B050",
    phylum == "Lenarviricota" ~ "#0070C0",
    phylum == "Negarnaviricota" ~ "#9933FF",
    phylum == "Pisuviricota" ~ "#CC00CC"
  ))

tax <- tax %>%
  mutate(Group_color_code = case_when(
    Group == "Ambiviricota" ~ "#FF0000",
    Group == "Artimaviricota" ~ "#FFC000",
    Group == "Duplornaviricota" ~ "#FFFF00",
    Group == "Kitrinoviricota" ~ "#00B050",
    Group == "Lenarviricota" ~ "#0070C0",
    Group == "Negarnaviricota" ~ "#9933FF",
    Group == "Pisuviricota" ~ "#CC00CC"
  ))
tax <- tax %>%
  mutate(Group2_color_code = case_when(
    Group2 == "Ambiviricota" ~ "#FF0000",
    Group2 == "Artimaviricota" ~ "#FFC000",
    Group2 == "Duplornaviricota" ~ "#FFFF00",
    Group2 == "Kitrinoviricota" ~ "#00B050",
    Group2 == "Lenarviricota" ~ "#0070C0",
    Group2 == "Negarnaviricota" ~ "#9933FF",
    Group2 == "Pisuviricota" ~ "#CC00CC"
  ))

tax$Label_2 <- gsub("_"," ",tax$Label)

color_code <- function(x) {
  
  row <- tax[tax$Label_2 == x,]
  
  
  
  return(list(
    Label = unique(row$Label),
         Group_color_code = unique(row$Group_color_code),
         Group2_color_code = unique(row$Group2_color_code)))
  
}

###################################################################################
## coverage is the coverage of contigs from each sample. when you clean the contig names of the sample names, you get the contig IDs, but there are duplicate rows for them then, which need cleaning. 
colnames(coverage) <- sub("^CCZB1_(CC\\d+)_S\\d+$", "\\1", colnames(coverage))
coverage$contig_id <- str_split_fixed(coverage$contig,"\\|",2)[,2]
coverage <- coverage[, !(names(coverage) %in% c("contig"))]
coverage_collapsed <- coverage %>%
  group_by(contig_id) %>%
  summarise(across(where(is.numeric), sum), .groups = "drop")
coverage_collapsed <- as.data.frame(coverage_collapsed)
rownames(coverage_collapsed) <- coverage_collapsed$contig_id
coverage_collapsed$contig_id <- NULL

## viral identification
contig_is_viral <- with(tax,
                        (!is.na(neordrp_model) & evalue <= 1e-5) |
                        (!is.na(hallmark) & hallmark >= 1) |
                        (!is.na(viral) & viral >= 66.7)
                        )
viral_contigs <- unique(tax$contig_id[contig_is_viral])
viral_df <- tax[tax$contig_id %in% viral_contigs, ]
viral_contigs <- unique(viral_df$contig_id)

## cov_count - isolering af virale contigs
cov_count_viral <- cov_count %>% 
  filter(contig %in% viral_contigs) %>%
  column_to_rownames(var = "contig")

############

counts[c("first","sampleID","second")]<-str_split_fixed(counts$sample,"_",3)
counts$first <- NULL
counts$second <- NULL

contigs <- merge(counts,meta, by="sampleID")
contigs <- contigs[contigs$contig_id %in% viral_contigs,]

contigs$wetness <- ifelse(contigs$water_content >= 20, "wet","dry")
meta$wetness<- ifelse(meta$water_content >= 20, "wet","dry")

contig_counts <- contigs %>% group_by(sampleID, Location, Type, Vegetation, wetness) %>% summarise(n_contigs = n(), .groups = "drop")
contig_counts$n_contigs <- colSums(cov_count[!(colnames(cov_count) %in% c("contig"))])

loc_color = rainbow(length(unique(contig_counts$Location))) 
veg_color = rainbow(length(unique(contig_counts$Vegetation)))
Type_color = rainbow(length(unique(contig_counts$Type)))
wet_color = rainbow(length(unique(contig_counts$wetness)))
id_color = rainbow(length(unique(contig_counts$sampleID)))

# transcript boxplots
boxplot(contig_counts$n_contigs ~ contig_counts$Location, col=loc_color,xlab="Location",ylab="normalized viral transcript count")
boxplot(contig_counts$n_contigs ~ contig_counts$Vegetation, col=veg_color,xlab="Vegetation",ylab="normalized viral  transcript count")
boxplot(contig_counts$n_contigs ~ contig_counts$Type, col=Type_color,xlab="Type",ylab="normalized viral transcript count")
boxplot(contig_counts$n_contigs ~ contig_counts$wetness, col=wet_color,xlab="Wetness (below 20: dry, else wet)",ylab="normalized viral transcript count")

## barplot for contig content per sample
barplot(contig_counts$n_contigs,names.arg = contig_counts$sampleID,col = id_color,las = 2,ylab = "transcript count",xlab = "sample ID's")


## venn diagrams 
V1=ggvenn(list(Dry=contigs$contig_id[contigs$wetness=="dry"],
          Wet=contigs$contig_id[contigs$wetness=="wet"]),
     fill_color=c("red","blue"))

V2=ggvenn(list(Agricultural=contigs$contig_id[contigs$Type=="Agricultural"],
            Forest=contigs$contig_id[contigs$Type=="Forest"],
            Grassland=contigs$contig_id[contigs$Type=="Grassland"]),
       fill_color=c("yellow","lightgreen","darkgreen"))

V3=ggvenn(list(Beech=contigs$contig_id[contigs$Vegetation=="Beech"],
            Grass=contigs$contig_id[contigs$Vegetation=="Grass"],
            Pine=contigs$contig_id[contigs$Vegetation=="Pine"],
            WW=contigs$contig_id[contigs$Vegetation=="Winter wheat"],
            WW_no=contigs$contig_id[contigs$Vegetation=="Winter wheat_not"]),
       fill_color=c("brown","green","darkgreen","beige","yellow"))
V4=ggvenn(list(Boserup=contigs$contig_id[contigs$Location=="Boserup"],
            Foulum=contigs$contig_id[contigs$Location=="Foulum"],
            Højbakkegaard=contigs$contig_id[contigs$Location=="hojbakkegaard"],
            Risø=contigs$contig_id[contigs$Location=="Riso"]),
       fill_color=c("red","green","lightblue","purple"))
(V1/V2)|(V3/V4)


############ heatmap of active viral contigs #################
coverage_collapsed <- coverage_collapsed[viral_contigs,]
coverage_collapsed <- coverage_collapsed[rowSums(is.na(coverage_collapsed)) < ncol(coverage_collapsed),]

log_coverage <- log10(coverage_collapsed +1)

## identify the contigs with overall good coverage across samples 
keep <- rowSums(log_coverage) >= 10
log_coverage_filtered <- log_coverage[keep, ]

png(
  filename = "coverage_heatmap.png",
  width = 20000,   # pixels
  height = 20000,  # pixels
  res = 2000       # DPI
)

pheatmap(log_coverage_filtered,
           cluster_cols = FALSE,
           fontsize_row = 1,
           show_rownames = TRUE)

dev.off()

coverage_real <- coverage_REAL
coverage_real_df <- coverage_real %>%
  column_to_rownames(var = "contig")
coverage_real_col <- coverage_real_df[rowSums(is.na(coverage_real_df)) < ncol(coverage_real_df),]
log_coverage_real <- log10(coverage_real_col +1)
keep_real <- rowSums(log_coverage_real) >= 10
log_coverage_real_filt <- log_coverage_real[keep_real,]

png(
  filename = "coverage_real_heatmap.png",
  width = 20000,   # pixels
  height = 20000,  # pixels
  res = 2000       # DPI
)

pheatmap(log_coverage_real_filt,
         cluster_cols = FALSE,
         fontsize_row = 1,
         show_rownames = TRUE)

dev.off()

## heatmap for counts 
cov_count_viral <- cov_count_viral[rowSums(is.na(cov_count_viral)) < ncol(cov_count_viral),]
log_cov_count_viral <- log10(cov_count_viral +1)
png(
  filename = "C:/Users/au810188/Downloads/log10_coverage_heatmap_count.png",
  width = 4000,   # pixels
  height = 4000,  # pixels
  res = 300       # DPI
)

pheatmap(log_cov_count_viral,
         cluster_cols = FALSE,
         fontsize_row = 1,
         show_rownames = TRUE)

dev.off()

keep_real_count <- rowSums(log_cov_count_viral) >= 10
log_cov_count_viral_filt <- log_cov_count_viral[keep_real_count,]

png(
  filename = "C:/Users/au810188/Downloads/log10_coverage_heatmap_count_filtered.png",
  width = 4000,   # pixels
  height = 4000,  # pixels
  res = 300       # DPI
)

pheatmap(log_cov_count_viral_filt,
         cluster_cols = FALSE,
         fontsize_row = 1,
         show_rownames = TRUE)

dev.off()



## make the filtered RdRp-sequences with good coverage
rdrp_complete <- with(tax, contig_is_viral & !is.na(neordrp_model) & !is.na(PosA) & !is.na(PosB) & !is.na(PosC) & !is.na(Group2) & !(Group2 %in% c("RT", "cellular")))
rdrp_df <- tax[rdrp_complete, ]
rdrp_ids <- unique(rdrp_df$contig_id)

fasta_match <- fasta[fasta_ids %in% rdrp_ids]

fasta_filtered <- fasta_match[width(fasta_match) >= 300]

fasta_orf_id <- sub(" .*", "", names(fasta_filtered))

fasta_contig_id <- sub("_[0-9]+$", "", fasta_orf_id)



clean_ids <- sub(" .*", "", names(fasta_filtered))
names(fasta_filtered) <- clean_ids

# Write to new FASTA
writeXStringSet(fasta_filtered, filepath = "C:/Users/au810188/Downloads/RdRp_filtered_by_coverage.fasta")

# Match tax til fasta IDs
rdrp_df$tree_id <- rdrp_df$contig_id

rdrp_meta <- rdrp_df |>
       dplyr::group_by(contig_id) |>
       dplyr::summarise(
             Group     = dplyr::first(na.omit(Group)),
             Group2    = dplyr::first(na.omit(Group2)),
             sample_ID = dplyr::first(sample_ID),
             .groups = "drop"
         )
anno_df <- data.frame(
  tree_id   = fasta_orf_id,
  contig_id = fasta_contig_id,
  stringsAsFactors = FALSE
) |>
  dplyr::left_join(rdrp_meta, by = "contig_id")

### sequencing depth analysis for both total viral contigs and RdRp contigs
depth_df <- data.frame(
       sample_ID = names(coverage_collapsed),
       Total_Depth = colSums(coverage_collapsed, na.rm = TRUE),
       row.names = NULL
   )
colnames(depth_df) <- c("sample_ID","Total_Depth")
depth_df<-as.data.frame(t(depth_df))
colnames(depth_df)<-depth_df[1,]
depth_df<-depth_df[-1,]
barplot(as.matrix(depth_df),col=c("#1b98e0"),las=2)

## viral contig count table
vs <- tax %>%
  filter(!is.na(viral) & viral >= 66.7) %>%
  distinct(sample_ID, contig_id) %>%
  mutate(tool = "VirSorter2")

ps <- tax %>%
  filter(!is.na(hallmark) & hallmark >= 1) %>%
  distinct(sample_ID, contig_id) %>%
  mutate(tool = "PalmScan")

nr <- tax %>%
  filter(!is.na(neordrp_model) & evalue <= 1e-5) %>%
  distinct(sample_ID, contig_id) %>%
  mutate(tool = "NeoRdRp")

tool_calls <- bind_rows(vs, ps, nr)
per_sample_tool <- tool_calls %>%
  group_by(sample_ID, tool) %>%
  summarise(n_contigs = n_distinct(contig_id), .groups = "drop")
wide_table <- per_sample_tool %>%
  pivot_wider(
    names_from = tool,
    values_from = n_contigs,
    values_fill = 0
  )
any_tool <- tool_calls %>%
  group_by(sample_ID) %>%
  summarise(Any_tool = n_distinct(contig_id), .groups = "drop")

wide_table <- wide_table %>%
  left_join(any_tool, by = "sample_ID")
total_row <- tool_calls %>%
  summarise(
    VirSorter2 = n_distinct(contig_id[tool == "VirSorter2"]),
    PalmScan   = n_distinct(contig_id[tool == "PalmScan"]),
    NeoRdRp    = n_distinct(contig_id[tool == "NeoRdRp"]),
    Any_tool   = n_distinct(contig_id)
  ) %>%
  mutate(sample_ID = "Total")
final_table <- bind_rows(wide_table, total_row)

t(final_table) %>%
  kable(
    caption = "Viral Contigs detected by viral ID tools",
    digits = 5
  ) %>%
  kable_styling(full_width = FALSE, position = "center")

##################### heatmap for RdRp and diversity ###############################################3
RdRp_coverage <- coverage_real_df[rdrp_ids,]
log_RdRp_coverage <- log10(RdRp_coverage +1)

png(
  filename = "C:/Users/au810188/Downloads/RdRp_coverage_heatmap.png",
  width = 4000,   # pixels
  height = 4000,  # pixels
  res = 300       # DPI
)

pheatmap(log_RdRp_coverage,
         cluster_cols = FALSE,
         fontsize_row = 1,
         show_rownames = TRUE)

dev.off()

contig_tax <- tax[c("contig_id","Group","Group2")]
contig_tax <- na.omit(contig_tax)
contig_tax$phylum <- contig_tax$Group
contig_tax_rdrp<-contig_tax[contig_tax$contig_id %in% rdrp_ids,]
contig_tax_rdrp <- contig_tax_rdrp %>%
       mutate(
           phylum = as.character(phylum),
           Group2 = as.character(Group2),
           phylum = case_when(
                   phylum == "unassigned" ~ Group2,
                   TRUE ~ phylum
               )
         )

contig_tax_rdrp <- contig_tax_rdrp %>%
  mutate(phylum = as.character(phylum))

contig_tax_rdrp_unique <- contig_tax_rdrp %>%
  distinct(contig_id, .keep_all = TRUE)

rdrp_tax_coverage <- RdRp_coverage %>%
  rownames_to_column(var = "contig_id")

coverage_with_origin <- rdrp_tax_coverage %>%
  left_join(contig_tax_rdrp_unique[, c("contig_id", "phylum")], by = "contig_id")

coverage_by_origin <- coverage_with_origin %>%
  group_by(phylum) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE), .groups = "drop")

coverage_by_origin_df <- coverage_by_origin %>%
  column_to_rownames(var = "phylum")

log_coverage_by_origin_df <- log10(coverage_by_origin_df +1)

png(
  filename = "C:/Users/au810188/Downloads/virus_coverage_heatmap.png",
  width = 20000,   # pixels
  height = 20000,  # pixels
  res = 2000       # DPI
)

pheatmap(log_coverage_by_origin_df,
         cluster_cols = FALSE,
         cluster_rows = FALSE,
         fontsize_row = 10,
         show_rownames = TRUE)

dev.off()


# Udvælg kun de kolonner, der matcher samples i coverage
col_annot <- meta %>%
  filter(sampleID %in% colnames(coverage_by_origin_df)) %>%
  select(sampleID, Location, Type, Vegetation, wetness, pH_cat) %>%
  column_to_rownames(var = "sampleID")

ann_colors <- list(
  Location = setNames(brewer.pal(length(unique(col_annot$Location)), "Set1"),
                      unique(col_annot$Location)),
  Type     = setNames(brewer.pal(length(unique(col_annot$Type)), "Set2"),
                      unique(col_annot$Type)),
  Vegetation = setNames(brewer.pal(length(unique(col_annot$Vegetation)), "Set3"),
                        unique(col_annot$Vegetation)),
  wetness  = c(dry = "red", wet = "blue"),
  pH_cat   = c(acidic = "red", neutral = "blue", alkaline = "green")
)

png("C:/Users/au810188/Downloads/virus_coverage_heatmap_annotated.png",
    width = 20000,
    height = 20000,
    res = 2000)

pheatmap(
  log_coverage_by_origin_df,
  cluster_cols = FALSE,         # cluster kun hvis du vil
  cluster_rows = FALSE,          # kan sættes FALSE hvis du vil beholde rækkefølge
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 10,             # juster efter antal rækker
  fontsize_col = 10,             # juster efter antal kolonner
  annotation_col = col_annot,   # brug meta-kategorier som annotation
  annotation_colors = ann_colors
)

dev.off()

########## alpha diversity #############

tax_group <- tax[, c("contig_id","Group","Group2")]
tax_group <- na.omit(tax_group)


contigs_net <- merge(contigs,tax_group ,by="contig_id",all.x=TRUE)

contigs_net$phylum <- contigs_net$Group
contigs_net <- contigs_net %>%
  mutate(
    phylum = as.character(phylum),
    Group2 = as.character(Group2),
    phylum = case_when(
      grepl("^(PH|RT)", phylum) ~ Group2,
      phylum == "." ~ Group2,
      TRUE ~ phylum
    )
  )


alpha_div_sample <- contigs_net %>%
  group_by(sampleID) %>%
  summarise(richness = n_distinct(phylum))
alpha_div_wetness <- contigs_net %>%
  group_by(wetness) %>%
  summarise(richness = n_distinct(phylum))
alpha_div_type <- contigs_net %>%
  group_by(Type) %>%
  summarise(richness = n_distinct(phylum))
alpha_div_veggie <- contigs_net %>%
  group_by(Vegetation) %>%
  summarise(richness = n_distinct(phylum))


# Shannon diversity
shannon_div_sample <- diversity(table(contigs_net$sampleID, contigs_net$phylum), index="shannon")
shannon_div_wetness <- diversity(table(contigs_net$wetness, contigs_net$phylum), index="shannon")
shannon_div_type <- diversity(table(contigs_net$Type, contigs_net$phylum), index="shannon")
shannon_div_vegetation <- diversity(table(contigs_net$Vegetation, contigs_net$phylum), index="shannon")

par(mfrow = c(2, 2)) 
barplot(shannon_div_sample, names.arg = alpha_div_sample$sampleID, col = id_color, las = 2, ylab = "Shannon diversity", xlab = "Viruses")
barplot(shannon_div_wetness, names.arg = alpha_div_wetness$wetness, col = c("blue","red"), las = 2, ylab = "Shannon diversity", xlab = "wetness")
barplot(shannon_div_type, names.arg = alpha_div_type$Type, col = c("yellow","lightgreen","darkgreen"), las = 2, ylab = "Shannon diversity", xlab = "type")
barplot(shannon_div_vegetation, names.arg = alpha_div_veggie$Vegetation, col = c("brown","green","darkgreen","beige","yellow"), las = 2, ylab = "Shannon diversity", xlab = "vegetation")
par(mfrow = c(1, 1)) 

shannon_sample_df <- as.data.frame(shannon_div_sample, col.names = "Shannon")
colnames(shannon_sample_df) <- c("Shannon")
shannon_sample_df$sampleID <- rownames(shannon_sample_df)
rownames(shannon_sample_df) <- NULL

simpson_div_sample <- as.data.frame(diversity(table(contigs_net$sampleID, contigs_net$phylum),index="simpson"), col.names = "Simpson")
colnames(simpson_div_sample) <- c("Simpson")
simpson_div_sample$sampleID <- rownames(simpson_div_sample)
rownames(simpson_div_sample) <- NULL

sample_richness <- as.data.frame(specnumber(table(contigs_net$sampleID, contigs_net$phylum)),col.names = "Richness")
colnames(sample_richness) <- c("richness")

evenness_sample <- shannon_div_sample/log(sample_richness)
colnames(evenness_sample) <- c("Evenness")

sample_richness$sampleID <- rownames(sample_richness)
rownames(sample_richness) <- NULL

evenness_sample$sampleID <- rownames(evenness_sample)
rownames(evenness_sample) <- NULL

meta_ext <- merge(meta, shannon_sample_df, by="sampleID", all = TRUE)
meta_ext <- merge(meta_ext, simpson_div_sample, by="sampleID", all = TRUE)
meta_ext <- merge(meta_ext, sample_richness, by="sampleID", all = TRUE)
meta_ext <- merge(meta_ext, evenness_sample, by="sampleID", all = TRUE)

div_mat<- as.matrix(meta_ext[,c("Shannon","Simpson","Evenness")])
div_rich<- as.matrix(meta_ext[,c("richness")])

par(mfrow = c(1, 2))
barplot(t(div_mat), beside = TRUE, col = c("orange","yellow","purple"), names.arg = meta_ext$sampleID, las=2)
legend("topright",legend=c("Shannon","Simpson","Evenness"),fill=c("orange","yellow","purple"))
barplot(t(div_rich), beside = TRUE, col = c("forestgreen"), names.arg = meta_ext$sampleID, las=2)
legend("topright",legend=c("richness"),fill=c("forestgreen"))
par(mfrow = c(1,1))



######################## PCoA analyse ##############################

log_cov_t <- t(log_cov_count_viral_filt) 
dist_bc <- vegdist(log_cov_t, method = "bray")
pcoa_cov <- cmdscale(dist_bc, eig = TRUE)
pcoa_df <- as.data.frame(pcoa_cov$points)
colnames(pcoa_df) <- c("PCoA1", "PCoA2")
pcoa_df$sampleID <- rownames(pcoa_df)
pcoa_df <- merge(pcoa_df, meta, by = "sampleID")


p1 <- ggplot(pcoa_df, aes(PCoA1, PCoA2, color = sampleID)) +
  geom_point(size = 3) +
  theme_minimal() +
  ggtitle("colored by sample ID")
p2 <- ggplot(pcoa_df, aes(PCoA1, PCoA2, color = Type)) +
  geom_point(size = 3) +
  scale_color_manual(values = c("Agricultural"="yellow","Forest"="lightgreen","Grassland"="darkgreen")) +
  theme_minimal() +
  ggtitle("colored by type")
p3 <- ggplot(pcoa_df, aes(PCoA1, PCoA2, color = Vegetation)) +
  geom_point(size = 3) +
  scale_color_manual(values = c("Beech"="brown","Grass"="green","Pine"="darkgreen","Winter wheat"="beige","Winter wheat_not"="yellow")) +
  theme_minimal() +
  ggtitle("colored by vegatation")
p4 <- ggplot(pcoa_df, aes(PCoA1, PCoA2, color = wetness)) +
  geom_point(size = 3) +
  scale_color_manual(values = c("dry"="blue","wet"="red")) +
  theme_minimal() +
  ggtitle("colored by wetness")
p5 <- ggplot(pcoa_df, aes(PCoA1, PCoA2, color = pH_cat)) +
  geom_point(size = 3) +
  scale_color_manual(values = c("acidic"="red","neutral"="blue","alkaline"="green")) +
  theme_minimal() +
  ggtitle("colored by pH")
p6 <- ggplot(pcoa_df, aes(PCoA1, PCoA2, color = Location)) +
  geom_point(size = 3) +
  scale_color_manual(values = c("Boserup"="red","Foulum"="green","Hojbakkegaard"="lightblue","Riso"="purple")) +
  theme_minimal() +
  ggtitle("colored by location")
(p1 | p2) / (p3 | p4) / (p5 | p6)

######################## envfit and NMDS analysis  ###################
meta_impute <- meta[, c("water_content","SOM","pH","Virus")]
meta_impute$Virus[is.na(meta_impute$Virus)] <- mean(meta_impute$Virus, na.rm = TRUE)
ord <- metaMDS(meta_impute)
fit <- envfit(ord, meta_impute)


plot(ord, type = "n")

# panel background
usr <- par("usr")
rect(usr[1], usr[3], usr[2], usr[4],
     col = "grey90", border = NA)

grid(col = "white", lwd = 1.5)

# sites
points(ord, pch = 19) # open circles

# labels
text(ord, labels = meta$sampleID,
     cex = 0.7, pos = 3)

# envfit LAST (this draws arrows AND red crosses)
plot(fit, p.max = 1, col = "purple", cex = 1.2, pch = 3, lwd = 2.)       


#################################################################################################################################

### variable analysis
full_model <- lm(Virus ~ pH + water_content + SOM + Type + Veg_L + Vegetation + Location, data = meta)
a<-Anova(full_model, type="II")

anova_df <- as.data.frame(a) 

anova_df$significance <- ""
anova_df$significance[rownames(anova_df)=="water_content"]="*"

anova_df %>%
  kable(
    caption = "ANOVA for Virus abundance",
    digits = 3
  ) %>%
  kable_styling(full_width = FALSE, position = "center")

## Shannon, Simpson, Richness, Evenness
full_model <- lm(Virus ~ pH + water_content + SOM + Type + Veg_L + Vegetation + Location + Simpson + Shannon + richness + Evenness, data = meta_ext)
a<-Anova(full_model, type="II")

anova_df <- as.data.frame(a) 

anova_df$significance <- ""
anova_df$significance[rownames(anova_df) %in% c("water_content")]="*"
anova_df$significance[rownames(anova_df) %in% c("Simpson")]="."

anova_df %>%
  kable(
    caption = "ANOVA for Virus abundance",
    digits = 3
  ) %>%
  kable_styling(full_width = FALSE, position = "center")

## Shannon, Simpson, Richness, Evenness
full_model <- lm(Evenness ~ pH + water_content + SOM + Type + Veg_L + Vegetation + Location + Simpson + Shannon + richness + Virus, data = meta_ext)
a<-Anova(full_model, type="II")

anova_df <- as.data.frame(a) 

anova_df$significance <- ""
anova_df$significance[rownames(anova_df) %in% c("Shannon","richness")]="***"
anova_df$significance[rownames(anova_df) %in% c("Simpson")]="**"

anova_df %>%
  kable(
    caption = "ANOVA for Virus Evenness",
    digits = 3
  ) %>%
  kable_styling(full_width = FALSE, position = "center")


# richness
full_model <- lm(richness ~ pH + water_content + SOM + Type + Veg_L + Vegetation + Location + Virus + Evenness, data = meta_ext)
a<-Anova(full_model, type="II")

anova_df <- as.data.frame(a) 

anova_df$significance <- ""
#anova_df$significance[rownames(anova_df) %in% c("water_content")]="*"
#anova_df$significance[rownames(anova_df) %in% c("Simpson")]="."

anova_df %>%
  kable(
    caption = "ANOVA for Virus richness",
    digits = 3
  ) %>%
  kable_styling(full_width = FALSE, position = "center")

#################### Beta Diversity ################################

# Bray-Curtis distance (abundance baseret)
otu <- table(contigs_net$sampleID,
             contigs_net$phylum)

rel_abund <- decostand(otu, method="total")

bc_dist <- vegdist(rel_abund, method="bray")

# Jaccard distance (presence/absence)
jac_dist <- vegdist(table(contigs_net$sampleID, contigs_net$phylum) > 0, method="jaccard")

# NMDS (Non-metric multidimensional scaling)
nmds <- metaMDS(bc_dist, k=2)

nmds_scores <- as.data.frame(scores(nmds))
nmds_scores$sampleID <- rownames(nmds_scores)
nmds_scores <- merge(nmds_scores, meta, by="sampleID")

ggplot(nmds_scores, aes(NMDS1, NMDS2, color=wetness)) +
  geom_point(size=2) +
  theme_minimal() +
  scale_color_manual(values=c("wet"="blue", "dry"="red")) +
  geom_text(aes(label = sampleID),size=3)+
  ggtitle("NMDS colored by wetness")+
  facet_wrap(~Type)

fit <- envfit(nmds, meta[,c("water_content","SOM","pH")])
plot(nmds)
plot(fit)
##########################
## PCoA analyse
pcoa <- cmdscale(bc_dist, eig=TRUE, k=2)

pcoa_df <- as.data.frame(pcoa$points)
colnames(pcoa_df) <- c("PCoA1", "PCoA2")
pcoa_df$sampleID <- rownames(pcoa_df)

pcoa_df <- merge(pcoa_df, meta, by="sampleID")

ggplot(pcoa_df, aes(PCoA1, PCoA2, color=wetness)) +
  geom_point(size=3) +
  scale_color_manual(values=c("wet"="blue", "dry"="red")) +
  theme_minimal()+
  geom_text(aes(label = sampleID),size=3)+
  ggtitle("PCoA colored by wetness")+
  facet_wrap(~Type)

# PERMANOVA
ado<-adonis2(bc_dist ~ water_content + Type + Vegetation + SOM + pH,
        data=meta,
        by="margin")
adonis_df <- as.data.frame(ado)
adonis_df$significance <- ""
adonis_df$significance[rownames(adonis_df) %in% c("SOM")]="."

adonis_df %>%
  kable(
    caption = "PERMANOVA for Viral Community Composition",
    digits = 3
  ) %>%
  kable_styling(full_width = FALSE, position = "center")

# Tjek homogene dispersioner
bd <- betadisper(bc_dist, meta$Type)
anova(bd)
######################### comparative analysis to Rummakanta et al.  ########################################################################################################


 ### Shannon, Simpson and PCoA analysis based on Veg_L ###
meta_ext[is.na(meta_ext)] <- 0
abund_data <- meta_ext[, sapply(meta_ext, is.numeric)]
abund_data[is.na(abund_data)] <- 0
dist_bc <- vegdist(abund_data, method = "bray")
pcoa_cov <- cmdscale(dist_bc, eig = TRUE)
pcoa_df <- as.data.frame(pcoa_cov$points)
colnames(pcoa_df) <- c("PCoA1", "PCoA2")
pcoa_df$sampleID <- meta_ext$sampleID
pcoa_df <- merge(pcoa_df, meta_ext, by = "sampleID")


shan <- ggplot(meta_ext,aes(x=Veg_L,y=Shannon,fill=Veg_L)) + 
  geom_boxplot()
simp <- ggplot(meta_ext,aes(x=Veg_L,y=Simpson,fill=Veg_L)) + 
  geom_boxplot()
PCoA_Veg_L <- ggplot(pcoa_df, aes(PCoA1, PCoA2, color = Veg_L,shape=Location)) +
  geom_point(size = 3) +
  theme_minimal()
(shan | simp) / (PCoA_Veg_L | NULL)


### relative abundance of virus of origin based on Veg_L ###
contigs_net$phylum <- ifelse(
  is.na(contigs_net$phylum) | 
    contigs_net$phylum == "." | 
    grepl("PH|RT", contigs_net$phylum),
  "unassigned",
  contigs_net$phylum
)
colnames(contigs_net)[colnames(contigs_net) == "phylum"] = "phylum"

meta_rel <- contigs_net %>%
  group_by(Veg_L, Replicate, phylum) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Veg_L, Replicate) %>%
  mutate(relative_abundance = count / sum(count))

ggplot(meta_rel, aes(x = factor(Replicate), y = relative_abundance, fill = phylum)) +
  geom_bar(stat = "identity") +
  facet_grid(~ Veg_L, scales = "free_x") +
  ylab("Relative Abundance (%)") +
  xlab("Replicate") +
  scale_y_continuous(labels = scales::percent) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


#################################################################################################################################
 
### Volcano plot for viral activity ###
dplyr::count(contigs_net, contig_id, sampleID)

contig_mat <- as.data.frame(table(contigs_net$contig_id, contigs_net$sampleID))


colnames(contig_mat) <- c("contig_id", "sampleID", "abundance")

contig_long <- contig_mat %>%
  left_join(meta[, c("sampleID", "wetness")], by = "sampleID")



volcano_contig <- contig_long %>%
  group_by(contig_id) %>%
  summarise(
    log2FC = log2(
      (mean(abundance[wetness=="wet"]) + 1) /
        (mean(abundance[wetness=="dry"]) + 1)
    ),
    pvalue = tryCatch(
      wilcox.test(abundance ~ wetness)$p.value,
      error = function(e) NA_real_
    ),
    .groups="drop"
  ) %>%
  mutate(padj = p.adjust(pvalue, method="BH"))

volcano_contig <- volcano_contig %>%
  mutate(
    significant = ifelse(padj < 0.05 & abs(log2FC) > 1, "yes", "no")
  )

ggplot(volcano_contig, aes(x=log2FC, y=-log10(padj), color=significant)) +
  geom_point(size=2) +
  scale_color_manual(values=c("no"="grey","yes"="red")) +
  theme_minimal() +
  geom_vline(xintercept=c(-1,1), linetype="dashed") +
  geom_hline(yintercept=-log10(0.05), linetype="dashed") +
  labs(
    x="log2(Fold Change) wet/dry",
    y="-log10(adjusted p-value)",
    title="Differential abundance of RNA viruses"
  )



############ alluvial plot - viral clusters across conditions ###########
contigs_net$SOM_cat <- NA 

contigs_net$SOM_cat[contigs_net$SOM < 1] <- "very low"
contigs_net$SOM_cat[contigs_net$SOM >= 1 & contigs_net$SOM < 3] <- "low"
contigs_net$SOM_cat[contigs_net$SOM >= 3 & contigs_net$SOM < 6] <- "moderate"
contigs_net$SOM_cat[contigs_net$SOM >= 6 & contigs_net$SOM < 8] <- "good"
contigs_net$SOM_cat[contigs_net$SOM >= 8 & contigs_net$SOM < 12] <- "high"
contigs_net$SOM_cat[contigs_net$SOM >= 12] <- "organic"



alluv_df <- contigs_net %>%
  group_by(phylum, Location, Veg_L, wetness, SOM_cat) %>%
  summarise(count = n(), .groups="drop")

ggplot(alluv_df,
       aes(axis1 = phylum, axis2 = Location, axis3 = Veg_L, axis4 = wetness, axis5 = SOM_cat, y = count)) +
  geom_alluvium(aes(fill = phylum)) +
  geom_stratum() +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size=3) +
  theme_minimal() +
  ggtitle("Alluvial plot: Phylum → location → vegetation → wetness → SOM")


alluv_df_2 <- contigs_net %>%
  group_by(contig_id, Group, Group2, phylum) %>%
  summarise(count = n(), .groups="drop")

ggplot(alluv_df_2,
       aes(axis1 = contig_id, axis2 = Group, axis3 = Group2, y = count)) +
  geom_alluvium(aes(fill = phylum)) +
  geom_stratum() +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size=3) +
  theme_minimal() +
  ggtitle("Alluvial plot: contig ID → Group → Group2")


alluv_df_3 <- contigs_net %>% 
  group_by(phylum, contig_id, wetness) %>%
  summarise(count =n(), .groups="drop")


ggplot(alluv_df_3, 
       aes(axis1=phylum, axis2=contig_id, y=count)) + 
  geom_alluvium(aes(fill = phylum)) + 
  facet_wrap(~ wetness) +
  theme_minimal() + 
  ggtitle("Alluvial plot: phylum → contig_id based on wetness")


p_wet <- ggplot(subset(alluv_df_3, wetness == "wet"),
                aes(axis1 = phylum, axis2 = contig_id, y = count)) + 
  geom_alluvium(aes(fill = phylum)) +
  theme_minimal() +
  ggtitle("Wet")

p_dry <-  ggplot(subset(alluv_df_3, wetness == "dry"),
                 aes(axis1 = phylum, axis2 = contig_id, y = count)) + 
  geom_alluvium(aes(fill = phylum)) +
  theme_minimal() +
  ggtitle("Dry")

p_wet | p_dry

####################### phylum shared among areas, vegetation and conditions ####################

contigs_net_assigned <- contigs_net %>% filter(phylum!="unassigned")


v1=ggvenn(list(dry=contigs_net_assigned$phylum[contigs_net_assigned$wetness=="dry"],
            wet=contigs_net_assigned$phylum[contigs_net_assigned$wetness=="wet"]),
       fill_color=c("red","blue"),
       show_percentage = FALSE)

v2=ggvenn(list(Agricultural=contigs_net_assigned$phylum[contigs_net_assigned$Type=="Agricultural"],
            Forest=contigs_net_assigned$phylum[contigs_net_assigned$Type=="Forest"],
            Grassland=contigs_net_assigned$phylum[contigs_net_assigned$Type=="Grassland"]),
       fill_color=c("yellow","lightgreen","darkgreen"),
       show_percentage = FALSE)

v3=ggvenn(list(Beech=contigs_net_assigned$phylum[contigs_net_assigned$Vegetation=="Beech"],
            Grass=contigs_net_assigned$phylum[contigs_net_assigned$Vegetation=="Grass"],
            Pine=contigs_net_assigned$phylum[contigs_net_assigned$Vegetation=="Pine"],
            WW=contigs_net_assigned$phylum[contigs_net_assigned$Vegetation=="Winter wheat"],
            WW_no=contigs_net_assigned$phylum[contigs_net_assigned$Vegetation=="Winter wheat_not"]),
       fill_color=c("brown","green","darkgreen","beige","yellow"),
       show_percentage = FALSE)

v4=ggvenn(list(Boserup=contigs_net_assigned$phylum[contigs_net_assigned$Location=="Boserup"],
            Foulum=contigs_net_assigned$phylum[contigs_net_assigned$Location=="Foulum"],
            Højbakkegaard=contigs_net_assigned$phylum[contigs_net_assigned$Location=="hojbakkegaard"],
            Risø=contigs_net_assigned$phylum[contigs_net_assigned$Location=="Riso"]),
       fill_color=c("red","green","lightblue","purple"),
       show_percentage = FALSE)
(v1/v2)|(v3/v4)
