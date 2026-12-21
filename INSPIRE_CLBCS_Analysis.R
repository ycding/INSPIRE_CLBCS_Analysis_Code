setwd("Y:/ding/latina_BC/paper/paperwriting/")
library(EnhancedVolcano)
library(tidyverse)
library(psych)
library(lsa)
library(limma)
library(edgeR)
library(Biobase)
library(textclean)
library(EnvStats)
library(ComplexHeatmap)
library(robustHD)
library(circlize)
library(cowplot)
library(abind)
library(broom)
library(ggpubr)
library(rtracklayer)
library(rgl)
library(gridExtra)
library(R.utils)
library(maftools)
library(caret)
library(pROC)
library(cutpointr)
library(Hmisc)

# Load plyr only if your code actually requires it
#library(plyr)

library(survival)
library(survminer)
library(ensembldb)
library(EnsDb.Hsapiens.v86)
library(tidyestimate)
library(estimate)
library(statmod)
library(genefu)
library(MutationalPatterns)
library(sigminer)

rstudioapi::writeRStudioPreference("data_viewer_max_columns", 1000L)
  #get row names
  get.row.name <- function(x){
    row.names(x)<-x[,1]
    x <-x[,-1]
    return(x)
  }
  structure_df <- function(df){ data.frame(
    Variable = names(df),
    Class = sapply(df, class),
    n=seq(1,ncol(df)),
    sum.na=colSums(is.na(df)),
    stringsAsFactors = FALSE)}
options(scipen = T)
ref_genome <- "BSgenome.Hsapiens.UCSC.hg19"
library(ref_genome, character.only = TRUE)
ref_genome2 <- "BSgenome.Hsapiens.UCSC.hg38"
library(ref_genome2, character.only = TRUE)
outersect <- function(x, y, ...) {
  big.vec <- c(x, y, ...)
  duplicates <- big.vec[duplicated(big.vec)]
  setdiff(big.vec, unique(duplicates))
}
# # to merge all data frames by the first id column
merge.all.By.id <- function(x, ..., by = "id") {
  L <- list(...)
  for (i in seq_along(L)) {
    x <- merge(x, L[[i]], by = by, all=T)
    rownames(x) <- x$Row.names
    x$Row.names <- NULL
  }
  return(x)
}

# function to merge all data frames by row names
merge.all <- function(x, ..., by = "row.names") {
  L <- list(...)
  for (i in seq_along(L)) {
    x <- merge(x, L[[i]], by = by, all=T)
    rownames(x) <- x$Row.names
    x$Row.names <- NULL
  }
  return(x)
}

##count the number of duplicates
count.duplicates <- function(DF){
  x <- do.call('paste', c(DF, sep = '\r'))
  ox <- order(x)
  rl <- rle(x[ox])
  cbind(DF[ox[cumsum(rl$lengths)],,drop=FALSE],count = rl$lengths)}

pairwise.fisher.test <- function(x, g, p.adjust.method, ...){
  DNAME <- paste(deparse(substitute(x)), "and", deparse(substitute(g)))
  g <- factor(g)
  
  compare.levels <- function(i, j) {
    ind <- (as.integer(g) %in% c(i, j)) & (is.na(x) == FALSE) & (is.na(g) == FALSE)
    xi <- factor(x[ind], exclude = NULL)
    xj <- factor(g[ind], exclude = NULL)
    tab <- table(xi, xj)
    nonzeromarginal <- (min(apply(tab, 1, sum)) * min(apply(tab, 2, sum)) > 0)
    size <- ((nrow(tab) > 1) * (ncol(tab) > 1) > 0)
    if ((nonzeromarginal == TRUE) & (size == TRUE)){fisher.test(xi, xj, ...)$p.value} else {NA}
  }
  
  PVAL <- pairwise.table(compare.levels, levels(g), p.adjust.method)
  ans <- list(data.name = DNAME, p.value = PVAL, p.adjust.method = p.adjust.method)
  class(ans) <- "pairwise.htest"
  return(ans)
}
pairwise.fisher.test2 <- function(x, g, p.adjust.method, simulate.p.value=TRUE){
  DNAME <- paste(deparse(substitute(x)), "and", deparse(substitute(g)))
  g <- factor(g)
  
  compare.levels <- function(i, j) {
    ind <- (as.integer(g) %in% c(i, j)) & (is.na(x) == FALSE) & (is.na(g) == FALSE)
    xi <- factor(x[ind], exclude = NULL)
    xj <- factor(g[ind], exclude = NULL)
    tab <- table(xi, xj)
    nonzeromarginal <- (min(apply(tab, 1, sum)) * min(apply(tab, 2, sum)) > 0)
    size <- ((nrow(tab) > 1) * (ncol(tab) > 1) > 0)
    if ((nonzeromarginal == TRUE) & (size == TRUE)){fisher.test(xi, xj, simulate.p.value=TRUE)$p.value} else {NA}
  }
  
  PVAL <- pairwise.table(compare.levels, levels(g), p.adjust.method)
  ans <- list(data.name = DNAME, p.value = PVAL, p.adjust.method = p.adjust.method)
  class(ans) <- "pairwise.htest"
  return(ans)
}

col6 <-c("magenta", "royalblue", "green",   "brown4",  "purple3",   "#33c7d8" )
col8 <-c("yellow","magenta", "royalblue", "green",   "brown4",  "purple3",   "#33c7d8", "black" )
col10 <-c("cyan1", "magenta", "black", "brown4", "forestgreen","#006ddb", "green", "purple3", "yellow", "orange"  )
mytheme0 <- theme(strip.background =element_rect(fill="white"),
                  strip.text.x = element_text(size = 12, colour = "brown"),
                  plot.title=element_text(size=11, color="brown"),#face="bold",
                  axis.title=element_text(
                    #face="bold",
                    size=10, color="black"),
                  axis.text=element_text(size=9.5,color="black"),
                  panel.background=element_rect(fill="white",color="black"),
                  panel.grid.major.y=element_line(color="grey",linetype=1),
                  panel.grid.minor.y=element_line(color="grey",linetype=2),
                  panel.grid.minor.x=element_blank(),
                  #legend.position="none",
                  #legend.position="topright",
                  # legend.justification = "bottom",
                  # legend.direction = "vertical",
                  # legend.key=element_blank(),
                  #legend.title = element_text(size=9.5),
                  #legend.text = element_text(size=9)
                  )
mytheme1 <- theme(strip.background =element_rect(fill="white"),
                  strip.text.x = element_text(size = 12, colour = "brown"),
                  plot.title=element_text(size=11, color="black"),#face="bold",
                  axis.title=element_text(
                    #face="bold",
                    size=10, color="black"),
                  axis.text=element_text( size=10,color="black"),
                  panel.background=element_rect(fill="white",color="black"),
                  panel.grid.major.y=element_line(color="grey",linetype=1),
                  panel.grid.minor.y=element_line(color="grey",linetype=2),
                  panel.grid.minor.x=element_blank(),
                  #legend.position="none",
                  #legend.position="topright",
                  legend.justification = "bottom",
                  legend.direction = "vertical",
                  legend.key=element_blank(),
                  legend.title = element_text(size=10),
                  legend.text = element_text(size=10))
mytheme3 <- theme(strip.background =element_rect(fill="white"),
                  strip.text.x = element_text(size = 10, colour = "brown"),
                  plot.title=element_text(face="bold",size=14, color="brown"),
                  axis.title=element_text(
                    #face="bold",
                    size=10, color="black"),
                  axis.text=element_text( size=9,color="black"),
                  panel.background=element_rect(fill="white",color="black"),
                  panel.grid.major.y=element_line(color="grey",linetype=1),
                  panel.grid.minor.y=element_line(color="grey",linetype=2),
                  panel.grid.minor.x=element_blank(),
                  legend.position.inside = c(0.4, 0.3),
                  #legend.justification = "right",
                  legend.direction = "vertical",
                  legend.key=element_blank(),
                  legend.title =element_blank(),
                  #legend.title = element_text(size=11),
                  legend.text = element_text(size=9))
mytheme <- theme(strip.background =element_rect(fill="white"),
                 strip.text.x = element_text(size = 10, colour = "brown"),
                 plot.title=element_text(face="bold",size=14, color="brown"),
                 axis.title=element_text(
                   #face="bold",
                   size=10, color="black"),
                 axis.text=element_text( size=9,color="black"),
                 panel.background=element_rect(fill="white",color="black"),
                 panel.grid.major.y=element_line(color="grey",linetype=1),
                 panel.grid.minor.y=element_line(color="grey",linetype=2),
                 panel.grid.minor.x=element_blank(),
                 #legend.position.inside = c(0.4, 0.1),
                 #legend.position="none",
                 legend.position="bottom",
                 legend.justification = "left",
                 legend.direction = "horizontal",
                 legend.key=element_blank(),
                 legend.title = element_text(size=8),
                 legend.text = element_text(size=8))
mytheme2 <- theme(strip.background =element_rect(fill="white"),
                  strip.text.x = element_text(size = 6, colour = "brown"),
                  plot.title=element_text(
                    #face="bold",
                    size=11, color="black"),
                  axis.title=element_text(
                    #face="bold",
                    size=10, color="black"),
                  axis.text=element_text( size=9,color="black"),
                  panel.background=element_rect(fill="white",color="black"),
                  panel.grid.major.y=element_line(color="grey",linetype=1),
                  panel.grid.minor.y=element_line(color="grey",linetype=2),
                  panel.grid.minor.x=element_blank(),
                  legend.position=c(0.02, 0.98),
                  legend.justification = c("left", "top"),
                  #legend.position="bottom",
                  legend.direction = "vertical",
                  legend.key.size = unit(0.2, "cm"),
                  legend.key=element_blank(),
                  legend.title = element_blank(),
                  legend.text = element_text(size=9),
                  legend.spacing.x = unit(0.1, "cm"))
# theme(plot.title = element_text(size = 12, face = "bold"),
#       legend.title=element_text(size=10), 
#       legend.text=element_text(size=9))
make_panel <- function(dat, xvar, yvar,
                       show_xlab = FALSE,
                       xlab_txt = NULL,
                       ylab_txt = yvar,
                       tag = NULL) {
  d <- dat
  # Colour palettes for x
  if (xvar == "deletion.copy") {
    pal_col   <- c(
      "0" = "#1f77b4","1" = "magenta","2" = "#2ca02c")
    pal_shape <- c(
      "0" = 19,"1" = 19,"2" = 19)
  } else { # HER2
    pal_col   <- c(
      "Negative" = "#3366CC","Positive" = "magenta")
    pal_shape <- c(
      "Negative" = 19, "Positive" = 19)
  }
  ggplot(d, aes(x = .data[[xvar]], y = .data[[yvar]])) +
    geom_violin(
      width = 0.8,alpha = 0.12,
      fill = "orange",colour = "brown4") +
    ggbeeswarm::geom_quasirandom(
      aes(
        colour = .data[[xvar]],
        shape = .data[[xvar]] ),
      size = 1.4,alpha = 0.55,
      dodge.width = 0.6,show.legend = FALSE) +
    geom_boxplot(
      width = 0.45,alpha = 0.15,
      outlier.shape = NA,colour = "black") +
    scale_colour_manual(values = pal_col) +
    scale_shape_manual(values = pal_shape) +
    labs(
      x = if (show_xlab) xlab_txt else NULL,
      y = ylab_txt, tag = tag) +
    theme_classic(base_size = 8) +
    theme(
      plot.margin  = margin(2, 2, 2, 2),
      axis.text.x  = element_text(size = 9.5),
      axis.text.y  = element_text(size = 9.5),
      axis.title.x = element_text(
        size = 9.5,
        margin = margin(t = 2)
      ),
      axis.title.y = element_text(
        size = 9.5,
        margin = margin(r = 2)
      )
    ) +
    # Apply your existing custom themes
    { if (exists("mytheme0")) mytheme0 else theme_void(base_size = 0) } +
    { if (exists("border")) border() else theme_void(base_size = 0) } +
    # Panel label: keep this LAST so it is not overwritten
    theme(
      plot.tag = element_text(
        face = "bold",
        size = 14),
      plot.tag.position = c(0.015, 0.98))
}

filter <- dplyr::filter
mutate <-dplyr::mutate
arrange <-dplyr::arrange
rename <-dplyr::rename
mutsigcv.var19 <-c("Tumor_Sample_Barcode","Hugo_Symbol","Chromosome","Start_Position",
                   "End_Position", "Reference_Allele","Tumor_Seq_Allele1",
                   "Tumor_Seq_Allele2","NCBI_Build", "Variant_Classification", 
                   "Variant_Type","HGVSp_Short", "n_depth", "n_ref_count",
                   "n_alt_count","t_depth","t_ref_count", "t_alt_count","t_alt_ratio")
## file for ensembl ID and gene ID information
id.gene <-get.row.name(read.csv("id.gene.csv"))

## a file for gene list in TME analysis for RNAseq data
expgene <-read.delim("Y:/ding/latina_BC/bulk_test_data.tsv")

#a file to define marker gene for each ecotype cell state
gene.cellstate_clean <-read.csv("gene3933cellstate63.csv")

#a file for annotation of 1052 intergenic transposable elements
te_subfam <-read.csv("te_annotation.csv")

#a file to annotation about 29000 genes
gif <-read.csv("Y:/ding/latina_BC/final/gif.csv")%>%
  distinct(gene,.keep_all = T)

# a file for 46 ecotype cell state and their marker genes for CE9 and CE10  
marker46 <-read.csv("marker46.csv")

# a file for clinical variables and final markers and genes for publication
i1136.inspire.sn6 <-read.csv("i1136.inspire.sn6p.csv")
str.i1136.inspire.sn6 <-structure_df(i1136.inspire.sn6)
#i1136.inspire.sn6$SV_id <-paste(i1136.inspire.sn6$Tumor_Sample_Barcode,i1136.inspire.sn6$id3, sep="_")
table(i1136.inspire.sn6$stage)
sum(is.na(i1136.inspire.sn6$stage))
# a file to annotate all variables in the file of i1136.inspire.sn6
variable.annotation <-read.csv("variable.i1136.inspire.sn5.csv")%>% 
  filter(Variable %in% str.i1136.inspire.sn6$Variable)
table(variable.annotation$Variable_annotation)

# a file to list ecotype-associated cell state
ecotypes <-read.delim("ecotypes.txt")

# input file for Scatter plots from principal components analysis of INSPIRE test samples using 8 reference ancestry groups 
ref546g925f6.eigenvec <- read.csv("ref546g925f6.eigenvec.csv")

###a summary file for processed WES somatic variants
anno1136v19 <-read.csv("anno1136v19.csv")

#input file for lollipop analysis of CTCF
all3dat.CTCF.TP53f <-read.csv("all3dat.CTCF.TP53f5.csv")

##MutSigCV file for INSPIRE samples
gene22inspire <-read.csv("MutSigCV.gene22inspire.csv")

##MutSigCV file for CLBCS samples
mutsigcv.sn312 <-read.delim("lpt146n180v21c.sig_genes.txt")

# raw counts for RNAseq data from INSPIRE samples
rna760p <-get.row.name(read.csv("rna760p.csv"))

# raw counts for RNAseq data from CLBCS samples
rna312p<- get.row.name(read.csv("rna312p.csv"))

## summary input file for clinical variables and final markers and genes for TCGA samples
imgene5.tumor.tcga <-read.csv("tcga5dat.csv")
table(imgene5.tumor.tcga$ETHNICITY)
##annotation file for TCGA summary file 
variable.annotation.tcga <-read.csv("variable.annotation.tcga.csv")

#input files for copy number analysis files from GISTIC2 program
cnv.rna.ancestry.fdr05g <-read.csv("Y:/ding/latina_BC/final/cnv.rna.ancestry.fdr05g.csv")
cnv.lat437 <-read.delim("Y:/ancestry/925_Gem-Extra_N-T_pileup/facets/l437unadj/l437unadj.all_thresholded.by_genes.txt")
cnv.whi390 <-read.delim("Y:/ancestry/925_Gem-Extra_N-T_pileup/facets/w390unadj/w390unadj.all_thresholded.by_genes.txt")
reg.lat437 <-read.delim("Y:/ancestry/925_Gem-Extra_N-T_pileup/facets/l437unadj/l437unadj.all_lesions.conf_90.txt")[1:185,1:9]
reg.whi390 <-read.delim("Y:/ancestry/925_Gem-Extra_N-T_pileup/facets/w390unadj/w390unadj.all_lesions.conf_90.txt")[1:196,1:9]
lat437cnv.score <-read.delim("Y:/ancestry/925_Gem-Extra_N-T_pileup/facets/l437unadj/l437unadj.all_data_by_genes.txt")[,-c(2:3)]%>%
  separate(Gene.Symbol, into=c("gene","other"),sep="\\|")%>% distinct(gene, .keep_all=T)
whi390cnv.score <-read.delim("Y:/ancestry/925_Gem-Extra_N-T_pileup/facets/w390unadj/w390unadj.all_data_by_genes.txt")[,-c(2:3)]%>%
  separate(Gene.Symbol, into=c("gene","other"),sep="\\|")%>% distinct(gene, .keep_all=T)
lat437_whi390_all_lesions.conf_95 <-read.csv("Y:/ancestry/925_Gem-Extra_N-T_pileup/facets/GISTIC2_latina437unadj/lat437_whi390_all_lesions.conf_95.csv")

#### Figure 1, to display ancestry
############################################################
## Figure 1 A-D
############################################################
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(grid)

## =========================================================
## 1. Theme
## =========================================================
mytheme2 <- theme(
  strip.background = element_rect(fill = "white"),
  strip.text.x = element_text(
    size = 6,colour = "brown"),
  
  plot.title = element_text(
    size = 11,color = "black"),
  
  axis.title = element_text(
    size = 10,color = "black"),
  
  axis.text = element_text(
    size = 9,color = "black"),
  panel.background = element_rect(
    fill = "white",color = "black"),
  
  panel.grid.major.y = element_line(
    color = "grey",linetype = 1 ),
  panel.grid.minor.y = element_line(
    color = "grey",linetype = 2),
  
  panel.grid.minor.x = element_blank(),
  legend.key.size = unit(0.2, "cm"),
  legend.key = element_blank(),
  legend.title = element_blank(),
  legend.text = element_text(size = 9),
  legend.spacing.x = unit(0.1, "cm"))

## =========================================================
## 2. Colors and population labels
## =========================================================
pop_order <- c(
  "1European","2Indigenous_American",
  "3African","4East_Asian","5Central_Asian",
  "6Middle_Eastern","7Pacific_Islander","8Siberian")

pop_labels <- c(
  "European","Indigenous American",
  "African","East Asian","Central Asian",
  "Middle Eastern","Pacific Islander","Siberian")

col8c <- c(
  "cyan1","magenta",
  "black","brown4","forestgreen",
  "#006ddb","green","purple3")
names(col8c) <- pop_order

## =========================================================
## 3. Input ancestry data
## =========================================================
ancestry.fig <-variable.annotation[c(2,3,17,53,25:32),]
gem1136ancestry <- i1136.inspire.sn6[, ancestry.fig$Variable2]

colnames(gem1136ancestry)[c(5:12)] <- c(
  "5Central_Asian","3African",
  "7Pacific_Islander","1European","6Middle_Eastern",
  "2Indigenous_American","4East_Asian","8Siberian")

## =========================================================
## 4. Function to make long ancestry data
## =========================================================
make_long_ancestry <- function(dat) {
  dat %>%
    tidyr::pivot_longer(
      cols = all_of(pop_order),names_to = "pop",
      values_to = "Proportion") %>%
    arrange(pop, desc(Proportion)) %>%
    mutate(
      id = germlineID,
      Proportion = as.numeric(Proportion)
    ) %>%
    {
      id_order <- .[!duplicated(.$id), "id", drop = TRUE]
      mutate(.,id = factor(id, levels = id_order))
    }}

## =========================================================
## 5. Function to make ancestry plot
## =========================================================
make_ancestry_plot <- function(dat) {
  ggplot(dat,
    aes(fill = pop,y = Proportion,
      x = as.factor(id))) +
    geom_bar(position = "fill",
      stat = "identity",width = 1) +
    ylim(0, 1) +
    scale_fill_manual(
      values = col8c,breaks = pop_order,
      labels = pop_labels) +
    scale_x_discrete(labels = NULL,breaks = NULL) +
    
    labs( x = "",fill = NULL) +mytheme2 +
    coord_cartesian(clip = "off") +
    theme(
      legend.position = "none",
      plot.margin = margin(2, 2, -4, 2, "pt"),
      panel.spacing = unit(0, "pt"),
      axis.text.y = element_text(size = 10),
      axis.title.y = element_text(size = 10))
}

## =========================================================
## 6. Make ancestry datasets
## =========================================================
white388 <- gem1136ancestry %>%
  dplyr::filter(
    race == "white",dataset2 == "Inspire")%>%
  make_long_ancestry()
nrow(white388)
sum(!duplicated(white388$Tumor_Sample_Barcode))

latina436 <- gem1136ancestry %>%
  dplyr::filter(race == "latina",dataset2 == "Inspire")%>%
  make_long_ancestry()

latina312 <- gem1136ancestry %>%
  dplyr::filter(dataset2 == "CLBCS") %>%make_long_ancestry()
## =========================================================
## 7. Make panels A, B, C
## =========================================================
pA <- make_ancestry_plot(white388)
pB <- make_ancestry_plot(latina436)
pC <- make_ancestry_plot(latina312)
## =========================================================
## 8. Shared ancestry legend below Panel C
## =========================================================
legend_plot <- ggplot(latina436,
  aes(x = as.factor(id),
    y = Proportion,fill = pop)) +
  geom_bar(
    stat = "identity",
    position = "fill",width = 1) +
  scale_fill_manual(
    values = col8c,
    breaks = pop_order,
    labels = pop_labels) +
  guides(
    fill = guide_legend(
      nrow = 1,byrow = TRUE,
      keywidth = unit(0.22, "cm"),
      keyheight = unit(0.35, "cm"))) +
  labs(fill = NULL) +theme_void() +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 11),
    legend.spacing.x = unit(0.015, "cm"),
    
    # move legend upward
    legend.margin = margin(-8, 0, 0, 0, "pt"),
    legend.box.margin = margin(0, 0, 0, 0, "pt"))

g <- ggplot2::ggplotGrob(legend_plot)
legend_index <- which(g$layout$name == "guide-box-bottom")
shared_legend <- g$grobs[[legend_index]]

## =========================================================
## 9. Prepare PCA data for Panel D
## =========================================================
latina436t2 <- latina436[!duplicated(latina436$id),]

white388t2 <- white388[!duplicated(white388$id),]

latina436t2$sample <- gsub("\\.","_",
  latina436t2$Tumor_Sample_Barcode)

white388t2$sample <- gsub("\\.","_",
  white388t2$Tumor_Sample_Barcode)

ref546g925f6.eigenvec <- ref546g925f6.eigenvec %>%
  mutate(
    region2 = case_when(
      region == "Inspire patient" &
        sample %in% white388t2$sample ~"INSPIRE: NHW",
      region == "Inspire patient" &
        sample %in% latina436t2$sample ~"INSPIRE: H/L",
      TRUE ~ region))

ref546g925f6.eigenvec2 <- subset(
  ref546g925f6.eigenvec,
  region2 != "Inspire patient")

region_order <- levels(
  as.factor(ref546g925f6.eigenvec2$region2))

## =========================================================
## 10. PCA colors
## =========================================================
col10c <- c(
  "black",
  "forestgreen","brown4","cyan1",
  "magenta","darkorange","purple3",
  "#006ddb","green","darkgray")
names(col10c) <- region_order

## =========================================================
## 11. Panel D
## =========================================================
pD <- ggplot(
  ref546g925f6.eigenvec2,
  aes(x = PC1,y = PC2,color = region2)) +
  geom_point(size = 1.4) +
  
  scale_color_manual(
    values = col10c,
    breaks = region_order) +
  labs(
    x = "Principal Components Analysis: PC2",
    y = "PC1",color = NULL) +
  
  guides(
    color = guide_legend(
      nrow = 2, byrow = TRUE,
      override.aes = list(size = 2))
  ) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
    # black frame like panels A-C
    panel.border = element_rect(
      colour = "black",fill = NA,linewidth = 0.7),
    
    legend.position = c(0.52, 0.96),
    legend.justification = c(0.5, 1),
    
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.key.size = unit(0.35, "lines"),
    
    legend.spacing.x = unit(0.18, "cm"),
    legend.spacing.y = unit(0.02, "cm"),
    
    legend.text = element_text(
      size = 10,color = "black"),
    
    legend.margin = margin(0, 0, 0, 0, "pt"),
    legend.box.margin = margin(0, 0, 0, 0, "pt"),
    
    axis.title = element_text(
      size = 10,color = "black"),
    
    axis.text = element_text(
      size = 10,color = "black"),
    
    # also make ticks black
    axis.ticks = element_line(
      color = "black"),
    plot.margin = margin(0, 2, 2, 2, "pt"))
## =========================================================
## 12. Combine panels A, B, C
## =========================================================
abc_panel <- cowplot::plot_grid(
  pA,pB,pC,
  ncol = 1, align = "v",axis = "lr",
  labels = c(
    "A","B","C"),
  label_size = 16,label_fontface = "bold",
  # move A/B/C to the left
  label_x = 0.005,hjust = 0,
  rel_heights = c(1,1,1)
)

## =========================================================
## 13. Combine Figure 1 A-D
## =========================================================
full_fig <- cowplot::plot_grid(
  abc_panel,shared_legend,pD,ncol = 1,
  labels = c("", "", "D"),
  label_size = 16,
  label_fontface = "bold",
  rel_heights = c(3, 0.07, 2.25))

outfile <- "Y:/ding/latina_BC/paper/paperwriting/Figure1_ABCD_final_clean1208f.png"

png(
  filename = outfile,width = 8.8,height = 9.5,
  units = "in",res = 1200,pointsize = 9)
grid::grid.newpage()
grid::grid.draw(ggplot2::ggplotGrob(full_fig))
dev.off()

####Somatic mutation from INSPIRE
# after removal of germline polymorphisms c("./1", "0/1","1/1") 
anno824 <-anno1136v19%>%filter(dataset2=="INSPIRE")
anno925b1maf <-read_maf(anno824)
#The prepareMutSig function, part of the maftools R package,
#prepares Mutation Annotation Format (MAF) files for MutSig analysis. 
#It specifically corrects gene names in the MAF file to ensure compatibility 
#with the gene names used in MutSig's covariate files. This function is crucial
#for ensuring accurate results when identifying significantly mutated genes using MutSigCV. 
anno925b1mutsigcv <-prepareMutSig(maf = anno925b1maf)
anno925b1mutsigcv$gene_converted <-ifelse(anno925b1mutsigcv$Hugo_Symbol!=
                                          anno925b1mutsigcv$OG_Hugo_Symbol,"Yes", "No")
anno925c5 <- subset(anno925b1mutsigcv,t_depth>=10 & t_alt_count>=4 & t_alt_ratio>=0.1)
anno925c5.mut.N <- anno925c5 %>% dplyr::group_by(Tumor_Sample_Barcode)%>%
  dplyr::summarise(mut_n_10.4.10=n())

#include 3'UTR and 5'UTR
exon.variants <-c("3'UTR","5'UTR","Frame_Shift_Del","Frame_Shift_Ins",
                  "Missense_Mutation","Nonsense_Mutation","Nonstop_Mutation",
                  "In_Frame_Del","In_Frame_Ins","Silent","Splice_Site","Translation_Start_Site")

# exclude 3'UTR
exon.variants2 <-c("5'UTR","Frame_Shift_Del","Frame_Shift_Ins",
                   "Missense_Mutation","Nonsense_Mutation","Nonstop_Mutation",
                   "In_Frame_Del","In_Frame_Ins","Silent","Splice_Site","Translation_Start_Site")
#exclude all UTR
exon.variants3 <-c("Frame_Shift_Del","Frame_Shift_Ins",
                   "Missense_Mutation","Nonsense_Mutation","Nonstop_Mutation",
                   "In_Frame_Del","In_Frame_Ins","Silent","Splice_Site","Translation_Start_Site")

#exclue silent exon variants
exon.variants4 <-c("Frame_Shift_Del","Frame_Shift_Ins",
                   "Missense_Mutation","Nonsense_Mutation","Nonstop_Mutation",
                   "In_Frame_Del","In_Frame_Ins","Splice_Site","Translation_Start_Site")

#prepare file for MutSigCV, exclude all UTR variants and intron variants (keep splicing)
anno925b1v21c3 <-subset(anno925b1mutsigcv, Variant_Classification %in% exon.variants3)
anno909v21ftc <-subset(anno925b1v21c3,t_depth>=10 & t_alt_count>=4 & t_alt_ratio>=0.1)
sum(!duplicated(anno909v21ftc$Tumor_Sample_Barcode))
gem824var <-variable.annotation[c(2,3,15,17,18,19,20,21,22,23,24,45,46,50,52,53,55,56,57),]
gem824 <-i1136.inspire.sn6[,gem824var$Variable2]%>%
   filter(dataset2=="Inspire") 
anno824v21ftc <-subset(anno909v21ftc, Tumor_Sample_Barcode %in% gem824$Tumor_Sample_Barcode)
sum(!duplicated(anno824v21ftc$Tumor_Sample_Barcode));sum(!duplicated(anno824v21ftc$Tumor_Sample_Barcode))

anno824v21ftc2 <-anno824v21ftc%>%
  filter(Variant_Classification!="Silent")%>%droplevels()

anno824v21ftc2$Variant_Classification <-mgsub(anno824v21ftc2$Variant_Classification,
                    pattern = c("Frame_Shift_Ins", "Translation_Start_Site","Nonstop_Mutation",  "In_Frame_Ins" ),
                replacement = c("Frame_Shift_Del", "Nonsense_Mutation",     "Nonsense_Mutation", "In_Frame_Del"))
table(anno824v21ftc2$Variant_Classification)

anno824v21ftc3 <-anno824v21ftc2
anno824v21ftc3$Variant_Classification <-mgsub(anno824v21ftc3$Variant_Classification,
                      pattern = c("In_Frame_Del",      "Frame_Shift_Del",   "Splice_Site" ),
                   replacement= c("Missense_Mutation", "Nonsense_Mutation", "Nonsense_Mutation"))
anno824v21ftc3$Hugo_Symbol[anno824v21ftc3$Hugo_Symbol=="MLL3"]<- "KMT2C"
sum(!duplicated(anno824v21ftc3$Tumor_Sample_Barcode))

###oncoplot for INSPIRE data
gem824onco <-     gem824 #[,c(1,2,4,6,9,10,11,12,17,20)]
gem824onco$Age <-as.numeric(gem824onco$dx_age)
gem824onco$Age[is.na(gem824onco$Age)]<-61
gem824onco$id2 <-gem824onco$Tumor_Sample_Barcode
#gem824onco$Tumor_Sample_Barcode <- gem824onco$Tumor_Sample_Barcode.y
germut824 <-i1136.inspire.sn6[,c("germlineID","dataset2","gene1")]%>%filter(dataset2=="Inspire")
germut824$BRCA1germ <- ifelse(germut824$gene1=="BRCA1",1,0)
germut824$BRCA2germ <- ifelse(germut824$gene1=="BRCA2",1,0)
germut824$PALB2germ <- ifelse(germut824$gene1=="PALB2",1,0)
foo <-germut824[,c("germlineID","BRCA1germ","BRCA2germ","PALB2germ")]%>%distinct(germlineID,.keep_all = T)
gem824onco2 <-merge(gem824onco, foo, by="germlineID")
gem816onco2 <-subset(gem824onco2, germlineID %in% anno824v21ftc3$Tumor_Sample_Barcode)
sum(!duplicated(gem816onco2$germlineID))
gem816onco2[is.na(gem816onco2)]<-"Missing" # some samples have missing PAM50
gem816brca1 <-gem816onco2[,c("Tumor_Sample_Barcode","BRCA1germ")]%>% 
  filter(BRCA1germ==1)%>%droplevels()%>%
  mutate(Gene="BRCA1", CN="Germline_pathogenic_mutation")
gem816onco2 <- gem816onco2 %>% dplyr::rename("Ethnicity" = "race")
table(gem816onco2$Ethnicity)
gem816onco2$Ethnicity <-mgsub(gem816onco2$Ethnicity,
                        pattern=c("latina","white"),
                        replacement = c("H/L","NHW"))
gem816onco2<-gem816onco2%>%arrange(Ethnicity)
anno824v21ftc3.maf <-read.maf(maf =anno824v21ftc3,
                              verbose = T,clinicalData = gem816onco2 )
vc_col3 =c( "Magenta","#006ddb","green" )
names(vc_col3) = c('Nonsense_Mutation', 'Missense_Mutation', 'Multi_Hit')
raceColor <-c("#006ddb","brown4")
names(raceColor)=c("H/L","NHW")
raceColor <-list(Ethnicity=raceColor)

#genelist<-c(colnames(gene22mut.coded)[c(1:11,13:22)],"KMT2C")
genelist<-c("PTEN", "NCOR1", "CBFB", "ARID1A", "RUNX1", "MAP3K1", "AKT1", "PRRT2", 
            "RB1", "PIK3CA", "KMT2C", "TBX3", "TP53", "CDKN1B", "CTCF", "CDH1",
            "GATA3", "MAP2K4", "FOXA1", "MUC4", "ZFPM1", "HS6ST1")

###Figure 2A oncoplot for 22 genes
png("Y:/ding/latina_BC/paper/paperwriting/anno824v21ftc3gene22t1218.png",         
    width = 7*600,height = 4*600,res = 600,pointsize = 8) 
oncoplot(maf = anno824v21ftc3.maf,drawRowBar=F,showPct =F,
         colors = vc_col3,barcode_mar = 3,
         genes=genelist,legend_height =2,
         showTumorSampleBarcodes = F,legendFontSize = 1.5,
         drawColBar = F,GeneOrderSort =F,anno_height = 0.5,
         annoBorderCol = "white",annotationFontSize = 1.5,fontSize=1,
         gene_mar =6,showTitle = F,sortByAnnotation = T,
         additionalFeatureCex =1.5,removeNonMutated=F,
         clinicalFeatures = 'Ethnicity',
         annotationColor = raceColor)
dev.off()

###to compare frequency difference of nonsilent mutations in each of 22 genes 
##between H/L and NHW
anno824v21ftc4 <- merge(anno824v21ftc3,gem824onco, by="Tumor_Sample_Barcode")
# PIK3CA.anno824v21ftc4 <-subset(anno824v21ftc4, Hugo_Symbol=="PIK3CA")
# table(anno824v21ftc4$Variant_Classification)
anno824v21ftc5 <-anno824v21ftc4%>%distinct(germlineID, .keep_all = T)
table(anno824v21ftc5$race)
anno824v21ftc4gene22 <-anno824v21ftc4%>%filter(Hugo_Symbol %in% genelist )%>%
  mutate(Non_silent ="Yes",NHW=388, Latina=436)
anno824v21ftc4gene22s <-anno824v21ftc4gene22  #[,c(1,2,27,29,34:36)]
colnames(anno824v21ftc4gene22s)
# Total sample numbers
n_latina <- 436
n_white  <- 388

#------------------------------------------------------------
# 1. Count Non-silent mutations for each gene by race
#------------------------------------------------------------
gene_count <- anno824v21ftc4gene22s %>%
  count(Hugo_Symbol, race) %>%
  pivot_wider(
    names_from = race,
    values_from = n,
    values_fill = 0)

#------------------------------------------------------------
# 2. Calculate frequency and Fisher's exact test
#------------------------------------------------------------
# Total number of patients
n_latina <- 436
n_white  <- 388

# Count mutations for each of the 22 genes
gene_fisher <- anno824v21ftc4gene22s %>%
  count(Hugo_Symbol, race) %>%
  pivot_wider(
    names_from = race,
    values_from = n,
    values_fill = 0
  ) %>%rowwise() %>%
  mutate(
    # Frequencies
    freq_latina = latina / n_latina,
    freq_white  = white / n_white,
    # Percentages
    percent_latina = 100 * freq_latina,
    percent_white  = 100 * freq_white,
    fisher = list(
      fisher.test(
        matrix(
          c(latina, n_latina - latina,
            white,  n_white - white),
          nrow = 2,byrow = TRUE)
             )),
    p_value = fisher$p.value,
    OR      = unname(fisher$estimate),
    CI_low  = fisher$conf.int[1],
    CI_high = fisher$conf.int[2]
  ) %>%ungroup() %>%
  # FDR correction across the 22 genes
  mutate(
    FDR = p.adjust(p_value, method = "BH")
  ) %>%
  dplyr::select(
    Hugo_Symbol,latina,white,freq_latina,freq_white,percent_latina,percent_white,OR,CI_low,CI_high,
    p_value,FDR) %>%arrange(p_value)

##write.csv(gene_fisher, "gene22_fisher_mutation_frequency_NHW_Latina.csv")

###mutations of those 22 genes in 312 CLBCS samples
input.sn312<-subset(i1136.inspire.sn6, dataset !="Inspire")%>%
  distinct(Tumor_Sample_Barcode,.keep_all = T)
anno312v21 <- anno1136v19%>%filter(dataset2=="CLBCS")%>%filter(Tumor_Sample_Barcode %in% input.sn312$Tumor_Sample_Barcode)
anno312v21m <-anno312v21[,mutsigcv.var19]

anno312v21c3 <-subset(anno312v21m, Variant_Classification %in% exon.variants3)
anno312v21ftc <-subset(anno312v21c3,t_depth>=10 & t_alt_count>=4 & t_alt_ratio>=0.1)
sum(!duplicated(anno312v21ftc$Tumor_Sample_Barcode))
anno312v21ftc2 <-anno312v21ftc%>%
  filter(Variant_Classification!="Silent")%>%droplevels()
##########write.csv(anno312v21ftc2, "anno312v21ftc2.csv", row.names = F)
anno312v21ftc2$Variant_Classification <-mgsub(anno312v21ftc2$Variant_Classification,
                                              pattern = c("Frame_Shift_Ins", "Translation_Start_Site","Nonstop_Mutation",  "In_Frame_Ins" ),
                                              replacement = c("Frame_Shift_Del", "Nonsense_Mutation",     "Nonsense_Mutation", "In_Frame_Del"))
table(anno312v21ftc2$Variant_Classification)

anno312v21ftc3 <-anno312v21ftc2
anno312v21ftc3$Variant_Classification <-mgsub(anno312v21ftc3$Variant_Classification,
                                              pattern = c("In_Frame_Del",      "Frame_Shift_Del",   "Splice_Site" ),
                                              replacement= c("Missense_Mutation", "Nonsense_Mutation", "Nonsense_Mutation"))
anno312v21ftc3$Hugo_Symbol[anno312v21ftc3$Hugo_Symbol=="MLL3"]<- "KMT2C"
sum(!duplicated(anno312v21ftc3$Tumor_Sample_Barcode))
anno312v21ftc4gene22 <-anno312v21ftc3%>%filter(Hugo_Symbol %in% genelist )%>%
  mutate(Non_silent ="Yes",Latina=312)
table(anno312v21ftc4gene22$Hugo_Symbol)
# AKT1 ARID1A   CBFB   CDH1 CDKN1B   CTCF  FOXA1  GATA3  KMT2C MAP2K4 MAP3K1   MUC4  NCOR1 PIK3CA   PTEN 
# 11      6     18     28      1      8      5     53     27      7     48     35      8    135     13 
# RB1  RUNX1   TBX3   TP53  ZFPM1 
# 4      7     11     89      1 
freq312gene22 <-as.data.frame(table(anno312v21ftc4gene22$Hugo_Symbol))
colnames(freq312gene22)<-c("Gene","mutation_count")
freq312gene22$freq <- round(freq312gene22$mutation_count/312,3)
freq312gene22$N_Mutation_Freq_Latina <- paste0(freq312gene22$mutation_count," (",freq312gene22$freq,")")
CTCF_freq = round(8/312,3)
TP53_freq = round(89/312,3)

##lollipop   Figure 2C
all3dat.CTCF.TP53f$dataset[all3dat.CTCF.TP53f$dataset=="Neuhausen"]<-"CLBCS"
all3dat.CTCF.TP53f$Protein_Change[all3dat.CTCF.TP53f$Protein_Change2=="p.283_285del"]<-"p.R283C"
all3dat.CTCF.TP53f$first_protein_change <- sapply(1:nrow(all3dat.CTCF.TP53f),function(i) strsplit(all3dat.CTCF.TP53f$HGVSp_Short[i], split=":")[[1]][5])
table(all3dat.CTCF.TP53f$dataset)
all3dat.CTCF.TP53latina <- subset(all3dat.CTCF.TP53f, race=="latina")
foo <-all3dat.CTCF.TP53f%>%filter(dataset=="CLBCS" & Hugo_Symbol=="CTCF")
foo2 <-anno312v21ftc4gene22%>%filter(Hugo_Symbol=="CTCF")
all3dat.CTCF.latina <-subset(all3dat.CTCF.TP53latina, Hugo_Symbol=="CTCF")[,c(2,12)]
maf.CTCF.TP53latina = read.maf(maf = all3dat.CTCF.TP53latina)
all3dat.CTCF.TP53sn <- subset(all3dat.CTCF.TP53f, dataset=="CLBCS")
all3dat.CTCF.sn <-subset(all3dat.CTCF.TP53sn,Hugo_Symbol=="CTCF" )%>%
  distinct(patient,.keep_all = T)

maf.CTCF.TP53sn = read.maf(maf = all3dat.CTCF.TP53sn)
all3dat.CTCF.TP53nhw <- subset(all3dat.CTCF.TP53f, race=="white")
maf.CTCF.TP53nhw = read.maf(maf = all3dat.CTCF.TP53nhw)
all3dat.CTCF.TP53tcga <- subset(all3dat.CTCF.TP53f, dataset=="TCGA" & race =="European")
maf.CTCF.TP53tcga = read.maf(maf = all3dat.CTCF.TP53tcga)

###Figure 2C
png("CTCF_lollipop2_latina1208.png",
    width = 3*333, height = 3*300,res = 300,pointsize = 9)
lollipopPlot2(m1 = maf.CTCF.TP53latina, m2 = maf.CTCF.TP53nhw, 
              gene = "CTCF", AACol1 = "Protein_Change", 
              AACol2 = "Protein_Change", pointSize =1.4,
              showDomainLabel = F,domainLabelSize = 1.5,
              m1_name = "H/L from INSPIRE",
              m2_name = "NHW from INSPIRE")
dev.off()

png("CTCF_lollipop2_latina_clbcs_tcga_NHW.png",
    width = 6*333, height = 3*300,res = 300,pointsize = 9)
lollipopPlot2(m1 = maf.CTCF.TP53sn, m2 = maf.CTCF.TP53tcga, 
              gene = "CTCF", AACol1 = "Protein_Change", 
              AACol2 = "Protein_Change", pointSize =1.4,
              showDomainLabel = F,domainLabelSize = 1.5,
              m1_name = "Latina_CLBCS",
              m2_name = "NHW_TCGA")
dev.off()

###frequency difference of CTCF in PAM50 subtypes of LumA or LuMB
CTCF.coh <-all3dat.CTCF.TP53f%>%filter(dataset !="TCGA" & Hugo_Symbol=="CTCF")
CTCF.inspire <-CTCF.coh%>%filter(dataset=="Inspire")
CTCF.inspire2 <-CTCF.inspire[,c(2,11:13,16,20)]

input.inspire.lum <- i1136.inspire.sn6 %>%
  dplyr::filter(dataset == "Inspire" & PAM50 %in% (c("LumA", "LumB")))
table(input.inspire.lum$race, input.inspire.lum$CTCF.somaticMut01)
# Fisher's exact test
fisher.test(table(input.inspire.lum$race, input.inspire.lum$CTCF.somaticMut01))

##Table 1 and Table S1
input.inspire824 <- i1136.inspire.sn6[,1:500] %>%
  dplyr::filter(dataset == "Inspire")
t.test(dx_age~race,data =input.inspire824)
isum824_age.race <-input.inspire824%>% dplyr::group_by(race)%>%
  dplyr::summarize(mean_age=mean(dx_age,na.rm = TRUE ),
                   median_age=median(dx_age, na.rm = TRUE),
                   iqr_age=IQR(dx_age,na.rm = TRUE),
                   min_age=min(dx_age,na.rm = TRUE),
                   Max_age=max(dx_age,na.rm = TRUE),
                   n=n(),
                   non_na = sum(!is.na(dx_age)),
                   missing=sum(is.na(dx_age)))

table(input.inspire824$race,input.inspire824$ER, useNA="always")
fisher.test(input.inspire824$race,input.inspire824$ER)
prop.table(table(input.inspire824$race,input.inspire824$ER),margin=1)

table(input.inspire824$race,input.inspire824$PR, useNA="always")
fisher.test(input.inspire824$race,input.inspire824$PR)
prop.table(table(input.inspire824$race,input.inspire824$PR),margin=1)

input.inspire824$HER2[input.inspire824$HER2==""]<-NA
table(input.inspire824$race,input.inspire824$HER2, useNA="always")
fisher.test(input.inspire824$race,input.inspire824$HER2)
prop.table(table(input.inspire824$race,input.inspire824$HER2),margin=1)
input.inspire824m <-input.inspire824%>%filter(!is.na(ER),!is.na(PR),!is.na(HER2))
input.inspire824m$tn <-ifelse(input.inspire824m$ER=="Negative"&input.inspire824m$PR=="Negative"&input.inspire824m$HER2=="Negative","Yes","No")
table(input.inspire824m$race,input.inspire824m$tn)
prop.table(table(input.inspire824m$race,input.inspire824m$tn),margin=1)
fisher.test(input.inspire824m$race,input.inspire824m$tn)#0.1

table(input.inspire824$race,input.inspire824$stage, useNA="always")
prop.table(table(input.inspire824$race,input.inspire824$stage),margin=1)
fisher.test(input.inspire824$race,input.inspire824$stage)

#multinomial analysis for stage adjusting for age
library(nnet)
input.inspire824$race <-factor(input.inspire824$race, levels = c("white","latina"))
input.inspire824$stage <-factor(input.inspire824$stage,levels = c(1,2,3,4))
m.stage.race <- multinom(stage ~ race + dx_age, data = input.inspire824)
summary(m.stage.race)
library(broom)
#broom::tidy(m.stage.race, conf.int = TRUE)
broom::tidy(m.stage.race) %>%
  dplyr::mutate(odds_ratio = exp(estimate))
# # A tibble: 9 x 7
# y.level term        estimate std.error statistic       p.value odds_ratio
# 1 2       (Intercept)   1.26     0.457        2.76 0.00576            3.54 
# 2 2       racelatina    0.598    0.165        3.63 0.000282           1.82 
# 3 2       dx_age       -0.0316   0.00810     -3.90 0.0000956          0.969
# 4 3       (Intercept)   1.70     0.571        2.98 0.00290            5.48 
# 5 3       racelatina    0.826    0.226        3.66 0.000252           2.28 
# 6 3       dx_age       -0.0608   0.0105      -5.78 0.00000000764      0.941
# 7 4       (Intercept)   1.32     0.702        1.88 0.0605             3.73 
# 8 4       racelatina    0.434    0.280        1.55 0.121              1.54 
# 9 4       dx_age       -0.0612   0.0131      -4.66 0.00000315         0.941
library(emmeans)
emmeans(m.stage.race, ~ stage | race)
pairs(emmeans(m.stage.race, ~ stage | race))
emmeans(m.stage.race, ~ race | stage) %>%
  contrast(method = "pairwise")

#PAM50 by race
table(input.inspire824$pam50.genefu)
table(input.inspire824$race,input.inspire824$pam50.genefu, useNA="always")
prop.table(table(input.inspire824$race,input.inspire824$pam50.genefu),margin=1)
fisher.test(input.inspire824$race,input.inspire824$pam50.genefu,simulate.p.value=TRUE)
foo <- input.inspire824[!is.na(input.inspire824$pam50.genefu),]
fisher.test(foo$race,foo$pam50.genefu,simulate.p.value=TRUE)
fisher.test(foo$race,foo$PAM50.Zhao,simulate.p.value=TRUE)
###recurrence inspire data
input.inspire746 <- subset(input.inspire824, recurrence %in% c("Yes","No"))%>%droplevels()
table(input.inspire746$race,input.inspire746$recurrence, useNA="always")
fisher.test(input.inspire746$race,input.inspire746$recurrence,simulate.p.value=TRUE)
prop.table(table(input.inspire746$race,input.inspire746$recurrence),margin=1)
table(input.inspire824$recurrence)
table(input.inspire824$race);sum(input.inspire824$race=="latina"& !is.na(input.inspire824$CE9))

###is recurrence associated with IA adjust race?
summary(lm(Native_American~recurrence + race + PAM50,data=input.inspire746))
input.inspire746$recurrence01 <-ifelse(input.inspire746$recurrence=="Yes",1,0)
table(input.inspire746$recurrence01)
input.inspire746$recurrence01 <-ifelse(input.inspire746$recurrence=="Yes",1,0)
table(input.inspire746$recurrence01)
input.inspire746$IA_10pct <- input.inspire746$Native_American / 0.1
table(input.inspire746$stage)
fit <- glm(
  recurrence01 ~ IA_10pct + race + stage + PAM50 + dx_age + factor(stage),
  data = input.inspire746,
  family = binomial
)
summary(fit)
exp(cbind(OR = coef(fit),confint.default(fit)))
summary(glm(recurrence01 ~ race + dx_age + factor(stage) + IA_10pct + PAM50, data = input.inspire746, family = binomial))

##frequency of APOBEC3A/B deletion
sum(!is.na(input.inspire824$apobec3B.del.copy))
table(input.inspire824$apobec3B.del.copy,useNA="always")
table(input.inspire824$race,input.inspire824$apobec3B.del.copy)
prop.table(table(input.inspire824$race,input.inspire824$apobec3B.del.copy),1)
fisher.test(input.inspire824$apobec3B.del.copy, input.inspire824$race)
#freq in Latina=(72 + 150)/(72 + 300 + 500)=0.255
#freq in whites =(12+65)/(12+130+634)=0.099
#> 0.255/0.099
#[1] 2.58

summary(input.sn312$dx_age)
table(input.sn312$ER, useNA="always")
prop.table(table(input.sn312$ER),margin = NULL)

table(input.sn312$PR, useNA="always")
prop.table(table(input.sn312$PR),margin = NULL)
table(input.sn312$HER2, useNA="always")
prop.table(table(input.sn312$HER2),margin = NULL)

##for triple Neative, exclude the unknown status first
input.sn302 <-input.sn312%>%filter(!is.na(PR),!is.na(HER2),!is.na(ER))
input.sn302$tn <-ifelse(input.sn302$ER=="Negative"&input.sn302$PR=="Negative"&input.sn302$HER2=="Negative","Yes","No")
table(input.sn302$race,input.sn302$tn)
prop.table(table(input.sn302$race,input.sn302$tn),margin=1)

table(input.sn312$stage, useNA="always")
prop.table(table(input.sn312$stage),margin = NULL)
table(input.sn312$PAM50, useNA="always")
prop.table(table(input.sn312$PAM50),margin = NULL)
table(input.sn312$recurrence, useNA="always")
prop.table(table(input.sn312$recurrence),margin = NULL)
sum(is.na(input.sn312$recurrence))
input.sn312$recurrence[is.na(input.sn312$recurrence)]<-"Yes"
table(input.sn312$recurrence,input.sn312$PAM50,useNA="always")
prop.table(table(input.sn312$recurrence,input.sn312$PAM50),1)
prop.table(table(input.sn312$PAM50))

##Supplemental table 2, MutsigCV from SN312 and Ins
gene22inspire$Gene[gene22inspire$Gene=="MLL3"]<-"KMT2C"
sum(mutsigcv.sn312$q < 0.05)
#gene22inspire.sn <- merge(gene22inspire,mutsigcv.sn312, by.x="Gene", by.y="gene" )[,c(1:13,20:21,26:27)]
##########write.csv(gene22inspire.sn,"gene22inspire827.sn312.csv")
#sum(gene22inspire.sn$q < 0.05)#12
gene22inspire2 <-merge(gene22inspire,gene_fisher,by.x="Gene", by.y="Hugo_Symbol" )
gene22inspire2sn <-merge(gene22inspire2,freq312gene22, by="Gene",all.x=T)
gene22inspire2sn2 <-merge(gene22inspire2sn,mutsigcv.sn312[,c("gene","p","q")],
                          by.x="Gene", by.y="gene",all.x=T)
gene22inspire2sn2$freq_HL <-round(gene22inspire2sn2$freq_latina,3)
gene22inspire2sn2$freq_NHW <-round(gene22inspire2sn2$freq_white,3)
gene22inspire2sn2$N_Mutation_Freq_HL <-paste0(gene22inspire2sn2$latina," (",gene22inspire2sn2$freq_HL,")")
gene22inspire2sn2$N_Mutation_Freq_NHW <-paste0(gene22inspire2sn2$white," (",gene22inspire2sn2$freq_NHW,")")
gene22inspire2sn3 <-gene22inspire2sn2[,c(1,3,5,24,25,15:16,19,21)]
colnames(gene22inspire2sn3) <- c("Gene",	"MutSigCVqvalueHL",	
                                 "MutSigCVqvalueNHW",	"N_MutationFreqHL",
                                 "N_MutationFreqNHW",	"p.valueFisherexacttest",	
                                 "FDRFisherexacttest", "N_MutationFreqHL",
                                 "MutSigCVqvalueHL")
##write.csv(gene22inspire2sn3,"TableS2_gene22INSPIR_CLBCS.csv")

##Supplemental Table S3. Association of genetic ancestry with somatic mutations in 20 genes in 748 H/L
##ancestry using GLM
###association of somatic mutation and IA ancestry
som.mut <-variable.annotation%>%filter(Variable_annotation =="somatic_mutation_01") 
inspire.sn.rna748 <- subset(i1136.inspire.sn6,race=="latina")%>%droplevels()
colnames(inspire.sn.rna748);table(inspire.sn.rna748$dataset2)
str.inspire.sn.rna748 <-structure_df(inspire.sn.rna748)
# mut01lat437be10ancestry1 <- mut01lat437be10ancestry[,-32]
afr.mut01.latina <-lapply(81:100,function(i){
  #i=75
  glmanc <- summary(glm(eval(as.symbol(colnames(inspire.sn.rna748)[i])) ~ African + factor(dataset2),
                        data = inspire.sn.rna748, family = "binomial"))
  res <- data.frame(estimate.Afr=glmanc$coefficients[2,1],
                           p.Afr=glmanc$coefficients[2,4],
                            gene=colnames(inspire.sn.rna748)[i])
  return(res)
})%>%bind_rows()%>%arrange(gene)

iwhi.mut01.latina <-lapply(81:100,function(i){
  glmanc <- summary(glm(eval(as.symbol(colnames(inspire.sn.rna748)[i])) ~ White3 + factor(dataset2),
                        data = inspire.sn.rna748, family = "binomial"))
  res <- data.frame(estimate.white3=glmanc$coefficients[2,1],p.white3=glmanc$coefficients[2,4],
                    gene=colnames(inspire.sn.rna748)[i])
  return(res)
})%>%bind_rows()%>%arrange(gene)
# 
IA.mut01.latina <-lapply(81:100,function(i){
  #i=21
  glmanc <- summary(glm(eval(as.symbol(colnames(inspire.sn.rna748)[i])) ~ Native_American + factor(dataset2),
                        data = inspire.sn.rna748, family = "binomial"))
  res <- data.frame(
    number_latina = nrow(inspire.sn.rna748),
    Number.mutation=sum(as.numeric(as.character(inspire.sn.rna748[[colnames(inspire.sn.rna748)[i]]]))),
    Freq_mutation=round(sum(as.numeric(as.character(inspire.sn.rna748[[colnames(inspire.sn.rna748)[i]]])))/nrow(inspire.sn.rna748),3),
    estimate.IA=glmanc$coefficients[2,1],p.IA=glmanc$coefficients[2,4],
    gene=colnames(inspire.sn.rna748)[i])
  return(res)
})%>%bind_rows()%>%arrange(gene)
#
ances3.mut01.latina<-cbind(afr.mut01.latina,iwhi.mut01.latina,IA.mut01.latina)[,c(3,7:11,1:2,4:5)]
colnames(ances3.mut01.latina)
###write.csv(ances3.mut01.latina,"ancestry_somatic_mut01_latina748_11022026.csv")
table(inspire.sn.rna748$dataset2,inspire.sn.rna748$CTCF.somaticMut01)
#checking an example of gene, CTCF
IA_CTCF.latina748 <-inspire.sn.rna748%>% dplyr::group_by(CTCF.somaticMut01)%>%
  dplyr::summarize(mean=round(mean(Native_American,na.rm = TRUE ),4),
                   median=round(median(Native_American, na.rm = TRUE),4))%>%
  arrange(CTCF.somaticMut01)

###Supplemental Table 4, 6
input.inspire824 <-subset(i1136.inspire.sn6, dataset =="Inspire")[,1:498]%>%droplevels()
input.inspire824$PAM50 <-factor(input.inspire824$PAM50, levels = c("LumA","LumB", "Her2","Basal","Normal"))
input.inspire824$race <-factor(input.inspire824$race, levels = c("white","latina"))
input.sn312 <-subset(i1136.inspire.sn6, dataset !="Inspire")[,1:498]%>%droplevels()
input.sn312$PAM50 <- factor(input.sn312$PAM50, levels = c("LumA","LumB", "Her2","Basal","Normal"))

table(input.inspire824$TP53.somaticMut01,input.inspire824$PAM50,useNA="always")
prop.table(table(input.inspire824$TP53.somaticMut01,input.inspire824$PAM50),1)
table(input.sn312$TP53.somaticMut01,input.sn312$PAM50 ,useNA="always")
prop.table(table(input.sn312$TP53.somaticMut01,input.sn312$PAM50),1)

table(input.inspire824$CTCF.somaticMut01,input.inspire824$PAM50,useNA="always")
prop.table(table(input.inspire824$CTCF.somaticMut01,input.inspire824$PAM50),1)
table(input.sn312$CTCF.somaticMut01,input.sn312$PAM50,useNA="always")
prop.table(table(input.sn312$CTCF.somaticMut01,input.sn312$PAM50),1)

summary(glm(TP53.somaticMut01 ~ Neo + dx_age + factor(stage)  + Native_American + factor(race) + PAM50,
            data = input.inspire824, family = "binomial"))

summary(glm(TP53.somaticMut01 ~ dx_age + Native_American + factor(stage) + PAM50,
            data = input.sn312, family = "binomial"))

###Supplemental Table 7, race difference of mutation signatures in inspire study##
input.inspire824 <-subset(i1136.inspire.sn6, dataset =="Inspire")[,1:498]%>%droplevels()
input.inspire824$PAM50 <-factor(input.inspire824$PAM50, levels = c("LumA","LumB", "Her2","Basal","Normal"))
input.inspire824$race <-factor(input.inspire824$race, levels = c("white","latina"))
input.sn312 <-subset(i1136.inspire.sn6, dataset !="Inspire")[,1:498]%>%droplevels()
input.sn312$PAM50 <- factor(input.sn312$PAM50, levels = c("LumA","LumB", "Her2","Basal","Normal"))
sbs <-variable.annotation%>%filter(Variable_annotation=="cosmic_mutation_signature_Version2_SigProfileAssignment")
input.sn312.sbs <- get.row.name(input.sn312[,c("Tumor_Sample_Barcode",sbs$Variable2,"count_mutation")])
input.sn312.sbs$n_signature <- rowSums(input.sn312.sbs[, 1:26] > 0)
input.sn312.sbs$dataset2 <-"CLBCS"

sbs2inspire824<-input.inspire824%>%filter(!is.na(SBS2_v2.0_sp))
sbs2inspire824 <-get.row.name(sbs2inspire824[,c("Tumor_Sample_Barcode",sbs$Variable2,"count_mutation")])
colnames(sbs2inspire824)
sum(sbs2inspire824$count_mutation>=25);sum(sbs2inspire824$count_mutation>=50);nrow(sbs2inspire824)
sbs2inspire824$n_signature <- rowSums(sbs2inspire824[, 1:26] > 0)
sbs2inspire824 <-subset(sbs2inspire824,count_mutation >=10)%>%arrange(count_mutation)%>%mutate(dataset2="INSPIRE")
sbs2dataset2 <-rbind(input.sn312.sbs,sbs2inspire824)
table(sbs2dataset2$n_signature);nrow(sbs2dataset2);table(sbs2dataset2$data)

####signature difference between populations
sig.race.3test <- lapply(
  match(sbs$Variable2, colnames(input.inspire824)),
  function(i){
    #i=235
  #colnames(input.inspire824)[i]
  ss <-input.inspire824[,c("Tumor_Sample_Barcode","race",colnames(input.inspire824)[i])]%>%filter(!is.na(eval(as.symbol(colnames(input.inspire824)[i]))))
  ss$present <-ifelse(ss[[colnames(input.inspire824)[i]]]>0,"Yes", "No")
  fish.test <-fisher.test(ss$race,ss$present)
  s.latina <-sum(ss$race=="latina"& ss[[colnames(input.inspire824)[i]]]>0)
  s.white <-sum(ss$race=="white"& ss[[colnames(input.inspire824)[i]]]>0)
  res <- wilcox.test(eval(as.symbol(colnames(input.inspire824)[i])) ~ race, data = input.inspire824,exact = FALSE)
  res.lm <-summary(lm(eval(as.symbol(colnames(input.inspire824)[i])) ~ race, data=input.inspire824))
  res.lm.adj <-summary(lm(eval(as.symbol(colnames(input.inspire824)[i])) ~ race  +dx_age + factor(stage) + PAM50,data=input.inspire824))
  # res.lm.adj2 <-summary(lm(eval(as.symbol(colnames(input.inspire824)[i])) ~ race  + Native_American +dx_age + factor(stage) + PAM50,data=input.inspire824))
  sig.race <-input.inspire824%>% dplyr::group_by(race)%>%
    dplyr::summarize(mean=round(mean(!!sym(colnames(input.inspire824)[i]),na.rm = TRUE ),3),
                     median=round(median(!!sym(colnames(input.inspire824)[i]), na.rm = TRUE),3))
  sig.race <- sig.race %>%mutate(signature=colnames(input.inspire824)[i], 
                                 p.wilcox.test = res$p.value,p.fisher = fish.test$p.value,
                                 sbs.latina=s.latina, sbs.nhw=s.white, n.Latina = sum(ss$race=="latina"), n.NHW=sum(ss$race=="white"),
                                 estimate.lm.univariate=res.lm$coefficients[2,1],
                                 p.lm.univariate=res.lm$coefficients[2,4],
                                 estimate.race.multivariate=res.lm.adj$coefficients[2,1],
                                 p.race.multivariate=res.lm.adj$coefficients[2,4],
                                 estimate.age.multivariate=res.lm.adj$coefficients[3,1],
                                 p.age.multivariate=res.lm.adj$coefficients[3,4])%>%
    mutate(mean_median=paste(mean, median,sep = "_"))
  sig.race<-sig.race[,-c(2:3)]
  return(sig.race)
})%>%bind_rows()%>%spread(race,mean_median)%>%arrange(p.race.multivariate)

sig.race.3test$SBS_signature <-sig.race.3test$signature
sig.race.3test$SBS_signature <-gsub(sig.race.3test$SBS_signature, pattern="Signature_", replacement="SBS")
sig.race.3test<-sig.race.3test%>%
  mutate(Prop_HL=round(sbs.latina/n.Latina,3),Prop_NHW=round(sbs.nhw/n.NHW,3),
         SBS=sapply(1:nrow(sig.race.3test),function(i) strsplit(SBS_signature[i],split="_")[[1]][1]),
         version=sapply(1:nrow(sig.race.3test),function(i) strsplit(SBS_signature[i],split="_")[[1]][2]),
         SBS_assignment_method=sapply(1:nrow(sig.race.3test),function(i) strsplit(SBS_signature[i],split="_")[[1]][3]))

sig.race.3test$common5percent <-ifelse(sig.race.3test$Prop_HL> 0.05|sig.race.3test$Prop_NHW>0.05,1,0)
colnames(sig.race.3test)
sig.race.3test.v <-sig.race.3test[,c(19,4,17,15,5,18,14,2:3,10:13,22)]
# using mutation count >=25 
input.inspire678 <-subset(input.inspire824,count_mutation>=25)%>%filter(!is.na(SBS2_v2.0_sp))%>%droplevels()
sig.race.3test.mut25 <-lapply(
  match(sbs$Variable2, colnames(input.inspire678)),
function(i){
  # i=80
  # colnames(input.inspire678)[i]
  ss <-input.inspire678[,c("Tumor_Sample_Barcode","race",colnames(input.inspire678)[i])]%>%filter(!is.na(eval(as.symbol(colnames(input.inspire678)[i]))))
  ss$present <-ifelse(ss[[colnames(input.inspire678)[i]]]>0,"Yes", "No")
  fish.test <-fisher.test(ss$race,ss$present)
  s.latina <-sum(ss$race=="latina"& ss[[colnames(input.inspire678)[i]]]>0)
  s.white <-sum(ss$race=="white"& ss[[colnames(input.inspire678)[i]]]>0)
  res <- wilcox.test(eval(as.symbol(colnames(input.inspire678)[i])) ~ race, data = input.inspire678,exact = FALSE)
  res.lm <-summary(lm(eval(as.symbol(colnames(input.inspire678)[i])) ~ race, data=input.inspire678))
  res.lm.adj <-summary(lm(eval(as.symbol(colnames(input.inspire678)[i])) ~ race + dx_age + factor(stage) + PAM50,data=input.inspire678))
  
  sig.race <-input.inspire678%>% dplyr::group_by(race)%>%
    dplyr::summarize(mean=round(mean(!!sym(colnames(input.inspire678)[i]),na.rm = TRUE ),3),
                     median=round(median(!!sym(colnames(input.inspire678)[i]), na.rm = TRUE),3))
  sig.race <- sig.race %>%mutate(signature=colnames(input.inspire678)[i], 
                                 p.wilcox.test = res$p.value,p.fisher = fish.test$p.value,
                                 sbs.latina=s.latina, sbs.nhw=s.white, n.Latina = sum(ss$race=="latina"), n.NHW=sum(ss$race=="white"),
                                 estimate.lm.univariate=res.lm$coefficients[2,1],
                                 p.lm.univariate=res.lm$coefficients[2,4],
                                 estimate.race.multivariate=res.lm.adj$coefficients[2,1],
                                 p.race.multivariate=res.lm.adj$coefficients[2,4],
                                 estimate.age.multivariate=res.lm.adj$coefficients[3,1],
                                 p.age.multivariate=res.lm.adj$coefficients[3,4])%>%
    mutate(mean_median=paste(mean, median,sep = "_"))
  sig.race<-sig.race[,-c(2:3)]
  return(sig.race)
})%>%bind_rows()%>%spread(race,mean_median)%>%arrange(p.race.multivariate)

sig.race.3test.mut25$SBS_signature <-sig.race.3test.mut25$signature
sig.race.3test.mut25$SBS_signature <-gsub(sig.race.3test.mut25$SBS_signature, pattern="Signature_", replacement="SBS")
sig.race.3test.mut25<-sig.race.3test.mut25%>%
  mutate(Prop_HL=round(sbs.latina/n.Latina,3),Prop_NHW=round(sbs.nhw/n.NHW,3),
         SBS=sapply(1:nrow(sig.race.3test.mut25),function(i) strsplit(SBS_signature[i],split="_")[[1]][1]),
         version=sapply(1:nrow(sig.race.3test.mut25),function(i) strsplit(SBS_signature[i],split="_")[[1]][2]),
         SBS_assignment_method=sapply(1:nrow(sig.race.3test.mut25),function(i) strsplit(SBS_signature[i],split="_")[[1]][3]))
sig.race.3test.mut25$common5percent <-ifelse(sig.race.3test.mut25$Prop_HL> 0.05|sig.race.3test.mut25$Prop_NHW>0.05,1,0)
sig.race.3test.mut25.v <-sig.race.3test.mut25[,c(19,4,17,15,5,18,14,2:3,10:13,22)]

# using mutation count >=50
input.inspire378 <-subset(input.inspire824,count_mutation>=50)%>%filter(!is.na(SBS2_v2.0_sp))%>%droplevels()
sig.race.3test.mut50 <-lapply(
  match(sbs$Variable2, colnames(input.inspire378)),
  function(i){
    # i=80
    # colnames(input.inspire678)[i]
    ss <-input.inspire378[,c("Tumor_Sample_Barcode","race",colnames(input.inspire378)[i])]%>%filter(!is.na(eval(as.symbol(colnames(input.inspire378)[i]))))
  ss$present <-ifelse(ss[[colnames(input.inspire378)[i]]]>0,"Yes", "No")
  fish.test <-fisher.test(ss$race,ss$present)
  s.latina <-sum(ss$race=="latina"& ss[[colnames(input.inspire378)[i]]]>0)
  s.white <-sum(ss$race=="white"& ss[[colnames(input.inspire378)[i]]]>0)
  res <- wilcox.test(eval(as.symbol(colnames(input.inspire378)[i])) ~ race, data = input.inspire378,exact = FALSE)
  res.lm <-summary(lm(eval(as.symbol(colnames(input.inspire378)[i])) ~ race, data=input.inspire378))
  res.lm.adj <- summary(lm(eval(as.symbol(colnames(input.inspire378)[i])) ~ race + dx_age + factor(stage) + PAM50,data=input.inspire378))
  
  sig.race <-input.inspire378%>% dplyr::group_by(race)%>%
    dplyr::summarize(mean=round(mean(!!sym(colnames(input.inspire378)[i]),na.rm = TRUE ),3),
                     median=round(median(!!sym(colnames(input.inspire378)[i]), na.rm = TRUE),3))
  sig.race <- sig.race %>%mutate(signature=colnames(input.inspire378)[i], 
                                 p.wilcox.test = res$p.value,p.fisher = fish.test$p.value,
                                 sbs.latina=s.latina, sbs.nhw=s.white, n.Latina = sum(ss$race=="latina"), n.NHW=sum(ss$race=="white"),
                                 estimate.lm.univariate=res.lm$coefficients[2,1],
                                 p.lm.univariate=res.lm$coefficients[2,4],
                                 estimate.race.multivariate=res.lm.adj$coefficients[2,1],
                                 p.race.multivariate=res.lm.adj$coefficients[2,4],
                                 estimate.age.multivariate=res.lm.adj$coefficients[3,1],
                                 p.age.multivariate=res.lm.adj$coefficients[3,4])%>%
    mutate(mean_median=paste(mean, median,sep = "_"))
  sig.race<-sig.race[,-c(2:3)]
  return(sig.race)
})%>%bind_rows()%>%spread(race,mean_median)%>%arrange(p.race.multivariate)

sig.race.3test.mut50$SBS_signature <-sig.race.3test.mut50$signature
sig.race.3test.mut50$SBS_signature <-gsub(sig.race.3test.mut50$SBS_signature, pattern="Signature_", replacement="SBS")
sig.race.3test.mut50<-sig.race.3test.mut50%>%
  mutate(Prop_HL=round(sbs.latina/n.Latina,3),Prop_NHW=round(sbs.nhw/n.NHW,3),
         SBS=sapply(1:nrow(sig.race.3test.mut50),function(i) strsplit(SBS_signature[i],split="_")[[1]][1]),
         version=sapply(1:nrow(sig.race.3test.mut50),function(i) strsplit(SBS_signature[i],split="_")[[1]][2]),
         SBS_assignment_method=sapply(1:nrow(sig.race.3test.mut50),function(i) strsplit(SBS_signature[i],split="_")[[1]][3]))
sig.race.3test.mut50$common5percent <-ifelse(sig.race.3test.mut50$Prop_HL> 0.05|sig.race.3test.mut50$Prop_NHW>0.05,1,0)
sig.race.3test.mut50.v <-sig.race.3test.mut50[,c(19,4,17,15,5,18,14,2:3,10:13,22)]

###write.csv(sig.race.3test.mut25.v,"sig.race.3test.mut25.csv", row.names = F)

####Processing RNAseq data for CLBCS samples
input.sn.rna312 <-subset(i1136.inspire.sn6, dataset2=="CLBCS" & !is.na(PAM50))
rna312 <-as.data.frame(round(as.matrix(rna312p),digits = 0))
rna312info <-get.row.name(merge(id.gene[,1,drop=F],rna312, by=0))
rna312info <-rna312info[,c("Length", input.sn.rna312$x.id.batch )]
dim(rna312info);head(rna312info)[1:4,1:4]
# # # # # # ##normalization of RNA expression values
 y.rna312 <- DGEList(rna312info[,-1], group=factor(input.sn.rna312$ER),
                      genes=rna312info[,1,drop=F])
  options(digits=3)
  y.rna312$samples
# # # # # #Filtering to remove lowly expressed gene, 5/12=0.4,  at least 5 counts per library, here min lib size is around 12 million.  
 keep <- rowSums(cpm(y.rna312) > 0.4) >= 5
 table(keep)
 y.rna312 <- y.rna312[keep, , keep.lib.sizes=FALSE]
# # # # # # Normalization for composition bias by trimmed mean of M values (TMM) 
 y.rna312 <- calcNormFactors(y.rna312)
 y.rna312$samples
# # # # convert the read counts into log2-counts-per-million (logCPM) values.
 rna.logCPM.sn312 <- cpm(y.rna312, prior.count=2, log=TRUE)
 dim(rna.logCPM.sn312);head(rna.logCPM.sn312)[1:3,1:3]
 rna.logCPM.sn312n2 <-merge(id.gene[,5,drop=F], rna.logCPM.sn312, by=0)%>%
    distinct(gene,.keep_all=T)
rna.logCPM.sn312n3 <-get.row.name(rna.logCPM.sn312n2[,-1])
# # # convert to FPKM
rna312fpkm <- as.data.frame(rpkm(y.rna312, gene.length=y.rna312$genes$Length))
rna312fpkm2 <-merge(id.gene[,5,drop=F], rna312fpkm, by=0)%>%
distinct(gene,.keep_all=T)
rna312fpkm3 <-get.row.name(rna312fpkm2[,-1])

# library(xCell)
# 
# # Make sure input is numeric matrix
# rna312fpkm3 <- as.matrix(rna312fpkm3)
# storage.mode(rna312fpkm3) <- "numeric"
# 
# # Quick checks
# dim(rna312fpkm3);class(rna312fpkm3)
# sum(is.na(rna312fpkm3))
# sum(duplicated(rownames(rna312fpkm3)))
# head(rownames(rna312fpkm3))
# 
# # Run xCell
# xcell.sn312 <- xCellAnalysis(rna312fpkm3,rnaseq = TRUE)
# 
# # Check results
# dim(xcell.sn312)
# rownames(xcell.sn312)
# xcell.sn312[1:10, 1:5]
# xcell.sn312.t <- as.data.frame(t(xcell.sn312))
# dim(xcell.sn312.t);head(xcell.sn312.t)[1:4,1:4]
# xcell.sn312.t$sample <- rownames(xcell.sn312.t)
# xcell_annotation <- data.frame(
#   CellType = c(
#     "aDC", "Adipocytes", "Astrocytes", "B-cells", "Basophils",
#     "CD4+ memory T-cells", "CD4+ naive T-cells", "CD4+ T-cells",
#     "CD4+ Tcm", "CD4+ Tem", "CD8+ naive T-cells", "CD8+ T-cells",
#     "CD8+ Tcm", "CD8+ Tem", "cDC", "Chondrocytes",
#     "Class-switched memory B-cells", "CLP", "CMP", "DC",
#     "Endothelial cells", "Eosinophils", "Epithelial cells",
#     "Erythrocytes", "Fibroblasts", "GMP", "Hepatocytes", "HSC",
#     "iDC", "Keratinocytes", "ly Endothelial cells", "Macrophages",
#     "Macrophages M1", "Macrophages M2", "Mast cells",
#     "Megakaryocytes", "Melanocytes", "Memory B-cells", "MEP",
#     "Mesangial cells", "Monocytes", "MPP", "MSC",
#     "mv Endothelial cells", "Myocytes", "naive B-cells", "Neurons",
#     "Neutrophils", "NK cells", "NKT", "Osteoblast", "pDC",
#     "Pericytes", "Plasma cells", "Platelets", "Preadipocytes",
#     "pro B-cells", "Sebocytes", "Skeletal muscle", "Smooth muscle",
#     "Tgd cells", "Th1 cells", "Th2 cells", "Tregs"
#   ),
#   
#   Compartment = c(
#     "Immune", "Stromal/Other", "Stromal/Other", "Immune", "Immune",
#     "Immune", "Immune", "Immune", "Immune", "Immune",
#     "Immune", "Immune", "Immune", "Immune", "Immune",
#     "Stromal/Other", "Immune", "Immune", "Immune", "Immune",
#     "Stromal/Other", "Immune", "Stromal/Other", "Stromal/Other",
#     "Stromal/Other", "Immune", "Stromal/Other", "Immune",
#     "Immune", "Stromal/Other", "Stromal/Other", "Immune",
#     "Immune", "Immune", "Immune", "Immune",
#     "Stromal/Other", "Immune", "Immune", "Stromal/Other",
#     "Immune", "Immune", "Stromal/Other", "Stromal/Other",
#     "Stromal/Other", "Immune", "Stromal/Other", "Immune",
#     "Immune", "Immune", "Stromal/Other", "Immune",
#     "Stromal/Other", "Immune", "Immune", "Stromal/Other",
#     "Immune", "Stromal/Other", "Stromal/Other", "Stromal/Other",
#     "Immune", "Immune", "Immune", "Immune"
#   ),
#   
#   Lineage = c(
#     "DC", "Adipocyte", "Neural", "B cell", "Granulocyte",
#     "T cell", "T cell", "T cell", "T cell", "T cell",
#     "T cell", "T cell", "T cell", "T cell", "DC",
#     "Mesenchymal", "B cell", "Stem/Progenitor", "Stem/Progenitor", "DC",
#     "Endothelial", "Granulocyte", "Epithelial", "Erythroid",
#     "Fibroblast", "Stem/Progenitor", "Epithelial", "Stem/Progenitor",
#     "DC", "Epithelial", "Endothelial", "Macrophage",
#     "Macrophage", "Macrophage", "Mast cell", "Megakaryocyte",
#     "Melanocyte", "B cell", "Stem/Progenitor", "Mesenchymal",
#     "Monocyte", "Stem/Progenitor", "Mesenchymal", "Endothelial",
#     "Muscle", "B cell", "Neural", "Granulocyte",
#     "NK/NKT", "NK/NKT", "Mesenchymal", "DC",
#     "Pericyte", "B cell", "Megakaryocyte",
#     "Adipocyte", "B cell", "Epithelial", "Muscle", "Muscle",
#     "T cell", "T cell", "T cell", "T cell"
#   ),
#   stringsAsFactors = FALSE
# )
# 
# # Add the 3 xCell summary scores
# summary_annotation <- data.frame(
#   CellType = c(
#     "ImmuneScore",
#     "StromaScore",
#     "MicroenvironmentScore"
#   ),
#   Compartment = c(
#     "Summary",
#     "Summary",
#     "Summary"
#   ),
#   Lineage = c(
#     "Summary score",
#     "Summary score",
#     "Summary score"
#   ),
#   stringsAsFactors = FALSE
# )
# 
# # Add to the 64 cell-type annotations
# xcell_annotation <- rbind(
#   xcell_annotation,
#   summary_annotation
# )
# 
# # Create clean ID
# xcell_annotation$ID <- gsub(
#   "[^A-Za-z0-9]+",
#   "_",
#   xcell_annotation$CellType
# )
# 
# # Remove leading or trailing underscores
# xcell_annotation$ID <- gsub(
#   "^_|_$",
#   "",
#   xcell_annotation$ID
# )
# 
# xcell_annotation <- xcell_annotation[
#   , c("ID", "CellType", "Compartment", "Lineage")
# ]
# 
# # Put ID first
# xcell_annotation <- xcell_annotation[
#   , c("ID", "CellType", "Compartment", "Lineage")
# ]
# 
# # Check
# dim(xcell_annotation)
# tail(xcell_annotation)
# head(xcell_annotation)
# 
# xcell.sn312.t2 <-xcell.sn312.t[,xcell_annotation$CellType]
# colnames(xcell.sn312.t2)<-xcell_annotation$ID
# colnames(xcell.sn312.t2) <-paste0(colnames(xcell.sn312.t2),"|xCell")
# #write.csv(
#   xcell.sn312.t2,
#   "SN312_xCell_enrichment_scores.csv"
# )
# 
# save(
#   xcell.sn312.t2,
#   file = "SN312_xCell_enrichment_scores.RData"
# )

# 
# wolf312 <-as.data.frame(t(get.row.name(read.csv("Y:/ding/latina_BC/signature139/SN330.WolfSignatures.meanCtrScl.csv"))[,input.sn.rna312$x.id.batch]))
# colnames(wolf312) <-paste0(colnames(wolf312), "|Wolf68sig")
# CIBERSORTx_sn330_LM22 <-get.row.name(read.csv("Y:/ding/latina_BC/signature139/CIBERSORTx_sn330_LM22.csv"))
# colnames(CIBERSORTx_sn330_LM22)<- paste0(colnames(CIBERSORTx_sn330_LM22), "|CIBERSORTxLM22")
# CIBERSORTx_sn330_TR4 <-get.row.name(read.csv("Y:/ding/latina_BC/signature139/CIBERSORTx_sn330_TR4.csv"))
# colnames(CIBERSORTx_sn330_TR4)<- paste0(colnames(CIBERSORTx_sn330_TR4), "|CIBERSORTxTR4")
# sig3sn <-merge.all(wolf312,CIBERSORTx_sn330_LM22,CIBERSORTx_sn330_TR4,xcell.sn312.t2)

# ##########Pocessing RNAseq for INSPIRE data
pheno749immG<-subset(i1136.inspire.sn6[,1:500], dataset2=="Inspire")%>%filter(!is.na(CE9))
rna760info <-merge(id.gene[,c(1,5)],rna760p,by.x="gene", by.y=0)%>%
  distinct(gene,.keep_all = T)
rna749info <-get.row.name(rna760info)[,c("Length", pheno749immG$Tumor_Sample_Barcode )]
dim(rna749info);head(rna749info)[1:4,1:4]
# dim(gem749); head(gem749)[1:3,1:3]
# # # # ##normalization of RNA expression values
# y.rna849 <- DGEList(rna749info[,-1], group=factor(pheno749immG$ER),
#                      genes=rna749info[,1,drop=F])
# options(digits=3)
# y.rna849$samples
# # # 
# # # #Filtering to remove lowly expressed gene, 5/12=0.4,  at least 5 counts per library, here min lib size is around 12 million.  
# keep <- rowSums(cpm(y.rna849) > 0.2) >= 5
# table(keep)
# y.rna849 <- y.rna849[keep, , keep.lib.sizes=FALSE]
# # # 
# # # # Normalization for composition bias by trimmed mean of M values (TMM) 
# y.rna849 <- calcNormFactors(y.rna849)
# y.rna849$samples
# # # 
# # # # convert the read counts into log2-counts-per-million (logCPM) values.
# rna849.logCPM <- cpm(y.rna849, prior.count=2, log=TRUE)
# dim(rna849.logCPM)
# head(rna849.logCPM)[1:3,1:3]
# # 
# # # convert to FPKM
# rna849.fpkm <- as.data.frame(rpkm(y.rna849, gene.length=y.rna849$genes$Length))
# head(rna849.fpkm)[1:4,1:4];dim(rna849.fpkm)
# rna749fpkm <- as.matrix(rna849.fpkm)
# storage.mode(rna749fpkm) <- "numeric"
# 
# # Quick checks
# dim(rna749fpkm);class(rna749fpkm)
# sum(is.na(rna749fpkm))
# sum(duplicated(rownames(rna749fpkm)))
# head(rownames(rna749fpkm))
# 
# # Run xCell
# xcell.rna749 <- xCellAnalysis(rna749fpkm,rnaseq = TRUE)
# 
# # Check results
# dim(xcell.rna749)
# rownames(xcell.rna749)
# xcell.rna749[1:10, 1:5]
# xcell.rna749.t <- as.data.frame(t(xcell.rna749))
# 
# dim(xcell.rna749.t)
# 
# xcell.rna749.t$sample <- rownames(xcell.rna749.t)
# xcell.rna749.t2 <-xcell.rna749.t[,xcell_annotation$CellType]
# colnames(xcell.rna749.t2)<-xcell_annotation$ID
# colnames(xcell.rna749.t2) <-paste0(colnames(xcell.rna749.t2),"|xCell")
# #write.csv(xcell.rna749.t2,"xcell.rna749_enrichment_scores.csv")
# save(xcell.rna749.t2,file = "xcell.rna749_enrichment_scores.RData")
# 
# wolf749 <-as.data.frame(t(get.row.name(read.csv("Y:/ding/latina_BC/signature139/gemextra751.WolfSignatures.meanCtrScl.csv"))))
# colnames(wolf749) <-paste0(colnames(wolf749), "|Wolf68sig")
# CIBERSORTx351_LM22 <-get.row.name(read.csv("Y:/ding/latina_BC/signature139/CIBERSORTx_fpkm351_LM22_Bbatch.csv"))
# colnames(CIBERSORTx351_LM22)<- paste0(colnames(CIBERSORTx351_LM22), "|CIBERSORTxLM22")
# CIBERSORTx400_LM22 <-get.row.name(read.csv("Y:/ding/latina_BC/signature139/CIBERSORTx_fpkm400_LM22_Bbatch.csv"))
# colnames(CIBERSORTx400_LM22)<- paste0(colnames(CIBERSORTx400_LM22), "|CIBERSORTxLM22")
# CIBERSORTx751_LM22 <-rbind(CIBERSORTx400_LM22,CIBERSORTx351_LM22)
# CIBERSORTx351_TR4 <-get.row.name(read.csv("Y:/ding/latina_BC/signature139/CIBERSORTx_fpkm351_TR4.csv"))
# colnames(CIBERSORTx351_TR4)<- paste0(colnames(CIBERSORTx351_TR4), "|CIBERSORTxTR4")
# CIBERSORTx400_TR4 <-get.row.name(read.csv("Y:/ding/latina_BC/signature139/CIBERSORTx_first400_TR4.csv"))
# colnames(CIBERSORTx400_TR4)<- paste0(colnames(CIBERSORTx400_TR4), "|CIBERSORTxTR4")
# CIBERSORTx751_TR4 <-rbind(CIBERSORTx400_TR4,CIBERSORTx351_TR4)
# sig3inspire751 <-merge.all(wolf749,CIBERSORTx751_LM22,CIBERSORTx751_TR4,xcell.rna749.t2)
# sig3dat2 <- rbind(sig3sn,sig3inspire751)

############Processing TCGA data
str.imgene5.tumor.tcga <-structure_df(imgene5.tumor.tcga)

imgene6.tumor.tcga <-imgene5.tumor.tcga%>%
  filter(OS.time !="#N/A" & stage !="IV"& GENDER=="FEMALE"& HISTOLOGICAL_DIAGNOSIS =="Infiltrating Ductal Carcinoma")%>%
  mutate_at(c("OS.time","PFI.time"),as.numeric)%>%mutate(race4=case_when(race=="ASIAN-MIXED"~"ASIAN",race==""~NA,
                                                                         TRUE~race))%>%
  filter(stage !="")
dup6 <-imgene6.tumor.tcga[duplicated(imgene6.tumor.tcga$patient)|duplicated(imgene6.tumor.tcga$patient,fromLast=T),]%>%
  filter(is.na(PAM50_Zhao))
imgene6.tumor.tcga<-imgene6.tumor.tcga%>%filter(!sample %in% dup6$sample)%>%
  filter(!patient %in% c("TCGA_A7_A0DB", "TCGA_A7_A13E", "TCGA_A7_A13G", "TCGA_A7_A26I", "TCGA_BH_A0BS", "TCGA_E2_A14S","TCGA_LD_A7W5"))
str.imgene6.tumor.tcga <-structure_df(imgene6.tumor.tcga)
imgene7.tumor.tcga <-imgene6.tumor.tcga[,c(4466,1:158,1212:4465)]
str.imgene7 <-structure_df(imgene7.tumor.tcga)
imgene.tumor.tcga_unstandardized <-imgene7.tumor.tcga

imgene.tumor.tcga <- imgene7.tumor.tcga %>%
  mutate(across(79:3413, ~ {
    m <- mean(., na.rm = TRUE)
    s <- sd(., na.rm = TRUE)
    if (!is.finite(s) || s == 0) s <- 1
    (. - m) / s
  }))
foo <-data.frame(b=imgene7.tumor.tcga[,"SLAMF7"],
                 s=imgene.tumor.tcga[,"SLAMF7"])
imgene.tumor.tcga$race4 <-factor(imgene.tumor.tcga$race4,levels = c("NHW","HW","ASIAN","AA"))
imgene.tumor.tcga$PAM50_Zhao <-factor(imgene.tumor.tcga$PAM50_Zhao, levels = c("LumA", "Normal","LumB", "Her2", "Basal"))
imgene.tumor.tcga$stage <-factor(imgene.tumor.tcga$stage,levels = c("I","II","III"))
imgene.tumor.tcga <-imgene.tumor.tcga[,-c(104,119)]
imgene.tumor.tcga2race <-imgene.tumor.tcga %>% filter(race4 %in% c("NHW","HW"))%>%droplevels()
str(imgene.tumor.tcga2race$race4)
imgene.tumor.tcga2race$race4<-factor(imgene.tumor.tcga2race$race4,levels = c("HW","NHW"))
str.imgene.tumor.tcga <-structure_df(imgene.tumor.tcga)

imgene.tumor.tcga.assoc <-lapply(79:3411,function(i){
  #i=which(colnames(imgene.tumor.tcga)=="SLAMF7")
  dat <-imgene.tumor.tcga[,c(1,2,10,16:19,25,52,i)]
  dat$quant2 <- as.numeric(cut2(dat[[colnames(imgene.tumor.tcga)[i]]], g=4))
  dat$quant2 <-factor(dat$quant2)
  res.os2 <- summary(coxph(Surv(OS.time, OS) ~ quant2 + AGE + race4 + stage + PAM50_Zhao, data =  dat))
  res.pfi2 <- summary(coxph(Surv(PFI.time, PFI) ~ quant2 + AGE + race4 + stage + PAM50_Zhao, data =  dat))
  res.os <- summary(coxph(Surv(OS.time, OS) ~ eval(as.symbol(colnames(imgene.tumor.tcga)[i])) + AGE + race4 + stage + PAM50_Zhao, data =  imgene.tumor.tcga))
  res.pfi <- summary(coxph(Surv(PFI.time, PFI) ~ eval(as.symbol(colnames(imgene.tumor.tcga)[i])) + AGE + race4 + stage + PAM50_Zhao, data =  imgene.tumor.tcga))
  
  asso.4var <-summary(lm(eval(as.symbol(colnames(imgene.tumor.tcga)[i]))~ AGE + race4 + stage + PAM50_Zhao, data =  imgene.tumor.tcga))
  apo.adj4var <-summary(lm(eval(as.symbol(colnames(imgene.tumor.tcga)[i]))~ apobec3B.del.copy + AGE + race4 + stage + PAM50_Zhao, data =  imgene.tumor.tcga))
  apobec.sig.cor <-cor.test(imgene.tumor.tcga[[colnames(imgene.tumor.tcga)[i]]],imgene.tumor.tcga$apobec3B.del.copy,
                            method = "spearman",exact = F)
  #HW and NHW comprison
  hw.nhw <-wilcox.test(eval(as.symbol(colnames(imgene.tumor.tcga)[i]))~race4,
                       data=imgene.tumor.tcga2race,
                       conf.int = TRUE,    # <-- get HL CI
                       conf.level = 0.95,
                       exact = FALSE,      # large-sample / ties friendly
                       alternative = "two.sided")
  t.hw.nhw<-t.test(eval(as.symbol(colnames(imgene.tumor.tcga)[i]))~race4,data=imgene.tumor.tcga2race)
  var.sig <-colnames(imgene.tumor.tcga)[i]
  race.sum <- imgene.tumor.tcga %>% 
    dplyr::group_by(race4) %>% 
    dplyr::summarise(
      q5 = round(quantile(!!sym(var.sig), probs = 0.05),3),
      q25 = round(quantile(!!sym(var.sig), probs = 0.25),3),
      q75 = round(quantile(!!sym(var.sig), probs = 0.75),3),
      q90 = round(quantile(!!sym(var.sig), probs = 0.90),3),
      max = round(quantile(!!sym(var.sig), probs = 1.0),3),
      median = round(median(!!sym(var.sig)),3),
      mean = round(mean(!!sym(var.sig), na.rm = TRUE),3))
  race.sum <-as.data.frame(race.sum)
  race.sum$sig <-var.sig
  race.sum <- race.sum %>%
    filter(!is.na(race4)) %>%
    mutate(race4 = factor(race4,
       levels = c("AA", "ASIAN", "HW", "NHW"))) %>%
    arrange(race4)
  race.sum2 <-race.sum[1:4,2:8]
  flat.race.sum <-as.data.frame(matrix(as.vector(t(race.sum2)),nrow=1,ncol=28 ))
  colnames(flat.race.sum)<-c(paste("AA",colnames(race.sum)[2:8],sep="_"),
                             paste("ASIAN",colnames(race.sum)[2:8],sep="_"),
                             paste("HW",colnames(race.sum)[2:8],sep="_"),
                             paste("NHW",colnames(race.sum)[2:8],sep="_"))
  flat.race.sum$sig<-colnames(imgene.tumor.tcga)[i]
  res<-data.frame(
    sig=colnames(imgene.tumor.tcga)[i],
    Coef.os2=round(res.os2$coefficients[1,1],3),p.os2=format(res.os2$coefficients[1,5],scientific=T,digits=3),
    Coef.os3=round(res.os2$coefficients[2,1],3),p.os3=format(res.os2$coefficients[2,5],scientific=T,digits=3),
    Coef.os4=round(res.os2$coefficients[3,1],3),p.os4=format(res.os2$coefficients[3,5],scientific=T,digits=3),
    p.pfi2=format(res.pfi2$coefficients[1,5],scientific=T,digits=3),
    Coef.pfi2=round(res.pfi2$coefficients[1,1],3),
    p.pfi3=format(res.pfi2$coefficients[2,5],scientific=T,digits=3),
    Coef.pfi3=round(res.pfi2$coefficients[2,1],3),
    p.pfi4=format(res.pfi2$coefficients[3,5],scientific=T,digits=3),
    Coef.pfi4=round(res.pfi2$coefficients[3,1],3),
    p.os=format(res.os$coefficients[1,5],scientific=T,digits=3),
    se.os.pfi=round(res.os$coefficients[1,3],3),
    Coef.os=round(res.os$coefficients[1,1],3),
    p.pfi=format(res.pfi$coefficients[1,5],scientific=T,digits=3),
    Coef.pfi=round(res.pfi$coefficients[1,1],3),
    se.Coef.pfi=round(res.pfi$coefficients[1,3],3),
    p.age.4var=format(asso.4var$coefficients[2,4],scientific=T,digits=3),
    Coef.age.4var=round(asso.4var$coefficients[2,1],3),
    p.apobec.5var=format(apo.adj4var$coefficients[2,4],scientific=T,digits=3),
    Coef.apobec.5var=round(apo.adj4var$coefficients[2,1],3),
    p.apobec.cor = apobec.sig.cor$p.value,
    rho.apobec.cor=apobec.sig.cor$estimate,
    p.wilcox.HW_NHW =format(hw.nhw$p.value,scientific=T,digits=3),
    hl_est   <- unname(hw.nhw$estimate),      # Hodges-Lehmann difference
    hl_low   <- hw.nhw$conf.int[1],
    hl_high  <- hw.nhw$conf.int[2],
    p.t.Hw_NHW =format(t.hw.nhw$p.value,scientific=T,digits=3),
    mean.hw=round(t.hw.nhw$estimate[[1]],3),
    mean.nhw=round(t.hw.nhw$estimate[[2]],3),
    p.stageII.4var=format(asso.4var$coefficients[6,4],scientific=T,digits=3),
    Coef.stageII.4var=round(asso.4var$coefficients[6,1],3),
    p.stageIII.4var=format(asso.4var$coefficients[7,4],scientific=T,digits=3),
    Coef.stageIII.4var=round(asso.4var$coefficients[7,1],3),
    p.PAM50_Normal.4var=format(asso.4var$coefficients[8,4],scientific=T,digits=3),
    Coef.PAM50_Normal.4var=round(asso.4var$coefficients[8,1],3),
    p.PAM50_LumB.4var=format(asso.4var$coefficients[9,4],scientific=T,digits=3),
    Coef.PAM50_LumB.4var=round(asso.4var$coefficients[9,1],3),
    p.PAM50_Her2.4var=format(asso.4var$coefficients[10,4],scientific=T,digits=3),
    Coef.PAM50_Her2.4var=round(asso.4var$coefficients[10,1],3),
    p.PAM50_Basal.4var=format(asso.4var$coefficients[11,4],scientific=T,digits=3),
    Coef.PAM50_Basal.4var=round(asso.4var$coefficients[11,1],3)
  )
  res2 <-merge(flat.race.sum,res, by="sig")
  return(res2)
})%>%bind_rows()%>%arrange(p.pfi)
colnames(imgene.tumor.tcga.assoc) <-paste0("TCGA_",colnames(imgene.tumor.tcga.assoc))
colnames(imgene.tumor.tcga.assoc)[1]<-"id"
TableS12B <-imgene.tumor.tcga.assoc[,c(1,7:8,14:15,21:22,28:29,30:47,54:60,48:49,61:72)]
TableS12B1 <-merge(TableS12B, gene.cellstate_clean, by.x="id", by.y="gene",all.x=T)
intersect(variable.annotation$Variable2[1:500], TableS12B1$id)
TableS12B2 <-merge(variable.annotation[,5:6], TableS12B1,  by.x="Variable2", by.y="id",all.y=T)
TableS12B3 <-merge(ecotypes[,c(1,4)], TableS12B2,  by.x="ID", by.y="Variable2",all.y=T)
TableS12B4 <-merge(marker46, TableS12B3,  by.x="id", by.y="ID",all.y=T)
##write.csv(TableS12B4,"TableS12B.csv", row.names = F, na="")

##RNASEQ for differential expression in terms of  CTCF somatic mutation.
   latina748<-subset(i1136.inspire.sn6, race=="latina")[,c(1:498)]
   str.latina748 <-structure_df(latina748)
   gene18340<-intersect(row.names(rna760p),expgene$Gene)
   rna398 <-intersect(latina748$Tumor_Sample_Barcode,colnames(rna760p))
   lat398g18340 <- rna760p[gene18340,rna398]
   lat398g18206 <-merge(id.gene[,c(1,5)],lat398g18340, by.x="gene", by.y=0)%>%
     distinct(gene,.keep_all = T)
   
   input.sn.rna <-subset(i1136.inspire.sn6[,1:498], dataset2=="CLBCS" & !is.na(PAM50)  )
   rna312a <-merge(id.gene,rna312p,by=0 )[,c(6,8:319)]%>%
     distinct(gene, .keep_all = T)
   
   lat398n312 <-get.row.name(merge(lat398g18206, rna312a, by="gene"))
   dim(lat398n312);head(lat398n312)[1:3,1:3]
   lat398n312id <-merge(lat398n312, gif, by.x=0, by.y="gene")%>%
     distinct(ENTREZID,.keep_all = T)%>%filter(!is.na(ENTREZID))
   row.names(lat398n312id)<-lat398n312id$ENTREZID
   rna710 <-lat398n312id[,2:712]
   head(rna710)[1:4,1:4];colnames(rna710)
   
   s710<-intersect(colnames(rna710),latina748$x.id.batch)
   latina572er <-latina748%>%
     filter(x.id.batch %in% s710 & ER=="Positive" )%>%droplevels()
   latina572er$stage[is.na(latina572er$stage)]<-'2'
   rna572 <-rna710[,c("Length",latina572er$x.id.batch)]
   head(rna572)[1:4,1:4];colnames(rna572)
   ################ER positive samples only###########
   # # ##normalization of RNA expression values
   y.rna572er <- DGEList(rna572[,-1], 
                         group=factor(latina572er$dataset2),
                         genes=rna572[,1,drop=F])
   y.rna572er$samples
   library(org.Hs.eg.db)
   y.rna572er$genes$Symbol <- mapIds(org.Hs.eg.db, rownames(y.rna572er),
                                      keytype="ENTREZID", column="SYMBOL")
   
   # #Filtering to remove lowly expressed gene, 5/12=0.4,  at least 5 counts per library, here min lib size is around 12 million.  
   keep <- rowSums(cpm(y.rna572er) > 0.4) >= 5
   table(keep)
   y.rna572er <- y.rna572er[keep, , keep.lib.sizes=FALSE]
   # 
   # # Normalization for composition bias by trimmed mean of M values (TMM) 
   y.rna572er <- calcNormFactors(y.rna572er)
   y.rna572er$samples
   design572erp <-model.matrix(~factor(CTCF.somaticMut01) + factor(dataset2) + purity.aff  + dx_age + factor(stage) + Native_American + PAM50, data=latina572er)
   table(latina572er$CTCF.somaticMut01, latina572er$PAM50)
   colnames(design572erp)
   y.rna572erp <- estimateDisp(y.rna572er, design572erp, robust=TRUE)
   fit572erp <- glmQLFit(y.rna572erp, design572erp, robust=TRUE)
   ctcf572erp <- glmQLFTest(fit572erp, coef=2)
   deg.ctcf572erp  <- topTags(ctcf572erp, n=Inf)[[1]]
   sum(deg.ctcf572erp$FDR< 0.05 & abs(deg.ctcf572erp$logFC)>1)#164
   
   tr.ctcf.erp <- glmTreat(fit572erp, coef=2, lfc=log2(1.5))
   go.tr.ctcf.erp <- goana(tr.ctcf.erp, species="Hs")
   deg.tr.ctcf.erp <-topTags(tr.ctcf.erp, n=Inf)[[1]]
   sum(deg.tr.ctcf.erp$FDR< 0.05 & abs(deg.tr.ctcf.erp$logFC)>1)#51
   
   deg.tr.ctcf.erp$FDR[deg.tr.ctcf.erp$Symbol=="LIPI"]<-7.60e-13
  
   #deg.tr.ctcf.erp$significant <- with(deg.tr.ctcf.erp, FDR < fdr_cutoff & abs(logFC) > logFC_cutoff)
   deg.tr.ctcf.erp$significance <- ifelse(deg.tr.ctcf.erp$FDR < 0.05 & deg.tr.ctcf.erp$logFC > 1, "Up-regulated",
                                          ifelse(deg.tr.ctcf.erp$FDR < 0.05 & deg.tr.ctcf.erp$logFC < -1, "Down-regulated", "Not Significant"))
   table(deg.tr.ctcf.erp$significance)
   ####write.csv(deg.tr.ctcf.erp,"deg.tr.ctcf.erp11062026.csv")
   deg.tr.ctcf.erp2 <-subset(deg.tr.ctcf.erp, FDR < 0.05 &abs(logFC) > 1)
   deg.tr.ctcf.erp2$log10 <-log10(deg.tr.ctcf.erp2$FDR)
   deg.tr.ctcf.erp1.5 <-subset(deg.tr.ctcf.erp, FDR < 0.05 &abs(logFC) > 0.585)
   library(org.Mm.eg.db)
   library(GO.db)
   #gif$gene2 <-gif$gene
   deg.tr.ctcf.erp1.5gif <-merge(deg.tr.ctcf.erp1.5, gif, by.x="Symbol", by.y="gene")%>%
     distinct(ENTREZID, .keep_all = T)%>%
     arrange(desc(logFC))
   go.tr.ctcf.erp$GO <-row.names(go.tr.ctcf.erp)
   go.tr.ctcf.erp001 <-subset(go.tr.ctcf.erp, P.Up < 0.001 | P.Down < 0.001)
   ###write.csv(go.tr.ctcf.erp001,"go.tr.ctcf.erp001.csv",na="")
   ##########write.csv(go.tr.ctcf,"go.tr.ctcf.csv",row.names = F)
   go.tr.ctcf.erp05 <-subset(go.tr.ctcf.erp, P.Up < 0.001 |P.Down < 0.001)%>%arrange(P.Up)
   
   go_anno.deg.tr.erp.ctcf1.5 <- AnnotationDbi::select(org.Hs.eg.db,
                                                       keys = deg.tr.ctcf.erp1.5gif$Symbol,
                                                       columns = c("GO", "ONTOLOGY","GENENAME"),
                                                       keytype = "SYMBOL")%>%filter(!is.na(GO))
   go_ids.erp <- go_anno.deg.tr.erp.ctcf1.5$GO
   go_anno.deg.tr.erp.ctcf1.5$term<-Term(GOTERM[go_ids.erp])
   go.term11erp <-subset(go_anno.deg.tr.erp.ctcf1.5,term %in% go.tr.ctcf.erp05$Term)
   
   go.all_go_anno.deg.tr.erp.ctcf1.5 <- AnnotationDbi::select(org.Hs.eg.db,
                                                             keys = deg.tr.ctcf.erp1.5gif$Symbol,
                                                             columns = c("GO", "ONTOLOGY","GENENAME","GOALL","ONTOLOGYALL",  "PATH"),
                                                             keytype = "SYMBOL")%>%filter(!is.na(GO))
   all.go_ids.erp <- go.all_go_anno.deg.tr.erp.ctcf1.5$GOALL
   go.all_go_anno.deg.tr.erp.ctcf1.5$term<-Term(GOTERM[all.go_ids.erp])
   go.all.term11erp <-subset(go.all_go_anno.deg.tr.erp.ctcf1.5,term %in% go.tr.ctcf.erp05$Term)
   go.all.term11up<- go.all.term11erp %>% distinct(SYMBOL,term,.keep_all = T)
   go.all.term11up$gene <-paste0(go.all.term11up$SYMBOL," (",go.all.term11up$GENENAME,")")
   go.all.term11u2p <-go.all.term11up[,c("SYMBOL","gene","term")]%>%
     pivot_wider(names_from = term, values_from = gene)
   go.all.term11u3p <-merge(go.all.term11u2p,deg.tr.ctcf.erp1.5, by.x="SYMBOL", by.y="Symbol")
   go.all.term11u4p <-merge(go.all.term11u3p, gif, by.x="SYMBOL", by.y="gene")
   ###write.csv(go.all.term11u4p, "go.annot.DEGs.gif.tr.ctcf.erp11062026.csv", row.names = F, na="")
   
   mytheme <- theme_bw(base_size = 12) +
     theme(
       panel.grid.major.y = element_line(colour = "grey80", linetype = "dashed"),
       panel.grid.major.x = element_blank(),
       panel.grid.minor   = element_blank(),
       
       axis.text.x = element_text(colour = "black", size = 9.5),
       axis.text.y = element_text(colour = "black", size = 9.5),
       axis.ticks.x = element_line(colour = "black"),
       axis.ticks.y = element_line(colour = "black"),
       
       # legend inside upper-left
       legend.position = c(0.01, 0.98),
       legend.justification = c(0, 1),
       legend.background = element_blank(),
       legend.key = element_blank(),
       legend.title = element_blank(),
       legend.text = element_text(size = 8),
       
       plot.tag = element_text(face = "bold", size = 14),
       plot.tag.position = c(0.015, 0.98),
       #plot.margin = margin(t = 8, r = 3, b = 3, l = 8),
       
       axis.title.x = element_text(margin = margin(t = 2), size = 9.5),
       axis.title.y = element_text(margin = margin(r = 2), size = 9.5),
       plot.margin = margin(t = 3, r = 3, b = 3, l = 3)
     )
   markgene <- deg.tr.ctcf.erp %>%filter(FDR < 0.05 & abs(logFC) >2.5)%>%
     distinct(Symbol,.keep_all = T)
   #immune related gene wwith FC between 1.5 to 2.5
   five <-c("BPIFA1","BMP10","PGC","PGLYRP3","PGLYRP4") 
   top.genes <- c(markgene$Symbol,five)
   top_genes <- deg.tr.ctcf.erp %>%filter(Symbol %in% top.genes )%>%
     distinct(Symbol,.keep_all = T)
   gif2 <-gif%>%distinct(gene,.keep_all = T)
   deg.tr.ctcf.erp.gif <-merge(deg.tr.ctcf.erp, gif2, by.x="Symbol", by.y="gene", all.x=T)
   logFC_cutoff <- 1
   fdr_cutoff <- 0.05
   ######write.csv(deg.tr.ctcf.er.gif, "deg.tr.ctcf.er.gif.csv", row.names = F)
   png("Volcano3.CTCF.deg.adjustIA.ERpos11062026f.png",
       width = 3*333, height = 3.0*333,res = 300,pointsize = 9)
   ggplot(deg.tr.ctcf.erp, aes(x = logFC, y = -log10(FDR),color = significance)) +
     #geom_point(aes(color = significant), alpha = 0.6, size = 1.2)
     geom_point(alpha = 0.6, size = 1.2)+
     coord_cartesian(xlim = c(-5, 5), ylim = c(0, 12))+
     #scale_color_manual(values = c("black", "royalblue")) +
     scale_color_manual(values = c("Up-regulated" = "magenta",
                                   "Down-regulated" = "royalblue",
                                   "Not Significant" = "gray40")) +
     geom_vline(xintercept = c(-logFC_cutoff, logFC_cutoff), linetype = "dashed", color = "darkorange2") +
     geom_hline(yintercept = -log10(fdr_cutoff), linetype = "dashed", color = "darkorange2") +
     geom_text_repel(data = top_genes,
                     aes(label = Symbol),color = "black",
                     size = 2.5, box.padding = 0.3, max.overlaps = 100) +
     labs(
       tag = "C",x = "log2 Fold Change",y = "-log10(FDR)") +
     scale_x_continuous(breaks = seq(floor(min(deg.tr.ctcf.erp$logFC)), 
                      ceiling(max(deg.tr.ctcf.erp$logFC)), by = 1)) +
     mytheme
   dev.off()
   
###test interaction between BRCA/PALB2 and signatures/mutation
germut824 <-i1136.inspire.sn6[,1:498]%>%filter(dataset2=="Inspire")

str.germut824<-structure_df(germut824)
missing1 <- str.germut824%>%filter(Variable %in% c("CE9","HRD_BRCA_PALB2", "dx_age","stage","PAM50","TMB","Native_American"))
germut824$HRD_BRCA_PALB2 <-ifelse(germut824$HRD_BRCA_PALB2=="Yes","Yes","No")
fisher.test(germut824$HRD_BRCA_PALB2,germut824$race)# not significant
fisher.test(germut824$HRD_BRCA_PALB2,germut824$apobec3B.del.copy)# not significant

wilcox.test(CE9 ~ HRD_BRCA_PALB2,data=germut824)#p-value = 8e-06
germut824$PAM50 <-factor(germut824$PAM50, levels = c("LumA","Normal","LumB","Her2","Basal"))
summary(lm(CE9 ~ HRD_BRCA_PALB2,data=germut824))
summary(lm(CE9 ~ HRD_BRCA_PALB2 +dx_age + factor(stage) + PAM50 + TMB + Native_American,data=germut824))
# Coefficients:
#                       Estimate Std. Error t value Pr(>|t|)    
#   (Intercept)        0.104668   0.018558    5.64  2.4e-08 ***
#   HRD_BRCA_PALB2Yes  0.051863   0.012918    4.01  6.6e-05 ***
#   dx_age            -0.000101   0.000287   -0.35  0.72608    
#   factor(stage)2     0.014039   0.006955    2.02  0.04388 *  
#   factor(stage)3     0.013136   0.009323    1.41  0.15925    
#   factor(stage)4    -0.035531   0.011838   -3.00  0.00278 ** 
#   PAM50Her2          0.018952   0.010634    1.78  0.07513 .  
#   PAM50LumA         -0.077546   0.009129   -8.49  < 2e-16 ***
#   PAM50LumB         -0.016889   0.009251   -1.83  0.06829 .  
#   PAM50Normal       -0.053967   0.013876   -3.89  0.00011 ***
#   TMB                0.001390   0.000370    3.76  0.00019 ***
#   Native_American    0.032602   0.012860    2.54  0.01145 *  
summary(lm(CE9 ~ HRD_BRCA_PALB2*PAM50 + dx_age + factor(stage) +TMB + Native_American ,data=germut824))
# Coefficients:
#                                  Estimate   Std.Error  t value Pr(>|t|)    
#   (Intercept)                    0.028938   0.017131    1.69  0.09161 .  
#   HRD_BRCA_PALB2Yes              0.090827   0.032547    2.79  0.00540 ** 
#   PAM50Normal                    0.022295   0.013245    1.68  0.09275 .  
#   PAM50LumB                      0.061762   0.007863    7.85  1.4e-14 ***
#   PAM50Her2                      0.096265   0.009403   10.24  < 2e-16 ***
#   PAM50Basal                     0.082282   0.009452    8.71  < 2e-16 ***
#   dx_age                        -0.000150   0.000288   -0.52  0.60347    
#   factor(stage)2                 0.013837   0.006969    1.99  0.04748 *  
#   factor(stage)3                 0.012564   0.009331    1.35  0.17856    
#   factor(stage)4                -0.036685   0.011859   -3.09  0.00205 ** 
#   TMB                            0.001391   0.000370    3.76  0.00018 ***
#   Native_American                0.033206   0.012878    2.58  0.01012 *  
#   HRD_BRCA_PALB2Yes:PAM50Normal -0.014772   0.052617   -0.28  0.77899    
#   HRD_BRCA_PALB2Yes:PAM50LumB   -0.040442   0.038881   -1.04  0.29862    
#   HRD_BRCA_PALB2Yes:PAM50Her2    0.015882   0.065129    0.24  0.80742    
#   HRD_BRCA_PALB2Yes:PAM50Basal  -0.072353   0.039603   -1.83  0.06811 .

  # Model without interaction
fit2 <- lm(CE9 ~ HRD_BRCA_PALB2 + PAM50 +
    dx_age + factor(stage) +TMB + Native_American,
  data = germut824)

# Model with interaction
fit3 <- lm(CE9 ~ HRD_BRCA_PALB2 * PAM50 +
    dx_age + factor(stage) +TMB + Native_American,
  data = germut824)

# Overall interaction test
anova(fit2, fit3)
# 
#    Res.Df RSS Df  Sum of Sq    F    Pr(>F)
# 1    734 4.55                         
# 2    730 4.52  4    0.0305   1.23    0.3

#HRD_BRCA_PALB2 germline mutation was positively associated with CE9 (estimate = 0.052, P = 6.6 × 10-5) after adjustment for
# age at diagnosis, tumor stage, PAM50 subtype, tumor mutational burden, and Native American ancestry ).
# There was no statistically significant evidence of interaction between HRD_BRCA_PALB2 status 
# and PAM50 subtype (P for interaction = 0.3).
# carrying HRD_BRCA_PALB2 pathogenic germline mutation  is associated with a larger increase in CE9 in LumA tumors than in Basal tumors.

##Supplemental Table 9B, 
### association of BRCA germline mutation and somatic muations in 20 genes
sm01 <-variable.annotation %>%filter(Variable_annotation=="somatic_mutation_01")
sm.loc <-match(sm01$Variable2, colnames(germut824))
brca.mut.f <-lapply(sm.loc,function(i){
  #i=71
  ftest <-fisher.test(germut824$HRD_BRCA_PALB2,germut824[,i])
  freq.mut <- as.data.frame(table(germut824[,i]))%>%arrange(Var1)
  ####race and Native_American varables are correlated,
  #categorizing Native American variable by a cutoff value can get race variable
  #so should not incude both variables
  brca.mut <- summary(glm(eval(as.symbol(colnames(germut824)[i])) ~ factor(HRD_BRCA_PALB2) +  dx_age + factor(stage) + PAM50 + TMB + Native_American,
                           data = germut824, family = "binomial"))
  res <-data.frame(var=colnames(germut824)[i], p.fisher=ftest$p.value,
                   coeff=brca.mut$coefficients[2,1],p.logistic= brca.mut$coefficients[2,4],
                   N_somatic.mut=freq.mut$Freq[2],freq_somatic.mut=round(freq.mut$Freq[2]/824,3),
                   freq.brca=round(45/824,3))
})%>%bind_rows()%>%arrange(p.fisher)
brca.mut.f05 <-subset(brca.mut.f, freq_somatic.mut > 0.05)%>%arrange(p.fisher)
###write.csv(brca.mut.f05,"brca.mut.f05_association_inspire824.csv",row.names = F)
table(germut824$HRD_BRCA_PALB2,germut824$PIK3CA.somaticMut01)
prop.table(table(germut824$HRD_BRCA_PALB2,germut824$PIK3CA.somaticMut01),1)
fisher.test(germut824$HRD_BRCA_PALB2,germut824$PIK3CA.somaticMut01)
#PIK3CA.somaticMut01 and HRD_BRCA_PALB2, adjusting 5 covariates
summary(glm(PIK3CA.somaticMut01 ~ factor(HRD_BRCA_PALB2) + dx_age + factor(stage) + 
              PAM50 + TMB + Native_American,
            data = germut824, family = "binomial"))

##Supplemental Table 9C
#test association between BRCA mutation  and  mutation signature/ Ecotype signatures using INSPIRE samples
colnames(germut824)[1:498]
brca.num.ins <-lapply(c(220:487),function(i){
#i=296
test2g <- wilcox.test(germut824[,i] ~ HRD_BRCA_PALB2, data=germut824)
test2g.t <- t.test(germut824[,i] ~ HRD_BRCA_PALB2, data=germut824)
age.var <-cor.test(germut824[,i], germut824$dx_age,method = "spearman", exact = F)
lm.brca <-summary(lm(eval(as.symbol(colnames(germut824)[i]))~factor(HRD_BRCA_PALB2) + dx_age + factor(stage)
          + factor(PAM50) + factor(race) + TMB + Native_American,data=germut824))
   lm.sbs3all <-summary(lm(eval(as.symbol(colnames(germut824)[i])) ~ SBS3_v2.0_sp + dx_age +factor(stage)
                       + factor(PAM50) + factor(race) +TMB + Native_American,data=germut824))
   lm.sbs3n1 <-summary(lm(eval(as.symbol(colnames(germut824)[i])) ~ SBS3_v2.0_sp ,data=germut824))
   lm.sbs3n2 <-summary(lm(eval(as.symbol(colnames(germut824)[i])) ~ SBS3_v2.0_sp + factor(race) + Native_American,data=germut824))
   lm.ce9all <-summary(lm(eval(as.symbol(colnames(germut824)[i])) ~ CE9 + dx_age +factor(stage)
                           + factor(PAM50) + factor(race) +TMB + Native_American,data=germut824))
   lm.ce9n1 <-summary(lm(eval(as.symbol(colnames(germut824)[i])) ~ CE9 ,data=germut824))
   lm.ce9n2 <-summary(lm(eval(as.symbol(colnames(germut824)[i])) ~ CE9 + factor(race) + Native_American,data=germut824))
   
  isumm <-germut824%>% dplyr::group_by(HRD_BRCA_PALB2)%>%
     dplyr::summarize(mean=round(mean(!!sym(colnames(germut824)[i]),na.rm = TRUE ),4),
                      median=round(median(!!sym(colnames(germut824)[i]), na.rm = TRUE),4))%>%
     arrange(HRD_BRCA_PALB2)
   ires <- data.frame(var=colnames(germut824)[i], p.wilcox=test2g$p.value,
                      mean_brca_yes = isumm$mean[2],mean_brca_no = isumm$mean[1],
                      median_brca_no=isumm$median[1],median_brca_yes=isumm$median[2],
                      p_brca=lm.brca$coefficients[2,4],coef.brca=lm.brca$coefficients[2,1],
                      p_age=lm.brca$coefficients[3,4],coef.age=lm.brca$coefficients[3,1],
                      p_stage2=lm.brca$coefficients[4,4],coef.stage2=lm.brca$coefficients[4,1],
                      p_stage3=lm.brca$coefficients[5,4],coef.stage3=lm.brca$coefficients[5,1],
                      p_stage4=lm.brca$coefficients[6,4],coef.stage4=lm.brca$coefficients[6,1],
                 p_pam50Normal=lm.brca$coefficients[7,4],coef.pam50Normal=lm.brca$coefficients[7,1],
                        p_Her2=lm.brca$coefficients[8,4],  coef.Her2=lm.brca$coefficients[8,1],
                        p_LumB=lm.brca$coefficients[9,4],  coef.LumB=lm.brca$coefficients[9,1],
                       p_Basal=lm.brca$coefficients[10,4],coef.Basal=lm.brca$coefficients[10,1],
                 p_race.latina=lm.brca$coefficients[11,4],coef.race.latina=lm.brca$coefficients[11,1],
                         p_tmb=lm.brca$coefficients[12,4],  coef.tmb=lm.brca$coefficients[12,1],
                 p_IA=lm.brca$coefficients[13,4],  coef.IA=lm.brca$coefficients[13,1],
                      Yes_HRD_BRCA_PALB2=45, No_HRD_BRCA_PALB2=779,
                 p.sbs3 =lm.sbs3n1$coefficients[2,4],beta.sbs3=lm.sbs3n1$coefficients[2,1],
                 p.sbs3adj =lm.sbs3all$coefficients[2,4],beta.sbs3adj=lm.sbs3all$coefficients[2,1],
                 p.CE9 =lm.ce9n1$coefficients[2,4],beta.CE9=lm.ce9n1$coefficients[2,1],
                 p.CE9adj =lm.ce9all$coefficients[2,4],beta.CE9adj=lm.ce9all$coefficients[2,1])
 })%>%bind_rows()%>%arrange(p.wilcox)
brca.num.ins <-merge(variable.annotation[,5:6],brca.num.ins,  by.y="var", by.x ="Variable2", all.y=T)
brca.num.ins$fdr.p.Wilcoxon <-p.adjust(brca.num.ins$p.wilcox, method = "BH")
brca.num.ins <-merge(brca.num.ins, marker46, by.x="Variable2", by.y="id",  all.x=T)
brca.num.ins <-merge(brca.num.ins, ecotypes[,c(1,4)], by.x="Variable2", by.y="ID",  all.x=T)
TableS9C <-brca.num.ins[,c(1,2,46,45,3,42,8:33,4:7,43:44)]%>%arrange(p_brca)
#write.csv(TableS9C, "TableS9C.csv", row.names = F)

#### Association of PIK3CA with Apobec in INSPIRE samples 
summary(glm(PIK3CA.somaticMut01 ~ apobec3B.del.copy + dx_age + factor(stage) + PAM50 + TMB + Native_American +race, 
            data = germut824, family = binomial))

####APOBEC deletion associatioin with mutation and signatures using 748 Latina
#a combination of H/L  from INSPIRE and CLBCS
inspire.sn.rna748 <- subset(i1136.inspire.sn6,race=="latina")[,1:498]%>%droplevels()
colnames(inspire.sn.rna748)
sm.loc2 <-match(sm01$Variable2, colnames(inspire.sn.rna748))
chisq.test.f <-lapply(sm.loc2,function(i){
  #i=9
  ftest <-fisher.test(inspire.sn.rna748[["apobec3B.del.copy"]],
                      inspire.sn.rna748[[colnames(inspire.sn.rna748)[i]]],
                      simulate.p.value = TRUE, B = 10000)
  ftrend <-rstatix::prop_trend_test(table(inspire.sn.rna748[[colnames(inspire.sn.rna748)[i]]],
                                          inspire.sn.rna748[["apobec3B.del.copy"]]))
  
  res <-data.frame(var=colnames(inspire.sn.rna748)[i], p_012=ftest$p.value,
                   test ="Fisher_test_for_p_012",
                   p.Cochran_Armitage_trend.test = ftrend$p,statistic_trend=ftrend$statistic,
                   N_homozygous_deletion=sum(inspire.sn.rna748$apobec3B.del.copy==0, na.rm = T),
                   N_heterozgyous_deletion=sum(inspire.sn.rna748$apobec3B.del.copy==1, na.rm = T),
                   N_no_deletion=sum(inspire.sn.rna748$apobec3B.del.copy==2, na.rm = T))
})%>%bind_rows()%>%arrange(p_012)
chisq.test.f$fdr.p012.fisher <-p.adjust(chisq.test.f$p_012, method = "BH")
#only PIK3CA with significance

#Supplmental Table 10D: Association of  Apobec3B deletion with somatic mutation in cancer driver genes using 748 H/L from a combination of INSPIRE and CLBCS data											
fisher.apobec.mut <-lapply(sm.loc2,function(i){
  #i=23
  ftest <-fisher.test(inspire.sn.rna748[,16],inspire.sn.rna748[,i],,simulate.p.value=TRUE)
  ftrend <-rstatix::prop_trend_test(table(inspire.sn.rna748[,i],inspire.sn.rna748[,16]))
  
  res <-data.frame(var=colnames(inspire.sn.rna748)[i], p_012=ftest$p.value,
                   test ="Fisher_test_for_p_012",
                   p.Cochran_Armitage_trend.test = ftrend$p,statistic_trend=ftrend$statistic,
                   N_homozygous_deletion=sum(inspire.sn.rna748$apobec3B.del.copy==0, na.rm = T),
                   N_heterozgyous_deletion=sum(inspire.sn.rna748$apobec3B.del.copy==1, na.rm = T),
                   N_no_deletion=sum(inspire.sn.rna748$apobec3B.del.copy==2, na.rm = T))
})%>%bind_rows()%>%arrange(p_012)
fisher.apobec.mut$fdr.p012.trend <-p.adjust(fisher.apobec.mut$p.Cochran_Armitage_trend.test, method = "BH")
#only PIK3CA with significance
####write.csv(fisher.apobec.mut,"fisher.apobec.mut.csv")

rstatix::prop_trend_test(table(inspire.sn.rna748$PIK3CA.somaticMut01,inspire.sn.rna748$apobec3B.del.copy))
# n    statistic       p  p.signif     df method               
# 745      10.3   0.00135  **           1 Chi-square trend test
table(inspire.sn.rna748$PIK3CA.somaticMut01)#273 mutation in PIK3CA
table(inspire.sn.rna748$PIK3CA.somaticMut01, inspire.sn.rna748$apobec3B.del.copy)

table(inspire.sn.rna748$PIK3CA.somaticMut01, inspire.sn.rna748$apobec3B.del.copy)
#    0   1   2
# 0 282 161  30
# 1 135 104  33

prop.table(table(inspire.sn.rna748$PIK3CA.somaticMut01,
                 inspire.sn.rna748$apobec3B.del.copy),1)
#     0      1      2
# 0 0.5962 0.3404 0.0634
# 1 0.4963 0.3824 0.1213
table(inspire.sn.rna748$apobec3B.del.copy)
prop.table(table(inspire.sn.rna748$apobec3B.del.copy))
#      0             1             2 
#   417(0.5597)  265(0.3557)  63(0.0846)

##Supplmental Table 10D:  Association of Germline APOBEC3A/B deletion 
#(primary explanatory variable) with somatic muations in  PIK3CA 
#(Yes 1 versus No 0, outcome variable) using multivariate logistic regression model
#adjusting diagnosed age, stage, PAM50 subtype and tumor mutation burden (TMB), 
#indigenous American ancestry and dataset cohort											
summary(glm(PIK3CA.somaticMut01 ~ apobec3B.del.copy + dx_age +
              factor(stage) + PAM50 + TMB + Native_American + dataset2, 
            data = inspire.sn.rna748, family = binomial))
# Coefficients:
#                    Estimate Std.Error z value Pr(>|z|)    
# (Intercept)        -1.9595     0.6292   -3.11  0.00184 ** 
# apobec3B.del.copy   0.4339     0.1287    3.37  0.00075 ***
# dx_age              0.0214     0.0083    2.58  0.00976 ** 
# factor(stage)2     -0.1858     0.1921   -0.97  0.33359    
# factor(stage)3      0.2640     0.2449    1.08  0.28117    
# factor(stage)4      0.0386     0.3670    0.11  0.91619    
# PAM50Basal         -1.3757     0.5043   -2.73  0.00637 ** 
# PAM50Her2           0.1903     0.4369    0.44  0.66313    
# PAM50LumA           1.0252     0.3943    2.60  0.00933 ** 
# PAM50LumB           0.3904     0.4034    0.97  0.33316    
# PAM50Normal        -0.3674     0.5499   -0.67  0.50400    
# TMB                 0.0212     0.0263    0.80  0.42131    
# Native_American    -0.6606     0.4789   -1.38  0.16777    
# dataset2Inspire    -0.0674     0.1723   -0.39  0.69578  

fisher.test(inspire.sn.rna748$PIK3CA.somaticMut01,inspire.sn.rna748$apobec3B.del.copy) # 0.005
rstatix::prop_trend_test(table(inspire.sn.rna748$PIK3CA.somaticMut01,inspire.sn.rna748$apobec3B.del.copy))
      # n   statistic        p   p.signif      df  method               
      # 745      10.3   0.00135  **            1   Chi-square trend test

summary(lm(CE10 ~ apobec3B.del.copy + dx_age +
              factor(stage) + PAM50 + TMB + Native_American + dataset2, 
            data = inspire.sn.rna748))
# Coefficients:
#                    Estimate  Std.Error  t value  Pr(>|t|)    
# (Intercept)        0.033228   0.021717    1.53   0.1245    
# apobec3B.del.copy  0.013852   0.005636    2.46   0.0142 *  
# dx_age             0.000434   0.000353    1.23   0.2198    
# factor(stage)2    -0.013324   0.008499   -1.57   0.1174    
# factor(stage)3    -0.009600   0.010649   -0.90   0.3676    
# factor(stage)4    -0.043438   0.016384   -2.65   0.0082 ** 
# PAM50Normal        0.049606   0.016704    2.97   0.0031 ** 
# PAM50LumB          0.008215   0.008953    0.92   0.3592    
# PAM50Her2          0.047345   0.011738    4.03 0.000061 ***
# PAM50Basal         0.006025   0.011206    0.54   0.5910    
# TMB               -0.000660   0.001124   -0.59   0.5581    
# Native_American    0.057591   0.021095    2.73   0.0065 ** 
# dataset2Inspire    0.005333   0.007306    0.73   0.4656    

###association of CTCF and APOBEC, not significant
ctcf.mut <- subset(inspire.sn.rna748,CTCF.somaticMut01=='1')
table(ctcf.mut$apobec3B.del.copy,ctcf.mut$CTCF.somaticMut01)
x <- c(12, 6, 4)         # APOBEC related mutation in CTCF
n <- c(417, 265, 63)     # total H/L tumors per copy number group
scores <- c(0, 1, 2)
prop.trend.test(x = x, n = n, score = scores)
#X-squared = 0.7, df = 1, p-value = 0.4

####effect of APOBEC deletion and PI3KCA mutation
pi3kca.mut <- subset(inspire.sn.rna748,PIK3CA.somaticMut01=='1')
pi3kca.mut$mut.type <-sapply(1:nrow(pi3kca.mut), function(i) strsplit(pi3kca.mut$PIK3CA_somaticMut[i],split="\\|")[[1]][5])
pi3kca.mut$mut.type2 <- sapply(
  strsplit(pi3kca.mut$mut.type, ":"),
  function(x) if (length(x) >= 5) x[5] else NA_character_
)
##calling pattern is different between INSPIRE and CLBCS, so need to combine
pi3kca.mut$mut.type2 <-ifelse(is.na(pi3kca.mut$mut.type2), pi3kca.mut$mut.type, pi3kca.mut$mut.type2)
table(pi3kca.mut$mut.type2)

apobec_sites <- c("p.E365K", "p.E453K","p.E542K", "p.E545K", "p.E726K")
pi3kca.mut$is.APOBEC <- pi3kca.mut$mut.type2 %in% apobec_sites 
pi3kca.mut$all.mutation <- ifelse(pi3kca.mut$PIK3CA.somaticMut01==1,"TRUE","FALSE")

table(inspire.sn.rna748$apobec3B.del.copy)
table(pi3kca.mut$apobec3B.del.copy, pi3kca.mut$is.APOBEC)
table(pi3kca.mut$apobec3B.del.copy, pi3kca.mut$all.mutation)
prop.table(table(pi3kca.mut$apobec3B.del.copy, pi3kca.mut$all.mutation))

x <- c(135, 104, 33)         # any type of mutation or all PIK3CA mutation 
n <- c(417, 265, 63)       # total H/L tumors per copy number group
scores <- c(0, 1, 2)
prop.trend.test(x = x, n = n, score = scores)
#X-squared = 10, df = 1, p-value = 0.001

x <- c(37, 38, 18)         # 5 APOBEC related mutation
n <- c(417, 265, 63)       # total H/L tumors per copy number group
scores <- c(0, 1, 2)
prop.trend.test(x = x, n = n, score = scores)
#X-squared = 19, df = 1, p-value = 2e-05

pi3kca.E542K <- pi3kca.mut %>% filter(mut.type2 =="p.E542K")
table(pi3kca.E542K$apobec3B.del.copy)
x <- c(17, 15, 5)         # E542K mutation 
n <- c(417, 265, 63)       # total H/L tumors per copy number group
scores <- c(0, 1, 2)
prop.trend.test(x = x, n = n, score = scores)
#X-squared = 2, df = 1, p-value = 0.1

pi3kca.E545K <- pi3kca.mut %>% filter(mut.type2 =="p.E545K")
table(pi3kca.E545K$apobec3B.del.copy)
x <- c(19, 21, 12)         # E545K mutation 
n <- c(417, 265, 63)       # total H/L tumors per copy number group
scores <- c(0, 1, 2)
prop.trend.test(x = x, n = n, score = scores)
#X-squared = 14, df = 1, p-value = 0.00008

table(pi3kca.mut$mut.type2)
pi3kca.H1047 <- pi3kca.mut %>% filter(mut.type2 %in% c("p.H1047Y","p.H1047L","p.H1047Q","p.H1047R"))
table(pi3kca.H1047$apobec3B.del.copy)
x <- c(67, 41, 13)         # H1047 mutation 
n <- c(417, 265, 63)       # total H/L tumors per copy number group
scores <- c(0, 1, 2)
prop.trend.test(x = x, n = n, score = scores)
#X-squared = 0.3, df = 1, p-value = 0.6

###to make plot figure for four lines of trend for apobec sites
library(dplyr)
library(ggplot2)
# 1) Function: build DF for one mutation (no p-values needed now)
make_trend_df <- function(x, n, scores = c(0,1,2), mutation_name) {
  df <- data.frame(
    Copy  = scores,
    Mut   = x,
    Total = n
  ) %>%
    mutate(
      Prop     = Mut / Total,
      Mutation = mutation_name
    )
  # logistic fit for smooth line
  fit <- glm(cbind(Mut, Total - Mut) ~ Copy,
             data = df, family = binomial)
  df$Fit <- predict(fit, type = "response")
  df
}

# 2) Build all trends
n      <- c(417, 265, 63)
scores <- c(0, 1, 2)

df_all <- bind_rows(
  make_trend_df(c(17, 16,  5), n, scores, "E542K"),
  make_trend_df(c(20, 21, 12), n, scores, "E545K"),
  make_trend_df(c(68, 41, 13), n, scores, "H1047R/L/Q/Y"),
  make_trend_df(c(37, 38, 18), n, scores, "5 APOBEC mutations")
)
df_all$Prop <-round(df_all$Prop,2)
df_all$Prop[df_all$Copy==1&df_all$Mutation=="H1047R/L/Q/Y"]<-0.155
# 3) Colors
my_cols <- c(
  "E542K"              = "forestgreen",
  "E545K"              = "brown4",
  "H1047R/L/Q/Y"       = "#006ddb",
  "5 APOBEC mutations" = "magenta"
)

# 4) Plot (no p-value labels)

line4nop <- ggplot(df_all, aes(x = Copy, color = Mutation)) +
  geom_point(aes(y = Prop), size = 3) +
  geom_line(aes(y = Fit), linewidth = 1) +
  scale_color_manual(
    name = "PIK3CA mutation",
    values = my_cols
  ) +
  scale_x_continuous(breaks = c(0,1,2)) +
  #scale_y_continuous(labels = scales::percent_format()) +
  labs(
    #title = "Cochran-Armitage Trend Lines for PIK3CA Mutations",
    x = "Copy of APOBEC3A/B deletion",
    y = "Frequency of somatic mutation"
  ) +
  theme_bw(base_size = 13) + mytheme0 +
  theme(
    legend.position = c(0.3, 0.75),   # <-- inside plot, top-right-ish
    #legend.background = element_rect(fill = "white", color = "black"),
    legend.title = element_text(size = 8),
    legend.text  = element_text(size = 8)
  ) +
  coord_cartesian(xlim = c(0, 2))      # <-- narrower x-axis
line4nop2 <- line4nop + theme(plot.margin = margin(t = 3, r = 1, b = 3, l = 3))
png("PIK3CA_4lines_trend_narrow1109.png", width = 3*300, height = 3.2*300,
    res = 300, pointsize = 9)
plot(line4nop2)
dev.off()

pi3kca.mut$AApos <- as.integer(gsub("p\\.([A-Z])([0-9]+)([A-Z])", "\\2", pi3kca.mut$mut.type2))
table(pi3kca.mut$is.APOBEC)
apobec_sites <- c("p.E365K", "p.E453K","p.E542K", "p.E545K", "p.E726K")
apobec_hotspots <- c("p.E542K","p.E545K","p.E545Q","p.E453K","p.E365K","p.E726K")
pi3kca.mut$is.apobec.hotspot <- pi3kca.mut$mut.type2 %in% apobec_hotspots

####Supplemental Table 10C
inspire.sn.rna748$PAM50 <-factor(inspire.sn.rna748$PAM50, levels = c("LumA","Normal","LumB","Her2","Basal"))
inspire.sn.rna748$stage <-factor(inspire.sn.rna748$stage)
inspire.sn.rna748$dataset2 <-factor(inspire.sn.rna748$dataset2)
inspire.sn.rna748$apobec3B.del.copy <-as.numeric(inspire.sn.rna748$apobec3B.del.copy)
colnames(inspire.sn.rna748)[1:498]
group.test.748 <-lapply(c(14:21,220:487),function(i){
  #i=30
test3g <-kruskal.test(inspire.sn.rna748[[colnames(inspire.sn.rna748)[i]]] ~ apobec3B.del.copy,data=inspire.sn.rna748)
  spearman <-cor.test(inspire.sn.rna748[[colnames(inspire.sn.rna748)[i]]],
                      inspire.sn.rna748[["apobec3B.del.copy"]], method = "spearman", exact = F)
  outcome <- colnames(inspire.sn.rna748)[i]
  covariates <- c("apobec3B.del.copy","TMB","dx_age","Native_American","stage","PAM50","dataset2")
  # Remove outcome from predictors
  covariates <- setdiff(covariates, outcome)
  formula <- reformulate(covariates,response = outcome)
  apo.5var <-summary(lm(formula,data = inspire.sn.rna748))
  isumm <-inspire.sn.rna748%>% dplyr::group_by(apobec3B.del.copy)%>%
    dplyr::summarize(mean=round(mean(!!sym(colnames(inspire.sn.rna748)[i]),na.rm = TRUE ),4),
                     median=round(median(!!sym(colnames(inspire.sn.rna748)[i]), na.rm = TRUE),4))%>%
    arrange(apobec3B.del.copy)
  ires <- data.frame(var=colnames(inspire.sn.rna748)[i], p_012=test3g$p.value,
                     mean_apobec3B_0 = isumm$mean[1],mean_apobec3B_1 = isumm$mean[2],mean_apobec3B_2 = isumm$mean[3],
                     median_apobec3B_0=isumm$median[1],median_apobec3B_1=isumm$median[2],
                     median_apobec3B_2=isumm$median[3],
                     p.spearman.correlation=spearman$p.value,rho.spearman=spearman$estimate,
                     estimate.Sig.apobec.5var = apo.5var$coefficients[2,1],
                     std.Sig.apobec.5var = apo.5var$coefficients[2,2],
                     p.Sig.apobec.5var = apo.5var$coefficients[2,4])
})%>%bind_rows()%>%arrange(p_012)

group.test.748 <-merge(variable.annotation,group.test.748,by.x="Variable2", by.y="var", all.y=T)
group.test.748 <-merge(marker46, by.x="id",group.test.748, by.y="Variable2", all.y=T)
group.test.748 <-merge(ecotypes,group.test.748,  by.x="ID",by.y="id",all.y=T)
table(group.test.748$Variable_annotation)
group.test.748 <- group.test.748 %>%
  mutate(
    test_family = case_when(
      Variable_annotation=="ancestry"~"Genetic_Ancestry", 
      Variable_annotation == "ecotype_value" ~
        "Ecotype",
      
      Variable_annotation == "ecotype_cell_state_value" ~
        "EcoTyper_cell_state",
      
      Variable_annotation == "Wolf_68_signature" ~
        "Wolf_Expression_Signature",
      
      Variable_annotation == "CIBERSORTx_cell_type_abundance" ~
        "CIBERSORTx",
      
      Variable_annotation == "xCell_cell_type_enrichment_score" ~
        "xCell",
      
      Variable_annotation == "TME-related_gene" ~
        "TME-related_gene",
      
      Variable_annotation == "transposable_element" ~
        "Transposable_element",
      
      TRUE ~ NA_character_
    )
  ) %>%
  group_by(test_family) %>%
  mutate(
FDR.spearman.test = p.adjust(p.spearman.correlation,method = "BH"),
FDR.apobec.adj = p.adjust(p.Sig.apobec.5var,method = "BH")
  ) %>%
  ungroup()
tableS10C <-group.test.748[,c(1,25,12,4,20,21,26,22:24,27,14:19)]%>%
  arrange(FDR.spearman.test)
colnames(group.test.748)
#write.csv(tableS10C,"Y:/ding/latina_BC/paper/paperwriting/Supplemental_Table10C.csv", row.names = F, na="")

summary(lm(CE10 ~ apobec3B.del.copy + Native_American,data=inspire.sn.rna748))
  # (Intercept)        0.05703    0.00886    6.44  2.2e-10 ***
  # apobec3B.del.copy  0.01589    0.00566    2.81   0.0052 ** 
  # Native_American    0.05818    0.02130    2.73   0.0064 ** 

summary(lm(CE10 ~ apobec3B.del.copy + Native_American + dx_age + factor(stage) + PAM50 + TMB + dataset2, data=inspire.sn.rna748))
# Coefficients:
#                    Estimate   Std.Error t value Pr(>|t|)    
# (Intercept)        0.024709   0.023652    1.04   0.2965    
# apobec3B.del.copy  0.013852   0.005636    2.46   0.0142 *  
# Native_American    0.057591   0.021095    2.73   0.0065 ** 
# dx_age             0.000434   0.000353    1.23   0.2198    
# factor(stage)2    -0.013324   0.008499   -1.57   0.1174    
# factor(stage)3    -0.009600   0.010649   -0.90   0.3676    
# factor(stage)4    -0.043438   0.016384   -2.65   0.0082 ** 
# PAM50Normal        0.049606   0.016704    2.97   0.0031 ** 
# PAM50LumB          0.008215   0.008953    0.92   0.3592    
# PAM50Her2          0.047345   0.011738    4.03 0.000061 ***
# PAM50Basal         0.006025   0.011206    0.54   0.5910    
# TMB               -0.000660   0.001124   -0.59   0.5581    
# dataset2CLBCS     -0.005333   0.007306   -0.73   0.4656 

# Model without interaction
fit2 <- lm(
  CE10 ~ apobec3B.del.copy +Native_American + dx_age +factor(stage) + PAM50 +TMB + dataset2,
  data = inspire.sn.rna748)

# Model with interaction
fit3 <- lm(
  CE10 ~ apobec3B.del.copy * PAM50 +Native_American + dx_age +factor(stage) +
    TMB + dataset2,data = inspire.sn.rna748)

# test whether interaction is significant
anova(fit2, fit3)
#    Res.Df  RSS   Df Sum of Sq    F   Pr(>F)  
# 1    684   5.94                           
# 2    680   5.86  4     0.079   2.29  0.058 .

summary(fit3)
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)   
# (Intercept)                    0.029670   0.022203    1.34   0.1819   
# apobec3B.del.copy              0.009500   0.009076    1.05   0.2956 # p 0.2956 tests the APOBEC3B association specifically within LumA tumors since LumA is reference.  
# PAM50Normal                    0.062191   0.022859    2.72   0.0067 **
# PAM50LumB                      0.004627   0.011311    0.41   0.6826   
# PAM50Her2                      0.021740   0.016017    1.36   0.1751   
# PAM50Basal                     0.014089   0.013878    1.02   0.3104   
# Native_American                0.059944   0.021060    2.85   0.0046 **
# dx_age                         0.000529   0.000355    1.49   0.1368   
# factor(stage)2                -0.013613   0.008481   -1.61   0.1090   
# factor(stage)3                -0.009657   0.010618   -0.91   0.3634   
# factor(stage)4                -0.038094   0.016463   -2.31   0.0210 * 
# TMB                           -0.000816   0.001125   -0.73   0.4683   
# dataset2Inspire                0.005843   0.007282    0.80   0.4226   
# apobec3B.del.copy:PAM50Normal -0.024244   0.029563   -0.82   0.4124   
# apobec3B.del.copy:PAM50LumB    0.007049   0.013343    0.53   0.5975   
# apobec3B.del.copy:PAM50Her2    0.038672   0.017021    2.27   0.0234 * 
# apobec3B.del.copy:PAM50Basal  -0.018000   0.017214   -1.05   0.2961   

###p 0.2956 for apobec3B.del.copy variable in the interaction model
#tests the APOBEC3B association specifically within LumA tumors since LumA is reference.  
#Finding 1: HER2-enriched tumors have a higher prevalence of CE10, based on your descriptive analysis.
#Finding 2: APOBEC3B deletion copy number is positively associated with CE10 after adjusting for PAM50 and other covariates (?? = 0.01385, P = 0.0142).
#Finding 3: Exploratory interaction analysis suggests that the APOBEC3B deletion-CE10 association may be stronger in HER2-enriched tumors, 
#although the overall interaction is not statistically significant (P = 0.058).

library(car)
fit <- lm(
  CE10 ~ apobec3B.del.copy +Native_American +dx_age +factor(stage) +PAM50 +
    TMB +dataset2,data = inspire.sn.rna748)

car::vif(fit)

###MEta analysis
# Separate datasets
dat.INSPIRE <- subset(inspire.sn.rna748,
                      dataset2 == "Inspire")%>%droplevels()
dat.CLBCS <- subset(inspire.sn.rna748,
                    dataset2 == "CLBCS")%>%droplevels()

# Check sample sizes
nrow(dat.INSPIRE);nrow(dat.CLBCS)

# INSPIRE regression
lm.INSPIRE <- lm(CE10 ~ apobec3B.del.copy + Native_American +
    dx_age + factor(stage) + PAM50 + TMB,data = dat.INSPIRE)
summary(lm.INSPIRE)

# CLBCS regression
lm.CLBCS <- lm(CE10 ~ apobec3B.del.copy + Native_American +
    dx_age + factor(stage) + PAM50 + TMB,data = dat.CLBCS)
summary(lm.CLBCS)

# Function to extract regression results
extract.beta <- function(model, cohort) {
  coef.table <- summary(model)$coefficients
  variable <- "apobec3B.del.copy"
  beta <- coef.table[variable, "Estimate"]
  se <- coef.table[variable, "Std. Error"]
  p <- coef.table[variable, "Pr(>|t|)"]
  ci <- confint(model)[variable, ]
  
  data.frame(Cohort = cohort,N = nobs(model),
    beta = beta,SE = se,lowerCI = ci[1],
    upperCI = ci[2],P = p)
}

# Extract results
result.INSPIRE <- extract.beta(lm.INSPIRE, "INSPIRE")
result.CLBCS <- extract.beta(lm.CLBCS, "CLBCS")

# Combine
meta.input <- rbind(result.INSPIRE, result.CLBCS)
print(meta.input)

# # Install if necessary
# if (!requireNamespace("metafor", quietly = TRUE)) {
#   install.packages("metafor")
# }
library(metafor)
#----------------------------------
# Fixed-effect meta-analysis
#----------------------------------
meta.FE <- metafor::rma(yi = beta,
  sei = SE,data = meta.input,method = "FE")
summary(meta.FE)

#----------------------------------
# Random-effects meta-analysis
#----------------------------------
meta.RE <- metafor::rma( yi = beta,
  sei = SE,data = meta.input,method = "REML")
summary(meta.RE)

# To account for potential differences between the INSPIRE and CLBCS cohorts, we included cohort membership
# as a covariate in the combined multivariable regression analysis. The positive association between 
# APOBEC3B deletion copy number and CE10 remained statistically significant after adjustment for cohort,
# Native American genetic ancestry, age at diagnosis, tumor stage, PAM50 subtype, and 
# tumor mutational burden (beta = 0.0139, P = 0.0142). In cohort-specific sensitivity analyses,
# the association was positive in both INSPIRE (beta = 0.0140, P = 0.0852) and CLBCS 
# (beta = 0.0114, P = 0.1518). An inverse-variance-weighted fixed-effect meta-analysis confirmed 
# a significant pooled association (beta = 0.0124, 95% CI: 0.0015-0.0237, P = 0.0255), 
# with no detectable between-cohort heterogeneity (I² = 0%, P = 0.820).

#Figure 3   dominant CE versuse stage, PAM50, HER2 and APOBEC3A/B deletion
library(dplyr)
library(tidyr)
library(ggplot2)
mytheme22 <- theme(strip.background =element_rect(fill="white"),
                   strip.text.x = element_text(size = 6, colour = "brown"),
                   plot.title=element_text(
                     #face="bold",
                     size=11, color="black"),
                   axis.title=element_text(
                     #face="bold",
                     size=9, color="black"),
                   axis.text=element_text( size=7,
                                           color="black"),
                   panel.background=element_rect(fill="white",
                                                 color="black"),
                   panel.grid.major.y=element_line(color="grey",
                                                   linetype=1),
                   panel.grid.minor.y=element_line(color="grey",
                                                   linetype=2),
                   panel.grid.minor.x=element_blank(),
                   #legend.position=c(0.02, 0.98),
                   # legend.justification = c("left", "top"),
                   # legend.position="bottom",
                   # legend.direction = "horizontal",
                   # legend.key.size = unit(0.2, "cm"),
                   # legend.key=element_blank(),
                   # legend.title = element_blank(),
                   # legend.text = element_text(size=12),
                   #legend.spacing.x = unit(0.1, "cm")
)

lat703 <-subset(i1136.inspire.sn6, race=="latina")%>%filter(!is.na(CE9))
lat703 <-lat703 %>% mutate(STAGE=case_when(stage=="1" ~ "I (n=232)",
                                           stage=="2" ~ "II (n=297)",
                                           stage=="3" ~ "III (n=131)",
                                           stage=="4" ~ "IV (n=40)"),
                           PAM50n=case_when(PAM50=="Basal"~"Basal   \n  (n=111)",
                                            PAM50=="Her2"~"Her2   \n  (n=92)",
                                            PAM50=="LumA"~"LumA   \n  (n=264)",
                                            PAM50=="LumB"~"LumB   \n  (n=200)",
                                            PAM50=="Normal"~"Normal  \n (n=36)"),
                           HER2n=case_when(HER2=="Equivocal"~"Equivocal\n  (n=6)",
                                           HER2=="Negative"~"Negative\n  (n=558)",
                                           HER2=="Positive"~"Positive\n  (n=129)"))
table(lat703$HER2,lat703$HER2n)
CE_cols <- paste0("CE", 1:10)

#generate dominant CE column
lat703 <- lat703 %>%rowwise() %>%
  mutate(
    CE_value = if (all(is.na(c_across(all_of(CE_cols))))) NA_real_
    else max(c_across(all_of(CE_cols)), na.rm = TRUE),
    CE = {
      vals <- c_across(all_of(CE_cols))
      if (all(is.na(vals))) NA_character_
      else {
        # which CE had the (first) max?
        winner <- CE_cols[ which.max(replace(vals, is.na(vals), -Inf)) ]
        winner
      }
    }
  ) %>%
  ungroup()
lat703$CE <- factor(lat703$CE, levels = paste0("CE", 1:10))
lat703 <-lat703 %>%mutate(apobec3B.del.copy = case_when(apobec3B.del.copy=='0'~'2',
                                                        apobec3B.del.copy=='1'~'1',
                                                        apobec3B.del.copy=='2'~'0'))

ce_bar_bycat <- function(df,
                         ce_var = "CE", group_var,
                         type = c("proportion","count"),
                         group_order = NULL,
                         ce_order = paste0("CE", 1:10),
                         ce_colors = c("cyan1","magenta","black","brown4","forestgreen",
                                       "#006ddb","green","purple3","yellow","orange"),
                         engine = c("rect","stack"),
                         # layout
                         legend_side = c("right","bottom","none"),
                         legend_ncol = 1, x_angle = 45, 
                         x_hjust = 1,             # <- NEW: horizontal just for x labels
                         x_lineheight = 0.95,     # <- NEW: tighten two-line labels
                         bar_width = 0.96,
                         # NEW: how to stack
                         stack_order = c("legend","legend_rev","by_size")  # legend_rev = CE10 bottom
){
  type        <- match.arg(type)
  engine      <- match.arg(engine)
  legend_side <- match.arg(legend_side)
  stack_order <- match.arg(stack_order)
  stopifnot(group_var %in% names(df), ce_var %in% names(df))
  names(ce_colors) <- ce_order
  
  d0 <- df %>%
    dplyr::select(dplyr::all_of(c(ce_var, group_var))) %>%
    dplyr::filter(!is.na(.data[[ce_var]]), !is.na(.data[[group_var]])) %>%
    dplyr::mutate(
      !!ce_var    := factor(.data[[ce_var]], levels = ce_order),
      !!group_var := if (is.null(group_order)) .data[[group_var]]
      else factor(.data[[group_var]], levels = group_order)
    )
  
  x_levels <- if (is.null(group_order)) sort(unique(d0[[group_var]])) else group_order
  
  counts <- d0 %>%
    dplyr::count(.data[[group_var]], .data[[ce_var]], name = "n") %>%
    tidyr::complete(!!rlang::sym(group_var) := x_levels,
                    !!rlang::sym(ce_var)    := ce_order,
                    fill = list(n = 0)) %>%
    dplyr::group_by(.data[[group_var]]) %>%
    dplyr::mutate(prop = n / sum(n)) %>%
    dplyr::ungroup()
  
  val   <- if (type == "proportion") "prop" else "n"
  y_lab <- if (type == "proportion") "Proportion" else "Count"
  
  if (engine == "stack") {
    counts <- counts %>%
      dplyr::mutate(
        .ord = dplyr::case_when(
          stack_order == "by_size"    ~ -(.data[[val]] + 1e-6 * match(.data[[ce_var]], ce_order)),
          stack_order == "legend"     ~  match(.data[[ce_var]], ce_order),       # CE1 bottom . CE10 top
          stack_order == "legend_rev" ~  match(.data[[ce_var]], rev(ce_order))   # CE10 bottom . CE1 top
        ))
    
    gg <- ggplot2::ggplot(
      counts,
      ggplot2::aes(x = .data[[group_var]], y = .data[[val]],
                   fill = .data[[ce_var]], order = .ord)
    ) +
      ggplot2::geom_col(width = bar_width, position = "stack") +
      ggplot2::scale_x_discrete(expand = ggplot2::expansion(mult = c(0.01, 0.01)))
    
  } else {  # engine == "rect" (manual stacking)
    half <- bar_width/2
    lvl_stack <- if (stack_order == "legend") ce_order
    else if (stack_order == "legend_rev") rev(ce_order)
    else NULL  # by_size handled via desc below
    
    bars <- counts %>%
      dplyr::group_by(.data[[group_var]]) %>%
      {
        if (stack_order == "by_size")
          dplyr::arrange(., dplyr::desc(.data[[val]]), .by_group = TRUE)
        else
          dplyr::arrange(., factor(.data[[ce_var]], levels = lvl_stack), .by_group = TRUE)
      } %>%
      dplyr::mutate(ymax = cumsum(.data[[val]]),
                    ymin = ymax - .data[[val]]) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(x_num = as.numeric(factor(.data[[group_var]], levels = x_levels)),
                    xmin  = x_num - half,
                    xmax  = x_num + half)
    gg <- ggplot2::ggplot(
      bars,
      ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = .data[[ce_var]])
    ) +
      ggplot2::geom_rect() +
      ggplot2::scale_x_continuous(
        breaks = seq_along(x_levels), labels = x_levels,
        expand = ggplot2::expansion(mult = c(0.01, 0.01))
      )
  }
  gg <- gg +
    ggplot2::scale_fill_manual(values = ce_colors,
                               breaks = ce_order, limits = ce_order,
                               drop = FALSE, name = "Dominant\nCE") +
    ggplot2::labs(x = NULL, y = y_lab) +
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = legend_ncol, byrow = TRUE)) +mytheme22+
    ggplot2::theme(
      legend.position   = if (legend_side == "none") "none" else legend_side,
      legend.direction  = if (legend_side == "right") "vertical" else "horizontal",
      legend.justification = "center",
      legend.key.size   = grid::unit(0.35, "cm"),
      legend.text       = ggplot2::element_text(size = 12),
      panel.background  = ggplot2::element_rect(fill = "white", color = "black"),
      panel.grid.major.y = ggplot2::element_line(color = "grey80"),
      panel.grid.minor.y = ggplot2::element_line(color = "grey90"),
      panel.grid.minor.x = ggplot2::element_blank(),
      axis.text.x       = ggplot2::element_text(angle = x_angle, hjust = 1, vjust = 1),
      plot.margin       = ggplot2::margin(5, 5, 5, 5)
    )
  if (type == "proportion") {
    gg <- gg + ggplot2::coord_cartesian(ylim = c(0, 1)) +
      ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1))
  }
  gg
}

p1 <- ce_bar_bycat(lat703, ce_var="CE", group_var="STAGE",
                   type="proportion", group_order=c("I (n=232)","II (n=297)","III (n=131)","IV (n=40)"),
                   stack_order = "legend_rev", engine="rect",
                   legend_side="right", x_angle=60, bar_width=0.96)

p2 <- ce_bar_bycat(lat703, ce_var="CE", group_var="PAM50n",
                   type="proportion", group_order=c("Basal   \n  (n=111)","Her2   \n  (n=92)","LumA   \n  (n=264)","LumB   \n  (n=200)","Normal  \n (n=36)"),
                   stack_order = "legend_rev", engine="rect",
                   legend_side="none", x_angle=60, bar_width=0.96)

p3 <- ce_bar_bycat(lat703, ce_var="CE", group_var="HER2n",
                   type="proportion", group_order=c("Negative\n  (n=558)","Positive\n  (n=129)","Equivocal\n  (n=6)"),
                   stack_order = "legend_rev", engine="rect",
                   legend_side="none", x_angle=60, bar_width=0.96)


library(cowplot)
library(ggplot2)
library(scales)

# 1) identical y-scale + a little space under x titles
fix_y <- function(p) {
  p + scale_y_continuous(limits = c(0, 1),
                       breaks = seq(0, 1, 0.25),
                       labels = percent_format(accuracy = 1),
                       expand = expansion(mult = c(0, 0.01)))
}
# 2) small, consistent outer margins for tight spacing
tight <- theme(plot.margin = margin(3, 4, 3, 4))
p1_lab <- fix_y(p1) + xlab("Tumor stage")     + tight
p2_lab <- fix_y(p2) + xlab("PAM50 subtype") + labs(y = NULL) + tight
p3_lab <- fix_y(p3) + xlab("HER2 status")           + labs(y = NULL) + tight
# p4_lab <- fix_y(p4) + xlab("APOBEC3A/B \ndeletion") 
# + labs(y = NULL) + tight
# 3) align panels vertically and share the left axis width from p1
aligned <- cowplot::align_plots(p1_lab + theme(legend.position="none"),
                                p2_lab + theme(legend.position="none"),
                                p3_lab + theme(legend.position="none"),
                                #                               p4_lab + theme(legend.position="none"),
                                align = "v", axis = "l")

# 4) build the row; tweak relative widths to taste
# prow <- cowplot::plot_grid(plotlist = aligned, nrow = 1,
#                            rel_widths = c(1, 1.1, 0.8),
#                            align = "h", axis = "tb")

# 4) build the row + add panel labels A, B, C
prow <- cowplot::plot_grid(
  plotlist = aligned,
  nrow = 1,rel_widths = c(1, 1.1, 0.8),align = "h",axis = "tb",
  labels = c("A", "B", "C"),label_size = 13,
  label_fontface = "bold",label_x = 0.05,
  label_y = 0.98,hjust = 0,vjust = 1
)
# 5) extract a SINGLE legend (suppress any stray guides explicitly)
leg <- cowplot::get_legend(
  p1 +
    guides(fill = guide_legend(ncol = 1),
           colour = "none", linetype = "none", size = "none",
           shape  = "none", alpha   = "none") +
    theme(
      legend.position   = "right",
      legend.margin     = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.background = element_rect(fill = NA, colour = NA),
      legend.key.width  = unit(0.35, "cm"),
      legend.key.height = unit(0.35, "cm"),
      legend.text       = element_text(size = 9),
      legend.title      = element_text(size = 10)
      #face = "bold" 
      ))
##assemble row + legend; shrink legend column to pull it closer
final <- cowplot::plot_grid(
  prow, leg,ncol = 2,
  rel_widths = c(1, 0.12),   # smaller second value = closer legend
  align = "h", axis = "tb"   # avoid the "cannot be horizontally aligned" warning
  )
### Figure 3, ecotypes and stage, PAM50, and Her2
ggsave("CE_row_cowplot_final3n.png", final, width = 5.8, height = 2.5, dpi = 600)

############################################################
# Figure S2A: Ecotype heatmap
############################################################
library(ComplexHeatmap)
library(circlize)
library(grid)
library(dplyr)
#-----------------------------------------------------------
# 1. Input data
#-----------------------------------------------------------
ce_order <- paste0("CE", 1:10)
df <- i1136.inspire.sn6[,c("Tumor_Sample_Barcode",ce_order,"dataset3",            
    "CE_value", "CE")]%>%filter(!is.na(CE9))

# Dataset order
df$dataset3 <- factor(
  df$dataset3,levels = c("CLBCS", "INSPIRE:H/L", "INSPIRE:NHW"))
# Dominant CE order
df$CE <- factor(df$CE,levels = ce_order)
# Make sure CE1-CE10 are numeric
df[ce_order] <- lapply(
  df[ce_order],
  function(x) as.numeric(as.character(x)))

#-----------------------------------------------------------
# 2. Create numeric CE matrix
#-----------------------------------------------------------
mat_num <- as.matrix(
  df[, ce_order, drop = FALSE])
# Use tumor/sample barcode for row names if available
if ("Tumor_Sample_Barcode" %in% names(df)) {
  rownames(mat_num) <- df$Tumor_Sample_Barcode
} else {
  rownames(mat_num) <- paste0("S", seq_len(nrow(df)))
}

#-----------------------------------------------------------
# 3. Z-score each ecotype across samples
#-----------------------------------------------------------
mat_z <- scale(mat_num)
# Limit extreme values for visualization
mat_z[mat_z > 3]  <- 3
mat_z[mat_z < -3] <- -3
#-----------------------------------------------------------
# 4. Heatmap colors
#-----------------------------------------------------------
col_fun_z <- colorRamp2(
  c(-2, 0, 2),
  c("blue", "white", "red"))

# Dominant CE colors
ce_colors <- c(
  "cyan1","magenta","black","brown4",
  "forestgreen","#006ddb","green",
  "purple3","yellow", "orange")
names(ce_colors) <- ce_order
#-----------------------------------------------------------
# 5. Main CE1-CE10 heatmap
#-----------------------------------------------------------
ht_num <- ComplexHeatmap::Heatmap(
  mat_z,name = "Z",col = col_fun_z,
  # Divide samples into the three datasets/groups
  row_split = df$dataset3,
  # Cluster samples
  cluster_rows = TRUE,
  cluster_row_slices = TRUE,
  # IMPORTANT:
  # Keep CE columns fixed as CE1, CE2, ..., CE10
  cluster_columns = FALSE,
  column_order = ce_order,
  show_row_names = FALSE,
  # CE1-CE10 labels
  show_column_names = TRUE,
  column_names_rot = 0,
  # SMALLER FONT so labels align better
  column_names_gp = grid::gpar(fontsize = 7),
  column_names_centered = FALSE,
  heatmap_legend_param = list(
    title = "Z-score",
    at = c(-2, 0, 2)))
#-----------------------------------------------------------
# 6. Dominant CE annotation
#-----------------------------------------------------------
dom_mat <- matrix(
  as.character(df$CE),ncol = 1,
  dimnames = list(
    rownames(mat_num),"CE"))
ht_dom <- ComplexHeatmap::Heatmap(
  dom_mat,name = "Dominant CE",
  col = ce_colors,cluster_rows = FALSE,
  show_row_names = FALSE,
  # Keep the small "CE" label beneath annotation
  show_column_names = TRUE,
  column_names_rot = 0,
  column_names_gp = grid::gpar(fontsize = 7),
  width = grid::unit(6, "mm"),
  heatmap_legend_param = list(
    title = "Dominant CE",at = ce_order,
    labels = ce_order,ncol = 1))
#-----------------------------------------------------------
# 7. Combine
#-----------------------------------------------------------
ht_S2 <- ht_num + ht_dom
#-----------------------------------------------------------
# 8. First inspect in RStudio
#-----------------------------------------------------------
ComplexHeatmap::draw(
  ht_S2,
  heatmap_legend_side = "right",
  merge_legends = FALSE)
#-----------------------------------------------------------
# 9. Save high-resolution Supplemental Figure S2A 
#-----------------------------------------------------------
png(filename = "Figure_S2A.png",
  width = 6 * 600, height = 8 * 600,
  res = 600,pointsize = 8
)
ComplexHeatmap::draw(
  ht_S2,
  heatmap_legend_side = "right",
  merge_legends = FALSE
)
dev.off()
############################################################
# Supplemental Figure S2B
# Distribution of dominant CE among 3 datasets
############################################################
library(dplyr)
library(ggplot2)
library(scales)
library(grid)
#-----------------------------------------------------------
# 1. Set factor orders
#-----------------------------------------------------------
ce_order <- paste0("CE", 1:10)
df$dataset3 <- factor(df$dataset3,
  levels = c( "CLBCS","INSPIRE:H/L","INSPIRE:NHW"))
df$CE <- factor(df$CE,levels = ce_order)
#-----------------------------------------------------------
# 2. Same colors as Figure S2A
#-----------------------------------------------------------
ce_colors <- c(
  "cyan1","magenta","black","brown4",
  "forestgreen","#006ddb","green","purple3","yellow","orange")
names(ce_colors) <- ce_order
#-----------------------------------------------------------
# 3. Calculate counts and proportions
#-----------------------------------------------------------
plot_dat <- df %>%
  dplyr::filter(!is.na(dataset3),!is.na(CE)
  ) %>%
  dplyr::count(
    dataset3,CE,name = "N"
  ) %>%
  dplyr::group_by(dataset3) %>%
  dplyr::mutate(
    Total = sum(N),
    Proportion = N / Total
  ) %>%dplyr::ungroup()

# Check the data
#print(plot_dat)

#-----------------------------------------------------------
# 4. Function for pairwise Chi-square test
#-----------------------------------------------------------
get_chisq_p <- function(dat, g1, g2) {
  x <- dat %>%
    dplyr::filter(!is.na(dataset3),
      !is.na(CE),dataset3 %in% c(g1, g2)
    ) %>%droplevels()

  tab <- table(x$dataset3,x$CE)
  # Remove empty rows and columns
  tab <- tab[rowSums(tab) > 0,colSums(tab) > 0,drop = FALSE]
  chisq.test(tab)$p.value
}
#-----------------------------------------------------------
# 5. Pairwise tests
#-----------------------------------------------------------
p_CLBCS_HL <- get_chisq_p(
  df,
  "CLBCS",
  "INSPIRE:H/L"
)
p_HL_NHW <- get_chisq_p(
  df,"INSPIRE:H/L","INSPIRE:NHW")
p_CLBCS_NHW <- get_chisq_p(
  df,"CLBCS","INSPIRE:NHW"
)
# Check P values
p_CLBCS_HL
p_HL_NHW
p_CLBCS_NHW
#-----------------------------------------------------------
# 6. Format P values
#-----------------------------------------------------------
p_label <- function(p) {
  if (p < 0.0001) {
    format.pval(
      p,digits = 2,eps = 0.0001)
  } else {
    format(round(p, 4),trim = TRUE,scientific = FALSE)
  }
}
lab1 <- p_label(p_CLBCS_HL)
lab2 <- p_label(p_HL_NHW)
lab3 <- p_label(p_CLBCS_NHW)
# lab1
# lab2
# lab3
#-----------------------------------------------------------
# 7. Figure S2B
#-----------------------------------------------------------
pB <- ggplot(
  plot_dat,
  aes(
    x = dataset3,y = Proportion,fill = CE)) +
  geom_col(width = 0.98) +
  # CE colors
  scale_fill_manual(
    values = ce_colors,breaks = ce_order,
    drop = FALSE,name = "Dominant\nCE"
  ) +
  # Y axis
  scale_y_continuous(
    labels = percent_format(accuracy = 1),breaks = seq(0, 1, 0.25),
    limits = c(-0.19, 1),expand = c(0, 0)) +
  labs(x = NULL,y = "Proportion") +
#---------------------------------------------------------
# CLBCS vs INSPIRE:H/L
#---------------------------------------------------------
annotate(
  "segment",x = 1,xend = 2,
  y = -0.075,yend = -0.075) +
  annotate(
    "segment",x = 1,
    xend = 1,y = -0.075,yend = -0.065) +
  annotate(
    "segment",x = 2,xend = 2,y = -0.075,yend = -0.065) +
  annotate(
    "text",x = 1.5,y = -0.095,
    label = lab1,size = 3) +
  #---------------------------------------------------------
# INSPIRE:H/L vs INSPIRE:NHW
#---------------------------------------------------------
annotate(
  "segment",x = 2,xend = 3,
  y = -0.075,yend = -0.075) +
  annotate(
    "segment",x = 2,xend = 2,
    y = -0.075,yend = -0.065) +
  annotate(
    "segment",x = 3,xend = 3,
    y = -0.075,yend = -0.065) +
  annotate(
    "text",x = 2.5,
    y = -0.095,label = lab2,size = 3) +
  #---------------------------------------------------------
# CLBCS vs INSPIRE:NHW
#---------------------------------------------------------
annotate(
  "segment",x = 1,xend = 3,
  y = -0.135,yend = -0.135) +
  annotate(
    "segment",x = 1,xend = 1, y = -0.135,yend = -0.125) +
  annotate(
    "segment",x = 3,xend = 3,
    y = -0.135,yend = -0.125) +
  annotate(
    "text",x = 2,y = -0.155,
    label = lab3,size = 3) +
  # Allow brackets below plotting area
  coord_cartesian(clip = "off") +
  theme_classic() +
  theme(
    axis.text.x = element_text(
      size = 9,color = "black"),
    axis.text.y = element_text(
      size = 9,color = "black"),
    axis.title.y = element_text(
      size = 10,color = "black"),
    legend.title = element_text(
      size = 10,color = "black"),
    legend.text = element_text(
      size = 9,color = "black"),
    legend.key.height = grid::unit(4, "mm"),

    #-------------------------------------------------------
    # BLACK FRAME around plotting area
    #-------------------------------------------------------
    panel.border = element_rect(
      color = "black",fill = NA,linewidth = 0.6),
    # enough room for P-value brackets
    plot.margin = margin(t = 5,r = 10,b = 35, l = 5 ))

#-----------------------------------------------------------
# 8. Display
#-----------------------------------------------------------
#pB
#-----------------------------------------------------------
# 9. Save 600-dpi PNG
#-----------------------------------------------------------
ggsave(
  filename = "Figure_S2B.png",
  plot = pB,width = 6,height = 7,
  units = "in",dpi = 600,bg = "white"
)

###generate dataframe to make figure5
## ---------- 4 Panel for CE9  
###make variables for INSPIRE data
germut824 <-i1136.inspire.sn6[,1:498]%>%filter(dataset2=="Inspire")
germut824$HRD_BRCA_PALB2 <-ifelse(germut824$HRD_BRCA_PALB2=="Yes","Yes","No")
germut824 <- germut824 %>%
  mutate(
    deletion.copy = apobec3B.del.copy,
    deletion.copy = factor(deletion.copy, levels = c("0","1","2")),
    SBS2          = SBS2_v2.0_sp,
    SBS13         = SBS13_v2.0_sp,
    SBS3         = SBS3_v2.0_sp,
    Indigenous_American = Native_American,
    SBS2cat01 =case_when(SBS2_v2.0_sp>0 ~1,SBS2_v2.0_sp<=0~0),
    SBS13cat01 =case_when(SBS13_v2.0_sp>0 ~1,SBS13_v2.0_sp<=0~0),
    SBS3cat01 =case_when(SBS3_v2.0_sp>0 ~1,SBS3_v2.0_sp<=0~0),
    #HER2IHC01 =ifelse(HER2=="Positive",1,0),
    SBS2n13cat01=case_when(SBS13_v2.0_sp>0 |SBS2_v2.0_sp>0 ~ 1,TRUE~0)
  )
germut824$PAM50 <- factor(germut824$PAM50, levels = c("LumA", "LumB","Her2","Basal","Normal"))

qcuts <- quantile(germut824$TMB,
                  probs = c(0, 0.25, 0.5, 0.75, 1),
                  na.rm = TRUE)
ymax_A <- max(germut824$CE9, na.rm = TRUE)
germut824 <- germut824 %>%
  mutate(
    TMB_quartile = cut(TMB,
                       breaks = qcuts,
                       include.lowest = TRUE,
                       labels = paste0("Q", 1:4)),
    TMB_quartile_num = as.numeric(TMB_quartile))

pal_A <- c(
  "Q1" = "magenta",
  "Q2" = "brown4",
  "Q3" = "#006ddb",
  "Q4" = "forestgreen")
pA <- ggplot(germut824,
             aes(x = TMB_quartile, y = CE9, fill = TMB_quartile)) +
  geom_violin(
    #aes(fill = TMB_quartile),
    fill=NA,trim = TRUE, width = 0.6, alpha = 0.25,
    colour = "brown4", scale = "width") +
  # dots coloured by PAM50 (not black)
  ggbeeswarm::geom_quasirandom(
    aes(colour = TMB_quartile),
    width = 0.5, size = 1.2, alpha = 0.5,
    show.legend = FALSE
  ) +
  # white boxes on top
  geom_boxplot(
    width = 0.32,outlier.shape = NA,
    fill  = NA,alpha = 0.9,
    colour = "black",linewidth = 0.8) +
  scale_colour_manual(values = pal_A) +
  scale_fill_manual(values = pal_A) +
  coord_cartesian(ylim = c(0, ymax_A * 1.10)) +
  # annotate("text", x = 2.5, y = ymax_H * 1.05,
  #          label = lab_trend, size = 2.5) +
  labs(x = "TMB quartile", y = "CE9") +
  mytheme + labs(tag = "A")
plot(pA)
summary(lm(CE9 ~ TMB_quartile_num + Indigenous_American + African + factor(stage) + dx_age , 
           data = germut824))
# Coefficients:
#                        Estimate   Std.Error t value Pr(>|t|)    
#   (Intercept)          0.035811   0.019828    1.81  0.07135 .  
#   TMB_quartile_num     0.017966   0.003258    5.52  4.9e-08 ***
#   Indigenous_American  0.035686   0.014981    2.38  0.01749 *  
#   African             -0.012964   0.050301   -0.26  0.79670    
#   factor(stage)2       0.028290   0.007973    3.55  0.00041 ***
#   factor(stage)3       0.034339   0.010672    3.22  0.00135 ** 
#   factor(stage)4      -0.017447   0.013302   -1.31  0.19008    
#   dx_age              -0.000407   0.000326   -1.25  0.21224        
germut824 <- germut824 %>%
  mutate(HRD_BRCA_PALB2 = factor(HRD_BRCA_PALB2,
                                 levels = c("No","Yes")))

summary(lm(CE9 ~ HRD_BRCA_PALB2 + Native_American + African + TMB + factor(stage) + dx_age + PAM50,
           data = germut824))
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)    
#   (Intercept)        0.0229714  0.0179794    1.28  0.20181    
#   HRD_BRCA_PALB2Yes  0.0544841  0.0135890    4.01  6.8e-05 ***
#   Native_American    0.0315877  0.0137564    2.30  0.02197 *  
#   African           -0.0182217  0.0461009   -0.40  0.69278    
#   TMB                0.0014056  0.0003769    3.73  0.00021 ***
#   factor(stage)2     0.0159340  0.0073527    2.17  0.03058 *  
#   factor(stage)3     0.0166670  0.0100323    1.66  0.09711 .  
#   factor(stage)4    -0.0336789  0.0123397   -2.73  0.00651 ** 
#   dx_age            -0.0000178  0.0003004   -0.06  0.95273    
#   PAM50LumB          0.0589436  0.0080014    7.37  5.1e-13 ***
#   PAM50Her2          0.0906549  0.0097736    9.28  < 2e-16 ***
#   PAM50Basal         0.0767755  0.0095332    8.05  3.6e-15 ***
#   PAM50Normal        0.0198856  0.0177205    1.12  0.26219    
ymax_B <- max(germut824$CE9, na.rm = TRUE)

pB <- ggplot(germut824,
             aes(x = HRD_BRCA_PALB2, y = CE9, fill = HRD_BRCA_PALB2)) +
  geom_violin(
    trim   = TRUE,width  = 0.4,
    alpha  = 0.4,
    #aes(colour = HRD_BRCA_PALB2),
    colour ="brown4",fill   = NA,scale  = "width") +
  ggbeeswarm::geom_quasirandom(
    aes(colour = HRD_BRCA_PALB2, shape = HRD_BRCA_PALB2),
    width = 0.4,size  = 1.8,alpha = 0.45,show.legend = FALSE) +
  geom_boxplot(
    width = 0.20, outlier.shape = NA, fatten = 3,
    fill  = NA,colour = "black", linewidth = 0.6) +
  scale_fill_manual(values   = c("No" = "brown4", "Yes" = "#006ddb")) +
  scale_colour_manual(values = c("No" = "brown4", "Yes" = "#006ddb")) +
  scale_shape_manual(values  = c("No" = 16, "Yes" = 16)) +
  coord_cartesian(ylim = c(0, ymax_B * 1.10)) +
  # annotate("text", x = 1.2, y = ymax_E * 1.05,
  #          label = pE_lab, size = 2.5) +
  labs(x = "Germline BRCA1/BRCA2/PALB2", y = "CE9") +
  mytheme + labs(tag = "B")
plot(pB)
## =========================================================
##  NEW categorical panels
## =========================================================
## --- helper: violin + box + beeswarm for CE9 vs a 0/1 factor ---
ce9_violin_binary <- function(data, xvar, xlabels, xlabel, tag) {
  
  # p-value (Wilcoxon) for 2 groups
  form <- as.formula(paste("CE9 ~", xvar))
  pval <- wilcox.test(form, data = data)$p.value
  labp <- paste0("P = ", signif(pval, 2))
  ymax <- max(data$CE9, na.rm = TRUE)
  
  ggplot(data, aes_string(x = xvar, y = "CE9", fill = xvar)) +
    geom_violin(
      trim   = TRUE,width  = 0.4,alpha  = 0.4,
      #aes_string(colour = xvar),
      colour ="brown4",fill   = NA,scale  = "width") +
    ggbeeswarm::geom_quasirandom(
      aes_string(colour = xvar, shape = xvar),
      width = 0.4,size  = 1.5,alpha = 0.45, show.legend = FALSE) +
    geom_boxplot(
      width = 0.20, outlier.shape = NA, fatten = 3,
      fill  = NA,colour = "black", linewidth = 0.6
    ) +
    scale_x_discrete(labels = xlabels) +
    scale_fill_manual(values   = c("0" = "magenta", "1" = "#006ddb")) +
    scale_colour_manual(values = c("0" = "magenta", "1" = "#006ddb")) +
    scale_shape_manual(values  = c("0" = 16, "1" = 16)) +
    coord_cartesian(ylim = c(0, ymax * 1.10)) +
    # annotate("text", x = 1.5, y = ymax * 1.05,
    #          label = labp, size = 2.5) +
    labs(x = xlabel, y = "CE9") +
    mytheme + labs(tag = tag)
}
germut824 <- germut824 %>%
  mutate(
    SBS3cat01  = factor(SBS3cat01,  levels = c(0, 1)),
    SBS2cat01  = factor(SBS2cat01,  levels = c(0, 1)),
    SBS13cat01 = factor(SBS13cat01, levels = c(0, 1))
  )
germut824$SBS3cat01 <-as.character(germut824$SBS3cat01)
germut824 <-germut824[!is.na(germut824$SBS3cat01),]
sbs3_min.inspire824 <- min(germut824$SBS3_v2.0_sp[germut824$SBS3cat01 == 1], na.rm = TRUE)
sbs3_max.inspire824 <- max(germut824$SBS3_v2.0_sp[germut824$SBS3cat01 == 1], na.rm = TRUE)

lab_sbs3inspire824 <- c(
  "0" = "No (0)",
  "1" = sprintf("Yes (%.2f-%.2f)", sbs3_min.inspire824, sbs3_max.inspire824)
)

pC<- ce9_violin_binary(
  data    = germut824,
  xvar    = "SBS3cat01",
  xlabels = lab_sbs3inspire824,
  xlabel  = "SBS3 > 0",
  tag     = "C")
plot(pC)

summary(lm(CE9 ~ SBS3cat01 + Native_American + factor(stage) + dx_age + African + TMB + PAM50,
           data=germut824))
# Coefficients:
#                     Estimate Std. Error t value Pr(>|t|)    
#   (Intercept)      0.024755   0.018106    1.37  0.17199    
#   SBS3cat011       0.023242   0.009158    2.54  0.01138 *  
#   Native_American  0.034915   0.013827    2.53  0.01179 *  
#   factor(stage)2   0.016440   0.007405    2.22  0.02674 *  
#   factor(stage)3   0.013927   0.010127    1.38  0.16949    
#   factor(stage)4  -0.035375   0.012425   -2.85  0.00454 ** 
#   dx_age          -0.000069   0.000302   -0.23  0.81947    
#   African         -0.018812   0.046425   -0.41  0.68544    
#   TMB              0.001408   0.000380    3.71  0.00023 ***
#   PAM50LumB        0.060312   0.008053    7.49  2.2e-13 ***
#   PAM50Her2        0.090296   0.009842    9.17  < 2e-16 ***
#   PAM50Basal       0.070060   0.010610    6.60  8.1e-11 ***
#   PAM50Normal      0.024138   0.017797    1.36  0.17545  
summary(lm(CE9 ~ SBS3cat01 + Native_American + factor(stage) + dx_age + African + PAM50,
           data=germut824))
# Coefficients:
#                     Estimate  Std.Error  t value Pr(>|t|)    
#   (Intercept)      0.0216987  0.0182560    1.19   0.2350    
#   SBS3cat011       0.0231631  0.0092437    2.51   0.0124 *  
#   Native_American  0.0347451  0.0139567    2.49   0.0130 *  
#   factor(stage)2   0.0164709  0.0074743    2.20   0.0279 *  
#   factor(stage)3   0.0143383  0.0102208    1.40   0.1611    
#   factor(stage)4  -0.0364903  0.0125372   -2.91   0.0037 ** 
#   dx_age           0.0000163  0.0003040    0.05   0.9572    
#   African         -0.0220741  0.0468506   -0.47   0.6377    
#   PAM50LumB        0.0634882  0.0080818    7.86  1.6e-14 ***
#   PAM50Her2        0.0932685  0.0099010    9.42  < 2e-16 ***
#   PAM50Basal       0.0730115  0.0106795    6.84  1.8e-11 ***
#   PAM50Normal      0.0242748  0.0179633    1.35   0.1770  

###almost no difference with or without TMB once PAM50 were included.

## ---------- Panel G: CE9 ~ SBS13cat01 ----------
sbs13_min.inspire824 <- min(germut824$SBS13_v2.0_sp[germut824$SBS13cat01 == 1], na.rm = TRUE)
sbs13_max.inspire824 <- max(germut824$SBS13_v2.0_sp[germut824$SBS13cat01 == 1], na.rm = TRUE)

lab_sbs13inspire824 <- c(
  "0" = "No (0)",
  "1" = sprintf("Yes (%.2f-%.2f)", sbs13_min.inspire824, sbs13_max.inspire824)
)
germut824$SBS13cat01 <-as.character(germut824$SBS13cat01)
germut824 <-germut824[!is.na(germut824$SBS13cat01),]

pD <- ce9_violin_binary(
  data    = germut824,
  xvar    = "SBS13cat01",
  xlabels = lab_sbs13inspire824,
  xlabel  = "SBS13 > 0",
  tag     = "D"
)
plot(pD)
summary(lm(CE9 ~ SBS13cat01 + Native_American + African + factor(stage) + dx_age + TMB + PAM50,data=germut824))
# Coefficients:
#                     Estimate Std. Error t value Pr(>|t|)    
#   (Intercept)      0.0253812  0.0181015    1.40  0.16133    
#   SBS13cat011      0.0181902  0.0075396    2.41  0.01610 *  
#   Native_American  0.0344932  0.0138349    2.49  0.01290 *  
#   African         -0.0148662  0.0464750   -0.32  0.74916    
#   factor(stage)2   0.0166726  0.0074048    2.25  0.02467 *  
#   factor(stage)3   0.0153918  0.0101062    1.52  0.12822    
#   factor(stage)4  -0.0363248  0.0124435   -2.92  0.00363 ** 
#   dx_age          -0.0000983  0.0003017   -0.33  0.74465    
#   TMB              0.0013263  0.0003812    3.48  0.00053 ***
#   PAM50LumB        0.0606051  0.0080486    7.53  1.6e-13 ***
#   PAM50Her2        0.0842920  0.0101580    8.30  5.7e-16 ***
#   PAM50Basal       0.0778371  0.0096696    8.05  3.7e-15 ***
#   PAM50Normal      0.0284438  0.0177205    1.61  0.10893    
pA2 <- pA + theme(plot.margin = margin(t = 3, r = 1, b = 3, l = 3))
pB2 <- pB + theme(plot.margin = margin(t = 3, r = 1, b = 3, l = 1))
pC2 <- pC + theme(plot.margin = margin(t = 3, r = 3, b = 3, l = 1))
pD2 <- pD + theme(plot.margin = margin(t = 3, r = 1, b = 3, l = 3))
# Move all panel labels slightly to the right
tag_theme <- theme(
  plot.tag.position = c(0.005, 1),
  plot.tag = element_text(hjust = 0, vjust = 1)
)

pA3 <- pA2 + tag_theme
pB3 <- pB2 + tag_theme
pC3 <- pC2 + tag_theme
pD3 <- pD2 + tag_theme
top_row2    <- plot_grid(pA3, pB3,  nrow = 1, align = "h")
bottom_row2 <- plot_grid(pC3, pD3, nrow = 1, align = "h")

Fig_CE9 <- plot_grid(top_row2, bottom_row2, ncol = 1, align = "v")
###Figure, all using INSPIRE data only
png("fig_CE9_quartiles_catSBS_TMB4f1203f.png",
    width = 5*333, height = 4.5*333, res = 300, pointsize = 9)
Fig_CE9
dev.off()
kruskal.test(TMB ~ PAM50, data = germut824) 
###sensitivity test to show assocition of CE9 with SBS3 and SBS13 by count_mutation>=25 and 50
## =========================================================
## Supplementary Figure: Sensitivity analysis
## CE9 vs SBS3 and SBS13
## Mutation count >=25 and >=50
## =========================================================
library(dplyr)
library(ggplot2)
library(cowplot)

## ---------------------------------------------------------
## 1. Prepare datasets
## ---------------------------------------------------------
###subset data by mutation count >=25
germut681 <- germut824 %>%
  filter(count_mutation >= 25)
summary(lm(CE9 ~ SBS13cat01 + Native_American + African + factor(stage) + dx_age + TMB + PAM50,data=germut681))
# Coefficients:
#                     Estimate  Std.Error t value Pr(>|t|)    
#   (Intercept)      0.033167   0.019725    1.68  0.09319 .  
#   SBS13cat011      0.022746   0.007695    2.96  0.00324 ** 
#   Native_American  0.023746   0.014591    1.63  0.10416    
#   African         -0.015389   0.053356   -0.29  0.77313    
#   factor(stage)2   0.013913   0.007858    1.77  0.07715 .  
#   factor(stage)3   0.017494   0.010631    1.65  0.10037    
#   factor(stage)4  -0.035513   0.012735   -2.79  0.00546 ** 
#   dx_age          -0.000234   0.000326   -0.72  0.47266    
#   TMB              0.001395   0.000379    3.68  0.00025 ***
#   PAM50LumB        0.060170   0.008434    7.13  2.8e-12 ***
#   PAM50Her2        0.081116   0.010644    7.62  9.9e-14 ***
#   PAM50Basal       0.072254   0.010156    7.11  3.2e-12 ***
#   PAM50Normal      0.031354   0.020388    1.54  0.12460  
summary(lm(CE9 ~ SBS3cat01 + Native_American + African+ factor(stage) + dx_age + TMB + PAM50,data=germut681))
# Coefficients:
#                    Estimate   Std.Error t value Pr(>|t|)    
#   (Intercept)      0.033110   0.019657    1.68  0.09262 .  
#   SBS3cat011       0.032919   0.009384    3.51  0.00049 ***
#   Native_American  0.023670   0.014548    1.63  0.10425    
#   African         -0.024296   0.053160   -0.46  0.64781    
#   factor(stage)2   0.013470   0.007839    1.72  0.08626 .  
#   factor(stage)3   0.015473   0.010624    1.46  0.14582    
#   factor(stage)4  -0.035096   0.012493   -2.76  0.00587 ** 
#   dx_age          -0.000210   0.000325   -0.65  0.51812    
#   TMB              0.001502   0.000377    3.99  7.5e-05 ***
#   PAM50LumB        0.059714   0.008410    7.10  3.5e-12 ***
#   PAM50Her2        0.088957   0.010288    8.65  < 2e-16 ***
#   PAM50Basal       0.059669   0.011191    5.33  1.4e-07 ***
#   PAM50Normal      0.023312   0.020486    1.14  0.25560 

###subset data by mutation count >=50
germut379 <- germut824 %>%
  filter(count_mutation >= 50)
summary(lm(CE9 ~ SBS13cat01 + Native_American + African +factor(stage) + dx_age + TMB + PAM50,data=germut379))
# Coefficients:
#                    Estimate  Std.Error  t value Pr(>|t|)    
#   (Intercept)      0.060406   0.032174    1.88   0.0613 .  
#   SBS13cat011      0.021416   0.010247    2.09   0.0374 *  
#   Native_American  0.048746   0.022176    2.20   0.0286 *  
#   African         -0.042005   0.064575   -0.65   0.5158    
#   factor(stage)2   0.011039   0.012238    0.90   0.3677    
#   factor(stage)3   0.017892   0.016019    1.12   0.2648    
#   factor(stage)4  -0.036578   0.018747   -1.95   0.0519 .  
#   dx_age          -0.000829   0.000488   -1.70   0.0904 .  
#   TMB              0.001404   0.000437    3.21   0.0014 ** 
#   PAM50LumB        0.064341   0.014911    4.31  2.1e-05 ***
#   PAM50Her2        0.081840   0.016932    4.83  2.1e-06 ***
#   PAM50Basal       0.077954   0.015941    4.89  1.6e-06 ***
#   PAM50Normal      0.043168   0.039577    1.09   0.2762 
summary(lm(CE9 ~ SBS3cat01 + Native_American + African +factor(stage) + dx_age+ TMB + PAM50,data=germut379))
# Coefficients:
#                    Estimate   Std.Error t value Pr(>|t|)    
#   (Intercept)      0.066250   0.031932    2.07  0.03878 *  
#   SBS3cat011       0.022039   0.012803    1.72  0.08610 .  
#   Native_American  0.045857   0.022258    2.06  0.04015 *  
#   African         -0.051391   0.064522   -0.80  0.42631    
#   factor(stage)2   0.010113   0.012290    0.82  0.41116    
#   factor(stage)3   0.015576   0.016119    0.97  0.33456    
#   factor(stage)4  -0.035526   0.018769   -1.89  0.05926 .  
#   dx_age          -0.000824   0.000490   -1.68  0.09356 .  
#   TMB              0.001492   0.000438    3.41  0.00073 ***
#   PAM50LumB        0.061285   0.015000    4.09  5.5e-05 ***
#   PAM50Her2        0.086636   0.016870    5.14  4.8e-07 ***
#   PAM50Basal       0.067188   0.017538    3.83  0.00015 ***
#   PAM50Normal      0.034962   0.039927    0.88  0.38186    
## Helper function to prepare SBS variables

prepare_sbs <- function(dat) {
  dat %>%
    mutate(
      SBS3cat01 = factor(
        ifelse(is.na(SBS3_v2.0_sp), NA,
               ifelse(SBS3_v2.0_sp > 0, 1, 0)),
        levels = c(0, 1)
      ),
      
      SBS13cat01 = factor(
        ifelse(is.na(SBS13_v2.0_sp), NA,
               ifelse(SBS13_v2.0_sp > 0, 1, 0)),
        levels = c(0, 1)
      ),
      
      PAM50 = factor(
        PAM50,
        levels = c("LumA", "LumB", "Her2", "Basal", "Normal")
      )
    )
}

germut681 <- prepare_sbs(germut681)
germut379 <- prepare_sbs(germut379)

## ---------------------------------------------------------
## 2. Function to generate labels
## ---------------------------------------------------------
make_sbs_labels <- function(dat, sbsvar) {
  vals <- dat[[sbsvar]]
  vals <- vals[!is.na(vals) & vals > 0]
  c("0" = "No (0)",
    "1" = sprintf(
      "Yes (%.2f-%.2f)",min(vals),max(vals)
    )
  )
}

## ---------------------------------------------------------
## 3. Generate four panels
## ---------------------------------------------------------
## Panel A: SBS3, mutation count >=25
pA_sens <- ce9_violin_binary(
  data = germut681 %>% filter(!is.na(SBS3cat01)),
  xvar = "SBS3cat01",
  xlabels = make_sbs_labels(germut681, "SBS3_v2.0_sp"),
  xlabel = "SBS3 > 0",tag = "A")

## Panel B: SBS13, mutation count >=25
pB_sens <- ce9_violin_binary(
  data = germut681%>% filter(!is.na(SBS13cat01)),
  xvar = "SBS13cat01",
  xlabels = make_sbs_labels(germut681, "SBS13_v2.0_sp"),
  xlabel = "SBS13 > 0",tag = "B")

## Panel C: SBS3, mutation count >=50
pC_sens <- ce9_violin_binary(
  data = germut379%>% filter(!is.na(SBS3cat01)),
  xvar = "SBS3cat01",
  xlabels = make_sbs_labels(germut379, "SBS3_v2.0_sp"),
  xlabel = "SBS3 > 0",tag = "C")

## Panel D: SBS13, mutation count >=50
pD_sens <- ce9_violin_binary(
  data = germut379%>% filter(!is.na(SBS13cat01)),
  xvar = "SBS13cat01",
  xlabels = make_sbs_labels(germut379, "SBS13_v2.0_sp"),
  xlabel = "SBS13 > 0",tag = "D")

## ---------------------------------------------------------
## 4. Adjust margins and panel labels
## ---------------------------------------------------------
pA_sens <- pA_sens +
  theme(plot.margin = margin(t=3, r=1, b=3, l=3))
pB_sens <- pB_sens +
  theme(plot.margin = margin(t=3, r=1, b=3, l=1))

pC_sens <- pC_sens +
  theme(plot.margin = margin(t=3, r=3, b=3, l=1))

pD_sens <- pD_sens +
  theme(plot.margin = margin(t=3, r=1, b=3, l=3))

## Same tag positioning as Figure 5
tag_theme <- theme(
  plot.tag.position = c(0.005, 1),
  plot.tag = element_text(hjust = 0, vjust = 1)
)
pA_sens <- pA_sens + tag_theme
pB_sens <- pB_sens + tag_theme
pC_sens <- pC_sens + tag_theme
pD_sens <- pD_sens + tag_theme
## =========================================================
## Supplementary Figure: Six panels
## =========================================================
# Original Figure 5 panels C and D become A and B
pA_new <- pC + labs(
  x = "Mutation >= 10; SBS3 > 0",
  tag = "A"
)

pB_new <- pD + labs(
  x = "Mutation >= 10; SBS13 > 0",
  tag = "B"
)

# Mutation >= 25
pC_new <- pA_sens + labs(
  x = "Mutation >= 25; SBS3 > 0",
  tag = "C"
)

pD_new <- pB_sens + labs(
  x = "Mutation >= 25; SBS13 > 0",
  tag = "D"
)

# Mutation >= 50
pE_new <- pC_sens + labs(
  x = "Mutation >= 50; SBS3 > 0",
  tag = "E"
)

pF_new <- pD_sens + labs(
  x = "Mutation >= 50; SBS13 > 0",
  tag = "F"
)

## Consistent margins and tag positions
tag_theme <- theme(
  plot.tag.position = c(0.005, 1),
  plot.tag = element_text(hjust = 0, vjust = 1))

pA_new <- pA_new + tag_theme +
  theme(plot.margin = margin(3, 1, 3, 3))

pB_new <- pB_new + tag_theme +
  theme(plot.margin = margin(3, 1, 3, 1))

pC_new <- pC_new + tag_theme +
  theme(plot.margin = margin(3, 1, 3, 3))

pD_new <- pD_new + tag_theme +
  theme(plot.margin = margin(3, 1, 3, 1))

pE_new <- pE_new + tag_theme +
  theme(plot.margin = margin(3, 1, 3, 3))

pF_new <- pF_new + tag_theme +
  theme(plot.margin = margin(3, 1, 3, 1))

## Combine six panels
Fig_CE9_sensitivity6 <- plot_grid(
  pA_new, pB_new,
  pC_new, pD_new,
  pE_new, pF_new,
  ncol = 2,align = "hv")

## Save figure
png("fig_CE9_SBS3_SBS13_sensitivity_10_25_50n1.png",
  width = 5*333,height = 6.5*333,
  res = 300,pointsize = 9)
print(Fig_CE9_sensitivity6)
dev.off()
## ---------------------------------------------------------
######Variables expected in df for Latina samples combination from INSPIRE and CLBCS
# APOBEC_mut: 0=two-copy deletion, 1=one-copy deletion, 2=no deletion
# SBS2, SBS13, CE10: [0,1]
# ancestry_prop: e.g., Indigenous American proportion [0,1]
# plus other covariates like age, tumor_type, TMB, batch,  dataset2 etc.

# Transform bounded vars (helps linear model assumptions)
colnames(inspire.sn.rna748)
df1 <-inspire.sn.rna748[,c("Tumor_Sample_Barcode","SBS2_v2.0_sp","CE10","apobec3B.del.copy",
                          "SBS13_v2.0_sp","dx_age","stage","TMB","PAM50","Native_American",
                          "dataset2","count_mutation","CE9","SBS3_v2.0_sp","purity","African")]
df1$stage[is.na(df1$stage)]<-'2';
df1$purity[is.na(df1$purity)]<-0.445
df2 <- df1 %>% filter(complete.cases(.))

# Covariates: include ancestry proportion and genome-wide PCs in BOTH models
covars <- c("dx_age","stage","TMB","PAM50","Native_American", "dataset2","purity")

df3 <- df2 %>%
  mutate(
    deletion.copy = apobec3B.del.copy,
    deletion.copy = factor(deletion.copy, levels = c("0","1","2")),
    SBS2          = SBS2_v2.0_sp,
    SBS13         = SBS13_v2.0_sp,
    SBS3         = SBS3_v2.0_sp,
    Indigenous_American = Native_American,
    SBS2cat01 =case_when(SBS2_v2.0_sp>0 ~1,SBS2_v2.0_sp<=0~0),
    SBS13cat01 =case_when(SBS13_v2.0_sp>0 ~1,SBS13_v2.0_sp<=0~0),
    SBS3cat01 =case_when(SBS3_v2.0_sp>0 ~1,SBS3_v2.0_sp<=0~0),
    #HER2IHC01 =ifelse(HER2=="Positive",1,0),
    SBS2n13cat01=case_when(SBS13_v2.0_sp>0 |SBS2_v2.0_sp>0 ~ 1,TRUE~0)
  )
df3$PAM50 <- factor(df3$PAM50, levels = c("LumA", "LumB","Her2","Basal","Normal"))
summary(lm(SBS2_v2.0_sp ~ apobec3B.del.copy + purity +Native_American + factor(stage) + dx_age + TMB + PAM50 + dataset2,data=df3))
summary(lm(SBS13_v2.0_sp ~ apobec3B.del.copy + purity +Native_American + factor(stage) + dx_age + TMB + PAM50+ dataset2,data=df3))
###sensitivity test of SBS signature association by increase the number of SNV to be 25 and 50
df25 <-df3%>%filter(count_mutation >=25)%>%droplevels()
df50 <-df3%>%filter(count_mutation >=50)%>%droplevels()
summary(lm(SBS2_v2.0_sp ~ apobec3B.del.copy + purity + Native_American + factor(stage) + dx_age + TMB + PAM50 + dataset2,data=df25))
summary(lm(SBS13_v2.0_sp ~ apobec3B.del.copy + purity +Native_American + factor(stage) + dx_age + TMB + PAM50+ dataset2,data=df25))
summary(lm(SBS2_v2.0_sp ~ apobec3B.del.copy + purity +Native_American +  factor(stage) + dx_age + TMB + PAM50+ dataset2,data=df50))
summary(lm(SBS13_v2.0_sp ~ apobec3B.del.copy + purity +Native_American  + factor(stage) + dx_age + TMB + PAM50+ dataset2,data=df50))

# IA column label
ia_col <- if ("Indigenous_American" %in% names(df3)) "Indigenous_American" else "Native_American"

qcuts <- quantile(df3$TMB,
                  probs = c(0, 0.25, 0.5, 0.75, 1),
                  na.rm = TRUE)
df3 <- df3 %>%
  mutate(
    TMB_quartile = cut(TMB,
                       breaks = qcuts,
                       include.lowest = TRUE,
                       labels = paste0("Q", 1:4)),
    TMB_quartile_num = as.numeric(TMB_quartile)
  )


### final categorical plots for SBS and TMB
library(ggplot2)
library(dplyr)
library(cowplot)
library(ggbeeswarm)

## ---------- Prepare df3 variables ----------

# SBS3 / SBS13 0-1 indicators as factors
df3 <- df3 %>%
  mutate(
    SBS3cat01  = factor(SBS3cat01,  levels = c(0, 1)),
    SBS2cat01  = factor(SBS2cat01,  levels = c(0, 1)),
    SBS13cat01 = factor(SBS13cat01, levels = c(0, 1))
  )

# Labels for SBS3cat01 on x-axis: No(0), Yes(min-max)
sbs3_min <- min(df3$SBS3[df3$SBS3cat01 == 1], na.rm = TRUE)
sbs3_max <- max(df3$SBS3[df3$SBS3cat01 == 1], na.rm = TRUE)
lab_sbs3 <- c(
  "0" = "No (0)",
  "1" = sprintf("Yes (%.2f-%.2f)", sbs3_min, sbs3_max)
)

# Labels for SBS13cat01: No(0), Yes(min-max)
sbs13_min <- min(df3$SBS13[df3$SBS13cat01 == 1], na.rm = TRUE)
sbs13_max <- max(df3$SBS13[df3$SBS13cat01 == 1], na.rm = TRUE)
lab_sbs13 <- c(
  "0" = "No (0)",
  "1" = sprintf("Yes (%.2f-%.2f)", sbs13_min, sbs13_max)
)
# Labels for SBS2cat01: No(0), Yes(min-max)
sbs2_min <- min(df3$SBS2[df3$SBS2cat01 == 1], na.rm = TRUE)
sbs2_max <- max(df3$SBS2[df3$SBS2cat01 == 1], na.rm = TRUE)
lab_sbs2 <- c(
  "0" = "No (0)",
  "1" = sprintf("Yes (%.2f-%.2f)", sbs2_min, sbs2_max)
)

mytheme <- theme_bw(base_size = 12) +
  theme(
    panel.grid.major.y = element_line(colour = "grey80", linetype = "dashed"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.x = element_text(colour = "black", size = 9.5),
    axis.text.y = element_text(colour = "black", size = 9.5),
    axis.ticks.x = element_line(colour = "black"),
    axis.ticks.y = element_line(colour = "black"),
    legend.position    = "none",
    plot.tag           = element_text(face = "bold", size = 14),
    plot.tag.position  = c(0.01, 0.98),
    axis.title.x       = element_text(margin = margin(t = 2), size = 9.5),
    axis.title.y       = element_text(margin = margin(r = 2), size = 9.5),
    plot.margin        = margin(t = 3, r = 3, b = 3, l = 3)
  )
## =========================================================
##  Panel E: CE9 vs TMB_quartile (trend test) 
## =========================================================

# restrict to TMB < 10 only for linear regression, for Quartile, no need
#df3_TMB10 <- df3 

# make quartiles on this subset

# trend test: treat quartile as numeric 1-4
summary(lm(CE9 ~ TMB_quartile_num + Indigenous_American + dataset2 , data = df3))
trend_fit  <- lm(CE9 ~ TMB_quartile_num + Indigenous_American + dataset2 , data = df3)
p_trend    <- summary(trend_fit)$coeff["TMB_quartile_num", "Pr(>|t|)"]
lab_trend  <- paste0("P trend = ", signif(p_trend, 2))
ymax_E     <- max(df3$CE9, na.rm = TRUE)

#Supplemental figure S9
pJ <- ce9_violin_binary(
  data    = germut824,
  xvar    = "SBS2cat01",
  xlabels = lab_sbs2,
  xlabel  = "SBS2 > 0",
  tag     = ""
)
png("FigS9_fig_CE9_SBS2_latina748.png",
  width = 5*333,height = 5*333,res = 300,pointsize = 9)
plot(pJ)
dev.off()

summary(lm(CE9 ~ SBS2cat01 + Native_American + African+ TMB + dx_age + dataset2,data=df3))
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)    
#   (Intercept)      0.073463   0.019793    3.71  0.00022 ***
#   SBS2cat011       0.009669   0.007405    1.31  0.19208    
#   Native_American  0.071370   0.020541    3.47  0.00054 ***
#   African         -0.053293   0.048150   -1.11  0.26877    
#   TMB              0.004681   0.001069    4.38 0.000014 ***
#   dx_age          -0.000549   0.000336   -1.64  0.10222    
#   dataset2Inspire  0.008130   0.007027    1.16  0.24765    

############ TMB and PAM50 are extremely correlated, 
###so they might not be valid in the same model######################
kruskal.test(TMB ~ PAM50, data = df3)
# data:  TMB by PAM50
# Kruskal-Wallis chi-squared = 128, df = 4, p-value <2e-16
library(ggplot2)
df3t <-df3%>%filter(TMB <20)%>%droplevels()
df3t$PAM50 <-factor(df3t$PAM50, levels = c("Normal","LumA","LumB","Her2","Basal"))
# Boxplot
p <- ggplot(df3t, aes(x = PAM50, y = TMB, fill = PAM50)) +
  geom_boxplot(
    alpha = 0.6,outlier.shape = NA,width = 0.6) +
  geom_jitter(
    width = 0.15,alpha = 0.35,size = 1.2) +coord_cartesian(ylim = c(0, 15)) +
  labs(
    x = "PAM50 subtype",
    y = "Tumor Mutational Burden (TMB)",
    title = "TMB across PAM50 subtypes") +
  annotate("text",x = 3,
    y = max(df3$TMB, na.rm = TRUE) * 0.95,
    label = "Kruskal-Wallis p < 2 × 10???¹???",
    size = 4) +
  theme_classic() +
  theme(legend.position = "none",
    axis.text.x = element_text(
      angle = 0,hjust = 0.5,size = 11),
    axis.title = element_text(size = 12),
    plot.title = element_text(
      hjust = 0.5,face = "bold"))
plot(p)

############COH TE data analysis################### 
i1136.inspire.sn6$stage[is.na(i1136.inspire.sn6$stage)]<-'2'
log2te.intergenic <-i1136.inspire.sn6[,1:1539]%>%filter(!is.na(MLT1K_int))
log2te.intergenic$PAM50 <- factor(log2te.intergenic$PAM50, levels = c("LumA","Normal","LumB","Her2","Basal"))
sum(is.na(log2te.intergenic$stage))
sum(is.na(log2te.intergenic$dx_age))
####purity from RNAseq and purity.from somatic mutation
#correlation between two tumor purity variables and CE9 and CE10
library(Hmisc)
library(reshape2)
cor4 <-log2te.intergenic[,c("CE9", "CE10", "purity","purity.aff")]
colnames(cor4)[3:4]<-c("purity.somatic","purity.RNAseq")
colnames(cor4)
cor4 <- as.data.frame(cor4)

## ensure numeric
cor4[] <- lapply(cor4, as.numeric)

## remove NA
cor4 <- cor4[complete.cases(cor4), ]
cor_res <- rcorr(as.matrix(cor4), type = "spearman")

rho <- cor_res$r
pval <- cor_res$P
rho_df <- reshape2::melt(rho, varnames = c("Var1", "Var2"), value.name = "rho")
p_df   <- reshape2::melt(pval, varnames = c("Var1", "Var2"), value.name = "p_value")

cor_plot_df <- merge(rho_df, p_df, by = c("Var1", "Var2"))
cor_plot_df <- cor_plot_df %>%
  mutate(
    rho_label = sprintf("%.2f", rho),
    p_label = ifelse(p_value < 1e-3,
                     formatC(p_value, format = "e", digits = 1),
                     sprintf("%.3f", p_value)),
    label = paste0("rho=", rho_label, "\nP=", p_label)
  )
p_cor <- ggplot(cor_plot_df, aes(x = Var1, y = Var2, fill = rho)) +
  geom_tile(color = "white") +
  geom_text(aes(label = label), size = 4) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    limits = c(-1, 1),
    name = "Spearman\nrho"
  ) +
  theme_bw(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  labs(
    title = "Spearman correlation among CE and purity variables",
    x = "",
    y = ""
  )
png("Y:/ding/latina_BC/paper/paperwriting/cor.CE9.CE10.2purity2.png",
    width = 8*600, height = 6*600, res = 600, pointsize = 8)
p_cor
dev.off()
sum(is.na(log2te.intergenic$purity))
sum(is.na(log2te.intergenic$purity.aff))

###################association of TE with APOBEC3A/B##########
####TE ~ APOBEC deletion + IA + dx_age +factor(stage)+ TMB + PAM50 + tumor.purity####
dat <- log2te.intergenic
str.dat<-structure_df(dat)
te_cols <- colnames(dat)[488:1539]
length(te_cols)
# make sure variable types are correct
#dat$apobec3B.del.copy <- 2- as.numeric(dat$apobec3B.del.copy)
dat$IA   <- as.numeric(dat$Native_American)
dat$purity.aff  <- as.numeric(dat$purity.aff)
dat$purity  <- as.numeric(dat$purity)
dat$TMB               <- as.numeric(dat$TMB)
dat$PAM50             <- factor(dat$PAM50, levels = c("LumA","Normal","LumB","Her2","Basal"))
dat$dataset2             <- factor(dat$dataset2, levels = c("CLBCS", "Inspire"))
dat$stage <-factor(dat$stage)
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(scales)
})

############################################################
## 1. Core function: run TE ~ predictors for all TE
############################################################
run_all_te_lm <- function(data,
                          te_cols,
                          predictors,
                          fdr_method = "fdr") {
  
  run_one_te <- function(te_name, data, predictors) {
    rhs <- paste(predictors, collapse = " + ")
    fml <- as.formula(paste0("`", te_name, "` ~ ", rhs))
    
    fit <- lm(fml, data = data)
    sm  <- summary(fit)
    
    coef_tab <- as.data.frame(sm$coefficients)
    coef_tab$term <- rownames(coef_tab)
    rownames(coef_tab) <- NULL
    
    names(coef_tab) <- c("estimate", "std_error", "t_value", "p_value", "term")
    
    coef_tab$TE <- te_name
    coef_tab$N  <- nobs(fit)
    coef_tab$R2 <- sm$r.squared
    coef_tab$adj_R2 <- sm$adj.r.squared
    
    coef_tab <- coef_tab[, c("TE", "term", "estimate", "std_error", "t_value",
                             "p_value", "N", "R2", "adj_R2")]
    coef_tab
  }
  
  res_list <- lapply(te_cols, run_one_te, data = data, predictors = predictors)
  res_te <- do.call(rbind, res_list)
  
  res_te$FDR <- ave(
    res_te$p_value,
    res_te$term,
    FUN = function(x) p.adjust(x, method = fdr_method)
  )
  
  rownames(res_te) <- NULL
  res_te
}

############################################################
## 2. Wrapper: run 3 APOBEC models
##    - no purity
##    - RNAseq purity (purity.aff)
##    - somatic purity (purity)
############################################################
run_apobec_three_models <- function(data,
                                    te_col_range = 488:1539,
                                    te_annot = NULL,
                                    apobec_var = "apobec3B.del.copy",
                                    covars_base = c("IA", "TMB", "dx_age","stage","PAM50", "dataset2"),
                                    purity_rnaseq = "purity.aff",
                                    purity_somatic = "purity",
                                    fdr_method = "fdr") {
  
  dat <- as.data.frame(data)
  te_cols <- colnames(dat)[te_col_range]
  
  needed_vars <- unique(c(te_cols, apobec_var, covars_base, purity_rnaseq, purity_somatic))
  missing_vars <- setdiff(needed_vars, colnames(dat))
  if (length(missing_vars) > 0) {
    stop("These variables are missing from data: ",
         paste(missing_vars, collapse = ", "))
  }
  
  ## ensure variable types
  dat$dx_age <- as.numeric(as.character(dat$dx_age))
  dat[[apobec_var]] <- as.numeric(dat[[apobec_var]])
  if ("IA" %in% colnames(dat)) dat[["IA"]] <- as.numeric(dat[["IA"]])
  if ("TMB" %in% colnames(dat)) dat[["TMB"]] <- as.numeric(dat[["TMB"]])
  dat[[purity_rnaseq]] <- as.numeric(dat[[purity_rnaseq]])
  dat[[purity_somatic]] <- as.numeric(dat[[purity_somatic]])
  
  if ("PAM50" %in% colnames(dat)) {
    dat[["PAM50"]] <- factor(dat[["PAM50"]],
                             levels = c("LumA", "Normal", "LumB", "Her2", "Basal"))
  }
  
  ## 1) No purity
  pred_none <- c(apobec_var, covars_base)
  res_none <- run_all_te_lm(
    data = dat,
    te_cols = te_cols,
    predictors = pred_none,
    fdr_method = fdr_method
  )
  res_none <- subset(res_none, term == apobec_var)
  res_none$model <- "No purity"
  
  ## 2) RNAseq purity
  pred_rna <- c(apobec_var, purity_rnaseq, covars_base)
  res_rna <- run_all_te_lm(
    data = dat,
    te_cols = te_cols,
    predictors = pred_rna,
    fdr_method = fdr_method
  )
  res_rna <- subset(res_rna, term == apobec_var)
  res_rna$model <- "RNAseq purity"
  
  ## 3) Somatic purity
  pred_som <- c(apobec_var, purity_somatic, covars_base)
  res_som <- run_all_te_lm(
    data = dat,
    te_cols = te_cols,
    predictors = pred_som,
    fdr_method = fdr_method
  )
  res_som <- subset(res_som, term == apobec_var)
  res_som$model <- "Somatic purity"
  
  ## merge annotation
  if (!is.null(te_annot)) {
    res_none <- merge(res_none, te_annot, by.x = "TE", by.y = "repName", all.x = TRUE)
    res_rna  <- merge(res_rna,  te_annot, by.x = "TE", by.y = "repName", all.x = TRUE)
    res_som  <- merge(res_som,  te_annot, by.x = "TE", by.y = "repName", all.x = TRUE)
  }
  
  ## combine long table
  res_both <- bind_rows(res_none, res_rna, res_som)
  res_both$neglog10P <- -log10(res_both$p_value)
  
  # if ("repClass" %in% colnames(res_both)) {
  #   res_both$TE_class_group <- ifelse(
  #     res_both$repClass %in% c("DNA", "LINE", "LTR", "SINE", "SVA"),
  #     res_both$repClass,
  #     "Other"
  #   )
  # } else {
  #   res_both$TE_class_group <- "Other"
  # }
  if (all(c("repClass", "repFamily") %in% colnames(res_both))) {
    
    res_both$TE_class_group <- ifelse(
      res_both$repFamily == "SVA",
      "SVA",
      ifelse(
        res_both$repClass %in% c("DNA", "LINE", "LTR", "SINE"),
        res_both$repClass,
        "Other"
      )
    )
    
  } else {
    res_both$TE_class_group <- "Other"
  }
  
  res_both$TE_class_group <- factor(
    res_both$TE_class_group,
    levels = c("DNA", "LINE", "LTR", "SINE", "SVA", "Other")
  )
  
  ## comparison table across 3 models
  cmp <- Reduce(function(x, y) merge(x, y, by = "TE", all = TRUE), list(
    res_none[, c("TE", "estimate","t_value" ,  "p_value", "FDR")],
    res_rna[,  c("TE", "estimate","t_value" , "p_value", "FDR")],
    res_som[,  c("TE", "estimate","t_value" , "p_value", "FDR")]
  ))
  
  colnames(cmp) <- c(
    "TE",
    "estimate_noPurity", "t_value_noPurity","p_value_noPurity", "FDR_noPurity",
    "estimate_rnaPurity", "t_value_rnaPurity","p_value_rnaPurity", "FDR_rnaPurity",
    "estimate_somaticPurity", "t_value_somaticPurity","p_value_somaticPurity", "FDR_somaticPurity"
  )
  
  ## effect-size change summaries
  cmp$delta_rna_vs_none <- cmp$estimate_rnaPurity - cmp$estimate_noPurity
  cmp$delta_som_vs_none <- cmp$estimate_somaticPurity - cmp$estimate_noPurity
  cmp$delta_som_vs_rna  <- cmp$estimate_somaticPurity - cmp$estimate_rnaPurity
  
  cmp$max_abs_delta <- apply(
    cbind(abs(cmp$delta_rna_vs_none),
          abs(cmp$delta_som_vs_none),
          abs(cmp$delta_som_vs_rna)),
    1, max, na.rm = TRUE
  )
  
  if (!is.null(te_annot)) {
    cmp <- merge(cmp, te_annot, by.x = "TE", by.y = "repName", all.x = TRUE)
  }
  
  list(
    res_no_purity = res_none,
    res_rna_purity = res_rna,
    res_somatic_purity = res_som,
    res_both = res_both,
    compare_table = cmp
  )
}

############################################################
## 3. Export APOBEC deletion association tables
############################################################
#  export_apobec_three_models <- function(res_obj,
#     out_prefix = "Y:/ding/latina_BC/paper/paperwriting/res.te.intergenic.apo") {
# #   
# #write.csv(res_obj$res_no_purity,
#              paste0(out_prefix, ".no_purity.csv"),
#              row.names = FALSE)
# #   
# #write.csv(res_obj$res_rna_purity,
#              paste0(out_prefix, ".rna_purity.csv"),
#              row.names = FALSE)
# #   
# #write.csv(res_obj$res_somatic_purity,
#              paste0(out_prefix, ".somatic_purity.csv"),
#              row.names = FALSE)
# #   
# ###write.csv(res_obj$compare_table,
#              paste0(out_prefix, ".compare_3models.csv"),
#              row.names = FALSE)
#  }

############################################################
## 4. 3-panel volcano plot
############################################################
make_apobec_three_panel_volcano <- function(res_obj,
                                            n_label = 5,
                                            p_cutoff = 0.05) {
  
  res_both <- as.data.frame(res_obj$res_both)
  cmp <- as.data.frame(res_obj$compare_table)
  
  ## choose labels:
  ## top TE with largest coefficient changes,
  ## among TE nominally significant in at least one model
  keep <- (cmp$p_value_noPurity < p_cutoff) |
    (cmp$p_value_rnaPurity < p_cutoff) |
    (cmp$p_value_somaticPurity < p_cutoff)
  
  cmp2 <- cmp[keep, , drop = FALSE]
  cmp2 <- cmp2[order(-cmp2$max_abs_delta), ]
  
  lab_te <- head(cmp2$TE, n_label)
  lab_df <- subset(res_both, TE %in% lab_te)
  
  p_breaks <- c(1.30103, 2, 3, 4)
  p_labels <- c("0.05", "0.01", "0.001", "0.0001")
  
  ggplot(res_both, aes(x = estimate, y = neglog10P, color = TE_class_group)) +
    geom_point(alpha = 0.8, size = 2) +
    geom_hline(yintercept = -log10(0.05), linetype = 2, color = "gray50") +
    geom_vline(xintercept = 0, linetype = 2, color = "gray50") +
    geom_text_repel(
      data = lab_df,
      aes(label = TE),
      size = 3.6,
      max.overlaps = Inf,
      box.padding = 0.35,
      point.padding = 0.25,
      segment.color = "gray40",
      show.legend = FALSE
    ) +
    scale_color_manual(values = c(
      "DNA"   = "magenta",
      "LINE"  = "royalblue",
      "LTR"   = "black",
      "SINE"  = "brown4",
      "SVA"   = "green",
      "Other" = "gray70"
    )) +
    scale_y_continuous(breaks = p_breaks, labels = p_labels) +
    facet_wrap(~ model, nrow = 1) +
    theme_bw(base_size = 15) +
    theme(
      legend.position = c(0.06, 0.88),
      legend.justification = c(0, 1),
      legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
      strip.background = element_rect(fill = "gray95"),
      strip.text = element_text(face = "bold")
    ) +
    labs(
      title = "Associationof APOBEC3A/B deletion with 1052 TE by TE ~ APOBEC3A/B + covariates",
      subtitle = paste0("Labels = top ", n_label,
                        " TE with largest APOBEC estimate changes across 3 models; nominal P < ", p_cutoff),
      x = "Regression estimate for APOBEC3A/B deletion",
      y = expression(-log[10](italic(P))),
      color = "TE class"
    )
}

############################################################
## 5. Run everything
############################################################
# sum(is.na(log2te.intergenic$purity))
# dat <- log2te.intergenic
#%>%filter(!is.na(purity))
out_apo3 <- run_apobec_three_models(
  data = dat,
  te_col_range = 488:1539,
  te_annot = te_subfam,
  apobec_var = "apobec3B.del.copy",
  covars_base = c("IA", "TMB","stage","dx_age", "PAM50","dataset2"),
  purity_rnaseq = "purity.aff",
  purity_somatic = "purity",
  fdr_method = "fdr"
)

# ############################################################
# ## 6. Export data frames
# ############################################################
# export_apobec_three_models(
#    res_obj = out_apo3,
#    out_prefix = "Y:/ding/latina_BC/paper/paperwriting/res.te.intergenic.apo1113"
#  )

############################################################
## 7. Make and save 3-panel volcano plot
############################################################
p_volcano3 <- make_apobec_three_panel_volcano(
  res_obj = out_apo3,
  n_label = 5,
  p_cutoff = 0.05
)

# png("Y:/ding/latina_BC/paper/paperwriting/Figure_TE_APOBEC_volcano_3panel1023.png",
#     width = 22*600, height = 8*600, res = 600, pointsize = 8)
# print(p_volcano3)
# dev.off()
#p_volcano3

ggsave(
  "Y:/ding/latina_BC/paper/paperwriting/Figure_TE_APOBEC_volcano_3panel1113.png",
  p_volcano3,
  width = 22, height = 8, units = "in", dpi = 600, bg = "white"
)
table(out_apo3$res_both$TE_class_group, useNA = "ifany")

sum(is.na(out_apo3$res_both$repClass))

unique(
  out_apo3$res_both[
    out_apo3$res_both$TE_class_group == "Other",
    c("TE", "repFamily", "repClass")
  ]
)
apo.somatic.purity<-out_apo3$res_somatic_purity
apo.rna.purity<-out_apo3$res_rna_purity
apo.no.purity<-out_apo3$res_no_purity
summary(lm(L1P3b ~apobec3B.del.copy  + purity + IA + TMB + PAM50 +dx_age + stage+ dataset2, data=dat ))

##covariates:"IA", "TMB", "PAM50","dataset2"
#write.csv(apo.no.purity,"association_APOBECdel_TE_no.purity.csv", row.names = F)
sum(apo.somatic.purity$p_value< 0.05)
sum(apo.no.purity$p_value< 0.05)
sum(apo.rna.purity$p_value< 0.05)

library(fgsea)
enrich.fgsea <-function(dat){
  res <- dat
  ann <- te_subfam[match(res$TE, te_subfam$repName), ]
  
  # ranked statistic
  stats <- res$t_value
  names(stats) <- res$TE
  stats <- sort(stats, decreasing = TRUE)
  
  pathways <- list(
    LTR = ann$repName[ann$repClass == "LTR"],
    LINE = ann$repName[ann$repClass == "LINE"],
    SINE = ann$repName[ann$repClass == "SINE"],
    DNA = ann$repName[ann$repClass == "DNA"]
    #ERV = ann$repName[ann$repFamily %in% c("ERV1", "ERVK", "ERVL", "ERVL-MaLR")]
  )
  enrich <-fgsea(pathways = pathways, stats = stats, nperm = 10000)
  enrich[order(pval)]
}
enrich.TE_Apo <-enrich.fgsea(dat=apo.no.purity)
enrich.TE_Apo
#       pathway   pval  padj    ES   NES nMoreExtreme  size
# <char>  <num>  <num> <num> <num>        <num> <int>
#   1:     LTR 0.0001 0.0004 0.383 1.356            0   578
#   2:     DNA 0.0395 0.0790 0.345 1.205          394   237
#   3:    SINE 0.9997 1.0000 0.112 0.362         9985    60
#   4:    LINE 1.0000 1.0000 0.110 0.380        10000   171

#LTR elements cluster near the top of the ranking
#Many LTR/ERV elements show modestly positive association with APOBEC deletion.
#Even if each individual TE is weak, consistent small shifts across hundreds of 
#elements become highly significant at the pathway level.
#strong LTR enrichment suggested many small consistent effects
#APOBEC deletion does not strongly affect individual TE,but shifts the overall LTR landscape.

###########select TE but no penalty for 5 covarites 
run_lasso_CE10_adjustTE_cvR2 <- function(
    data,
    te_cols = 488:1539,
    outcome = "CE10",
    covariates = c("purity", "IA", "TMB", "dx_age","stage","PAM50", "dataset2"),
    alpha_grid = 1,
    nfolds = 10,
    seed = 1,
    standardize = TRUE
) {
  
  dat <- as.data.frame(data)
  
  ## 1. Check required variables
  needed <- c(outcome, covariates)
  
  missing_needed <- setdiff(needed, colnames(dat))
  
  if (length(missing_needed) > 0) {
    stop("Missing variables: ",
         paste(missing_needed, collapse = ", "))
  }
  
  ## 2. Identify TE variables from original data
  if (any(te_cols < 1 | te_cols > ncol(dat))) {
    stop("Some te_cols are out of range.")
  }
  
  te_names <- colnames(dat)[te_cols]
  
  if (anyDuplicated(te_names)) {
    stop("Duplicated TE column names detected.")
  }
  
  ## 3. Keep required columns
  use_cols <- unique(c(outcome, covariates, te_names))
  
  dat <- dat[, use_cols, drop = FALSE]
  
  ## 4. Convert outcome to numeric
  dat[[outcome]] <- as.numeric(as.character(dat[[outcome]]))
  
  ## 5. Convert continuous covariates to numeric
  numeric_covariates <- c("purity", "IA", "TMB")
  
  for (v in intersect(numeric_covariates, covariates)) {
    dat[[v]] <- as.numeric(as.character(dat[[v]]))
  }
  
  ## 6. Convert categorical covariates to factors
  categorical_covariates <- c(
    "PAM50", "dataset2", "stage", "race"
  )
  
  for (v in intersect(categorical_covariates, covariates)) {
    dat[[v]] <- factor(dat[[v]])
  }
  
  ## Check dataset2
  if ("dataset2" %in% covariates) {
    cat("\nDataset2 distribution:\n")
    print(table(dat$dataset2, useNA = "ifany"))
  }
  
  ## 7. Convert TE variables to numeric
  for (v in te_names) {
    dat[[v]] <- as.numeric(as.character(dat[[v]]))
  }
  
  ## 8. Complete-case analysis
  dat <- dat[complete.cases(dat), , drop = FALSE]
  
  cat("\nNumber of complete samples:", nrow(dat), "\n")
  
  if (nrow(dat) == 0) {
    stop("No complete samples remain.")
  }
  
  y <- dat[[outcome]]
  
  if (length(unique(y)) < 2) {
    stop("Outcome is constant after data cleaning.")
  }
  
  if (any(!is.finite(y))) {
    stop("Outcome contains non-finite values.")
  }
  
  cat("Outcome range:", range(y), "\n")
  cat("Number of unique outcome values:",
      length(unique(y)), "\n")
  
  ## 9. Create TE matrix
  X_te <- as.matrix(dat[, te_names, drop = FALSE])
  
  storage.mode(X_te) <- "numeric"
  
  if (any(!is.finite(X_te))) {
    stop("TE matrix contains non-finite values.")
  }
  
  ## 10. Create covariate design matrix
  cov_form <- as.formula(
    paste("~", paste(covariates, collapse = " + "))
  )
  
  X_cov <- model.matrix(cov_form, data = dat)
  
  ## Remove intercept
  X_cov <- X_cov[
    , colnames(X_cov) != "(Intercept)",
    drop = FALSE
  ]
  
  ## 11. Combine covariates and TE variables
  X <- cbind(X_cov, X_te)
  
  storage.mode(X) <- "numeric"
  
  ## 12. Penalty factors
  ## Covariates: penalty = 0
  ## TE variables: penalty = 1
  
  penalty_factor <- c(
    rep(0, ncol(X_cov)),
    rep(1, ncol(X_te))
  )
  
  cat("\nNumber of samples:", nrow(X), "\n")
  cat("Number of unpenalized covariate columns:",
      ncol(X_cov), "\n")
  cat("Number of penalized TE variables:",
      ncol(X_te), "\n")
  
  ## 13. Cross-validation
  set.seed(seed)
  
  ## Same folds for all alpha values
  foldid <- sample(
    rep(1:nfolds, length.out = nrow(X))
  )
  
  cv_list <- lapply(alpha_grid, function(a) {
    
    cvfit <- cv.glmnet(
      x = X,
      y = y,
      alpha = a,
      family = "gaussian",
      nfolds = nfolds,
      foldid = foldid,
      standardize = standardize,
      penalty.factor = penalty_factor,
      keep = TRUE
    )
    
    ## Locate selected lambdas
    i_min <- which.min(
      abs(cvfit$lambda - cvfit$lambda.min)
    )
    
    i_1se <- which.min(
      abs(cvfit$lambda - cvfit$lambda.1se)
    )
    
    ## Out-of-fold predictions
    pred_min_cv <- cvfit$fit.preval[, i_min]
    pred_1se_cv <- cvfit$fit.preval[, i_1se]
    
    ## Calculate CV R2
    calc_cv_r2 <- function(pred, observed) {
      
      valid <- is.finite(pred)
      
      if (!any(valid)) return(NA_real_)
      
      sst <- sum(
        (observed[valid] - mean(observed))^2
      )
      
      sse <- sum(
        (observed[valid] - pred[valid])^2
      )
      
      1 - sse / sst
    }
    
    cv_r2_min <- calc_cv_r2(pred_min_cv, y)
    cv_r2_1se <- calc_cv_r2(pred_1se_cv, y)
    
    ## Full-data coefficients at lambda.min
    coef_min <- as.matrix(
      coef(cvfit, s = "lambda.min")
    )
    
    ## Full-data coefficients at lambda.1se
    coef_1se <- as.matrix(
      coef(cvfit, s = "lambda.1se")
    )
    
    ## Extract nonzero coefficients
    coef_min_df <- data.frame(
      feature = rownames(coef_min),
      coefficient = as.numeric(coef_min[, 1])
    )
    
    coef_min_df <- subset(
      coef_min_df,
      coefficient != 0
    )
    
    coef_1se_df <- data.frame(
      feature = rownames(coef_1se),
      coefficient = as.numeric(coef_1se[, 1])
    )
    
    coef_1se_df <- subset(
      coef_1se_df,
      coefficient != 0
    )
    
    ## Separate TE and covariate coefficients
    te_min_df <- subset(
      coef_min_df,
      feature %in% te_names
    )
    
    te_1se_df <- subset(
      coef_1se_df,
      feature %in% te_names
    )
    
    cov_min_df <- subset(
      coef_min_df,
      feature %in% colnames(X_cov)
    )
    
    cov_1se_df <- subset(
      coef_1se_df,
      feature %in% colnames(X_cov)
    )
    
    ## Return results
    list(
      alpha = a,
      cvfit = cvfit,
      cvm_min = min(cvfit$cvm),
      lambda.min = cvfit$lambda.min,
      lambda.1se = cvfit$lambda.1se,
      CV_R2_min = cv_r2_min,
      CV_R2_1se = cv_r2_1se,
      coef_min_df = coef_min_df,
      coef_1se_df = coef_1se_df,
      te_min_df = te_min_df,
      te_1se_df = te_1se_df,
      cov_min_df = cov_min_df,
      cov_1se_df = cov_1se_df
    )
  })
  
  ## 14. Summarize alpha results
  cv_summary <- data.frame(
    alpha = sapply(cv_list, `[[`, "alpha"),
    cvm_min = sapply(cv_list, `[[`, "cvm_min"),
    lambda.min = sapply(cv_list, `[[`, "lambda.min"),
    lambda.1se = sapply(cv_list, `[[`, "lambda.1se"),
    CV_R2_min = sapply(cv_list, `[[`, "CV_R2_min"),
    CV_R2_1se = sapply(cv_list, `[[`, "CV_R2_1se")
  )
  
  ## 15. Select best alpha
  best_idx <- which.min(cv_summary$cvm_min)
  
  best <- cv_list[[best_idx]]
  
  ## 16. Return final results
  return(list(
    cv_summary = cv_summary,
    best_alpha = best$alpha,
    best_lambda_min = best$lambda.min,
    best_lambda_1se = best$lambda.1se,
    best_model = best$cvfit,
    
    nonzero_coef_lambda_min = best$coef_min_df,
    nonzero_coef_lambda_1se = best$coef_1se_df,
    
    nonzero_TE_lambda_min = best$te_min_df,
    nonzero_TE_lambda_1se = best$te_1se_df,
    
    covariate_coef_lambda_min = best$cov_min_df,
    covariate_coef_lambda_1se = best$cov_1se_df,
    
    covariates = covariates,
    te_names = te_names,
    
    n_TE_lambda_min = nrow(best$te_min_df),
    n_TE_lambda_1se = nrow(best$te_1se_df),
    
    n_samples = nrow(X),
    n_covariate_columns = ncol(X_cov)
  ))
}
library(glmnet)
enet_lasso2 <- run_lasso_CE10_adjustTE_cvR2(
  data = dat,
  te_cols = 488:1539,
  outcome = "CE10",
  covariates = c(
    "purity", "IA", "TMB","dx_age","stage", "PAM50", "dataset2"
  ),
  alpha_grid = 1,
  nfolds = 10,
  seed = 1
)

# CV performance
enet_lasso2$cv_summary

# Number of selected TEs
enet_lasso2$n_TE_lambda_min
enet_lasso2$n_TE_lambda_1se

# Selected TEs using lambda.min
head(enet_lasso2$nonzero_TE_lambda_min)

# Selected TEs using lambda.1se
head(enet_lasso2$nonzero_TE_lambda_1se)
coeff124 <-as.data.frame(enet_lasso2$nonzero_TE_lambda_1se)
# Unpenalized covariate coefficients
enet_lasso2$covariate_coef_lambda_min

"After adjustment for tumor purity, IA ancestry,dx_age,stage, TMB, PAM50 subtype, and study dataset,
LASSO regression selected 124 TE features from the 1,052 candidate TEs 
using the 1-SE criterion. The model achieved a cross-validated R² of 0.633."

#One important distinction: these are selected predictors, not necessarily 124 
# statistically significant TEs. LASSO variable selection does not provide conventional
# p-values.
# CV performance
enet_lasso2$cv_summary

#The 1-SE model selected 124 TEs instead of 192, while its cross-validated R² decreased
# only slightly, from 0.652 to 0.633.

#This means that, relative to predicting every sample using the overall mean CE10,
#your model reduced the out-of-fold prediction sum of squared errors by 
#approximately 64.7%.

#Important: This does not necessarily mean that the model explains 63.2% of 
#the biological variation in CE10.
#It is a measure of out-of-sample predictive performance.

# "To identify TE features associated with CE10 while adjusting for tumor purity, 
# IA ancestry, TMB, PAM50 subtype, and study dataset, we applied LASSO regression 
# with 10-fold cross-validation. We used the 1-SE criterion to select the penalty
# parameter, favoring a more parsimonious model. This approach selected 124 of the
# 1,052 candidate TE features, with a cross-validated R² of 0.632."

# In the LASSO analysis, cross-validated R² (CV R²) measures how well the model predicts
# CE10 in samples that were not used to fit the model.
# It is different from the ordinary R² calculated from the training data.
# 
# This suggests that the 1-SE model provides a more parsimonious model with relatively 
# little loss in predictive performance.

# ####extract selected TE at lambda.1se and build TE score
get_selected_te_signature <- function(lasso_obj,
                                      data,
                                      s = c("lambda.1se", "lambda.min"),
                                      id_col = "Tumor_Sample_Barcode") {
  
  s <- match.arg(s)
  
  coef_df <- switch(
    s,
    "lambda.1se" = lasso_obj$nonzero_coef_lambda_1se,
    "lambda.min" = lasso_obj$nonzero_coef_lambda_min
  )
  
  te_names <- lasso_obj$te_names
  te_df <- subset(coef_df, feature %in% te_names)
  
  if (nrow(te_df) == 0) {
    warning("No TE selected at ", s)
    return(list(
      te_coef_df = te_df,
      te_score = NULL
    ))
  }
  
  ## sort by absolute coefficient size
  te_df <- te_df[
    order(abs(te_df$coefficient), decreasing = TRUE),
    ,
    drop = FALSE
  ]
  
  beta_te <- te_df$coefficient
  names(beta_te) <- te_df$feature
  
  dat <- as.data.frame(data)
  
  ## check sample ID column
  if (!id_col %in% colnames(dat)) {
    stop("Sample ID column '", id_col, "' is not found in data.")
  }
  
  ## check selected TE variables
  miss <- setdiff(names(beta_te), colnames(dat))
  
  if (length(miss) > 0) {
    stop(
      "These selected TE are missing from data: ",
      paste(miss, collapse = ", ")
    )
  }
  
  ## safe numeric conversion
  for (v in names(beta_te)) {
    if (is.factor(dat[[v]])) {
      dat[[v]] <- as.numeric(as.character(dat[[v]]))
    } else {
      dat[[v]] <- as.numeric(dat[[v]])
    }
  }
  
  if (anyNA(dat[, names(beta_te), drop = FALSE])) {
    warning(
      "Selected TE matrix contains missing values; ",
      "TE score will be NA for affected rows."
    )
  }
  
  X_te <- as.matrix(
    dat[, names(beta_te), drop = FALSE]
  )
  
  storage.mode(X_te) <- "numeric"
  
  te_score_vec <- drop(X_te %*% beta_te)
  
  ## create TE score dataframe WITH real sample ID
  te_score <- data.frame(
    Tumor_Sample_Barcode = dat[[id_col]],
    te124score = te_score_vec,
    stringsAsFactors = FALSE
  )
  
  list(
    te_coef_df = te_df,
    te_score = te_score
  )
}
sig124 <- get_selected_te_signature(
  lasso_obj = enet_lasso2,
  data = dat,
  s = "lambda.1se")

length(sig124$te_score)
nrow(sig124$te_coef_df)
head(sig124$te_coef_df)
sig124df <-as.data.frame(sig124$te_coef_df)
#write.csv(sig124df,"sig124df.csv",row.names = F)
length(sig124$te_score)
nrow(dat)

te124score <-as.data.frame(sig124$te_score)

log2te.intergenic.score <-get.row.name(merge(te124score,dat, by="Tumor_Sample_Barcode" ))
dim(log2te.intergenic.score)
summary(lm(te124score ~ apobec3B.del.copy, data =log2te.intergenic.score))
summary(lm(te124score ~ apobec3B.del.copy + IA + TMB  + dx_age + stage + dataset2, data =log2te.intergenic.score))
# Coefficients:
#                      Estimate Std. Error  t value Pr(>|t|)    
# (Intercept)        0.092353   0.015569    5.93   4.8e-09 ***
# apobec3B.del.copy  0.010711   0.004169    2.57    0.010 *  
# IA                 0.038487   0.015621    2.46    0.014 *  
# TMB                0.000833   0.000792    1.05    0.294    
# dx_age             0.000252   0.000257    0.98    0.328    
# stage2             0.001119   0.006123    0.18    0.855    
# stage3             0.009099   0.007739    1.18    0.240    
# stage4            -0.015674   0.011822   -1.33    0.185    
# dataset2Inspire    0.013682   0.005313    2.58    0.010 *
summary(lm(te124score ~ apobec3B.del.copy + IA + TMB  + dx_age + stage + PAM50 + dataset2, data =log2te.intergenic.score))
# Call:
#   lm(formula = te124score ~ apobec3B.del.copy + IA + TMB + dx_age + 
#        stage + PAM50 + dataset2, data = log2te.intergenic.score)
# 
# Residuals:
#   Min       1Q   Median       3Q      Max 
# -0.12121 -0.04505 -0.00961  0.03610  0.24580 
# 
# Coefficients:
#                    Estimate  Std.Error  t value Pr(>|t|)    
# (Intercept)        0.086831   0.015293    5.68  2.1e-08 ***
# apobec3B.del.copy  0.009633   0.004010    2.40  0.01658 *  
# IA                 0.034611   0.014984    2.31  0.02120 *  
# TMB                0.000226   0.000777    0.29  0.77104    
# dx_age             0.000263   0.000248    1.06  0.28945    
# stage2            -0.003812   0.005972   -0.64  0.52348    
# stage3             0.002672   0.007539    0.35  0.72316    
# stage4            -0.020614   0.011440   -1.80  0.07201 .  
# PAM50Normal        0.058969   0.011502    5.13  3.9e-07 ***
# PAM50LumB          0.002857   0.006324    0.45  0.65155    
# PAM50Her2          0.049243   0.008274    5.95  4.3e-09 ***
# PAM50Basal         0.027323   0.007913    3.45  0.00059 ***
# dataset2Inspire    0.008695   0.005142    1.69  0.09128 .  
log2te.intergenic.score$deletion.copy <-factor(log2te.intergenic.score$apobec3B.del.copy) 
log2te.intergenic.score<-log2te.intergenic.score%>%filter(!is.na(apobec3B.del.copy))

tescore.apo <- make_panel(log2te.intergenic.score, "deletion.copy", "te124score", tag = "H",
                          show_xlab = TRUE, xlab_txt = "Copy of APOBEC3A/B deletion", ylab_txt = "CE10-predictive TE score")
png("Y:/ding/latina_BC/paper/paperwriting/Figure_TEscore.apo1202.png",
    width = 6*600, height = 6*600, res = 600, pointsize = 8)
print(tescore.apo)
dev.off()

###how much variance explained by covariates
run_lm_cv <- function(data,
                      outcome = "CE10",
                      covariates = c("purity", "IA", "TMB", "PAM50", "dataset2"),
                      nfolds = 10,
                      seed = 1) {
  
  dat <- as.data.frame(data)
  dat <- dat[, c(outcome, covariates), drop = FALSE]
  
  dat <- dat[complete.cases(dat), , drop = FALSE]
  
  set.seed(seed)
  folds <- sample(rep(1:nfolds, length.out = nrow(dat)))
  
  y <- dat[[outcome]]
  y_pred <- rep(NA, length(y))
  
  for (k in 1:nfolds) {
    train <- dat[folds != k, ]
    test  <- dat[folds == k, ]
    
    fit <- lm(
      as.formula(paste(outcome, "~", paste(covariates, collapse = " + "))),
      data = train
    )
    
    y_pred[folds == k] <- predict(fit, newdata = test)
  }
  
  sst <- sum((y - mean(y))^2)
  sse <- sum((y - y_pred)^2)
  
  cv_r2 <- 1 - sse / sst
  
  return(cv_r2)
}

cov_r2 <- run_lm_cv(
  data = dat,
  outcome = "CE10",
  covariates = c("purity", "IA", "TMB", "PAM50","dataset2")
)
cov_r2  #[1] 0.148
# A covariate-only model including purity, IA, TMB, PAM50 and dataset2  explained 14.8% of the variance in CE10.
# Incorporating TE expression increased the cross-validated R² to 64.7%, corresponding to an additional 50.8% of variance explained.
# These results indicate that TE expression captures the majority of the predictive signal for CE10 beyond established covariates.

# ####variance decomposition
# 
# variance_decomp_selectedTE_current <- function(
#     data,
#     lasso_obj,
#     outcome = "CE10",
#     covariates = c("purity", "IA", "TMB", "PAM50", "dataset2"),
#     s = c("lambda.1se", "lambda.min"),
#     use_te_score = TRUE) {
#   
#   s <- match.arg(s)
#   dat <- as.data.frame(data)
#   
#   ## 1. Check required variables
#   needed <- c(outcome, covariates)
#   missing_needed <- setdiff(needed, colnames(dat))
#   
#   if (length(missing_needed) > 0) {
#     stop("Missing variables: ",
#          paste(missing_needed, collapse = ", "))
#   }
#   
#   ## 2. Convert outcome to numeric
#   dat[[outcome]] <- as.numeric(as.character(dat[[outcome]]))
#   
#   ## 3. Correct covariate types
#   numeric_covariates <- intersect(
#     c("purity", "purity.aff", "IA", "TMB",
#       "Native_American", "immune", "estimate"),
#     covariates
#   )
#   
#   categorical_covariates <- intersect(
#     c("PAM50", "stage", "race", "dataset2"),
#     covariates
#   )
#   
#   for (v in numeric_covariates) {
#     dat[[v]] <- as.numeric(as.character(dat[[v]]))
#   }
#   
#   for (v in categorical_covariates) {
#     dat[[v]] <- factor(dat[[v]])
#   }
#   
#   ## 4. Get selected TE coefficients
#   coef_df <- switch(
#     s,
#     "lambda.1se" = lasso_obj$nonzero_coef_lambda_1se,
#     "lambda.min" = lasso_obj$nonzero_coef_lambda_min
#   )
#   
#   if (is.null(coef_df) || nrow(coef_df) == 0) {
#     stop("No selected coefficients found for ", s)
#   }
#   
#   te_names_all <- lasso_obj$te_names
#   
#   te_df <- coef_df[
#     coef_df$feature %in% te_names_all,
#     ,
#     drop = FALSE
#   ]
#   
#   if (nrow(te_df) == 0) {
#     stop("No TE selected at ", s)
#   }
#   
#   ## Check TE columns
#   missing_TE <- setdiff(te_df$feature, colnames(dat))
#   
#   if (length(missing_TE) > 0) {
#     stop("Selected TE columns missing from data: ",
#          paste(missing_TE, collapse = ", "))
#   }
#   
#   ## Convert coefficients to numeric
#   te_df$coefficient <- as.numeric(
#     as.character(te_df$coefficient)
#   )
#   
#   ## Remove invalid coefficients
#   te_df <- te_df[
#     is.finite(te_df$coefficient),
#     ,
#     drop = FALSE
#   ]
#   
#   if (nrow(te_df) == 0) {
#     stop("No valid TE coefficients.")
#   }
#   
#   ## 5. Keep complete cases
#   needed2 <- unique(c(outcome, covariates, te_df$feature))
#   
#   dat2 <- dat[, needed2, drop = FALSE]
#   dat2 <- dat2[complete.cases(dat2), , drop = FALSE]
#   
#   if (nrow(dat2) < 2) {
#     stop("Too few complete samples after filtering. ",
#          "Check missing values and variable types.")
#   }
#   
#   ## 6. Convert selected TE variables to numeric
#   for (v in te_df$feature) {
#     dat2[[v]] <- as.numeric(as.character(dat2[[v]]))
#   }
#   
#   ## Remove any rows with non-finite values
#   valid_rows <- complete.cases(dat2) &
#     apply(
#       dat2[, c(outcome, te_df$feature), drop = FALSE],
#       1,
#       function(x) all(is.finite(as.numeric(as.character(x))))
#     )
#   
#   dat2 <- dat2[valid_rows, , drop = FALSE]
#   
#   if (nrow(dat2) < 2) {
#     stop("Too few valid samples after TE conversion.")
#   }
#   
#   y <- dat2[[outcome]]
#   
#   if (length(unique(y)) < 2) {
#     stop("Outcome has no variation.")
#   }
#   
#   ## 7. Covariate matrix
#   X_cov <- model.matrix(
#     as.formula(
#       paste("~", paste(covariates, collapse = " + "))
#     ),
#     data = dat2
#   )[, -1, drop = FALSE]
#   
#   ## 8. Selected TE block
#   X_te_block <- as.matrix(
#     dat2[, te_df$feature, drop = FALSE]
#   )
#   
#   storage.mode(X_te_block) <- "numeric"
#   
#   ## 9. R-squared function
#   get_r2 <- function(y, X) {
#     
#     X1 <- cbind(Intercept = 1, X)
#     
#     fit <- lm.fit(x = X1, y = y)
#     
#     yhat <- drop(X1 %*% fit$coefficients)
#     
#     sse <- sum((y - yhat)^2)
#     sst <- sum((y - mean(y))^2)
#     
#     1 - sse / sst
#   }
#   
#   ## 10. Construct weighted TE score or full TE block
#   if (use_te_score) {
#     
#     beta_te <- te_df$coefficient
#     names(beta_te) <- te_df$feature
#     
#     te_score <- drop(
#       X_te_block[, names(beta_te), drop = FALSE] %*% beta_te
#     )
#     
#     X_te <- matrix(te_score, ncol = 1)
#     colnames(X_te) <- "TE_score"
#     
#     te_representation <- "TE_score"
#     
#   } else {
#     
#     X_te <- X_te_block
#     
#     te_representation <- "selected_TE_block"
#   }
#   
#   ## 11. In-sample variance decomposition
#   r2_cov <- get_r2(y, X_cov)
#   r2_te <- get_r2(y, X_te)
#   r2_full <- get_r2(y, cbind(X_cov, X_te))
#   
#   unique_te <- r2_full - r2_cov
#   unique_cov <- r2_full - r2_te
#   shared <- r2_cov + r2_te - r2_full
#   
#   summary_df <- data.frame(
#     component = c(
#       "Covariate_only",
#       "TE_only",
#       "Covariate_plus_TE",
#       "Unique_TE",
#       "Unique_covariates",
#       "Shared"
#     ),
#     value = c(
#       r2_cov,
#       r2_te,
#       r2_full,
#       unique_te,
#       unique_cov,
#       shared
#     )
#   )
#   
#   ## 12. Return results
#   list(
#     s = s,
#     te_representation = te_representation,
#     n_samples = nrow(dat2),
#     n_selected_TE = nrow(te_df),
#     selected_TE = te_df,
#     summary = summary_df,
#     R2_covariate_only = r2_cov,
#     R2_TE_only = r2_te,
#     R2_covariate_plus_TE = r2_full,
#     unique_TE = unique_te,
#     unique_covariates = unique_cov,
#     shared = shared
#   )
# }
# 
# vp_te124_score <- variance_decomp_selectedTE_current(
#   data = dat,
#   lasso_obj = enet_lasso2,
#   outcome = "CE10",
#   covariates = c("purity", "IA", "TMB", "PAM50", "dataset2"),
#   s = "lambda.1se",
#   use_te_score = TRUE
# )
# 
# # View results
# vp_te124_score$n_samples
# vp_te124_score$n_selected_TE
# vp_te124_score$summary
# ###how much variance is explained by the selected 124 TE as separate predictors.
# vp_te124_block <- variance_decomp_selectedTE_current(
#   data = dat,
#   lasso_obj = enet_lasso2,
#   outcome = "CE10",
#   covariates = c("purity", "IA", "TMB", "PAM50","dataset2"),
#   s = "lambda.1se",
#   use_te_score = FALSE
# )
# vp_te124_block$summary
# 
# ##plot
# plot_variance_decomp <- function(vp_out, title = "Variance decomposition") {
#   ggplot(vp_out$summary, aes(x = component, y = value)) +
#     geom_col(width = 0.75) +
#     theme_bw(base_size = 14) +
#     theme(axis.text.x = element_text(angle = 35, hjust = 1)) +
#     labs(
#       title = title,
#       x = NULL,
#       y = expression(R^2)
#     )
# }
# #use_te_score = TRUE
# # simpler, closer to your panel G score concept, more interpretable
# # usually lower R square than the full TE block
# p_vp_score <- plot_variance_decomp(
#   vp_te124_score,
#   title = "Variance decomposition: CE10-predictive TE score"
# )
# 
# p_vp_block <- plot_variance_decomp(
#   vp_te124_block,
#   title = "Variance decomposition using selected 115-TE block"
# )
# png("Y:/ding/latina_BC/paper/paperwriting/variance_TEscore1113.png",
#     width = 6*600, height = 4*600, res = 600, pointsize = 8)
# p_vp_score ###
# dev.off()
# # to determine how much variation in CE10 is associated with the weighted score constructed from the 124 selected TEs.
# # 
# The decomposition is:
#   Component	Interpretation
# Covariate only	R² explained by purity, IA, TMB, PAM50, and dataset2
# TE only	R² explained by the weighted 124-TE score alone
# Covariate + TE	R² explained by all covariates and the TE score
# Unique TE	Additional R² contributed by the TE score beyond covariates
# Unique covariates	Additional R² contributed by covariates beyond the TE score
# Shared	Overlapping explained variation
# 
# One important distinction: This function calculates an in-sample R² decomposition, 
#not cross-validated R². Therefore, its results should not be directly compared with
#your LASSO cross-validated R² of 0.647.

#######mediation analysis#####################
# make sure types are correct
log2te.intergenic.score$PAM50 <- factor(log2te.intergenic.score$PAM50, levels = c("LumA","Normal","LumB","Her2","Basal"))

library(mediation)
dat3 <-log2te.intergenic.score[,c("CE10","apobec3B.del.copy", "IA","dx_age", "stage", "TMB", "PAM50","te124score","dataset2")]%>%filter(!is.na(CE10) & !is.na(apobec3B.del.copy))
med_model <- lm(te124score ~ apobec3B.del.copy + IA + TMB +dx_age +stage  + dataset2, data = dat3)
summary(med_model)
out_model <- lm(CE10 ~ te124score + apobec3B.del.copy + IA + TMB  + dx_age + stage + dataset2, data = dat3)
summary(out_model)
med_out <- mediate(
  med_model,
  out_model,
  treat = "apobec3B.del.copy",
  mediator = "te124score",
  boot = TRUE,
  sims = 2000
)

summary(med_out)
Causal Mediation Analysis 

Nonparametric Bootstrap Confidence Intervals with the Percentile Method

#                  Estimate 95% CI Lower 95% CI Upper p-value   
# ACME            0.012656     0.002945     0.023098   0.011 * 
# ADE             0.004439    -0.000934     0.009741   0.107   
# Total Effect    0.017095     0.005371     0.029569   0.004 **
# Prop. Mediated  0.740345     0.392308     1.083231   0.009 **
med_df <- data.frame(
  Effect = c("ACME", "ADE", "Total Effect", "Proportion Mediated"),
  
  Estimate = c(
    med_out$d0,
    med_out$z0,
    med_out$tau.coef,
    med_out$n0
  ),
  
  CI_lower = c(
    med_out$d0.ci[1],
    med_out$z0.ci[1],
    med_out$tau.ci[1],
    med_out$n0.ci[1]
  ),
  
  CI_upper = c(
    med_out$d0.ci[2],
    med_out$z0.ci[2],
    med_out$tau.ci[2],
    med_out$n0.ci[2]
  ),
  
  p_value = c(
    med_out$d0.p,
    med_out$z0.p,
    med_out$tau.p,
    med_out$n0.p
  )
)

write.csv(med_df,"mediation_results_TE124score.csv",row.names = FALSE)

############## CE9 or CE10 ~ TE + IA + TMB + PAM50 + dataset2 + optional purity ##############
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(scales)
})

############################################################
## 1. Core function: fit CE ~ TE + covariates for all TE
##    IMPORTANT: no FDR calculated here
############################################################
run_TE_to_CE_commonN <- function(data,
                                 ce_var = c("CE9", "CE10"),
                                 te_col_range = 488:1539,
                                 covariates,
                                 extra_common_vars = c("purity.aff", "purity")) {
  
  ce_var <- match.arg(ce_var)
  dat <- as.data.frame(data)
  
  te_cols <- colnames(dat)[te_col_range]
  needed <- unique(c(ce_var, covariates, extra_common_vars, te_cols))
  missing_needed <- setdiff(needed, colnames(dat))
  if (length(missing_needed) > 0) {
    stop("These variables are missing from data: ",
         paste(missing_needed, collapse = ", "))
  }
  
  ## variable types
  dat[[ce_var]] <- as.numeric(dat[[ce_var]])
  if ("purity.aff" %in% colnames(dat)) dat[["purity.aff"]] <- as.numeric(dat[["purity.aff"]])
  if ("purity" %in% colnames(dat))     dat[["purity"]] <- as.numeric(dat[["purity"]])
  if ("IA" %in% colnames(dat))         dat[["IA"]] <- as.numeric(dat[["IA"]])
  if ("TMB" %in% colnames(dat))        dat[["TMB"]] <- as.numeric(dat[["TMB"]])
  if ("PAM50" %in% colnames(dat)) {
    dat[["PAM50"]] <- factor(dat[["PAM50"]],
                             levels = c("LumA", "Normal", "LumB", "Her2", "Basal"))
  }
  
  run_one_te <- function(te_name, data, ce_var, covariates, extra_common_vars) {
    
    ## use same samples across all 3 models for this TE
    keep_vars <- unique(c(ce_var, te_name, covariates, extra_common_vars))
    dsub <- data[, keep_vars, drop = FALSE]
    dsub <- dsub[complete.cases(dsub), , drop = FALSE]
    
    rhs <- paste(c(paste0("`", te_name, "`"), covariates), collapse = " + ")
    fml <- as.formula(paste0(ce_var, " ~ ", rhs))
    
    fit <- lm(fml, data = dsub)
    sm <- summary(fit)
    
    coef_tab <- as.data.frame(sm$coefficients)
    coef_tab$term <- rownames(coef_tab)
    rownames(coef_tab) <- NULL
    
    names(coef_tab) <- c("estimate", "std_error", "t_value", "p_value", "term")
    
    coef_tab$TE <- te_name
    coef_tab$outcome <- ce_var
    coef_tab$N <- nobs(fit)
    coef_tab$R2 <- sm$r.squared
    coef_tab$adj_R2 <- sm$adj.r.squared
    
    coef_tab <- coef_tab[, c("outcome", "TE", "term", "estimate",
                             "std_error", "t_value", "p_value",
                             "N", "R2", "adj_R2")]
    coef_tab
  }
  
  res_list <- lapply(
    te_cols,
    run_one_te,
    data = dat,
    ce_var = ce_var,
    covariates = covariates,
    extra_common_vars = extra_common_vars
  )
  
  res_all <- do.call(rbind, res_list)
  rownames(res_all) <- NULL
  res_all
}

############################################################
## 2. Helper: keep TE term only and compute FDR correctly
##    FDR is across TE only (1052 tests), not across all terms
############################################################
extract_TE_term_and_fdr <- function(res_all, fdr_method = "fdr") {
  res_te <- res_all[res_all$term == res_all$TE, , drop = FALSE]
  res_te$FDR <- p.adjust(res_te$p_value, method = fdr_method)
  rownames(res_te) <- NULL
  res_te
}

############################################################
## 3. Wrapper: run 3 CE models
##    - no purity
##    - RNAseq purity (purity.aff)
##    - somatic purity (purity)
############################################################
run_CE_three_models <- function(data,
                                ce_var = c("CE9", "CE10"),
                                te_col_range = 488:1539,
                                te_annot = NULL,
                                covars_base = c("IA", "TMB","dx_age","stage", "PAM50","dataset2"),
                                purity_rnaseq = "purity.aff",
                                purity_somatic = "purity",
                                fdr_method = "fdr") {
  
  ce_var <- match.arg(ce_var)
  
  ## 1) no purity
  raw_none <- run_TE_to_CE_commonN(
    data = data,
    ce_var = ce_var,
    te_col_range = te_col_range,
    covariates = covars_base,
    extra_common_vars = c(purity_rnaseq, purity_somatic)
  )
  res_none <- extract_TE_term_and_fdr(raw_none, fdr_method = fdr_method)
  res_none$model <- "No purity"
  
  ## 2) RNAseq purity
  raw_rna <- run_TE_to_CE_commonN(
    data = data,
    ce_var = ce_var,
    te_col_range = te_col_range,
    covariates = c(purity_rnaseq, covars_base),
    extra_common_vars = c(purity_rnaseq, purity_somatic)
  )
  res_rna <- extract_TE_term_and_fdr(raw_rna, fdr_method = fdr_method)
  res_rna$model <- "RNAseq purity"
  
  ## 3) somatic purity
  raw_som <- run_TE_to_CE_commonN(
    data = data,
    ce_var = ce_var,
    te_col_range = te_col_range,
    covariates = c(purity_somatic, covars_base),
    extra_common_vars = c(purity_rnaseq, purity_somatic)
  )
  res_som <- extract_TE_term_and_fdr(raw_som, fdr_method = fdr_method)
  res_som$model <- "Somatic purity"
  
  ## make annotation unique before merge
  if (!is.null(te_annot)) {
    te_annot <- te_annot[!duplicated(te_annot$repName), , drop = FALSE]
    
    res_none <- merge(res_none, te_annot, by.x = "TE", by.y = "repName", all.x = TRUE)
    res_rna  <- merge(res_rna,  te_annot, by.x = "TE", by.y = "repName", all.x = TRUE)
    res_som  <- merge(res_som,  te_annot, by.x = "TE", by.y = "repName", all.x = TRUE)
  }
  
  ## combined long table
  res_both <- dplyr::bind_rows(res_none, res_rna, res_som)
  res_both$neglog10FDR <- -log10(res_both$FDR)
  res_both$neglog10P   <- -log10(res_both$p_value)
  
  if ("repClass" %in% colnames(res_both)) {
    res_both$TE_class_group <- ifelse(
      res_both$repClass %in% c("DNA", "LINE", "LTR", "SINE", "SVA"),
      res_both$repClass, "Other"
    )
  } else {
    res_both$TE_class_group <- "Other"
  }
  
  res_both$TE_class_group <- factor(
    res_both$TE_class_group,
    levels = c("DNA", "LINE", "LTR", "SINE", "SVA", "Other")
  )
  
  ## compare table
  cmp <- Reduce(function(x, y) merge(x, y, by = c("outcome", "TE", "N"), all = TRUE), list(
    res_none[, c("outcome", "TE", "N", "estimate", "p_value", "FDR")],
    res_rna[,  c("outcome", "TE", "N", "estimate", "p_value", "FDR")],
    res_som[,  c("outcome", "TE", "N", "estimate", "p_value", "FDR")]
  ))
  
  colnames(cmp) <- c(
    "outcome", "TE", "N",
    "estimate_noPurity", "p_value_noPurity", "FDR_noPurity",
    "estimate_rnaPurity", "p_value_rnaPurity", "FDR_rnaPurity",
    "estimate_somaticPurity", "p_value_somaticPurity", "FDR_somaticPurity"
  )
  
  cmp$delta_rna_vs_none <- cmp$estimate_rnaPurity - cmp$estimate_noPurity
  cmp$delta_som_vs_none <- cmp$estimate_somaticPurity - cmp$estimate_noPurity
  cmp$delta_som_vs_rna  <- cmp$estimate_somaticPurity - cmp$estimate_rnaPurity
  
  cmp$max_abs_delta <- apply(
    cbind(abs(cmp$delta_rna_vs_none),
          abs(cmp$delta_som_vs_none),
          abs(cmp$delta_som_vs_rna)),
    1, max, na.rm = TRUE
  )
  
  list(
    outcome = ce_var,
    res_no_purity = res_none,
    res_rna_purity = res_rna,
    res_somatic_purity = res_som,
    res_both = res_both,
    compare_table = cmp
  )
}

############################################################
## 4. Export TE association tables
############################################################
# export_CE_three_models <- function(res_obj,
#                                    out_prefix = "Y:/ding/latina_BC/paper/paperwriting/res.TE_CE") {
#   
#   ce_var <- res_obj$outcome
#   
#   #####write.csv(res_obj$res_no_purity,
#             paste0(out_prefix, ".", ce_var, ".no_purity.csv"),
#             row.names = FALSE)
#   
#   #####write.csv(res_obj$res_rna_purity,
#             paste0(out_prefix, ".", ce_var, ".rna_purity.csv"),
#             row.names = FALSE)
#   
#   #####write.csv(res_obj$res_somatic_purity,
#             paste0(out_prefix, ".", ce_var, ".somatic_purity.csv"),
#             row.names = FALSE)
#   
#   #####write.csv(res_obj$compare_table,
#             paste0(out_prefix, ".", ce_var, ".compare_3models.csv"),
#             row.names = FALSE)
# }

############################################################
## 5. 3-panel volcano plot
############################################################
make_CE_three_panel_volcano <- function(res_obj,
                                        n_label = 10,
                                        p_cutoff = 0.05,
                                        use_y = c("FDR", "P")) {
  
  use_y <- match.arg(use_y)
  
  res_both <- as.data.frame(res_obj$res_both)
  cmp <- as.data.frame(res_obj$compare_table)
  ce_var <- res_obj$outcome
  
  ## choose labels: top changed TE among nominal hits in at least one model
  keep <- (cmp$p_value_noPurity < p_cutoff) |
    (cmp$p_value_rnaPurity < p_cutoff) |
    (cmp$p_value_somaticPurity < p_cutoff)
  
  cmp2 <- cmp[keep, , drop = FALSE]
  cmp2 <- cmp2[order(-cmp2$max_abs_delta), ]
  
  lab_te <- head(cmp2$TE, n_label)
  lab_df <- subset(res_both, TE %in% lab_te)
  
  if (use_y == "FDR") {
    y_var <- "neglog10FDR"
    y_lab <- "FDR"
  } else {
    y_var <- "neglog10P"
    y_lab <- expression(-log[10](italic(P)))
  }
  
  p_breaks <- c(1.30103, 2, 3, 4)
  p_labels <- c("0.05", "0.01", "0.001", "0.0001")
  
  ggplot(res_both, aes(x = estimate, y = .data[[y_var]], color = TE_class_group)) +
    geom_point(alpha = 0.8, size = 2) +
    geom_hline(yintercept = -log10(0.05), linetype = 2, color = "gray50") +
    geom_vline(xintercept = 0, linetype = 2, color = "gray50") +
    geom_text_repel(
      data = lab_df,
      aes(label = TE),
      size = 3.6,
      max.overlaps = Inf,
      box.padding = 0.35,
      point.padding = 0.25,
      segment.color = "gray40",
      show.legend = FALSE
    ) +
    scale_color_manual(values = c(
      "DNA"   = "magenta",
      "LINE"  = "royalblue",
      "LTR"   = "black",
      "SINE"  = "brown4",
      "SVA"   = "green",
      "Other" = "gray70"
    )) +
    scale_y_continuous(breaks = p_breaks, labels = p_labels) +
    facet_wrap(~ model, nrow = 1) +
    theme_bw(base_size = 15) +
    theme(
      legend.position = c(0.06, 0.88),
      legend.justification = c(0, 1),
      legend.background = element_rect(fill = alpha("white", 0.8), color = NA),
      strip.background = element_rect(fill = "gray95"),
      strip.text = element_text(face = "bold")
    ) +
    labs(
      title = paste0(ce_var, " association with intergenic TE"),
      subtitle = paste0("Labels = top ", n_label,
                        " TE with largest estimate changes across 3 models; nominal P < ", p_cutoff),
      x = "Regression estimate for TE",
      y = y_lab,
      color = "TE class"
    )
}

############################################################
## 6. Run for CE9
############################################################
dat <- dat %>% filter(!is.na(purity))
colnames(dat)

out_CE9_3 <- run_CE_three_models(
  data = dat,
  ce_var = "CE9",
  te_col_range = 488:1539,
  te_annot = te_subfam,
  covars_base = c("IA", "TMB", "PAM50","stage","dx_age","dataset2"),
  purity_rnaseq = "purity.aff",
  purity_somatic = "purity",
  fdr_method = "BH"
)
#CE9 ~ TE + covariates
sum(out_CE9_3$res_no_purity$FDR < 0.05, na.rm = TRUE)
sum(out_CE9_3$res_rna_purity$FDR < 0.05, na.rm = TRUE)
sum(out_CE9_3$res_somatic_purity$FDR < 0.05, na.rm = TRUE)

# export_CE_three_models(
#   res_obj = out_CE9_3,
#   out_prefix = "Y:/ding/latina_BC/paper/paperwriting/res.TE_CE"
# )

p_CE9_3panel <- make_CE_three_panel_volcano(
  res_obj = out_CE9_3,
  n_label = 10,
  p_cutoff = 0.05,
  use_y = "FDR"
)

png("Y:/ding/latina_BC/paper/paperwriting/Figure_TE_CE9_volcano_3panel1113.png",
    width = 22*600, height = 8*600, res = 600, pointsize = 8)
print(p_CE9_3panel)
dev.off()

############################################################
## 7. Run for CE10
############################################################
ftt <-dat[,c("Tumor_Sample_Barcode","purity.aff","immune","estimate")]
colnames(ftt)
out_CE10_3 <- run_CE_three_models(
  data = dat,
  ce_var = "CE10",
  te_col_range = 488:1539,
  te_annot = te_subfam,
  covars_base = c("IA", "TMB", "PAM50","stage","dx_age","dataset2"),
  purity_rnaseq = "immune",
  purity_somatic = "purity",
  fdr_method = "BH"
)
##CE10 ~ TE + covariates
sum(out_CE10_3$res_no_purity$FDR < 0.05, na.rm = TRUE)
sum(out_CE10_3$res_rna_purity$FDR < 0.05, na.rm = TRUE)
sum(out_CE10_3$res_somatic_purity$FDR < 0.05, na.rm = TRUE)
## Correlation between CE10 and ImmuneScore

cor.test(
  dat$CE10,
  dat$immune,
  method = "spearman",
  use = "complete.obs"
)

fit_immune <- lm(CE10 ~ immune, data = dat)
summary(fit_immune)

## Model without ImmuneScore
res_no <- out_CE10_3$res_no_purity

## Model with ImmuneScore
res_immune <- out_CE10_3$res_rna_purity

## Merge results
compare_immune <- merge(
  res_no[, c("TE", "estimate", "std_error",
             "t_value", "p_value", "FDR", "N")],
  
  res_immune[, c("TE", "estimate", "std_error",
                 "t_value", "p_value", "FDR", "N")],
  
  by = "TE",
  
  suffixes = c("_no", "_immune")
)

## Compare coefficient changes
compare_immune$beta_change <-
  compare_immune$estimate_immune -
  compare_immune$estimate_no

## Compare standard errors
compare_immune$SE_ratio <-
  compare_immune$std_error_immune /
  compare_immune$std_error_no


## Summary
summary(compare_immune$beta_change)
summary(compare_immune$SE_ratio)


## Compare sample sizes
table(compare_immune$N_no,
      compare_immune$N_immune)


# export_CE_three_models(
#   res_obj = out_CE10_3,
#   out_prefix = "Y:/ding/latina_BC/paper/paperwriting/res.TE_CE"
# )

p_CE10_3panel <- make_CE_three_panel_volcano(
  res_obj = out_CE10_3,
  n_label = 10,
  p_cutoff = 0.05,
  use_y = "FDR"
)

png("Y:/ding/latina_BC/paper/paperwriting/Figure_TE_CE10_volcano_3panel1113.png",
    width = 22*600, height = 8*600, res = 600, pointsize = 8)
print(p_CE10_3panel)
dev.off()

############only use somatic purity###########################
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(scales)
})

############################################################
## 1. Fit one model for all TE:
##    CE ~ TE + purity + IA + TMB + PAM50 +dataset2
############################################################
run_TE_to_CE_one_model <- function(data,
                                   ce_var = c("CE9", "CE10"),
                                   te_col_range = 488:1539,
                                   covariates = c("purity", "IA", "TMB", "PAM50","dataset2"),
                                   te_annot = NULL,
                                   fdr_method = "BH") {
  
  ce_var <- match.arg(ce_var)
  dat <- as.data.frame(data)
  
  te_cols <- colnames(dat)[te_col_range]
  needed <- unique(c(ce_var, covariates, te_cols))
  missing_needed <- setdiff(needed, colnames(dat))
  if (length(missing_needed) > 0) {
    stop("These variables are missing from data: ",
         paste(missing_needed, collapse = ", "))
  }
  
  ## type conversion
  if (!is.numeric(dat[[ce_var]])) {
    stop(ce_var, " must be numeric.")
  }
  
  for (v in covariates) {
    
    ## Numeric covariates
    if (v %in% c("purity", "IA", "TMB")) {
      dat[[v]] <- as.numeric(as.character(dat[[v]]))
    }
    
    ## PAM50
    if (v == "PAM50") {
      dat[[v]] <- factor(
        dat[[v]],
        levels = c("LumA", "Normal", "LumB", "Her2", "Basal")
      )
    }
    
    ## Dataset
    if (v == "dataset2") {
      dat[[v]] <- factor(
        dat[[v]],
        levels = c("CLBCS", "Inspire")
      )
    }
    
    ## Stage
    if (v == "stage") {
      dat[[v]] <- factor(
        dat[[v]],
        levels = c("1", "2", "3", "4")
      )
    }
    
    ## Race
    if (v == "race") {
      dat[[v]] <- factor(dat[[v]])
    }
  }
  
  run_one_te <- function(te_name, data, ce_var, covariates) {
    keep_vars <- c(ce_var, te_name, covariates)
    dsub <- data[, keep_vars, drop = FALSE]
    dsub <- dsub[complete.cases(dsub), , drop = FALSE]
    
    rhs <- paste(c(paste0("`", te_name, "`"), covariates), collapse = " + ")
    fml <- as.formula(paste0(ce_var, " ~ ", rhs))
    
    fit <- lm(fml, data = dsub)
    sm <- summary(fit)
    
    coef_tab <- as.data.frame(sm$coefficients)
    coef_tab$term <- rownames(coef_tab)
    rownames(coef_tab) <- NULL
    names(coef_tab) <- c("estimate", "std_error", "t_value", "p_value", "term")
    
    te_term1 <- te_name
    te_term2 <- paste0("`", te_name, "`")
    
    te_row <- coef_tab[coef_tab$term %in% c(te_term1, te_term2), , drop = FALSE]
    
    if (nrow(te_row) == 0) {
      warning("TE term not found in coefficient table: ", te_name)
      return(data.frame(
        outcome   = ce_var,
        TE        = te_name,
        term      = te_name,
        estimate  = NA_real_,
        std_error = NA_real_,
        t_value   = NA_real_,
        p_value   = NA_real_,
        N         = nobs(fit),
        R2        = sm$r.squared,
        adj_R2    = sm$adj.r.squared
      ))
    }
    
    te_row$TE <- te_name
    te_row$outcome <- ce_var
    te_row$N <- nobs(fit)
    te_row$R2 <- sm$r.squared
    te_row$adj_R2 <- sm$adj.r.squared
    
    te_row[, c("outcome", "TE", "term", "estimate",
               "std_error", "t_value", "p_value",
               "N", "R2", "adj_R2")]
  }
  res_list <- lapply(
    te_cols,
    run_one_te,
    data = dat,
    ce_var = ce_var,
    covariates = covariates
  )
  
  res_all <- do.call(rbind, res_list)
  rownames(res_all) <- NULL
  res_all$FDR <- p.adjust(res_all$p_value, method = fdr_method)
  res_all$neglog10P <- -log10(res_all$p_value)
  res_all$neglog10FDR <- -log10(res_all$FDR)
  
  ## optional TE annotation
  if (!is.null(te_annot)) {
    te_annot <- te_annot[!duplicated(te_annot$repName), , drop = FALSE]
    res_all <- merge(res_all, te_annot, by.x = "TE", by.y = "repName", all.x = TRUE)
  }
  
  ## TE class grouping
  if ("repClass" %in% colnames(res_all)) {
    res_all$TE_class_group <- ifelse(
      res_all$repClass %in% c("DNA", "LINE", "LTR", "SINE", "SVA"),
      res_all$repClass,
      "Other"
    )
  } else {
    res_all$TE_class_group <- "Other"
  }
  
  res_all$TE_class_group <- factor(
    res_all$TE_class_group,
    levels = c("DNA", "LINE", "LTR", "SINE", "SVA", "Other")
  )
  
  res_all
}


############################################################
## 2. Single volcano plot, no labels
############################################################
mytheme0.1 <- theme(
  strip.background = element_rect(fill = "white"),
  strip.text.x = element_text(size = 12, colour = "brown"),
  plot.title = element_text(size = 11, color = "brown"),
  axis.title = element_text(size = 10, color = "black"),
  axis.title.y.left = element_text(
    angle = 90,
    margin = margin(r = -12),   # use a more negative value
    vjust = 0.5
  ),
  axis.text = element_text(size = 9.5, color = "black"),
  panel.background = element_rect(fill = "white", color = "black"),
  panel.grid.major.y = element_line(color = "grey", linetype = 1),
  panel.grid.minor.y = element_line(color = "grey", linetype = 2),
  panel.grid.minor.x = element_blank(),
  legend.title = element_text(size = 9.5),
  legend.text = element_text(size = 9)
)

############################################################
make_CE_volcano_single <- function(res_df,
                                   ce_var = NULL,
                                   use_y = c("FDR", "P"),
                                   title_txt = NULL,
                                   subtitle_txt = NULL) {
  
  use_y <- match.arg(use_y)
  
  if (is.null(ce_var)) {
    ce_var <- unique(res_df$outcome)
  }
  
  if (use_y == "FDR") {
    y_var <- "neglog10FDR"
    y_lab <- expression(-log[10](FDR))
  } else {
    y_var <- "neglog10P"
    y_lab <- expression(-log[10](P))
  }
  
  ggplot(res_df, aes(x = estimate, y = .data[[y_var]], color = TE_class_group)) +
    geom_point(alpha = 0.8, size = 1.2) +
    geom_hline(yintercept = -log10(0.05), linetype = 2, color = "gray50") +
    geom_vline(xintercept = 0, linetype = 2, color = "gray50") +
    scale_color_manual(values = c(
      "DNA"   = "magenta",
      "LINE"  = "royalblue",
      "LTR"   = "black",
      "SINE"  = "brown4",
      "SVA"   = "green",
      "Other" = "gray70"
    )) +
    mytheme0.1 +
    theme(
      plot.margin = margin(5, 5, 5, 2),
      axis.title.y.left = element_text(margin = margin(r = -16)),
      axis.text.y = element_text(margin = margin(r = -1)),
      legend.position = c(0.02, 1),
      legend.key = element_blank(),
      legend.background = element_blank(),
      legend.spacing.y = unit(0.08, "cm"),
      legend.key.height = unit(0.3, "cm"),
      legend.justification = c(0, 1),
      plot.title = element_text(face = "bold")
    ) +
    labs(
      x = paste0("Effect of TE on ", ce_var),
      #x = expression(beta~(TE %->% CE10)~"(covariate-adjusted)"),
      y = y_lab,
      color = "TE class"
    )
}

############################################################
## 3. Use final analysis dataset
############################################################
dat_final <- dat 
############################################################
## 4. Run CE9 final model
############################################################

res_CE9_final <- run_TE_to_CE_one_model(
  data = dat_final,
  ce_var = "CE9",
  te_col_range = 488:1539,
  covariates = c("purity", "IA", "TMB", "PAM50","dataset2"),
  te_annot = te_subfam,
  fdr_method = "BH"
)

sum(res_CE9_final$FDR < 0.05, na.rm = TRUE)

# ###write.csv(
#   res_CE9_final,
#    "Y:/ding/latina_BC/paper/paperwriting/res.TE_CE9.somatic_purity.final1113.csv",
#    row.names = FALSE
#  )

p_CE9_final <- make_CE_volcano_single(
  res_df = res_CE9_final,
  ce_var = "CE9",
  use_y = "FDR",
  title_txt = "CE9 association with intergenic TE",
  subtitle_txt = "Model: CE9 ~ TE + purity + IA + TMB + PAM50 + dataset2"
)

png("Y:/ding/latina_BC/paper/paperwriting/Figure_TE_CE9_volcano_1113.png",
    width = 6*600, height = 6*600, res = 600, pointsize = 8)
print(p_CE9_final)
dev.off()

############################################################
## 5. Run CE10 final model
############################################################
res_CE10_final <- run_TE_to_CE_one_model(
  data = dat_final,
  ce_var = "CE10",
  te_col_range = 488:1539,
  covariates = c("purity", "IA", "TMB", "PAM50","stage","dx_age","dataset2"),
  te_annot = te_subfam,
  fdr_method = "BH"
)
sum(res_CE10_finalt$FDR<0.05)
#
res_CE10_final<-merge(res_CE10_final[,1:13], te_subfam, by.x="TE", by.y="repName")
#top 1 as an example
summary(lm(CE10 ~ L1P3b + purity + factor(stage)+ dx_age+IA + TMB + PAM50 + dataset2, data=dat_final ))
# Coefficients:
#                    Estimate  Std.Error t value Pr(>|t|)    
#   (Intercept)      0.122938   0.021758    5.65  2.4e-08 ***
#   L1P3b            0.022396   0.002675    8.37  3.6e-16 ***
#   purity          -0.199468   0.021193   -9.41  < 2e-16 ***
#   factor(stage)2  -0.009093   0.007711   -1.18  0.23875    
#   factor(stage)3  -0.007133   0.009654   -0.74  0.46031    
#   factor(stage)4  -0.032740   0.015019   -2.18  0.02964 *  
#   dx_age           0.000206   0.000320    0.64  0.52021    
#   IA               0.043012   0.018775    2.29  0.02229 *  
#   TMB              0.000327   0.001001    0.33  0.74411    
#   PAM50Normal      0.010636   0.015708    0.68  0.49856    
#   PAM50LumB        0.012071   0.008168    1.48  0.13995    
#   PAM50Her2        0.030291   0.010679    2.84  0.00470 ** 
#   PAM50Basal       0.004481   0.010124    0.44  0.65819    
#   dataset2Inspire  0.022744   0.006775    3.36  0.00083 ***

enrich.CE10_TE <-enrich.fgsea(dat=res_CE10_final)
enrich.CE10_TE
#     pathway   pval   padj     ES   NES nMoreExtreme  size
# 1:     LTR  0.0001 0.0004 0.5281 1.755            0   578
# 2:    SINE  0.7642 1.0000 0.2861 0.870         7636    60
# 3:    LINE  1.0000 1.0000 0.0968 0.314        10000   171
# 4:     DNA  1.0000 1.0000 0.1387 0.455        10000   237

#LTR retrotransposons, as a class, tend to show stronger positive associations with CE10 
#than expected under the enrichment test.
#Gene set enrichment analysis of covariate-adjusted TE associations with CE10 revealed 
# significant enrichment of LTR retrotransposons among TEs positively associated with CE10 
# (NES = 1.76, FDR = 0.0004). No significant enrichment was observed for LINE, SINE, or DNA transposons.
sum(res_CE10_final$FDR < 0.05, na.rm = TRUE)

# ###write.csv(
#    res_CE10_final,
#    "Y:/ding/latina_BC/paper/paperwriting/res.TE_CE10.somatic_purity.final1113.csv",
#    row.names = FALSE
#  )

##to make outliers not too far from the rest points, decompress the whole plot
res_CE10_plot <- res_CE10_final
res_CE10_plot$estimate <- ifelse(res_CE10_plot$estimate> 0.03, 0.03,res_CE10_plot$estimate)
#res_CE10_plot$neglog10FDR <- pmin(res_CE10_plot$neglog10FDR, 7.5)
#####write.csv(res_CE10_plot,"res_CE10_plot.csv")
#foo <-merge(res_apo,res_CE10_plot, by="TE")%>%filter(p_value.x < 0.05 & FDR.y < 0.05)
#p_CE10_final <- make_CE_volcano_single(
#   res_df = res_CE10_plot,
#   ce_var = "CE10",
#   use_y = "FDR",
#   title_txt = "CE10 association with intergenic TE",
#   subtitle_txt = "Model: CE10 ~ TE + purity + IA + TMB + PAM50"
# )
# ## read APOBEC deletion association results for volcano plots
# res_apo <- fread("Y:/ding/latina_BC/paper/paperwriting/res.te.intergenic.apo.somatic_purity.csv")
# res_apo$repClass<-ifelse(res_apo$repClass=="Retroposon","SVA",res_apo$repClass)
# ## clean / derive columns
# res_apo[, neglog10P := -log10(p_value)]
# 
# ## make TE class grouping
# ## keep major classes used in your previous plots
# res_apo[, TE_class_group := fifelse(repClass %in% c("DNA", "LINE", "LTR", "SINE", "SVA"),
#                                     repClass, "Other")]
# 
# ## optional: order classes in legend
# res_apo[, TE_class_group := factor(
#   TE_class_group,
#   levels = c("DNA", "LINE", "LTR", "SINE", "SVA", "Other")
# )]
# ######write.csv(res_apo,"res_apo_TE.csv")
# ## choose labels
# ## Option 1: label nominally significant positive hits
# #lab_apo <- res_apo[p_value < 0.01]
# 
# ## If too many labels, use top N instead:
# # lab_apo <- res_apo[order(p_value)][1:20]
# 
# ## custom p-value axis labels
# p_breaks  <- c(1.30103, 2, 3, 4)   # -log10(0.05), -log10(0.01), ...
# p_labels  <- c("0.05", "0.01", "0.001", "0.0001")

# ## volcano plot
# v_apo_lab_purity <- ggplot(
#   res_apo,
#   aes(x = estimate, y = neglog10P, color = TE_class_group)
# ) +
#   geom_point(alpha = 0.8, size = 1.2) +
#   geom_hline(yintercept = -log10(0.05), linetype = 2, color = "gray50") +
#   geom_vline(xintercept = 0, linetype = 2, color = "gray50") +
#   # geom_text_repel(
#   #   data = lab_apo,
#   #   aes(label = TE),
#   #   size = 4,
#   #   max.overlaps = Inf,
#   #   box.padding = 0.35,
#   #   point.padding = 0.25,
#   #   segment.color = "gray40",
#   #   show.legend = FALSE
#   # ) +
#   scale_color_manual(values = c(
#     "DNA"   = "magenta",
#     "LINE"  = "royalblue",
#     "LTR"   = "black",
#     "SINE"  = "brown4",
#     "SVA"   = "green",
#     "Other" = "gray70"
#   )) +
#   scale_y_continuous(
#     breaks = p_breaks,
#     labels = p_labels
#   ) + mytheme0 +
#   #theme_bw(base_size = 15) +
#   theme(
#     legend.position = c(0.02, 1),
#     legend.key = element_blank(), 
#     legend.background = element_blank(), 
#     legend.spacing.y = unit(0.08, "cm"),         # tighten vertical spacing
#     legend.key.height = unit(0.3, "cm"),
#     legend.justification = c(0, 1)
#   ) +
#   labs(
#     #title = "Volcano plot: APOBEC3A/B deletion association with intergenic TE",
#     x = expression(beta~(APOBEC3A/B deletion %->% TE)),
#     y = "P value",
#     color = "TE class"
#   )
# p33 <- p33 + theme(plot.margin = margin(3, 3, 1, 3))
# p_CE10_final <- p_CE10_final + theme(plot.margin = margin(3, 3, 1, 3))
# tescore.apo <- tescore.apo + theme(plot.margin = margin(1, 3, 3, 3))
# v_apo_lab_purity <- v_apo_lab_purity + theme(plot.margin = margin(1, 3, 3, 3))
# png("Fig6EFGH0401n3.png",
#     width = 6.5*600, height = 5*600, res = 600, pointsize = 8)
# plot_grid(
#   p33, p_CE10_final,
#   tescore.apo, v_apo_lab_purity,
#   nrow = 2,
#   align = "hv",
#   rel_widths = c(1, 1.35),
#   rel_heights = c(1, 0.95)
# )
# dev.off()
# 
# png("Y:/ding/latina_BC/paper/paperwriting/Figure_TE_CE10_volcano_final.png",
#     width = 3*600, height = 3*600, res = 600, pointsize = 8)
# print(p_CE10_final)
# dev.off()


#############TCGA TE data######################################
# url <- "https://github.com/ucsffrancislab/REdiscoverTE/raw/master/original/REdiscoverTEdata/inst/Fig4_data/eset_TCGA_TE_intergenic_logCPM.RDS"
# 
# download.file(url,
#               destfile = "eset_TCGA_TE_intergenic_logCPM.RDS",
#               mode = "wb")
# tcga.te <- readRDS("eset_TCGA_TE_intergenic_logCPM.RDS")
# expr.te.tcga <- exprs(tcga.te)
# dim(expr.te.tcga)
# log2te.intergenic.tcga <-as.data.frame(t(expr.te.tcga))


####examine association of CE10 and Apobec deletion in TCGA
imgene5.tumor.tcga <-imgene5.tumor.tcga[,variable.annotation.tcga$Variable]
dim(imgene5.tumor.tcga);head(imgene5.tumor.tcga)[1:3,1:3]
#str.tcga <-structure_df(imgene5.tumor.tcga)

ce10.apo.tcga <- imgene5.tumor.tcga%>%
  filter(!is.na(CE10) & !is.na(apobec3B.del.copy))
ce10.apo.tcga$race4 <-ifelse(ce10.apo.tcga$race=="ASIAN-MIXED","ASIAN",ce10.apo.tcga$race)
table(ce10.apo.tcga$race4)
ce10.apo.tcga$deletion.copy <-factor(ce10.apo.tcga$apobec3B.del.copy, 
                                     levels = c('0','1','2'))
table(ce10.apo.tcga$apobec3B.del.copy)
table(ce10.apo.tcga$race4)
colnames(ce10.apo.tcga)[colnames(ce10.apo.tcga)=="PAM50_Zhao"] <-"PAM50"
table(ce10.apo.tcga$PAM50)
library(quantreg)
#Does the median CE10 level differ according to apobec3B.del.copy?
fit_med012 <- rq(
  CE10 ~ apobec3B.del.copy,
  tau = 0.5,
  data = ce10.apo.tcga
)
summary(fit_med012, se = "boot")
# Coefficients:
#                    Value    Std.Error t value  Pr(>|t|)
# (Intercept)        0.04509  0.00369   12.22851  0.00000
# apobec3B.del.copy  0.00992  0.00695    1.42804  0.15362

#APOBEC3A/B deletion copy number showed a weak positive association with median CE10, 
#although the association was not statistically significant (?? = 0.010, P = 0.16).
CE10_apobec_TCGA <- make_panel(ce10.apo.tcga, "deletion.copy", "CE10",
show_xlab = TRUE, xlab_txt = "Copy of APOBEC3A/B deletion", ylab_txt = "CE10")

png("Y:/ding/latina_BC/paper/paperwriting/CE10_APOBECdeletion012.TCGA.all.png",
    width = 6*600, height = 6*600, res = 600, pointsize = 8)
plot(CE10_apobec_TCGA)
dev.off()

###combine APOBEC deletion 1 and 2
ce10.apo.tcga$apobec3B.del.copy01 <-ifelse(ce10.apo.tcga$apobec3B.del.copy==2,1,ce10.apo.tcga$apobec3B.del.copy)
table(ce10.apo.tcga$apobec3B.del.copy01)
table(ce10.apo.tcga$apobec3B.del.copy)
fit_med <- rq(
  CE10 ~ apobec3B.del.copy01,
  tau = 0.5,
  data = ce10.apo.tcga
)
summary(fit_med, se = "boot")


dat2 <- ce10.apo.tcga
str.dat2 <-structure_df(dat2)
str2.dat2 <-merge(str.dat2, variable.annotation.tcga[,c(1,5)], by="Variable", all.x=T)%>%
  arrange(n)
#intersect(str2.dat2$Variable, te_subfam$repName)
te_cols2 <- colnames(dat2)[158:1209]
identical(colnames(dat2)[158:1209], te_subfam$repName)

###association of TE (1052 te one by one) ~ "apobec3B.del.copy + PAM50 in TCGA data
get_apobec_stats <- function(data, te_cols, predictors) {
  target_var <- predictors[1]
  run_one_te <- function(te_name) {
    fml <- as.formula(
      paste0("`", te_name, "` ~ ", paste(predictors, collapse = " + "))
    )
    fit <- lm(fml, data = data)
    sm  <- summary(fit)
    
    coef_tab <- as.data.frame(sm$coefficients)
    coef_tab$term <- rownames(coef_tab)
    row_apo <- coef_tab[coef_tab$term == target_var, , drop = FALSE]
    
    c(
      t_value = row_apo$`t value`,
      p_value = row_apo$`Pr(>|t|)`
    )
  }
  
  out <- lapply(te_cols, run_one_te)
  out <- do.call(rbind, out)
  out <- as.data.frame(out)
  out$TE <- te_cols
  out
}

#### observed
dat2$race4 <-factor(dat2$race4)
predictors <- c("apobec3B.del.copy","CEU","NAM","YRI","PAM50")
obs_res2 <- get_apobec_stats(dat2, te_cols2, predictors)
obs_res2 <-merge(obs_res2, te_subfam, by.x="TE", by.y="repName")

###association of TE (1052 te one by one) ~ "apobec3B.del.copy + covariates in Latina data
sum(apo.somatic.purity$p_value< 0.05)
sum(apo.no.purity$p_value< 0.05)
sum(apo.rna.purity$p_value< 0.05)
colnames(apo.no.purity)[2:7]<-paste0(colnames(apo.no.purity)[2:7],"_HL")

colnames(obs_res2)[2:3] <-paste0(colnames(obs_res2)[2:3],"_TCGA")
obs2d <-merge(apo.rna.purity, obs_res2[,1:3], by="TE")
sum(obs2d$p_value<0.05)
###########CE9 and CE10 association with TE for TCGA
run_TE_to_CE <- function(data,
                         ce_var = c("CE9","CE10"),
                         te_col_range = 158:1209,
                         #covariates = "PAM50",
                         covariates = c("YRI","CEU","EAS","PAM50"),
                         fdr_method = "fdr") {
  
  ce_var <- match.arg(ce_var)
  dat <- as.data.frame(data)
  
  ## check required variables
  te_cols <- colnames(dat)[te_col_range]
  needed <- c(ce_var, covariates, te_cols)
  missing_needed <- setdiff(needed, colnames(dat))
  if (length(missing_needed) > 0) {
    stop("These variables are missing from data: ",
         paste(missing_needed, collapse = ", "))
  }
  
  # ## ensure correct types
  # dat[[ce_var]] <- as.numeric(dat[[ce_var]])
  # if ("purity.aff" %in% covariates) dat[["purity.aff"]] <- as.numeric(dat[["purity.aff"]])
  # if ("IA" %in% covariates)         dat[["IA"]] <- as.numeric(dat[["IA"]])
  # if ("TMB" %in% covariates)        dat[["TMB"]] <- as.numeric(dat[["TMB"]])
  # if ("PAM50" %in% covariates)      dat[["PAM50"]] <- factor(dat[["PAM50"]])
  
  run_one_te <- function(te_name, data, ce_var, covariates) {
    
    rhs <- paste(c(paste0("`", te_name, "`"), covariates), collapse = " + ")
    fml <- as.formula(paste0(ce_var, " ~ ", rhs))
    
    fit <- lm(fml, data = data)
    sm <- summary(fit)
    
    coef_tab <- as.data.frame(sm$coefficients)
    coef_tab$term <- rownames(coef_tab)
    rownames(coef_tab) <- NULL
    
    names(coef_tab) <- c("estimate","std_error","t_value","p_value","term")
    
    coef_tab$TE <- te_name
    coef_tab$outcome <- ce_var
    coef_tab$N <- nobs(fit)
    coef_tab$R2 <- sm$r.squared
    coef_tab$adj_R2 <- sm$adj.r.squared
    
    coef_tab <- coef_tab[, c("outcome","TE","term","estimate",
                             "std_error","t_value","p_value",
                             "N","R2","adj_R2")]
    
    coef_tab
  }
  
  res_list <- lapply(te_cols,
                     run_one_te,
                     data = dat,
                     ce_var = ce_var,
                     covariates = covariates)
  
  res_all <- do.call(rbind, res_list)
  
  res_all$FDR <- ave(res_all$p_value,
                     res_all$term,
                     FUN = function(x) p.adjust(x, method = fdr_method))
  
  rownames(res_all) <- NULL
  return(res_all)
}
table(dat2$apobec3B.del.copy)

res_CE9.tcga <- run_TE_to_CE(
  data = dat2,
  ce_var = "CE9")
res_CE9.tcga <-res_CE9.tcga[which(res_CE9.tcga$term %in% te_subfam$repName),]
res_CE9.tcga$FDR <- p.adjust(res_CE9.tcga$p_value, method = "BH")
sum(res_CE9.tcga$FDR < 0.05)
sum(res_CE9.tcga$FDR < 0.05& res_CE9.tcga$t_value<0)
res_CE9.tcga <-merge(res_CE9.tcga, te_subfam, by.x="TE", by.y="repName")
#####write.csv(res_CE9.tcga,"res_CE9_TE.tcga.csv", row.names = F)
summary(lm(CE9~LTR81 +  PAM50, data=dat2)) 

res_CE10.tcga <- run_TE_to_CE(
  data = dat2,
  ce_var = "CE10")

dim(res_CE10.tcga)

res_CE10.tcga <-res_CE10.tcga[which(res_CE10.tcga$term %in% te_subfam$repName),]
res_CE10.tcga$FDR <- p.adjust(res_CE10.tcga$p_value, method = "BH")
sum(res_CE10.tcga$FDR < 0.05)
res_CE10.tcga <-merge(res_CE10.tcga, te_subfam, by.x="TE", by.y="repName")
#####write.csv(res_CE10.tcga,"res_CE10_TE.tcga.csv", row.names = F)
summary(lm(CE10~MER45A + YRI + CEU + EAS + PAM50 , data=dat2))
summary(lm(CE10~LTR22 + YRI + CEU + EAS + PAM50 , data=dat2)) 

res_CE10.tcga <-res_CE10.tcga%>%arrange(p_value)
colnames(res_CE10.tcga)[2:11] <- paste0(colnames(res_CE10.tcga)[2:11], "_TCGA")

###combine tcga and COH data
#Table_S13 <-read.csv("Table_S13.csv")
res_CE10_final2 <-res_CE10_final
sum(res_CE10_final2$FDR_HL<0.05)
colnames(res_CE10_final2)[c(2:13)]<-paste0(colnames(res_CE10_final2)[c(2:13)],"_HL")
res_CE10_2dat <-merge(res_CE10_final2[,1:13], res_CE10.tcga, by="TE")
res_CE10_3dat <-merge(res_CE10_2dat, coeff124, by.x="TE", by.y="feature",all.x=T)
sum(!is.na(res_CE10_3dat$coefficient))
colnames(obs2d)[c(2:7,10,11,16:17)] <- paste0(colnames(obs2d)[c(2:7,10,11,16:17)],"_Apo")
res_CE10_5dat <-  merge(res_CE10_3dat,obs2d[,c(1:7,10,11,16:17)], by="TE" )
#write.csv(res_CE10_5dat, "TableS13_5dat1214.csv", row.names = F)


###Copy number data, Supplemental Figure S1
cnv.rna.gene<- c(cnv.rna.ancestry.fdr05g$gene,"PTEN","PPP2R1A","CDKN2A","CDKN2B","MTAP","PPP2R2A","MAP2K4")
lat437_whi390_diff_lesions.conf_95 <-lat437_whi390_all_lesions.conf_95[1:29,1:12]
cnv.lat437.diff <-merge(cnv.lat437,lat437_whi390_diff_lesions.conf_95,
                        by.x="Cytoband", by.y="region.diff")
laml.lat = readGistic(gisticAllLesionsFile = "Y:/ancestry/925_Gem-Extra_N-T_pileup/facets/l437unadj/l437unadj.all_lesions.conf_90.txt", 
                      gisticAmpGenesFile= "Y:/ancestry/925_Gem-Extra_N-T_pileup/facets/l437unadj/l437unadj.amp_genes.conf_90.txt", 
                      gisticDelGenesFile= "Y:/ancestry/925_Gem-Extra_N-T_pileup/facets/l437unadj/l437unadj.del_genes.conf_90.txt",
                      gisticScoresFile  = "Y:/ancestry/925_Gem-Extra_N-T_pileup/facets/l437unadj/l437unadj.scores.gistic",
                      cnLevel = "all",
                      isTCGA = FALSE,
                      verbose = TRUE)
gene.lat <- data.frame(gene=laml.lat@data$Hugo_Symbol,
                       vc=laml.lat@data$Variant_Classification,
                       vp=laml.lat@data$Variant_Type,
                       cb=laml.lat@data$Cytoband)%>%
  distinct()%>%mutate(pop="latina437")
#cn.lat <-laml.lat@numericMatrix%>%mutate(pop="latina437")
cyto.lat <-data.frame(name=laml.lat@cytoband.summary$Unique_Name,
                      ngene=laml.lat@cytoband.summary$nGenes,
                      ns=laml.lat@cytoband.summary$nSamples,
                      vc=laml.lat@cytoband.summary$Variant_Classification,
                      cb=laml.lat@cytoband.summary$Cytoband,
                      wpl=laml.lat@cytoband.summary$Wide_Peak_Limits,
                      q=laml.lat@cytoband.summary$qvalues)%>%
  mutate(pop="latina437")
gene.lat2 <-merge(gene.lat[,c(1,2,4,5)], cyto.lat[,c(1:3,6,7)], by.x="cb", by.y="name")
gene.lat2  <- gene.lat2%>% separate(cb, into = c("cb1","cb2"),sep = ":", remove = F)
# gene.lat3 <-merge(gene.lat2, lat437_whi390_diff_lesions.conf_95,
#                   by.x="cb2", by.y="region.diff", all.x=T)
laml.whi = readGistic(gisticAllLesionsFile = "Y:/ancestry/925_Gem-Extra_N-T_pileup/facets/w390unadj/w390unadj.all_lesions.conf_90.txt", 
                      gisticAmpGenesFile   = "Y:/ancestry/925_Gem-Extra_N-T_pileup/facets/w390unadj/w390unadj.amp_genes.conf_90.txt", 
                      gisticDelGenesFile   = "Y:/ancestry/925_Gem-Extra_N-T_pileup/facets/w390unadj/w390unadj.del_genes.conf_90.txt",
                      gisticScoresFile     = "Y:/ancestry/925_Gem-Extra_N-T_pileup/facets/w390unadj/w390unadj.scores.gistic",
                      cnLevel = "all",
                      isTCGA = FALSE,
                      verbose = TRUE)
gene.whi <- data.frame(gene=laml.whi@data$Hugo_Symbol,
                       vc=laml.whi@data$Variant_Classification,
                       vp=laml.whi@data$Variant_Type,
                       cb=laml.whi@data$Cytoband)%>%
  distinct()%>%mutate(pop="white390")

#cn.whi <-laml.whi@numericMatrix%>%mutate(pop="white390")
cyto.whi <-data.frame(name=laml.whi@cytoband.summary$Unique_Name,
                      ngene=laml.whi@cytoband.summary$nGenes,
                      ns=laml.whi@cytoband.summary$nSamples,
                      vc=laml.whi@cytoband.summary$Variant_Classification,
                      cb=laml.whi@cytoband.summary$Cytoband,
                      wpl=laml.whi@cytoband.summary$Wide_Peak_Limits,
                      q=laml.whi@cytoband.summary$qvalues)%>%
  mutate(pop="white390")
gene.whi2 <-merge(gene.whi[,c(1,2,4,5)], cyto.whi[,c(1:3,6,7)], by.x="cb", by.y="name")
gene.whi2  <- gene.whi2%>% separate(cb, into = c("cb1","cb2"),sep = ":", remove = F)
gene.whi3 <-merge(gene.whi2, lat437_whi390_diff_lesions.conf_95,
                  by.x="cb2", by.y="region.diff", all.x=T)
gene.2d <- data.frame(gene=intersect(gene.lat2$gene, gene.whi2$gene), pop2="both")
gene.lat.whi <-rbind(gene.lat2,gene.whi2)%>%
  distinct(gene,.keep_all = T)
gene.lat.whi <-merge(gene.lat.whi, gene.2d, by="gene", all.x=T)

png("coGisticChromPlot_latina_CNV1112.png",
    width = 6*333, height = 10*333,res = 300,pointsize = 9)
coGisticChromPlot(gistic1 = laml.lat, gistic2 = laml.whi,
                  g1Name = "Latina", g2Name = "Non-Hispanic White",
                  type = 'Amp', txtSize = 1.5,
                  cytobandTxtSize = 2)
dev.off()

png("coGisticChromPlot_latina_CNV_del1112.png",
    width = 6*333, height = 10*333,res = 300,pointsize = 9)
coGisticChromPlot(gistic1 = laml.lat, gistic2 = laml.whi,
                  g1Name = "Latina", g2Name = "Non-Hispanic White", 
                  type = 'Del', txtSize = 1.5,
                  cytobandTxtSize = 2)
dev.off()


####running logistic regression to test PIK3CA-APOBEC association
##adjust for all covariates
# Start with all 748 samples
lat <- inspire.sn.rna748

# Create mutation indicators
lat$PIK3CA_E542K <- 0L
lat$PIK3CA_E545K <- 0L
lat$PIK3CA_H1047 <- 0L
lat$PIK3CA_APOBEC <- 0L

# Identify mutations using your existing pi3kca.mut
lat <- inspire.sn.rna748

# Extract mutation type for all samples
lat$mut.type <- sapply(
  lat$PIK3CA_somaticMut,
  function(x) {
    if (is.na(x) || x == "") return(NA_character_)
    z <- strsplit(x, "\\|")[[1]]
    if (length(z) < 5) return(NA_character_)
    z[5]
  }
)

lat$mut.type2 <- sapply(
  strsplit(lat$mut.type, ":"),
  function(x) {
    if (length(x) >= 5) x[5] else x[1]
  }
)

# Create individual mutation indicators
lat$PIK3CA_E542K <- as.integer(
  lat$mut.type2 == "p.E542K"
)

lat$PIK3CA_E545K <- as.integer(
  lat$mut.type2 == "p.E545K"
)
table(lat$mut.type2)
lat$PIK3CA_H1047 <- as.integer(
  lat$mut.type2 %in%
    c("p.H1047Y", "p.H1047L",
      "p.H1047Q", "p.H1047R")
)

lat$PIK3CA_APOBEC <- as.integer(
  lat$mut.type2 %in%
    c("p.E365K", "p.E453K",
      "p.E542K", "p.E545K",
      "p.E726K")
)

# Set confirmed wild-type tumors to 0
wt <- !is.na(lat$PIK3CA.somaticMut01) &
  as.character(lat$PIK3CA.somaticMut01) == "0"

lat[wt, c(
  "PIK3CA_E542K",
  "PIK3CA_E545K",
  "PIK3CA_H1047",
  "PIK3CA_APOBEC"
)] <- 0L

# Missing mutation calls remain NA
missing_call <- is.na(lat$PIK3CA.somaticMut01)

lat[missing_call, c(
  "PIK3CA_E542K",
  "PIK3CA_E545K",
  "PIK3CA_H1047",
  "PIK3CA_APOBEC"
)] <- NA_integer_
table(lat$PIK3CA_E542K, useNA = "always")
table(lat$PIK3CA_E545K, useNA = "always")
table(lat$PIK3CA_H1047, useNA = "always")
table(lat$PIK3CA_APOBEC, useNA = "always")
# Restrict to samples with APOBEC deletion genotype
lat745 <- subset(lat, !is.na(apobec3B.del.copy))

# Check sample size
nrow(lat745)

# Verify mutation counts by deletion copy number
table(lat745$apobec3B.del.copy, lat745$PIK3CA_E542K)
table(lat745$apobec3B.del.copy, lat745$PIK3CA_E545K)
table(lat745$apobec3B.del.copy, lat745$PIK3CA_H1047)
table(lat745$apobec3B.del.copy, lat745$PIK3CA_APOBEC)
fit.E542K <- glm(
  PIK3CA_E542K ~apobec3B.del.copy +
    Native_American +dx_age +stage +PAM50 +TMB+dataset2,
  data = lat745,family = binomial())
summary(fit.E542K)
# Call:
#   glm(formula = PIK3CA_E542K ~ apobec3B.del.copy + Native_American + 
#         dx_age + stage + PAM50 + TMB + dataset2, family = binomial(), 
#       data = lat745)
# 
# Coefficients:
#                    Estimate  Std.Error  z value Pr(>|z|)  
# (Intercept)       -2.318786   1.047883   -2.21    0.027 *
# apobec3B.del.copy  0.344229   0.267803    1.29    0.199  
# Native_American   -1.177621   1.053722   -1.12    0.264  
# dx_age            -0.000299   0.017654   -0.02    0.986  
# stage2            -0.098879   0.399944   -0.25    0.805  
# stage3            -0.307270   0.548971   -0.56    0.576  
# stage4            -0.137930   0.804146   -0.17    0.864  
# PAM50Normal        0.273554   0.660442    0.41    0.679  
# PAM50LumB         -0.045275   0.392317   -0.12    0.908  
# PAM50Her2         -1.962857   1.057442   -1.86    0.063 .
# PAM50Basal        -2.042865   1.060295   -1.93    0.054 .
# TMB                0.032050   0.052847    0.61    0.544  
# dataset2Inspire   -0.010904   0.356794   -0.03    0.976  
fit.E545K <- glm(
  PIK3CA_E545K ~apobec3B.del.copy +
    Native_American +dx_age +stage +PAM50 +TMB+dataset2,
  data = lat745,family = binomial())
summary(fit.E545K)
# glm(formula = PIK3CA_E545K ~ apobec3B.del.copy + Native_American + 
#       dx_age + stage + PAM50 + TMB + dataset2, family = binomial(), 
#     data = lat745)
# 
# Coefficients:
#                    Estimate Std. Error z value Pr(>|z|)    
# (Intercept)        -3.0883     0.9462   -3.26  0.00110 ** 
# apobec3B.del.copy   0.8018     0.2254    3.56  0.00037 ***
# Native_American    -0.3382     0.8784   -0.39  0.70020    
# dx_age              0.0144     0.0158    0.91  0.36327    
# stage2             -0.6040     0.3813   -1.58  0.11317    
# stage3              0.2575     0.4114    0.63  0.53143    
# stage4              0.1244     0.6772    0.18  0.85427    
# PAM50Normal        -0.5668     0.7744   -0.73  0.46416    
# PAM50LumB          -0.3579     0.3639   -0.98  0.32528    
# PAM50Her2          -0.5755     0.4999   -1.15  0.24962    
# PAM50Basal         -2.4381     1.0512   -2.32  0.02038 *  
# TMB                 0.0555     0.0364    1.52  0.12763    
# dataset2Inspire    -0.4248     0.3154   -1.35  0.17811  

fit.H1047 <- glm(
  PIK3CA_H1047 ~apobec3B.del.copy +
    Native_American +dx_age +stage +PAM50 + TMB+ dataset2,
  data = lat745,family = binomial())
summary(fit.H1047)
# glm(formula = PIK3CA_H1047 ~ apobec3B.del.copy + Native_American + 
#       dx_age + stage + PAM50 + TMB + dataset2, family = binomial(), 
#     data = lat745)
# 
# Coefficients:
#   Estimate Std. Error z value Pr(>|z|)    
# (Intercept)        -1.7223     0.6370   -2.70  0.00686 ** 
# apobec3B.del.copy   0.0984     0.1621    0.61  0.54377    
# Native_American    -0.2454     0.5998   -0.41  0.68241    
# dx_age              0.0114     0.0105    1.09  0.27648    
# stage2             -0.1615     0.2402   -0.67  0.50131    
# stage3             -0.0275     0.3091   -0.09  0.92908    
# stage4             -0.4054     0.5227   -0.78  0.43796    
# PAM50Normal        -1.6907     0.7456   -2.27  0.02337 *  
# PAM50LumB          -0.5389     0.2515   -2.14  0.03215 *  
# PAM50Her2          -0.3173     0.3179   -1.00  0.31827    
# PAM50Basal         -1.6672     0.4578   -3.64  0.00027 ***
# TMB                 0.0107     0.0323    0.33  0.74062    
# dataset2Inspire     0.1573     0.2127    0.74  0.45959 

fit.APOBEC <- glm(
  PIK3CA_APOBEC ~apobec3B.del.copy + TMB+
    Native_American +dx_age +stage +PAM50 +dataset2,
  data = lat745,family = binomial())
summary(fit.APOBEC)
# Call:
#   glm(formula = PIK3CA_APOBEC ~ apobec3B.del.copy + TMB + Native_American + 
#         dx_age + stage + PAM50 + dataset2, family = binomial(), data = lat745)
# 
# Coefficients:
#   Estimate Std. Error z value Pr(>|z|)    
# (Intercept)       -2.013184   0.721883   -2.79  0.00529 ** 
# apobec3B.del.copy  0.675741   0.177658    3.80  0.00014 ***
# TMB                0.051614   0.030250    1.71  0.08796 .  
# Native_American   -0.606435   0.690673   -0.88  0.37993    
# dx_age             0.008280   0.012063    0.69  0.49249    
# stage2            -0.360386   0.279671   -1.29  0.19754    
# stage3            -0.000805   0.340927    0.00  0.99812    
# stage4            -0.046890   0.539831   -0.09  0.93078    
# PAM50Normal       -0.174197   0.522458   -0.33  0.73882    
# PAM50LumB         -0.222470   0.274637   -0.81  0.41791    
# PAM50Her2         -0.900704   0.427055   -2.11  0.03494 *  
# PAM50Basal        -2.398129   0.755623   -3.17  0.00151 ** 
# dataset2Inspire   -0.244846   0.242419   -1.01  0.31249

# Five APOBEC-related PIK3CA mutations:
#   Each additional copy of the APOBEC3A/B deletion is associated with approximately 2-fold higher odds of carrying an APOBEC-related PIK3CA mutation (P = 0.000081).
# 
# PIK3CA E545K:
#   Each additional deletion copy is associated with approximately 2.27-fold higher odds of carrying E545K (P = 0.00022).
# 
# PIK3CA E542K:
#   The association is positive but not statistically significant after adjustment (OR = 1.42, P = 0.183).
# 
# PIK3CA H1047:
#   There is no statistically significant association (OR = 1.11, P = 0.523).
# 
# These findings support a specific relationship between germline APOBEC3A/B deletion and APOBEC-associated PIK3CA mutations, rather than a general increase in all PIK3CA mutation types.

###Supplemental Figure S10, Figure S10
#to answer whether association of CE10 and APOBEC deletion is due to 
#CE10-SBS2 association or CE10-SBS13 association
#### first, investigate of association of CE10 and SBS2/SBS13 
#under the condition of with and without APOBEC deletion 

# Coefficients:
df3apo0 <-subset(df3, apobec3B.del.copy ==0)%>%droplevels()
table(df3$apobec3B.del.copy);table(df3apo0$apobec3B.del.copy)

ce10_violin_binary <- function(data, xvar, xlabels, xlabel, tag) {
  # p-value (Wilcoxon) for 2 groups
  form <- as.formula(paste("CE10 ~", xvar))
  pval <- wilcox.test(form, data = data)$p.value
  labp <- paste0("P = ", signif(pval, 2))
  ymax <- max(data$CE10, na.rm = TRUE)
  
  ggplot(data, aes_string(x = xvar, y = "CE10", fill = xvar)) +
    geom_violin(
      trim   = TRUE,
      width  = 0.4,
      alpha  = 0.4,
      #aes_string(colour = xvar),
      colour ="brown4",
      fill   = NA,
      scale  = "width"
    ) +
    ggbeeswarm::geom_quasirandom(
      aes_string(colour = xvar, shape = xvar),
      width = 0.4,
      size  = 1.5,
      alpha = 0.45,
      show.legend = FALSE
    ) +
    geom_boxplot(
      width = 0.20, outlier.shape = NA, fatten = 3,
      fill  = NA,
      colour = "black", linewidth = 0.6
    ) +
    scale_x_discrete(labels = xlabels) +
    scale_fill_manual(values   = c("0" = "magenta", "1" = "#006ddb")) +
    scale_colour_manual(values = c("0" = "magenta", "1" = "#006ddb")) +
    scale_shape_manual(values  = c("0" = 16, "1" = 16)) +
    coord_cartesian(ylim = c(0, ymax * 1.10)) +
    # annotate("text", x = 1.5, y = ymax * 1.05,
    #          label = labp, size = 2.5) +
    labs(x = xlabel, y = "CE10") +
    mytheme + labs(tag = tag)
}

str(df3$apobec3B.del.copy)
sbs2apo012_min <- min(df3$SBS2[df3$SBS2cat01 == 1], na.rm = TRUE)
sbs2apo012_max <- max(df3$SBS2[df3$SBS2cat01 == 1], na.rm = TRUE)
lab_sbs2apo012 <- c(
  "0" = "No (0)",
  "1" = sprintf("Yes (%.2f-%.2f)", sbs2apo012_min, sbs2apo012_max)
)
pG.apo012 <- ce10_violin_binary(
  data    = df3,
  xvar    = "SBS2cat01",
  xlabels = lab_sbs2apo012,
  xlabel  = "SBS2 > 0 & APOBEC3A/B (012)",
  tag     = "A"
)
pG2.apo012 <-pG.apo012 + theme(plot.margin = margin(t = 3, r = 3, b = 3, l = 1))
plot(pG2.apo012)
summary(lm(CE10 ~ SBS2cat01 + Native_American +factor(stage) + dx_age+ TMB + PAM50,data=df3))
# Coefficients:
#                 Estimate   Std.Error t value Pr(>|t|)    
# (Intercept)      0.030580   0.021593    1.42  0.15718    
# SBS2cat011       0.014841   0.007720    1.92  0.05498 .  
# Native_American  0.073173   0.020395    3.59  0.00036 ***
# factor(stage)2  -0.015911   0.008449   -1.88  0.06012 .  
# factor(stage)3  -0.010722   0.010643   -1.01  0.31406    
# factor(stage)4  -0.047232   0.016135   -2.93  0.00354 ** 
# dx_age           0.000471   0.000348    1.36  0.17586    
# TMB             -0.000602   0.001119   -0.54  0.59078    
# PAM50LumB        0.007891   0.008866    0.89  0.37380    
# PAM50Her2        0.042150   0.011557    3.65  0.00029 ***
# PAM50Basal       0.008815   0.011179    0.79  0.43064    
# PAM50Normal      0.053212   0.019966    2.67  0.00788 ** 
#   ---

# Labels for SBS2cat01: No(0), Yes(min-max)
sbs2apo0_min <- min(df3apo0$SBS2[df3apo0$SBS2cat01 == 1], na.rm = TRUE)
sbs2apo0_max <- max(df3apo0$SBS2[df3apo0$SBS2cat01 == 1], na.rm = TRUE)
lab_sbs2apo0 <- c(
  "0" = "No (0)",
  "1" = sprintf("Yes (%.2f-%.2f)", sbs2apo0_min, sbs2apo0_max)
)
pG.apo0 <- ce10_violin_binary(
  data    = df3apo0,
  xvar    = "SBS2cat01",
  xlabels = lab_sbs2apo0,
  xlabel  = "SBS2 > 0 & APOBEC3A/B (0)",
  tag     = "B"
)
pG2.apo0 <-pG.apo0 + theme(plot.margin = margin(t = 3, r = 3, b = 3, l = 1))
plot(pG2.apo0)
summary(lm(CE10 ~ SBS2cat01 + Native_American +factor(stage) + dx_age+ TMB + PAM50,data=df3apo0))
# Coefficients:
#                   Estimate  Std.Error  t value Pr(>|t|)  
# (Intercept)      0.0644060  0.0294900    2.18    0.030 *
# SBS2cat011       0.0160044  0.0106166    1.51    0.155  
# Native_American  0.0318463  0.0281195    1.13    0.258  
# factor(stage)2  -0.0109252  0.0113167   -0.97    0.335  
# factor(stage)3  -0.0136555  0.0142866   -0.96    0.340  
# factor(stage)4  -0.0500959  0.0227109   -2.21    0.028 *
# dx_age          -0.0000236  0.0004759   -0.05    0.961  
# TMB             -0.0007786  0.0014855   -0.52    0.601  
# PAM50LumB        0.0018046  0.0117439    0.15    0.878  
# PAM50Her2        0.0271692  0.0167536    1.62    0.106  
# PAM50Basal       0.0179134  0.0145658    1.23    0.220  
# PAM50Normal      0.0598500  0.0276779    2.16    0.031 *

SBS13apo012_min <- min(df3$SBS13[df3$SBS13cat01 == 1], na.rm = TRUE)
SBS13apo012_max <- max(df3$SBS13[df3$SBS13cat01 == 1], na.rm = TRUE)
lab_SBS13apo012 <- c(
  "0" = "No (0)",
  "1" = sprintf("Yes (%.2f-%.2f)", SBS13apo012_min, SBS13apo012_max)
)
pG.apo012sbs13 <- ce10_violin_binary(
  data    = df3,
  xvar    = "SBS13cat01",
  xlabels = lab_SBS13apo012,
  xlabel  = "SBS13 > 0 & APOBEC3A/B(012)",
  tag     = "C"
)
pG2.apo012sbs13<-pG.apo012sbs13 + theme(plot.margin = margin(t = 3, r = 3, b = 3, l = 1))
plot(pG2.apo012sbs13)
summary(lm(CE10 ~ SBS13cat01 + Native_American +factor(stage) + dx_age+ TMB + PAM50,data=df3))
# Coefficients:
#                  Estimate  Std.Error  t value Pr(>|t|)    
# (Intercept)      0.032510   0.021641    1.50  0.13352    
# SBS13cat011      0.010766   0.008903    1.21  0.23446    
# Native_American  0.074577   0.020440    3.65  0.00028 ***
# factor(stage)2  -0.014777   0.008488   -1.74  0.08216 .  
# factor(stage)3  -0.010387   0.010676   -0.97  0.33097    
# factor(stage)4  -0.047330   0.016196   -2.92  0.00359 ** 
# dx_age           0.000499   0.000350    1.43  0.15434    
# TMB             -0.000564   0.001133   -0.50  0.61868    
# PAM50LumB        0.005974   0.008900    0.67  0.50226    
# PAM50Her2        0.041427   0.011874    3.49  0.00052 ***
# PAM50Basal       0.003060   0.011104    0.28  0.78294    
# PAM50Normal      0.051298   0.020007    2.56  0.01057 *  

# Labels for SBS13cat01: No(0), Yes(min-max)
SBS13apo0_min <- min(df3apo0$SBS13[df3apo0$SBS13cat01 == 1], na.rm = TRUE)
SBS13apo0_max <- max(df3apo0$SBS13[df3apo0$SBS13cat01 == 1], na.rm = TRUE)
lab_SBS13apo0 <- c(
  "0" = "No (0)",
  "1" = sprintf("Yes (%.2f-%.2f)", SBS13apo0_min, SBS13apo0_max)
)
pG.apo0sbs13 <- ce10_violin_binary(
  data    = df3apo0,
  xvar    = "SBS13cat01",
  xlabels = lab_SBS13apo0,
  xlabel  = "SBS13 > 0 & APOBEC3A/B(0)",
  tag     = "D"
)
pG2.apo0sbs13 <-pG.apo0sbs13 + theme(plot.margin = margin(t = 3, r = 3, b = 3, l = 1))
summary(lm(CE10 ~ SBS13cat01 + Native_American +factor(stage) + dx_age+ TMB + PAM50,data=df3apo0))
# Coefficients:
#                   Estimate   Std.Error t value  Pr(>|t|)  
# (Intercept)      0.0684814  0.0294629    2.32    0.021 *
# SBS13cat011      0.0050578  0.0125464    0.40    0.687  
# Native_American  0.0316161  0.0282007    1.12    0.263  
# factor(stage)2  -0.0098825  0.0113305   -0.87    0.384  
# factor(stage)3  -0.0135316  0.0143302   -0.94    0.346  
# factor(stage)4  -0.0479370  0.0227660   -2.11    0.036 * 
# dx_age          -0.0000207  0.0004778   -0.04    0.965  
# TMB             -0.0006276  0.0014920   -0.42    0.674  
# PAM50LumB        0.0005017  0.0117849    0.04    0.966  
# PAM50Her2        0.0269478  0.0170772    1.58    0.115  
# PAM50Basal       0.0130236  0.0147827    0.88    0.379  
# PAM50Normal      0.0565316  0.0276710    2.04    0.042 *

###test CE10-APOBEC association in samples without SBS2 and SBS13 signature
df3noSBS2n13 <-subset(df3, SBS2==0&SBS13==0)

p33noSBS2_SBS13 <- make_panel(df3noSBS2n13, "deletion.copy", "CE10", 
                              show_xlab = TRUE, xlab_txt = "Copy of APOBEC3A/B deletion & SBS2(0) & SBS13(0)",
                              ylab_txt = "CE10",tag = "E") 

plot(p33noSBS2_SBS13)

top_fig6s    <- plot_grid(pG.apo012,pG2.apo0,   nrow = 1, align = "h")
middle_fig6s <- plot_grid(pG2.apo012sbs13, pG2.apo0sbs13, nrow = 1, align = "h")
bottom_fig6s <-plot_grid(p33noSBS2_SBS13, nrow = 1, align = "h")
Fig6s <- plot_grid(top_fig6s, middle_fig6s,bottom_fig6s, ncol = 1, align = "v")

png("figure_S10.png",
    width = 7*333, height = 7*333, res = 300, pointsize = 9)
Fig6s
dev.off()
summary(lm(CE10 ~ as.numeric(apobec3B.del.copy) + Indigenous_American + TMB + PAM50 + 
             dx_age + factor(stage) + dataset2, data=df3noSBS2n13))
# Call:
#   lm(formula = CE10 ~ as.numeric(apobec3B.del.copy) + Indigenous_American + 
#        TMB + PAM50 + dx_age + factor(stage) + dataset2, data = df3noSBS2n13)
# 
# Residuals:
#   Min      1Q  Median      3Q     Max 
# -0.1560 -0.0633 -0.0310  0.0458  0.3350 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)   
# (Intercept)                    0.022674   0.028039    0.81   0.4192   
# as.numeric(apobec3B.del.copy)  0.014095   0.007796    1.81   0.0714 . 
# Indigenous_American            0.066601   0.028070    2.37   0.0182 * 
# TMB                           -0.000740   0.001619   -0.46   0.6478   
# PAM50LumB                     -0.002968   0.011418   -0.26   0.7951   
# PAM50Her2                      0.046458   0.018872    2.46   0.0143 * 
# PAM50Basal                     0.012052   0.014695    0.82   0.4127   
# PAM50Normal                    0.063881   0.023180    2.76   0.0062 **
# dx_age                         0.000651   0.000450    1.45   0.1488   
# factor(stage)2                -0.022144   0.011172   -1.98   0.0482 * 
# factor(stage)3                -0.016656   0.014013   -1.19   0.2354   
# factor(stage)4                -0.039217   0.023306   -1.68   0.0933 . 
# dataset2Inspire                0.001074   0.009645    0.11   0.9114   
#########sensitivity test of SBS2,SBS13 with APOBEC deletion
inspire.sn.rna658 <- subset(i1136.inspire.sn6,race=="latina" & count_mutation>=25)[,1:498]%>%droplevels()
inspire.sn.rna436 <- subset(i1136.inspire.sn6,race=="latina" & count_mutation>=50)[,1:498]%>%droplevels()

t1136 <-i1136.inspire.sn6%>%mutate(across(where(is.character), ~na_if(trimws(.), "")))
i1072.inspire.sn6 <-t1136[which(!is.na(t1136$PAM50)),]
i1061.inspire.sn6 <-i1136.inspire.sn6[which(!is.na(i1136.inspire.sn6$CE9)),]
table(i1061.inspire.sn6$race);table(i1061.inspire.sn6$dataset2)

i749.inspire <-subset(i1061.inspire.sn6, dataset2=="Inspire")
str.i749.inspire<-structure_df(i749.inspire)
i749.inspire7 <- i749.inspire %>%
  mutate(across(220:4793, ~ {
    m <- mean(., na.rm = TRUE)
    s <- sd(., na.rm = TRUE)
    if (!is.finite(s) || s == 0) s <- 1
    (. - m) / s
  }))
##make INSPIRE data ready for test
i749.inspire7$race<-factor(i749.inspire7$race, levels = c("white","latina"))
str(i749.inspire7$race)
i749.inspire7$pam50.genefu<-factor(i749.inspire7$pam50.genefu, levels = c("LumA","Normal","LumB","Her2","Basal"))
i749.inspire7$recurrence01 <-ifelse(i749.inspire7$recurrence=="Yes",1,0)
str.i749.inspire7 <-structure_df(i749.inspire7)
pheno684immG<-subset(i749.inspire7,recurrence%in%c("Yes","No"))%>%droplevels()
pheno359immG <-subset(i749.inspire7,race=="white")%>%droplevels()
pheno392immG <-subset(i749.inspire7,race=="latina")%>%droplevels()

i312clbcs <-subset(i1061.inspire.sn6, dataset2=="CLBCS")
i312clbcs7 <- i312clbcs %>%
  mutate(across(220:4793, ~ {
    m <- mean(., na.rm = TRUE)
    s <- sd(., na.rm = TRUE)
    if (!is.finite(s) || s == 0) s <- 1
    (. - m) / s
  }))
##make CLBCS data ready for test
i312clbcs7$PAM50 <-factor(i312clbcs7$PAM50,
                          levels = c("LumA","Normal","LumB","Her2","Basal") )
i312clbcs7$recurrence01 <-ifelse(i312clbcs7$recurrence=="Yes",1,0)
i312clbcs7$apobec3B.del.copy <-as.numeric(i312clbcs7$apobec3B.del.copy)
i312clbcs7$stage <-factor(i312clbcs7$stage, levels=c('1','2','3','4'))
s305k8mut.rna9<-subset(i312clbcs7, stage !='4')%>%droplevels()
table(s305k8mut.rna9$stage);table(s305k8mut.rna9$recurrence);table(i312clbcs7$HER2)
s293k8mut.rna9 <-subset(s305k8mut.rna9, HER2 %in% c("Negative",  "Positive"))%>%droplevels()

## combine H/L samples from INSPIRE  and CLBCS for test
##input data for H/L combination from CLBCS and INSPIRE
head(rna312a)[1:3,1:3]
rna312a[, -1] <- lapply(rna312a[, -1], function(x) as.integer(round(x)))
head(rna312a)[1:3,1:6]
dim(rna749info);head(rna749info)[1:4,1:4]
rna1061 <- get.row.name(merge(rna749info,rna312a,by.y="gene", by.x=0))
head(rna1061)[1:3,1:3]

latina2set <- subset(i1136.inspire.sn6, race=="latina")%>%filter(!is.na(CE9))
str.latina2set <-structure_df(latina2set)
#latina2set$x.id.batch <-ifelse(is.na(latina2set$x.id.batch), latina2set$Tumor_Sample_Barcode,latina2set$x.id.batch)
intersect(colnames(rna1061),latina2set$x.id.batch)
rna703 <-rna1061[,c("Length", latina2set$x.id.batch)] 
head(rna703)[1:3,1:3]
y.rna703 <- DGEList(rna703[,-1], group=factor(latina2set$dataset2),
                    genes=rna703[,1,drop=F])
options(digits=3)
y.rna703$samples
# # 
# # #Filtering to remove lowly expressed gene, 5/12=0.4,  at least 5 counts per library, here min lib size is around 12 million.  
keep <- rowSums(cpm(y.rna703) > 0.2) >= 5
table(keep)
y.rna703 <- y.rna703[keep, , keep.lib.sizes=FALSE]
# # 
# # # Normalization for composition bias by trimmed mean of M values (TMM) 
y.rna703 <- calcNormFactors(y.rna703)
y.rna703$samples
# # 
# # # convert the read counts into log2-counts-per-million (logCPM) values.
rna703.logCPM <- cpm(y.rna703, prior.count=2, log=TRUE)
dim(rna703.logCPM)
head(rna703.logCPM)[1:3,1:3]

# # convert to FPKM
rna703.fpkm <- as.data.frame(rpkm(y.rna703, gene.length=y.rna703$genes$Length))
head(rna703.fpkm)[1:4,1:4];dim(rna703.fpkm)

img <-intersect(row.names(rna703.logCPM),colnames(latina2set) )
latina2set.img <-as.data.frame(t(rna703.logCPM[img,]))

i703.inspire.sn6 <-subset(i1061.inspire.sn6, race=="latina")
str.i703.inspire.sn6 <- structure_df(i703.inspire.sn6)
i703.inspire.sn7 <-merge(i703.inspire.sn6[,1:1539],latina2set.img,
                         by.x="x.id.batch", by.y=0)
str.i703.inspire.sn7 <-structure_df(i703.inspire.sn7)
i703.inspire.sn8 <- i703.inspire.sn7 %>%
  mutate(across(220:4775, ~ {
    m <- mean(., na.rm = TRUE)
    s <- sd(., na.rm = TRUE)
    if (!is.finite(s) || s == 0) s <- 1
    (. - m) / s
  }))
str.i703.inspire.sn8 <-structure_df(i703.inspire.sn8)
i703.inspire.sn8$PAM50 <-factor(i703.inspire.sn8$PAM50,levels = c("LumA","Normal","LumB","Her2","Basal"))
i703.inspire.sn8$stage <-factor(i703.inspire.sn8$stage,levels = c(1, 2, 3, 4))
i703.inspire.sn8$dataset2<-factor(i703.inspire.sn8$dataset2)

i703.inspire.sn8.assoc <-lapply(c(246:4775),function(i){
  #i=which(colnames(i703.inspire.sn8)=="SLAMF7")
  cor718sig.IA <- cor.test(i703.inspire.sn8[[colnames(i703.inspire.sn8)[i]]],i703.inspire.sn8$Native_American, method = "spearman", exact = F)
  sig.5var <-summary(lm(eval(as.symbol(colnames(i703.inspire.sn8)[i])) ~ dx_age + Native_American  + factor(stage) 
                        + PAM50 +dataset2,  data = i703.inspire.sn8))
  apo.5var <-summary(lm(eval(as.symbol(colnames(i703.inspire.sn8)[i])) ~ apobec3B.del.copy + dx_age + Native_American + stage + PAM50 + dataset2, 
                        data = i703.inspire.sn8))
  var.sig <- colnames(i703.inspire.sn8[i])
  apobec.cor <-cor.test(i703.inspire.sn8[[colnames(i703.inspire.sn8)[i]]],i703.inspire.sn8$apobec3B.del.copy,
                        method = "spearman",exact = F)
  CE10.cor <- cor.test(i703.inspire.sn8[[colnames(i703.inspire.sn8)[i]]],i703.inspire.sn8$CE10,
                       method = "spearman",exact = F)
  CE9.cor  <- cor.test(i703.inspire.sn8[[colnames(i703.inspire.sn8)[i]]],i703.inspire.sn8$CE9,
                       method = "spearman",exact = F)
  
  res <- data.frame(
    sig=colnames(i703.inspire.sn8)[i],
    p.IA=cor718sig.IA$p.value,
    IA_est = unname(cor718sig.IA$estimate), 
    # IA_low = cor718sig.IA$conf.int[1],
    # IA_high = cor718sig.IA$conf.int[2],
    estimate.Sig.age.5var = sig.5var$coefficients[2,1],
    std.Sig.age.5var = sig.5var$coefficients[2,2],
    p.Sig.age.5var= sig.5var$coefficients[2,4],
    p.Sig.IA.5var= sig.5var$coefficients[3,4],
    std.Sig.IA.5var= sig.5var$coefficients[3,2],
    est.Sig.IA.5var= sig.5var$coefficients[3,1],
    estimate.Sig.stage2.5var = sig.5var$coefficients[4,1],
    p.Sig.stage2.5var= sig.5var$coefficients[4,4],
    estimate.Sig.stage3.5var = sig.5var$coefficients[5,1],
    p.Sig.stage3.5var= sig.5var$coefficients[5,4],
    estimate.Sig.stage4.5var = sig.5var$coefficients[6,1],
    p.Sig.stage4.5var= sig.5var$coefficients[6,4],
    estimate.Sig.pam50Normal.5var = sig.5var$coefficients[7,1],
    p.Sig.pam50Normal.5var= sig.5var$coefficients[7,4],
    est.Sig.pam50LumB.5var = sig.5var$coefficients[8,1],
    p.Sig.pam50LumB.5var= sig.5var$coefficients[8,4],
    est.Sig.pam50Her2.5var = sig.5var$coefficients[9,1],
    p.Sig.pam50Her2.5var= sig.5var$coefficients[9,4],
    est.Sig.pam50Basal.5var = sig.5var$coefficients[10,1],
    p.Sig.pam50Basal.5var= sig.5var$coefficients[10,4],
    est.Sig.dataset2.5var = sig.5var$coefficients[11,1],
    p.Sig.dataset2.5var= sig.5var$coefficients[11,4],
    estimate.Sig.apobec.5var = apo.5var$coefficients[2,1],
    std.Sig.apobec.5var = apo.5var$coefficients[2,2],
    p.Sig.apobec.5var = apo.5var$coefficients[2,4],
    p.apobec.cor703 = apobec.cor$p.value,
    rho.apobec.cor703=apobec.cor$estimate,
    p.CE10.cor703 = CE10.cor$p.value,
    rho.CE10.cor703 = unname(CE10.cor$estimate),
    p.CE9.cor703 = CE9.cor$p.value,
    rho.CE9.cor703 = unname(CE9.cor$estimate)
  )
  return(res)
})%>%bind_rows()

intersect(variable.annotation$Variable2,colnames(latina2set.img))
i703.inspire.sn8.assoc2 <-merge(i703.inspire.sn8.assoc, by.x="sig", 
                                variable.annotation,by.y="Variable2", all.x=T )
i703.inspire.sn8.assoc3 <-merge(i703.inspire.sn8.assoc2, gene.cellstate_clean, 
                                by.x="sig", by.y="gene", all.x=T)
library(dplyr)
i703.inspire.sn8.assoc3 <- i703.inspire.sn8.assoc3 %>%
  mutate(
    test_family = case_when(
      Variable_annotation == "ecotype_value" ~
        "Ecotype",
      
      Variable_annotation == "ecotype_cell_state_value" ~
        "EcoTyper_cell_state",
      
      Variable_annotation == "Wolf_68_signature" ~
        "Wolf_Expression_Signature",
      
      Variable_annotation == "CIBERSORTx_cell_type_abundance" ~
        "CIBERSORTx",
      
      Variable_annotation == "xCell_cell_type_enrichment_score" ~
        "xCell",
      
      Variable_annotation == "TME-related_gene" ~
        "TME-related_gene",
      
      Variable_annotation == "transposable_element" ~
        "Transposable_element",
      
      TRUE ~ NA_character_
    )
  ) %>%
  group_by(test_family) %>%
  mutate(
    # Primary analysis:
    # BH correction of P values from adjusted regression
    FDR.IA.adjusted_model = p.adjust(
      p.Sig.IA.5var,
      method = "BH"
    ),
    
    FDR.apobec.adjusted_model = p.adjust(
      p.Sig.apobec.5var,
      method = "BH"
    ),
    
    # Sensitivity analysis:
    # BH correction of unadjusted Spearman correlation P values
    FDR.IA.spearman = p.adjust(
      p.IA,
      method = "BH"
    ),
    
    FDR.apobec.spearman = p.adjust(
      p.apobec.cor703,
      method = "BH"
    )
  ) %>%
  ungroup()
i703.inspire.sn8.assoc4 <-i703.inspire.sn8.assoc3[,c(1,103,29,30,107,26:28,105,2,3,106,7:9,104, 4:6,10:25,31:102)]%>%
  arrange(p.apobec.cor703)
i703.inspire.sn8.assoc5 <-merge(ecotypes[,c(1,4)],i703.inspire.sn8.assoc4,  by.x="ID",by.y="sig",all.y=T)
i703.inspire.sn8.assoc6 <-merge(marker46,i703.inspire.sn8.assoc5,  by.x="id",by.y="ID",all.y=T)
colnames(i703.inspire.sn8.assoc6)
TableS12C <-i703.inspire.sn8.assoc6[,c(1,48,2:43,49:111)]%>%
  arrange(note,order)
#write.csv(TableS12C, "TableS12C.csv", row.names = F,na="")

i749.inspire7.assoc <-lapply(c(246:487,1540:4793),function(i){
  i=which(colnames(i749.inspire7)=="CE9")
  marker <- colnames(i749.inspire7)[i]
  
  # explicitly define the two groups
  x_HL <- i749.inspire7[[marker]][i749.inspire7$race == "latina"]
  x_NHW <- i749.inspire7[[marker]][i749.inspire7$race == "white"]
  # remove NA values
  x_HL  <- x_HL[!is.na(x_HL)]; x_NHW <- x_NHW[!is.na(x_NHW)]
  
  # Wilcoxon test: H/L - NHW
  srace <- wilcox.test(x_HL,x_NHW,conf.int = TRUE,conf.level = 0.95,exact = FALSE,alternative = "two.sided")
  
  sig.4var <-summary(lm(eval(as.symbol(colnames(i749.inspire7)[i])) ~ dx_age + race + factor(stage) + pam50.genefu, data = i749.inspire7))
  #sIA <-summary(lm(eval(as.symbol(colnames(i749.inspire7)[i])) ~ Native_American + race, data = i749.inspire7))
  cor392sig.IA <- cor.test(pheno392immG[[colnames(pheno392immG)[i]]],pheno392immG$Native_American)
  #swhite <-summary(lm(eval(as.symbol(colnames(i749.inspire7)[i])) ~ White3 + race,data = i749.inspire7))
  cor359whi <-cor.test(pheno359immG[[colnames(pheno392immG)[i]]],pheno359immG$White3)
  sig.recur <- summary(glm( recurrence01 ~ eval(as.symbol(colnames(i749.inspire7)[i])) ,
                          data = pheno684immG, family = "binomial"))
  sig.recur.adj4var <- summary(glm( recurrence01 ~ eval(as.symbol(colnames(i749.inspire7)[i])) + dx_age + race + stage + pam50.genefu + Native_American,
                                    data = pheno684immG, family = "binomial"))
  apo.recur.adj4var <- summary(glm( recurrence01 ~ apobec3B.del.copy + dx_age + race + stage + pam50.genefu + Native_American,
                                    data = pheno684immG, family = "binomial"))
  # summary(glm( recurrence01 ~ apobec3B.del.copy + dx_age + race + stage, data = pheno684immG, family = "binomial"))
  var.sig <- colnames(i749.inspire7[i])
  apobec.cor <-cor.test(i749.inspire7[[colnames(i749.inspire7)[i]]],i749.inspire7$apobec3B.del.copy,
                        method = "spearman",exact = F)
  CE10.cor <- cor.test(i749.inspire7[[colnames(i749.inspire7)[i]]],i749.inspire7$CE10,
                       method = "spearman",exact = F)
  CE9.cor  <- cor.test(i749.inspire7[[colnames(i749.inspire7)[i]]],i749.inspire7$CE9,
                       method = "spearman",exact = F)
  sum_sig <- i749.inspire7 %>% 
    dplyr::group_by(race) %>% 
    dplyr::summarise(q5 = quantile(!!sym(var.sig), probs = 0.05),
                     q25 = quantile(!!sym(var.sig), probs = 0.25),
                     median = median(!!sym(var.sig)),
                     q75 = quantile(!!sym(var.sig), probs = 0.75),
                     mean = mean(!!sym(var.sig), na.rm = TRUE))
  sum_sig <-as.data.frame(sum_sig)
  sum_sig$sig <-var.sig
  sum_sig<-sum_sig%>%arrange(race)
  res <- data.frame(sig=colnames(i749.inspire7)[i],
                    q5.latina = sum_sig[2,2], q5.white = sum_sig[1,2],
                    q25.latina = sum_sig[2,3], q25.white = sum_sig[1,3],
                    median.latina = sum_sig[2,4], median.white = sum_sig[1,4],
                    q75.latina = sum_sig[2,5], q75.white = sum_sig[1,5],
                    mean.latina = sum_sig[2,6], mean.white = sum_sig[1,6],
                    p.race.Wilcox.test=srace$p.value,
                    hl_est   <- unname(srace$estimate),      # Hodges-Lehmann difference
                    hl_low   <- srace$conf.int[1],
                    hl_high  <- srace$conf.int[2],
                    p.cor.Sig.white3.nhw359=cor359whi$p.value,
                    rho.cor.Sig.white3.nhw359=cor359whi$estimate,
                    p.cor.Sig.IA.latina392=cor392sig.IA$p.value,
                    rho.cor.Sig.IA.latina392=cor392sig.IA$estimate,
                    estimate.Sig.age.4var = sig.4var$coefficients[2,1],
                    p.Sig.age.4var= sig.4var$coefficients[2,4],
                    estimate.Sig.race.4var = sig.4var$coefficients[3,1],
                    p.Sig.race.4var= sig.4var$coefficients[3,4],
                    estimate.Sig.stage2.4var = sig.4var$coefficients[4,1],
                    p.Sig.stage2.4var= sig.4var$coefficients[4,4],
                    estimate.Sig.stage3.4var = sig.4var$coefficients[5,1],
                    p.Sig.stage2.4var= sig.4var$coefficients[5,4],
                    estimate.Sig.stage4.4var = sig.4var$coefficients[6,1],
                    p.Sig.stage4.4var= sig.4var$coefficients[6,4],
                    estimate.Sig.pam50Normal.4var = sig.4var$coefficients[7,1],
                    p.Sig.pam50Normal.4var= sig.4var$coefficients[7,4],
                    est.Sig.pam50LumB.4var = sig.4var$coefficients[8,1],
                    p.Sig.pam50LumB.4var= sig.4var$coefficients[8,4],
                    est.Sig.pam50Her2.4var = sig.4var$coefficients[9,1],
                    p.Sig.pam50Her2.4var= sig.4var$coefficients[9,4],
                    est.Sig.pam50Basal.4var = sig.4var$coefficients[10,1],
                    p.Sig.pam50Basal.4var= sig.4var$coefficients[10,4],
                    estimate.Sig.recurrece.adjust4var =sig.recur.adj4var$coefficients[2,1],
                    std.Sig.recurrece.adjust4var = sig.recur.adj4var$coefficients[2,2], 
                    p.Sig.recurrece.adjust4var =sig.recur.adj4var$coefficients[2,4],
                    p.Sig.apobec.cor749 <-apobec.cor$p.value,rho.Sig.apobec.cor749=apobec.cor$estimate,
                    p.Sig.CE10.cor749 <-CE10.cor$p.value,rho.Sig.CE10.cor749=CE10.cor$estimate,
                    p.Sig.CE9.cor749 <-CE9.cor$p.value,rho.Sig.CE9.cor749=CE9.cor$estimate)
  return(res)
})%>%bind_rows()%>%arrange(p.Sig.recurrece.adjust4var)
########write.csv(i749.inspire7.assoc,"i749.inspire73765.assoc0826.csv", na="", row.names = F)

i312clbcs7.sassoc <-lapply(c(246:487,1540:4793),function(i){
  i=which(colnames(i312clbcs7)=="CE10")
  sig.4var <-summary(lm(eval(as.symbol(colnames(i312clbcs7)[i])) ~ dx_age + stage + PAM50 + Native_American, data = i312clbcs7))
  cor315sig.IA <- cor.test(i312clbcs7[[colnames(i312clbcs7)[i]]],i312clbcs7$Native_American)
  cor315sig.whi <-cor.test(i312clbcs7[[colnames(i312clbcs7)[i]]],i312clbcs7$White3)
  sig.recur.adj4var <- summary(glm(recurrence01 ~ eval(as.symbol(colnames(s305k8mut.rna9)[i])) + dx_age + Native_American + stage + PAM50, 
                                   data = s305k8mut.rna9, family = "binomial"))
  apo.recur.adj4var <- summary(glm(recurrence01 ~ apobec3B.del.copy + dx_age + stage + PAM50 + Native_American ,
                                   data = s305k8mut.rna9, family = "binomial"))
  cor315sig.apobec <- cor.test(i312clbcs7[[colnames(i312clbcs7)[i]]],i312clbcs7$apobec3B.del.copy,
                               method = "spearman", exact=F)
  CE10.cor <-cor.test(i312clbcs7[[colnames(i312clbcs7)[i]]],i312clbcs7$CE10, method = "spearman",exact = F)
  CE9.cor <-cor.test(i312clbcs7[[colnames(i312clbcs7)[i]]],i312clbcs7$CE9, method = "spearman",exact = F)
  var.sig <-colnames(i312clbcs7[i])
  sum_sig <- i312clbcs7 %>% 
    dplyr::group_by(recurrence01) %>% 
    dplyr::summarise(q5 = quantile(!!sym(var.sig), probs = 0.05),
                     q25 = quantile(!!sym(var.sig), probs = 0.25),
                     median = median(!!sym(var.sig)),
                     q75 = quantile(!!sym(var.sig), probs = 0.75),
                     q90 = quantile(!!sym(var.sig), probs = 0.90),
                     max = quantile(!!sym(var.sig), probs = 1.0),
                     mean = mean(!!sym(var.sig), na.rm = TRUE))
  sum_sig <-as.data.frame(sum_sig)
  sum_sig$sig <-var.sig
  sum_sig<-sum_sig%>%arrange(recurrence01)
  res <- data.frame(sig=colnames(i312clbcs7)[i],
                    q5.no.recurrence=sum_sig[1,2],
                    q5.yes.recurrence=sum_sig[2,2],
                    q25.no.recurrence=sum_sig[1,3],
                    q25.yes.recurrence=sum_sig[2,3],
                    median.no.recurrence=sum_sig[1,4],
                    median.yes.recurrence=sum_sig[2,4],
                    q75.no.recurrence=sum_sig[1,5],
                    q75.yes.recurrence=sum_sig[2,5],
                    q90.no.recurrence=sum_sig[1,6],
                    q90.yes.recurrence=sum_sig[2,6],
                    max.no.recurrence=sum_sig[1,7],
                    max.yes.recurrence=sum_sig[2,7],
                    mean.no.recurrence=sum_sig[1,8],
                    mean.yes.recurrence=sum_sig[2,8],
                    p.cor.Sig.white3 = cor315sig.whi$p.value,
                    rho.cor.Sig.white3 = cor315sig.whi$estimate,
                    p.cor.Sig.IA=cor315sig.IA$p.value,
                    rho.cor.Sig.IA=cor315sig.IA$estimate,
                    estimate.Sig.age.4var = sig.4var$coefficients[2,1],
                    p.Sig.age.4var= sig.4var$coefficients[2,4],
                    estimate.Sig.stage.4var = sig.4var$coefficients[3,1],
                    p.Sig.stage.4var= sig.4var$coefficients[3,4],
                    estimate.Sig.pam50Normal.4var = sig.4var$coefficients[4,1],
                    p.Sig.pam50Normal.4var= sig.4var$coefficients[4,4],
                    est.Sig.pam50LumB.4var = sig.4var$coefficients[5,1],
                    p.Sig.pam50LumB.4var= sig.4var$coefficients[5,4],
                    est.Sig.pam50Her2.4var = sig.4var$coefficients[6,1],
                    p.Sig.pam50Her2.4var= sig.4var$coefficients[6,4],
                    est.Sig.pam50Basal.4var = sig.4var$coefficients[7,1],
                    p.Sig.pam50Basal.4var= sig.4var$coefficients[7,4],
                    est.Sig.IA.4var = sig.4var$coefficients[8,1],
                    p.Sig.IA.4var= sig.4var$coefficients[8,4],
                    estimate.Sig.recurrece.adjust4var =sig.recur.adj4var$coefficients[2,1],
                    std.Sig.recurrece.adjust4var = sig.recur.adj4var$coefficients[2,2],
                    p.Sig.recurrece.adjust4var =sig.recur.adj4var$coefficients[2,4],
                    estimate.apo.recurrece.adjust4var = apo.recur.adj4var$coefficients[2,1],
                    std.apo.recurrece.adjust4var = apo.recur.adj4var$coefficients[2,2],
                    p.apo.recurrece.adjust4var =apo.recur.adj4var$coefficients[2,4],
                    p.cor315sig.apobec = cor315sig.apobec$p.value,
                    rho.cor315sig.apobec=cor315sig.apobec$estimate,
                    p.CE10.sn312 <-CE10.cor$p.value,rho.CE10.sn312=CE10.cor$estimate,
                    p.CE9.sn312  <-CE9.cor$p.value, rho.CE9.sn312=CE9.cor$estimate)
  return(res)
})%>%bind_rows()%>%arrange(p.Sig.recurrece.adjust4var)
########write.csv(i312clbcs7.sassoc,"i312clbcs7.sassoc0826.csv", na="", row.names = F)

#Supplemental Table 12
colnames(i749.inspire7.assoc) <-paste0("INSPIRE_",colnames(i749.inspire7.assoc))
colnames(i749.inspire7.assoc)[1]<-"id"

colnames(i312clbcs7.sassoc) <-paste0("CLBCS_",colnames(i312clbcs7.sassoc))
colnames(i312clbcs7.sassoc)[1] <-"id"
TableS12A <-merge(i749.inspire7.assoc, i312clbcs7.sassoc, by="id")
#colnames(TableS12A)
TableS12Af <-TableS12A[,c(1,6,7,10:15,38:40,51:52,59,60,79:81)]

foo <-intersect(variable.annotation$Variable2,TableS12Af$id)
TableS12Af2 <-merge(TableS12Af,variable.annotation,by.x="id", by.y="Variable2" )
TableS12Af3 <-merge(TableS12Af2,gene.cellstate_clean,by.x="id", by.y="gene", all.x=T )
# colnames(TableS12Af3)<-mgsub(colnames(TableS12Af3), 
#                               pattern = c("INSPIRE_INSPIRE_","CLBCS_CLBCS_"),
#                               replacement = c("INSPIRE_","CLBCS_"))
TableS12Af4 <- TableS12Af3 %>%
  mutate(
    test_family = case_when(
      Variable_annotation == "ecotype_value" ~
        "Ecotype",
      
      Variable_annotation == "ecotype_cell_state_value" ~
        "EcoTyper_cell_state",
      
      Variable_annotation == "Wolf_68_signature" ~
        "Wolf_Expression_Signature",
      
      Variable_annotation == "CIBERSORTx_cell_type_abundance" ~
        "CIBERSORTx",
      
      Variable_annotation == "xCell_cell_type_enrichment_score" ~
        "xCell",
      
      Variable_annotation == "TME-related_gene" ~
        "TME-related_gene",
      
      Variable_annotation == "transposable_element" ~
        "Transposable_element",
      
      TRUE ~ NA_character_
    )
  ) %>%
  group_by(test_family) %>%
  mutate(
    # Primary analysis:
    # BH correction of P values from Wilcoxon.test for H/L-NHW difference
    FDR.race_Wilcoxon.test = p.adjust(
      INSPIRE_p.race.Wilcox.test,
      method = "BH")
        ) %>%
  ungroup()

intersect(ecotypes$ID, variable.annotation$Variable2)
TableS12Af5 <-merge(ecotypes,TableS12Af4,  by.x="ID",by.y="id",all.y=T)
colnames(TableS12Af5)
TableS12Af6 <-TableS12Af5[,c(1,91,27,4:12,92,13:22,28:90)]%>%
  arrange(test_family,FDR.race_Wilcoxon.test)
colnames(TableS12Af6)[9:13]<-c("p.Wilcoxon","estimate.HL","lowCI.HL","highCI.HL","FDR.Wilcoxon")
#write.csv(TableS12Af6, "TableS12A.csv", row.names = F,na="")
#Polymorphonuclear neutrophils
# M1-like macrophages: Pro-inflammatory, potentially antitumor.
# M2-like macrophages: Anti-inflammatory, potentially immunosuppressive and protumor.
# regarding Wilcox test:
# p.Wilcoxon:Two-sided Wilcoxon rank-sum test p-value
# estimate.HL: 	Hodges-Lehmann location-shift estimate (H/L ??? NHW)
# lowCI.HL:	Lower bound of 95% CI
# highCI.HL:	Upper bound of 95% CI

##correlation between Ecotype/ecotype cell state and wolf68 signature
library(psych)
library(dplyr)
library(tidyr)

# ============================================================
# Function: pairwise Spearman correlation between two blocks
# ============================================================
spearman_pair <- function(data,
                          cols1,
                          cols2,
                          name1 = "Group1",
                          name2 = "Group2",
                          id_col = 2,
                          fdr_cutoff = 0.05) {
  
  # ----------------------------------------------------------
  # 1. Extract two groups
  # ----------------------------------------------------------
  x <- get.row.name(data[, c(id_col, cols1)])
  y <- get.row.name(data[, c(id_col, cols2)])
  
  # ----------------------------------------------------------
  # 2. Check sample IDs/order
  # ----------------------------------------------------------
  if (!identical(rownames(x), rownames(y))) {
    stop("Sample IDs/order are not identical between the two datasets.")
  }
  
  # ----------------------------------------------------------
  # 3. Convert all variables to numeric
  # ----------------------------------------------------------
  x[] <- lapply(
    x,
    function(z) as.numeric(as.character(z)))
  
  y[] <- lapply(
    y,
    function(z) as.numeric(as.character(z)))
  
  # ----------------------------------------------------------
  # 4. Spearman correlation
  # ----------------------------------------------------------
  cor.out <- psych::corr.test(
    x = as.matrix(x),
    y = as.matrix(y),
    method = "spearman",
    use = "pairwise",
    adjust = "BH",
    alpha = 0.05,
    ci = FALSE)
  
  # ----------------------------------------------------------
  # 5. Extract rho, raw P, and BH-adjusted P
  # ----------------------------------------------------------
  rho   <- cor.out$r
  p.raw <- cor.out$p
  p.adj <- cor.out$p.adj
  
  # ----------------------------------------------------------
  # 6. Convert to long format
  # ----------------------------------------------------------
  rho.df <- as.data.frame(rho) %>%
    dplyr::mutate(var1 = rownames(.)) %>%
    pivot_longer(
      cols = -var1,
      names_to = "var2",
      values_to = "rho")
  
  p.raw.df <- as.data.frame(p.raw) %>%
    dplyr::mutate(var1 = rownames(.)) %>%
    pivot_longer(
      cols = -var1,
      names_to = "var2",
      values_to = "p")
  
  p.adj.df <- as.data.frame(p.adj) %>%
    dplyr::mutate(var1 = rownames(.)) %>%
    pivot_longer(
      cols = -var1,
      names_to = "var2",
      values_to = "FDR")
  
  # ----------------------------------------------------------
  # 7. Combine results
  # ----------------------------------------------------------
  long <- rho.df %>%
    dplyr::left_join(
      p.raw.df,
      by = c("var1", "var2")
    ) %>%
    dplyr::left_join(
      p.adj.df,
      by = c("var1", "var2")
    ) %>%
    dplyr::mutate(
      group1 = name1,
      group2 = name2,
      
      sig = case_when(
        FDR < 0.001 ~ "***",
        FDR < 0.01  ~ "**",
        FDR < 0.05  ~ "*",
        TRUE        ~ ""
      ),
      abs_rho = abs(rho)
    ) %>%
    dplyr::select(
      group1, group2,
      var1, var2,
      rho, p, FDR,
      sig, abs_rho)
  
  # ----------------------------------------------------------
  # 8. Significant correlations
  # ----------------------------------------------------------
  sig.results <- long %>%
    filter(FDR < fdr_cutoff) %>%
    arrange(FDR)
  
  # ----------------------------------------------------------
  # 9. Strongest correlations
  # ----------------------------------------------------------
  strong.results <- long %>%
    arrange(desc(abs_rho))
  
  # ----------------------------------------------------------
  # 10. Return everything
  # ----------------------------------------------------------
  return(
    list(
      rho = rho,
      p = p.raw,
      FDR = p.adj,
      long = long,
      sig = sig.results,
      strong = strong.results,
      corr_test = cor.out
    )
  )
}

ecotype <- 246:326
wolf68signature <- 327:394
CIBERSORTxcellAbundance <- 395:420
xCell.score <- 421:487

cor.ecotype.wolf <- spearman_pair(
  data = i703.inspire.sn8,
  cols1 = ecotype,
  cols2 = wolf68signature,
  name1 = "Ecotype",
  name2 = "Wolf68")
#p.cor.Wcotype.Wolf <-cor.Wcotype.Wolf$long

cor.ecotype.cibersort <- spearman_pair(
  data = i703.inspire.sn8,
  cols1 = ecotype,
  cols2 = CIBERSORTxcellAbundance,
  name1 = "Ecotype",
  name2 = "CIBERSORTx")

cor.ecotype.xcell <- spearman_pair(
  data = i703.inspire.sn8,
  cols1 = ecotype,
  cols2 = xCell.score,
  name1 = "Ecotype",
  name2 = "xCell")

cor.wolf.cibersort <- spearman_pair(
  data = i703.inspire.sn8,
  cols1 = wolf68signature,
  cols2 = CIBERSORTxcellAbundance,
  name1 = "Wolf68",
  name2 = "CIBERSORTx")

cor.wolf.xcell <- spearman_pair(
  data = i703.inspire.sn8,
  cols1 = wolf68signature,
  cols2 = xCell.score,
  name1 = "Wolf68",
  name2 = "xCell")

cor.cibersort.xcell <- spearman_pair(
  data = i703.inspire.sn8,
  cols1 = CIBERSORTxcellAbundance,
  cols2 = xCell.score,
  name1 = "CIBERSORTx",
  name2 = "xCell")

cor.all <- bind_rows(
  cor.ecotype.wolf$long,
  cor.ecotype.cibersort$long,
  cor.ecotype.xcell$long,
  cor.wolf.cibersort$long,
  cor.wolf.xcell$long,
  cor.cibersort.xcell$long)

dim(cor.all);table(cor.all$group1, cor.all$group2);head(cor.all)
#write.csv(cor.all, "TableS12D.csv", row.names = F, na="")

#EcoTyper-derived cell states and ecotypes showed concordance with independently derived 
# cell-composition estimates and immune-expression programs, while providing additional 
# information about the coordinated organization of multiple cell states within the tumor 
# microenvironment.
# ## ============================================================
# ## 9. Optional: strongest correlations first
# ## ============================================================
# cor.ecotype.wolf.strong <- cor.ecotype.wolf.long %>%
#   mutate(abs_rho = abs(rho)) %>%
#   arrange(desc(abs_rho))
# 
# head(cor.ecotype.wolf.strong, 20)

## ============================================================
## Final Supplemental Figure S6 and S7: 
## Panels A-F with panel labels
## ============================================================
pheno751immg <-i749.inspire7
nrow(i749.inspire7)
pheno751immg$race <-ifelse(pheno751immg$race=="latina","Latina","Non-Hispanic White")

library(ggplot2)
library(dplyr)
library(Hmisc)
library(survival)
library(survminer)
library(ggpubr)
library(ggbeeswarm)
library(cowplot)

## ------------------------------------------------------------
## 1. General settings
## ------------------------------------------------------------
var.sig <- "SLAMF7"
#var.sig <- "CD38"
#var.sig <-"Macrophages.M1.CIBERSORTxLM22"
## Consistent colors used throughout the figure
col_low  <- "#FF00FF"   # magenta
col_high <- "#4169E1"   # royal blue

race_colors <- c(
  "AA"    = "#00E63A",
  "ASIAN" = "#B87470",
  "HW"    = "#FF3FDF",
  "NHW"   = "#4169E1")

## Publication-style theme
mytheme_final <- theme_bw(base_size = 14) +
  theme(
    strip.background = element_rect(
      fill = "white", color = "black"),
    
    strip.text = element_text(
      size = 14,color = "black"),
    
    plot.title = element_text(
      size = 14, color = "black"),
    
    axis.title.x = element_text(
      size = 14,color = "black",
      margin = margin(t = 3)),
    
    axis.title.y = element_text(
      size = 14,color = "black",
      margin = margin(r = 3)),
    
    axis.text.x = element_text(
      size = 14,color = "black"),
    
    axis.text.y = element_text(
      size = 14,color = "black"),
    
    panel.background = element_rect(
      fill = "white",color = "black",linewidth = 0.6),
    
    panel.border = element_rect(
      fill = NA,color = "black",linewidth = 0.6),
    
    panel.grid.major.y = element_line(
      color = "grey75", linewidth = 0.35),
    
    panel.grid.minor.y = element_line(
      color = "grey85",linetype = "dashed",linewidth = 0.25),
    
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 14),
    plot.margin = margin(
      t = 5,r = 5,b = 5, l = 5))

## ============================================================
## PANEL A
## CD38 expression by self-reported ethnicity in INSPIRE
## ============================================================
plot_A_data <- pheno751immg %>%
  filter(
    !is.na(race),!is.na(.data[[var.sig]]),
    race %in% c("Latina", "Non-Hispanic White")
  ) %>%droplevels()

plot_A_data$race <- factor(
  plot_A_data$race,
  levels = c("Latina", "Non-Hispanic White"))

p_A <- wilcox.test(
  plot_A_data[[var.sig]] ~ plot_A_data$race,
  exact = FALSE)$p.value

p_A_label <- format(
  p_A,scientific = FALSE,digits = 2,trim = TRUE)
ymax_A <- max(plot_A_data[[var.sig]], na.rm = TRUE)
yrange_A <- diff(range(plot_A_data[[var.sig]], na.rm = TRUE))

plot_A <- ggplot(plot_A_data,
                 aes(
                   x = race,y = .data[[var.sig]],color = race)) +
  geom_violin(
    width = 0.9,alpha = 0.2,color = "brown4",
    #    linewidth = 0.45,
    #    trim = FALSE
  ) +
  ggbeeswarm::geom_quasirandom(
    shape = 19,size = 1.5,alpha = 0.5,dodge.width = .75,
    #width = 0.22,
    show.legend = FALSE) +
  geom_boxplot(
    width = 0.28,color = "black",fill = "white",
    alpha = 0.2, linewidth = 1,
    #outlier.shape = NA,
    show.legend = FALSE) +
  scale_x_discrete(
    labels = c(
      "Latina" = "H/L",
      "Non-Hispanic White" = "NHW")) +
  scale_color_manual(
    values = c(
      "Latina" = col_low,
      "Non-Hispanic White" = col_high )) +
  annotate(
    "segment",x = 1,xend = 2,
    y = ymax_A + 0.10 * yrange_A,
    yend = ymax_A + 0.10 * yrange_A,
    linewidth = 0.45,color = "black") +
  annotate(
    "text", x = 1.5,
    y = ymax_A + 0.14 * yrange_A,
    label = p_A_label,size = 4) +
  coord_cartesian(
    ylim = c(
      min(plot_A_data[[var.sig]], na.rm = TRUE),
      ymax_A + 0.20 * yrange_A), clip = "off") +
  labs(
    x = "Self-reported Ethnicity from INSPIRE",
    y = paste0("Log2 expression of ", var.sig)) +
  guides(color = "none") +mytheme_final
plot(plot_A)
## ============================================================
## PANEL B
## Indigenous American ancestry and expression in H/L
## ============================================================
IA.s305k8mut.rna9 <- s305k8mut.rna9[
  ,c("Tumor_Sample_Barcode", "Native_American", var.sig)]
IA.pheno392immG <- pheno392immG[,
                                c("Tumor_Sample_Barcode", "Native_American", var.sig)]

IA.latina721immG <- bind_rows(
  IA.s305k8mut.rna9,IA.pheno392immG) %>%
  filter(
    !is.na(Native_American),
    !is.na(.data[[var.sig]]))

lm_IA <- lm(
  reformulate("Native_American", response = var.sig),
  data = IA.latina721immG)
summary_lm_IA <- summary(lm_IA)

p_B <- summary_lm_IA$coefficients[
  "Native_American","Pr(>|t|)"]

p_B_label <- format(
  p_B,scientific = FALSE,
  digits = 1,trim = TRUE)

x_B <- quantile(
  IA.latina721immG$Native_American,
  probs = 0.99,na.rm = TRUE)

y_B <- quantile(
  IA.latina721immG[[var.sig]],
  probs = 0.01,na.rm = TRUE)

plot_B <- ggplot(
  IA.latina721immG,
  aes(
    x = Native_American,
    y = .data[[var.sig]])) +
  geom_point(
    color = col_high,size = 1.15,alpha = 0.85) +
  geom_smooth(
    method = "lm",formula = y ~ x,
    color = col_low,fill = "grey70",
    se = TRUE,linewidth = 1) +
  annotate(
    "text",x = x_B,y = y_B,
    label = paste0("p = ", p_B_label),
    color = "black",size = 5,hjust = 1) +
  labs(
    x = "Indigenous American ancestry in H/L",
    y = paste0("Log2 expression of ", var.sig)
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.25, 0.50, 0.75, 1.00),
    labels = sprintf("%.2f", c(0, 0.25, 0.50, 0.75, 1.00))
  ) +mytheme_final

plot(plot_B)
## ============================================================
## PANEL C
## Recurrence in INSPIRE
## ============================================================
plot_C_data <- pheno684immG %>%
  filter(
    pam50.genefu %in% c("LumB", "Her2", "Basal"),
    !is.na(recurrence),
    !is.na(.data[[var.sig]])
  ) %>%droplevels()

plot_C_data$recurrence <- factor(
  plot_C_data$recurrence,
  levels = c("No", "Yes"))

p_C <- wilcox.test(
  plot_C_data[[var.sig]] ~ plot_C_data$recurrence,
  exact = FALSE)$p.value

p_C_label <- format(
  p_C,scientific = FALSE,
  digits = 2,trim = TRUE)
ymax_C <- max(plot_C_data[[var.sig]], na.rm = TRUE)
yrange_C <- diff(range(plot_C_data[[var.sig]], na.rm = TRUE))
plot_C <- ggplot(
  plot_C_data,
  aes(
    x = recurrence,
    y = .data[[var.sig]],
    color = recurrence)) +
  geom_violin(
    width = 0.9,alpha = 0.2,color = "brown4",
    #linewidth = 0.45,
    #trim = FALSE
  ) +
  ggbeeswarm::geom_quasirandom(
    shape = 19,size = 1.15,
    alpha = 0.5,dodge.width = 0.75,
    # width = 0.22,
    show.legend = FALSE) +
  geom_boxplot(
    width = 0.28,
    color = "black",fill = "white",
    alpha = 0.2,linewidth = 1,
    #outlier.shape = NA,
    show.legend = FALSE) +
  scale_color_manual(
    values = c("No" = col_low,
               "Yes" = col_high)) +
  annotate(
    "segment",
    x = 1,xend = 2,
    y = ymax_C + 0.10 * yrange_C,
    yend = ymax_C + 0.10 * yrange_C,
    linewidth = 0.45,color = "black") +
  annotate(
    "text",x = 1.5,
    y = ymax_C + 0.14 * yrange_C,
    label = p_C_label,size = 5) +
  coord_cartesian(
    ylim = c(
      min(plot_C_data[[var.sig]], na.rm = TRUE),
      ymax_C + 0.20 * yrange_C
    ),clip = "off") +
  labs(
    x = "Breast cancer recurrence from INSPIRE",
    y = paste0("Log2 expression of ", var.sig)
  ) +
  guides(color = "none") +
  mytheme_final
plot(plot_C)
## ============================================================
## PANEL D
## Recurrence in CLBCS
## LumB, Her2, and Basal tumors
## ============================================================
plot_D_data <- s305k8mut.rna9 %>%
  filter(
    PAM50 %in% c("LumB", "Her2", "Basal"),
    !is.na(recurrence),
    !is.na(.data[[var.sig]])
  ) %>%droplevels()
table(s305k8mut.rna9$recurrence01)
plot_D_data$recurrence <- factor(
  plot_D_data$recurrence,
  levels = c("No", "Yes"))
p_D <- wilcox.test(
  plot_D_data[[var.sig]] ~ plot_D_data$recurrence,
  exact = FALSE)$p.value

p_D_label <- format(
  p_D,scientific = FALSE,digits = 2,
  trim = TRUE)
ymax_D <- max(plot_D_data[[var.sig]], na.rm = TRUE)
yrange_D <- diff(range(plot_D_data[[var.sig]], na.rm = TRUE))

plot_D <- ggplot(
  plot_D_data,
  aes(
    x = recurrence, y = .data[[var.sig]],
    color = recurrence)) +
  geom_violin(
    width = 0.9,alpha = 0.2,color = "brown4",
    #linewidth = 0.45,
    #trim = FALSE
  ) +
  ggbeeswarm::geom_quasirandom(
    shape = 19,size = 1.5,
    alpha = 0.5,dodge.width = 0.75,
    #width = 0.22,
    show.legend = FALSE) +
  geom_boxplot(
    width = 0.28, color = "black",fill = "white",
    alpha = 0.2,linewidth = 1,
    #outlier.shape = NA,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = c("No" = col_low, "Yes" = col_high)) +
  annotate(
    "segment",x = 1,
    xend = 2, y = ymax_D + 0.10 * yrange_D,
    yend = ymax_D + 0.10 * yrange_D,
    linewidth = 0.45,color = "black") +
  annotate(
    "text",x = 1.5,
    y = ymax_D + 0.14 * yrange_D,
    label = p_D_label,size = 5) +
  coord_cartesian(
    ylim = c(
      min(plot_D_data[[var.sig]], na.rm = TRUE),
      ymax_D + 0.20 * yrange_D
    ), clip = "off"
    )+
     labs(
       x = "Breast Cancer recurrence from CLBCS",
       y = paste0("Log2 expression of ", var.sig)
     ) + guides(color = "none") +
     mytheme_final
  
   plot(plot_D)
   ## ============================================================
   ## PANEL E
   ##  expression by race/ethnicity in TCGA BRCA
   ## ============================================================
   plot_E_data <- imgene.tumor.tcga %>%
     filter(
       !is.na(race4),!is.na(.data[[var.sig]]),
       race4 %in% c("AA", "ASIAN", "HW", "NHW")
     ) %>%droplevels()
   
   plot_E_data$race4 <- factor(
     plot_E_data$race4,
     levels = c("AA", "ASIAN", "HW", "NHW"))
   race3_comparison <- list(
     c("AA", "NHW"),
     c("ASIAN", "NHW"),
     c("HW", "NHW")
   )
   plot_E <- ggplot(
     plot_E_data,
     aes(
       x = race4,y = .data[[var.sig]],color = race4
     )) +
     geom_violin(
       width = 0.9,alpha = 0.2, color = "brown4",
       #linewidth = 0.45,
       #trim = FALSE
       ) +
     ggbeeswarm::geom_quasirandom(
       shape = 19,size = 1.0,alpha = 0.62,
       #width = 0.22,
       show.legend = FALSE) +
     geom_boxplot(
       width = 0.3,color = "black",fill = "white",
       alpha = 0.2,linewidth = 1,
       #outlier.shape = NA,
       show.legend = FALSE) +
     stat_compare_means(
       comparisons = race3_comparison,
       method = "wilcox.test",
       label = "p.format",size = 4,
       bracket.size = 0.35,step.increase = 0.2,
       tip.length = 0.015,hide.ns = FALSE) +
     scale_x_discrete(
       labels = c(
         "AA" = "African\n(n=141)",
         "ASIAN" = "Asian\n(n=50)",
         "HW" = "Latina\n(n=31)",
         "NHW" = "White\n(n=482)")) +
     scale_color_manual(values = race_colors) +
     labs(
       x = "Race and ethnicity in TCGA BRCA data",
       y = paste0("Log2 expression of ", var.sig)
     ) +
     guides(color = "none") +
     scale_y_continuous(
       expand = expansion(mult = c(0.04, 0.26))
     ) +mytheme_final
   
   #plot(plot_E)
   ## ============================================================
   ## PANEL F
   ## Kaplan-Meier plot: PFS by gene quartile
   ## ============================================================
   #dat <-imgene.tumor.tcga[,c(1,2,10,16:19,25,52,i)]
   var.sur <- colnames(imgene.tumor.tcga)[c(1,2,10,16:19,25,52)]
   dat <- imgene.tumor.tcga[,c(var.sur, var.sig)]
   ## Create expression quartiles
   dat$quant2 <- Hmisc::cut2(
     dat[[var.sig]],g = 4)
   dat$quant2 <- as.numeric(dat$quant2)
   ## Keep only first and fourth quartiles
   dat2 <- dat %>%
     filter(quant2 %in% c(1, 4)) %>%
     mutate(
       quant2 = factor(
         quant2,levels = c(1, 4),
         labels = c(
           "Low, first quartile", "High, fourth quartile"
         ))) %>%droplevels()

   ## Check numbers
   table(dat2$quant2)
   ## Survival model
   pfi.gene <- survfit(
     Surv(OS.time, OS) ~ quant2,
     data = dat2)
  ## Kaplan-Meier plot
   km.pfi <- ggsurvplot(
     pfi.gene,
     data = dat2,
     risk.table = FALSE,cumevents = FALSE,
     palette = c("#FF00FF", "#4169E1"),
    ylim = c(0.2, 1),
    ggtheme = theme_bw(),
    size = 0.65, censor.size = 2.2,
    xlab = "OS time (days) in TCGA BRCA patients",
    ylab = "Survival probability",
    pval = TRUE,
    pval.coord = c(6000, 0.80),
    pval.size = 5,
    legend = c(0.30, 0.23),
    legend.title = paste0(
      "Quartile group of\n",
      var.sig, " expression"),
    legend.labs = c(
      "Low, first quartile",
      "High, fourth quartile"
    ),lty = 1)

## Extract ggplot object and format fonts here
plot_F <- km.pfi$plot +
  guides(
    fill = "none",linetype = "none") +
  theme(
    ## axis titles
    axis.title.x = element_text(
      size = 14,color = "black",
      margin = margin(t = 3)),
    axis.title.y = element_text(
      size = 14,color = "black",
      margin = margin(r = 3)),
    ## tick labels
    axis.text.x = element_text(
      size = 13, color = "black"),
    axis.text.y = element_text(
      size = 13,color = "black"),
    ## legend
    legend.position = c(0.30, 0.23),
    legend.justification = c(0.5, 0.5),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.title = element_text(
      size = 12,color = "black",
      lineheight = 0.9),
    legend.text = element_text(
      size = 12,color = "black"),
    
    ## panel
    panel.border = element_rect(
      color = "black",fill = NA,linewidth = 0.6),
    plot.margin = margin(t = 5,r = 5,b = 5, l = 5 ) )

## Check Panel F first
plot_F
## ============================================================
## 7. Combine panels A-F
## ============================================================
final_figure <- cowplot::plot_grid(
  plot_A,plot_B,plot_C,plot_D,plot_E,plot_F,
  labels = c("A", "B", "C", "D", "E", "F"),
  label_size = 18,
  label_fontface = "bold",
  label_x = 0.025,
  label_y = 0.975,
  hjust = 0,
  vjust = 1,
  ncol = 2,
  align = "hv",
  axis = "tblr",
  rel_widths = c(1, 1),
  rel_heights = c(1, 1, 1)
)

## ============================================================
## 9. Export high-resolution PNG
## ============================================================
ggsave(
  filename = paste0(
    "Y:/ding/latina_BC/paper/paperwriting/",
    var.sig,
    "_final_panel_labels1106.png"),
  plot = final_figure,width = 11,height = 11.5,
  units = "in",dpi = 300,bg = "white"
)


## ============================================================
## 20. Save vector PDF
##
## Recommended for manuscript submission.
## useDingbats = FALSE improves compatibility.
## ============================================================

pdf(file ="Combined_CE9_CE10_panels_A_to_H_final1203.pdf",
    width = 7.2,height = 8.0,onefile = TRUE,useDingbats = FALSE)
print(final_fig_combined)
dev.off()

####################################################################################
#selection of TE to predict CE10 using INSPIRE data set and validation in CLBCS samples
# Create a separate dataset for TE LASSO analysis
lasso_data <- i1136.inspire.sn6

# Assign missing stage to stage 2 for this analysis only
lasso_data$stage[is.na(lasso_data$stage)] <- "2"

# Continue with the LASSO analysis
log2te.intergenic <- lasso_data[, 1:1539] %>%
  dplyr::filter(!is.na(MLT1K_int))

log2te.intergenic$PAM50 <- factor(log2te.intergenic$PAM50, levels = c("LumA","Normal","LumB","Her2","Basal"))
sum(is.na(log2te.intergenic$stage))
sum(is.na(log2te.intergenic$dx_age))

dat <- log2te.intergenic
str.dat<-structure_df(dat)
te_cols <- colnames(dat)[488:1539]
length(te_cols)
# make sure variable types are correct
#dat$apobec3B.del.copy <- 2- as.numeric(dat$apobec3B.del.copy)
dat$IA   <- as.numeric(dat$Native_American)
dat$purity.aff  <- as.numeric(dat$purity.aff)
dat$purity  <- as.numeric(dat$purity)
dat$TMB               <- as.numeric(dat$TMB)
dat$PAM50             <- factor(dat$PAM50, levels = c("LumA","Normal","LumB","Her2","Basal"))
dat$dataset2             <- factor(dat$dataset2, levels = c("CLBCS", "Inspire"))
dat$stage <-factor(dat$stage)

library(glmnet)
library(dplyr)
#A. Prepare the two cohorts
# Original data
dat2 <- as.data.frame(dat)
nrow(dat)
# Preserve the original TE names before adding variables
te_names <- colnames(dat2)[488:1539]

# Check cohorts
table(dat2$dataset2, useNA = "ifany")

# Required variables
covariates <- c("IA", "TMB", "dx_age", "stage", "PAM50")

required <- c(
  "Tumor_Sample_Barcode",
  "dataset2","CE10",covariates,te_names
)

stopifnot(all(required %in% names(dat2)))
stopifnot(!anyDuplicated(te_names))

# Numeric conversion
numeric_vars <- c(
  "CE10", "IA","TMB", "dx_age", te_names)

dat2[numeric_vars] <- lapply(
  dat2[numeric_vars],
  function(x) as.numeric(as.character(x))
)

# Factor variables
dat2$PAM50 <- factor(
  dat2$PAM50,
  levels = c("LumA", "Normal", "LumB", "Her2", "Basal")
)
sum(is.na(dat2$PAM50))
dat2$stage <- factor(dat2$stage)
sum(is.na(dat2$stage))
# Complete cases
dat2 <- dat2[
  complete.cases(dat2[, required]),
  ,
  drop = FALSE
]

# Remove nonfinite values
finite_vars <- c("CE10", "IA", "TMB", "dx_age", te_names)

dat2 <- dat2[
  apply(
    dat2[, finite_vars, drop = FALSE],
    1,
    function(x) all(is.finite(as.numeric(x)))
  ),
  ,
  drop = FALSE
]

# Separate cohorts
train <- droplevels(
  dat2[dat2$dataset2 == "Inspire", , drop = FALSE]
)

test <- dat2[
  dat2$dataset2 == "CLBCS",
  ,
  drop = FALSE
]

cat("INSPIRE samples:", nrow(train), "\n")
cat("CLBCS samples:", nrow(test), "\n")
cat("Total:", nrow(train) + nrow(test), "\n")
# Start from original 668 samples
dat_check <- as.data.frame(dat)

# Use the same TE names
te_names <- colnames(dat_check)[488:1539]

# Covariates
covariates <- c(
  "IA", "TMB", "dx_age",
  "stage", "PAM50"
)

required <- c(
  "Tumor_Sample_Barcode",
  "dataset2","CE10",covariates,
  te_names
)

# Convert numeric variables
numeric_vars <- c(
  "CE10", "IA", "TMB", "dx_age",
  te_names
)

dat_check[numeric_vars] <- lapply(
  dat_check[numeric_vars],
  function(x) as.numeric(as.character(x))
)

# Check missing values by variable
missing_count <- colSums(
  is.na(dat_check[, required, drop = FALSE])
)

# Display variables with missing values
missing_count[missing_count > 0]

##B. Construct the training and validation matrices
# Ensure CLBCS does not contain unseen stage categories
unseen_stage <- setdiff(
  unique(as.character(test$stage)),
  levels(train$stage)
)

if (length(unseen_stage) > 0) {
  stop(
    "CLBCS contains stage categories absent from INSPIRE: ",
    paste(unseen_stage, collapse = ", ")
  )
}

# Apply training stage levels to validation data
test$stage <- factor(
  test$stage,
  levels = levels(train$stage)
)

# Check factor variation
if (nlevels(train$stage) < 2) {
  stop("INSPIRE has fewer than two stage levels.")
}

if (nlevels(droplevels(train$PAM50)) < 2) {
  stop("INSPIRE has fewer than two PAM50 levels.")
}

# Covariate matrices
cov_formula <- ~ IA + TMB +
  dx_age + stage + PAM50

X_cov_train <- model.matrix(
  cov_formula,
  data = train
)

X_cov_test <- model.matrix(
  cov_formula,
  data = test
)

# Remove intercept
X_cov_train <- X_cov_train[
  ,
  colnames(X_cov_train) != "(Intercept)",
  drop = FALSE
]

X_cov_test <- X_cov_test[
  ,
  colnames(X_cov_test) != "(Intercept)",
  drop = FALSE
]

stopifnot(
  identical(
    colnames(X_cov_train),
    colnames(X_cov_test)
  )
)

# Remove covariate columns with no variation
# in INSPIRE; they cannot be estimated.
cov_sd <- apply(X_cov_train, 2, sd)

keep_cov <- cov_sd > 0 & is.finite(cov_sd)

if (any(!keep_cov)) {
  cat(
    "Nonvarying INSPIRE covariate columns:\n"
  )
  print(names(keep_cov)[!keep_cov])
  
  # Stop if a column absent in training varies in test.
  # Such a category cannot be externally evaluated.
  if (any(X_cov_test[, !keep_cov, drop = FALSE] != 0)) {
    stop(
      "CLBCS contains a covariate category ",
      "not represented in INSPIRE."
    )
  }
}

X_cov_train <- X_cov_train[, keep_cov, drop = FALSE]
X_cov_test  <- X_cov_test[, keep_cov, drop = FALSE]

# TE matrices
X_te_train <- as.matrix(
  train[, te_names, drop = FALSE]
)

X_te_test <- as.matrix(
  test[, te_names, drop = FALSE]
)

storage.mode(X_te_train) <- "numeric"
storage.mode(X_te_test) <- "numeric"

# Remove TEs with no variation in INSPIRE
te_sd <- apply(X_te_train, 2, sd)

keep_te <- is.finite(te_sd) & te_sd > 0

X_te_train <- X_te_train[, keep_te, drop = FALSE]
X_te_test <- X_te_test[, keep_te, drop = FALSE]

cat(
  "Candidate TEs retained:",
  ncol(X_te_train), "\n"
)

# Combine covariates and TEs
X_train <- cbind(X_cov_train, X_te_train)
X_test  <- cbind(X_cov_test, X_te_test)

stopifnot(
  identical(colnames(X_train), colnames(X_test))
)

# No penalty for clinical covariates
penalty_factor <- c(
  rep(0, ncol(X_cov_train)),
  rep(1, ncol(X_te_train))
)

###run LASSo using INSPIRE only
set.seed(1)

cv_inspire <- cv.glmnet(
  x = X_train,y = train$CE10,
  alpha = 1,
  family = "gaussian",
  nfolds = 10,
  standardize = TRUE,
  penalty.factor = penalty_factor,
  keep = TRUE
)

# Coefficients at lambda.1se
coef_inspire <- as.matrix(
  coef(cv_inspire, s = "lambda.1se")
)

coef_df <- data.frame(
  feature = rownames(coef_inspire),
  coefficient = as.numeric(coef_inspire[, 1])
)

# Selected TE coefficients only
te_coef <- coef_df[
  coef_df$feature %in% colnames(X_te_train) &
    coef_df$coefficient != 0,
  ,
  drop = FALSE
]

# Sort by absolute coefficient
te_coef <- te_coef[
  order(abs(te_coef$coefficient), decreasing = TRUE),
  ,
  drop = FALSE
]

cat(
  "Number of selected TEs:",
  nrow(te_coef), "\n"
)

head(te_coef)
dim(te_coef)
# Plot cross-validation
plot(cv_inspire)

###use the INSPIRE-derived coefficients to calculate a score for both INSPIRE and CLBCS.
# Extract TE coefficients
beta_te <- te_coef$coefficient
names(beta_te) <- te_coef$feature

if (length(beta_te) == 0) {
  stop("No TEs selected at lambda.1se.")
}

# INSPIRE TE score
train$TEscore_INSPIRE <- drop(
  X_te_train[, names(beta_te), drop = FALSE] %*%
    beta_te
)

# CLBCS TE score
test$TEscore_INSPIRE <- drop(
  X_te_test[, names(beta_te), drop = FALSE] %*%
    beta_te
)

# Combine scores
score_all <- rbind(
  data.frame(
    Tumor_Sample_Barcode = train$Tumor_Sample_Barcode,
    dataset2 = "Inspire",
    CE10 = train$CE10,
    TEscore_INSPIRE = train$TEscore_INSPIRE
  ),
  data.frame(
    Tumor_Sample_Barcode = test$Tumor_Sample_Barcode,
    dataset2 = "CLBCS",
    CE10 = test$CE10,
    TEscore_INSPIRE = test$TEscore_INSPIRE
  )
)

# Check
head(score_all)
table(score_all$dataset2)

# 4. Evaluate external validation in CLBCS
# We should distinguish the performance of the complete adjusted LASSO model from the 
#association of the TE-only score with CE10.
# A. External R² for the complete LASSO model
# Predict CE10 in CLBCS
pred_clbcs <- as.numeric(
  predict(
    cv_inspire,
    newx = X_test,
    s = "lambda.1se"
  )
)

# External R2
R2_external <- 1 -
  sum((test$CE10 - pred_clbcs)^2) /
  sum((test$CE10 - mean(test$CE10))^2)

# RMSE
RMSE_external <- sqrt(
  mean((test$CE10 - pred_clbcs)^2)
)

cat("External R2:", R2_external, "\n")
cat("External RMSE:", RMSE_external, "\n")

# INSPIRE
cor_inspire <- cor.test(
  train$TEscore_INSPIRE,
  train$CE10,
  method = "pearson"
)
# data:  train$TEscore_INSPIRE and train$CE10
# t = 41, df = 367, p-value <2e-16
# alternative hypothesis: true correlation is not equal to 0
# 95 percent confidence interval:
#   0.884 0.921
# sample estimates:
#   cor 
# 0.904 
# CLBCS
cor_clbcs <- cor.test(
  test$TEscore_INSPIRE,
  test$CE10,method = "pearson")

# data:  test$TEscore_INSPIRE and test$CE10
# t = 17, df = 291, p-value <2e-16
# alternative hypothesis: true correlation is not equal to 0
# 95 percent confidence interval:
#   0.638 0.755
# sample estimates:
#   cor 
# 0.701 
cat(
  "INSPIRE correlation:",
  unname(cor_inspire$estimate), "\n"
)

cat(
  "CLBCS correlation:",
  unname(cor_clbcs$estimate), "\n"
)

print(cor_clbcs)
#This evaluates whether the TE signature retains its relationship with CE10 in CLBCS.

#You can also examine the covariate-adjusted association:
fit_clbcs <- lm(
  CE10 ~ TEscore_INSPIRE +
    IA + TMB +
    dx_age + stage + PAM50,
  data = test
)

summary(fit_clbcs)
# write.csv(
#   te_coef,
#   "INSPIRE_selected_TE_coefficients.csv",
#   row.names = FALSE
# )
# 
# write.csv(
#   score_all,
#   "INSPIRE_derived_TEscore_all_samples.csv",
#   row.names = FALSE
# )

# Clinical covariates only: CLBCS
fit0 <- lm(
  CE10 ~ IA + TMB + dx_age +
    stage + PAM50,
  data = test
)

# Clinical covariates + TE score: CLBCS
fit1 <- lm(
  CE10 ~ TEscore_INSPIRE +
    IA + TMB + dx_age +
    stage + PAM50,
  data = test
)

# Confirm sample sizes
nobs(fit0)
nobs(fit1)

# Compare R2
summary(fit0)$r.squared
summary(fit1)$r.squared

# Incremental R2
summary(fit1)$r.squared -
  summary(fit0)$r.squared

# Overall test of additional TE score contribution
anova(fit0, fit1)

# Create dataframe with sample ID and 109-TE score
# Original 668 samples
dat_all <- as.data.frame(dat)

# Extract 109 TE coefficients
beta_te <- te_coef$coefficient
names(beta_te) <- te_coef$feature
te109coeff <-as.data.frame(beta_te)
#write.csv(te109coeff,"te109coeff.csv")
intersect(res_CE10_5dat$TE,row.names(te109coeff))
res_CE10_6dat <-merge(res_CE10_5dat,te109coeff,by.x="TE" , by.y=0, all.x=T)
#write.csv(res_CE10_6dat,"res_CE10_6dat.csv", row.names = F)

# Extract TE expression
X_te_all <- as.matrix(
  dat_all[, names(beta_te), drop = FALSE]
)

storage.mode(X_te_all) <- "numeric"

# Calculate 109-TE composite score
dat_all$TE109score <- drop(
  X_te_all %*% beta_te
)

# Create dataframe with sample ID and TE score
TE109score_df <- dat_all[, c(
  "Tumor_Sample_Barcode",
  "TE109score"
)]

# Check results
dim(TE109score_df)
head(TE109score_df)

# Check missing scores
sum(is.na(TE109score_df$TE109score))

clbcs.te <- dat_all %>% filter(dataset2=="CLBCS")
summary(lm( CE10 ~ TE109score + IA + TMB  + dx_age + stage + PAM50, data = clbcs.te))
# 1. Select CLBCS samples
clbcs.te <- dat_all %>%
  dplyr::filter(dataset2 == "CLBCS")

# 2. Keep complete cases for all variables
clbcs.complete <- clbcs.te %>%
  dplyr::select(
    CE10, TE109score, IA, TMB, dx_age, stage, PAM50
  ) %>%
  tidyr::drop_na()

# 3. Model without TE109score
fit0 <- lm(
  CE10 ~ IA + TMB + dx_age + stage + PAM50,
  data = clbcs.complete
)

# 4. Model with TE109score
fit1 <- lm(
  CE10 ~ TE109score + IA + TMB + dx_age + stage + PAM50,
  data = clbcs.complete
)

# 5. Check sample sizes
nobs(fit0)
nobs(fit1)

# 6. Compare R-squared
summary(fit0)$r.squared
#0.143
summary(fit1)$r.squared
#0.543
# 7. Additional variance explained by TE109score
summary(fit1)$r.squared - summary(fit0)$r.squared
#0.4
# 8. Nested model comparison
# anova(fit0, fit1)
#    Res.Df RSS   Df  Sum of Sq   F   Pr(>F)    
# 1    282  2.04                            
# 2    281  1.09  1     0.954    246  <2e-16 ***
# We used LASSO regression to construct a composite TE expression score associated with CE10,
# using INSPIRE (n = 369) as the training cohort and CLBCS (n = 293) for independent validation. 
# After adjustment for Indigenous American ancestry, tumor mutational burden, age at diagnosis, 
# tumor stage, and PAM50 subtype, LASSO selected 109 TEs from 1,052 candidate TEs using 10-fold 
# cross-validation and the one-standard-error criterion. The composite TE score was calculated 
# for all 668 samples across both cohorts as the weighted sum of the selected TE expression levels
# and their INSPIRE-derived LASSO coefficients. The selected TEs and their coefficients were 
# applied to CLBCS without refitting.
# 
# Using INSPIRE as the training cohort, LASSO regression selected 109 TEs associated with CE10. 
# The resulting composite TE score was independently validated in CLBCS, where it explained an 
# additional 40.0% of CE10 variance beyond Indigenous American ancestry, TMB, 
# age at diagnosis, tumor stage, and PAM50 subtype (ΔR² = 0.400, P < 2 × 10⁻¹⁶).

summary(lm(TE109score ~ apobec3B.del.copy + IA + TMB  + dx_age + stage + PAM50 + dataset2, data =dat_all))
# Call:
#   lm(formula = TE109score ~ apobec3B.del.copy + IA + TMB + dx_age + 
#        stage + PAM50 + dataset2, data = dat_all)
# 
# Residuals:
#   Min      1Q  Median      3Q     Max 
# -0.5263 -0.0458 -0.0074  0.0396  0.2694 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)    
# (Intercept)       -0.048044   0.017261   -2.78   0.0055 ** 
#   apobec3B.del.copy  0.012223   0.004526    2.70   0.0071 ** 
#   IA                 0.023217   0.016912    1.37   0.1703    
#   TMB                0.000191   0.000877    0.22   0.8274    
#   dx_age             0.000348   0.000280    1.24   0.2144    
#   stage2            -0.003935   0.006740   -0.58   0.5595    
#   stage3            -0.003340   0.008509   -0.39   0.6948    
#   stage4            -0.024836   0.012912   -1.92   0.0549 .  
#   PAM50Normal        0.061277   0.012982    4.72  2.9e-06 ***
#   PAM50LumB         -0.005255   0.007138   -0.74   0.4619    
#   PAM50Her2          0.047326   0.009339    5.07  5.3e-07 ***
#   PAM50Basal         0.029386   0.008931    3.29   0.0011 ** 
#   dataset2Inspire    0.030815   0.005803    5.31  1.5e-07 ***

# Using the INSPIRE-derived 109-TE composite score, we observed a significant positive association 
# with APOBEC3B deletion copy number across the combined INSPIRE and CLBCS cohorts
# (β = 0.0122, P = 0.0071), after adjustment for Indigenous American ancestry, TMB,
# age at diagnosis, tumor stage, PAM50 subtype, and study cohort.

library(glmnet)
library(dplyr)

############################################################
# A. Reverse training and validation datasets
# CLBCS = training
# INSPIRE = validation
############################################################
train_clbcs <- droplevels(
  dat2[dat2$dataset2 == "CLBCS", , drop = FALSE])

test_inspire <- dat2[
  dat2$dataset2 == "Inspire",,drop = FALSE]

cat("CLBCS training:", nrow(train_clbcs), "\n")
cat("INSPIRE validation:", nrow(test_inspire), "\n")

############################################################
# B. Construct covariate matrices
############################################################
# Ensure INSPIRE stage categories exist in CLBCS
unseen_stage <- setdiff(
  unique(as.character(test_inspire$stage)),
  levels(train_clbcs$stage)
)

if (length(unseen_stage) > 0) {
  stop(
    "INSPIRE contains stage categories absent from CLBCS: ",
    paste(unseen_stage, collapse = ", ")
  )
}

# Apply training stage levels
test_inspire$stage <- factor(
  test_inspire$stage,
  levels = levels(train_clbcs$stage)
)

# Check factor variation
if (nlevels(train_clbcs$stage) < 2) {
  stop("CLBCS has fewer than two stage levels.")
}

if (nlevels(droplevels(train_clbcs$PAM50)) < 2) {
  stop("CLBCS has fewer than two PAM50 levels.")
}

# Covariate formula
cov_formula <- ~ IA + TMB + dx_age + stage + PAM50
X_cov_train_clbcs <- model.matrix(cov_formula,data = train_clbcs)
X_cov_test_inspire <- model.matrix(cov_formula,data = test_inspire)

# Remove intercept
X_cov_train_clbcs <- X_cov_train_clbcs[,
  colnames(X_cov_train_clbcs) != "(Intercept)",
  drop = FALSE]

X_cov_test_inspire <- X_cov_test_inspire[,
  colnames(X_cov_test_inspire) != "(Intercept)",
  drop = FALSE]

stopifnot(
  identical(
    colnames(X_cov_train_clbcs),
    colnames(X_cov_test_inspire)
  )
)

# Remove nonvarying covariates in CLBCS
cov_sd <- apply(X_cov_train_clbcs, 2, sd)

keep_cov <- is.finite(cov_sd) & cov_sd > 0

if (any(!keep_cov)) {
  
  cat("Nonvarying CLBCS covariate columns:\n")
  print(names(keep_cov)[!keep_cov])
  
  if (any(X_cov_test_inspire[
    , !keep_cov, drop = FALSE
  ] != 0)) {
    stop(
      "INSPIRE contains a covariate category ",
      "not represented in CLBCS."
    )
  }
}

X_cov_train_clbcs <- X_cov_train_clbcs[
  , keep_cov, drop = FALSE
]

X_cov_test_inspire <- X_cov_test_inspire[
  , keep_cov, drop = FALSE
]

############################################################
# C. Construct TE matrices
############################################################
X_te_train_clbcs <- as.matrix(
  train_clbcs[, te_names, drop = FALSE]
)

X_te_test_inspire <- as.matrix(
  test_inspire[, te_names, drop = FALSE]
)

storage.mode(X_te_train_clbcs) <- "numeric"
storage.mode(X_te_test_inspire) <- "numeric"

# Remove TEs with no variation in CLBCS
te_sd <- apply(X_te_train_clbcs, 2, sd)

keep_te <- is.finite(te_sd) & te_sd > 0

X_te_train_clbcs <- X_te_train_clbcs[
  , keep_te, drop = FALSE
]

X_te_test_inspire <- X_te_test_inspire[
  , keep_te, drop = FALSE
]

cat(
  "Candidate TEs retained:",
  ncol(X_te_train_clbcs), "\n"
)

############################################################
# D. Combine covariates and TEs
############################################################
X_train_clbcs <- cbind(
  X_cov_train_clbcs,
  X_te_train_clbcs
)

X_test_inspire <- cbind(
  X_cov_test_inspire,
  X_te_test_inspire
)

stopifnot(
  identical(
    colnames(X_train_clbcs),
    colnames(X_test_inspire)
  )
)

# No penalty for clinical covariates
penalty_factor_clbcs <- c(
  rep(0, ncol(X_cov_train_clbcs)),
  rep(1, ncol(X_te_train_clbcs))
)

############################################################
# E. Run LASSO using CLBCS as training
############################################################
set.seed(1)

cv_clbcs <- cv.glmnet(
  x = X_train_clbcs,
  y = train_clbcs$CE10,
  alpha = 1,
  family = "gaussian",
  nfolds = 10,
  standardize = TRUE,
  penalty.factor = penalty_factor_clbcs,
  keep = TRUE
)

############################################################
# F. Extract CLBCS-selected TEs
############################################################
coef_clbcs <- as.matrix(
  coef(cv_clbcs, s = "lambda.1se")
)

coef_df_clbcs <- data.frame(
  feature = rownames(coef_clbcs),
  coefficient = as.numeric(coef_clbcs[, 1])
)

# Selected TE coefficients only
te_coef_clbcs <- coef_df_clbcs[
  coef_df_clbcs$feature %in%
    colnames(X_te_train_clbcs) &
    coef_df_clbcs$coefficient != 0,
  ,
  drop = FALSE
]

# Sort by absolute coefficient
te_coef_clbcs <- te_coef_clbcs[
  order(
    abs(te_coef_clbcs$coefficient),
    decreasing = TRUE
  ),
  ,
  drop = FALSE
]

cat(
  "Number of CLBCS-selected TEs:",
  nrow(te_coef_clbcs), "\n"
)
head(te_coef_clbcs)
dim(te_coef_clbcs)
# Save CLBCS-selected TE coefficients
teCLBCScoeff <- te_coef_clbcs

############################################################
# G. Calculate TE-only scores for INSPIRE
############################################################
beta_te_clbcs <- te_coef_clbcs$coefficient
names(beta_te_clbcs) <- te_coef_clbcs$feature

if (length(beta_te_clbcs) == 0) {
  stop("No TEs selected at lambda.1se.")
}

# INSPIRE TE-only score
test_inspire$TEscore_CLBCS <- drop(
  X_te_test_inspire[, names(beta_te_clbcs), drop = FALSE] %*% beta_te_clbcs
)

# CLBCS TE-only score (training samples)
train_clbcs$TEscore_CLBCS <- drop(
  X_te_train_clbcs[
    , names(beta_te_clbcs), drop = FALSE
  ] %*% beta_te_clbcs
)

############################################################
# H. Predict CE10 in INSPIRE using complete LASSO model
#including covariates
############################################################
pred_inspire <- as.numeric(
  predict(
    cv_clbcs,
    newx = X_test_inspire,
    s = "lambda.1se"
  )
)

# RMSE
RMSE_external_inspire <- sqrt(
  mean((test_inspire$CE10 - pred_inspire)^2)
)

cat("External RMSE:", RMSE_external_inspire, "\n")

# Clinical covariates only
fit0_inspire <- lm(
  CE10 ~ IA + TMB + dx_age +
    stage + PAM50,
  data = test_inspire
)

# Clinical covariates + TE score
fit1_inspire <- lm(
  CE10 ~ TEscore_CLBCS +
    IA + TMB + dx_age +
    stage + PAM50,
  data = test_inspire
)

# Check sample sizes
nobs(fit0_inspire)
nobs(fit1_inspire)

# R2 for clinical covariates only
summary(fit0_inspire)$r.squared

# R2 for clinical covariates + TE score
summary(fit1_inspire)$r.squared

# Incremental R2
summary(fit1_inspire)$r.squared -
  summary(fit0_inspire)$r.squared
# Using CLBCS as the training cohort,  LASSO selected 52 TEs. 
# When applying these coefficients to the independent INSPIRE cohort, 
# the resulting TE-derived score explained an additional 25.7% of CE10 variance, 
# beyond the clinical covariates (IA, TMB, dx_age, stage,PAM50).
# Statistical significance
anova(fit0_inspire, fit1_inspire)

# Correlation between complete predicted and observed CE10
cor.test(
  pred_inspire,
  test_inspire$CE10
)

# Correlation between TE-only score and observed CE10
cor.test(
  test_inspire$TEscore_CLBCS,
  test_inspire$CE10)

############################################################
# Combine out-of-sample TE scores
############################################################
# CLBCS: predicted using INSPIRE-trained model
TEscore_CLBCS <- data.frame(
  Tumor_Sample_Barcode =
    test$Tumor_Sample_Barcode,
  
  dataset2 = "CLBCS",
  
  CE10 = test$CE10,
  
  TEscore = test$TEscore_INSPIRE
)

# INSPIRE: predicted using CLBCS-trained model
TEscore_INSPIRE_only <- data.frame(
  Tumor_Sample_Barcode =
    test_inspire$Tumor_Sample_Barcode,
  dataset2 = "Inspire",
  CE10 = test_inspire$CE10,
  TEscore = test_inspire$TEscore_CLBCS)

# Combine
TEscore_combined <- dplyr::bind_rows(
  TEscore_CLBCS,TEscore_INSPIRE_only)

# Check
table(TEscore_combined$dataset2)
nrow(TEscore_combined)
View(TEscore_combined)

# Number of TEs selected by CLBCS
nrow(te_coef_clbcs)

str.dat<-structure_df(dat)
dat4 <-merge(dat,TEscore_combined[,c(1,4)] , by="Tumor_Sample_Barcode")

#how much variance of CE10 got explained from the combined CE10-predictive TE score
# Model without TEscore
fit0_all <- lm(
  CE10 ~ IA + TMB + dx_age +
    stage + PAM50 + dataset2,
  data = dat4
)

# Model with TEscore
fit1_all <- lm(
  CE10 ~ TEscore +
    IA + TMB + dx_age +
    stage + PAM50 + dataset2,
  data = dat4
)

# Check sample sizes
nobs(fit0_all)
nobs(fit1_all)

# R2
summary(fit0_all)$r.squared
summary(fit1_all)$r.squared

# Additional R2 explained by TEscore
summary(fit1_all)$r.squared -
  summary(fit0_all)$r.squared

# Statistical significance
anova(fit0_all, fit1_all)

#
fit2_all <- lm(
  CE10 ~ TEscore * dataset2 +
    IA + TMB + dx_age + stage + PAM50,
  data = dat4
)

anova(fit1_all, fit2_all)
> fit2_all <- lm(
  +   CE10 ~ TEscore * dataset2 +
    +     IA + TMB + dx_age + stage + PAM50,
  +   data = dat4
  + )
> anova(fit1_all, fit2_all)
# Analysis of Variance Table
# 
# Model 1: CE10 ~ TEscore + IA + TMB + dx_age + stage + PAM50 + dataset2
# Model 2: CE10 ~ TEscore * dataset2 + IA + TMB + dx_age + stage + PAM50
#   Res.DfRSS Df Sum of Sq    F    Pr(>F)  
# 1    649 3.60                           
# 2    648 3.58  1    0.0151 2.73  0.099 .


summary(lm( CE10 ~ TEscore + IA + TMB  + dx_age + stage + PAM50 + dataset2, data = dat4))
summary(lm(TEscore ~ apobec3B.del.copy + IA + TMB  + dx_age + stage + PAM50 + dataset2, data =dat4))
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)    
# (Intercept)       -0.027320   0.017939   -1.52   0.1283    
# apobec3B.del.copy  0.012224   0.004698    2.60   0.0095 ** 
# IA                 0.026051   0.017580    1.48   0.1389    
# TMB                0.001521   0.000910    1.67   0.0950 .  
# dx_age            -0.000184   0.000292   -0.63   0.5281    
# stage2            -0.003856   0.007005   -0.55   0.5822    
# stage3            -0.002246   0.008827   -0.25   0.7993    
# stage4            -0.014490   0.013497   -1.07   0.2834    
# PAM50Normal        0.062481   0.013439    4.65 0.000004 ***
# PAM50LumB          0.000194   0.007409    0.03   0.9792    
# PAM50Her2          0.039178   0.009712    4.03 0.000061 ***
# PAM50Basal         0.034752   0.009303    3.74   0.0002 ***
# dataset2Inspire    0.141303   0.006026   23.45  < 2e-16 ***
dim(te_coef_clbcs)
res_CE10_7dat <-merge(res_CE10_6dat,te_coef_clbcs,by.x="TE" , by.y="feature", all.x=T)
sum(!is.na(res_CE10_7dat$beta_te))
sum(!is.na(res_CE10_7dat$coefficient.y))
colnames(res_CE10_7dat)[39:40]<-c("coefficent_INSPIRE_derived_TE109", "coefficent_CLBCS_derived_TE52")
#write.csv(res_CE10_7dat,"res_CE10_7dat.csv", row.names = F)

#######mediation analysis#####################
# make sure types are correct
dat_all$PAM50 <- factor(dat_all$PAM50, levels = c("LumA","Normal","LumB","Her2","Basal"))

library(mediation)
dat5 <-dat4[,c("CE10","apobec3B.del.copy", "IA","dx_age", "stage", "TMB", "PAM50","TEscore","dataset2")]%>%filter(!is.na(CE10) & !is.na(apobec3B.del.copy))
dat5$apobec3B.del.copy <- as.numeric(as.character(dat5$apobec3B.del.copy))
med_model <- lm(TEscore ~ apobec3B.del.copy + IA + TMB +dx_age +stage +PAM50 + dataset2, data = dat5)
summary(med_model)
out_model <- lm(CE10 ~ TEscore + apobec3B.del.copy + IA + TMB  + dx_age + stage +PAM50+ dataset2, 
                data = dat5)
summary(out_model)
med_out <- mediate(
  med_model,out_model,
  treat = "apobec3B.del.copy",
  mediator = "TEscore",
  boot = TRUE,sims = 2000)

summary(med_out)
# To investigate whether TE expression patterns might contribute to the association between 
# APOBEC3B deletion and CE10, we performed an exploratory mediation analysis using cross-cohort 
# TE-derived CE10 scores generated by bidirectional LASSO regression. After adjustment for genetic 
# ancestry, tumor mutational burden, age at diagnosis, stage, PAM50 subtype, and cohort, the estimated
# indirect effect through the TE-derived score was statistically significant 
# (ACME = 0.00871, 95% CI: 0.00255–0.01482, P = 0.009), whereas the direct effect was not significant
# (ADE = 0.00667, P = 0.169). These findings suggest a potential indirect association
# involving TE expression patterns, although causal mediation cannot be established from 
# these observational analyses.
# Sample Size Used: 659 
med_df <- data.frame(
  Effect = c("ACME", "ADE", "Total Effect", "Proportion Mediated"),
  
  Estimate = c(
    med_out$d0,
    med_out$z0,
    med_out$tau.coef,
    med_out$n0),
  
  CI_lower = c(
    med_out$d0.ci[1],
    med_out$z0.ci[1],
    med_out$tau.ci[1],
    med_out$n0.ci[1]),
  
  CI_upper = c(
    med_out$d0.ci[2],
    med_out$z0.ci[2],
    med_out$tau.ci[2],
    med_out$n0.ci[2]),
  
  p_value = c(
    med_out$d0.p,
    med_out$z0.p,
    med_out$tau.p,
    med_out$n0.p))

write.csv(med_df,"mediation_results_TE109n52score.csv",row.names = FALSE)

dat5$deletion.copy <-factor(dat5$apobec3B.del.copy)
dat6<-dat5%>%filter(!is.na(apobec3B.del.copy) & TEscore > -0.25)
tescore.apo <- make_panel(dat6, "deletion.copy", "TEscore", tag = "H",
                          show_xlab = TRUE, xlab_txt = "Copy of APOBEC3A/B deletion", 
                          ylab_txt = "CE10-predictive TE score")
png("Y:/ding/latina_BC/paper/paperwriting/Figure_TE109n52score.apo1216f1.png",
    width = 6*600, height = 6*600, res = 600, pointsize = 8)
print(tescore.apo)
dev.off()

###########Make all 8 plots related to APOBEC3A/B deletion association#######
# Figure 6
# 1) Small numeric panel helper (violin + box + beeswarm)
# -----------------------
p11 <- make_panel(df3, "deletion.copy", ia_col,tag = "A",
                  show_xlab = TRUE, xlab_txt = "Copy of APOBEC3A/B deletion",
                  ylab_txt = if (ia_col == "Indigenous_American") "Indigenous American" else "Native American")
summary(lm(CE10 ~ Native_American +factor(stage) + dx_age+ TMB + PAM50,data=df3))
#plot(p11)
p12 <- make_panel(df3, "deletion.copy", "SBS2",tag = "B",
                  show_xlab = TRUE, xlab_txt = "Copy of APOBEC3A/B deletion", ylab_txt = "SBS2")
#plot(p12)
p22 <- make_panel(df3, "deletion.copy", "SBS13",tag = "C",
                  show_xlab = TRUE, xlab_txt = "Copy of APOBEC3A/B deletion", ylab_txt = "SBS13")
#plot(p22)
# p33 <- make_panel(df3, "deletion.copy", "CE10",
#                   show_xlab = TRUE, xlab_txt = "Copy of APOBEC3A/B deletion", ylab_txt = "CE10")
# 
# plot(p33)
# # If you add custom themes/borders later, RE-APPLY legend placement after them:
leg_fix <- theme(
  legend.position      = c(0.3, 0.992),
  legend.justification = c(0.5, 1),
  legend.direction     = "vertical",
  legend.background    = element_rect(fill = scales::alpha("white", 0.85), colour = NA),
  legend.key           = element_blank(), 
  legend.title         = element_text(size = 10, margin = margin(r = 4)),
  legend.text          = element_text(size = 9))
# line4nop2 <- line4nop +leg_fix
# plot(line4nop2)
# 1) Function: build DF for one mutation (no p-values needed now)
make_trend_df <- function(x, n, scores = c(0,1,2), mutation_name) {
  df <- data.frame(Copy  = scores,Mut   = x,Total = n
  ) %>%
    mutate(
      Prop     = Mut / Total,
      Mutation = mutation_name
    )
  # logistic fit for smooth line
  fit <- glm(cbind(Mut, Total - Mut) ~ Copy,
             data = df, family = binomial)
  df$Fit <- predict(fit, type = "response")
  df
}
df_all <- bind_rows(
  make_trend_df(c(17, 16,  5), n, scores, "E542K"),
  make_trend_df(c(20, 21, 12), n, scores, "E545K"),
  make_trend_df(c(68, 41, 13), n, scores, "H1047R/L/Q/Y"),
  make_trend_df(c(37, 38, 18), n, scores, "5 APOBEC mutations"))
df_all$Prop <-round(df_all$Prop,2)
df_all$Prop[df_all$Copy==1&df_all$Mutation=="H1047R/L/Q/Y"]<-0.155
# 3) Colors
my_cols <- c(
  "E542K"              = "forestgreen",
  "E545K"              = "brown4",
  "H1047R/L/Q/Y"       = "#006ddb",
  "5 APOBEC mutations" = "magenta")
line4nop2 <- ggplot(df_all, aes(x = Copy, color = Mutation)) +
  geom_point(aes(y = Prop), size = 1.6) +
  geom_line(aes(y = Fit), linewidth = 0.6) +
  scale_color_manual(name = "PIK3CA somatic mutation", values = my_cols) +
  scale_x_continuous(breaks = c(0,1,2)) +
  labs(
    x = "Copy of APOBEC3A/B deletion",
    y = "Frequency of mutation",
    tag = "D"                              # <-- ADD THIS
  ) +
  theme_bw(base_size = 8) + 
  mytheme0 +
  theme(
    plot.margin = margin(t = 3, r = 1, b = 3, l = 3),
    legend.position = c(0.35, 0.78),
    legend.title = element_text(size = 8.5),
    legend.text  = element_text(size = 8),
    legend.key.size = grid::unit(0.30, "cm"),
    legend.spacing.y = grid::unit(0.08, "cm"),
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    panel.border = element_rect(
      color = "black",fill = NA, linewidth = 0.8),
    
    # Panel label D
    plot.tag = element_text(
      face = "bold",size = 14),
    plot.tag.position = c(0.015, 0.98)) +
  coord_cartesian(xlim = c(0, 2))
##figure3 apobec figure
lay <- rbind(
  c( 1,  2),c( 3,  4)
)
# plots in order 1..11
grobs <- list(
  p11, p12,
  p22, line4nop2
)
stopifnot(max(lay, na.rm = TRUE) == length(grobs))
# draw to the device
gridExtra::grid.arrange(
  grobs = grobs,
  layout_matrix = lay,
  widths  = c(1, 1),
  heights = c(1, 1))

png("old_Fig4apobec11182026.png",
    width = 5*600, height = 5*600, res = 600, pointsize = 8)
gridExtra::grid.arrange(
  grobs = grobs,
  layout_matrix = lay,
  widths  = c(1, 1),
  heights = c(1, 1))
dev.off()

############################################################
## PANELS E-H
## Panel E: APOBEC3A/B deletion copy vs CE10
## Panel F: APOBEC3A/B deletion association with individual TEs
## Panel G: Individual TE association with CE10
## Panel H: APOBEC3A/B deletion copy vs CE10-predictive TE score
############################################################
## 0. Clear open graphics devices
############################################################
while (dev.cur() > 1) {
  dev.off()
}
############################################################
## 1. Load packages
############################################################
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggbeeswarm)
  library(cowplot)
  library(grid)
})


# ############################################################
## 4. General plot theme
############################################################
mytheme0 <- theme(
  strip.background = element_rect(
    fill = "white",colour = "black"),
  strip.text.x = element_text(
    size = 12,colour = "brown"),
  plot.title = element_text(
    size = 11,colour = "brown"),
  
  axis.title = element_text(
    size = 10,colour = "black"),
  axis.text = element_text(
    size = 9.5,colour = "black"),
  panel.background = element_rect(
    fill = "white",colour = "black"),
  panel.grid.major.y = element_line(
    colour = "grey",linetype = 1,linewidth = 0.25),
  panel.grid.minor.y = element_line(
    colour = "grey",linetype = 2,linewidth = 0.2
  ),
  panel.grid.major.x = element_blank(),
  panel.grid.minor.x = element_blank(),
  legend.title = element_text(size = 9.5),
  legend.text = element_text(size = 9)
)
############################################################
## 5. TE-class colors
############################################################
te_colors <- c(
  "DNA"   = "magenta","LINE"  = "royalblue",
  "LTR"   = "black","SINE"  = "brown4",
  "SVA"   = "green","Other" = "gray70"
)
############################################################
## 6. Function for Panels E and H
############################################################
make_group_panel <- function(
    dat,xvar,yvar,xlab_txt,ylab_txt
) {
  ## Use a true independent data.frame copy
  d <- as.data.frame(dat)
  if (!xvar %in% colnames(d)) {
    stop("Variable '", xvar, "' is missing from the input data.")
  }
  if (!yvar %in% colnames(d)) {
    stop("Variable '", yvar, "' is missing from the input data.")
  }
  ## Remove rows missing the variables used in the plot
  d <- d[!is.na(d[[xvar]]) &!is.na(d[[yvar]]),,drop = FALSE ]
  ## Ensure deletion-copy groups are categorical
  d[[xvar]] <- factor(as.character(d[[xvar]]),
                      levels = c("0", "1", "2"))
  
  deletion_colors <- c("0" = "#1f77b4","1" = "magenta","2" = "#2ca02c")
  deletion_shapes <- c(
    "0" = 19,"1" = 19, "2" = 19)
  ggplot(d,aes(x = .data[[xvar]],y = .data[[yvar]])) +
    geom_violin(width = 0.8,alpha = 0.12,
                fill = "orange",colour = "brown4", na.rm = TRUE) +
    ggbeeswarm::geom_quasirandom(
      aes(colour = .data[[xvar]],
          shape = .data[[xvar]]),
      size = 1.4,alpha = 0.55,
      dodge.width = 0.6,show.legend = FALSE,na.rm = TRUE
    ) +
    geom_boxplot(
      width = 0.45,alpha = 0.15,
      outlier.shape = NA,colour = "black",na.rm = TRUE) +
    scale_colour_manual(
      values = deletion_colors,drop = FALSE) +
    scale_shape_manual(values = deletion_shapes,drop = FALSE) +
    labs(
      x = xlab_txt,y = ylab_txt) +
    theme_classic(base_size = 8) +
    mytheme0 +
    theme(
      plot.margin = margin(3, 3, 3, 3),
      axis.text.x = element_text(size = 9.5),
      axis.text.y = element_text(size = 9.5
      ),
      axis.title.x = element_text(size = 9.5,margin = margin(t = 3)
      ),
      axis.title.y = element_text(size = 9.5, margin = margin(r = 3)
      )
    )
}
############################################################
## 7. Volcano-plot function for Panels F and G
###########################################################
make_volcano <- function(
    res_df,
    xlab_expr,
    use_y = c("FDR", "P"),
    show_other = FALSE
) {
  use_y <- match.arg(use_y)
  ## Convert to independent data.frame
  ## This prevents later data.table operations from modifying
  ## the data stored in the ggplot object.
  d <- as.data.frame(res_df)
  required_columns <- c("estimate","TE_class_group")
  if (use_y == "FDR") {
    y_var <- "neglog10FDR"
    y_lab <- expression(-log[10](FDR))
  } else {
    y_var <- "neglog10P"
    y_lab <- expression(-log[10](P))
  }
  required_columns <- c(
    required_columns,
    y_var
  )
  missing_columns <- setdiff(
    required_columns,colnames(d)
  )
  if (length(missing_columns) > 0) {
    stop( "The following volcano-plot columns are missing: ",
          paste(missing_columns, collapse = ", "))
  }
  ## Remove missing and nonfinite plotting values
  d <- d[!is.na(d$estimate) &
           is.finite(d$estimate) &
           !is.na(d[[y_var]]) &
           is.finite(d[[y_var]]) &
           !is.na(d$TE_class_group),,drop = FALSE]
  ## If Other should not be shown, remove those points
  if (!show_other) {
    d <- d[as.character(d$TE_class_group) != "Other", ,drop = FALSE ]
    colors_use <- te_colors[names(te_colors) != "Other"]
    class_levels <- c("DNA","LINE","LTR","SINE","SVA"
    )
  } else {
    colors_use <- te_colors
    class_levels <- c("DNA","LINE","LTR","SINE","SVA", "Other")
  }
  d$TE_class_group <- factor(
    as.character(d$TE_class_group),
    levels = class_levels
  )
  ggplot(
    d,
    aes(
      x = estimate,
      y = .data[[y_var]],
      colour = TE_class_group
    )
  ) +
    geom_point(
      alpha = 0.8,
      size = 1.2,
      na.rm = TRUE
    ) +
    geom_hline(
      yintercept = -log10(0.05),
      linetype = 2,
      colour = "gray50",
      linewidth = 0.35
    ) +
    geom_vline(
      xintercept = 0,
      linetype = 2,
      colour = "gray50",
      linewidth = 0.35
    ) +
    scale_colour_manual(
      values = colors_use,
      breaks = class_levels,
      drop = FALSE
    ) +
    labs(
      x = xlab_expr,
      y = y_lab,
      colour = "TE class"
    ) +
    mytheme0 +theme(
      plot.margin = margin(3, 3, 3, 3),
      legend.position = c(0.02, 0.98),
      legend.justification = c(0, 1),
      legend.key = element_blank(),
      legend.background = element_blank(),
      legend.spacing.y = unit(0.08, "cm"),
      legend.key.height = unit(  0.3,  "cm"),
      axis.title.x = element_text(size = 9.8,
                                  margin = margin(t = 3)),
      axis.title.y = element_text(size = 9.8,
                                  margin = margin(r = 2) ),
      axis.text.y = element_text(
        margin = margin(r = 0)
      )
    )
}
############################################################
## 8. Panel E
## APOBEC3A/B deletion copy vs CE10
############################################################
# df3 <- read.csv(
#   df3_file,
#   stringsAsFactors = FALSE,
#   check.names = FALSE
# )
df3$deletion.copy <- factor(
  as.character(df3$deletion.copy),
  levels = c("0", "1", "2")
)
p_E <- make_group_panel(
  dat = df3,
  xvar = "deletion.copy",
  yvar = "CE10",
  xlab_txt = "Copy of APOBEC3A/B deletion",
  ylab_txt = "CE10"
)

############################################################
## 9. Prepare CE10-TE results for Panel G
############################################################
## Create a completely independent data.frame
res_CE10_plot <- as.data.frame(res_CE10_final)
## Confirm required columns
required_CE10_columns <- c(
  "TE","estimate","FDR"
)
missing_CE10_columns <- setdiff(
  required_CE10_columns,
  colnames(res_CE10_plot)
)
if (length(missing_CE10_columns) > 0) {
  stop(
    "Missing columns in res_CE10_final: ",
    paste(missing_CE10_columns, collapse = ", ")
  )
}
############################################################
## 10. Rebuild the TE class for Panel G if needed
############################################################
## Convert Retroposon to SVA
if ("repClass" %in% colnames(res_CE10_plot)) {
  res_CE10_plot$repClass[
    res_CE10_plot$repClass == "Retroposon"
  ] <- "SVA"
}

## Build TE_class_group from repClass
if ("repClass" %in% colnames(res_CE10_plot)) {
  res_CE10_plot$TE_class_group <- ifelse(
    res_CE10_plot$repClass %in%
      c("DNA", "LINE", "LTR", "SINE", "SVA"),
    res_CE10_plot$repClass,
    "Other"
  )
  
} else if (!"TE_class_group" %in% colnames(res_CE10_plot)) {
  stop(
    "Panel F requires either repClass or TE_class_group ",
    "in res_CE10_final."
  )
}
res_CE10_plot$TE_class_group <- factor(
  as.character(res_CE10_plot$TE_class_group),
  levels = c( "DNA","LINE","LTR","SINE","SVA","Other"
  )
)
############################################################
## 11. Recalculate plotting statistics for Panel G
############################################################
## Protect against log10(0)
res_CE10_plot$neglog10FDR <- -log10(
  pmax(
    res_CE10_plot$FDR,
    .Machine$double.xmin
  )
)
## Restrict extreme values for visualization only
## Statistical results themselves remain unchanged.
res_CE10_plot$estimate_plot <- pmin(res_CE10_plot$estimate,0.03
)
# res_CE10_plot$neglog10FDR_plot <- pmin(
#    res_CE10_plot$neglog10FDR,
#    8
#  )
res_CE10_plot$neglog10FDR_plot <- res_CE10_plot$neglog10FDR
## make_volcano expects standard column names
res_CE10_plot$estimate_original <- res_CE10_plot$estimate
res_CE10_plot$neglog10FDR_original <-
  res_CE10_plot$neglog10FDR
res_CE10_plot$estimate <- res_CE10_plot$estimate_plot
res_CE10_plot$neglog10FDR <-
  res_CE10_plot$neglog10FDR_plot
############################################################
## 12. Panel G
## Individual TE association with CE10
############################################################
p_G <- make_volcano(
  res_df = res_CE10_plot,
  xlab_expr = expression(
    beta~"(TE" %->% "CE10)"),
  use_y = "FDR",
  show_other = FALSE
)
############################################################
## 13. Panel H
## APOBEC3A/B deletion copy vs CE10-predictive TE score
############################################################
summary(lm(TEscore ~ apobec3B.del.copy + IA + TMB  + dx_age + stage + PAM50 + dataset2, data =dat4))
tescore.apo <- make_panel(dat6, "deletion.copy", "TEscore", tag = "H",
                          show_xlab = TRUE, xlab_txt = "Copy of APOBEC3A/B deletion", 
                          ylab_txt = "CE10-predictive TE score")


te_score_data <- as.data.frame(
  dat6)

te_score_data$deletion.copy <- factor(
  as.character(te_score_data$deletion.copy),
  levels = c("0", "1", "2")
)

p_H <- make_group_panel(
  dat = te_score_data,
  xvar = "deletion.copy",
  yvar = "TEscore",
  xlab_txt = "Copy of APOBEC3A/B deletion",
  ylab_txt = "CE10-predictive TE score"
)
############################################################
## 14. Read APOBEC deletion-TE results for Panel F
############################################################
res_apo <- apo.rna.purity
## Make an independent data.frame for plotting
res_apo_plot <- as.data.frame(
  data.table::copy(res_apo)
)
required_apo_columns <- c(
  "TE","estimate","p_value","repClass"
)
missing_apo_columns <- setdiff(
  required_apo_columns,
  colnames(res_apo_plot)
)
if (length(missing_apo_columns) > 0) {
  stop(
    "Missing columns in APOBEC-TE result file: ",
    paste(missing_apo_columns, collapse = ", "))
}
############################################################
## 15. Prepare Panel F plotting variables
############################################################
res_apo_plot$repClass[
  res_apo_plot$repClass == "Retroposon"
] <- "SVA"
res_apo_plot$TE_class_group <- ifelse(
  res_apo_plot$repClass %in%
    c("DNA", "LINE", "LTR", "SINE", "SVA"),
  res_apo_plot$repClass,
  "Other"
)
res_apo_plot$TE_class_group <- factor(
  res_apo_plot$TE_class_group,
  levels = c("DNA","LINE","LTR","SINE","SVA","Other" ))
res_apo_plot$neglog10P <- -log10(
  pmax(
    res_apo_plot$p_value,
    .Machine$double.xmin
  )
)
############################################################
## 16. Panel F
## APOBEC deletion association with individual TEs
############################################################
p_F <- make_volcano(
  res_df = res_apo_plot,
  xlab_expr = expression(
    beta~"(APOBEC deletion" %->% "TE)"
  ),
  use_y = "P",
  show_other = FALSE)
## Move Panel F TE legend slightly upward
p_F <- p_F +
  theme(
    legend.position = c(0.02, 1.02),
    legend.justification = c(0, 1)
  )
############################################################
## 17. Diagnostic checks before combining
############################################################
cat("\nPanel G data dimensions:\n")
print(dim(res_CE10_plot))
cat("\nPanel G TE-class counts:\n")
print(
  table(res_CE10_plot$TE_class_group,useNA = "ifany"
  )
)
cat("\nPanel G number with FDR < 0.05:\n")
print(
  sum(res_CE10_final$FDR < 0.05,na.rm = TRUE))

cat("\nPanel F data dimensions:\n")
print(dim(res_apo_plot))
cat("\nPanel F TE-class counts:\n")
print(
  table(res_apo_plot$TE_class_group,useNA = "ifany"))
cat("\nPanel F number with P < 0.05:\n")
print(
  sum(res_apo_plot$p_value < 0.05,na.rm = TRUE))

cat("\nRequired plotting columns:\n")
print(
  c(
    Panel_G_TE_class_group =
      "TE_class_group" %in% colnames(res_CE10_plot),
    Panel_F_TE_class_group =
      "TE_class_group" %in% colnames(res_apo_plot),
    Panel_G_neglog10FDR =
      "neglog10FDR" %in% colnames(res_CE10_plot),
    Panel_F_neglog10P =
      "neglog10P" %in% colnames(res_apo_plot)
  )
)

############################################################
## 18. Assign final margins
############################################################
p_E <- p_E +
  theme(plot.margin = margin(4, 4, 2, 4))
p_F <- p_F +
  theme(plot.margin = margin(2, 4, 4, 4))
p_G <- p_G +
  theme(plot.margin = margin(4, 4, 2, 4))
p_H <- p_H +
  theme(plot.margin = margin(2, 4, 4, 4))

############################################################
## 19. Validate each panel before combining
############################################################
## ggplot_build() forces ggplot to evaluate all aesthetics.
## The code stops here if any required variable is missing.
invisible(ggplot_build(p_E))
invisible(ggplot_build(p_F))
invisible(ggplot_build(p_G))
invisible(ggplot_build(p_H))
cat("\nAll four plots passed ggplot_build().\n")
############################################################
## 20. Combine Figure 6 panels E-H
## Layout:
## E | F
## G | H
############################################################
Fig6_EFGH <- cowplot::plot_grid(
  p_E,p_H,p_F,p_G,
  nrow = 2,ncol = 2,
  align = "hv",axis = "tblr",
  rel_widths = c(1, 1),
  rel_heights = c(1, 1),
  labels = c("E","F","G","H"),
  label_size = 12,
  label_fontface = "bold",label_x = 0.02,
  label_y = 0.99,hjust = 0,vjust = 1)
############################################################
## 21. Preview in RStudio
############################################################
#print(Fig6_EFGH)
############################################################
## 22. Save publication-quality PNG
############################################################
# png("oldEFGH.png",
#     width = 6.4 * 600,height = 5.0 * 600,
#     res = 600,pointsize = 8,bg = "white")
# print(Fig6_EFGH)
# dev.off()
###########################################################
## FINAL FIGURE: PANELS A-H
##
## Layout:
##
## A | B
## C | D
## E | F
## G | H
############################################################
library(cowplot)
# ----------------------------------------------------------
# 1. Remove existing tags from A-D
# ----------------------------------------------------------
p_A <- p11 + labs(tag = NULL)
p_B <- p12 + labs(tag = NULL)
p_C <- p22 + labs(tag = NULL)
p_D <- line4nop2 + labs(tag = NULL)

# E-H do not currently have tags inside the ggplot objects
p_E2 <- p_E + labs(tag = NULL)
p_F2 <- p_F + labs(tag = NULL)
p_G2 <- p_G + labs(tag = NULL)
p_H2 <- p_H + labs(tag = NULL)
# ----------------------------------------------------------
# 2. Give all panels similar outer margins
# ----------------------------------------------------------
panel_margin <- theme(
  plot.margin = margin(t = 4,r = 4,b = 4,l = 4))
p_A <- p_A + panel_margin
p_B <- p_B + panel_margin
p_C <- p_C + panel_margin
p_D <- p_D + panel_margin
p_E2 <- p_E2 + panel_margin
p_F2 <- p_F2 + panel_margin
p_G2 <- p_G2 + panel_margin
p_H2 <- p_H2 + panel_margin
############################################################
## Standardize border for ALL panels A-H
############################################################
same_border <- theme(
  panel.border = element_rect(colour = "black",fill = NA,linewidth = 0.8))
p_A  <- p_A  + same_border
p_B  <- p_B  + same_border
p_C  <- p_C  + same_border
p_D  <- p_D  + same_border
p_E2 <- p_E2 + same_border
p_F2 <- p_F2 + same_border
p_G2 <- p_G2 + same_border
p_H2 <- p_H2 + same_border
# ----------------------------------------------------------
# 3. Combine all 8 panels
# ----------------------------------------------------------
Fig_AH <- cowplot::plot_grid(
  p_A,  p_B,p_C,  p_D,
  p_E2, p_F2,p_G2, p_H2,
  ncol = 2,nrow = 4,
  align = "hv",axis = "tblr",
  rel_widths = c(1, 1),
  rel_heights = c(1, 1, 1, 1),
  labels = LETTERS[1:8],
  label_size = 14,
  label_fontface = "bold",
  label_x = 0.025,label_y = 0.99,
  hjust = 0,vjust = 1)
# ----------------------------------------------------------
# 4. Preview
# ----------------------------------------------------------
#print(Fig_AH)
# ----------------------------------------------------------
# 5. Save 600-dpi publication figure
# ----------------------------------------------------------
png("Fig6_APOBEC_A_H1219.png",
    width = 5.5 * 600,height = 9 * 600,
    res = 600,pointsize = 8,bg = "white")
print(Fig_AH)
dev.off()

##########make forest plots###################
## ============================================================
## Combined forest plots: CE9 + CE10
## CE9  = panels A-D
## CE10 = panels E-H
## Shared column headers appear only once above CE9.
## Output: PNG + PDF
## ============================================================
## 1. Packages
## ============================================================
packages <- c(
  "ggtext",
  "cowplot",
  "readr",
  "dplyr",
  "stringr",
  "ggplot2",
  "scales"
)
for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}
library(readr)
library(dplyr)
library(stringr)
library(ggplot2)
library(cowplot)
library(scales)
library(ggtext)
## ============================================================
## 2.  Input File preparation
## ============================================================
recurrforest1 <-merge(i749.inspire7.assoc[c(1,38:40)],marker46 ,by="id")%>%
  mutate(data="INSPIRE", method="multivariate logistic regression adjust age,race, stage, PAM50")
colnames(recurrforest1)[2:4]<-c("estimate","std","p")
recurrforest2 <-merge(i312clbcs7.sassoc[c(1,34:36)],marker46 ,by="id")%>%
  mutate(data="CLBCS", method="multivariate logistic regression adjust age,race, stage, PAM50")
colnames(recurrforest2)[2:4]<-c("estimate","std","p")
recurr2 <-rbind(recurrforest1,recurrforest2)
recurr2$OR <- exp(recurr2$estimate)
recurr2$lower95 <- exp(recurr2$estimate - 1.96 * recurr2$std)
recurr2$upper95 <- exp(recurr2$estimate + 1.96 * recurr2$std)

# Round to 3 decimal places
recurr2[, c("OR", "lower95", "upper95")] <-
  round(recurr2[, c("OR", "lower95", "upper95")], 3)
write.csv(recurr2, "recurr2CE9CE10.OR.csv")
View(res2)
recur2s <-recurr2%>%filter(id %in% c("CE9","CE10"))
recur2s$N <-ifelse(recur2s$data=="INSPIRE", 682,305)
library(metafor)
library(dplyr)

#----------------------------------
# 1. Prepare input data for Meta analysis
#----------------------------------
meta.input <- recur2s %>%
  dplyr::filter(id %in% c("CE9", "CE10")) %>%
  dplyr::mutate(
    beta = as.numeric(estimate),
    SE = as.numeric(std)
  )

# Check input
print(meta.input)

#----------------------------------
#----------------------------------
# 2. Meta-analysis function
#----------------------------------
run_meta <- function(marker_name) {
  
  dat <- meta.input %>%
    dplyr::filter(id == marker_name)
  
  # Fixed-effect meta-analysis
  meta.FE <- metafor::rma(
    yi = beta,
    sei = SE,
    data = dat,
    method = "FE"
  )
  
  # Random-effects meta-analysis
  meta.RE <- metafor::rma(
    yi = beta,
    sei = SE,
    data = dat,
    method = "REML"
  )
  
  # Extract results
  extract_result <- function(fit, model) {
    
    data.frame(
      Marker = marker_name,
      Model = model,
      beta = as.numeric(coef(fit)),
      SE = fit$se,
      OR = exp(as.numeric(coef(fit))),
      CI_lower = exp(fit$ci.lb),
      CI_upper = exp(fit$ci.ub),
      P = fit$pval,
      I2 = fit$I2,
      tau2 = fit$tau2,
      Q = fit$QE,
      P_heterogeneity = fit$QEp
    )
  }
  
  results <- dplyr::bind_rows(
    extract_result(meta.FE, "Fixed-effect"),
    extract_result(meta.RE, "Random-effects")
  )
  
  return(results)
}

#----------------------------------
# 3. Run CE9 and CE10
#----------------------------------
meta.CE9 <- run_meta("CE9")
meta.CE10 <- run_meta("CE10")

#----------------------------------
# 4. Combine results
#----------------------------------
meta.results <- dplyr::bind_rows(
  meta.CE9,
  meta.CE10
)

#print(meta.results)
# # > print(meta.results)
#    Marker          Model  beta    SE    OR CI_lower CI_upper        P   I2   tau2      Q P_heterogeneity
# 1    CE9   Fixed-effect -0.403 0.118 0.668    0.530    0.843 0.000651  0.0 0.0000 0.0857            0.77
# 2    CE9 Random-effects -0.403 0.118 0.668    0.530    0.843 0.000651  0.0 0.0000 0.0857            0.77
# 3   CE10   Fixed-effect -0.302 0.120 0.740    0.584    0.936 0.012097 41.9 0.0000 1.7202            0.19
# 4   CE10 Random-effects -0.323 0.163 0.724    0.526    0.997 0.047570 41.9 0.0231 1.7202            0.19

write.csv(meta.results,"meta.resultsCE9_CE10.csv")
race2 <-merge(i749.inspire7.assoc[c(1,12:15)],marker46,by="id")%>%
  mutate(data="INSPIRE", method="Wilcoxon test difference between Latina and Non-Hispanic Whites")
colnames(race2)[2:5]<-c("p.Wilcoxon.2race", "estimate.Wilcox.2race","hl_low","hl_high")
race2tcga <- merge(TableS12B4[,c(1,33:36)],race2[,-c(2:5)],by="id")
colnames(race2tcga)[2:5]<-c("p.Wilcoxon.2race", "estimate.Wilcox.2race","hl_low","hl_high")
race2tcga$data<-"TCGA"
race2tcga$p.Wilcoxon.2race<-as.numeric(race2tcga$p.Wilcoxon.2race)
race2tcga.inspire <-rbind(race2, race2tcga)
iaa2 <-merge(i703.inspire.sn8.assoc[,c(1,7:9)],marker46, by.x="sig",by.y="id")%>%
  mutate(data="Latina748", method="multivariate linear regression  regression of a marker on Age, Indigenous American ancestry, stage, and PAM50 subtype")
colnames(iaa2)[2:4]<-c("p","std","estimate")

## ============================================================
## 3. Helper functions
## ============================================================
clean_names <- function(df) {
  names(df) <- names(df) |>
    stringr::str_trim() |>
    stringr::str_to_lower() |>
    stringr::str_replace_all("\\s+", "_")
  df
}
## ------------------------------------------------------------
## Logistic regression
## beta -> OR
## ------------------------------------------------------------
forest_df_logistic <- function(
    df,
    beta_col = "estimate",
    se_col = "std",
    p_col = "p") {
  stopifnot(
    all(c("marker", "order") %in% names(df))
  )
  beta <- as.numeric(df[[beta_col]])
  if (
    se_col %in% names(df) &&
    !all(is.na(df[[se_col]]))
  ) {
    se <- as.numeric(df[[se_col]])
  } else {
    stopifnot(
      p_col %in% names(df)
    )
    p <- as.numeric(df[[p_col]])
    p <- pmax(
      pmin(p, 1 - 1e-16),
      1e-16)
    z <- qnorm(1 - p / 2)
    se <- abs(beta) / z
  }
  tibble(
    marker = df$marker,
    order  = as.numeric(df$order),
    x      = exp(beta),
    x_low  = exp(beta - 1.96 * se),
    x_high = exp(beta + 1.96 * se),
    scale  = "log",
    ref    = 1
  )
}
## ------------------------------------------------------------
## Linear result using supplied CI
## ------------------------------------------------------------
forest_df_linear_ci <- function(
    df,
    est_col,
    lo_col,
    hi_col) {
  stopifnot(
    all(
      c(
        "marker",
        "order",
        est_col,
        lo_col,
        hi_col
      ) %in% names(df)
    )
  )
  tibble(
    marker = df$marker,
    order  = as.numeric(df$order),
    x      = as.numeric(df[[est_col]]),
    x_low  = as.numeric(df[[lo_col]]),
    x_high = as.numeric(df[[hi_col]]),
    scale  = "linear",
    ref    = 0)
}
## ------------------------------------------------------------
## Linear result using estimate +/- 1.96 SE
## ------------------------------------------------------------
forest_df_linear_se <- function(
    df,
    est_col = "estimate",
    se_col = "std") {
  stopifnot(
    all(
      c(
        "marker",
        "order",
        est_col,
        se_col
      ) %in% names(df)
    )
  )
  est <- as.numeric(df[[est_col]])
  se  <- as.numeric(df[[se_col]])
  tibble(
    marker = df$marker,
    order  = as.numeric(df$order),
    x      = est,
    x_low  = est - 1.96 * se,
    x_high = est + 1.96 * se,
    scale  = "linear",
    ref    = 0
  )
}
## ------------------------------------------------------------
## Decimal ticks for log panels
## ------------------------------------------------------------
log_decimal_breaks <- function(upper) {
  base <- c(
    0.5,0.6,0.7,0.8,0.9,1.0)
  if (upper <= 1.0) {
    return(base)
  }
  up <- ceiling(upper * 10) / 10
  c(
    base,
    seq(1.1, up, by = 0.1)
  )
}
## ============================================================
## 4. Forest plot function
## ===========================================================
plot_forest <- function(
    fdf,
    title = NULL,
    add_ylabel = FALSE,
    force_log_breaks = NULL,
    ylimits = NULL,
    hide_y = FALSE,
    label_colors = NULL,
    colorize_y = TRUE,
    y_text_size = 9.5) {
  if (
    is.null(fdf) ||
    nrow(fdf) == 0
  ) {
    stop("No rows are available for this forest plot.")
  }
  fdf <- fdf |>
    dplyr::arrange(order)
  fdf$marker <- factor(
    fdf$marker,
    levels = unique(fdf$marker)
  )
  ## ----------------------------------------------------------
  ## Colored y-axis labels
  ## ----------------------------------------------------------
  lab_fun <- function(labs) {
    labs <- as.character(labs)
    ## Bold only Sxx
    labs_bold <- gsub(
      "_(S\\d{2})$",
      "_<b>\\1</b>",
      labs,
      perl = TRUE
    )
    if (
      !isTRUE(colorize_y) ||
      is.null(label_colors)
    ) {
      return(labs_bold)
    }
    cols <- unname(
      label_colors[labs]
    )
    cols[is.na(cols)] <- "black"
    paste0(
      "<span style='color:",
      cols,
      "'>",
      labs_bold,
      "</span>"
    )
  }
  ## ----------------------------------------------------------
  ## Base plot
  ## ----------------------------------------------------------
  p <- ggplot(
    fdf,
    aes(
      y = marker,
      x = x,
      xmin = x_low,
      xmax = x_high
    )
  )
  ## ----------------------------------------------------------
  ## CI + point
  ## ----------------------------------------------------------
  if (is.null(label_colors)) {
    p <- p +
      geom_errorbarh(
        height = 0,
        linewidth = 0.6,
        color = "black",
        show.legend = FALSE
      ) +
      geom_point(
        shape = 16,
        size = 1.8,
        color = "black",
        show.legend = FALSE
      )
  } else {
    p <- p +
      geom_errorbarh(
        aes(color = marker),
        height = 0,
        linewidth = 0.6,
        show.legend = FALSE
      ) +
      geom_point(
        aes(color = marker),
        shape = 16,
        size = 1.8,
        show.legend = FALSE
      ) +
      scale_color_manual(
        values = label_colors,
        guide = "none"
      )
  }
  ## ----------------------------------------------------------
  ## Reference line + theme
  ## ----------------------------------------------------------
  p <- p +
    geom_vline(
      xintercept = unique(fdf$ref)[1],
      linetype = "dashed",
      linewidth = 0.5,
      color = "black"
    ) +
    labs(
      title = title,
      y = if (add_ylabel) "Marker" else NULL,
      x = NULL
    ) +
    theme_classic(
      base_size = 11
    ) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        color = "black"
      ),
      axis.text = element_text(
        color = "black"
      ),
      axis.title.y = element_text(
        color = "black"
      ),
      axis.title.x = element_text(
        color = "black"
      ),
      panel.grid = element_blank(),
      plot.margin = margin(5, 5, 5, 5
      ),
      axis.text.y = if (hide_y) {
        element_blank()
      } else {
        ggtext::element_markdown(size = y_text_size,lineheight = 1
        )
      }
    ) +
    scale_y_discrete(
      limits = if (is.null(ylimits)) {
        rev(levels(fdf$marker))
      } else {
        ylimits},labels = lab_fun)
  ## ----------------------------------------------------------
  ## X-axis
  ## ----------------------------------------------------------
  if (unique(fdf$scale) == "log") {
    max_hi <- max(fdf$x_high,na.rm = TRUE)
    brks <- if (
      is.null(force_log_breaks)
    ) {
      log_decimal_breaks(max_hi)
    } else {
      force_log_breaks
    }
    p <- p + scale_x_log10(breaks = brks,
                           labels = scales::number_format(
                             accuracy = 0.1
                           )
    )
  } else {
    lo <- min(fdf$x_low,na.rm = TRUE)
    hi <- max(fdf$x_high,na.rm = TRUE)
    rng <- hi - lo
    pad <- if (is.finite(rng) &&
               rng > 0 ) {
      0.05 * rng
    } else { 0.05
    }
    p <- p +
      coord_cartesian(xlim = c(lo - pad,hi + pad))
  }
  p
}
## ============================================================
## 5. Prepare one ecotype
## ============================================================
prepare_ecotype_data <- function(
    ecotype,rec_all,race_all,iaa_all,
    marker2celltype,celltype_colors) {
  ## ----------------------------------------------------------
  ## Subset CE9 or CE10
  ## ----------------------------------------------------------
  rec <- rec_all |>
    dplyr::filter(note == ecotype)
  
  race <- race_all |>
    dplyr::filter(note == ecotype)
  iaa <- iaa_all |>
    dplyr::filter(note == ecotype)
  
  if (nrow(rec) == 0) {
    stop(
      paste0("No recurrence data found for ",
             ecotype
      )
    )
  }
  
  if (nrow(race) == 0) {
    stop(
      paste0("No race data found for ",
             ecotype) )}
  
  if (nrow(iaa) == 0) {
    stop(
      paste0("No IAA data found for ",
             ecotype  ) )}
  
  ## ----------------------------------------------------------
  ## Find dataset column
  ## ----------------------------------------------------------
  data_col <- dplyr::case_when(
    "data" %in% names(rec) ~ "data",
    "data_set" %in% names(rec) ~ "data_set",
    TRUE ~ NA_character_)
  
  if (is.na(data_col)) {
    rec <- rec |>dplyr::mutate(data = "INSPIRE")
    data_col <- "data"}
  
  ## ----------------------------------------------------------
  ## INSPIRE
  ## ----------------------------------------------------------
  A_df <- rec |>
    dplyr::filter(
      stringr::str_detect(
        .data[[data_col]],
        stringr::regex(
          "INSPIRE",
          ignore_case = TRUE
        )
      )
    )
  
  ## ----------------------------------------------------------
  ## CLBCS
  ## ----------------------------------------------------------
  B_df <- rec |>
    dplyr::filter(
      stringr::str_detect(
        .data[[data_col]],
        stringr::regex(
          "CLBCS", ignore_case = TRUE ) ))
  
  if (nrow(A_df) == 0) {
    stop(paste0("No INSPIRE data found for ",
                ecotype ) )}
  
  if (nrow(B_df) == 0) {
    stop(paste0("No CLBCS data found for ",
                ecotype ))}
  ## ----------------------------------------------------------
  ## Establish marker order using INSPIRE
  ## ----------------------------------------------------------
  if (!"order" %in% names(A_df)) {
    A_df <- A_df |>
      dplyr::mutate(
        order = dplyr::row_number())
  } else {
    A_df <- A_df |>
      dplyr::mutate(
        order = as.numeric(order)  )}
  
  ## use explicit dplyr::select() to avoid namespace conflict
  order_map <- A_df |>
    dplyr::select(marker, order) |>dplyr::distinct(marker,
                                                   .keep_all = TRUE)
  
  ## ----------------------------------------------------------
  ## Align order
  ## ----------------------------------------------------------
  align_order <- function(df) {
    if (!"order" %in% names(df)) {
      df$order <- NA_real_}
    
    df |>dplyr::mutate( order = as.numeric(order)
    ) |>dplyr::left_join(order_map,by = "marker",suffix = c( "",".inspire"
    ) ) |>
      dplyr::mutate(
        order = dplyr::coalesce(
          .data$order.inspire,
          .data$order,
          as.numeric(
            dplyr::row_number()
          ) )) |>
      dplyr::select(
        -dplyr::any_of("order.inspire"))}
  
  A_df <- align_order(A_df)
  B_df <- align_order(B_df)
  race <- align_order(race)
  iaa  <- align_order(iaa)
  
  ## ----------------------------------------------------------
  ## Forest data
  ## ----------------------------------------------------------
  fA <- forest_df_logistic(
    A_df,
    beta_col = "estimate",
    se_col = "std",
    p_col = "p")
  
  fB <- forest_df_logistic(
    B_df,
    beta_col = "estimate",
    se_col = "std",
    p_col = "p")
  ## ----------------------------------------------------------
  ## Race
  ## ----------------------------------------------------------
  race_required <- c("estimate.wilcox.2race",
                     "hl_low", "hl_high")
  
  if (
    !all(
      race_required %in% names(race)
    )) {
    stop(
      paste0("Race file must contain: ",
             paste(race_required,collapse = ", "
             ) ))}
  
  fC <- forest_df_linear_ci(
    race,est_col = "estimate.wilcox.2race",
    lo_col = "hl_low",
    hi_col = "hl_high")
  ## ----------------------------------------------------------
  ## IAA
  ## ----------------------------------------------------------
  iaa_required <- c("estimate","std")
  if (
    !all(
      iaa_required %in% names(iaa)
    )
  ) {
    stop(
      paste0("IAA file must contain: ",
             paste(iaa_required,
                   collapse = ", ")) )}
  
  fD <- forest_df_linear_se(iaa,
                            est_col = "estimate",
                            se_col = "std")
  
  ## ----------------------------------------------------------
  ## Shared y order within ecotype
  ## ----------------------------------------------------------
  y_order <- A_df |>
    dplyr::arrange(order) |>
    dplyr::pull(marker) |>unique()
  
  ylims <- rev(y_order)
  ## ----------------------------------------------------------
  ## Marker colors
  ## ----------------------------------------------------------
  label_colors <- setNames(
    rep("black",length(y_order)),y_order)
  markers_to_color <- intersect(names(marker2celltype),names(label_colors))
  label_colors[markers_to_color] <- unname(celltype_colors[marker2celltype[markers_to_color ]])
  ## ----------------------------------------------------------
  ## Return
  ## ----------------------------------------------------------
  list(fA = fA,fB = fB,fC = fC,fD = fD,ylims = ylims,
       label_colors = label_colors )}

## ============================================================
## 6. Build one four-panel row
## ============================================================
build_ecotype_row <- function(
    prepared_data,panel_labels,
    y_text_size = 9) {
  fA <- prepared_data$fA
  fB <- prepared_data$fB
  fC <- prepared_data$fC
  fD <- prepared_data$fD
  ylims <- prepared_data$ylims
  label_colors <-prepared_data$label_colors
  
  ## ----------------------------------------------------------
  ## Shared OR limits for INSPIRE / CLBCS
  ## ----------------------------------------------------------
  lims_AB <- range(
    c(fA$x_low,fA$x_high,fB$x_low,
      fB$x_high),na.rm = TRUE)
  lims_AB[1] <- max(0.5,floor(lims_AB[1] * 10 ) / 10)
  lims_AB[2] <- max(1.0,ceiling(lims_AB[2] * 10) / 10)
  ticks_AB <- seq(0.5,lims_AB[2],by = 0.1)
  ticks_AB_sparse <- ticks_AB[seq( 1,length(ticks_AB),by = 2)]
  
  ## ==========================================================
  ## Panel 1
  ## ==========================================================
  p1 <- plot_forest(
    fA,title = NULL,
    force_log_breaks =
      ticks_AB_sparse,
    ylimits = ylims,
    hide_y = FALSE,
    label_colors =label_colors,
    colorize_y = TRUE,
    y_text_size =y_text_size) +
    coord_cartesian(xlim = lims_AB) +
    xlab("Odds ratio / 1 SD") +
    theme(plot.title =element_blank(),
          plot.margin =margin(2, 8, 2, 2),
          axis.title.x =element_text(size = 8.5 ))
  ## ==========================================================
  ## Panel 2
  ## ==========================================================
  p2 <- plot_forest(fB,title = NULL,
                    force_log_breaks =ticks_AB_sparse,
                    ylimits = ylims,hide_y = TRUE,label_colors =label_colors,colorize_y = TRUE
  ) +coord_cartesian( xlim = lims_AB) +
    xlab("Odds ratio / 1 SD") +
    theme(plot.title =element_blank(),
          plot.margin =margin(2, 8, 2, 2),
          axis.title.x =element_text(size = 8.5 ),
          axis.text.y =element_blank(),
          axis.title.y = element_blank())
  
  ## ==========================================================
  ## Panel 3
  ## ==========================================================
  p3 <- plot_forest(fC,title = NULL,ylimits = ylims,
                    hide_y = TRUE,label_colors =label_colors,colorize_y = TRUE) +
    xlab("HL shift (SD)") +theme(plot.title =element_blank(),
                                 plot.margin =margin(2, 8, 2, 2),
                                 axis.title.x =element_text(size = 8.5),
                                 axis.text.y = element_blank(),
                                 axis.title.y =element_blank())
  
  ## ==========================================================
  ## Panel 4
  ## ==========================================================
  p4 <- plot_forest(fD,title = NULL,ylimits = ylims,hide_y = TRUE,
                    label_colors =label_colors,
                    colorize_y = TRUE) +xlab("Beta (SD units)") +theme( plot.title =element_blank(),
                                                                        plot.margin =margin(2, 8, 2, 2),
                                                                        axis.title.x =element_text(size = 8.5),
                                                                        axis.text.y =element_blank(),
                                                                        axis.title.y = element_blank())
  
  ## ==========================================================
  ## Combine four panels
  ## label_x and label_y control position of A-H
  ## ==========================================================
  plot_grid(p1,p2,p3,p4,nrow = 1,
            rel_widths = c(1.2,0.6,0.6,0.6),
            labels = panel_labels,
            label_size = 12,
            label_fontface = "bold",
            ## Move labels slightly right
            label_x = -0.01,
            ## Move labels DOWN from the header
            label_y = 1.045)}

## ============================================================
## 7. Read data,recurr2,race2,iaa2
## ============================================================
rec_all <- recurr2|>clean_names()
race_all <- race2|>clean_names()
iaa_all <- iaa2|>clean_names()

## Ensure note is character
rec_all <- rec_all |>dplyr::mutate(note = as.character(note))

race_all <- race_all |>dplyr::mutate(note = as.character(note))
iaa_all <- iaa_all |>dplyr::mutate(note = as.character(note))
## ============================================================
## 8. Common colors
## ============================================================
col8 <- c("magenta","#004949","#db6d00","#006ddb","#ff6db6","purple3", "brown4", "forestgreen")
## ============================================================
## 9. CE9 colors
## ============================================================
celltype_colors_ce9 <- c(
  Macrophages_S03 =col8[1],
  CD4.T.cells_S01 =col8[3],
  CD8.T.cells_S03 =col8[2],
  B.cells_S05 =col8[4],
  NK.cells_S01 =col8[5],
  Dendritic.cells_S03 =col8[6],
  
  Epithelial.cells_S04 =col8[7],
  Plasma.cells_S02 = col8[8])

marker2celltype_ce9 <- c(
  ## Macrophages
  "Macrophages_S03" ="Macrophages_S03",
  "SLAMF7" = "Macrophages_S03",
  "IL21R" ="Macrophages_S03",
  ## CD4
  "CD4.T.cells_S01" ="CD4.T.cells_S01",
  "CXCR6" ="CD4.T.cells_S01",
  
  ## CD8
  "CD8.T.cells_S03" = "CD8.T.cells_S03",
  "CD274" = "CD8.T.cells_S03",
  "IFNG" ="CD8.T.cells_S03",
  
  ## B cells
  "B.cells_S05" ="B.cells_S05",
  "LTB" ="B.cells_S05",
  "ARHGAP9" = "B.cells_S05",
  
  ## NK
  "NK.cells_S01" ="NK.cells_S01",
  "CD247" ="NK.cells_S01",
  ## Dendritic
  "Dendritic.cells_S03" ="Dendritic.cells_S03",
  "PDCD1LG2" ="Dendritic.cells_S03",
  "NCF4" ="Dendritic.cells_S03",
  "CCL5" = "Dendritic.cells_S03",
  
  ## Epithelial
  "Epithelial.cells_S04" ="Epithelial.cells_S04",
  "AIM2" ="Epithelial.cells_S04",
  "CD38" ="Epithelial.cells_S04",
  
  ## Plasma
  "Plasma.cells_S02" =
    "Plasma.cells_S02",
  "PIK3CG" = "Plasma.cells_S02",
  "IL10RA" = "Plasma.cells_S02")

## ============================================================
## 10. Prepare CE9
## ============================================================
ce9_data <- prepare_ecotype_data(
  ecotype = "CE9",
  rec_all = rec_all,
  race_all = race_all,
  iaa_all = iaa_all,
  marker2celltype =marker2celltype_ce9,
  celltype_colors =celltype_colors_ce9)

## ============================================================
## 11. CE10 colors
## ============================================================
celltype_colors_ce10 <- c(
  Macrophages_S01 =col8[1],
  CD8.T.cells_S01 =col8[2],
  CD4.T.cells_S02 =col8[3],
  B.cells_S01 =col8[4],
  Dendritic.cells_S01 =col8[6],
  Plasma.cells_S01 =col8[8],
  Mast.cells_S04 =col8[7])

marker2celltype_ce10 <- c(
  ## Macrophages
  "Macrophages_S01" ="Macrophages_S01",
  "TBX21" ="Macrophages_S01",
  
  ## CD8
  "CD8.T.cells_S01" ="CD8.T.cells_S01",
  "UBASH3A" = "CD8.T.cells_S01",
  "SLAMF1" = "CD8.T.cells_S01",
  "SLAMF6" ="CD8.T.cells_S01",
  
  ## CD4
  "CD4.T.cells_S02" ="CD4.T.cells_S02",
  "CD5" ="CD4.T.cells_S02",
  "TESPA1" ="CD4.T.cells_S02",
  
  ## B cells
  "B.cells_S01" = "B.cells_S01",
  "MS4A1" ="B.cells_S01",
  "TBC1D10C" ="B.cells_S01",
  "NLRC3" = "B.cells_S01",
  
  ## Dendritic
  "Dendritic.cells_S01" ="Dendritic.cells_S01",
  "SIT1" ="Dendritic.cells_S01",
  "MAP4K1" = "Dendritic.cells_S01",
  
  ## Plasma
  "Plasma.cells_S01" =
    "Plasma.cells_S01",
  "CD27" = "Plasma.cells_S01",
  "KCNA3" = "Plasma.cells_S01",
  
  ## Mast
  "Mast.cells_S04" =
    "Mast.cells_S04",
  "GRAP2" = "Mast.cells_S04")

## ============================================================
## 12. Prepare CE10
## ============================================================
ce10_data <- prepare_ecotype_data(
  ecotype = "CE10",
  rec_all = rec_all,
  race_all = race_all,
  iaa_all = iaa_all,
  marker2celltype = marker2celltype_ce10,
  celltype_colors = celltype_colors_ce10)

## ============================================================
## 13. Create CE9 row A-D
## ============================================================
ce9_row <- build_ecotype_row(
  prepared_data = ce9_data,
  panel_labels = c("A","B","C","D" ),y_text_size = 9)

## ============================================================
## 14. Create CE10 row E-H
## ============================================================
ce10_row <- build_ecotype_row(
  prepared_data = ce10_data,
  panel_labels = c("E","F","G","H"),y_text_size = 9)
## ============================================================
## 15. SHARED HEADERS
## ============================================================
header_A <- ggdraw() +
  draw_label("Regression of BCR on a marker\n(INSPIRE)",
             x = 0.5,
             ## 0.88 leaves more room inside header box
             y = 0.7,hjust = 0.5,vjust = 1,lineheight = 1.08,size = 9)

header_B <- ggdraw() +draw_label("Regression of BCR on a marker\n(CLBCS)",
                                 x = 0.5,y = 0.7,
                                 hjust = 0.5,vjust = 1,lineheight = 1.08,size = 9)
header_C <- ggdraw() +
  draw_label( "Wilcoxon test\n(H/L - NHW)",
              x = 0.5,y = 0.7,
              hjust = 0.5,vjust = 1,lineheight = 1.08, size = 9)
header_D <- ggdraw() +
  draw_label("Regression of a marker\non IAA",
             x = 0.5,y = 0.7,hjust = 0.5,
             vjust = 1,lineheight = 1.08,size = 9)

## ============================================================
## 16. Combine shared headers
## Same relative widths as the plot rows.
## ============================================================
shared_header <- plot_grid(
  header_A,header_B,header_C,header_D,
  nrow = 1,rel_widths = c(1.2,0.6,0.6,0.6))

## ============================================================
final_fig_combined <- plot_grid(shared_header,
                                ce9_row,ce10_row,ncol = 1,rel_heights = c(0.15,1,1))
## ============================================================
## 18. Display figure
## ============================================================
# print(final_fig_combined)

## ============================================================
## 19. Save high-resolution PNG
## ============================================================
png(filename = "Combined_CE9_CE10_panels_A_to_H_final1203.png",
    width = 7.2 * 600,
    height = 8.0 * 600,
    res = 600,pointsize = 8)
print(final_fig_combined)
dev.off()

# ============================================================
# 13. NEW FOUR-PANEL FOREST PLOT
#
# Panel A: CE9 recurrence association
#          INSPIRE, CLBCS, Meta-analysis
#
# Panel B: CE10 recurrence association
#          INSPIRE, CLBCS, Meta-analysis
#
# Panel C: Original panel D
#          CE9 and associated markers versus IAA
#
# Panel D: Original panel H
#          CE10 and associated markers versus IAA
#
# ============================================================

library(ggplot2)
library(dplyr)
library(cowplot)
library(scales)
library(ggtext)


# ============================================================
# 14. Prepare recurrence data for panels A and B
# ============================================================

# Use fixed-effect meta-analysis results
meta.FE.results <- meta.results %>%
  dplyr::filter(Model == "Fixed-effect")


# Function to combine INSPIRE, CLBCS, and meta-analysis
prepare_meta_forest <- function(marker_name) {
  
  # Cohort-specific results
  cohort_data <- recur2s %>%
    dplyr::filter(id == marker_name) %>%
    dplyr::mutate(
      marker = dplyr::case_when(
        data == "INSPIRE" ~ "INSPIRE data",
        data == "CLBCS"  ~ "CLBCS data"
      ),
      order = dplyr::case_when(
        data == "INSPIRE" ~ 1,
        data == "CLBCS"  ~ 2
      ),
      beta = as.numeric(estimate),
      SE = as.numeric(std)
    ) %>%
    dplyr::transmute(
      marker,
      order,
      x = exp(beta),
      x_low = exp(beta - 1.96 * SE),
      x_high = exp(beta + 1.96 * SE),
      scale = "log",
      ref = 1
    )
  
  # Meta-analysis result
  meta_data <- meta.FE.results %>%
    dplyr::filter(Marker == marker_name) %>%
    dplyr::transmute(
      marker = "Meta-analysis",
      order = 3,
      x = OR,
      x_low = CI_lower,
      x_high = CI_upper,
      scale = "log",
      ref = 1
    )
  
  # Combine
  result <- dplyr::bind_rows(
    cohort_data,
    meta_data
  ) %>%
    dplyr::arrange(order)
  
  if (nrow(result) != 3 ||
      anyNA(result[, c("x", "x_low", "x_high")])) {
    stop(
      paste("Check the three recurrence results for",
            marker_name)
    )
  }
  
  return(result)
}


# ============================================================
# 15. Prepare CE9 and CE10 recurrence forest data
# ============================================================

forest_CE9 <- prepare_meta_forest("CE9")

forest_CE10 <- prepare_meta_forest("CE10")

print(forest_CE9)
print(forest_CE10)


# ============================================================
# 16. Common x-axis for panels A and B
# ============================================================

# Use the same odds-ratio scale in both panels

all_lower <- c(
  forest_CE9$x_low,
  forest_CE10$x_low
)

all_upper <- c(
  forest_CE9$x_high,
  forest_CE10$x_high
)

x_min <- floor(min(all_lower) * 10) / 10
x_max <- ceiling(max(all_upper) * 10) / 10

# Include the null reference OR = 1
x_min <- min(x_min, 1)
x_max <- max(x_max, 1)

x_limits_AB <- c(x_min, x_max)

# Sparse tick marks for readability
ticks_AB <- seq(
  floor(x_min * 10) / 10,
  ceiling(x_max * 10) / 10,
  by = 0.2
)

# Ensure OR = 1 is labeled
ticks_AB <- sort(unique(c(ticks_AB, 1)))


# ============================================================
# 17. Panel A: CE9 recurrence forest plot
# ============================================================

# Three rows:
# INSPIRE
# CLBCS
# Meta-analysis

ylims_meta <- c(
  "Meta-analysis",
  "CLBCS data",
  "INSPIRE data"
)

pA <- plot_forest(
  forest_CE9,
  title = NULL,
  force_log_breaks = ticks_AB,
  ylimits = ylims_meta,
  hide_y = FALSE,
  label_colors = NULL,
  colorize_y = FALSE,
  y_text_size = 12
) +
  coord_cartesian(
    xlim = x_limits_AB
  ) +
  xlab("Odds ratio / 1 SD") +
  theme(
    plot.title = element_blank(),
    plot.margin = margin(5, 10, 5, 5),
    axis.title.x = element_text(size = 12),
    axis.text.x = element_text(size = 11),
    axis.text.y = ggtext::element_markdown(
      size = 12,
      color = "black"
    )
  )


# ============================================================
# 18. Panel B: CE10 recurrence forest plot
# ============================================================

pB <- plot_forest(
  forest_CE10,
  title = NULL,
  force_log_breaks = ticks_AB,
  ylimits = ylims_meta,
  hide_y = TRUE,
  label_colors = NULL,
  colorize_y = FALSE,
  y_text_size = 12
) +
  coord_cartesian(
    xlim = x_limits_AB
  ) +
  xlab("Odds ratio / 1 SD") +
  theme(
    plot.title = element_blank(),
    plot.margin = margin(5, 10, 5, 5),
    axis.title.x = element_text(size = 12),
    axis.text.x = element_text(size = 11),
    axis.text.y = element_blank(),
    axis.title.y = element_blank()
  )


# ============================================================
# 19. Panel C: Original panel D
#     CE9 and associated markers versus IAA
# ============================================================

# ce9_data$fD contains original panel D data
# ce9_data$ylims preserves the original marker order
# ce9_data$label_colors preserves original colors

pC <- plot_forest(
  ce9_data$fD,
  title = NULL,
  ylimits = ce9_data$ylims,
  hide_y = FALSE,
  label_colors = ce9_data$label_colors,
  colorize_y = TRUE,
  y_text_size = 12
) +
  xlab("Beta (SD units)") +
  theme(
    plot.title = element_blank(),
    plot.margin = margin(5, 10, 5, 5),
    axis.title.x = element_text(size = 12),
    axis.text.x = element_text(size = 11),
    axis.text.y = ggtext::element_markdown(
      size = 12,
      lineheight = 1
    )
  )


# ============================================================
# 20. Panel D: Original panel H
#     CE10 and associated markers versus IAA
# ============================================================

# ce10_data$fD contains original panel H data

pD <- plot_forest(
  ce10_data$fD,
  title = NULL,
  ylimits = ce10_data$ylims,
  hide_y = FALSE,
  label_colors = ce10_data$label_colors,
  colorize_y = TRUE,
  y_text_size = 12
) +
  xlab("Beta (SD units)") +
  theme(
    plot.title = element_blank(),
    plot.margin = margin(5, 10, 5, 5),
    axis.title.x = element_text(size = 12),
    axis.text.x = element_text(size = 11),
    axis.text.y = ggtext::element_markdown(
      size = 12,
      lineheight = 1
    )
  )


# ============================================================
# 21. Create upper headers
# ============================================================

header_A <- ggdraw() +
  draw_label(
    "Regression of breast cancer recurrence on CE9",
    x = 0.5,
    y = 0.5,
    hjust = 0.5,
    vjust = 0.5,
    size = 12
  )

header_B <- ggdraw() +
  draw_label(
    "Regression of breast cancer recurrence on CE10",
    x = 0.5,
    y = 0.5,
    hjust = 0.5,
    vjust = 0.5,
    size = 12
  )


# ============================================================
# 22. Combine upper headers
# ============================================================

upper_header <- plot_grid(
  header_A,
  header_B,
  nrow = 1,
  rel_widths = c(1, 1)
)


# ============================================================
# 23. Combine panels A and B
# ============================================================

upper_panels <- plot_grid(
  pA,
  pB,
  nrow = 1,
  rel_widths = c(1, 1),
  labels = c("A", "B"),
  label_size = 17,
  label_fontface = "bold",
  label_x = 0.01,
  label_y = 1.06
)


# ============================================================
# 24. Shared lower header
# ============================================================

lower_header <- ggdraw() +
  draw_label(
    "Regression of a marker on Indigenous-American ancestry",
    x = 0.5,
    y = 0.5,
    hjust = 0.5,
    vjust = 0.5,
    size = 12
  )


# ============================================================
# 25. Combine panels C and D
# ============================================================

lower_panels <- plot_grid(
  pC,
  pD,
  nrow = 1,
  rel_widths = c(1, 1),
  labels = c("C", "D"),
  label_size = 17,
  label_fontface = "bold",
  label_x = 0.01,
  label_y = 1.025
)


# ============================================================
# 26. Assemble final four-panel figure
# ============================================================

# Upper panels contain 3 rows
# Lower panels contain approximately 25 rows
#
# Therefore, lower panels receive more vertical space.

final_fig_combined <- plot_grid(
  upper_header,
  upper_panels,
  lower_header,
  lower_panels,
  ncol = 1,
  rel_heights = c(
    0.07,
    0.23,
    0.07,
    0.63
  )
)


# ============================================================
# 27. Display final figure
# ============================================================

print(final_fig_combined)


# ============================================================
# 28. Save high-resolution PNG
# ============================================================

png(
  filename = "Combined_CE9_CE10_panels_A_to_D8.png",
  width = 8.5 * 600,
  height = 9.0 * 600,
  res = 600,
  pointsize = 8,
  bg = "white"
)

print(final_fig_combined)

dev.off()


# ============================================================
# 29. Save PDF
# ============================================================

ggsave(
  filename = "Combined_CE9_CE10_panels_A_to_D.pdf",
  plot = final_fig_combined,
  width = 8.5,
  height = 8.0,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

# ============================================================
# NEW FOREST PLOTS
#
# A: CE9  INSPIRE H/L vs NHW
# B: CE9  TCGA H/L vs NHW
# C: CE10 INSPIRE H/L vs NHW
# D: CE10 TCGA H/L vs NHW
# ============================================================

library(dplyr)
library(ggplot2)
library(cowplot)
library(ggtext)
library(scales)


# ============================================================
# 1. Prepare input data
# ============================================================

race_input <- race2tcga.inspire %>%
  dplyr::mutate(
    data = as.character(data),
    note = as.character(note),
    marker = as.character(Marker),
    order = as.numeric(order),
    
    estimate.wilcox.2race =
      as.numeric(estimate.Wilcox.2race),
    
    hl_low = as.numeric(hl_low),
    hl_high = as.numeric(hl_high)
  )


# ============================================================
# 2. Prepare forest data for one ecotype and dataset
# ============================================================

prepare_race_forest <- function(ecotype, dataset) {
  
  dat <- race_input %>%
    dplyr::filter(
      note == ecotype,
      data == dataset
    ) %>%
    dplyr::arrange(order)
  
  if (nrow(dat) == 0) {
    stop(
      paste("No data found for", ecotype, dataset)
    )
  }
  
  # Convert HL estimates and CI to forest data
  forest <- forest_df_linear_ci(
    dat,
    est_col = "estimate.wilcox.2race",
    lo_col = "hl_low",
    hi_col = "hl_high"
  )
  
  return(forest)
}


# ============================================================
# 3. Prepare all four panels
# ============================================================

# CE9
fA <- prepare_race_forest("CE9", "INSPIRE")
fB <- prepare_race_forest("CE9", "TCGA")

# CE10
fC <- prepare_race_forest("CE10", "INSPIRE")
fD <- prepare_race_forest("CE10", "TCGA")


# ============================================================
# 4. Establish common x-axis limits
# ============================================================

# Use identical x-axis limits across all four panels

all_lower <- c(
  fA$x_low,
  fB$x_low,
  fC$x_low,
  fD$x_low
)

all_upper <- c(
  fA$x_high,
  fB$x_high,
  fC$x_high,
  fD$x_high
)

x_min <- min(0, all_lower, na.rm = TRUE)
x_max <- max(0, all_upper, na.rm = TRUE)

# Add small margins
x_range <- x_max - x_min

x_limits <- c(
  x_min - 0.05 * x_range,
  x_max + 0.05 * x_range
)


# ============================================================
# 5. Plotting function
# ============================================================

plot_race_panel <- function(
    forest_data,
    ylimits,
    label_colors,
    show_y = TRUE
) {
  
  p <- plot_forest(
    forest_data,
    title = NULL,
    ylimits = ylimits,
    hide_y = !show_y,
    label_colors = label_colors,
    colorize_y = TRUE,
    y_text_size = 12
  ) +
    
    coord_cartesian(
      xlim = x_limits
    ) +
    
    xlab("Hodges-Lehmann shift (SD units)") +
    
    theme(
      plot.title = element_blank(),
      
      axis.title.x = element_text(
        size = 12,
        color = "black"
      ),
      
      axis.text.x = element_text(
        size = 10,
        color = "black"
      ),
      
      axis.text.y = if (show_y) {
        ggtext::element_markdown(
          size = 12,
          lineheight = 1
        )
      } else {
        element_blank()
      },
      
      axis.title.y = element_blank(),
      
      plot.margin = margin(
        5, 8, 5, 5
      )
    )
  
  return(p)
}


# ============================================================
# 6. Panel A: CE9 INSPIRE
# ============================================================

pA <- plot_race_panel(
  fA,
  ylimits = ce9_data$ylims,
  label_colors = ce9_data$label_colors,
  show_y = TRUE
)


# ============================================================
# 7. Panel B: CE9 TCGA
# ============================================================

pB <- plot_race_panel(
  fB,
  ylimits = ce9_data$ylims,
  label_colors = ce9_data$label_colors,
  show_y = FALSE
)


# ============================================================
# 8. Panel C: CE10 INSPIRE
# ============================================================

pC <- plot_race_panel(
  fC,
  ylimits = ce10_data$ylims,
  label_colors = ce10_data$label_colors,
  show_y = TRUE
)


# ============================================================
# 9. Panel D: CE10 TCGA
# ============================================================

pD <- plot_race_panel(
  fD,
  ylimits = ce10_data$ylims,
  label_colors = ce10_data$label_colors,
  show_y = FALSE
)


# ============================================================
# 10. Combine CE9 panels A and B
# ============================================================

ce9_row <- cowplot::plot_grid(
  pA,
  pB,
  nrow = 1,
  rel_widths = c(1.3, 1),
  labels = c("A", "B"),
  label_size = 17,
  label_fontface = "bold",
  label_x = 0.01,
  label_y = 1.02
)


# ============================================================
# 11. Combine CE10 panels C and D
# ============================================================

ce10_row <- cowplot::plot_grid(
  pC,
  pD,
  nrow = 1,
  rel_widths = c(1.3, 1),
  labels = c("C", "D"),
  label_size = 17,
  label_fontface = "bold",
  label_x = 0.01,
  label_y = 1.02
)


# ============================================================
# 12. Create column headers
# ============================================================

header_INSPIRE <- ggdraw() +
  draw_label(
    "INSPIRE (Wilcoxon: H/L vs NHW)",
    x = 0.5,
    y = 0.5,
    size = 12
  )

header_TCGA <- ggdraw() +
  draw_label(
    "TCGA (Wilcoxon: H/L vs NHW)",
    x = 0.5,
    y = 0.5,
    size = 12
  )


shared_header <- plot_grid(
  header_INSPIRE,
  header_TCGA,
  nrow = 1,
  rel_widths = c(1.3, 1)
)


# ============================================================
# 13. Combine final figure
# ============================================================

final_race_forest <- plot_grid(
  shared_header,
  ce9_row,
  ce10_row,
  ncol = 1,
  rel_heights = c(
    0.07,
    1,
    1
  )
)


# ============================================================
# 14. Display figure
# ============================================================

print(final_race_forest)


# ============================================================
# 15. Save PNG
# ============================================================

ggsave(
  filename = "CE9_CE10_INSPIRE_TCGA_Wilcoxon2.png",
  plot = final_race_forest,
  width = 9,
  height = 12,
  units = "in",
  dpi = 600,
  bg = "white"
)


# ============================================================
# 16. Save PDF
# ============================================================

ggsave(
  filename = "CE9_CE10_INSPIRE_TCGA_Wilcoxon.pdf",
  plot = final_race_forest,
  width = 9,
  height = 12,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

##survival data for subset of CLBCS
# clbcs01242021 <-read.csv("TISSUE01262021.csv")%>%
#    mutate(across(where(is.character), ~na_if(trimws(.), "")))
#  clbcs01242021v <-clbcs01242021[,c(1:13)]
#  clbcs01242021v$LastContactDate <-mdy(clbcs01242021v$Last_Contact_Date)
#  clbcs01242021v$Last.checked.recurrence <-mdy(clbcs01242021v$Last_date_checked_for_cancer_recurrence)
#  clbcs01242021v$BREAST.CANCER.DATE <-mdy(clbcs01242021v$BREAST_CANCER1_DATE)
#  clbcs01242021v$BC1.recurrence.DATE <-mdy(clbcs01242021v$BREAST_CANCER1_Recurrence_Date)
#  clbcs01242021v$BREAST.SURGERY.DATE <-mdy(clbcs01242021v$BREAST_CANCER1_SURGERY_DATE)
#  sum(is.na(clbcs01242021v$Last.checked.recurrence))
#  
#  clbcs01242021v <- clbcs01242021v %>%
#    mutate(last.followup = if_else(is.na(BC1.recurrence.DATE),Last.checked.recurrence,BC1.recurrence.DATE))
#  clbcs01242021v$surgery_recur_check <- as.numeric(clbcs01242021v$last.followup - clbcs01242021v$BREAST.SURGERY.DATE)
#  clbcs01242021v <- subset(clbcs01242021v, surgery_recur_check > 0)
#  
#  clbcs01242021v2 <-subset(clbcs01242021v,!(TISSUE1 %in% c("45217","45247","45143")))
#  summary(clbcs01242021v2$surgery_recur_check)
#  # Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#  #  24     988    1890    2287    3144    9429 
# IQR(clbcs01242021v2$surgery_recur_check, na.rm = T)
# clbcs01242021v2$surgery_to_recurrence <-as.numeric(clbcs01242021v2$BC1.recurrence.DATE - clbcs01242021v2$BREAST.SURGERY.DATE)
# summary(clbcs01242021v2$surgery_to_recurrence);sum(!is.na(clbcs01242021v2$surgery_to_recurrence))
# hist(clbcs01242021v2$surgery_to_recurrence, main="Distribution of Recurrence time for CLBCS", 
#       xlab="Days",ylab="Probability Density",
#       border="blue", col="green",las=1, breaks=15,xlim=c(0,7200),
#       prob = TRUE,cex.axis=1, cex.lab=1.2)
# sum(clbcs01242021v2$surgery_to_recurrence>2000, na.rm = T)
# i1136.inspire.sn6.1 <-read.csv("i1136.inspire.sn6.1.csv")
# i1136.inspire.sn6.2 <-i1136.inspire.sn6.1[,1:500]%>%filter(dataset2=="CLBCS")
# i1136.inspire.sn6.2$batch <-sapply(1:nrow(i1136.inspire.sn6.2), function(i) strsplit(i1136.inspire.sn6.2$x.id.batch_original[i],split="\\.")[[1]][2])
# i1136.inspire.sn6.3 <-i1136.inspire.sn6.2%>%filter(batch !="SN5")
# i1136.inspire.sn6.3$id <- substr(i1136.inspire.sn6.3$x.id.batch_original,2,6)
# intersect(i1136.inspire.sn6.3$id,clbcs01242021v2$TISSUE1)
# i1136.inspire.sn6.4 <-merge(clbcs01242021v2, by.x="TISSUE1",i1136.inspire.sn6.3, by.y="id")
# str.dat6.4 <-structure_df(i1136.inspire.sn6.4)
# dat7 <-i1136.inspire.sn6.4[,c(1:80,351:361)]
# dat8 <-dat7[,-c(1,2,22,26:38)]
# str.dat8 <-structure_df(dat8)
# dat9 <-dat8 %>%filter(!BREAST_CANCER1___Recurrence.=="N/A - NEVER DISEASE FREE")
# dat9$recurrence01 <-ifelse(dat9$BREAST_CANCER1___Recurrence.=="YES",1,0)
# dat9$PAM50<-factor(dat9$PAM50,levels =  c("LumA","Normal","LumB","Her2","Basal"))
# dat10 <-dat9%>%filter(stage!='4')%>%droplevels()
# colnames(dat10)
# write.csv(dat10,"CLBCS224sample_PFS.csv", row.names = F )
dat10 <- read.csv("CLBCS224sample_PFS.csv")
dat11 <- dat10 %>%
  mutate(across(66:75, ~ {
    m <- mean(., na.rm = TRUE)
    s <- sd(., na.rm = TRUE)
    if (!is.finite(s) || s == 0) s <- 1
    (. - m) / s
  }))
summary(coxph(Surv(surgery_recur_check, recurrence01) ~ CE9 + dx_age + Native_American + factor(stage) + PAM50,
              data =  dat11))

# Call:
#   coxph(formula = Surv(surgery_recur_check, recurrence01) ~ CE9 + 
#           dx_age + Native_American + factor(stage) + PAM50, data = dat11)
# 
# n= 224, number of events= 42 
# 
#                   coef    exp(coef)  se(coef)     z  Pr(>|z|)   
# CE9             -3.54e-01  7.02e-01  2.07e-01 -1.71   0.0871 . 
# dx_age          -3.75e-02  9.63e-01  1.92e-02 -1.96   0.0505 . 
# Native_American  4.67e-01  1.59e+00  9.63e-01  0.48   0.6278   
# factor(stage)2  -1.34e-01  8.75e-01  3.81e-01 -0.35   0.7253   
# factor(stage)3   2.21e-01  1.25e+00  4.41e-01  0.50   0.6166   
# PAM50Normal     -1.66e+01  6.34e-08  3.94e+03  0.00   0.9966   
# PAM50LumB        9.94e-01  2.70e+00  3.99e-01  2.49   0.0127 * 
# PAM50Her2        9.17e-01  2.50e+00  6.09e-01  1.51   0.1322   
# PAM50Basal       1.51e+00  4.52e+00  5.06e-01  2.98   0.0029 **
#   ---
#   Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
# 
#                  exp(coef) exp(-coef)  lower .95  upper .95
# CE9              7.02e-01   1.43e+00     0.467      1.05
# dx_age           9.63e-01   1.04e+00     0.928      1.00
# Native_American  1.59e+00   6.27e-01     0.242     10.52
# factor(stage)2   8.75e-01   1.14e+00     0.415      1.84
# factor(stage)3   1.25e+00   8.02e-01     0.526      2.96
# PAM50Normal      6.34e-08   1.58e+07     0.000       Inf
# PAM50LumB        2.70e+00   3.70e-01     1.237      5.91
# PAM50Her2        2.50e+00   4.00e-01     0.758      8.25
# PAM50Basal       4.52e+00   2.21e-01     1.676     12.18


summary(coxph(Surv(surgery_recur_check, recurrence01) ~ CE10 + dx_age + Native_American + factor(stage) + PAM50,
              data =  dat11))
# Call:
#   coxph(formula = Surv(surgery_recur_check, recurrence01) ~ CE10 + 
#           dx_age + Native_American + factor(stage) + PAM50, data = dat11)
# 
# n= 224, number of events= 42 
# 
#                     coef   exp(coef)  se(coef)   z   Pr(>|z|)  
# CE10            -3.28e-01  7.20e-01  2.10e-01 -1.56    0.118  
# dx_age          -3.29e-02  9.68e-01  1.85e-02 -1.78    0.075 .
# Native_American  5.50e-01  1.73e+00  9.89e-01  0.56    0.578  
# factor(stage)2  -2.07e-01  8.13e-01  3.78e-01 -0.55    0.584  
# factor(stage)3   1.88e-01  1.21e+00  4.38e-01  0.43    0.668  
# PAM50Normal     -1.65e+01  6.79e-08  3.86e+03  0.00    0.997  
# PAM50LumB        8.19e-01  2.27e+00  3.98e-01  2.06    0.040 *
# PAM50Her2        8.21e-01  2.27e+00  6.02e-01  1.36    0.172  
# PAM50Basal       1.17e+00  3.21e+00  4.60e-01  2.54    0.011 *
#   ---
#   Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
# 
# exp(coef) exp(-coef) lower .95 upper .95
# CE10             7.20e-01   1.39e+00     0.477      1.09
# dx_age           9.68e-01   1.03e+00     0.933      1.00
# Native_American  1.73e+00   5.77e-01     0.250     12.03
# factor(stage)2   8.13e-01   1.23e+00     0.387      1.71
# factor(stage)3   1.21e+00   8.29e-01     0.511      2.85
# PAM50Normal      6.79e-08   1.47e+07     0.000       Inf
# PAM50LumB        2.27e+00   4.41e-01     1.040      4.95
# PAM50Her2        2.27e+00   4.40e-01     0.699      7.39
# PAM50Basal       3.21e+00   3.11e-01     1.305      7.91

