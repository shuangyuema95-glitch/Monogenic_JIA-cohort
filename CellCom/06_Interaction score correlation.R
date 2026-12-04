library(clusterProfiler); library(org.Hs.eg.db); library(openxlsx)
pbmc1<-readRDS("E:/Cohort PPT/JIA/code/pbmc1.RDS")

IFN_gene <- c("ADAR","B4GALT5","BMPR2","BTN3A1","BTN3A2","CASP1","CCL5","CD47","CEBPD",
              "CHST11","CITED2","DDX58","DUSP6","ERAP2","FOS","GADD45B","GALNT10","GBP1","GBP2",
              "HLA-A","HLA-C","HLA-DRA","HLA-E","ICAM1","IFI16","IFITM3","IL15","IRF1","IRF2",
              "ISG15","JAK2","JUN","JUNB","KLF4","KLF6","KLF7","LAP3","MAP3K5","MICAL2","MX1",
              "NEDD9","PFKFB3","PLAUR","PLSCR1","PMAIP1","PSMB8","PSME1","PSTPIP2","RBCK1",
              "SECTM1","SMURF2","SOD2","SP100","SP110","STAT1","STAT3","STK38L","TBC1D8","TGFBI",
              "TNFAIP2","TNFSF10","VCAN")
IL1_gene <- c("ADAM19","AHR","ALOX5AP","AMPD3","BHLHE40","BID","BIRC2","BMPR2","CD82",
              "CFLAR","CHST11","DDIT4","ELK3","FOS","HMOX1","ICAM1","IER3","IFNGR2","IRF1",
              "ITGA5","ITGAV","IVNS1ABP","KLF10","KLF7","LIMK2","LYN","MAP3K5","MICAL2","NAMPT",
              "NEDD9","NFKB1","NFKB2","NFKBIA","NFKBIZ","NINJ1","PALLD","PDLIM7","PFKFB3","PLAUR",
              "S100A8","S100A9","SAT1","SKIL","SLC25A37","SMAD3","SMAD7","SMURF2","STAT5A",
              "STK38L","SUSD6","TBC1D8","TGFBI","TGFBR1","TNFAIP2","TNFAIP3","TNFAIP8","TNIP1",
              "TNS1","ULK1","VDR","VEGFA","WTAP")
IFN_show <- c("DDX58","GBP1","JAK2","MX1","FOS","JUNB","KLF4",
              "ERAP2","GADD45B","KLF6","SMURF2")
IL1_show <- c("ALOX5AP","ICAM1","ITGAV","ITGA5","VEGFA","BHLHE40","HMOX1",
              "BIRC2","CD82","IER3","SMAD3","STAT5A","ULK1","VDR",
              "KLF10","SMAD7","SMURF2","DDIT4","ELK3","BMPR2")

cd14 <- subset(pbmc1, celltype == cell_use)
universe <- rownames(cd14[["RNA"]])

#####(1) running analysis
run_ora <- function(genes, universe, organism = "hsa", qcut = 0.2) {
  genes <- intersect(genes, universe)
  sy2eg <- bitr(universe, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  eg_df <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  eg <- eg_df$ENTREZID
  
  go <- enrichGO(eg, OrgDb = org.Hs.eg.db, ont = "BP",
                 universe = sy2eg$ENTREZID, qvalueCutoff = qcut, readable = TRUE)
  kk <- enrichKEGG(eg, organism = organism, universe = sy2eg$ENTREZID,
                   pvalueCutoff = qcut, qvalueCutoff = qcut)
  
  list(GO = as.data.frame(go), KEGG = as.data.frame(kk),
       mapped = eg_df$SYMBOL, unmapped = setdiff(genes, eg_df$SYMBOL))
}

ora_ifn <- run_ora(IFN_gene, universe)
ora_il1 <- run_ora(IL1_gene, universe)

out_dir <- "E:/Cohort PPT/JIA/code/CellCom"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

write.xlsx(list(GO = ora_ifn$GO, KEGG = ora_ifn$KEGG),
           file = file.path(out_dir, "ORA_IFN_show_CD14.xlsx"))
write.xlsx(list(GO = ora_il1$GO, KEGG = ora_il1$KEGG),
           file = file.path(out_dir, "ORA_IL1_show_CD14.xlsx"))


#####(2) bubble plot showing
library(openxlsx); library(ggplot2); library(dplyr)

ora <- read.xlsx("E:/Cohort PPT/JIA/code/CellCom/ORA result show.xlsx", sheet = 1)

ora$gr_num <- sapply(strsplit(as.character(ora$GeneRatio), "/"),
                     function(x) as.numeric(x[1]) / as.numeric(x[2]))
ora$neglog10_padj <- -log10(ora$p.adjust)

ora_dot <- function(df, group, pal = c("#007ABA", "#F7F7F7", "#BB0021"),
                    n_gradient = 101, point_alpha = 0.8, size_range = c(2, 6)) {
  d <- df[df$group == group, ]
  d <- d[order(d$gr_num, decreasing = TRUE), ]
  d$Description <- factor(d$Description, levels = rev(d$Description))
  
  grad <- colorRampPalette(pal)(n_gradient)
  
  ggplot(d, aes(x = gr_num, y = Description, size = Count, color = neglog10_padj)) +
    geom_point(alpha = point_alpha) +
    scale_size_continuous(range = size_range) +
    scale_color_gradientn(colors = grad, name = "-log10(p.adjust)") +
    theme_classic() + xlab("GeneRatio") + ylab(NULL) + ggtitle(group) +
    theme(plot.title = element_text(hjust = 0.5, size = 10),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
          panel.grid.major = element_line(linetype = "dashed", colour = "grey88"),
          panel.grid.minor = element_line(linetype = "dotted", colour = "grey90"),
          axis.line = element_line(colour = "black", linewidth = 0.4),
          axis.ticks = element_line(colour = "black", linewidth = 0.4),
          axis.text = element_text(colour = "black"),
          axis.text.x = element_text(colour = "black"),
          axis.text.y = element_text(colour = "black", size = 9),
          legend.position = "right")
}

p_i67  <- ora_dot(ora, "I67R")
p_e250 <- ora_dot(ora, "E250K")

p_i67/p_e250

#####(3) bar plot showing 
suppressPackageStartupMessages({library(openxlsx); library(ggplot2); library(dplyr)})

ora <- read.xlsx("E:/Cohort PPT/JIA/code/CellCom/ORA result show.xlsx", sheet = 1)

ora$gr_num <- sapply(strsplit(as.character(ora$GeneRatio), "/"),
                     function(x) as.numeric(x[1]) / as.numeric(x[2]))
ora$neglog10_padj <- -log10(ora$p.adjust)

ora_bar <- function(df, group, pal = c("#007ABA", "#F7F7F7", "#BB0021"),
                    n_gradient = 101, bar_width = 0.72, bar_alpha = 1,
                    bar_colour = NA, bar_linewidth = 0.3) {
  d <- df[df$group == group, ]
  d <- d[order(d$gr_num, decreasing = TRUE), ]
  d$Description <- factor(d$Description, levels = rev(d$Description))
  grad <- colorRampPalette(pal)(n_gradient)
  ggplot(d, aes(x = gr_num, y = Description, fill = neglog10_padj)) +
    geom_col(width = bar_width, alpha = bar_alpha,
             colour = bar_colour, linewidth = bar_linewidth) +
    scale_fill_gradientn(colors = grad, name = "-log10(p.adjust)") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    theme_classic() + xlab("GeneRatio") + ylab(NULL) + ggtitle(group) +
    theme(plot.title = element_text(hjust = 0.5, size = 10),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
          panel.grid.major.x = element_line(linetype = "dashed", colour = "grey88"),
          panel.grid.minor = element_blank(),
          axis.line = element_line(colour = "black", linewidth = 0.4),
          axis.ticks = element_line(colour = "black", linewidth = 0.4),
          axis.text = element_text(colour = "black"),
          axis.text.x = element_text(colour = "black"),
          axis.text.y = element_text(colour = "black", size = 9),
          legend.position = "right")
}

p_i67  <- ora_bar(ora, "I67R")
p_e250 <- ora_bar(ora, "E250K")

p_i67 / p_e250

