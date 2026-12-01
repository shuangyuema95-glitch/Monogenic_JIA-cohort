library(ggplot2)
library(openxlsx)
library(tidyverse)


clinidata<-read.xlsx("E:\\Cohort PPT\\JIA\\code\\Clinical data.xlsx")
grep("ystem",unique(clinidata$Number),value = T)
unique(as.character(as.matrix(clinidata[13:84,3:ncol(clinidata)])))#87-13+1=75

######1 system prop
sysdata<-clinidata[clinidata$Number%in%grep("ystem",unique(clinidata$Number),value = T),]
dim(sysdata)#72 35
colnames(sysdata)
exist<-data.frame()
alle<-data.frame()
pt_cols <- grep("^P\\d+$", colnames(sysdata), value = TRUE)
for(pt in pt_cols){
  allP<-sysdata[,c("Number",pt)]
  yes_sys<-unique(allP[allP[,2]=="yes",'Number'])
  eval_sys<-unique(allP[allP[,2]!="not available",'Number'])
  sys<-data.frame(value=unique(grep("ystem",unique(clinidata$Number),value = T)))
  sys$count<-ifelse(sys$value%in%yes_sys,1,0)
  sys1<-as.data.frame((t(sys)))
  colnames(sys1)<-sys1['value',]
  sys1<-sys1[-1,]
  exist<-rbind(exist,sys1)
  sys2<-data.frame(value=unique(grep("ystem",unique(clinidata$Number),value = T)))
  sys2$count<-ifelse(sys2$value%in%eval_sys,1,0)
  sys2<-as.data.frame((t(sys2)))
  colnames(sys2)<-sys2['value',]
  sys2<-sys2[-1,]
  alle<-rbind(alle,sys2)
}
exist1<-as.data.frame(apply(exist,2,as.numeric))
alle1<-as.data.frame(apply(alle,2,as.numeric))
rownames(exist1)<-pt_cols
rownames(alle1)<-pt_cols
pheno_prop <- data.frame(
  System = colnames(exist1),
  Positive_n = colSums(exist1),
  Evaluated_n = colSums(alle1),
  Percentage = round(colSums(exist1)/colSums(alle1)*100, 2)
)
pheno_prop

#####(1) check again for this analysis, Clinical system involvement (IBD list style)
library(readxl)
clinidata <- read.xlsx("E:/Cohort PPT/JIA/code/clinical data.xlsx")
pt_cols <- grep("^P\\d+$", colnames(clinidata), value = TRUE)
sys_list <- grep("ystem", unique(clinidata$Number), value = TRUE)
clin <- clinidata[clinidata$Number %in% sys_list, c("Number","Number_ID",pt_cols)]
clin$System <- NA
cur <- NA
for(k in 1:nrow(clin)){
  if(clin$Number[k] %in% sys_list) cur <- clin$Number[k]
  clin$System[k] <- cur
}
system_map <- list()
for(s in sys_list){
  system_map[[s]] <- clin$Number_ID[clin$System == s]
}
mat <- as.matrix(clin[, pt_cols])
rownames(mat) <- clin$Number_ID
T_pM <- as.data.frame(t(mat), stringsAsFactors = FALSE)
reSys <- list(); allSys <- list()
for(i in 1:nrow(T_pM)){
  allP <- unlist(T_pM[i, ])
  yesP <- names(allP[allP == "yes"])
  res <- unlist(lapply(system_map, function(x) length(intersect(x, yesP))))
  res[res != 0] <- 1
  reSys[[i]] <- res
  al <- sapply(system_map, function(phe_set){
    any(allP[phe_set] != "not available")
  })
  allSys[[i]] <- as.integer(al)
}
reSys <- do.call("rbind", reSys)
allSys <- do.call("rbind", allSys)
colnames(allSys) <- names(system_map)
pheno_prop <- data.frame(
  System = names(colSums(reSys)),
  Positive_n = colSums(reSys),
  Evaluated_n = colSums(allSys),
  Percentage = round(colSums(reSys)/colSums(allSys)*100, 2)
)
pheno_prop

#####(2) total prop bar
pheno_prop <- pheno_prop[order(-pheno_prop$Percentage), ]
pheno_prop$System <- factor(pheno_prop$System, levels = rev(pheno_prop$System))
prop_bar<-ggplot(pheno_prop, aes(x = System, y = Percentage)) +
  geom_col(fill = "#6699CC", width = 0.7) +
  geom_text(aes(label = paste0(Percentage, "%"), y = Percentage + 2), size = 3, color = "black") +
  coord_flip() +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 105)) +
  labs(x = "", y = "Percentage (%)") +
  theme_classic() +
  theme(axis.text = element_text(color = "black", size = 8))

prop_bar

#####(3)Pie chart for total proportion
pheno_prop <- pheno_prop[order(-pheno_prop$Percentage), ]
color_vec <- c("#847AB3","#6699CC","#86C7B4","#007ABA","#9CD2ED",
               "#F1BAAB","#BB0021","#D9C2D9","#FEC260","#AF478A",
               "#EC706E","#B5BBE3","#E2A9C9","#CBDAA9")
pheno_prop$color <- color_vec[1:nrow(pheno_prop)]
pheno_prop$label <- paste0(pheno_prop$System, " (", pheno_prop$Percentage, "%)")
pheno_prop$System <- factor(pheno_prop$System, levels = pheno_prop$System)
ggplot(pheno_prop, aes(x = "", y = Percentage, fill = System)) +
  geom_col(width = 1, color = NA) +
  coord_polar(theta = "y") +
  geom_text(aes(label = paste0(Percentage, "%"),
                y = Percentage/2 + cumsum(c(0, head(Percentage, -1)))),
            size = 3, color = "white") +
  scale_fill_manual(values = setNames(pheno_prop$color, pheno_prop$System),
                    breaks = pheno_prop$System,
                    labels = pheno_prop$label) +
  theme_void() +
  theme(legend.title = element_blank(),
        legend.text = element_text(size = 8, color = "black"))



######2 system prop group by  pathway
clinidata<-read.xlsx("E:\\Cohort PPT\\JIA\\code\\Clinical data.xlsx")
metainfo<-read.xlsx("E:\\Cohort PPT\\JIA\\0903_Clean case.xlsx")
metainfo<-metainfo[!metainfo$ID%in%c("P3","P16","P28"),]

as.character(as.matrix(clinidata[2,3:35]))->x1
metainfo$gene->x2
identical(x1,x2)

as.data.frame(t(data.frame(c("category","pathway",metainfo$pathway))))->y1
colnames(y1)<-colnames(clinidata)
clinidata2<-rbind(clinidata,y1)
dim(clinidata2)
rownames(clinidata2)[86]<-86 # more 1 than clinical data

Count_prop<-function(sysdata){
  exist<-data.frame()
  alle<-data.frame()
  pt_cols <- grep("^P\\d+$", colnames(sysdata), value = TRUE)
  for(pt in pt_cols){
    allP<-sysdata[,c("Number",pt)]
    yes_sys<-unique(allP[allP[,2]=="yes",'Number'])
    eval_sys<-unique(allP[allP[,2]!="not available",'Number'])
    sys<-data.frame(value=unique(grep("ystem",unique(clinidata$Number),value = T)))
    sys$count<-ifelse(sys$value%in%yes_sys,1,0)
    sys1<-as.data.frame((t(sys)))
    colnames(sys1)<-sys1['value',]
    sys1<-sys1[-1,]
    exist<-rbind(exist,sys1)
    sys2<-data.frame(value=unique(grep("ystem",unique(clinidata$Number),value = T)))
    sys2$count<-ifelse(sys2$value%in%eval_sys,1,0)
    sys2<-as.data.frame((t(sys2)))
    colnames(sys2)<-sys2['value',]
    sys2<-sys2[-1,]
    alle<-rbind(alle,sys2)
  }
  exist1<-as.data.frame(apply(exist,2,as.numeric))
  alle1<-as.data.frame(apply(alle,2,as.numeric))
  rownames(exist1)<-pt_cols
  rownames(alle1)<-pt_cols
  pheno_prop <- data.frame(
    System = colnames(exist1),
    Positive_n = colSums(exist1),
    Evaluated_n = colSums(alle1),
    Percentage = round(colSums(exist1)/colSums(alle1)*100, 2)
  )
  return(pheno_prop)
}
pathways<-unique(as.character(as.matrix(clinidata2[86,3:35])))

pathway_sysprop<-data.frame()
for(i in 1:length(pathways)){
  index1<-pathways[i]
  grep(index1,clinidata2[86,])->colindex
  sysdata1<-clinidata2[clinidata2$Number%in%grep("ystem",unique(clinidata2$Number),value = T),
                       c(1,2,colindex)]
  path1prop<-Count_prop(sysdata1)
  path1prop$pathway<-index1
  
  pathway_sysprop<-rbind(pathway_sysprop,path1prop)
}
View(pathway_sysprop)
#####(1) check again for this analysis,  by pathway
pathway_row <- clinidata2[86, ]
pt_cols <- grep("^P\\d+$", colnames(clinidata2), value = TRUE)
pt_pathway <- setNames(unlist(pathway_row[, pt_cols]), pt_cols)
pathways <- unique(pt_pathway)
sys_list <- grep("ystem", unique(clinidata2$Number), value = TRUE)
pheno_by_pathway <- data.frame()
for(pw in pathways){
  pts_pw <- names(pt_pathway[pt_pathway == pw])
  exist_pw <- exist1[pts_pw, , drop = FALSE]
  alle_pw <- alle1[pts_pw, , drop = FALSE]
  tmp <- data.frame(
    Pathway = pw,
    System = colnames(exist_pw),
    Positive_n = colSums(exist_pw),
    Evaluated_n = colSums(alle_pw),
    n_patients = length(pts_pw)
  )
  tmp$Percentage <- round(tmp$Positive_n / tmp$Evaluated_n * 100, 2)
  pheno_by_pathway <- rbind(pheno_by_pathway, tmp)
}
View(pheno_by_pathway)
identical(pheno_by_pathway$Percentage,pathway_sysprop$Percentage)

write.table(pheno_by_pathway, "E:/Cohort PPT/JIA/code/CellPreprocess/clinical_3d.txt",
            sep = "\t", row.names = FALSE, quote = FALSE)

#####(2) go to python and plot 3D bar
top3 <- pheno_by_pathway %>%
  group_by(Pathway) %>%
  arrange(desc(Percentage), .by_group = TRUE) %>%
  slice_head(n = 3) %>%
  as.data.frame()
top3

View(top3)
##save result
save(pheno_by_pathway,pheno_prop,file="E://Cohort PPT//JIA//code//Phenotype_prop.Rdata")


######3 feature proportion for each feature
sysorder<-c(pheno_prop%>%arrange(desc(Percentage))%>%pull(System))

sysorder<-c("Growth and musculoskeletal system",
"Systemic Manifestations","Cutaneous-Mucosal system",
"Immune system","Digestive system",
"Hepatosplenic system",
"Endocrine system",
"Respiratory system",
"Nervous system",
"Hematologic system",
"Cardiovascular system","Urinary system")

clinidata<-read.xlsx("E:\\Cohort PPT\\JIA\\code\\Clinical data.xlsx")
grep("ystem",unique(clinidata$Number),value = T)
sysdata<-clinidata[clinidata$Number%in%grep("ystem",unique(clinidata$Number),value = T),]
dim(sysdata)#79 35
colnames(sysdata)

features_prop<-data.frame()
for(i in 1:nrow(sysdata)){
  features<-as.character(as.matrix(sysdata[i,3:ncol(sysdata)]))
  total<-sum(features!="not available")
  present<-sum(features=="yes")
  ratio<-present/total
  features_prop<-rbind(features_prop,c(as.character(as.matrix(sysdata[i,1:2])),round(ratio,4)))
}
colnames(features_prop)<-c("sys","fea","ratio")
features_prop$ratio<-round(as.numeric(features_prop$ratio),4)

as.numeric(which(apply(sysdata,1,function(x){sum(x[3:length(x)]=="yes")})==0))->index
sysdata$Number_ID[index]#25
dim(features_prop[features_prop$ratio==0,])#25

features_prop$fea <- trimws(features_prop$fea)
features_prop$fea <- gsub("’", "'", features_prop$fea)
features_prop$fea <- sapply(features_prop$fea, function(x) {
  s <- tolower(x)
  substr(s, 1, 1) <- toupper(substr(s, 1, 1))
  s
})
features_prop$sys <- factor(features_prop$sys, levels = sysorder)
features_prop <- features_prop[order(features_prop$sys, -features_prop$ratio), ]
features_prop$fea <- factor(features_prop$fea, levels = unique(features_prop$fea[order(features_prop$sys, -features_prop$ratio)]))

feature_prop <- ggplot(features_prop[features_prop$ratio != 0, ], aes(x = fea, y = ratio * 100)) +
  geom_col(fill = "#6699CC", width = 0.7) +
  geom_text(aes(label = round(ratio * 100, 2)),
            vjust = -0.4, size = 2, color = "black", na.rm = TRUE) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 100)) +
  facet_grid(. ~ sys, scales = "free_x", space = "free_x") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 7),
        axis.text.y = element_text(color = "black", size = 7),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(color = "black"),
        strip.background = element_blank(),
        strip.text = element_text(color = "black", size = 8)) +
  labs(x = "", y = "Proportion (%)")
feature_prop
grep("/", features_prop$fea, value = TRUE)

######4 gene-phenotype heatmap,grouped by genes
clinidata<-read.xlsx("E:\\Cohort PPT\\JIA\\code\\Clinical data.xlsx")
metainfo<-read.xlsx("E:\\Cohort PPT\\JIA\\0903_Clean case.xlsx")
metainfo<-metainfo[!metainfo$ID%in%c("P3","P16","P28"),]
unique(metainfo$ID)

grep("ystem",unique(clinidata$Number),value = T)
unique(as.character(as.matrix(clinidata[13:84,3:ncol(clinidata)])))#92-13+1=80
sysdata<-clinidata[clinidata$Number%in%grep("ystem",unique(clinidata$Number),value = T),]
dim(sysdata)#72 35

gene <- c("ADA2","LACC1","ELF4","XIAP","MVK","LPIN2","NLRP3","NOD2",
                "PSTPIP1","RAC2","COPA","UNC93B1","SOCS1","TNFAIP3")
pathways<-c("NFKB","Inflammasome","Uncategoried","Immune metabolism",
            "IECD","Interferon regulation")

L0<-list()
for(i in 1:length(pathways)){
  p<-pathways[i];filter(metainfo,pathway==p)%>%pull(gene)%>%unique()->g
 
  L1<-list()
  for(j in 1:length(g)){
    index_g<-g[j]
    pats<-metainfo[metainfo$gene%in%index_g,'ID']
    data1<-sysdata[,c(1,2,match(pats,colnames(sysdata)))]
    data1$result<-apply(data1,1,function(x){
      y<-as.character(x)[-c(1,2)]
      any(y=="yes")->t1
      any(y=="no")->t2
      all(y=="not available")->t3
      if(t1){
        res<-c(1)
      }else if(t2){
        res<-c(0)
      }else{
        res<-c(NA)
      }
      return(res)
    })
    data1[,c("Number","Number_ID","result")]->data2
    data2$gene<-index_g
    L1[[j]]<-data2
  }
  l2<-do.call("rbind",L1)
  L0[[i]]<-l2
}
syslist<-do.call("rbind",L0)


plot_pheno_heatmap <- function(syslist, metainfo, sysdata,
                               sys_order, pw_order, ann_colors,
                               color_present = "#BB0021", color_absent = "#F7F7F7",
                               color_na = "grey80", border_color = "black",
                               cellheight = 12, cellwidth = 12){
  library(pheatmap); library(dplyr); library(tidyr); library(ggplot2)
  library(grid); library(gtable)
  syslist$result <- as.numeric(syslist$result)
  mat <- syslist %>% select(gene, Number_ID, result) %>%
    pivot_wider(names_from = Number_ID, values_from = result) %>%
    tibble::column_to_rownames("gene") %>% as.matrix()
  row_anno <- metainfo %>% select(gene, inheritance, exp, pathway, mechanism) %>%
    distinct(gene, .keep_all = TRUE) %>% tibble::column_to_rownames("gene")
  col_anno <- sysdata[, c("Number_ID", "Number")] %>% distinct(Number_ID, .keep_all = TRUE) %>%
    tibble::column_to_rownames("Number_ID")
  row_anno$pathway <- factor(row_anno$pathway, levels = pw_order)
  row_anno <- row_anno[order(row_anno$pathway), ]
  mat <- mat[rownames(row_anno), ]
  keep <- colSums(mat == 1, na.rm = TRUE) > 0
  mat <- mat[, keep]; col_anno <- col_anno[colnames(mat), , drop = FALSE]
  pw_counts <- table(row_anno$pathway)
  gaps_row <- cumsum(pw_counts[pw_counts > 0]); gaps_row <- gaps_row[-length(gaps_row)]
  col_anno$Number <- factor(col_anno$Number, levels = sys_order)
  col_anno <- col_anno[order(col_anno$Number), , drop = FALSE]
  mat <- mat[, rownames(col_anno)]
  gaps_col <- cumsum(table(col_anno$Number)[table(col_anno$Number) > 0])
  gaps_col <- gaps_col[-length(gaps_col)]
  remove_anno_border <- function(p){
    lay <- p$gtable$layout
    for(i in seq_len(nrow(lay))){
      if(grepl("annotation", lay$name[i])){
        g <- p$gtable$grobs[[i]]
        if(inherits(g, "rect")){ g$gp$col <- NA; p$gtable$grobs[[i]] <- g }
        if(!is.null(g$children)){
          for(k in seq_along(g$children)){
            if(inherits(g$children[[k]], "rect")) g$children[[k]]$gp$col <- NA
          }
        }
      }
    }
    return(p)
  }
  shrink_legend <- function(p){
    idx <- grep("annotation_legend", p$gtable$layout$name)
    for(i in idx){
      g <- p$gtable$grobs[[i]]
      if(inherits(g, "gtable")){
        g$widths[1] <- unit(0.4, "cm")
        if(length(g$widths) > 2) g$widths[2:(length(g$widths)-1)] <- unit(0.05, "cm")
        for(k in seq_along(g$grobs)){
          if(inherits(g$grobs[[k]], "rect")){
            g$grobs[[k]]$width <- unit(0.4, "cm"); g$grobs[[k]]$height <- unit(0.4, "cm")
          }
        }
      }
      p$gtable$grobs[[i]] <- g
    }
    return(p)
  }
  common <- list(color = colorRampPalette(c(color_absent, color_present))(100),
                 annotation_row = row_anno, annotation_col = col_anno,
                 annotation_colors = ann_colors, border_color = border_color,
                 na_col = color_na, fontsize_row = 9, fontsize_col = 7,
                 cellheight = cellheight, cellwidth = cellwidth, legend = FALSE)
  p1 <- do.call(pheatmap, c(list(mat = mat, cluster_cols = TRUE, cluster_rows = FALSE,
                                 gaps_row = gaps_row, main = NA), common))
  p2 <- do.call(pheatmap, c(list(mat = mat, cluster_cols = FALSE, cluster_rows = FALSE,
                                 gaps_row = gaps_row, gaps_col = gaps_col, main = NA), common))
  p3 <- do.call(pheatmap, c(list(mat = mat, cluster_cols = FALSE, cluster_rows = TRUE,
                                 gaps_col = gaps_col, main = NA), common))
  p1 <- remove_anno_border(p1); p2 <- remove_anno_border(p2); p3 <- remove_anno_border(p3)
  p1 <- shrink_legend(p1); p2 <- shrink_legend(p2); p3 <- shrink_legend(p3)
  prop_table <- syslist %>% filter(result == 1) %>%
    count(gene, Number, name = "n") %>%
    group_by(gene) %>% mutate(total = sum(n), prop = n/total) %>% ungroup() %>%
    arrange(gene, factor(Number, levels = sys_order)) %>%
    group_by(gene) %>% mutate(rk = row_number()) %>% ungroup()
  gene_order <- rownames(mat)
  prop_table$gene <- factor(prop_table$gene, levels = rev(gene_order))
  mk_stack <- function(show_y = FALSE, show_legend = FALSE){
    ggplot(prop_table, aes(x = prop, y = gene, fill = Number)) +
      geom_col(width = 0.9, color = "white", linewidth = 0.3) +
      geom_text(aes(label = ifelse(rk <= 3, round(prop*100, 2), "")),
                position = position_stack(vjust = 0.5), color = "black", size = 1.5) +
      scale_fill_manual(values = ann_colors$Number, drop = FALSE) +
      scale_x_continuous(expand = c(0,0), labels = scales::percent) +
      labs(x = "Proportion", y = NULL) +
      theme_classic() +
      theme(axis.text.y = if(show_y) element_text(size = 9, color = "black") else element_blank(),
            axis.ticks.y = element_blank(), axis.line.y = element_blank(),
            axis.text.x = element_text(size = 7, color = "black"),
            axis.title.x = element_text(size = 8, color = "black"),
            legend.position = if(show_legend) "right" else "none",
            plot.margin = margin(0,0,0,0))
  }
  p_stack <- mk_stack(FALSE, FALSE)
  p_stack_standalone <- mk_stack(TRUE, TRUE)
  gt <- p2$gtable
  mat_pos <- gt$layout[grep("matrix", gt$layout$name)[1], ]
  gt <- gtable_add_cols(gt, unit(3, "cm"), pos = mat_pos$r)
  gt <- gtable_add_grob(gt, ggplotGrob(p_stack), t = mat_pos$t, b = mat_pos$b,
                        l = mat_pos$r + 1, r = mat_pos$r + 1, name = "stack")
  p2$gtable <- gt
  return(list(cluster_col = p1, block = p2, cluster_row = p3,
              stack_plot = p_stack_standalone, prop_table = prop_table))
}

sys_order <- c("Growth and musculoskeletal system",
               "Systemic Manifestations","Cutaneous-Mucosal system",
               "Immune system","Digestive system",
               "Hepatosplenic system","Endocrine system",
               "Respiratory system","Nervous system",
               "Hematologic system","Cardiovascular system","Urinary system")
pw_order <- c("NFKB","Inflammasome","Uncategoried","Immune metabolism","Cell death","Interferon")
ann_colors <- list(
  pathway = c("Interferon"="#EC706E","NFKB"="#B3D1E7","Inflammasome"="#6699CC",
              "Immune metabolism"="#847AB3","Cell death"="#FEC260","Uncategoried"="#EBB1A4"),
  inheritance = c("AR"="#6699CC","AD"="#FEC260","XLR"="#AF478A"),
  exp = c("Balanced"="#7E75AB","Myeloid"="#82C0AE"),
  mechanism = c("deficiency"="#007ABA","gain-of-function"="#EC706E",
                "haploinsufficiency"="#F1BAAB","NA"="grey80"),
  Number = c("Growth and musculoskeletal system"="#B5BBE3",
             "Systemic Manifestations"="#0B71AB",
             "Cutaneous-Mucosal system"="#EC706E",
             "Immune system"="#847AB3",
             "Digestive system"="#86C7B4",
             "Hepatosplenic system"="#F1BAAB",
             "Endocrine system"="#D9C2D9",
             "Respiratory system"="#FFEFC1",
             "Nervous system"="#FEC260",
             "Hematologic system"="#9CD2ED",
             "Cardiovascular system"="#AF478A",
             "Urinary system"="#CBDAA9"))
res <- plot_pheno_heatmap(syslist, metainfo, sysdata, sys_order, pw_order, ann_colors,
                          color_present = "#BB0021", color_absent = "gray90",
                          color_na = "grey45", border_color = "white",
                          cellheight = 12, cellwidth = 12)
res$block
res$stack_plot
View(res$prop_table)

###add entropy and Gini-index value to estimate the variance of system involvement
idx <- res$prop_table %>% group_by(gene) %>%
  mutate(p = prop / sum(prop), chk = sum(prop)) %>%
  summarise(k = 12, n_pos = sum(n), chk = first(chk),
            H   = -sum(ifelse(p > 0, p * log(p), 0)),
            Hn  = H / log(k),
            GS  = 1 - sum(p^2),
            GSn = GS / (1 - 1/k)) %>%
  arrange(desc(H))

plot_lolli <- function(dat, value, size = 3.5, color = "#6699CC", width = 0.6,
                       stem = "gray80", order_by = value, xlab = value, xmax = NA) {
  d <- dat
  d$gene <- factor(d$gene, levels = d$gene[order(d[[order_by]])])
  ggplot(d, aes(x = .data[[value]], y = gene)) +
    geom_segment(aes(x = 0, xend = .data[[value]], y = gene, yend = gene), colour = stem, linewidth = width) +
    geom_point(shape = 21, size = size, fill = color, colour = "black", stroke = 0.3) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, xmax)) +
    theme_classic() +
    theme(axis.text = element_text(colour = "black"), axis.line = element_line(colour = "black"), axis.ticks.y = element_blank()) +
    labs(x = xlab, y = NULL)
}

p1 <- plot_lolli(idx, "H",  size = 3.5, color = "#6699CC", width = .6, xlab = "Shannon entropy (H)", xmax = log(12))
p2 <- plot_lolli(idx, "Hn", size = 5.5, color = "#6699CC", width = .75, xlab = "Normalized entropy (Hn)", xmax = 1)
p3 <- plot_lolli(idx, "GS",  size = 3.5, color = "#EC706E", width = .6, xlab = "Gini-Simpson (GS)", xmax = 1 - 1/12)
p4 <- plot_lolli(idx, "GSn", size = 3.5, color = "#F1BAAB", width = .6, xlab = "Normalized Gini-Simpson (GSn)", xmax = 1)

(p1 | p2) / (p3 | p4)



######5 gene-phenotype heatmap,grouped by patients
plot_pheno_heatmap_by_patient <- function(clin_path, sys_order,
                                          pat_cols = NULL,
                                          ann_colors = NULL,
                                          gene_map = NULL,
                                          gene_order = NULL,
                                          label_gene = TRUE,
                                          delay_mode = c("bin", "continuous"),
                                          delay_breaks = c(0, 0.25, 1, 3, 5, Inf),
                                          delay_labels = c("<=0.25y", "0.25-1y", "1-3y", "3-5y", ">=5y"),
                                          delay_pal = c("#F7F7F7", "#FFEFC1", "#FEC260", "#F1BAAB", "#EC706E"),
                                          sex_pal = c("Male" = "#6699CC", "Female" = "#86C7B4"),
                                          color_present = "#BB0021", color_absent = "gray90",
                                          color_na = "grey45", border_color = "white",
                                          gap_bigpts = 1.5,
                                          strip_border = FALSE,
                                          drop_empty_feature = TRUE, annotate_system = TRUE,
                                          cluster_cols = FALSE, fontsize_row = 9,
                                          cellheight = 7.2, cellwidth = 12,
                                          silent = FALSE) {
  library(openxlsx); library(pheatmap); library(grid)
  delay_mode <- match.arg(delay_mode)
  
  clin <- read.xlsx(clin_path, colNames = TRUE)
  clin$Number_ID <- trimws(clin$Number_ID)
  if (is.null(pat_cols)) pat_cols <- grep("^P\\d+$", colnames(clin), value = TRUE)
  pat_cols <- pat_cols[order(as.integer(sub("^P", "", pat_cols)))]
  
  sys_list <- grep("ystem", unique(clin$Number), value = TRUE)
  feat <- clin[clin$Number %in% sys_list, c("Number", "Number_ID", pat_cols)]
  feat$Number_ID <- trimws(feat$Number_ID)
  
  vals <- as.matrix(feat[, pat_cols])
  mat <- matrix(NA_real_, nrow(vals), ncol(vals), dimnames = list(feat$Number_ID, pat_cols))
  mat[vals == "yes"] <- 1
  mat[vals == "no"]  <- 0
  mat <- t(mat)
  
  if (drop_empty_feature) mat <- mat[, colSums(mat == 1, na.rm = TRUE) > 0, drop = FALSE]
  
  feat_df <- data.frame(feature = feat$Number_ID, system = feat$Number, stringsAsFactors = FALSE)
  rownames(feat_df) <- feat$Number_ID
  feat_df <- feat_df[colnames(mat), , drop = FALSE]
  feat_df$system <- factor(feat_df$system, levels = sys_order)
  feat_df <- feat_df[order(feat_df$system, seq_len(nrow(feat_df))), , drop = FALSE]
  mat <- mat[, rownames(feat_df), drop = FALSE]
  
  tab <- table(feat_df$system); tab <- tab[tab > 0]
  gaps_col <- if (length(tab) > 1) cumsum(tab)[-length(tab)] else NULL
  
  get_row <- function(lab) {
    v <- clin[clin$Number_ID == lab, pat_cols]
    if (nrow(v) == 0) return(rep(NA_character_, length(pat_cols)))
    as.character(unlist(v))
  }
  to_num <- function(v) suppressWarnings(as.numeric(gsub("[^0-9.]", "", v)))
  
  sex <- get_row("Sex")
  sex <- ifelse(grepl("^m", sex, ignore.case = TRUE), "Male",
                ifelse(grepl("^f", sex, ignore.case = TRUE), "Female", NA))
  onset <- to_num(get_row("Age of onset (year)"))
  dx    <- to_num(get_row("Age of diagnosis (year)"))
  delay <- as.numeric(ifelse(is.na(onset) | is.na(dx), NA_real_, dx - onset))
  
  if (delay_mode == "bin") {
    delay_var <- cut(delay, breaks = delay_breaks, labels = delay_labels,
                     right = FALSE, include.lowest = TRUE)
    delay_cols <- setNames(delay_pal, delay_labels)
  } else {
    delay_var <- delay
    delay_cols <- delay_pal
  }
  
  ann_row <- data.frame(Sex = factor(sex, levels = names(sex_pal)),
                        "Diagnostic delay" = delay_var,
                        row.names = pat_cols, check.names = FALSE)
  
  gene <- setNames(rep(NA_character_, length(pat_cols)), pat_cols)
  if (!is.null(gene_map)) {
    gm <- as.data.frame(gene_map, stringsAsFactors = FALSE)
    gm$ID <- as.character(gm$ID); gm$gene <- as.character(gm$gene)
    ok <- gm$ID %in% pat_cols
    gene[gm$ID[ok]] <- gm$gene[ok]
  }
  g_lab <- ifelse(is.na(gene), "Unknown", gene)
  glev <- if (!is.null(gene_map)) unique(gm$gene) else unique(g_lab)
  if (!is.null(gene_order)) glev <- c(intersect(gene_order, glev), setdiff(glev, gene_order))
  glev <- c(glev, setdiff(unique(g_lab), glev))
  ord <- order(match(g_lab, glev), as.integer(sub("^P", "", pat_cols)))
  
  pat_ord <- pat_cols[ord]
  g_ord   <- g_lab[ord]
  mat     <- mat[pat_ord, , drop = FALSE]
  ann_row <- ann_row[pat_ord, , drop = FALSE]
  
  rn <- if (label_gene) {
    ifelse(g_ord == "Unknown", pat_ord, paste0(pat_ord, "_", g_ord))
  } else pat_ord
  rownames(mat) <- rn
  rownames(ann_row) <- rn
  
  tab_g <- table(factor(g_ord, levels = unique(g_ord)))
  gaps_row <- if (length(tab_g) > 1) cumsum(tab_g)[-length(tab_g)] else NULL
  
  ann_col <- if (annotate_system) data.frame(System = feat_df$system, row.names = rownames(feat_df)) else NULL
  
  if (is.null(ann_colors)) {
    ann_colors <- list(Sex = sex_pal, "Diagnostic delay" = delay_cols)
    if (annotate_system) ann_colors$System <- c(
      "Growth and musculoskeletal system" = "#B5BBE3", "Systemic Manifestations" = "#0B71AB",
      "Cutaneous-Mucosal system" = "#EC706E", "Immune system" = "#847AB3",
      "Digestive system" = "#86C7B4", "Hepatosplenic system" = "#F1BAAB",
      "Endocrine system" = "#D9C2D9", "Respiratory system" = "#FFEFC1",
      "Nervous system" = "#FEC260", "Hematologic system" = "#9CD2ED",
      "Cardiovascular system" = "#AF478A", "Urinary system" = "#CBDAA9")
  }
  
  if (!is.null(gaps_row) && !is.null(gap_bigpts)) {
    ns <- asNamespace("pheatmap")
    fc0 <- tryCatch(get("find_coordinates", envir = ns), error = function(e) NULL)
    if (!is.null(fc0)) {
      gpt <- gap_bigpts
      fc1 <- function(n, gaps, m = 1:n) {
        if (length(gaps) == 0) return(list(coord = unit(m / n, "npc"), size = unit(1 / n, "npc")))
        if (max(gaps) > n) stop("Gaps do not match with matrix size")
        size <- (1 / n) * (unit(1, "npc") - length(gaps) * unit(gpt, "bigpts"))
        gaps2 <- apply(sapply(gaps, function(gap, x) x > gap, m), 1, sum)
        list(coord = m * size + (gaps2 * unit(gpt, "bigpts")), size = size)
      }
      assignInNamespace("find_coordinates", fc1, ns = "pheatmap")
      on.exit(assignInNamespace("find_coordinates", fc0, ns = "pheatmap"), add = TRUE)
    }
  }
  
  p <- pheatmap(mat,
                cluster_rows = FALSE, cluster_cols = cluster_cols,
                gaps_row = gaps_row, gaps_col = gaps_col,
                color = colorRampPalette(c(color_absent, color_present))(100),
                na_col = color_na,
                annotation_row = ann_row, annotation_col = ann_col,
                annotation_colors = ann_colors,
                annotation_legend = TRUE, border_color = border_color,
                fontsize_row = fontsize_row, fontsize_col = 6,
                cellheight = cellheight, cellwidth = cellwidth,
                silent = TRUE)
  
  gt <- p$gtable
  if (!strip_border) {
    kill_col <- function(gb) {
      if (inherits(gb, "gTree")) {
        gb$children <- lapply(gb$children, kill_col)
        return(gb)
      }
      if (!is.null(gb$gp) && !is.null(gb$gp$col)) gb$gp$col <- NA
      gb
    }
    for (nm in c("row_annotation", "col_annotation", "annotation_legend")) {
      k <- which(gt$layout$name == nm)
      if (length(k)) gt$grobs[[k[1]]] <- kill_col(gt$grobs[[k[1]]])
    }
    p$gtable <- gt
  }
  if (!silent) { grid.newpage(); grid.draw(gt) }
  
  list(plot = p, mat = mat, ann_row = ann_row, ann_col = ann_col,
       feature_order = feat_df, gaps_col = gaps_col, gaps_row = gaps_row,
       pat_order = rn)
}
library(openxlsx)
metainfo<-read.xlsx("E:/Cohort PPT/JIA/0903_Clean case.xlsx")

res_pat <- plot_pheno_heatmap_by_patient(
  clin_path = "E:/Cohort PPT/JIA/code/Clinical data.xlsx",
  sys_order = sys_order, delay_mode = "bin",
  gene_map = metainfo %>% arrange(gene) %>% select(ID, gene),
  gap_bigpts = 1.23)


##add fisher test for system, grouped by sex group
library(patchwork)

tab_sex <- psdat %>%
  select(pid, sex, all_of(setdiff(colnames(pt_sys), "pid"))) %>%
  pivot_longer(-c(pid, sex), names_to = "system", values_to = "y") %>%
  filter(!is.na(y), !is.na(sex)) %>%
  mutate(system = factor(as.character(system), levels = sys_order),
         sex = factor(sex, levels = c("Female", "Male")))

sex_prop <- tab_sex %>% group_by(system, sex) %>%
  summarise(n = n(), k = sum(y), prop = k / n, .groups = "drop")

sex_tests <- tab_sex %>% group_by(system) %>% group_split() %>%
  lapply(function(d) {
    m <- table(d$sex, d$y)
    if (nrow(m) < 2 || ncol(m) < 2) return(data.frame(system = as.character(d$system[1]), p = NA_real_))
    data.frame(system = as.character(d$system[1]), p = fisher.test(m)$p.value)
  }) %>% bind_rows() %>% mutate(fdr = p.adjust(p, "BH"))

sex_long <- sex_prop %>%
  left_join(sex_tests, by = "system") %>%
  mutate(system = factor(as.character(system), levels = sys_order))

sex_sum <- sex_long %>%
  pivot_wider(names_from = sex, values_from = c(n, k, prop)) %>%
  mutate(diff_pp = (prop_Male - prop_Female) * 100)

wt <- wilcox.test(n_sys ~ sex, data = ph, exact = FALSE)
p_wt <- ifelse(wt$p.value < 0.001, "P<0.001", sprintf("P=%.2f", wt$p.value))

p_sex_dumb <- sex_long %>%
  group_by(system) %>% mutate(P = p[1], FDR = fdr[1]) %>% ungroup() %>%
  mutate(sig = !is.na(P) & P < .05) %>%
  ggplot(aes(prop * 100, system)) +
  geom_line(aes(group = system), colour = "grey70", linewidth = .85) +
  geom_point(aes(fill = sex), shape = 21, size = 4.2, colour = "grey25", stroke = .3) +
  geom_text(aes(x = -6, label = ifelse(is.na(P), "", sprintf("P=%.2f%s", P, ifelse(FDR < .05, " *", ""))),
                colour = sig), hjust = 1, size = 2, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "#BB0021", `FALSE` = "black"), guide = "none") +
  scale_fill_manual(values = c("Male" = "#6699CC", "Female" = "#86C7B4"), name = NULL) +
  scale_x_continuous(limits = c(-40, 100), breaks = seq(0, 100, 20), expand = c(0, 0)) +
  theme_classic() +
  theme(axis.text = element_text(colour = "black"), axis.text.y = element_text(size = 7),
        axis.line = element_line(colour = "black"), legend.position = "top",
        plot.margin = margin(6, 6, 6, 6)) +
  labs(x = "Proportion involved (%)", y = NULL)

p_box_inset <- ph %>% filter(!is.na(sex)) %>%
  ggplot(aes(sex, n_sys)) +
  geom_boxplot(aes(fill = sex), width = .55, outlier.shape = NA, colour = "grey25", linewidth = .3) +
  scale_fill_manual(values = c("Male" = "#6699CC", "Female" = "#86C7B4"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(.05, .18))) +
  annotate("text", x = 1.5, y = Inf, vjust = 1.4, size = 2, label = p_wt) +
  theme_classic(base_size = 6) +
  theme(axis.text = element_text(colour = "black", size = 5),
        axis.title = element_text(size = 6),
        axis.line = element_line(colour = "black", linewidth = .3),
        plot.background = element_rect(fill = "white", colour = "grey60", linewidth = .3),
        plot.margin = margin(3, 5, 3, 3)) +
  labs(x = NULL, y = "No. systems")

p_comb <- p_sex_dumb + inset_element(p_box_inset, left = .60, bottom = .62, right = .995, top = .975)

print(as.data.frame(sex_sum %>% select(system, n_Female, k_Female, prop_Female,
                                       n_Male, k_Male, prop_Male, diff_pp, p, fdr)), digits = 3)
wt
p_comb


###adding analysis
##(1) add fisher test for system and gene groups
# library(furrr)
# library(dplyr)
# mat <- res_pat$mat
# sys_of <- setNames(as.character(res_pat$feature_order$system), rownames(res_pat$feature_order))
# 
# pt_sys <- sapply(split(colnames(mat), sys_of[colnames(mat)]), function(f) {
#   m <- mat[, f, drop = FALSE]
#   ifelse(rowSums(!is.na(m)) > 0, as.integer(rowSums(m == 1, na.rm = TRUE) > 0), NA_integer_)
# })
# 
# meta_p <- data.frame(pid  = sub("_.*$", "", rownames(mat)),
#                      gene = ifelse(grepl("_", rownames(mat)), sub("^.*_", "", rownames(mat)), NA_character_),
#                      stringsAsFactors = FALSE) %>%
#   left_join(metainfo %>% transmute(pid = as.character(ID), pathway), by = "pid")
# 
# fisher_tab <- function(group, rest, level, label) {
#   do.call(rbind, lapply(colnames(pt_sys), function(s) {
#     y  <- pt_sys[, s]
#     a  <- sum(y == 1 & group, na.rm = TRUE); b <- sum(y == 0 & group, na.rm = TRUE)
#     cc <- sum(y == 1 & rest,  na.rm = TRUE); d <- sum(y == 0 & rest,  na.rm = TRUE)
#     if (a + b < 2 || cc + d < 2 || a + cc == 0 || b + d == 0) return(NULL)
#     p <- fisher.test(matrix(c(a, b, cc, d), 2, byrow = TRUE))$p.value
#     data.frame(level = level, group = label, system = s, a = a, b = b, c = cc, d = d,
#                n_grp = a + b, n_rest = cc + d, grp_rate = a/(a + b), rest_rate = cc/(cc + d),
#                or = (a + .5)*(d + .5)/((b + .5)*(cc + .5)), p = p)
#   }))
# }
# 
# gene_f <- meta_p %>% filter(!is.na(gene)) %>% distinct(gene) %>% pull(gene) %>%
#   map_dfr(~ fisher_tab(meta_p$gene %in% .x, !(meta_p$gene %in% .x), "gene", .x))
# 
# pw_f <- meta_p %>% filter(!is.na(pathway)) %>% distinct(pathway) %>% pull(pathway) %>%
#   map_dfr(~ fisher_tab(meta_p$pathway %in% .x, !(meta_p$pathway %in% .x), "pathway", .x))
# 
# gene_pw_f <- meta_p %>% filter(!is.na(gene), !is.na(pathway)) %>% distinct(gene, pathway) %>%
#   pmap_dfr(function(gene, pathway) {
#     inpw <- meta_p$pathway == pathway & !is.na(meta_p$pathway)
#     fisher_tab(meta_p$gene == gene, inpw & meta_p$gene != gene, "gene_within_pathway", gene)
#   })
# 
# assoc <- bind_rows(gene_f, pw_f, gene_pw_f) %>%
#   group_by(level) %>% mutate(p_adj = p.adjust(p, "BH")) %>% ungroup() %>%
#   mutate(system = factor(system, levels = sys_order),
#          shrunk_or = pmax(pmin(log2(or), 5), -5)) %>%
#   arrange(level, p)
# 
# plot_assoc <- function(df, title = NULL) {
#   ord <- df %>% group_by(group) %>% summarise(m = min(p), .groups = "drop") %>% arrange(desc(m)) %>% pull(group)
#   df %>% mutate(group = factor(group, levels = ord)) %>%
#     ggplot(aes(system, group)) +
#     geom_point(aes(size = -log10(p), fill = shrunk_or), shape = 21, colour = "grey30", stroke = .3) +
#     geom_text(data = subset(df, p_adj < .05), aes(label = "*"), vjust = -1.15, size = 2.8) +
#     scale_fill_gradient2(low = "#375093", mid = "white", high = "#DF6C63", midpoint = 0, name = "log2(OR)") +
#     scale_size_continuous(range = c(1, 7), name = "-log10(P)") +
#     scale_x_discrete(expand = expansion(add = .06)) +
#     theme_classic() +
#     theme(axis.text.x = element_text(angle = 45, hjust = 1, colour = "black"),
#           axis.text.y = element_text(colour = "black"),
#           axis.line = element_line(colour = "black"),
#           legend.position = "right") +
#     labs(x = NULL, y = NULL, title = title)
# }
# 
# plot_assoc(filter(assoc, level == "pathway"), "Pathway level")
# plot_assoc(filter(assoc, level == "gene"), "Gene level")
# plot_assoc(filter(assoc, level == "gene_within_pathway"), "Gene within pathway")
# 
# assoc %>% arrange(p) %>% head(20)

##(2) the trend between systems and age (onset or delay)
##### 1 age variables
# clin <- read.xlsx("E:/Cohort PPT/JIA/code/Clinical data.xlsx", colNames = TRUE)
# clin$Number_ID <- trimws(clin$Number_ID)
# pc <- grep("^P\\d+$", colnames(clin), value = TRUE)
# pc <- pc[order(as.integer(sub("^P", "", pc)))]
# 
# lab_onset <- grep("^Age of onset", unique(clin$Number_ID), value = TRUE)[1]
# lab_dx    <- grep("^Age of diagn", unique(clin$Number_ID), value = TRUE)[1]
# 
# grow <- function(lab) {
#   i <- match(trimws(lab), clin$Number_ID)
#   if (is.na(i)) return(rep(NA_character_, length(pc)))
#   as.character(unlist(clin[i, pc]))
# }
# tonum <- function(v) suppressWarnings(as.numeric(gsub("[^0-9.]", "", v)))
# 
# clinp <- data.frame(pid = pc,
#                     sex = ifelse(grepl("^m", grow("Sex"), ignore.case = TRUE), "Male",
#                                  ifelse(grepl("^f", grow("Sex"), ignore.case = TRUE), "Female", NA)),
#                     onset = tonum(grow(lab_onset)),
#                     dx    = tonum(grow(lab_dx)))
# 
# ##### 2 patient burden
# ph <- data.frame(pid    = sub("_.*$", "", rownames(pt_sys)),
#                  n_sys  = rowSums(pt_sys == 1, na.rm = TRUE),
#                  n_eval = rowSums(!is.na(pt_sys))) %>%
#   left_join(clinp, by = "pid") %>%
#   mutate(delay = pmax(dx - onset, 0)) %>%
#   left_join(meta_p, by = "pid")
# 
# ph %>% summarise(n = n(), n_eval6 = sum(n_eval >= 6, na.rm = TRUE),
#                  has_delay = sum(!is.na(delay)), has_onset = sum(!is.na(onset)),
#                  has_sex = sum(!is.na(sex)))
# 
# ##### 3 delay bins
# ph2 <- ph %>% filter(n_eval >= 6, !is.na(delay), !is.na(sex)) %>%
#   mutate(bin = cut(delay, c(0, .25, 1, 3, 5, Inf), right = FALSE, include.lowest = TRUE,
#                    labels = c("<=0.25y", "0.25-1y", "1-3y", "3-5y", ">=5y"))) %>%
#   filter(!is.na(bin))
# 
# ph2 %>% group_by(bin) %>% summarise(n = n(), med = median(n_sys),
#                                     q1 = quantile(n_sys, .25), q3 = quantile(n_sys, .75), .groups = "drop")
# 
# kruskal.test(n_sys ~ bin, data = ph2)
# cor.test(as.integer(ph2$bin), ph2$n_sys, method = "spearman", exact = FALSE)
# cor.test(ph$delay, ph$n_sys, method = "spearman", exact = FALSE)
# cor.test(ph$onset, ph$n_sys, method = "spearman", exact = FALSE)
# summary(lm(n_sys ~ onset + sex + n_eval, data = ph))
# 
# ##### 4 plots
# delay_pal <- c("<=0.25y" = "#F7F7F7", "0.25-1y" = "#FFEFC1", "1-3y" = "#FEC260",
#                "3-5y" = "#F1BAAB", ">=5y" = "#EC706E")
# 
# p_delay <- ggplot(ph2, aes(bin, n_sys)) +
#   geom_boxplot(aes(fill = bin), width = .6, outlier.shape = NA, colour = "grey25", linewidth = .4) +
#   geom_jitter(width = .12, size = 1.2, colour = "grey20", alpha = .6) +
#   scale_fill_manual(values = delay_pal, guide = "none") +
#   scale_y_continuous(expand = expansion(mult = c(.02, .06))) +
#   theme_classic() +
#   theme(axis.text = element_text(colour = "black"), axis.text.x = element_text(angle = 45, hjust = 1),
#         axis.line = element_line(colour = "black")) +
#   labs(x = "Diagnostic delay", y = "Number of involved systems")
# 
# p_onset <- ggplot(ph, aes(onset, n_sys)) +
#   geom_point(aes(colour = sex), size = 1.6, alpha = .8) +
#   geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "#DF5734", fill = "#F1BAAB", alpha = .35) +
#   scale_colour_manual(values = c("Male" = "#6699CC", "Female" = "#86C7B4"), name = NULL) +
#   scale_x_continuous(expand = expansion(mult = c(.02, .02))) +
#   scale_y_continuous(expand = expansion(mult = c(.02, .06))) +
#   theme_classic() +
#   theme(axis.text = element_text(colour = "black"), axis.line = element_line(colour = "black")) +
#   labs(x = "Age of onset (year)", y = "Number of involved systems")
# 
# p_delay
# p_onset
# 
# ##(3) spearman corrlation scatter
# ##### 5 per-system spearman
# psdat <- as.data.frame(pt_sys) %>%
#   mutate(pid = sub("_.*$", "", rownames(pt_sys))) %>%
#   left_join(ph[, c("pid", "delay", "onset", "dx", "sex", "n_eval")], by = "pid")
# 
# fit_sys_sp <- function(dat, xvar) {
#   do.call(rbind, lapply(setdiff(colnames(pt_sys), "pid"), function(s) {
#     y <- dat[[s]]; x <- dat[[xvar]]
#     ok <- !is.na(y) & !is.na(x)
#     base <- data.frame(exposure = xvar, system = s, n = sum(ok), events = sum(y[ok] == 1))
#     if (sum(ok) < 5 || length(unique(y[ok])) < 2) return(cbind(base, rho = NA_real_, p = NA_real_))
#     ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
#     cbind(base, rho = unname(ct$estimate), p = ct$p.value)
#   }))
# }
# 
# res_sp <- lapply(c("delay", "onset", "dx"), function(v) fit_sys_sp(psdat, v)) %>%
#   bind_rows() %>% group_by(exposure) %>% mutate(fdr = p.adjust(p, "BH")) %>% ungroup() %>%
#   mutate(system = factor(system, levels = sys_order))
# 
# plot_sys_sp <- function(dat, xvar, res, xlab_txt = xvar) {
#   long <- dat %>% select(pid, all_of(xvar), all_of(setdiff(colnames(pt_sys), "pid"))) %>%
#     pivot_longer(-c(pid, all_of(xvar)), names_to = "system", values_to = "y") %>%
#     filter(!is.na(y), !is.na(.data[[xvar]])) %>%
#     mutate(system = factor(system, levels = sys_order))
#   
#   lab <- res %>% filter(exposure == xvar) %>%
#     mutate(system = factor(system, levels = sys_order),
#            lab = ifelse(is.na(p), "n too few",
#                         sprintf("rho=%.2f\nP=%.3f%s", rho, p, ifelse(fdr < .05, " *", ""))),
#            col = ifelse(!is.na(p) & p < .05, "#BB0021", "black"))
#   
#   ggplot(long, aes(.data[[xvar]], y)) +
#     geom_jitter(height = .05, width = 0, size = .7, alpha = .45, colour = "grey35") +
#     geom_smooth(method = "loess", span = .9, se = TRUE, formula = y ~ x,
#                 colour = "#DF5734", fill = "#F1BAAB", alpha = .3, linewidth = .7) +
#     geom_text(data = lab, aes(x = -Inf, y = 1.16, label = lab, colour = col),
#               hjust = -0.05, vjust = 1, size = 1.9, lineheight = .9, inherit.aes = FALSE) +
#     scale_colour_identity() +
#     facet_wrap(~system, ncol = 4) +
#     scale_y_continuous(breaks = c(0, 1), limits = c(-.15, 1.2), expand = c(0, 0)) +
#     theme_classic() +
#     theme(axis.text = element_text(colour = "black", size = 6),
#           axis.text.x = element_text(angle = 45, hjust = 1),
#           strip.text = element_text(size = 6), strip.background = element_blank(),
#           axis.line = element_line(colour = "black"), legend.position = "none") +
#     labs(x = xlab_txt, y = "System involved (0/1)")
# }
# 
# res_sp %>% filter(!is.na(p), p < 0.1) %>% print(width = Inf)
# res_sp %>% group_by(exposure) %>% summarise(tests = sum(!is.na(p)),
#                                             p05 = sum(p < .05, na.rm = TRUE),
#                                             fdr05 = sum(fdr < .05, na.rm = TRUE))
# 
# plot_sys_sp(psdat, "delay", res_sp, "Diagnostic delay")
# plot_sys_sp(psdat, "onset", res_sp, "Age of onset")
# plot_sys_sp(psdat, "dx",    res_sp, "Age of diagnosis")


######6 system proportion and sex group/mechanism groups
library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(openxlsx)

plot_group_profile <- function(psdat, ph, grp_df, group_var, pal, grp_labels = NULL,
                               inset_xlabels = NULL, inset_pos = c(.60, .62, .995, .975),
                               n_boot = 1e4, sys_cols = NULL,
                               line_w = .6, point_size = 2.8) {
  lv <- names(pal)
  glab <- if (is.null(grp_labels)) setNames(lv, lv) else grp_labels
  systems <- if (is.null(sys_cols)) setdiff(colnames(psdat),
                                            c("pid", "sex", "delay", "onset", "dx", "n_eval", "gene", "pathway")) else sys_cols
  
  long <- psdat %>% select(pid, all_of(systems)) %>%
    pivot_longer(-pid, names_to = "system", values_to = "y") %>%
    left_join(grp_df[, c("pid", group_var)], by = "pid") %>%
    filter(!is.na(y), !is.na(.data[[group_var]])) %>%
    mutate(system = factor(system, levels = sys_order),
           grp = factor(as.character(.data[[group_var]]), levels = lv)) %>%
    filter(!is.na(grp))
  
  prop_tb <- long %>% group_by(system, grp) %>%
    summarise(n = n(), k = sum(y), prop = k / n, .groups = "drop")
  
  tests <- long %>% group_by(system) %>% group_split() %>%
    lapply(function(d) {
      m <- table(droplevels(d$grp), d$y)
      if (ncol(m) < 2 || nrow(m) < 2)
        return(data.frame(system = as.character(d$system[1]), test = NA_character_, p = NA_real_))
      if (nrow(m) == 2)
        data.frame(system = as.character(d$system[1]), test = "Fisher exact (2x2)",
                   p = fisher.test(m)$p.value)
      else
        data.frame(system = as.character(d$system[1]),
                   test = sprintf("Fisher exact (%dx2, simulated)", nrow(m)),
                   p = fisher.test(m, simulate.p.value = TRUE, B = n_boot)$p.value)
    }) %>% bind_rows() %>% mutate(p_adj = p.adjust(p, "BH"))
  
  sys_tab <- prop_tb %>% mutate(cell = sprintf("%d/%d (%.0f%%)", k, n, prop * 100)) %>%
    select(system, grp, cell) %>% pivot_wider(names_from = grp, values_from = cell) %>%
    left_join(tests, by = "system") %>%
    rename_with(~ unname(glab[.x]), any_of(lv)) %>%
    mutate(p = round(p, 4), p_adj = round(p_adj, 4),
           system = as.character(system)) %>%
    arrange(match(system, sys_order))
  
  bd <- ph %>% select(pid, n_sys) %>% left_join(grp_df[, c("pid", group_var)], by = "pid") %>%
    filter(!is.na(.data[[group_var]])) %>%
    mutate(grp = factor(as.character(.data[[group_var]]), levels = lv)) %>% filter(!is.na(grp))
  
  bdesc <- bd %>% group_by(grp) %>%
    summarise(n = n(), median = median(n_sys), q1 = quantile(n_sys, .25),
              q3 = quantile(n_sys, .75), .groups = "drop") %>%
    mutate(group = unname(glab[as.character(grp)])) %>% select(-grp)
  
  if (length(lv) == 2) {
    w <- wilcox.test(n_sys ~ grp, data = bd, exact = FALSE)
    btest <- data.frame(comparison = paste(glab[lv[2]], "vs", glab[lv[1]]),
                        test = "Wilcoxon rank sum (unpaired)",
                        W = unname(w$statistic), p = round(w$p.value, 4), p_adj = NA_real_)
    bover <- NULL
    p_box <- ifelse(w$p.value < .001, "P<0.001", sprintf("P=%.2f", w$p.value))
  } else {
    btest <- do.call(rbind, lapply(combn(lv, 2, simplify = FALSE), function(g) {
      x <- bd$n_sys[bd$grp == g[1]]; y <- bd$n_sys[bd$grp == g[2]]
      w <- tryCatch(wilcox.test(x, y, exact = FALSE), error = function(e) NULL)
      data.frame(comparison = paste(glab[g[1]], "vs", glab[g[2]]), n1 = length(x), n2 = length(y),
                 median1 = median(x), median2 = median(y), test = "Wilcoxon rank sum (unpaired)",
                 W = if (is.null(w)) NA_real_ else unname(w$statistic),
                 p = if (is.null(w)) NA_real_ else w$p.value)
    })) %>% mutate(p = round(p, 4), p_adj = round(p.adjust(p, "BH"), 4))
    kw <- kruskal.test(n_sys ~ grp, data = bd)
    bover <- data.frame(test = "Kruskal-Wallis", statistic = unname(kw$statistic),
                        df = unname(kw$parameter), p = round(kw$p.value, 4))
    p_box <- ifelse(kw$p.value < .001, "P<0.001", sprintf("P=%.2f", kw$p.value))
  }
  
  if (is.null(inset_xlabels)) inset_xlabels <- abbreviate(unname(glab[lv]), minlength = 4)
  
  lab <- prop_tb %>% distinct(system) %>% left_join(tests, by = "system") %>%
    mutate(system = factor(as.character(system), levels = sys_order),
           sig = !is.na(p) & p < .05,
           lab = ifelse(is.na(p), "", sprintf("P=%.2f%s", p, ifelse(p_adj < .05, " *", ""))))
  
  p_dumb <- ggplot(prop_tb, aes(prop * 100, system)) +
    geom_line(aes(group = system), colour = "grey70", linewidth = line_w) +
    geom_point(aes(fill = grp), shape = 21, size = point_size, colour = "grey25", stroke = .3) +
    geom_text(data = lab, aes(x = -6, y = system, label = lab, colour = sig),
              hjust = 1, size = 2, inherit.aes = FALSE, show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "#BB0021", `FALSE` = "black"), guide = "none") +
    scale_fill_manual(values = pal, labels = unname(glab[lv]), name = NULL) +
    guides(fill = guide_legend(nrow = 1)) +
    scale_x_continuous(limits = c(-40, 100), breaks = seq(0, 100, 20), expand = c(0, 0)) +
    theme_classic() +
    theme(axis.text = element_text(colour = "black"), axis.text.y = element_text(size = 7),
          axis.line = element_line(colour = "black"), legend.position = "top",
          legend.key.width = unit(.5, "cm"), legend.text = element_text(size = 5),
          plot.margin = margin(6, 6, 6, 6)) +
    labs(x = "Proportion involved (%)", y = NULL)
  
  p_inset <- ggplot(bd, aes(grp, n_sys)) +
    geom_boxplot(aes(fill = grp), width = .55, outlier.shape = NA, colour = "grey25", linewidth = .3) +
    geom_jitter(width = .1, size = .8, colour = "grey20", alpha = .55) +
    scale_fill_manual(values = pal, guide = "none") +
    scale_x_discrete(labels = inset_xlabels) +
    scale_y_continuous(expand = expansion(mult = c(.05, .18))) +
    annotate("text", x = length(lv), y = Inf, hjust = 1.15, vjust = 1.4, size = 2, label = p_box) +
    theme_classic(base_size = 6) +
    theme(axis.text = element_text(colour = "black", size = 5),
          axis.title = element_text(size = 6),
          axis.line = element_line(colour = "black", linewidth = .3),
          plot.background = element_rect(fill = "white", colour = "grey60", linewidth = .3),
          plot.margin = margin(3, 5, 3, 3)) +
    labs(x = NULL, y = "No. systems")
  
  p_all <- p_dumb + inset_element(p_inset, left = inset_pos[1], bottom = inset_pos[2],
                                  right = inset_pos[3], top = inset_pos[4])
  
  sheets <- list(sys = sys_tab, burden_desc = bdesc, burden_test = btest)
  if (!is.null(bover)) sheets$burden_overall <- bover
  list(plot = p_all, sheets = sheets)
}

write_sheets <- function(res_list, path) {
  if (file.exists(path)) file.remove(path)
  wb <- createWorkbook()
  for (pfx in names(res_list)) for (nm in names(res_list[[pfx]]$sheets)) {
    sn <- paste0(pfx, "_", nm)
    addWorksheet(wb, sn)
    writeData(wb, sn, as.data.frame(res_list[[pfx]]$sheets[[nm]]))
  }
  saveWorkbook(wb, path, overwrite = TRUE)
}

##### inputs
meta3 <- metainfo %>%
  transmute(pid = as.character(ID), gene, pathway,
            mechanism = factor(tolower(trimws(mechanism)),
                               levels = c("deficiency", "gain-of-function", "haploinsufficiency"))) %>%
  distinct(pid, .keep_all = TRUE)

grp_sex  <- ph %>% select(pid, sex)
grp_mech <- ph %>% select(pid) %>%
  left_join(meta3 %>% select(pid, mechanism), by = "pid")

##### run
res_sex <- plot_group_profile(psdat, ph, grp_sex, "sex",
                              pal = c("Male" = "#6699CC", "Female" = "#86C7B4"),
                              line_w = .55, point_size = 2.98)

res_mech <- plot_group_profile(psdat, ph, grp_mech, "mechanism",
                               pal = c("deficiency" = "#6699CC", "gain-of-function" = "#FEC260", "haploinsufficiency" = "#AF478A"),
                               grp_labels = c("deficiency" = "Deficiency", "gain-of-function" = "Gain-of-function",
                                              "haploinsufficiency" = "Haploinsufficiency"),
                               inset_xlabels = c("Def", "GoF", "Haplo"),
                               line_w = .55, point_size = 2.98)

out <- "E:/Cohort PPT/JIA/code/pheno_group_tests.xlsx"
write_sheets(list(sex = res_sex, mech = res_mech), out)

res_sex$sheets$sys
res_mech$sheets$sys
res_mech$sheets$burden_desc
res_mech$sheets$burden_test
res_mech$sheets$burden_overall
res_sex$plot|res_mech$plot



