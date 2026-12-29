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
prop_bar$data$Positive_n/prop_bar$data$Evaluated_n
round(prop_bar$data$Positive_n/prop_bar$data$Evaluated_n,4)
rh <- function(x, n = 4) { s <- 10^n; floor(x * s + 0.5) / s }
rh(prop_bar$data$Positive_n/prop_bar$data$Evaluated_n)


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

######(3)评估同一个系统在不同组别之间受累的均一程度(mean) 以及相差水平(range 极差)
load("E://Cohort PPT//JIA//code//Phenotype_prop.Rdata")
plot_sys_consistency <- function(dat, dispersion = c("range", "iqr", "sd", "cv"),
                                 size = 2.6, edge = 0.8, color = "#6699CC",
                                 border = TRUE, border_col = "black",
                                 panel_border = TRUE, panel_col = "black", panel_w = .4,
                                 mean_cut = NULL, disp_cut = NULL, cuts = TRUE,
                                 label = TRUE, label_size = 2.2,
                                 xlab = "Mean positivity across pathway groups (%)",
                                 ylab = NULL) {
  
  dispersion <- match.arg(dispersion)
  
  tab <- dat %>%
    dplyr::filter(Evaluated_n > 0, !is.na(Percentage)) %>%
    dplyr::group_by(System) %>%
    dplyr::summarise(mean_pct = mean(Percentage),
                     min_pct  = min(Percentage),
                     max_pct  = max(Percentage),
                     q1       = quantile(Percentage, .25),
                     q3       = quantile(Percentage, .75),
                     sd_pct   = sd(Percentage),
                     n_groups = dplyr::n(),
                     n_min    = min(Evaluated_n),
                     pcts     = list(Percentage), .groups = "drop") %>%
    dplyr::mutate(range_v = max_pct - min_pct,
                  iqr_v   = q3 - q1,
                  sd_v    = sd_pct,
                  cv_v    = ifelse(mean_pct > 0, sd_pct / mean_pct, NA_real_),
                  disp    = switch(dispersion, range = range_v, iqr = iqr_v,
                                   sd = sd_v, cv = cv_v))
  
  if (is.null(mean_cut)) mean_cut <- mean(tab$mean_pct, na.rm = TRUE)
  if (is.null(disp_cut)) disp_cut <- mean(tab$disp,   na.rm = TRUE)
  
  tab$n_high  <- vapply(tab$pcts, function(x) sum(x >= mean_cut), 0)
  tab$pattern <- dplyr::case_when(tab$disp >= disp_cut ~ "mixed",
                                  tab$mean_pct >= mean_cut ~ "uniformly high",
                                  TRUE ~ "uniformly low")
  tab <- tab[order(-tab$mean_pct), ]
  
  ylab <- if (is.null(ylab)) switch(dispersion,
                                    range = "Range across groups (pp)",
                                    iqr   = "IQR across groups (pp)",
                                    sd    = "SD across groups (pp)",
                                    cv    = "CV across groups")
  
  p <- ggplot(tab, aes(mean_pct, disp))
  if (border) {
    p <- p +
      geom_point(size = size + edge, shape = 16, colour = border_col) +
      geom_point(size = size, shape = 16, colour = color)
  } else {
    p <- p + geom_point(size = size, shape = 16, colour = color)
  }
  if (label) p <- p + ggrepel::geom_text_repel(aes(label = System),
                                               size = label_size, max.overlaps = 20)
  if (cuts) p <- p +
    geom_vline(xintercept = mean_cut, linetype = "dashed", colour = "grey55", linewidth = .3) +
    geom_hline(yintercept = disp_cut, linetype = "dashed", colour = "grey55", linewidth = .3)
  
  th <- theme_classic() +
    theme(axis.text = element_text(colour = "black", size = 8),
          axis.title = element_text(colour = "black"))
  
  if (panel_border) {
    th <- th + theme(panel.border = element_rect(colour = panel_col, fill = NA,
                                                 linewidth = panel_w),
                     axis.line = element_blank())
  } else {
    th <- th + theme(axis.line = element_line(colour = "black"))
  }
  
  list(plot = p + th, tab = tab[, setdiff(names(tab), "pcts")],
       mean_cut = mean_cut, disp_cut = disp_cut)
}

# res_range <- plot_sys_consistency(pheno_by_pathway, dispersion = "range",
#                                   size = 2.6, edge = 0.8, color = "#6699CC",
#                                   border = TRUE, border_col = "black",
#                                   panel_border = TRUE, panel_col = "black", panel_w = 0.4,
#                                   mean_cut = NULL, disp_cut = NULL, cuts = TRUE,
#                                   label = TRUE, label_size = 2.2,
#                                   xlab = "Mean positivity across pathway groups (%)",
#                                   ylab = "Range across groups (pp)")
# 
# res_iqr <- plot_sys_consistency(pheno_by_pathway, dispersion = "iqr",
#                                 size = 2.6, edge = 0.8, color = "#6699CC",
#                                 border = TRUE, border_col = "black",
#                                 panel_border = TRUE, panel_col = "black", panel_w = 0.4,
#                                 mean_cut = NULL, disp_cut = NULL, cuts = TRUE,
#                                 label = TRUE, label_size = 2.2,
#                                 xlab = "Mean positivity across pathway groups (%)",
#                                 ylab = "IQR across groups (pp)")

res_sd <- plot_sys_consistency(pheno_by_pathway, dispersion = "sd",
                               size = 4.6, edge = 0.5, color = "#B5BBE3",
                               border = TRUE, border_col = "black",
                               panel_border = TRUE, panel_col = "black", panel_w = 0.5,
                               mean_cut = NULL, disp_cut = NULL, cuts = TRUE,
                               label = TRUE, label_size = 2.2,
                               xlab = "Mean positivity across pathway groups (%)",
                               ylab = "SD across groups (pp)")# dashed line were determined by the mean value of axis-index
res_sd
sprintf("%.2f", res_sd$tab$mean_pct)
sprintf("%.2f", res_sd$ta$sd_pct)


###because of round reason,checked it again
library(openxlsx); library(dplyr)

rh <- function(x, n = 2) { s <- 10^n; floor(x * s + 0.5) / s }

clinidata <- read.xlsx("E:\\Cohort PPT\\JIA\\code\\Clinical data.xlsx")
metainfo  <- read.xlsx("E:\\Cohort PPT\\JIA\\0903_Clean case.xlsx")
metainfo  <- metainfo[!metainfo$ID %in% c("P3", "P16", "P28"), ]

stopifnot(identical(as.character(as.matrix(clinidata[2, 3:35])), metainfo$gene))

y1 <- as.data.frame(t(data.frame(c("category", "pathway", metainfo$pathway))))
colnames(y1) <- colnames(clinidata)
clinidata2 <- rbind(clinidata, y1)
rownames(clinidata2)[nrow(clinidata2)] <- nrow(clinidata2)

sys_list <- unique(grep("ystem", unique(clinidata2$Number), value = TRUE))
pt_cols  <- grep("^P\\d+$", colnames(clinidata2), value = TRUE)

Count_prop <- function(sysdata, sys_list, pt_cols) {
  sub <- sysdata[sysdata$Number %in% sys_list, c("Number", pt_cols)]
  build <- function(flag) {
    m <- t(vapply(pt_cols, function(pt) {
      v <- sub[[pt]]
      keep <- !is.na(v) & flag(v)
      as.integer(sys_list %in% sub$Number[keep])
    }, integer(length(sys_list))))
    dimnames(m) <- list(pt_cols, sys_list)
    m
  }
  exist <- build(function(v) v == "yes")
  eval  <- build(function(v) v != "not available")
  prop <- data.frame(System = sys_list,
                     Positive_n = colSums(exist),
                     Evaluated_n = colSums(eval))
  prop$Percentage_raw <- prop$Positive_n / prop$Evaluated_n * 100
  prop$Percentage <- rh(prop$Percentage_raw, 2)
  list(prop = prop, exist = exist, eval = eval)
}

overall <- Count_prop(clinidata2, sys_list, pt_cols)
pheno_prop <- overall$prop

pt_pathway <- setNames(unlist(clinidata2[nrow(clinidata2), pt_cols]), pt_cols)
pathways <- unique(pt_pathway)
pathways <- pathways[!is.na(pathways) & trimws(pathways) != ""]

pheno_by_pathway <- do.call(rbind, lapply(pathways, function(pw) {
  pts <- names(pt_pathway)[!is.na(pt_pathway) & pt_pathway == pw]
  cp <- Count_prop(clinidata2, sys_list, intersect(pt_cols, pts))
  cbind(Pathway = pw, cp$prop, n_patients = length(pts))
}))
rownames(pheno_by_pathway) <- NULL
print(pheno_by_pathway, digits = 4)

chk <- pheno_by_pathway
chk$Pct_round <- round(chk$Percentage_raw, 2)
cat("\n-- rows changed by half-up rounding --\n")
print(chk[chk$Pct_round != chk$Percentage,
          c("Pathway", "System", "Positive_n", "Evaluated_n", "Pct_round", "Percentage")])

cat("\n-- mean and SD across pathways (on raw percentages) --\n")
sys_sum <- pheno_by_pathway %>%
  filter(Evaluated_n > 0, !is.na(Percentage_raw)) %>%
  group_by(System) %>%
  summarise(n_groups = n(), mean_pct = mean(Percentage_raw),
            sd_pct = sd(Percentage_raw), .groups = "drop") %>%
  arrange(desc(mean_pct))

print(as.data.frame(sys_sum), digits = 10)

write.xlsx(as.data.frame(sys_sum),file="E://Cohort PPT//JIA//code//1229_检查MeanSD系统散点图.xlsx")

####revised mean sd scatter plot 和前面一样的
plot_sys_consistency <- function(dat, dispersion = c("range", "iqr", "sd", "cv"),
                                 size = 2.6, edge = 0.8, color = "#6699CC",
                                 border = TRUE, border_col = "black",
                                 panel_border = TRUE, panel_col = "black", panel_w = .4,
                                 mean_cut = NULL, disp_cut = NULL, cuts = TRUE,
                                 label = TRUE, label_size = 2.2,
                                 xlab = "Mean positivity across pathway groups (%)",
                                 ylab = NULL) {
  
  dispersion <- match.arg(dispersion)
  
  pct <- if ("Percentage_raw" %in% names(dat)) dat$Percentage_raw else dat$Percentage
  dat$pct_use <- pct
  
  tab <- dat %>%
    dplyr::filter(Evaluated_n > 0, !is.na(pct_use)) %>%
    dplyr::group_by(System) %>%
    dplyr::summarise(mean_pct = mean(pct_use),
                     min_pct  = min(pct_use),
                     max_pct  = max(pct_use),
                     q1       = quantile(pct_use, .25),
                     q3       = quantile(pct_use, .75),
                     sd_pct   = sd(pct_use),
                     n_groups = dplyr::n(),
                     n_min    = min(Evaluated_n),
                     pcts     = list(pct_use), .groups = "drop") %>%
    dplyr::mutate(range_v = max_pct - min_pct,
                  iqr_v   = q3 - q1,
                  sd_v    = sd_pct,
                  cv_v    = ifelse(mean_pct > 0, sd_pct / mean_pct, NA_real_),
                  disp    = switch(dispersion, range = range_v, iqr = iqr_v,
                                   sd = sd_v, cv = cv_v))
  
  if (is.null(mean_cut)) mean_cut <- mean(tab$mean_pct, na.rm = TRUE)
  if (is.null(disp_cut)) disp_cut <- mean(tab$disp,   na.rm = TRUE)
  
  tab$n_high  <- vapply(tab$pcts, function(x) sum(x >= mean_cut), 0)
  tab$pattern <- dplyr::case_when(tab$disp >= disp_cut ~ "mixed",
                                  tab$mean_pct >= mean_cut ~ "uniformly high",
                                  TRUE ~ "uniformly low")
  tab <- tab[order(-tab$mean_pct), ]
  
  ylab <- if (is.null(ylab)) switch(dispersion,
                                    range = "Range across groups (pp)",
                                    iqr   = "IQR across groups (pp)",
                                    sd    = "SD across groups (pp)",
                                    cv    = "CV across groups")
  
  p <- ggplot(tab, aes(mean_pct, disp))
  if (border) {
    p <- p +
      geom_point(size = size + edge, shape = 16, colour = border_col) +
      geom_point(size = size, shape = 16, colour = color)
  } else {
    p <- p + geom_point(size = size, shape = 16, colour = color)
  }
  if (label) p <- p + ggrepel::geom_text_repel(aes(label = System),
                                               size = label_size, max.overlaps = 20)
  if (cuts) p <- p +
    geom_vline(xintercept = mean_cut, linetype = "dashed", colour = "grey55", linewidth = .3) +
    geom_hline(yintercept = disp_cut, linetype = "dashed", colour = "grey55", linewidth = .3)
  
  th <- theme_classic() +
    theme(axis.text = element_text(colour = "black", size = 8),
          axis.title = element_text(colour = "black"))
  
  if (panel_border) {
    th <- th + theme(panel.border = element_rect(colour = panel_col, fill = NA,
                                                 linewidth = panel_w),
                     axis.line = element_blank())
  } else {
    th <- th + theme(axis.line = element_line(colour = "black"))
  }
  
  list(plot = p + th, tab = tab[, setdiff(names(tab), "pcts")],
       mean_cut = mean_cut, disp_cut = disp_cut)
}

res_sd <- plot_sys_consistency(pheno_by_pathway, dispersion = "sd")
res_sd$tab %>% filter(System == "Growth and musculoskeletal system") %>%
  select(mean_pct, sd_pct, n_groups, n_min) %>% print(digits = 8)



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
  features_prop<-rbind(features_prop,c(as.character(as.matrix(sysdata[i,1:2])),round(ratio,4),present,total))
}
colnames(features_prop)<-c("sys","fea","ratio","yes_n","total_n")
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
rh <- function(x, n = 4) { s <- 10^n; floor(x * s + 0.5) / s }
features_prop$ratio<-rh(as.numeric(features_prop$yes_n)/as.numeric(features_prop$total_n))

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


###1207 revised heatmap (group by gene), color by proportion not bi-value
library(tidyr)
library(ggplot2)
library(pheatmap)
library(gtable)
library(grid)

build_prop_list <- function(metainfo, sysdata) {
  genes <- unique(metainfo$gene)
  do.call(rbind, lapply(genes, function(index_g) {
    pats <- intersect(metainfo[metainfo$gene == index_g, "ID"], colnames(sysdata))
    if (length(pats) == 0) {
      return(data.frame(gene = index_g, Number = sysdata$Number,
                        Number_ID = sysdata$Number_ID, k = 0, n = 0, prop = NA,
                        stringsAsFactors = FALSE))
    }
    d <- sysdata[, c("Number", "Number_ID", pats), drop = FALSE]
    vals <- as.matrix(d[, pats, drop = FALSE])
    k <- rowSums(vals == "yes", na.rm = TRUE)
    n <- rowSums(vals == "yes" | vals == "no", na.rm = TRUE)
    data.frame(gene = index_g, Number = d$Number, Number_ID = d$Number_ID,
               k = k, n = n, prop = ifelse(n > 0, k / n, NA),
               stringsAsFactors = FALSE)
  }))
}

plot_pheno_heatmap <- function(syslist, metainfo, sysdata, sys_order, ann_colors,
                               color_present = "#BB0021", color_zero = "white",
                               color_na = "grey85", border_color = "white",
                               cellheight = 12, cellwidth = 12) {
  gene_ord <- c("NOD2", "TNFAIP3",
                "LPIN2", "NLRP3", "PSTPIP1", "MVK",
                "ADA2", "ELF4",
                "LACC1", "RAC2",
                "TNFRSF1A", "XIAP",
                "COPA", "SOCS1", "UNC93B1")
  pw_order <- c("NFKB", "Inflammasome", "Uncategoried",
                "Immune metabolism", "IECD", "interferon")
  pw_pal <- c("NFKB" = "#B3D1E7", "Inflammasome" = "#6699CC",
              "Uncategoried" = "#EBB1A4", "Immune metabolism" = "#847AB3",
              "IECD" = "#FEC260", "interferon" = "#EC706E")
  pw_map <- c("NFKB" = "NFKB", "Inflammasome" = "Inflammasome",
              "Uncategoried" = "Uncategoried", "Immune metabolism" = "Immune metabolism",
              "IECD" = "IECD", "Cell death" = "IECD",
              "interferon" = "interferon", "Interferon" = "interferon",
              "Interferon regulation" = "interferon")
  mat <- syslist %>% select(gene, Number_ID, prop) %>%
    pivot_wider(names_from = Number_ID, values_from = prop) %>%
    tibble::column_to_rownames("gene") %>% as.matrix()
  lab_mat <- syslist %>% mutate(lab = ifelse(n > 0 & k > 0, paste0(k, "/", n), "")) %>%
    select(gene, Number_ID, lab) %>%
    pivot_wider(names_from = Number_ID, values_from = lab) %>%
    tibble::column_to_rownames("gene") %>% as.matrix()
  row_anno <- metainfo %>% select(gene, inheritance, exp, pathway, mechanism) %>%
    distinct(gene, .keep_all = TRUE) %>% tibble::column_to_rownames("gene")
  col_anno <- sysdata[, c("Number_ID", "Number")] %>%
    distinct(Number_ID, .keep_all = TRUE) %>% tibble::column_to_rownames("Number_ID")
  row_anno$pathway <- factor(pw_map[as.character(row_anno$pathway)], levels = pw_order)
  gene_ord <- intersect(gene_ord, intersect(rownames(row_anno), rownames(mat)))
  row_anno <- row_anno[gene_ord, , drop = FALSE]
  mat <- mat[gene_ord, , drop = FALSE]
  lab_mat <- lab_mat[gene_ord, , drop = FALSE]
  common_cols <- intersect(colnames(mat), rownames(col_anno))
  mat <- mat[, common_cols, drop = FALSE]
  lab_mat <- lab_mat[, common_cols, drop = FALSE]
  col_anno <- col_anno[common_cols, , drop = FALSE]
  keep <- colSums(mat > 0, na.rm = TRUE) > 0
  mat <- mat[, keep, drop = FALSE]; lab_mat <- lab_mat[, keep, drop = FALSE]
  col_anno <- col_anno[colnames(mat), , drop = FALSE]
  gaps_row <- cumsum(table(row_anno$pathway)); gaps_row <- gaps_row[-length(gaps_row)]
  col_anno$Number <- factor(col_anno$Number, levels = sys_order)
  col_anno <- col_anno[order(col_anno$Number), , drop = FALSE]
  mat <- mat[, rownames(col_anno), drop = FALSE]
  lab_mat <- lab_mat[, rownames(col_anno), drop = FALSE]
  gaps_col <- cumsum(table(col_anno$Number)[table(col_anno$Number) > 0])
  gaps_col <- gaps_col[-length(gaps_col)]
  ann_colors$pathway <- pw_pal[pw_order]
  ann_colors$inheritance <- ann_colors$inheritance[
    intersect(names(ann_colors$inheritance), levels(factor(row_anno$inheritance)))]
  ann_colors$exp <- ann_colors$exp[
    intersect(names(ann_colors$exp), levels(factor(row_anno$exp)))]
  ann_colors$mechanism <- ann_colors$mechanism[
    intersect(names(ann_colors$mechanism), levels(factor(row_anno$mechanism)))]
  ann_colors$Number <- ann_colors$Number[
    intersect(names(ann_colors$Number), sys_order)]
  remove_anno_border <- function(p) {
    lay <- p$gtable$layout
    for (i in seq_len(nrow(lay))) {
      if (grepl("annotation", lay$name[i])) {
        g <- p$gtable$grobs[[i]]
        if (inherits(g, "rect")) { g$gp$col <- NA; p$gtable$grobs[[i]] <- g }
        if (!is.null(g$children)) {
          for (k in seq_along(g$children)) {
            if (inherits(g$children[[k]], "rect")) g$children[[k]]$gp$col <- NA
          }
        }
      }
    }
    p
  }
  common <- list(color = colorRampPalette(c(color_zero, color_present))(100),
                 annotation_row = row_anno, annotation_col = col_anno,
                 annotation_colors = ann_colors, border_color = border_color,
                 na_col = color_na, fontsize_row = 9, fontsize_col = 7,
                 cellheight = cellheight, cellwidth = cellwidth, legend = TRUE,
                 display_numbers = lab_mat, number_color = "black",
                 fontsize_number = 6, legend_breaks = seq(0, 1, 0.25),
                 legend_labels = c("0", "0.25", "0.5", "0.75", "1"))
  p1 <- do.call(pheatmap, c(list(mat = mat, cluster_cols = TRUE, cluster_rows = FALSE,
                                 gaps_row = gaps_row), common))
  p2 <- do.call(pheatmap, c(list(mat = mat, cluster_cols = FALSE, cluster_rows = FALSE,
                                 gaps_row = gaps_row, gaps_col = gaps_col), common))
  p3 <- do.call(pheatmap, c(list(mat = mat, cluster_cols = FALSE, cluster_rows = TRUE,
                                 gaps_col = gaps_col), common))
  p1 <- remove_anno_border(p1); p2 <- remove_anno_border(p2); p3 <- remove_anno_border(p3)
  prop_tab <- syslist %>% filter(n > 0) %>%
    select(gene, Number, Number_ID, k, n, prop) %>%
    arrange(factor(gene, levels = gene_ord), factor(Number, levels = sys_order))
  stack_tab <- syslist %>% filter(n > 0) %>%
    group_by(gene, Number) %>% summarise(n = sum(prop > 0), .groups = "drop") %>%
    group_by(gene) %>% mutate(total = sum(n), prop = n / total) %>% ungroup()
  stack_tab$Number <- factor(stack_tab$Number, levels = sys_order)
  stack_tab <- stack_tab %>% arrange(gene, Number) %>%
    group_by(gene) %>% mutate(rk = rank(-prop, ties.method = "first")) %>% ungroup()
  stack_tab$gene <- factor(stack_tab$gene, levels = rev(gene_ord))
  mk_stack <- function(show_y = FALSE, show_legend = FALSE) {
    ggplot(stack_tab, aes(prop, gene, fill = Number)) +
      geom_col(width = 0.9, colour = "white", linewidth = 0.3,
               position = position_stack(reverse = TRUE)) +
      geom_text(aes(label = ifelse(rk <= 3, sprintf("%.2f", prop * 100), "")),
                position = position_stack(vjust = 0.5, reverse = TRUE),
                size = 1.5, colour = "black") +
      scale_fill_manual(values = ann_colors$Number, drop = FALSE) +
      scale_x_continuous(expand = c(0, 0), labels = scales::percent) +
      labs(x = "Proportion", y = NULL) +
      theme_classic() +
      theme(axis.text.y = if (show_y) element_text(size = 9, colour = "black") else element_blank(),
            axis.ticks.y = element_blank(), axis.line.y = element_blank(),
            axis.text.x = element_text(size = 7, colour = "black"),
            axis.title.x = element_text(size = 8, colour = "black"),
            legend.position = if (show_legend) "right" else "none",
            plot.margin = margin(0, 0, 0, 0))
  }
  p_stack <- mk_stack(FALSE, FALSE)
  p_stack_standalone <- mk_stack(TRUE, TRUE)
  mat_pos <- p2$gtable$layout[grep("matrix", p2$gtable$layout$name)[1], ]
  gt <- gtable_add_cols(p2$gtable, unit(3, "cm"), pos = mat_pos$r)
  gt <- gtable_add_grob(gt, ggplotGrob(p_stack), t = mat_pos$t, b = mat_pos$b,
                        l = mat_pos$r + 1, r = mat_pos$r + 1, name = "stack")
  p2$gtable <- gt
  list(cluster_col = p1, block = p2, combined = p2, cluster_row = p3,
       stack_plot = p_stack_standalone, prop_tab = prop_tab, stack_tab = stack_tab)
}

syslist <- build_prop_list(metainfo, sysdata)
res <- plot_pheno_heatmap(syslist, metainfo, sysdata, sys_order, ann_colors,
                          color_present = "#BB0021", color_zero = "white",
                          color_na = "grey85", border_color = "white",
                          cellheight = 12, cellwidth = 12)
res$combined

res2 <- plot_pheno_heatmap(syslist, metainfo, sysdata, sys_order, ann_colors,
                          color_present = "#BB0021", color_zero = "gray90",
                          color_na = "grey45", border_color = "white",
                          cellheight = 12, cellwidth = 12)
res2$combined

res2$stack_tab# 这个是右边堆叠图 就是数一数格子总数 例如NOD2 是18格 每个系统的比例 就是各个系统的格子数/18
res2$prop_tab#这个是每个表型特征 按照基因分组得到的数据 就是和附图的对应 比如说ADA2有4个患者 3个有关节炎 那么各自就是3/4

###热图之后的补充分析
###1 add entropy and Gini-index value to estimate the variance of system involvement
###(1) 计算每个基因中 各个系统受累的异质性 混乱程度  using this
idx <- res2$stack_tab %>% group_by(gene) %>%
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

library(patchwork)
(p1 | p2) / (p3 | p4)

###(2) 计算每个基因中 各个表型受累的异质性 混乱程度 最后决定只保留系统的 不然结果不一致 不好说了
# idx_pheno <- res2$prop_tab %>% group_by(gene) %>%
#   mutate(w = prop / sum(prop)) %>%
#   summarise(k = n(), n_pos = sum(prop > 0),
#             H  = -sum(ifelse(w > 0, w * log(w), 0)),
#             Hn = H / log(k),
#             GS = 1 - sum(w^2),
#             GSn = GS / (1 - 1/k)) %>%
#   arrange(desc(H))
# 
# p1 <- plot_lolli(idx_pheno, "H",  size = 3.5, color = "#6699CC", width = .6, xlab = "Phenotype Shannon entropy (H)")
# p2 <- plot_lolli(idx_pheno, "Hn", size = 5.5, color = "#6699CC", width = .75, xlab = "Phenotype normalized entropy (Hn)", xmax = 1)
# p3 <- plot_lolli(idx_pheno, "GS",  size = 3.5, color = "#EC706E", width = .6, xlab = "Phenotype Gini-Simpson (GS)")
# p4 <- plot_lolli(idx_pheno, "GSn", size = 3.5, color = "#F1BAAB", width = .6, xlab = "Phenotype normalized Gini-Simpson (GSn)", xmax = 1)
# (p1 | p2) / (p3 | p4)


###(3)将第一步 按照数格子的方法的熵值 与后面使用热图的proptab计算的  分开看各个系统比例的均值与标准差气泡图拼在一起
# library(ggplot2)
# library(dplyr)
# library(patchwork)
# library(grid)
# 
# plot_entropy_bubble <- function(sys_feat, idx,
#                                 sys_lev = sys_order,
#                                 gene_lev = NULL,
#                                 fill_cols = c("#375093", "#E8EDF1", "#DF6C63"),
#                                 size_max = 7, lolli_size = 5.5, lolli_width = .75,
#                                 lolli_fill = "#6699CC", stem = "gray80",
#                                 pt_edge = "grey25", pt_stroke = .3,
#                                 widths = c(.38, 0.55),
#                                 show_bubble_y = FALSE,
#                                 x_size = 7, y_size = 9,
#                                 size_name = "SD of positivity",
#                                 fill_name = "Mean positivity",
#                                 xlab = "Normalized entropy (Hn)", xmax = 1) {
#   
#   if (is.null(gene_lev)) {
#     gene_lev <- as.character(idx$gene)[order(idx$H)]
#     gene_lev <- c(gene_lev, setdiff(as.character(sys_feat$gene), gene_lev))
#   }
#   
#   p_lolli <- ggplot(idx, aes(x = Hn, y = factor(gene, levels = gene_lev))) +
#     geom_segment(aes(x = 0, xend = Hn, yend = gene),
#                  colour = stem, linewidth = lolli_width) +
#     geom_point(shape = 21, size = lolli_size, fill = lolli_fill,
#                colour = "black", stroke = .3) +
#     scale_x_continuous(expand = expansion(mult = c(0, .05)), limits = c(0, xmax)) +
#     labs(x = xlab, y = NULL) +
#     theme_classic() +
#     theme(axis.text.y = element_text(colour = "black", size = y_size),
#           axis.text.x = element_text(colour = "black", size = 7),
#           axis.title.x = element_text(colour = "black", size = 8),
#           axis.line = element_line(colour = "black"),
#           axis.ticks.y = element_blank())
#   
#   p_bub <- ggplot(sys_feat,
#                   aes(x = factor(Number, levels = sys_lev),
#                       y = factor(gene,  levels = gene_lev))) +
#     geom_point(aes(size = sd_prop, fill = mean_prop), shape = 21,
#                colour = pt_edge, stroke = pt_stroke) +
#     scale_size_area(max_size = size_max, name = size_name) +
#     scale_fill_gradientn(colours = fill_cols, limits = c(0, 1), name = fill_name) +
#     labs(x = NULL, y = NULL) +
#     theme_classic() +
#     theme(axis.text.x = element_text(angle = 45, hjust = 1,
#                                      colour = "black", size = x_size),
#           axis.text.y = if (show_bubble_y) element_text(colour = "black", size = y_size) else element_blank(),
#           axis.ticks.y = element_blank(),
#           axis.title = element_blank(),
#           panel.border = element_rect(colour = "black", fill = NA, linewidth = .4),
#           axis.line = element_blank(),
#           plot.margin = margin(5.5, 5.5, 5.5, 2, "pt"))
#   
#   p <- (p_lolli | p_bub) +
#     plot_layout(widths = widths, heights = 1, guides = "collect")
#   
#   p <- p & theme(legend.position = "top",
#                  legend.direction = "horizontal",
#                  legend.box = "horizontal",
#                  legend.title = element_text(size = 8),
#                  legend.text  = element_text(size = 7),
#                  legend.key.size = unit(.35, "cm"),
#                  legend.margin = margin(0, 0, 0, 0),
#                  legend.box.margin = margin(0, 0, 2, 0))
#   
#   list(plot = p, gene_lev = gene_lev)
# }
# 
# res_eb <- plot_entropy_bubble(sys_feat, idx)
# res_eb$plot

library(ggplot2); library(dplyr); library(patchwork); library(grid)

# sys_feat: gene x system, mean/SD of feature-level positivity
sys_feat <- res2$prop_tab %>%
  dplyr::filter(!is.na(prop)) %>%
  dplyr::group_by(gene, Number) %>%
  dplyr::summarise(K         = dplyr::n(),
                   mean_prop = mean(prop),
                   sd_prop   = stats::sd(prop),
                   min_prop  = min(prop),
                   max_prop  = max(prop),
                   n_min     = min(n), .groups = "drop")

# idx: system-level Shannon / Gini entropy per gene
idx <- res2$stack_tab %>%
  dplyr::group_by(gene) %>%
  dplyr::mutate(p = prop / sum(prop), chk = sum(prop)) %>%
  dplyr::summarise(k = 12, n_pos = sum(n), chk = first(chk),
                   H   = -sum(ifelse(p > 0, p * log(p), 0)),
                   Hn  = H / log(k),
                   GS  = 1 - sum(p^2),
                   GSn = GS / (1 - 1/k)) %>%
  dplyr::arrange(desc(H))

plot_entropy_bubble <- function(sys_feat, idx,
                                sys_lev = sys_order,
                                gene_lev = NULL,
                                fill_cols = c("#375093", "#E8EDF1", "#DF6C63"),
                                size_max = 7, lolli_size = 5.5, lolli_width = .75,
                                lolli_fill = "#6699CC", stem = "gray80",
                                pt_edge = "grey25", pt_stroke = .3,
                                widths = c(.38, 0.55),
                                show_bubble_y = FALSE,
                                x_size = 7, y_size = 9,
                                size_name = "SD of positivity",
                                fill_name = "Mean positivity",
                                xlab = "Normalized entropy (Hn)", xmax = 1) {
  if (is.null(gene_lev)) {
    gene_lev <- as.character(idx$gene)[order(idx$H)]
    gene_lev <- c(gene_lev, setdiff(as.character(sys_feat$gene), gene_lev))
  }
  p_lolli <- ggplot(idx, aes(x = Hn, y = factor(gene, levels = gene_lev))) +
    geom_segment(aes(x = 0, xend = Hn, yend = gene), colour = stem, linewidth = lolli_width) +
    geom_point(shape = 21, size = lolli_size, fill = lolli_fill, colour = "black", stroke = .3) +
    scale_x_continuous(expand = expansion(mult = c(0, .05)), limits = c(0, xmax)) +
    labs(x = xlab, y = NULL) +
    theme_classic() +
    theme(axis.text.y = element_text(colour = "black", size = y_size),
          axis.text.x = element_text(colour = "black", size = 7),
          axis.title.x = element_text(colour = "black", size = 8),
          axis.line = element_line(colour = "black"),
          axis.ticks.y = element_blank())
  p_bub <- ggplot(sys_feat, aes(x = factor(Number, levels = sys_lev), y = factor(gene, levels = gene_lev))) +
    geom_point(aes(size = sd_prop, fill = mean_prop), shape = 21, colour = pt_edge, stroke = pt_stroke) +
    scale_size_area(max_size = size_max, name = size_name) +
    scale_fill_gradientn(colours = fill_cols, limits = c(0, 1), name = fill_name) +
    labs(x = NULL, y = NULL) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, colour = "black", size = x_size),
          axis.text.y = if (show_bubble_y) element_text(colour = "black", size = y_size) else element_blank(),
          axis.ticks.y = element_blank(), axis.title = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = .4),
          axis.line = element_blank(),
          plot.margin = margin(5.5, 5.5, 5.5, 2, "pt"))
  p <- (p_lolli | p_bub) + plot_layout(widths = widths, heights = 1, guides = "collect")
  p <- p & theme(legend.position = "top", legend.direction = "horizontal", legend.box = "horizontal",
                 legend.title = element_text(size = 8), legend.text = element_text(size = 7),
                 legend.key.size = unit(.35, "cm"), legend.margin = margin(0, 0, 0, 0),
                 legend.box.margin = margin(0, 0, 2, 0))
  list(plot = p, gene_lev = gene_lev)
}

res_eb <- plot_entropy_bubble(sys_feat, idx)
res_eb$plot



###2 add bar plot or bubble plot for pheatmap features, estimating the mean prop and sd value (using  prop_tab)
library(ggplot2)
library(dplyr)

feat_stat <- res2$prop_tab %>%
  dplyr::filter(!is.na(prop)) %>%
  dplyr::group_by(Number_ID, Number) %>%
  dplyr::summarise(n_gene    = dplyr::n(),
                   mean_prop = mean(prop),
                   sd_prop   = stats::sd(prop),
                   min_prop  = min(prop),
                   max_prop  = max(prop),
                   n_min     = min(n), .groups = "drop")

gt <- res2$combined$gtable
gi <- match("col_names", gt$layout$name)
g  <- gt$grobs[[gi]]
feat_lev <- if (inherits(g, "text")) g$label else
  unlist(lapply(g$children, function(z) z$label))
feat_lev <- gsub("\n", "", as.character(feat_lev), fixed = TRUE)

feat_stat <- feat_stat[as.character(feat_stat$Number_ID) %in% feat_lev, ]
feat_stat$Number_ID <- factor(feat_stat$Number_ID, levels = feat_lev)
feat_stat <- feat_stat[order(feat_stat$Number_ID), ]

stopifnot(identical(as.character(feat_stat$Number_ID), feat_lev))
#"#007ABA", "#F7F7F7", "#BB0021"
#"#375093", "#E8EDF1", "#DF6C63""#6699CC"
plot_feat_hetero <- function(dat, type = c("bubble", "bar"),
                             min_gene = 3, size_max = 6, bar_width = .7,
                             fill_cols = c("#847AB3", "#F7F7F7", "#EC706E"),
                             pt_edge = "grey25", pt_stroke = .3,
                             bar_edge = "grey25", bar_stroke = .3,
                             x_size = 4, y_size = 8,
                             size_name = "SD across genotypes",
                             fill_name = "Mean positivity") {
  
  type <- match.arg(type)
  tab <- dat %>%
    dplyr::filter(!is.na(mean_prop), !is.na(sd_prop), n_gene >= min_gene)
  tab <- tab[order(tab$Number_ID), ]
  sd_max <- max(tab$sd_prop, na.rm = TRUE)
  
  if (type == "bubble") {
    p <- ggplot(tab, aes(Number_ID, 0)) +
      geom_point(aes(size = sd_prop, fill = mean_prop), shape = 21,
                 colour = pt_edge, stroke = pt_stroke) +
      scale_size_area(max_size = size_max, name = size_name) +
      scale_y_continuous(limits = c(-1, 1), breaks = NULL) +
      labs(x = NULL, y = NULL)
  } else {
    p <- ggplot(tab, aes(Number_ID, sd_prop)) +
      geom_col(aes(fill = mean_prop), width = bar_width,
               colour = bar_edge, linewidth = bar_stroke) +
      scale_y_continuous(limits = c(0, sd_max * 1.08),
                         expand = expansion(mult = c(0, .02))) +
      labs(x = NULL, y = size_name)
  }
  
  list(plot = p +
         scale_fill_gradientn(colours = fill_cols, limits = c(0, 1),
                              name = fill_name) +
         theme_classic() +
         theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5,
                                          colour = "black", size = x_size),
               axis.text.y  = element_text(colour = "black", size = y_size),
               axis.title   = element_text(colour = "black", size = 8),
               panel.border = element_rect(colour = "black", fill = NA,
                                           linewidth = .4),
               axis.line    = element_blank(),
               panel.background  = element_blank(),
               plot.background   = element_blank(),
               legend.background = element_blank(),
               legend.key        = element_blank(),
               legend.box.background = element_blank()),
       tab = tab)
}

res_bub <- plot_feat_hetero(feat_stat, type = "bubble")
res_bar <- plot_feat_hetero(feat_stat, type = "bar")

res_bub$plot
res_bar$plot
write.xlsx(res_bar$tab,file="E:\\Cohort PPT\\JIA\\code\\热图开头的mean_sd 柱状图数据.xlsx")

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




###adding analysis
##(1) add fisher test for system and gene groups
library(furrr)
library(dplyr)
mat <- res_pat$mat
sys_of <- setNames(as.character(res_pat$feature_order$system), rownames(res_pat$feature_order))

pt_sys <- sapply(split(colnames(mat), sys_of[colnames(mat)]), function(f) {
  m <- mat[, f, drop = FALSE]
  ifelse(rowSums(!is.na(m)) > 0, as.integer(rowSums(m == 1, na.rm = TRUE) > 0), NA_integer_)
})

meta_p <- data.frame(pid  = sub("_.*$", "", rownames(mat)),
                     gene = ifelse(grepl("_", rownames(mat)), sub("^.*_", "", rownames(mat)), NA_character_),
                     stringsAsFactors = FALSE) %>%
  left_join(metainfo %>% transmute(pid = as.character(ID), pathway), by = "pid")

fisher_tab <- function(group, rest, level, label) {
  do.call(rbind, lapply(colnames(pt_sys), function(s) {
    y  <- pt_sys[, s]
    a  <- sum(y == 1 & group, na.rm = TRUE); b <- sum(y == 0 & group, na.rm = TRUE)
    cc <- sum(y == 1 & rest,  na.rm = TRUE); d <- sum(y == 0 & rest,  na.rm = TRUE)
    if (a + b < 2 || cc + d < 2 || a + cc == 0 || b + d == 0) return(NULL)
    p <- fisher.test(matrix(c(a, b, cc, d), 2, byrow = TRUE))$p.value
    data.frame(level = level, group = label, system = s, a = a, b = b, c = cc, d = d,
               n_grp = a + b, n_rest = cc + d, grp_rate = a/(a + b), rest_rate = cc/(cc + d),
               or = (a + .5)*(d + .5)/((b + .5)*(cc + .5)), p = p)
  }))
}

gene_f <- meta_p %>% filter(!is.na(gene)) %>% distinct(gene) %>% pull(gene) %>%
  map_dfr(~ fisher_tab(meta_p$gene %in% .x, !(meta_p$gene %in% .x), "gene", .x))

pw_f <- meta_p %>% filter(!is.na(pathway)) %>% distinct(pathway) %>% pull(pathway) %>%
  map_dfr(~ fisher_tab(meta_p$pathway %in% .x, !(meta_p$pathway %in% .x), "pathway", .x))

gene_pw_f <- meta_p %>% filter(!is.na(gene), !is.na(pathway)) %>% distinct(gene, pathway) %>%
  pmap_dfr(function(gene, pathway) {
    inpw <- meta_p$pathway == pathway & !is.na(meta_p$pathway)
    fisher_tab(meta_p$gene == gene, inpw & meta_p$gene != gene, "gene_within_pathway", gene)
  })

assoc <- bind_rows(gene_f, pw_f, gene_pw_f) %>%
  group_by(level) %>% mutate(p_adj = p.adjust(p, "BH")) %>% ungroup() %>%
  mutate(system = factor(system, levels = sys_order),
         shrunk_or = pmax(pmin(log2(or), 5), -5)) %>%
  arrange(level, p)

plot_assoc <- function(df, title = NULL) {
  ord <- df %>% group_by(group) %>% summarise(m = min(p), .groups = "drop") %>% arrange(desc(m)) %>% pull(group)
  df %>% mutate(group = factor(group, levels = ord)) %>%
    ggplot(aes(system, group)) +
    geom_point(aes(size = -log10(p), fill = shrunk_or), shape = 21, colour = "grey30", stroke = .3) +
    geom_text(data = subset(df, p_adj < .05), aes(label = "*"), vjust = -1.15, size = 2.8) +
    scale_fill_gradient2(low = "#375093", mid = "white", high = "#DF6C63", midpoint = 0, name = "log2(OR)") +
    scale_size_continuous(range = c(1, 7), name = "-log10(P)") +
    scale_x_discrete(expand = expansion(add = .06)) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, colour = "black"),
          axis.text.y = element_text(colour = "black"),
          axis.line = element_line(colour = "black"),
          legend.position = "right") +
    labs(x = NULL, y = NULL, title = title)
}

plot_assoc(filter(assoc, level == "pathway"), "Pathway level")
plot_assoc(filter(assoc, level == "gene"), "Gene level")
plot_assoc(filter(assoc, level == "gene_within_pathway"), "Gene within pathway")

assoc %>% arrange(p) %>% head(20)

##(2) the trend between systems and age (onset or delay)
##### 1 age variables
clin <- read.xlsx("E:/Cohort PPT/JIA/code/Clinical data.xlsx", colNames = TRUE)
clin$Number_ID <- trimws(clin$Number_ID)
pc <- grep("^P\\d+$", colnames(clin), value = TRUE)
pc <- pc[order(as.integer(sub("^P", "", pc)))]

lab_onset <- grep("^Age of onset", unique(clin$Number_ID), value = TRUE)[1]
lab_dx    <- grep("^Age of diagn", unique(clin$Number_ID), value = TRUE)[1]

grow <- function(lab) {
  i <- match(trimws(lab), clin$Number_ID)
  if (is.na(i)) return(rep(NA_character_, length(pc)))
  as.character(unlist(clin[i, pc]))
}
tonum <- function(v) suppressWarnings(as.numeric(gsub("[^0-9.]", "", v)))

clinp <- data.frame(pid = pc,
                    sex = ifelse(grepl("^m", grow("Sex"), ignore.case = TRUE), "Male",
                                 ifelse(grepl("^f", grow("Sex"), ignore.case = TRUE), "Female", NA)),
                    onset = tonum(grow(lab_onset)),
                    dx    = tonum(grow(lab_dx)))

# ##### 2 patient burden
ph <- data.frame(pid    = sub("_.*$", "", rownames(pt_sys)),
                 n_sys  = rowSums(pt_sys == 1, na.rm = TRUE),
                 n_eval = rowSums(!is.na(pt_sys))) %>%
  left_join(clinp, by = "pid") %>%
  mutate(delay = pmax(dx - onset, 0)) %>%
  left_join(meta_p, by = "pid")

ph %>% summarise(n = n(), n_eval6 = sum(n_eval >= 6, na.rm = TRUE),
                 has_delay = sum(!is.na(delay)), has_onset = sum(!is.na(onset)),
                 has_sex = sum(!is.na(sex)))

# ##### 3 delay bins
ph2 <- ph %>% filter(n_eval >= 6, !is.na(delay), !is.na(sex)) %>%
  mutate(bin = cut(delay, c(0, .25, 1, 3, 5, Inf), right = FALSE, include.lowest = TRUE,
                   labels = c("<=0.25y", "0.25-1y", "1-3y", "3-5y", ">=5y"))) %>%
  filter(!is.na(bin))

ph2 %>% group_by(bin) %>% summarise(n = n(), med = median(n_sys),
                                    q1 = quantile(n_sys, .25), q3 = quantile(n_sys, .75), .groups = "drop")

kruskal.test(n_sys ~ bin, data = ph2)
cor.test(as.integer(ph2$bin), ph2$n_sys, method = "spearman", exact = FALSE)
cor.test(ph$delay, ph$n_sys, method = "spearman", exact = FALSE)
cor.test(ph$onset, ph$n_sys, method = "spearman", exact = FALSE)
summary(lm(n_sys ~ onset + sex + n_eval, data = ph))

# ##### 4 plots
delay_pal <- c("<=0.25y" = "#F7F7F7", "0.25-1y" = "#FFEFC1", "1-3y" = "#FEC260",
               "3-5y" = "#F1BAAB", ">=5y" = "#EC706E")

p_delay <- ggplot(ph2, aes(bin, n_sys)) +
  geom_boxplot(aes(fill = bin), width = .6, outlier.shape = NA, colour = "grey25", linewidth = .4) +
  geom_jitter(width = .12, size = 1.2, colour = "grey20", alpha = .6) +
  scale_fill_manual(values = delay_pal, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(.02, .06))) +
  theme_classic() +
  theme(axis.text = element_text(colour = "black"), axis.text.x = element_text(angle = 45, hjust = 1),
        axis.line = element_line(colour = "black")) +
  labs(x = "Diagnostic delay", y = "Number of involved systems")

p_onset <- ggplot(ph, aes(onset, n_sys)) +
  geom_point(aes(colour = sex), size = 1.6, alpha = .8) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "#DF5734", fill = "#F1BAAB", alpha = .35) +
  scale_colour_manual(values = c("Male" = "#6699CC", "Female" = "#86C7B4"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(.02, .02))) +
  scale_y_continuous(expand = expansion(mult = c(.02, .06))) +
  theme_classic() +
  theme(axis.text = element_text(colour = "black"), axis.line = element_line(colour = "black")) +
  labs(x = "Age of onset (year)", y = "Number of involved systems")

p_delay
p_onset


# ##(3) spearman corrlation scatter
# ##### 5 per-system spearman
psdat <- as.data.frame(pt_sys) %>%
  mutate(pid = sub("_.*$", "", rownames(pt_sys))) %>%
  left_join(ph[, c("pid", "delay", "onset", "dx", "sex", "n_eval")], by = "pid")

fit_sys_sp <- function(dat, xvar) {
  do.call(rbind, lapply(setdiff(colnames(pt_sys), "pid"), function(s) {
    y <- dat[[s]]; x <- dat[[xvar]]
    ok <- !is.na(y) & !is.na(x)
    base <- data.frame(exposure = xvar, system = s, n = sum(ok), events = sum(y[ok] == 1))
    if (sum(ok) < 5 || length(unique(y[ok])) < 2) return(cbind(base, rho = NA_real_, p = NA_real_))
    ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
    cbind(base, rho = unname(ct$estimate), p = ct$p.value)
  }))
}

res_sp <- lapply(c("delay", "onset", "dx"), function(v) fit_sys_sp(psdat, v)) %>%
  bind_rows() %>% group_by(exposure) %>% mutate(fdr = p.adjust(p, "BH")) %>% ungroup() %>%
  mutate(system = factor(system, levels = sys_order))

plot_sys_sp <- function(dat, xvar, res, xlab_txt = xvar) {
  long <- dat %>% select(pid, all_of(xvar), all_of(setdiff(colnames(pt_sys), "pid"))) %>%
    pivot_longer(-c(pid, all_of(xvar)), names_to = "system", values_to = "y") %>%
    filter(!is.na(y), !is.na(.data[[xvar]])) %>%
    mutate(system = factor(system, levels = sys_order))

  lab <- res %>% filter(exposure == xvar) %>%
    mutate(system = factor(system, levels = sys_order),
           lab = ifelse(is.na(p), "n too few",
                        sprintf("rho=%.2f\nP=%.3f%s", rho, p, ifelse(fdr < .05, " *", ""))),
           col = ifelse(!is.na(p) & p < .05, "#BB0021", "black"))

  ggplot(long, aes(.data[[xvar]], y)) +
    geom_jitter(height = .05, width = 0, size = .7, alpha = .45, colour = "grey35") +
    geom_smooth(method = "loess", span = .9, se = TRUE, formula = y ~ x,
                colour = "#DF5734", fill = "#F1BAAB", alpha = .3, linewidth = .7) +
    geom_text(data = lab, aes(x = -Inf, y = 1.16, label = lab, colour = col),
              hjust = -0.05, vjust = 1, size = 1.9, lineheight = .9, inherit.aes = FALSE) +
    scale_colour_identity() +
    facet_wrap(~system, ncol = 4) +
    scale_y_continuous(breaks = c(0, 1), limits = c(-.15, 1.2), expand = c(0, 0)) +
    theme_classic() +
    theme(axis.text = element_text(colour = "black", size = 6),
          axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text = element_text(size = 6), strip.background = element_blank(),
          axis.line = element_line(colour = "black"), legend.position = "none") +
    labs(x = xlab_txt, y = "System involved (0/1)")
}

res_sp %>% filter(!is.na(p), p < 0.1) %>% print(width = Inf)
res_sp %>% group_by(exposure) %>% summarise(tests = sum(!is.na(p)),
                                            p05 = sum(p < .05, na.rm = TRUE),
                                            fdr05 = sum(fdr < .05, na.rm = TRUE))

plot_sys_sp(psdat, "delay", res_sp, "Diagnostic delay")
plot_sys_sp(psdat, "onset", res_sp, "Age of onset")
plot_sys_sp(psdat, "dx",    res_sp, "Age of diagnosis")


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



