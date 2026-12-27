###treatment analysis
## 8-10 non-response, 4-7 partial response; 0-3 complete response


######1 effective drug count (proportion )
####(1) 四个阶段一起绘图 使用有效药物列 展示最频繁使用的有效药物 不区分基因
library(ggplot2)
library(openxlsx)
treat <- read.xlsx("E:\\Cohort PPT\\JIA\\code\\treatment data.xlsx")
# eff <- treat$Effective.Medications.During.Treatment
# all_effdrugs <- c()
# for(i in 1:length(eff)){
#   all_effdrugs <- c(all_effdrugs, trimws(unlist(strsplit(eff[i], split = ","))))
# }
# all_effdrugs <- all_effdrugs[!all_effdrugs %in% "no"]
# sort(round(table(all_effdrugs)/(sum(table(all_effdrugs))),3),decreasing = T)

eff <- treat$Effective.Medications.During.Treatment
all_effdrugs <- c()
for (i in seq_along(eff)) {
  parts <- trimws(gsub("&#10;|[\r\n]", "", unlist(strsplit(eff[i], ","))))
  all_effdrugs <- c(all_effdrugs, parts)
}
all_effdrugs <- all_effdrugs[!all_effdrugs %in% c("no", "")]
sort(round(table(all_effdrugs) / sum(table(all_effdrugs)), 3), decreasing = TRUE)



drug_class <- list("Antibiotics" = c("Penicillin", "Cephalosporins", "Carbapenems", "Macrolides", "Quinolones", "Glycopeptides"),
  "Non steroidal Anti-Inflammatory Drugs (NSAIDs)" = c("Ibuprofen", "Naproxen", "Diclofenac", "Indomethacin", "Celecoxib"),
  "Glucocorticoids" = c("Prednisolone", "Methylprednisolone", "Dexamethasone"),
  "Conventional synthetic DMARDs (csDMARDs)" = c("Methotrexate (MTX)", "Sulfasalazine", "Cyclosporine", "Azathioprine", "Cyclophosphamide", "Hydroxychloroquine (HCQ)", "Mycophenolate mofetil (MMF)"),
  "Anti-TNF" = c("Etanercept", "Adalimumab", "Infliximab", "Golimumab"),
  "Anti-IL-1" = c("Anakinra", "Canakinumab", "Firsekibart"),
  "Anti-IL-6" = c("Tocilizumab"),
  "B-cell targeted therapy" = c("Rituximab", "Belimumab"),
  "JAK inhibitors" = c("Tofacitinib", "Baricitinib", "Ruxolitinib", "Upadacitinib"),
  "Colchicine" = "Colchicine",
  "Immunomodulators" = "Thalidomide",
  "Others" = c("Intravenous immunoglobulin", "Growth hormone", "Vitamin D", "Furosemide", "Plasma exchange", "Antibiotics"))


map_df <- data.frame(drug = unlist(drug_class, use.names = FALSE), class = rep(names(drug_class), lengths(drug_class)))
eff_tab <- as.data.frame(table(all_effdrugs), stringsAsFactors = FALSE)
colnames(eff_tab) <- c("drug", "n")
eff_tab$class <- map_df$class[match(eff_tab$drug, map_df$drug)]
eff_tab$drug_prop <- round(eff_tab$n / sum(eff_tab$n), 4)
class_n <- tapply(eff_tab$n, eff_tab$class, sum)
eff_tab$class_prop <- round(class_n[eff_tab$class] / sum(eff_tab$n), 4)
eff_tab <- eff_tab[order(eff_tab$n, decreasing = TRUE), ]
eff_tab

library(ggplot2)
plot_drug_bar <- function(data, drug_class = NULL, bar_width = 0.7, color = "#6699CC") {
  if (is.data.frame(data)) df <- data.frame(drug = as.character(data[[1]]), n = as.numeric(data[[2]]), stringsAsFactors = FALSE)
  else if (!is.null(names(data))) df <- data.frame(drug = names(data), n = as.numeric(data), stringsAsFactors = FALSE)
  else { df <- as.data.frame(table(data), stringsAsFactors = FALSE); colnames(df) <- c("drug", "n") }
  df <- df[df$drug != "no" & df$n > 0, ]
  if (is.data.frame(data) && ncol(data) >= 3) df$class <- as.character(data[[3]])
  else if (!is.null(drug_class)) df$class <- rep(names(drug_class), lengths(drug_class))[match(df$drug, unlist(drug_class, use.names = FALSE))]
  if (any(is.na(df$class))) stop("unmapped drugs found")
  df$pct <- round(df$n / sum(df$n) * 100, 2)
  class_n <- tapply(df$n, df$class, sum)
  class_pct <- round(class_n / sum(df$n) * 100, 2)
  df$class_pct <- class_pct[df$class]
  
  df_d <- df[order(df$n, decreasing = TRUE), ]
  df_d$drug_v <- factor(df_d$drug, levels = df_d$drug)
  df_d$drug_h <- factor(df_d$drug, levels = rev(df_d$drug))
  p_v <- ggplot(df_d, aes(x = drug_v, y = pct)) +
    geom_col(width = bar_width, fill = color) +
    geom_text(aes(label = pct), vjust = -0.5, size = 3) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
    labs(x = NULL, y = "Proportion (%)") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 7),
          axis.text.y = element_text(color = "black", size = 7),
          axis.ticks = element_line(color = "black"),
          axis.line = element_line(color = "black"))
  p_h <- ggplot(df_d, aes(x = pct, y = drug_h)) +
    geom_col(width = bar_width, fill = color) +
    geom_text(aes(label = pct), hjust = -0.15, size = 3) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
    labs(x = "Proportion (%)", y = NULL) +
    theme_classic() +
    theme(axis.text.x = element_text(color = "black", size = 7),
          axis.text.y = element_text(color = "black", size = 7),
          axis.ticks = element_line(color = "black"),
          axis.line = element_line(color = "black"))
  
  class_df <- data.frame(class = names(class_n), n = as.numeric(class_n), stringsAsFactors = FALSE)
  class_df$pct <- round(class_df$n / sum(class_df$n) * 100, 2)
  class_df$class <- factor(class_df$class, levels = class_df$class[order(class_df$n, decreasing = TRUE)])
  p_pie <- ggplot(class_df, aes(x = "", y = n, fill = class)) +
    geom_bar(stat = "identity", width = 1) +
    geom_text(aes(label = paste0(pct, "%")), position = position_stack(vjust = 0.5), size = 3) +
    coord_polar(theta = "y") +
    labs(x = NULL, y = NULL) +
    theme_classic() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
          legend.title = element_blank())
  
  df_f <- df[order(df$class_pct, df$n, decreasing = TRUE), ]
  df_f$class_f <- factor(df_f$class, levels = unique(df_f$class))
  df_f$drug_fv <- factor(df_f$drug, levels = unique(df_f$drug))
  df_f$drug_fh <- factor(df_f$drug, levels = unlist(lapply(unique(df_f$class), function(cl) rev(df_f$drug[df_f$class == cl])), use.names = FALSE))
  p_fv <- ggplot(df_f, aes(x = drug_fv, y = pct)) +
    geom_col(width = bar_width, fill = color) +
    geom_text(aes(label = pct), vjust = -0.5, size = 2.5) +
    facet_grid(. ~ class_f, scales = "free_x", space = "free_x") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
    labs(x = NULL, y = "Proportion (%)") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 7),
          axis.text.y = element_text(color = "black", size = 7),
          axis.ticks = element_line(color = "black"),
          axis.line = element_line(color = "black"),
          strip.background = element_blank(),
          strip.text = element_text(color = "black", size = 8))
  p_fh <- ggplot(df_f, aes(x = pct, y = drug_fh)) +
    geom_col(width = bar_width, fill = color) +
    geom_text(aes(label = pct), hjust = -0.15, size = 2.5) +
    facet_grid(class_f ~ ., scales = "free_y", space = "free_y") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
    labs(x = "Proportion (%)", y = NULL) +
    theme_classic() +
    theme(axis.text.x = element_text(color = "black", size = 7),
          axis.text.y = element_text(color = "black", size = 7),
          axis.ticks = element_line(color = "black"),
          axis.line = element_line(color = "black"),
          strip.background = element_blank(),
          strip.text = element_text(color = "black", size = 8))
  list(vertical = p_v, horizontal = p_h, pie = p_pie, facet_v = p_fv, facet_h = p_fh)
}

res <- plot_drug_bar(eff_tab, bar_width = 0.6, color = "#6699CC")
res$vertical      
res$horizontal   
res$pie           
res$facet_v       
res$facet_h
View(eff_tab)

####check
library(openxlsx)

rh <- function(x, n = 4) { s <- 10^n; floor(x * s + 0.5) / s }

treat <- read.xlsx("E:\\Cohort PPT\\JIA\\code\\treatment data.xlsx")

eff <- trimws(unlist(strsplit(treat$Effective.Medications.During.Treatment, ",")))
eff <- eff[!tolower(eff) %in% c("no", "na", "")]
eff <- sub(";", ",", eff)

drug_class <- list(
  "Antibiotics" = c("Penicillin","Cephalosporins","Carbapenems","Macrolides","Quinolones","Glycopeptides"),
  "NSAIDs" = c("Ibuprofen","Naproxen","Diclofenac","Indomethacin","Celecoxib"),
  "Glucocorticoids" = c("Prednisone","Prednisolone","Methylprednisolone","Dexamethasone","Hydrocortisone"),
  "csDMARDs" = c("Methotrexate (MTX)","Sulfasalazine","Cyclosporine","Azathioprine","Cyclophosphamide","Hydroxychloroquine (HCQ)","Mycophenolate mofetil (MMF)"),
  "Anti-TNF" = c("Etanercept","Adalimumab","Infliximab","Golimumab"),
  "Anti-IL-1" = c("Anakinra","Canakinumab","Firsekibart"),
  "Anti-IL-6" = c("Tocilizumab"),
  "B-cell targeted" = c("Rituximab","Belimumab"),
  "JAK inhibitors" = c("Tofacitinib","Baricitinib","Ruxolitinib","Upadacitinib"),
  "Colchicine" = "Colchicine",
  "Immunomodulators" = "Thalidomide",
  "Others" = c("Antibiotics","Intravenous immunoglobulin","Growth hormone","Vitamin D","Furosemide","Plasma exchange","Antibiotics (unspecified)")
)

map_df <- data.frame(drug = unlist(drug_class, use.names = FALSE),
                     class = rep(names(drug_class), lengths(drug_class)),
                     stringsAsFactors = FALSE)

print(map_df$drug[duplicated(map_df$drug)])

tab <- as.data.frame(table(eff), stringsAsFactors = FALSE)
colnames(tab) <- c("drug","n")
tab$class <- map_df$class[match(tab$drug, map_df$drug)]

print(tab[is.na(tab$class), , drop = FALSE])
print(sum(tab$n))

tab$pct_raw <- tab$n / sum(tab$n) * 100
tab$pct_chk <- rh(tab$pct_raw, 4)
tab$pct_txt <- rh(tab$pct_raw, 2)

cls <- aggregate(n ~ class, tab, sum)
cls$pct_raw <- cls$n / sum(tab$n) * 100
cls$pct_chk <- rh(cls$pct_raw, 4)
cls$pct_txt <- rh(cls$pct_raw, 2)

tab <- tab[order(-tab$n), c("drug","class","n","pct_raw","pct_chk","pct_txt")]
cls <- cls[order(-cls$n), c("class","n","pct_raw","pct_chk","pct_txt")]
print(tab, digits = 12, row.names = FALSE)
print(cls, digits = 12, row.names = FALSE)
View(tab)
View(cls)

#######1227 adding check data code for part (2) and (3)
library(openxlsx); library(dplyr); library(ggplot2); library(patchwork)
rh <- function(x, n = 4) { s <- 10^n; floor(x * s + 0.5) / s }
##### shared setup
treat <- read.xlsx("E:\\Cohort PPT\\JIA\\code\\treatment data.xlsx", check.names = FALSE)
meta <- read.xlsx("E:\\Cohort PPT\\JIA\\0903_Clean case.xlsx")
colnames(treat) <- make.names(colnames(treat)); colnames(meta) <- make.names(colnames(meta))
stages <- c("Before genetic diagnosis","Maximum disease activity","Max response","Last follow-up")
gene_order <- c("NOD2","TNFAIP3","LPIN2","NLRP3","PSTPIP1","MVK","ADA2","ELF4","LACC1","RAC2","TNFRSF1A","XIAP","COPA","SOCS1","UNC93B1")
pathway_order <- c("Inflammasome","NFKB","Interferon regulation","Immune metabolism","IECD","Uncategoried")
invalid <- c("unused","no","unknown","yes","")
drug_class <- list(
  "Glucocorticoids" = c("Prednisone","Prednisolone","Methylprednisolone","Dexamethasone","Hydrocortisone"),
  "csDMARDs" = c("Methotrexate (MTX)","Sulfasalazine","Cyclosporine","Azathioprine","Cyclophosphamide","Hydroxychloroquine (HCQ)","Mycophenolate mofetil (MMF)"),
  "Anti-TNF" = c("Etanercept","Adalimumab","Infliximab","Golimumab"),
  "Anti-IL-1" = c("Anakinra","Canakinumab","Firsekibart"),
  "Anti-IL-6" = "Tocilizumab",
  "Others" = c("Intravenous immunoglobulin","Growth hormone","Vitamin D","Furosemide","Plasma exchange","Antibiotics"),
  "Colchicine" = "Colchicine",
  "Immunomodulators" = "Thalidomide",
  "JAKi" = c("Tofacitinib","Baricitinib","Ruxolitinib","Upadacitinib"),
  "B-cell targeted therapy" = c("Rituximab","Belimumab"),
  "NSAIDs" = c("Ibuprofen","Naproxen","Diclofenac","Indomethacin","Celecoxib"),
  "Antibiotic agents" = c("Penicillin","Cephalosporins","Carbapenems","Macrolides","Quinolones","Glycopeptides"))
map_df <- data.frame(drug = unlist(drug_class, use.names = FALSE), class = rep(names(drug_class), lengths(drug_class)), stringsAsFactors = FALSE)
map_df$key <- tolower(trimws(map_df$drug))
class_levels <- names(drug_class)
tar_cls <- c("Anti-TNF","Anti-IL-1","Anti-IL-6","JAKi","B-cell targeted therapy")

##### parse effective drugs, clean before split
eff_col <- grep("Effective", colnames(treat), value = TRUE)[1]
d <- treat[treat$Stage %in% stages, ]
d$Number <- trimws(as.character(d$Number))
d$gene <- toupper(trimws(meta$gene[match(d$Number, meta$ID)]))
d$pathway <- meta$pathway[match(d$Number, meta$ID)]
d$raw_eff <- gsub("&#10;|[\r\n]", "", d[[eff_col]])
d$raw_eff <- gsub(";", ",", d$raw_eff, fixed = TRUE)
rows <- list(); bad <- character(0); seen <- character(0)
for (i in seq_len(nrow(d))) {
  v <- d$raw_eff[i]
  if (is.na(v) || trimws(v) %in% invalid) next
  for (pt in strsplit(v, ",|、")[[1]]) {
    dg <- trimws(pt)
    if (dg == "" || tolower(dg) %in% invalid) next
    key <- paste(d$Number[i], d$Stage[i], dg, sep = "|")
    if (key %in% seen) next
    seen <- c(seen, key)
    hit <- map_df[tolower(dg) == map_df$key, ]
    if (nrow(hit) == 0) bad <- c(bad, dg)
    cls <- if (nrow(hit) > 0) hit$class[1] else "Others"
    rows[[length(rows) + 1]] <- data.frame(Number = d$Number[i], Stage = d$Stage[i], pathway = d$pathway[i], gene = d$gene[i], drug = dg, class = cls, stringsAsFactors = FALSE)
  }
}
long <- do.call(rbind, rows)
long$Stage <- factor(long$Stage, levels = stages)

theme_hm <- function() {
  theme_classic() + theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
                          panel.spacing = unit(0.2, "lines"),
                          strip.background = element_rect(fill = "gray95", color = "black", linewidth = 0.4),
                          strip.text = element_text(color = "black", size = 8, face = "bold"),
                          axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 6),
                          axis.text.y = element_text(color = "black", size = 7),
                          axis.ticks = element_line(color = "black"), axis.line = element_line(color = "black"),
                          legend.position = "top", plot.title = element_text(color = "black", size = 9))
}

##### (2) per-stage heatmaps, count and proportion
stage_hm <- function(value = c("n","prop"), grp = c("gene","pathway"), low = "#F1BAAB", high = "#BB0021") {
  value <- match.arg(value); grp <- match.arg(grp)
  x <- long; x$grp <- x[[grp]]
  agg <- x %>% dplyr::count(Stage, grp, drug, class, name = "n") %>% dplyr::group_by(Stage, grp) %>%
    dplyr::mutate(prop = n / sum(n), lab = if (value == "n") n else sprintf("%.2f%%", rh(prop * 100, 2))) %>% dplyr::ungroup()
  g_levels <- if (grp == "gene") rev(intersect(gene_order, unique(agg$grp))) else rev(intersect(pathway_order, unique(agg$grp)))
  d_levels <- agg %>% dplyr::group_by(drug) %>% dplyr::summarise(t = sum(n), .groups = "drop") %>% dplyr::arrange(desc(t)) %>% dplyr::pull(drug)
  out <- lapply(stages, function(s) {
    a <- agg %>% dplyr::filter(Stage == s)
    a <- a %>% dplyr::mutate(grp = factor(grp, levels = g_levels), drug = factor(drug, levels = d_levels),
                             class = factor(class, levels = intersect(class_levels, unique(class))))
    fill_lab <- if (value == "n") "No. of patients" else "Within-group proportion"
    ggplot(a, aes(drug, grp, fill = .data[[value]])) +
      geom_tile(color = "white", linewidth = 0.4) +
      geom_text(aes(label = lab), size = 2, color = "black") +
      scale_fill_gradient(low = low, high = high, name = fill_lab) +
      facet_grid(. ~ class, scales = "free_x", space = "free_x") +
      labs(x = NULL, y = NULL, title = s) + theme_hm()
  })
  names(out) <- stages
  out$combined <- wrap_plots(out[stages], nrow = 1)
  out
}
stage_gene_n <- stage_hm("n", "gene")
stage_gene_p <- stage_hm("prop", "gene")
stage_gene_p$`Max response`
stage_gene_n$`Max response`

##### (2) check
stage_sum <- long %>% dplyr::count(Stage, name = "entries")
stage_drug <- long %>% dplyr::count(Stage, gene, class, drug, name = "n") %>% dplyr::group_by(Stage, gene) %>%
  dplyr::mutate(denom = sum(n), pct = rh(n / denom * 100, 2)) %>% dplyr::ungroup() %>% dplyr::arrange(Stage, gene, class, desc(n))
print(as.data.frame(stage_sum), row.names = FALSE)
print(as.data.frame(stage_drug), row.names = FALSE)

##### (3) pooled four-stage heatmaps, separate denominators for targeted and non-targeted
long$target_group <- ifelse(long$class %in% tar_cls, "Targeted agents", "Non-targeted agents")
agg3 <- long %>% dplyr::count(gene, target_group, drug, class, name = "n") %>% dplyr::group_by(gene, target_group) %>%
  dplyr::mutate(denom = sum(n), prop = n / denom) %>% dplyr::ungroup()
gene_lv <- rev(intersect(gene_order, unique(agg3$gene)))
drug_lv <- agg3 %>% dplyr::group_by(drug) %>% dplyr::summarise(t = sum(n), .groups = "drop") %>% dplyr::arrange(desc(t)) %>% dplyr::pull(drug)
pool_hm <- function(value = c("n","prop"), cls, title, low = "#F1BAAB", high = "#BB0021") {
  value <- match.arg(value)
  a <- agg3 %>% dplyr::filter(class %in% cls) %>%
    dplyr::mutate(gene = factor(gene, levels = gene_lv), drug = factor(drug, levels = drug_lv),
                  class = factor(class, levels = intersect(class_levels, unique(class))),
                  lab = if (value == "n") n else sprintf("%.2f%%", rh(prop * 100, 2)))
  lim <- if (value == "n") c(0, max(agg3$n)) else c(0, 1)
  fill_lab <- if (value == "n") "No. of entries" else "Share of entries"
  ggplot(a, aes(drug, gene, fill = .data[[value]])) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = lab), size = 2, color = "black") +
    scale_fill_gradient(low = low, high = high, limits = lim, name = fill_lab) +
    facet_grid(. ~ class, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = NULL, title = title) + theme_hm()
}
non_cls <- setdiff(class_levels, tar_cls)
p_non_n <- pool_hm("n", non_cls, "Non-targeted agents")
p_tar_n <- pool_hm("n", tar_cls, "Targeted agents")
p_non_p <- pool_hm("prop", non_cls, "Non-targeted agents")
p_tar_p <- pool_hm("prop", tar_cls, "Targeted agents")
p_count <- p_non_n / p_tar_n + plot_layout(heights = c(1, 0.75))
p_prop <- p_non_p / p_tar_p + plot_layout(heights = c(1, 0.75))

p_prop
p_count

##### (3) check
tot <- nrow(long)
gene_tab <- long %>% dplyr::count(gene, name = "entries")
class_tab <- long %>% dplyr::count(class, name = "n") %>% dplyr::mutate(denom = tot, frac = paste0(n, "/", denom), pct = rh(n / denom * 100, 2)) %>% dplyr::arrange(desc(n))
drug_all <- long %>% dplyr::count(drug, class, name = "n") %>% dplyr::mutate(denom = tot, frac = paste0(n, "/", denom), pct = rh(n / denom * 100, 2)) %>% dplyr::arrange(desc(n))
drug_tab <- long %>% dplyr::count(gene, target_group, class, drug, name = "n") %>% dplyr::group_by(gene, target_group) %>%
  dplyr::mutate(denom = sum(n), frac = paste0(n, "/", denom), pct = rh(n / denom * 100, 2)) %>% dplyr::ungroup() %>% dplyr::arrange(gene, target_group, class, desc(n))
print(tot)
print(as.data.frame(gene_tab), row.names = FALSE)
print(as.data.frame(class_tab), row.names = FALSE)
print(as.data.frame(drug_all), row.names = FALSE)
print(as.data.frame(drug_tab), row.names = FALSE)



#####adding
##### total using durgs  same method as (2) (four stages, seperately) and (3) (total 4 stages)
library(openxlsx); library(dplyr); library(ggplot2); library(patchwork)
rh <- function(x, n = 2) { s <- 10^n; floor(x * s + 0.5) / s }

treat <- read.xlsx("E:\\Cohort PPT\\JIA\\code\\treatment data.xlsx")
meta <- read.xlsx("E:\\Cohort PPT\\JIA\\0903_Clean case.xlsx")
colnames(meta) <- make.names(colnames(meta))
stages <- c("Before genetic diagnosis","Maximum disease activity","Max response","Last follow-up")
gene_order <- c("NOD2","TNFAIP3","LPIN2","NLRP3","PSTPIP1","MVK","ADA2","ELF4","LACC1","RAC2","TNFRSF1A","XIAP","COPA","SOCS1","UNC93B1")
cat_idx <- 5:17
cat_cls <- c("Antibiotic agents","NSAIDs","Glucocorticoids","csDMARDs","Anti-TNF","Anti-IL-1","Anti-IL-6","B-cell targeted therapy","JAKi","Others","Colchicine","Others","Immunomodulators")
yes_idx <- c(14, 15)
yes_drug <- c("Intravenous immunoglobulin","Colchicine")
placeholder <- "other drugs' and add it on line 19"
invalid <- c("unused","unknown","no","")
class_levels <- c("Glucocorticoids","csDMARDs","Anti-TNF","Anti-IL-1","Anti-IL-6","Others","Colchicine","Immunomodulators","JAKi","B-cell targeted therapy","NSAIDs","Antibiotic agents")
tar_cls <- c("Anti-TNF","Anti-IL-1","Anti-IL-6","JAKi","B-cell targeted therapy")
non_cls <- setdiff(class_levels, tar_cls)

##### parse structured drug columns by position
d <- treat[treat$Stage %in% stages, ]
d$Number <- trimws(as.character(d$Number))
d$gene <- toupper(trimws(meta$gene[match(d$Number, meta$ID)]))
rows <- list(); seen <- character(0)
for (i in seq_len(nrow(d))) {
  for (jj in seq_along(cat_idx)) {
    j <- cat_idx[jj]
    v <- d[[j]][i]
    if (is.null(v) || length(v) == 0 || is.na(v)) next
    v <- trimws(as.character(v))
    if (j %in% yes_idx) {
      if (v != "yes") next
      dg <- yes_drug[match(j, yes_idx)]
    } else {
      if (v %in% invalid || v == placeholder) next
      dg <- v
    }
    key <- paste(d$Number[i], d$Stage[i], dg, sep = "|")
    if (key %in% seen) next
    seen <- c(seen, key)
    rows[[length(rows) + 1]] <- data.frame(Number = d$Number[i], Stage = d$Stage[i], gene = d$gene[i], drug = dg, class = cat_cls[jj], stringsAsFactors = FALSE)
  }
}
use_long <- do.call(rbind, rows)
use_long$target_group <- ifelse(use_long$class %in% tar_cls, "Targeted agents", "Non-targeted agents")

theme_hm <- function() {
  theme_classic() + theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
                          panel.spacing = unit(0.2, "lines"),
                          strip.background = element_rect(fill = "gray95", color = "black", linewidth = 0.4),
                          strip.text = element_text(color = "black", size = 8, face = "bold"),
                          axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 6),
                          axis.text.y = element_text(color = "black", size = 7),
                          axis.ticks = element_line(color = "black"), axis.line = element_line(color = "black"),
                          legend.position = "top", plot.title = element_text(color = "black", size = 9))
}

##### pooled heatmaps across four stages, separate denominators
use_agg <- use_long %>% dplyr::count(gene, target_group, drug, class, name = "n") %>% dplyr::group_by(gene, target_group) %>%
  dplyr::mutate(denom = sum(n), prop = n / denom) %>% dplyr::ungroup()
use_gene_lv <- rev(intersect(gene_order, unique(use_agg$gene)))
use_drug_lv <- use_agg %>% dplyr::group_by(drug) %>% dplyr::summarise(t = sum(n), .groups = "drop") %>% dplyr::arrange(desc(t)) %>% dplyr::pull(drug)
use_hm <- function(value = c("n","prop"), cls, title, low = "#F1BAAB", high = "#BB0021") {
  value <- match.arg(value)
  a <- use_agg %>% dplyr::filter(class %in% cls) %>%
    dplyr::mutate(gene = factor(gene, levels = use_gene_lv), drug = factor(drug, levels = use_drug_lv),
                  class = factor(class, levels = intersect(class_levels, unique(class))),
                  lab = if (value == "n") n else sprintf("%.2f%%", rh(prop * 100, 2)))
  lim <- if (value == "n") c(0, max(use_agg$n)) else c(0, 1)
  fill_lab <- if (value == "n") "No. of entries" else "Share of entries"
  ggplot(a, aes(drug, gene, fill = .data[[value]])) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = lab), size = 2, color = "black") +
    scale_fill_gradient(low = low, high = high, limits = lim, name = fill_lab) +
    facet_grid(. ~ class, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = NULL, title = title) + theme_hm()
}
use_non_n <- use_hm("n", non_cls, "Non-targeted agents")
use_non_p <- use_hm("prop", non_cls, "Non-targeted agents")
use_tar_n <- use_hm("n", tar_cls, "Targeted agents")
use_tar_p <- use_hm("prop", tar_cls, "Targeted agents")
use_tar_p
use_tar_n


use_tot <- nrow(use_long)
use_gene_tab <- use_long %>% dplyr::count(gene, name = "entries")
use_class_tab <- use_long %>% dplyr::count(class, name = "n") %>% dplyr::mutate(denom = use_tot, frac = paste0(n, "/", denom), pct = rh(n / denom * 100, 2)) %>% dplyr::arrange(desc(n))
use_drug_tab <- use_agg %>% dplyr::mutate(frac = paste0(n, "/", denom), pct = rh(n / denom * 100, 2)) %>% dplyr::arrange(gene, target_group, class, desc(n))
print(use_tot)
print(as.data.frame(use_gene_tab), row.names = FALSE)
print(as.data.frame(use_class_tab), row.names = FALSE)
print(as.data.frame(use_drug_tab), row.names = FALSE)

##### stage heatmaps, per-stage independent denominators
##### stage heatmaps, per-stage independent denominators
use_stage_agg <- use_long %>% dplyr::mutate(Stage = factor(Stage, levels = stages)) %>%
  dplyr::count(Stage, gene, target_group, drug, class, name = "n") %>%
  dplyr::group_by(Stage, gene, target_group) %>% dplyr::mutate(denom = sum(n), prop = n / denom) %>% dplyr::ungroup()
use_stage_hm <- function(value = c("n","prop"), cls, title, low = "#F1BAAB", high = "#BB0021") {
  value <- match.arg(value)
  base <- use_stage_agg %>% dplyr::filter(class %in% cls)
  dl <- base %>% dplyr::group_by(drug) %>% dplyr::summarise(t = sum(n), .groups = "drop") %>% dplyr::arrange(desc(t)) %>% dplyr::pull(drug)
  out <- lapply(stages, function(s) {
    a <- base %>% dplyr::filter(Stage == s)
    if (nrow(a) == 0) return(ggplot() + theme_void())
    a <- a %>% dplyr::mutate(gene = factor(gene, levels = intersect(use_gene_lv, unique(gene))),
                             drug = factor(drug, levels = intersect(dl, unique(drug))),
                             class = factor(class, levels = intersect(class_levels, unique(class))),
                             lab = if (value == "n") n else sprintf("%.2f%%", rh(prop * 100, 2)))
    lim <- if (value == "n") c(0, max(base$n)) else c(0, 1)
    fill_lab <- if (value == "n") "No. of entries" else "Share of entries"
    ggplot(a, aes(drug, gene, fill = .data[[value]])) +
      geom_tile(color = "white", linewidth = 0.4) +
      geom_text(aes(label = lab), size = 2, color = "black") +
      scale_fill_gradient(low = low, high = high, limits = lim, name = fill_lab) +
      facet_grid(. ~ class, scales = "free_x", space = "free_x") +
      labs(x = NULL, y = NULL, title = paste(title, s, sep = " | ")) + theme_hm()
  })
  names(out) <- stages
  out$combined <- wrap_plots(out[stages], nrow = 1)
  out
}
use_stage_non_n <- use_stage_hm("n", non_cls, "Non-targeted")
use_stage_non_p <- use_stage_hm("prop", non_cls, "Non-targeted")
use_stage_tar_n <- use_stage_hm("n", tar_cls, "Targeted")
use_stage_tar_p <- use_stage_hm("prop", tar_cls, "Targeted")
use_stage_tar_p$`Max response`


##### stage check
use_stage_tot <- use_stage_agg %>% dplyr::count(Stage, name = "entries")
use_stage_grp <- use_stage_agg %>% dplyr::count(Stage, target_group, name = "entries")
use_stage_drug_tab <- use_stage_agg %>% dplyr::mutate(frac = paste0(n, "/", denom), pct = rh(n / denom * 100, 2)) %>%
  dplyr::arrange(Stage, target_group, gene, class, desc(n))
print(as.data.frame(use_stage_tot), row.names = FALSE)
print(as.data.frame(use_stage_grp), row.names = FALSE)
print(as.data.frame(use_stage_drug_tab), row.names = FALSE)

#####(2)使用有效药物列 区分基因 区分阶段 热图 和 bubble plot
# library(openxlsx); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
# 
# treat <- read.xlsx("E:\\Cohort PPT\\JIA\\code\\treatment data.xlsx", check.names = FALSE)
# metainfo <- read.xlsx("E:\\Cohort PPT\\JIA\\0903_Clean case.xlsx")
# colnames(treat) <- make.names(colnames(treat)); colnames(metainfo) <- make.names(colnames(metainfo))
# 
# stages <- c("Before genetic diagnosis", "Maximum disease activity", "Max response", "Last follow-up")
# pathway_order <- c("Inflammasome", "NFKB", "Interferon regulation", "Immune metabolism", "IECD", "Uncategoried")
# gene_order <- c("NOD2", "TNFAIP3", "LPIN2", "NLRP3", "PSTPIP1", "MVK", "ADA2", "ELF4",
#                 "LACC1", "RAC2", "TNFRSF1A", "XIAP", "COPA", "SOCS1", "UNC93B1")
# group_opts <- c("pathway", "gene")
# invalid_drug <- c("unused", "no", "unknown", "yes", "")
# 
# drug_class <- list(
#   "Antibiotics" = c("Penicillin", "Cephalosporins", "Carbapenems", "Macrolides", "Quinolones", "Glycopeptides"),
#   "NSAIDs" = c("Ibuprofen", "Naproxen", "Diclofenac", "Indomethacin", "Celecoxib"),
#   "Glucocorticoids" = c("Prednisolone", "Methylprednisolone", "Dexamethasone"),
#   "csDMARDs" = c("Methotrexate (MTX)", "Sulfasalazine", "Cyclosporine", "Azathioprine", "Cyclophosphamide", "Hydroxychloroquine (HCQ)", "Mycophenolate mofetil (MMF)"),
#   "Anti-TNF" = c("Etanercept", "Adalimumab", "Infliximab", "Golimumab"),
#   "Anti-IL-1" = c("Anakinra", "Canakinumab", "Firsekibart"),
#   "Anti-IL-6" = c("Tocilizumab"),
#   "B-cell" = c("Rituximab", "Belimumab"),
#   "JAKi" = c("Tofacitinib", "Baricitinib", "Ruxolitinib", "Upadacitinib"),
#   "Colchicine" = "Colchicine",
#   "Immunomodulators" = "Thalidomide",
#   "Others" = c("Intravenous immunoglobulin", "Growth hormone", "Vitamin D", "Furosemide", "Plasma exchange", "Antibiotics"))
# map_df <- data.frame(drug = unlist(drug_class, use.names = FALSE),
#                      class = rep(names(drug_class), lengths(drug_class)), stringsAsFactors = FALSE)
# map_df$key <- tolower(trimws(map_df$drug))
# 
# class_levels <- c("Glucocorticoids", "csDMARDs", "Anti-TNF", "Anti-IL-1", "Anti-IL-6",
#                   "Others", "Colchicine", "Immunomodulators", "JAKi", "B-cell", "Antibiotics", "NSAIDs")
# 
# eff_col <- grep("Effective", colnames(treat), value = TRUE)[1]
# 
# d <- treat
# d$Number <- trimws(as.character(d$Number))
# for (v in c("pathway", "gene")) d[[v]] <- metainfo[[v]][match(d$Number, metainfo$ID)]
# d$gene <- toupper(trimws(as.character(d$gene)))
# d <- d[d$Stage %in% stages, ]
# d$Stage <- factor(d$Stage, levels = stages)
# 
# rows <- list()
# for (i in seq_len(nrow(d))) {
#   eff <- d[[eff_col]][i]
#   if (is.na(eff) || trimws(as.character(eff)) %in% invalid_drug) next
#   for (pt in strsplit(as.character(eff), ",|、|;|；|\n")[[1]]) {
#     drug <- trimws(pt)
#     if (drug == "" || tolower(drug) %in% tolower(invalid_drug)) next
#     hit <- map_df[tolower(drug) == map_df$key, ]
#     cls <- if (nrow(hit) > 0) hit$class[1] else "Others"
#     rows[[length(rows) + 1]] <- data.frame(Number = d$Number[i], Stage = d$Stage[i],
#                                            pathway = d$pathway[i], gene = d$gene[i], drug = drug, class = cls, stringsAsFactors = FALSE)
#   }
# }
# long <- do.call(rbind, rows) %>% distinct(Number, Stage, drug, .keep_all = TRUE)
# 
# agg_eff <- function(group) {
#   group <- match.arg(group, group_opts)
#   x <- long
#   x$grp <- x[[group]]
#   x %>% count(Stage, pathway, grp, drug, class, name = "n") %>%
#     group_by(Stage, grp) %>% mutate(prop = n / sum(n)) %>% ungroup()
# }
# 
# grp_levels <- function(agg, group) {
#   if (group == "pathway") return(intersect(pathway_order, unique(agg$pathway)))
#   intersect(gene_order, unique(agg$grp))
# }
# 
# drug_levels <- function(agg) {
#   agg %>% group_by(drug) %>% summarise(t = sum(n), .groups = "drop") %>%
#     arrange(desc(t)) %>% pull(drug)
# }
# 
# prep_stage <- function(agg, s, group) {
#   a <- agg %>% filter(Stage == s)
#   present <- intersect(class_levels, unique(a$class))
#   lv <- grp_levels(agg, group); dl <- drug_levels(agg)
#   a$grp <- factor(a$grp, levels = intersect(lv, unique(a$grp)))
#   a$drug <- factor(a$drug, levels = rev(dl))
#   a$class <- factor(a$class, levels = present)
#   a
# }
# 
# theme_base <- function() {
#   theme_classic() + theme(
#     panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
#     panel.spacing.y = unit(0.35, "lines"),
#     strip.background = element_rect(fill = "gray95", color = "black", linewidth = 0.4),
#     strip.text = element_text(color = "black", size = 8, face = "bold"),
#     axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 7),
#     axis.text.y = element_text(color = "black", size = 7),
#     axis.ticks = element_line(color = "black"),
#     axis.line = element_line(color = "black"),
#     legend.position = "top",
#     plot.title = element_text(color = "black", size = 9))
# }
# 
# plot_bubble_by_stage <- function(group = "gene", point_col = "#6699CC", size_range = c(3, 9)) {
#   agg <- agg_eff(group)
#   n_breaks <- sort(unique(agg$n))
#   out <- lapply(stages, function(s) {
#     a <- prep_stage(agg, s, group)
#     ggplot(a, aes(x = grp, y = drug, size = n)) +
#       geom_point(shape = 21, fill = point_col, color = "black", alpha = 0.9, stroke = 0.4) +
#       scale_size_continuous(name = "No. of patients", range = size_range, breaks = n_breaks) +
#       facet_grid(class ~ ., scales = "free_y", space = "free_y", drop = TRUE) +
#       labs(x = NULL, y = NULL, title = s) +
#       theme_base()
#   })
#   names(out) <- stages
#   out$combined <- wrap_plots(out[stages], nrow = 1)
#   out
# }
# 
# plot_heatmap_by_stage <- function(group = "gene", value = c("n", "prop"),
#                                   low_col = "#EAF2F9", high_col = "#6699CC") {
#   value <- match.arg(value)
#   agg <- agg_eff(group)
#   fill_lab <- if (value == "n") "No. of patients" else "Proportion within group"
#   out <- lapply(stages, function(s) {
#     a <- agg %>% filter(Stage == s)
#     present <- intersect(class_levels, unique(a$class))
#     lv <- grp_levels(agg, group); dl <- drug_levels(agg)
#     a$grp <- factor(a$grp, levels = rev(intersect(lv, unique(a$grp))))
#     a$drug <- factor(a$drug, levels = dl)
#     a$class <- factor(a$class, levels = present)
#     lab <- if (value == "n") a$n else paste0(round(a$prop * 100, 1), "%")
#     ggplot(a, aes(x = drug, y = grp, fill = .data[[value]])) +
#       geom_tile(color = "white", linewidth = 0.4) +
#       geom_text(aes(label = lab), size = 2, color = "black") +
#       scale_fill_gradient(low = low_col, high = high_col, name = fill_lab) +
#       facet_grid(. ~ class, scales = "free_x", space = "free_x", drop = TRUE) +
#       labs(x = NULL, y = NULL, title = s) +
#       theme_base()
#   })
#   names(out) <- stages
#   out$combined <- wrap_plots(out[stages], nrow = 1)
#   out
# }
# 
# bubble_gene <- plot_bubble_by_stage("gene", point_col = "#6699CC", size_range = c(3, 9))
# bubble_gene[["Max response"]]
# bubble_gene$combined
# 
# hm_gene_n <- plot_heatmap_by_stage("gene", value = "n", low_col = "#F1BAAB", high_col = "#BB0021")
# hm_gene_n$`Maximum disease activity` | hm_gene_n$`Max response`
# hm_gene_n$`Max response`
# hm_gene_n$combined
# 
# hm_gene_prop <- plot_heatmap_by_stage("gene", value = "prop", low_col = "#FFEFC1", high_col = "#BB0021")
# hm_gene_prop$`Max response`
# 
# bubble_pathway <- plot_bubble_by_stage("pathway", point_col = "#6699CC")
# hm_pathway_n <- plot_heatmap_by_stage("pathway", value = "n", low_col = "#EAF2F9", high_col = "#6699CC")
# 
# 
# #####(3) revised as four stages, focused on effective drugs, grouped by different genes
# library(openxlsx); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
# rh <- function(x, n = 2) { s <- 10^n; floor(x * s + 0.5) / s }
# treat <- read.xlsx("E:\\Cohort PPT\\JIA\\code\\treatment data.xlsx", check.names = FALSE)
# metainfo <- read.xlsx("E:\\Cohort PPT\\JIA\\0903_Clean case.xlsx")
# colnames(treat) <- make.names(colnames(treat)); colnames(metainfo) <- make.names(colnames(metainfo))
# stages <- c("Before genetic diagnosis", "Maximum disease activity", "Max response", "Last follow-up")
# gene_order <- c("NOD2","TNFAIP3","LPIN2","NLRP3","PSTPIP1","MVK","ADA2","ELF4","LACC1","RAC2","TNFRSF1A","XIAP","COPA","SOCS1","UNC93B1")
# invalid_drug <- c("unused","no","unknown","yes","")
# drug_class <- list(
#   "Glucocorticoids" = c("Prednisone","Prednisolone","Methylprednisolone","Dexamethasone","Hydrocortisone"),
#   "csDMARDs" = c("Methotrexate (MTX)","Sulfasalazine","Cyclosporine","Azathioprine","Cyclophosphamide","Hydroxychloroquine (HCQ)","Mycophenolate mofetil (MMF)"),
#   "Anti-TNF" = c("Etanercept","Adalimumab","Infliximab","Golimumab"),
#   "Anti-IL-1" = c("Anakinra","Canakinumab","Firsekibart"),
#   "Anti-IL-6" = "Tocilizumab",
#   "Others" = c("Intravenous immunoglobulin","Growth hormone","Vitamin D","Furosemide","Plasma exchange","Antibiotics"),
#   "Colchicine" = "Colchicine",
#   "Immunomodulators" = "Thalidomide",
#   "JAKi" = c("Tofacitinib","Baricitinib","Ruxolitinib","Upadacitinib"),
#   "B-cell targeted therapy" = c("Rituximab","Belimumab"),
#   "NSAIDs" = c("Ibuprofen","Naproxen","Diclofenac","Indomethacin","Celecoxib"),
#   "Antibiotic agents" = c("Penicillin","Cephalosporins","Carbapenems","Macrolides","Quinolones","Glycopeptides"))
# map_df <- data.frame(drug = unlist(drug_class, use.names = FALSE), class = rep(names(drug_class), lengths(drug_class)), stringsAsFactors = FALSE)
# map_df$key <- tolower(trimws(map_df$drug))
# class_levels <- c("Glucocorticoids","csDMARDs","Anti-TNF","Anti-IL-1","Anti-IL-6","Others",
#                   "Colchicine","Immunomodulators","JAKi","B-cell targeted therapy")
# tar_cls <- c("Anti-TNF","Anti-IL-1","Anti-IL-6","JAKi","B-cell targeted therapy")
# eff_col <- grep("Effective", colnames(treat), value = TRUE)[1]
# d <- treat[treat$Stage %in% stages, ]
# d$Number <- trimws(as.character(d$Number))
# d$gene <- toupper(trimws(as.character(metainfo$gene)[match(d$Number, metainfo$ID)]))
# rows <- list(); bad <- character(0)
# for (i in seq_len(nrow(d))) {
#   v <- d[[eff_col]][i]
#   if (is.na(v) || trimws(as.character(v)) %in% invalid_drug) next
#   for (pt in strsplit(as.character(v), ",|、|;|；|\n")[[1]]) {
#     dg <- trimws(pt)
#     if (dg == "" || tolower(dg) %in% invalid_drug) next
#     hit <- map_df[tolower(dg) == map_df$key, ]
#     if (nrow(hit) == 0) bad <- c(bad, dg)
#     cls <- if (nrow(hit) > 0) hit$class[1] else "Others"
#     rows[[length(rows) + 1]] <- data.frame(Number = d$Number[i], Stage = d$Stage[i], gene = d$gene[i], drug = dg, class = cls, stringsAsFactors = FALSE)
#   }
# }
# long <- do.call(rbind, rows) %>% distinct(Number, Stage, drug, .keep_all = TRUE)
# agg <- long %>% count(gene, drug, class, name = "n") %>% group_by(gene) %>%
#   mutate(denom = sum(n), prop = n / denom, lab = paste0(rh(prop * 100, 1), "%")) %>% ungroup()
# drug_lv <- agg %>% group_by(drug) %>% summarise(t = sum(n), .groups = "drop") %>% arrange(desc(t)) %>% pull(drug)
# gene_lv <- rev(intersect(gene_order, unique(agg$gene)))
# prop_lim <- range(rh(agg$prop * 100, 1) / 100)
# theme_hm <- function() {
#   theme_classic() + theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
#                           panel.spacing.x = unit(0.2, "lines"),
#                           strip.background = element_rect(fill = "gray95", color = "black", linewidth = 0.4),
#                           strip.text = element_text(color = "black", size = 8, face = "bold"),
#                           axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 6),
#                           axis.text.y = element_text(color = "black", size = 7),
#                           axis.ticks = element_line(color = "black"), axis.line = element_line(color = "black"),
#                           legend.position = "top", plot.title = element_text(color = "black", size = 9))
# }
# heat_sub <- function(cls, title, low = "#FFEFC1", high = "#BB0021") {
#   a <- agg %>% filter(class %in% cls) %>%
#     mutate(gene = factor(gene, levels = gene_lv), drug = factor(drug, levels = drug_lv),
#            class = factor(class, levels = intersect(class_levels, unique(class))))
#   ggplot(a, aes(drug, gene, fill = prop)) +
#     geom_tile(color = "white", linewidth = 0.4) +
#     geom_text(aes(label = lab), size = 2, color = "black") +
#     scale_fill_gradient(low = low, high = high, limits = prop_lim, name = "Share of entries") +
#     facet_grid(. ~ class, scales = "free_x", space = "free_x", drop = TRUE) +
#     labs(x = NULL, y = NULL, title = title) + theme_hm()
# }
# p_non <- heat_sub(setdiff(class_levels, tar_cls), "Non-targeted agents")
# p_tar <- heat_sub(tar_cls, "Targeted agents")
# p_both <- p_non / p_tar + plot_layout(heights = c(1, 0.75))
# cls_sum <- long %>% count(class, name = "n") %>% mutate(denom = sum(n), frac = paste0(n, "/", denom),
#                                                         pct_raw = n / denom * 100, pct = rh(pct_raw, 2)) %>% arrange(desc(n))
# print(bad)
# print(nrow(long), digits = 12)
# print(as.data.frame(cls_sum), digits = 12, row.names = FALSE)
# p_non
# p_tar
# p_both
# 
# 
# library(openxlsx); library(dplyr); library(tidyr)
# rh <- function(x, n = 2) { s <- 10^n; floor(x * s + 0.5) / s }
# treat <- read.xlsx("E:\\Cohort PPT\\JIA\\code\\treatment data.xlsx", check.names = FALSE)
# metainfo <- read.xlsx("E:\\Cohort PPT\\JIA\\0903_Clean case.xlsx")
# colnames(treat) <- make.names(colnames(treat)); colnames(metainfo) <- make.names(colnames(metainfo))
# stages <- c("Before genetic diagnosis", "Maximum disease activity", "Max response", "Last follow-up")
# invalid_drug <- c("unused","no","unknown","yes","")
# drug_class <- list(
#   "Glucocorticoids" = c("Prednisone","Prednisolone","Methylprednisolone","Dexamethasone","Hydrocortisone"),
#   "csDMARDs" = c("Methotrexate (MTX)","Sulfasalazine","Cyclosporine","Azathioprine","Cyclophosphamide","Hydroxychloroquine (HCQ)","Mycophenolate mofetil (MMF)"),
#   "Anti-TNF" = c("Etanercept","Adalimumab","Infliximab","Golimumab"),
#   "Anti-IL-1" = c("Anakinra","Canakinumab","Firsekibart"),
#   "Anti-IL-6" = "Tocilizumab",
#   "Others" = c("Intravenous immunoglobulin","Growth hormone","Vitamin D","Furosemide","Plasma exchange","Antibiotics"),
#   "Colchicine" = "Colchicine",
#   "Immunomodulators" = "Thalidomide",
#   "JAKi" = c("Tofacitinib","Baricitinib","Ruxolitinib","Upadacitinib"),
#   "B-cell targeted therapy" = c("Rituximab","Belimumab"),
#   "NSAIDs" = c("Ibuprofen","Naproxen","Diclofenac","Indomethacin","Celecoxib"),
#   "Antibiotic agents" = c("Penicillin","Cephalosporins","Carbapenems","Macrolides","Quinolones","Glycopeptides"))
# map_df <- data.frame(drug = unlist(drug_class, use.names = FALSE), class = rep(names(drug_class), lengths(drug_class)), stringsAsFactors = FALSE)
# map_df$key <- tolower(trimws(map_df$drug))
# eff_col <- grep("Effective", colnames(treat), value = TRUE)[1]
# d <- treat[treat$Stage %in% stages, ]
# d$Number <- trimws(as.character(d$Number))
# d$gene <- toupper(trimws(as.character(metainfo$gene)[match(d$Number, metainfo$ID)]))
# rows <- list(); bad <- character(0)
# for (i in seq_len(nrow(d))) {
#   v <- d[[eff_col]][i]
#   if (is.na(v) || trimws(as.character(v)) %in% invalid_drug) next
#   for (pt in strsplit(as.character(v), ",|、|;|；|\n")[[1]]) {
#     dg <- trimws(pt)
#     if (dg == "" || tolower(dg) %in% invalid_drug) next
#     hit <- map_df[tolower(dg) == map_df$key, ]
#     if (nrow(hit) == 0) bad <- c(bad, dg)
#     cls <- if (nrow(hit) > 0) hit$class[1] else "Others"
#     rows[[length(rows) + 1]] <- data.frame(Number = d$Number[i], Stage = d$Stage[i], gene = d$gene[i], drug = dg, class = cls, stringsAsFactors = FALSE)
#   }
# }
# long <- do.call(rbind, rows) %>% distinct(Number, Stage, drug, .keep_all = TRUE)
# tot <- nrow(long)
# drug_tab <- long %>% count(gene, drug, class, name = "n") %>% group_by(gene) %>%
#   mutate(denom = sum(n), frac = paste0(n, "/", denom), pct_raw = n / denom * 100, pct = rh(pct_raw, 2)) %>% ungroup() %>%
#   select(gene, class, drug, n, denom, frac, pct_raw, pct) %>% arrange(gene, class, desc(n))
# class_tab <- long %>% count(class, name = "n") %>% mutate(denom = sum(n), frac = paste0(n, "/", denom), pct_raw = n / denom * 100, pct = rh(pct_raw, 2)) %>% arrange(desc(n))
# drug_all <- long %>% count(drug, class, name = "n") %>% mutate(denom = tot, frac = paste0(n, "/", denom), pct_raw = n / denom * 100, pct = rh(pct_raw, 2)) %>% arrange(desc(n))
# gene_tab <- long %>% count(gene, name = "entries")
# print(bad)
# print(tot, digits = 12)
# print(as.data.frame(gene_tab), row.names = FALSE)#sum(gene_tab$entries)  116  whole entries
# print(as.data.frame(class_tab), digits = 12, row.names = FALSE)# sum(class_tab$n) 116 3A pie
# print(as.data.frame(drug_all), digits = 12, row.names = FALSE)#3A bar
# print(as.data.frame(drug_tab), digits = 12, row.names = FALSE)# sum(drug_tab$n) 116 3B


######2 sig use (no result was detected with p.adjust < 0.05)
library(openxlsx)
library(dplyr)

###(1) running analysis
treat <- read.xlsx("E:\\Cohort PPT\\JIA\\code\\treatment data.xlsx", check.names = FALSE)
colnames(treat) <- make.names(colnames(treat))
out_col <- grep("Response", colnames(treat), value = TRUE)[1]
eff_col <- grep("Effective", colnames(treat), value = TRUE)[1]
stages <- c("Before genetic diagnosis", "Maximum disease activity", "Max response", "Last follow-up")
drug_cols <- make.names(c("Antibiotics", "Non steroidal Anti-Inflammatory Drugs (NSAIDs)",
                          "Glucocorticoids", "Conventional synthetic DMARDs (csDMARDs)", "Anti-TNF", "Anti-IL-1",
                          "Anti-IL-6", "B-cell targeted therapy", "JAK inhibitors"))
drug_labs <- c("Antibiotics", "NSAIDs", "Glucocorticoids", "csDMARDs", "Anti-TNF", "Anti-IL-1", "Anti-IL-6", "B-cell", "JAKi")

run_fisher <- function(stage, outcome = c("response", "sfr"), gc_strict = FALSE) {
  outcome <- match.arg(outcome)
  data1 <- treat[treat$Stage == stage, ]
  stopifnot(nrow(data1) > 0)
  resp <- trimws(as.character(data1[[out_col]]))
  if (outcome == "response") {
    ev <- ifelse(resp %in% c("Complete response", "Partial response"), 1L,
                 ifelse(resp == "Nonresponse", 0L, NA_integer_))
  } else {
    gc <- trimws(as.character(data1[["Glucocorticoids"]]))
    gc_known <- !is.na(data1[["Glucocorticoids"]]) & gc != ""
    gu <- ifelse(gc_known, gc != "unused", NA)
    if (gc_strict) {
      e <- grepl("prednisolone|methylprednisolone|dexamethasone|prednisone|hydrocortisone",
                 tolower(as.character(data1[[eff_col]])))
      gu <- ifelse(gc_known, gu | e, NA)
    }
    resp_known <- resp %in% c("Complete response", "Partial response", "Nonresponse")
    ev <- ifelse(!gc_known | !resp_known, NA_integer_,
                 as.integer(!gu & resp %in% c("Complete response", "Partial response")))
  }
  ok <- !is.na(ev)
  res_list <- list()
  for (j in seq_along(drug_cols)) {
    if (outcome == "sfr" && drug_cols[j] == "Glucocorticoids") next
    x <- trimws(as.character(data1[[drug_cols[j]]]))
    used <- !is.na(x) & x != "unused"
    unused <- !is.na(x) & x == "unused"
    n_use <- sum(used & ok); n_unused <- sum(unused & ok)
    k_use <- sum(ev[used & ok] == 1); k_unused <- sum(ev[unused & ok] == 1)
    if (n_use == 0 || n_unused == 0) {
      res_list[[drug_labs[j]]] <- data.frame(Stage = stage, Outcome = outcome, Drug = drug_labs[j],
                                             n_total = sum(ok), used_n = n_use, event_used = k_use, non_event_used = n_use - k_use,
                                             event_used_pct = NA, unused_n = n_unused, event_unused = k_unused,
                                             non_event_unused = n_unused - k_unused, event_unused_pct = NA,
                                             OR = NA, p = NA, n_missing_drug = sum(ok & is.na(x)), n_missing_outcome = sum(!ok))
    } else {
      ft <- fisher.test(matrix(c(k_use, n_use - k_use, k_unused, n_unused - k_unused), nrow = 2, byrow = TRUE))
      res_list[[drug_labs[j]]] <- data.frame(Stage = stage, Outcome = outcome, Drug = drug_labs[j],
                                             n_total = sum(ok), used_n = n_use, event_used = k_use, non_event_used = n_use - k_use,
                                             event_used_pct = round(100 * k_use / n_use, 1), unused_n = n_unused, event_unused = k_unused,
                                             non_event_unused = n_unused - k_unused, event_unused_pct = round(100 * k_unused / n_unused, 1),
                                             OR = unname(ft$estimate), p = ft$p.value,
                                             n_missing_drug = sum(ok & is.na(x)), n_missing_outcome = sum(!ok))
    }
  }
  df <- do.call(rbind, res_list)
  df$p_adj <- p.adjust(df$p, method = "BH")
  df
}

res_resp_all <- bind_rows(lapply(stages, function(s) run_fisher(s, "response")))
res_sfr_all  <- bind_rows(lapply(stages, function(s) run_fisher(s, "sfr")))
res_resp_all
res_sfr_all
all(res_sfr_all$used_n + res_sfr_all$unused_n + res_sfr_all$n_missing_drug == res_sfr_all$n_total)
unique(res_sfr_all$n_total)
all(res_resp_all$used_n + res_resp_all$unused_n + res_resp_all$n_missing_drug == res_resp_all$n_total)
unique(res_resp_all$n_total)

screen_sig <- function(df, cut = 0.05, adj = TRUE) {
  col <- if (adj) "p_adj" else "p"
  out <- df[!is.na(df[[col]]) & df[[col]] < cut, ]
  out <- out[order(out[[col]]), ]
  out[, c("Stage", "Outcome", "Drug", "used_n", "event_used", "event_used_pct",
          "unused_n", "event_unused", "event_unused_pct", "OR", "p", "p_adj")]
}

sig_resp_adj <- screen_sig(res_resp_all, 0.05, TRUE);  sig_resp_adj
sig_resp_raw <- screen_sig(res_resp_all, 0.05, FALSE); sig_resp_raw
sig_sfr_adj  <- screen_sig(res_sfr_all, 0.05, TRUE);   sig_sfr_adj
sig_sfr_raw  <- screen_sig(res_sfr_all, 0.05, FALSE);  sig_sfr_raw

###(2) pheatmap or bar for visualization
plot_fisher_res <- function(df, stage, drug, fill_cols = c("#D8A0C0", "#6699CC"),
                            low_col = "#6699CC", high_col = "#DF5734", text_size = 3.2) {
  r <- df[df$Stage == stage & df$Drug == drug, ]
  if (nrow(r) != 1) stop("stage / drug not found or duplicated")
  ylab <- ifelse(r$Outcome == "sfr", "Steroid-free remission (%)", "Response (%)")
  plab <- paste0("Fisher p = ", formatC(r$p, format = "e", digits = 2))
  bar <- data.frame(Group = factor(c("Yes", "No"), levels = c("Yes", "No")),
                    n = c(r$used_n, r$unused_n), e = c(r$event_used, r$event_unused),
                    pct = c(r$event_used_pct, r$event_unused_pct))
  bar$lab <- paste0(bar$e, "/", bar$n)
  p_bar <- ggplot(bar, aes(Group, pct, fill = Group)) +
    geom_col(width = 0.68) +
    geom_text(aes(label = lab), vjust = -0.4, size = text_size) +
    scale_fill_manual(values = fill_cols) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                       expand = expansion(mult = c(0, 0.14))) +
    labs(x = paste0(drug, " (Yes / No)"), y = ylab,
         title = paste0(stage, "\n", plab)) +
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, size = 9.5),
          axis.text = element_text(color = "black", size = 9),
          axis.title = element_text(color = "black", size = 9),
          legend.position = "none")
  tile <- data.frame(Group = factor(c("Yes", "Yes", "No", "No"), levels = c("No", "Yes")),
                     Out = factor(c("SFR", "no SFR", "SFR", "no SFR"), levels = c("SFR", "no SFR")),
                     n = c(r$event_used, r$used_n - r$event_used,
                           r$event_unused, r$unused_n - r$event_unused))
  p_tile <- ggplot(tile, aes(Out, Group, fill = n)) +
    geom_tile(color = "white", linewidth = 0.8, width = 0.95, height = 0.9) +
    geom_text(aes(label = n), size = text_size + 1) +
    scale_fill_gradient(low = low_col, high = high_col, name = "n") +
    labs(x = NULL, y = NULL, title = paste0(drug, " - ", stage, "\n", plab)) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, size = 9.5),
          axis.text = element_text(color = "black", size = 9),
          panel.grid = element_blank())
  list(bar = p_bar, tile = p_tile, row = r)
}

r_il1 <- plot_fisher_res(res_sfr_all, "Max response", "Anti-IL-1")
r_il1$bar
r_il1$tile
r_il1$row



#View(treat)
# filter(treat,Stage=="Maximum disease activity")->data1
# colnames(data1)[c(5:16,19)]
# index<-c(5:13)#drug types and treatment response
# ###check (both drugs and "unused")
# for(i in index){
#   print(table(data1[,i]))
# }

# run_fisher <- function(stage) {
#   data1 <- filter(treat, Stage == stage)
#   data1 <- data1[data1[[20]] %in% c("Complete response", "Partial response", "Nonresponse"), ]
#   index <- c(5:13); out_col <- 20
#   res_list <- list()
#   for(i in index) {
#     noall <- data1[which(data1[,i] == "unused"), out_col]
#     l1 <- sum(noall == "Complete response"); l2 <- sum(noall == "Partial response"); l3 <- sum(noall == "Nonresponse"); l0 <- l1 + l2
#     yesall <- data1[which(data1[,i] != "unused"), out_col]
#     k1 <- sum(yesall == "Complete response"); k2 <- sum(yesall == "Partial response"); k3 <- sum(yesall == "Nonresponse"); k0 <- k1 + k2
#     if (length(yesall) == 0 || length(noall) == 0) {
#       res_list[[colnames(data1)[i]]] <- data.frame(used_n = length(yesall), unused_n = length(noall), resp_used = k0, nonresp_used = k3, resp_unused = l0, nonresp_unused = l3, resp_used_pct = NA, resp_unused_pct = NA, OR = NA, p = NA)
#     } else {
#       tab <- matrix(c(k0, k3, l0, l3), nrow = 2, byrow = TRUE,
#                     dimnames = list(Use = c("used", "unused"), Outcome = c("Response", "Nonresponse")))
#       ft <- fisher.test(tab, alternative = "two.sided")
#       res_list[[colnames(data1)[i]]] <- data.frame(used_n = length(yesall), unused_n = length(noall), resp_used = k0, nonresp_used = k3, resp_unused = l0, nonresp_unused = l3, resp_used_pct = round(100 * k0 / length(yesall), 1), resp_unused_pct = round(100 * l0 / length(noall), 1), OR = ft$estimate, p = ft$p.value)
#     }
#   }
#   fisher_df <- do.call(rbind, res_list)
#   fisher_df$p_adj <- p.adjust(fisher_df$p, method = "BH")
#   fisher_df
# }
# unique(treat$Stage)
# res_max <- run_fisher("Maximum disease activity")  
# res_max
# res_maxres <- run_fisher("Max response") 
# res_maxres
# res_last <- run_fisher("Last follow-up") 
# res_last
# res_before <- run_fisher("Before genetic diagnosis") 
# res_before

######3 bubble plot for therapies and gene as well as pathway (efficacy rate= (CR+0.5*PR)/)
### JIA gene x drug class x efficacy (circle + square, normal + swapped)
library(openxlsx); library(dplyr); library(tidyr); library(ggplot2)

treat <- read.xlsx("E:\\Cohort PPT\\JIA\\code\\treatment data.xlsx", check.names = FALSE)
metainfo <- read.xlsx("E:\\Cohort PPT\\JIA\\0903_Clean case.xlsx")

library(openxlsx); library(dplyr); library(tidyr); library(ggplot2); library(grDevices)

treat <- read.xlsx("E:\\Cohort PPT\\JIA\\code\\treatment data.xlsx", check.names = FALSE)
colnames(treat) <- make.names(colnames(treat))
metainfo <- read.xlsx("E:\\Cohort PPT\\JIA\\0903_Clean case.xlsx")
colnames(metainfo) <- make.names(colnames(metainfo))

###(1) version 1, merge targeted and non-targetd therapies into one plot
plot_bubble <- function(stage = "Maximum disease activity",
                        label = TRUE,
                        drug_cols = c("Anti-TNF", "Anti-IL-1", "Anti-IL-6", "JAK inhibitors",
                                      "B-cell targeted therapy",
                                      "Conventional synthetic DMARDs (csDMARDs)",
                                      "Glucocorticoids",
                                      "Non steroidal Anti-Inflammatory Drugs (NSAIDs)"),
                        drug_labs = c("Anti-TNF", "Anti-IL-1", "Anti-IL-6", "JAK inhibitors",
                                      "B-cell", "csDMARDs", "Glucocorticoids", "NSAIDs"),
                        group_order = c("Inflammasome", "NFKB", "Interferon regulation",
                                        "Immune metabolism", "IECD", "Uncategoried"),
                        fill_cols = NULL,
                        low_col = "#6699CC", high_col = "#DF5734",
                        size_range = c(3, 12), text_size = 2.5) {
  drug_cols <- make.names(drug_cols)
  out_col <- grep("Response", colnames(treat), value = TRUE)[1]
  data1 <- treat[treat$Stage == stage, ]
  data1$Number <- trimws(as.character(data1$Number))
  data1$gene <- toupper(trimws(as.character(metainfo$gene[match(data1$Number, metainfo$ID)])))
  data1$pathway <- as.character(metainfo$pathway[match(data1$Number, metainfo$ID)])
  long <- data1 %>%
    filter(!is.na(.data[[out_col]]) & .data[[out_col]] != "unknown") %>%
    pivot_longer(all_of(drug_cols), names_to = "class", values_to = "drug") %>%
    mutate(class = factor(drug_labs[match(class, drug_cols)], levels = drug_labs)) %>%
    filter(!is.na(drug) & trimws(drug) != "unused" & !is.na(gene) & !is.na(pathway))
  bubble_df <- long %>%
    group_by(gene, pathway, class) %>%
    summarise(total = n(),
              eff = (sum(.data[[out_col]] == "Complete response") +
                       0.5 * sum(.data[[out_col]] == "Partial response")) / n(),
              .groups = "drop") %>%
    mutate(eff_pct = round(eff * 100, 1)) %>%
    filter(total > 0)
  bubble_df$pathway <- factor(bubble_df$pathway, levels = intersect(group_order, unique(bubble_df$pathway)))
  bubble_df <- bubble_df %>%
    group_by(pathway) %>%
    mutate(gene = factor(gene, levels = rev(sort(unique(gene))))) %>%
    ungroup()
  
  th <- theme(panel.grid.minor = element_blank(),
              panel.grid.major = element_line(color = "gray90"),
              panel.grid.major.y = element_line(linetype = "dashed"),
              panel.grid.major.x = element_line(linetype = "dotted"),
              panel.border = element_rect(color = "black", linewidth = 0.5),
              strip.background = element_blank(),
              strip.text = element_text(face = "bold", hjust = 0, size = 7),
              axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
              axis.text.y = element_text(color = "black", face = "italic"),
              axis.ticks = element_line(color = "black"))
  base <- list(facet_grid(pathway ~ ., scales = "free_y", space = "free_y"),
               labs(x = NULL, y = NULL), theme_bw(), th)
  
  fs <- if (is.null(fill_cols)) scale_fill_gradient(low = low_col, high = high_col, limits = c(0, 100))
  else scale_fill_gradientn(colours = fill_cols, limits = c(0, 100))
  size_n <- scale_size_continuous(range = size_range, name = "Total Treated (n)",
                                  breaks = sort(unique(bubble_df$total)))
  
  p_circle <- ggplot(bubble_df, aes(x = class, y = gene)) +
    geom_point(aes(size = total, fill = eff_pct), shape = 21, color = "black", stroke = 0.5) +
    fs + size_n + base
  if (label) p_circle <- p_circle + geom_text(aes(label = eff_pct), size = text_size)
  
  p_square <- ggplot(bubble_df, aes(x = class, y = gene)) +
    geom_point(aes(size = total, fill = eff_pct), shape = 22, color = "black", stroke = 0.5) +
    fs + size_n + base
  if (label) p_square <- p_square + geom_text(aes(label = eff_pct), size = text_size)
  
  tot_rng <- range(bubble_df$total)
  if (tot_rng[1] == tot_rng[2]) tot_rng <- tot_rng + c(-0.5, 0.5)
  fs_rev <- if (is.null(fill_cols)) scale_fill_gradient(low = low_col, high = high_col, limits = tot_rng)
  else scale_fill_gradientn(colours = fill_cols, limits = tot_rng)
  size_eff <- scale_size_continuous(range = size_range, name = "Efficacy Rate (%)",
                                    breaks = sort(unique(bubble_df$eff_pct)))
  
  p_circle_rev <- ggplot(bubble_df, aes(x = class, y = gene)) +
    geom_point(aes(size = eff_pct, fill = total), shape = 21, color = "black", stroke = 0.5) +
    fs_rev + size_eff + base
  if (label) p_circle_rev <- p_circle_rev + geom_text(aes(label = total), size = text_size)
  
  p_square_rev <- ggplot(bubble_df, aes(x = class, y = gene)) +
    geom_point(aes(size = eff_pct, fill = total), shape = 22, color = "black", stroke = 0.5) +
    fs_rev + size_eff + base
  if (label) p_square_rev <- p_square_rev + geom_text(aes(label = total), size = text_size)
  
  list(circle = p_circle, square = p_square,
       circle_rev = p_circle_rev, square_rev = p_square_rev,
       data = bubble_df)
}

cols_list <- list(p1 = colorRampPalette(c("#6699CC", "#DF5734"))(101))

stages <- c("Before genetic diagnosis", 
            "Maximum disease activity", 
            "Max response", "Last follow-up")
res_all <- list()
for (stg in stages) {
  res_all[[stg]] <- plot_bubble(stage = stg, fill_cols = cols_list$p1, label = TRUE)
}

(res_all[["Maximum disease activity"]]$circle+theme(legend.position = "none"))|res_all[["Max response"]]$circle

###(2) version 2, split targeted and non-targetd therapies as two plots
plot_bubble_split <- function(stage = "Maximum disease activity",
                              label = TRUE,
                              drug_grp1 = c("Anti-TNF", "Anti-IL-1", "Anti-IL-6", "JAK inhibitors",
                                            "B-cell targeted therapy"),
                              drug_grp2 = c("Conventional synthetic DMARDs (csDMARDs)",
                                            "Glucocorticoids",
                                            "Non steroidal Anti-Inflammatory Drugs (NSAIDs)"),
                              drug_labs = c("Anti-TNF", "Anti-IL-1", "Anti-IL-6", "JAK inhibitors",
                                            "B-cell", "csDMARDs", "Glucocorticoids", "NSAIDs"),
                              group_order = c("Inflammasome", "NFKB", "Interferon regulation",
                                              "Immune metabolism", "IECD", "Uncategoried"),
                              fill_cols = NULL,
                              low_col = "#6699CC", high_col = "#DF5734",
                              max_size = 11, text_size = 2.5,
                              amplify = TRUE, free_fill = FALSE,
                              shape = c("circle", "square"),
                              layout = c("horizontal", "vertical"),
                              widths = c(1, 1), heights = NULL) {
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  shape <- match.arg(shape)
  layout <- match.arg(layout)
  shp <- if (shape == "circle") 16 else 15
  
  drug_all <- make.names(c(drug_grp1, drug_grp2))
  lab_map <- setNames(drug_labs, drug_all)
  out_col <- grep("Response", colnames(treat), value = TRUE)[1]
  
  data1 <- treat[treat$Stage == stage, ]
  data1$Number <- trimws(as.character(data1$Number))
  data1$gene <- toupper(trimws(as.character(metainfo$gene[match(data1$Number, metainfo$ID)])))
  data1$pathway <- as.character(metainfo$pathway[match(data1$Number, metainfo$ID)])
  
  long <- data1 %>%
    filter(!is.na(.data[[out_col]]) & .data[[out_col]] != "unknown") %>%
    pivot_longer(all_of(drug_all), names_to = "class", values_to = "drug") %>%
    filter(!is.na(drug) & trimws(drug) != "unused" & !is.na(gene) & !is.na(pathway))
  
  bubble_df <- long %>%
    group_by(gene, pathway, class) %>%
    summarise(total = n(),
              eff = (sum(.data[[out_col]] == "Complete response") +
                       0.5 * sum(.data[[out_col]] == "Partial response")) / n(),
              .groups = "drop") %>%
    mutate(eff_pct = round(eff * 100, 1)) %>%
    filter(total > 0)
  
  bubble_df$pathway <- factor(bubble_df$pathway,
                              levels = intersect(group_order, unique(bubble_df$pathway)))
  bubble_df <- bubble_df %>%
    group_by(pathway) %>%
    mutate(gene = factor(gene, levels = rev(sort(as.character(unique(gene)))))) %>%
    ungroup()
  
  g_max <- max(bubble_df$total)
  
  th <- theme(panel.grid.minor = element_blank(),
              panel.grid.major = element_line(color = "gray90"),
              panel.grid.major.y = element_line(linetype = "dashed"),
              panel.grid.major.x = element_line(linetype = "dotted"),
              panel.border = element_rect(color = "black", linewidth = 0.5),
              strip.background = element_blank(),
              strip.text = element_text(face = "bold", hjust = 0, size = 7),
              axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
              axis.text.y = element_text(color = "black", face = "italic"),
              axis.ticks = element_line(color = "black"))
  
  mk <- function(grp) {
    d <- bubble_df[bubble_df$class %in% make.names(grp), , drop = FALSE]
    d$class <- factor(lab_map[as.character(d$class)], levels = unname(lab_map[make.names(grp)]))
    if (nrow(d) == 0) return(list(p = ggplot() + theme_void(), rows = 0))
    d$pathway <- droplevels(d$pathway)
    d$gene <- droplevels(d$gene)
    
    lb <- max(d$total)
    mult <- if (amplify) g_max / lb else 1
    d$sz_val <- d$total * mult
    tb <- sort(unique(d$total))
    
    sz <- scale_size_area(max_size = max_size, limits = c(0, g_max),
                          breaks = tb * mult, labels = as.character(tb),
                          name = "Total Treated (n)")
    
    fsrc <- if (free_fill) d else bubble_df
    fl <- if (free_fill) range(fsrc$eff_pct) else c(0, 100)
    fs <- if (is.null(fill_cols)) scale_colour_gradient(low = low_col, high = high_col, limits = fl)
    else scale_colour_gradientn(colours = fill_cols, limits = fl)
    
    p <- ggplot(d, aes(x = class, y = gene)) +
      geom_point(aes(size = sz_val, colour = eff_pct), shape = shp) +
      fs + sz +
      facet_grid(pathway ~ ., scales = "free_y", space = "free_y") +
      labs(x = NULL, y = NULL) + theme_bw() + th
    if (label) p <- p + geom_text(aes(label = eff_pct), size = text_size)
    list(p = p, rows = nrow(distinct(d, pathway, gene)))
  }
  
  a1 <- mk(drug_grp1)
  a2 <- mk(drug_grp2)
  p1 <- a1$p
  p2 <- a2$p
  hh <- if (is.null(heights)) c(a1$rows, a2$rows) else heights
  hh[hh <= 0] <- 0.6
  
  combo <- if (layout == "horizontal") {
    (p1 + theme(legend.position = "right")) | (p2 + theme(legend.position = "right"))
  } else {
    (p1 + theme(legend.position = "right")) / (p2 + theme(legend.position = "right")) +
      plot_layout(heights = hh)
  }
  
  list(grp1 = p1, grp2 = p2, combo = combo,
       rows_grp1 = a1$rows, rows_grp2 = a2$rows, heights = hh,
       data = bubble_df, data_grp1 = bubble_df[bubble_df$class %in% make.names(drug_grp1), ],
       data_grp2 = bubble_df[bubble_df$class %in% make.names(drug_grp2), ])
}

#cols_list <- list(p1 = colorRampPalette(c("#6699CC", "#DF5734"))(101))
cols_list <- list(p1 = colorRampPalette(c("#6699CC", "#EC706E"))(101))
res_split <- list()
for (stg in c("Maximum disease activity", "Max response")) {
  res_split[[stg]] <- plot_bubble_split(stage = stg, fill_cols = cols_list$p1, label = TRUE)
}
res_split[["Maximum disease activity"]]$combo
res_split[["Max response"]]$combo

###adding version (drug_y_gene_x, drug_x_gene_y)
library(openxlsx); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)

treat <- read.xlsx("E:\\Cohort PPT\\JIA\\code\\treatment data.xlsx", check.names = FALSE)
colnames(treat) <- make.names(colnames(treat))
metainfo <- read.xlsx("E:\\Cohort PPT\\JIA\\0903_Clean case.xlsx")
colnames(metainfo) <- make.names(colnames(metainfo))

plot_bubble_split <- function(stage = "Maximum disease activity",
                              orientation = c("drug_x", "gene_x"),
                              label = TRUE,
                              drug_grp1 = c("Anti-TNF", "Anti-IL-1", "Anti-IL-6", "JAK inhibitors",
                                            "B-cell targeted therapy"),
                              drug_grp2 = c("Conventional synthetic DMARDs (csDMARDs)",
                                            "Glucocorticoids",
                                            "Non steroidal Anti-Inflammatory Drugs (NSAIDs)"),
                              drug_labs = c("Anti-TNF", "Anti-IL-1", "Anti-IL-6", "JAK inhibitors",
                                            "B-cell", "csDMARDs", "Glucocorticoids", "NSAIDs"),
                              group_order = c("Inflammasome", "NFKB", "Interferon regulation",
                                              "Immune metabolism", "IECD", "Uncategoried"),
                              fill_cols = NULL,
                              low_col = "#6699CC", high_col = "#EC706E",
                              max_size = 11, text_size = 2.5,
                              amplify = TRUE, free_fill = FALSE,
                              shape = c("circle", "square"),
                              layout = c("horizontal", "vertical"),
                              widths = c(1, 1), heights = NULL) {
  orientation <- match.arg(orientation)
  shape <- match.arg(shape)
  layout <- match.arg(layout)
  shp <- if (shape == "circle") 16 else 15
  drug_all <- make.names(c(drug_grp1, drug_grp2))
  lab_map <- setNames(drug_labs, drug_all)
  out_col <- grep("Response", colnames(treat), value = TRUE)[1]
  data1 <- treat[treat$Stage == stage, ]
  data1$Number <- trimws(as.character(data1$Number))
  data1$gene <- toupper(trimws(as.character(metainfo$gene[match(data1$Number, metainfo$ID)])))
  data1$pathway <- as.character(metainfo$pathway[match(data1$Number, metainfo$ID)])
  long <- data1 %>%
    filter(.data[[out_col]] %in% c("Complete response", "Partial response")) %>%
    pivot_longer(all_of(drug_all), names_to = "class", values_to = "drug") %>%
    filter(!is.na(drug) & trimws(drug) != "unused" & !is.na(gene) & !is.na(pathway))
  bubble_df <- long %>%
    group_by(gene, pathway, class) %>%
    summarise(total = n(),
              eff = (sum(.data[[out_col]] == "Complete response") +
                       0.5 * sum(.data[[out_col]] == "Partial response")) / n(),
              .groups = "drop") %>%
    mutate(eff_pct = round(eff * 100, 1)) %>%
    filter(total > 0)
  bubble_df$pathway <- factor(bubble_df$pathway,
                              levels = intersect(group_order, unique(bubble_df$pathway)))
  bubble_df <- bubble_df %>%
    group_by(pathway) %>%
    mutate(gene = factor(gene, levels = sort(as.character(unique(gene))))) %>%
    ungroup()
  g_max <- max(bubble_df$total)
  th <- theme(panel.grid.minor = element_blank(),
              panel.grid.major = element_line(color = "gray90"),
              panel.grid.major.y = element_line(linetype = "dashed"),
              panel.grid.major.x = element_line(linetype = "dotted"),
              panel.border = element_rect(color = "black", linewidth = 0.5),
              strip.background = element_blank(),
              strip.text = element_text(face = "bold", hjust = 0, size = 7),
              axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
              axis.text.y = element_text(color = "black"),
              axis.ticks = element_line(color = "black"))
  mk <- function(grp) {
    d <- bubble_df[bubble_df$class %in% make.names(grp), , drop = FALSE]
    d$class <- factor(lab_map[as.character(d$class)], levels = unname(lab_map[make.names(grp)]))
    if (nrow(d) == 0) return(list(p = ggplot() + theme_void(), rows = 0))
    d$pathway <- droplevels(d$pathway)
    d$gene <- droplevels(d$gene)
    lb <- max(d$total)
    mult <- if (amplify) g_max / lb else 1
    d$sz_val <- d$total * mult
    tb <- sort(unique(d$total))
    sz <- scale_size_area(max_size = max_size, limits = c(0, g_max),
                          breaks = tb * mult, labels = as.character(tb),
                          name = "Total Treated (n)")
    fsrc <- if (free_fill) d else bubble_df
    fl <- if (free_fill) range(fsrc$eff_pct) else c(0, 100)
    fs <- if (is.null(fill_cols)) scale_colour_gradient(low = low_col, high = high_col, limits = fl)
    else scale_colour_gradientn(colours = fill_cols, limits = fl)
    if (orientation == "drug_x") {
      p <- ggplot(d, aes(x = class, y = gene)) +
        geom_point(aes(size = sz_val, colour = eff_pct), shape = shp) +
        fs + sz +
        facet_grid(pathway ~ ., scales = "free_y", space = "free_y")
    } else {
      p <- ggplot(d, aes(x = gene, y = class)) +
        geom_point(aes(size = sz_val, colour = eff_pct), shape = shp) +
        fs + sz +
        facet_grid(. ~ pathway, scales = "free_x", space = "free_x")
    }
    p <- p + labs(x = NULL, y = NULL) + theme_bw() + th
    if (label) p <- p + geom_text(aes(label = eff_pct), size = text_size)
    list(p = p, rows = nrow(distinct(d, pathway, gene)))
  }
  a1 <- mk(drug_grp1)
  a2 <- mk(drug_grp2)
  p1 <- a1$p
  p2 <- a2$p
  hh <- if (is.null(heights)) c(a1$rows, a2$rows) else heights
  hh[hh <= 0] <- 0.6
  combo <- if (layout == "horizontal") {
    (p1 + theme(legend.position = "right")) | (p2 + theme(legend.position = "right"))
  } else {
    (p1 + theme(legend.position = "right")) / (p2 + theme(legend.position = "right")) +
      plot_layout(heights = hh)
  }
  list(grp1 = p1, grp2 = p2, combo = combo,
       rows_grp1 = a1$rows, rows_grp2 = a2$rows, heights = hh,
       data = bubble_df,
       data_grp1 = bubble_df[bubble_df$class %in% make.names(drug_grp1), ],
       data_grp2 = bubble_df[bubble_df$class %in% make.names(drug_grp2), ])
}

cols_list <- list(p1 = colorRampPalette(c("#6699CC", "#EC706E"))(101))
stages <- c("Maximum disease activity", "Max response")
res_drugx <- list()
res_genex <- list()
for (stg in stages) {
  res_drugx[[stg]] <- plot_bubble_split(stage = stg, orientation = "drug_x",
                                        layout = "horizontal", fill_cols = cols_list$p1)
  res_genex[[stg]] <- plot_bubble_split(stage = stg, orientation = "gene_x",
                                        layout = "horizontal", fill_cols = cols_list$p1)
}
res_drugx[["Maximum disease activity"]]$combo
res_drugx[["Max response"]]$combo
res_genex[["Maximum disease activity"]]$combo
res_genex[["Max response"]]$combo



###(3) bubble plot and lolliplot for most frequent drug at the "Max response" stages
library(openxlsx); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
treat <- read.xlsx("E:\\Cohort PPT\\JIA\\code\\treatment data.xlsx", check.names = FALSE)
metainfo <- read.xlsx("E:\\Cohort PPT\\JIA\\0903_Clean case.xlsx")
colnames(treat) <- make.names(colnames(treat)); colnames(metainfo) <- make.names(colnames(metainfo))

stage_focus <- "Max response"
resp_levels <- c("Complete response", "Partial response", "Nonresponse")
resp_col <- c("Complete response" = "#BB0021", "Partial response" = "gray90", "Nonresponse" = "#8C8C8C")
pathway_order <- c("Inflammasome", "NFKB", "Interferon regulation", "Immune metabolism", "IECD", "Uncategoried")
group_opts <- c("pathway", "gene", "mechanism", "inheritance")

bio_whitelist <- c("Etanercept", "Adalimumab", "Infliximab", "Golimumab", "Yisaipu",
                   "Anakinra", "Canakinumab", "Firsekibart", "Tocilizumab", "Rituximab",
                   "Belimumab", "Tofacitinib", "Baricitinib", "Ruxolitinib", "Upadacitinib")
bio_cols <- make.names(c("Anti-TNF", "Anti-IL-1", "Anti-IL-6", "B-cell targeted therapy", "JAK inhibitors"))
conv_cols <- make.names(c("Antibiotics", "Non steroidal Anti-Inflammatory Drugs (NSAIDs)",
                          "Glucocorticoids", "Conventional synthetic DMARDs (csDMARDs)", "Intravenous immunoglobulin (IVIG)",
                          "Colchicine", "Growth hormone", "Immunomodulators"))
invalid_drug <- c("unused", "no", "unknown", "yes", "")
drug_pal <- c("#6699CC", "#FEC260", "#AF478A", "#EC706E", "#847AB3", "#9CD2ED")

resp_colname <- grep("Response", colnames(treat), value = TRUE)[1]

d <- treat
d$Number <- trimws(as.character(d$Number))
for (v in c("pathway", "gene", "mechanism", "inheritance"))
  d[[v]] <- metainfo[[v]][match(d$Number, metainfo$ID)]
d$gene <- toupper(trimws(as.character(d$gene)))
d <- d[d$Stage == stage_focus, ]
d <- d[!(is.na(d$gene) & is.na(d$pathway)), ]

is_bio <- function(x) tolower(trimws(x)) %in% tolower(bio_whitelist)
clean_drug <- function(x) { x <- trimws(gsub("\\([^)]*\\)", "", as.character(x))); gsub("\\s+", " ", x) }

extract_cols <- function(cols, cat) {
  d %>% pivot_longer(all_of(cols), names_to = "bcol", values_to = "drug") %>%
    mutate(drug = clean_drug(drug)) %>%
    filter(drug != "", !(tolower(drug) %in% tolower(invalid_drug))) %>%
    filter(if (cat == "bio") is_bio(drug) else !is_bio(drug)) %>%
    transmute(Number = Number, pathway = pathway, gene = gene, drug = drug, cat = cat) %>%
    distinct(Number, drug, .keep_all = TRUE)
}
bio_df <- extract_cols(bio_cols, "bio")
conv_df <- extract_cols(conv_cols, "conv")
top_drug <- function(df, group) {
  group <- match.arg(group, group_opts)
  df %>% count(.data[[group]], pathway, drug, name = "n") %>%
    group_by(.data[[group]]) %>% arrange(desc(n), .by_group = TRUE) %>% slice_head(n = 1) %>% ungroup()
}
resp_subset <- function(df) {
  pats <- unique(df$Number)
  d %>% filter(Number %in% pats) %>%
    filter(trimws(as.character(.data[[resp_colname]])) %in% resp_levels) %>%
    mutate(resp = factor(trimws(as.character(.data[[resp_colname]])), levels = resp_levels))
}
order_levels <- function(df, group) {
  if (group == "pathway") return(intersect(pathway_order, unique(df$pathway)))
  df %>% group_by(pathway, gene) %>% summarise(t = sum(n), .groups = "drop") %>%
    arrange(factor(pathway, levels = pathway_order), desc(t)) %>% pull(gene)
}
prep_grp <- function(df, group) { df$grp <- as.character(df[[group]]); df }
plot_lolly <- function(df, group, title = NULL) {
  df <- prep_grp(df, group)
  lv <- order_levels(df, group); df$grp <- factor(df$grp, levels = lv)
  dl <- sort(unique(df$drug)); pal <- setNames(rep(drug_pal, length.out = length(dl)), dl)
  ggplot(df, aes(x = grp, y = n, fill = drug)) +
    geom_segment(aes(x = grp, xend = grp, y = 0, yend = n), color = "gray90", linewidth = 0.8) +
    geom_point(size = 4.5, shape = 21, color = "black", stroke = 0.5) +
    geom_text(aes(label = n), size = 2.2, color = "black", nudge_y = 0.1) +
    scale_fill_manual(values = pal, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = "No. of treatments", title = title) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 7),
          axis.text.y = element_text(color = "black", size = 7),
          axis.ticks = element_line(color = "black"), axis.line = element_line(color = "black"),
          legend.position = "top", plot.title = element_text(color = "black", size = 9))
}

plot_resp <- function(df, group) {
  df <- prep_grp(df, group)
  agg <- df %>% count(grp, .data[[group]], pathway, resp, name = "n")
  lv <- order_levels(agg, group); agg$grp <- factor(agg$grp, levels = lv)
  ggplot(agg, aes(x = grp, y = n, fill = resp)) +
    geom_col(width = 0.7, color = "white") +
    geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 2.6, color = "black") +
    scale_fill_manual(values = resp_col, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = "No. of patients") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 7),
          axis.text.y = element_text(color = "black", size = 7),
          axis.ticks = element_line(color = "black"), axis.line = element_line(color = "black"),
          legend.position = "top")
}

bio_g_top <- top_drug(bio_df, "gene"); conv_g_top <- top_drug(conv_df, "gene")
bio_g_resp <- resp_subset(bio_df); conv_g_resp <- resp_subset(conv_df)
p_bio_g_lolly <- plot_lolly(bio_g_top, "gene", "Targeted therapy")
p_bio_g_resp <- plot_resp(bio_g_resp, "gene")
p_conv_g_lolly <- plot_lolly(conv_g_top, "gene", "Conventional therapy")
p_conv_g_resp <- plot_resp(conv_g_resp, "gene")
(p_bio_g_lolly / p_bio_g_resp) | (p_conv_g_lolly / p_conv_g_resp)

bio_p_top <- top_drug(bio_df, "pathway"); conv_p_top <- top_drug(conv_df, "pathway")
bio_p_resp <- resp_subset(bio_df); conv_p_resp <- resp_subset(conv_df)
p_bio_p_lolly <- plot_lolly(bio_p_top, "pathway", "Targeted therapy")
p_bio_p_resp <- plot_resp(bio_p_resp, "pathway")
p_conv_p_lolly <- plot_lolly(conv_p_top, "pathway", "Conventional therapy")
p_conv_p_resp <- plot_resp(conv_p_resp, "pathway")
(p_bio_p_lolly / p_bio_p_resp) | (p_conv_p_lolly / p_conv_p_resp)

####(4) 结果用(3)的看上去非常繁琐 还是改成直接用气泡图展示结果
library(openxlsx); library(dplyr); library(tidyr)
library(ggplot2); library(patchwork); library(scatterpie)

treat <- read.xlsx("E:\\Cohort PPT\\JIA\\code\\treatment data.xlsx", check.names = FALSE)
metainfo <- read.xlsx("E:\\Cohort PPT\\JIA\\0903_Clean case.xlsx")
colnames(treat) <- make.names(colnames(treat))
colnames(metainfo) <- make.names(colnames(metainfo))

gene_order <- c("LPIN2", "MVK", "NLRP3", "PSTPIP1", "TNFAIP3", "COPA", "SOCS1",
                "UNC93B1", "LACC1", "XIAP", "ADA2", "ELF4")

drug_grp1 <- c("JAK inhibitors", "Anti-IL-6", "Anti-IL-1", "Anti-TNF",
               "B-cell targeted therapy")
drug_grp2 <- c("Non steroidal Anti-Inflammatory Drugs (NSAIDs)", "Glucocorticoids",
               "Conventional synthetic DMARDs (csDMARDs)")

invalid_drug <- c("unused", "no", "unknown", "yes", "")
resp_levels <- c("Complete response", "Partial response")

plot_pie_drug <- function(stage = "Max response",
                          orientation = c("drug_x", "gene_x"),
                          size_mode = c("fixed", "scaled"),
                          fixed_r = 0.35,
                          size_scale = 1.0,
                          r_min = 0.18, r_max = 0.42,
                          cr_col = "#EC706E", pr_col = "gray90") {
  orientation <- match.arg(orientation)
  size_mode <- match.arg(size_mode)
  out_col <- grep("Response", colnames(treat), value = TRUE)[1]
  d <- treat[treat$Stage == stage, ]
  d$Number <- trimws(as.character(d$Number))
  d$gene <- toupper(trimws(as.character(metainfo$gene[match(d$Number, metainfo$ID)])))
  d$pathway <- as.character(metainfo$pathway[match(d$Number, metainfo$ID)])
  d$resp <- trimws(as.character(d[[out_col]]))
  
  drug_all <- make.names(c(drug_grp1, drug_grp2))
  
  long <- d %>%
    filter(!is.na(resp), resp %in% resp_levels) %>%
    pivot_longer(all_of(drug_all), names_to = "class", values_to = "drug") %>%
    mutate(drug = trimws(as.character(drug))) %>%
    filter(drug != "", !(tolower(drug) %in% tolower(invalid_drug)),
           !is.na(gene), !is.na(pathway),
           !grepl("other drugs|line 19|joint aspiration|cephalosporin|thalidomide",
                  drug, ignore.case = TRUE))
  
  wide <- long %>%
    group_by(gene, pathway, drug, class, resp) %>%
    summarise(n_r = n(), .groups = "drop") %>%
    pivot_wider(names_from = resp, values_from = n_r, values_fill = 0) %>%
    rename(cr = "Complete response", pr = "Partial response") %>%
    mutate(cr = as.integer(cr), pr = as.integer(pr), total = cr + pr) %>%
    filter(total > 0)
  
  message(stage, " | cells: ", nrow(wide), " | mixed CR+PR: ",
          sum(wide$cr > 0 & wide$pr > 0))
  
  mk <- function(grp, title) {
    dd <- wide %>% filter(class %in% make.names(grp))
    if (nrow(dd) == 0) return(ggplot() + theme_void())
    
    dd$class <- factor(dd$class, levels = make.names(grp))
    gene_lv <- intersect(gene_order, unique(dd$gene))
    dd$gene <- factor(dd$gene, levels = gene_lv)
    
    drug_lv <- dd %>%
      group_by(class, drug) %>% summarise(t = sum(total), .groups = "drop") %>%
      arrange(class, desc(t)) %>% pull(drug)
    dd$drug <- factor(dd$drug, levels = drug_lv)
    
    if (size_mode == "scaled") {
      min_t <- min(dd$total); max_t <- max(dd$total)
      dd$r_val <- size_scale * (r_min + (r_max - r_min) *
                                  sqrt((dd$total - min_t) / (max_t - min_t + 1e-9)))
    } else {
      dd$r_val <- fixed_r * size_scale
    }
    
    if (orientation == "drug_x") {
      dd$x <- as.integer(dd$drug); dd$y <- as.integer(dd$gene)
      x_lv <- drug_lv; y_lv <- gene_lv
    } else {
      dd$x <- as.integer(dd$gene); dd$y <- as.integer(dd$drug)
      x_lv <- gene_lv; y_lv <- drug_lv
    }
    
    dd <- dd %>%
      mutate(frac_cr = cr / total,
             frac_pr = pr / total,
             ang_cr = frac_cr * pi,
             ang_pr = frac_cr * pi + frac_pr * pi,
             lab_x_cr = x + r_val * 0.5 * cos(ang_cr),
             lab_y_cr = y + r_val * 0.5 * sin(ang_cr),
             lab_x_pr = x + r_val * 0.5 * cos(ang_pr),
             lab_y_pr = y + r_val * 0.5 * sin(ang_pr))
    
    y_scale <- scale_y_continuous(breaks = seq_along(y_lv), labels = y_lv,
                                  expand = expansion(add = 0.5), trans = "reverse")
    
    ggplot() +
      geom_scatterpie(data = dd, aes(x = x, y = y, r = r_val),
                      cols = c("cr", "pr"), size = 0, color = NA) +
      geom_text(data = filter(dd, cr > 0), aes(x = lab_x_cr, y = lab_y_cr, label = cr),
                size = 2.4, color = "black") +
      geom_text(data = filter(dd, pr > 0), aes(x = lab_x_pr, y = lab_y_pr, label = pr),
                size = 2.4, color = "black") +
      scale_fill_manual(values = c(cr_col, pr_col), labels = c("CR", "PR"), name = NULL) +
      scale_x_continuous(breaks = seq_along(x_lv), labels = x_lv,
                         expand = expansion(add = 0.5)) +
      y_scale +
      labs(x = NULL, y = NULL, title = title) +
      theme_bw() +
      theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
            panel.grid.major.x = element_line(colour = "grey88", linewidth = 0.25, linetype = "dashed"),
            panel.grid.major.y = element_line(colour = "grey88", linewidth = 0.25, linetype = "22"),
            panel.grid.minor = element_blank(),
            axis.text.x = element_text(angle = 45, hjust = 1, size = 7, color = "black"),
            axis.text.y = element_text(size = 7, color = "black"),
            axis.ticks = element_line(color = "black"),
            axis.line = element_line(color = "black"),
            legend.position = "bottom",
            plot.title = element_text(color = "black", size = 9, face = "bold"),
            plot.margin = margin(3, 3, 3, 4, "mm"))
  }
  
  p1 <- mk(drug_grp1, "Targeted therapies")
  p2 <- mk(drug_grp2, "Conventional therapies")
  combo <- (p1 | p2) + plot_layout(widths = c(1, 1))
  list(grp1 = p1, grp2 = p2, combo = combo, data = wide)
}

res_drug_x <- plot_pie_drug(
  stage = "Max response", orientation = "drug_x",
  size_mode = "fixed", fixed_r = 0.35, size_scale = 1.0,
  cr_col = "#EC706E", pr_col = "gray90"
)
res_drug_x$data
res_drug_x$combo

res_gene_x <- plot_pie_drug(
  stage = "Max response", orientation = "gene_x",
  size_mode = "fixed", fixed_r = 0.35, size_scale = 1.0,
  cr_col = "#EC706E", pr_col = "gray90"
)
res_gene_x$combo

######4 upset plots for combined therapies and line plot for disease  activity score 
### JIA combination therapy module: UpSet + gene-labeled score + pathway heat/pie remove non-response  only including partial and complete response
library(openxlsx); library(dplyr); library(UpSetR); library(ggplot2)
treat <- read.xlsx("E:\\Cohort PPT\\JIA\\code\\treatment data.xlsx", check.names = FALSE)
colnames(treat) <- make.names(colnames(treat))
clin <- read.xlsx("E:\\Cohort PPT\\JIA\\0903_Clean case.xlsx")

class_cols <- c(5:13)
short_names <- c("Antibiotics", "NSAIDs", "Glucocorticoids", "csDMARDs",
                 "Anti-TNF", "Anti-IL-1", "Anti-IL-6", "B-cell", "JAKi")
treat2 <- treat
colnames(treat2)[class_cols] <- short_names
score_cols <- 21
pathway_col <- c("NFKB" = "#B3D1E7", "Inflammasome" = "#6699CC",
                 "Immune metabolism" = "#847AB3", "Interferon regulation" = "#EC706E",
                 "IECD" = "#FEC260", "Uncategoried" = "#EBB1A4")

prep_combo <- function(stage, score_col = score_cols) {
  data1 <- treat2[treat2$Stage == stage, ]
  out_col <- grep("Response", colnames(data1), value = TRUE)[1]
  data1 <- data1[trimws(as.character(data1[[out_col]])) %in% c("Complete response", "Partial response"), ]
  bin <- sapply(class_cols, function(i) as.integer(!is.na(data1[[i]]) & data1[[i]] != "unused"))
  colnames(bin) <- short_names
  keep <- rowSums(bin) >= 2
  bin <- bin[keep, , drop = FALSE]
  score <- as.numeric(data1[[score_col]][keep])
  id <- trimws(as.character(data1$Number[keep]))
  pathway <- clin$pathway[match(id, clin$ID)]
  gene <- toupper(trimws(as.character(clin$gene[match(id, clin$ID)])))
  ok <- !is.na(pathway) & !is.na(score)
  list(bin = bin[ok, , drop = FALSE], score = score[ok],
       pathway = pathway[ok], gene = gene[ok], id = id[ok])
}

combo_pw_long <- function(d, nintersects = 10) {
  set_order <- names(sort(colSums(d$bin), decreasing = TRUE))
  set_order <- set_order[colSums(d$bin[, set_order, drop = FALSE]) > 0]
  n <- length(set_order)
  main_list <- list(); meta_list <- list()
  for (code in 1:(2^n - 1)) {
    bits <- as.integer(intToBits(code))[1:n]
    sel <- set_order[rev(bits) == 1]
    idx <- rowSums(d$bin[, sel, drop = FALSE]) == length(sel) &
      rowSums(d$bin[, setdiff(short_names, sel), drop = FALSE]) == 0
    f <- sum(idx)
    if (f > 0) {
      pw_n <- table(d$pathway[idx])
      for (p in names(pw_n)) main_list[[length(main_list) + 1]] <- data.frame(
        combo = paste(sel, collapse = " & "), pathway = p, n = as.numeric(pw_n[p]))
      meta_list[[length(meta_list) + 1]] <- data.frame(
        combo = paste(sel, collapse = " & "), total = f,
        genes = paste(sort(unique(d$gene[idx])), collapse = ", "),
        patients = paste(sort(d$id[idx]), collapse = ", "),
        mean_score = mean(d$score[idx], na.rm = TRUE))
    }
  }
  meta_df <- do.call(rbind, meta_list)
  meta_df <- meta_df[order(meta_df$total, decreasing = TRUE), ]
  keep <- head(meta_df$combo, nintersects)
  long <- do.call(rbind, main_list)
  long <- long[long$combo %in% keep, ]
  long$combo <- factor(long$combo, levels = keep)
  long$pathway <- factor(long$pathway, levels = names(pathway_col))
  list(long = long, meta = meta_df[meta_df$combo %in% keep, ])
}

plot_combo_pathway_pie <- function(stage, nintersects = 10, pie_cols = pathway_col,
                                   ncol_pie = 5, show_pct = TRUE, pct_size = 2.2,
                                   label_r = 1.55, strip_size = 7,
                                   legend_size = 7, legend_key = 0.3,
                                   score_col = score_cols) {
  d <- prep_combo(stage, score_col)
  l <- combo_pw_long(d, nintersects)
  df <- as.data.frame(l$long)
  df <- df %>% group_by(combo) %>%
    arrange(desc(as.character(pathway))) %>%
    mutate(pct = n / sum(n) * 100, ypos = cumsum(pct) - pct / 2) %>%
    ungroup()
  p <- ggplot(df, aes(x = 1, y = pct, fill = pathway)) +
    geom_col(width = 1) +
    coord_polar(theta = "y", clip = "off") +
    facet_wrap(~combo, ncol = ncol_pie) +
    scale_fill_manual(values = pie_cols, name = NULL) +
    theme_void() +
    theme(strip.text = element_text(size = strip_size),
          legend.position = "bottom", legend.key.size = unit(legend_key, "cm"),
          legend.text = element_text(size = legend_size))
  if (show_pct) p <- p + geom_text(aes(x = label_r, y = ypos, label = paste0(round(pct, 1), "%")),
                                   size = pct_size, inherit.aes = FALSE)
  list(plot = p, data = df)
}

plot_combo_module <- function(stage, nintersects = 10,
                              main_color = "#6699CC", sets_color = "#847AB3",
                              line_color = "#AF478A", point_size = 2, gene_text_size = 2.2,
                              heat_col = "#6699CC", heat_na = "gray90", heat_text_size = 2.5,
                              pie_cols = pathway_col, ncol_pie = 5,
                              pie_show_pct = TRUE, pie_pct_size = 2.2,
                              pie_label_r = 1.55, pie_strip_size = 7,
                              pie_legend_size = 7, pie_legend_key = 0.3,
                              score_col = score_cols) {
  d <- prep_combo(stage, score_col)
  l <- combo_pw_long(d, nintersects)
  combo_df <- l$meta
  combo_df$combo <- factor(combo_df$combo, levels = as.character(combo_df$combo))
  
  ymax <- ceiling(max(combo_df$mean_score, na.rm = TRUE) / 2) * 2
  p_score <- ggplot(combo_df, aes(x = combo, y = mean_score, group = 1)) +
    geom_hline(yintercept = c(3, 7), linetype = "dashed", color = "grey50", linewidth = 0.5) +
    geom_line(color = line_color, linewidth = 0.8) +
    geom_point(color = line_color, size = point_size) +
    geom_text(aes(label = genes), vjust = -1.5, size = gene_text_size) +
    scale_y_continuous(limits = c(0, ymax), breaks = seq(0, ymax, by = 2),
                       expand = expansion(mult = c(0, 0.15))) +
    labs(x = NULL, y = "Mean score") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 7),
          axis.text.y = element_text(color = "black", size = 7),
          axis.ticks = element_line(color = "black"),
          axis.line = element_line(color = "black"))
  
  set_order <- names(sort(colSums(d$bin), decreasing = TRUE))
  set_order <- set_order[colSums(d$bin[, set_order, drop = FALSE]) > 0]
  p_upset <- upset(as.data.frame(d$bin), sets = set_order, nsets = length(set_order),
                   nintersects = nintersects, order.by = "freq",
                   main.bar.color = main_color, sets.bar.color = sets_color,
                   mainbar.y.label = "No. of patients", sets.x.label = "Patients using class")
  
  grid <- expand.grid(combo = levels(l$long$combo), pathway = names(pathway_col))
  dfm <- merge(grid, as.data.frame(l$long), by = c("combo", "pathway"), all.x = TRUE)
  dfm$combo <- factor(dfm$combo, levels = levels(l$long$combo))
  dfm$pathway <- factor(dfm$pathway, levels = rev(names(pathway_col)))
  dfm$fill_lab <- ifelse(is.na(dfm$n), "absent", "present")
  p_heat <- ggplot(dfm, aes(x = combo, y = pathway, fill = fill_lab)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = ifelse(is.na(n), "", n)), size = heat_text_size) +
    scale_fill_manual(values = c(present = heat_col, absent = heat_na), guide = "none") +
    labs(x = NULL, y = "Pathway") +
    theme_bw() +
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 7),
          axis.text.y = element_text(color = "black", size = 7),
          axis.ticks = element_blank())
  
  p_pie <- plot_combo_pathway_pie(stage, nintersects, pie_cols = pie_cols, ncol_pie = ncol_pie,
                                  show_pct = pie_show_pct, pct_size = pie_pct_size,
                                  label_r = pie_label_r, strip_size = pie_strip_size,
                                  legend_size = pie_legend_size, legend_key = pie_legend_key,
                                  score_col = score_col)$plot
  
  table_out <- combo_df %>%
    transmute(Combo = as.character(combo), N = total, Mean_score = round(mean_score, 2),
              Genes = genes, Patients = patients)
  list(upset = p_upset, score = p_score, heat = p_heat, pie = p_pie, table = table_out)
}

stages <- c("Before genetic diagnosis", "Maximum disease activity", "Max response", "Last follow-up")
res_combo <- lapply(stages, function(s) plot_combo_module(
  stage = s, nintersects = 10,
  main_color = "#6699CC", sets_color = "#847AB3", line_color = "#AF478A", point_size = 2,
  gene_text_size = 2.2, heat_col = "#6699CC", heat_na = "gray90", heat_text_size = 2.5,
  pie_cols = pathway_col, ncol_pie = 5, pie_show_pct = TRUE, pie_pct_size = 2.2,
  pie_label_r = 1.55, pie_strip_size = 7, pie_legend_size = 7, pie_legend_key = 0.3,
  score_col = 21))
names(res_combo) <- stages

library(patchwork); library(ggplotify)
res_combo[["Maximum disease activity"]]$upset
res_combo[["Max response"]]$upset
p2 <- res_combo[["Maximum disease activity"]]$score | res_combo[["Max response"]]$score
p3 <- res_combo[["Maximum disease activity"]]$heat  | res_combo[["Max response"]]$heat
p4 <- res_combo[["Maximum disease activity"]]$pie   | res_combo[["Max response"]]$pie

p1; p2; p3; p4
res_combo[["Maximum disease activity"]]$table
res_combo[["Max response"]]$table

#######5 Sangke plots for targeted therapy
####(1) only targeted drugs
library(openxlsx); library(dplyr); library(ggplot2); library(ggalluvial)

treat <- read.xlsx("E:/Cohort PPT/JIA/code/treatment data.xlsx")
clin  <- read.xlsx("E:/Cohort PPT/JIA/0903_Clean case.xlsx")

class_cols <- 5:13
short_names <- c("Antibiotics","NSAIDs","Glucocorticoids","csDMARDs","Anti-TNF","Anti-IL-1","Anti-IL-6","B-cell","JAKi")
treat2 <- treat
colnames(treat2)[class_cols] <- short_names

pathway_col <- c(NFKB = "#B3D1E7", Inflammasome = "#6699CC", `Immune metabolism` = "#847AB3",
                 `Interferon regulation` = "#EC706E", IECD = "#FEC260", Uncategoried = "#EBB1A4")
drug_tar <- c("Anti-IL-1", "Anti-IL-6", "Anti-TNF", "JAKi")
stages <- c("Before genetic diagnosis", "Maximum disease activity", "Max response", "Last follow-up")

sankey_df <- function(stage, drug_cols = drug_tar, min_class = 2,
                      drop_nonresponse = TRUE, exclude_unused = TRUE) {
  data1 <- filter(treat2, Stage == stage)
  bin <- sapply(class_cols, function(i) as.integer(!is.na(data1[[i]]) & data1[[i]] != "unused"))
  colnames(bin) <- short_names
  keep <- rowSums(bin) >= min_class
  mid <- apply(data1[keep, drug_cols, drop = FALSE], 1, function(r) {
    v <- trimws(r[!is.na(r) & trimws(r) != "unused"])
    if (length(v) == 0) "unused" else paste(v, collapse = " & ")
  })
  oc <- grep("Response", colnames(data1), value = TRUE)
  df <- data.frame(pathway = clin$pathway[match(data1$Number[keep], clin$ID)],
                   gene = clin$gene[match(data1$Number[keep], clin$ID)],
                   combo = mid,
                   outcome = trimws(as.character(data1[[oc]][keep])),
                   stringsAsFactors = FALSE)
  df <- df[!is.na(df$pathway) & df$outcome != "unknown", ]
  if (drop_nonresponse) df <- df[df$outcome != "Nonresponse", ]
  if (exclude_unused) df <- df[df$combo != "unused", ]
  df
}

plot_sankey3 <- function(df, by = c("pathway", "gene"), width = 0.44,
                         colors = pathway_col, label_size = 2.5) {
  by <- match.arg(by)
  df$A1 <- factor(df[[by]])
  df$combo <- factor(df$combo)
  df$outcome <- factor(df$outcome)
  p <- ggplot(df, aes(axis1 = A1, axis2 = combo, axis3 = outcome)) +
    geom_alluvium(aes(fill = pathway), width = width) +
    geom_stratum(width = width, fill = "grey92", color = "black") +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = label_size) +
    scale_x_discrete(limits = c(ifelse(by == "pathway", "Pathway", "Gene"), "Drugs", "Outcome"),
                     expand = c(0.05, 0.05)) +
    scale_fill_manual(values = colors) +
    labs(x = NULL, y = NULL) +
    theme_void() +
    theme(legend.position = "none")
  list(plot = p, data = df)
}

sk_df <- sankey_df("Max response")
sk_pw <- plot_sankey3(sk_df, "pathway"); sk_pw$plot
sk_gn <- plot_sankey3(sk_df, "gene"); sk_gn$plot

plot_sankey4 <- function(df, width = 0.36, colors = pathway_col, label_size = 2.0) {
  df$pathway <- factor(df$pathway)
  df$gene <- factor(df$gene)
  df$combo <- factor(df$combo)
  df$outcome <- factor(df$outcome)
  p <- ggplot(df, aes(axis1 = pathway, axis2 = gene, axis3 = combo, axis4 = outcome)) +
    geom_alluvium(aes(fill = pathway), width = width) +
    geom_stratum(width = width, fill = "grey92", color = "black") +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = label_size) +
    scale_x_discrete(limits = c("Pathway", "Gene", "Drugs", "Outcome"), expand = c(0.05, 0.05)) +
    scale_fill_manual(values = colors) +
    labs(x = NULL, y = NULL) +
    theme_void() +
    theme(legend.position = "none")
  list(plot = p, data = df)
}

sk_4 <- plot_sankey4(sk_df); sk_4$plot

sankey_bundle <- function(stage, min_class = 2) {
  df <- sankey_df(stage, min_class = min_class)
  list(pathway = plot_sankey3(df, "pathway"),
       gene = plot_sankey3(df, "gene"),
       four = plot_sankey4(df),
       data = df)
}

sk_all <- lapply(stages, sankey_bundle)
names(sk_all) <- stages
data.frame(Stage = stages, n = sapply(sk_all, function(x) nrow(x$data)))


p1<-sk_all[["Max response"]]$four$plot
p1


####(2) add conventional drugs
library(openxlsx); library(dplyr); library(ggplot2); library(ggalluvial); library(patchwork)

treat <- read.xlsx("E:/Cohort PPT/JIA/code/treatment data.xlsx")
clin  <- read.xlsx("E:/Cohort PPT/JIA/0903_Clean case.xlsx")

class_cols  <- 5:13
short_names <- c("Antibiotics", "NSAIDs", "Glucocorticoids", "csDMARDs",
                 "Anti-TNF", "Anti-IL-1", "Anti-IL-6", "B-cell", "JAKi")
treat2 <- treat
colnames(treat2)[class_cols] <- short_names

pathway_col <- c(NFKB = "#B3D1E7", Inflammasome = "#6699CC", `Immune metabolism` = "#847AB3",
                 `Interferon regulation` = "#EC706E", IECD = "#FEC260", Uncategoried = "#EBB1A4")

drug_tar  <- c("Anti-TNF", "Anti-IL-1", "Anti-IL-6", "B-cell", "JAKi")
drug_conv <- c("NSAIDs", "Glucocorticoids", "csDMARDs")

gene_order <- c("LPIN2", "MVK", "NLRP3", "PSTPIP1", "TNFAIP3", "COPA", "SOCS1",
                "UNC93B1", "LACC1", "XIAP", "ADA2", "ELF4")
resp_levels <- c("Complete response", "Partial response")

sankey_df <- function(stage, drug_cols, min_class = 1,
                      drop_nonresponse = TRUE, exclude_unused = TRUE) {
  data1 <- filter(treat2, Stage == stage)
  mid <- apply(data1[, drug_cols, drop = FALSE], 1, function(r) {
    v <- trimws(r[!is.na(r) & trimws(r) != "unused"])
    v <- v[!grepl("other drugs|line 19|joint aspiration|cephalosporin|thalidomide",
                  v, ignore.case = TRUE)]
    if (length(v) == 0) "unused" else paste(v, collapse = " & ")
  })
  oc <- grep("Response", colnames(data1), value = TRUE)[1]
  df <- data.frame(pathway = clin$pathway[match(data1$Number, clin$ID)],
                   gene = clin$gene[match(data1$Number, clin$ID)],
                   combo = mid,
                   outcome = trimws(as.character(data1[[oc]])),
                   stringsAsFactors = FALSE)
  df <- df[!is.na(df$pathway) & df$outcome != "unknown", ]
  if (drop_nonresponse) df <- df[df$outcome != "Nonresponse", ]
  if (exclude_unused)   df <- df[df$combo != "unused", ]
  if (min_class > 1) {
    n_class <- sapply(strsplit(df$combo, " & "), length)
    df <- df[n_class >= min_class, ]
  }
  df$gene <- factor(df$gene, levels = intersect(gene_order, unique(df$gene)))
  df$outcome <- factor(df$outcome, levels = resp_levels)
  df
}

plot_sankey3 <- function(df, by = c("pathway", "gene"), width = 0.44,
                         colors = pathway_col, label_size = 2.5) {
  by <- match.arg(by)
  df$A1 <- factor(df[[by]])
  df$combo <- factor(df$combo)
  df$outcome <- factor(df$outcome)
  p <- ggplot(df, aes(axis1 = A1, axis2 = combo, axis3 = outcome)) +
    geom_alluvium(aes(fill = pathway), width = width) +
    geom_stratum(width = width, fill = "grey92", color = "black") +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = label_size) +
    scale_x_discrete(limits = c(ifelse(by == "pathway", "Pathway", "Gene"), "Drugs", "Outcome"),
                     expand = c(0.05, 0.05)) +
    scale_fill_manual(values = colors) +
    labs(x = NULL, y = NULL) +
    theme_void() +
    theme(legend.position = "none")
  list(plot = p, data = df)
}

plot_sankey4 <- function(df, width = 0.36, colors = pathway_col, label_size = 2.0) {
  df$pathway <- factor(df$pathway)
  df$gene <- factor(df$gene)
  df$combo <- factor(df$combo)
  df$outcome <- factor(df$outcome)
  p <- ggplot(df, aes(axis1 = pathway, axis2 = gene, axis3 = combo, axis4 = outcome)) +
    geom_alluvium(aes(fill = pathway), width = width) +
    geom_stratum(width = width, fill = "grey92", color = "black") +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = label_size) +
    scale_x_discrete(limits = c("Pathway", "Gene", "Drugs", "Outcome"),
                     expand = c(0.05, 0.05)) +
    scale_fill_manual(values = colors) +
    labs(x = NULL, y = NULL) +
    theme_void() +
    theme(legend.position = "none")
  list(plot = p, data = df)
}

build_bundle <- function(df) {
  list(pathway = plot_sankey3(df, "pathway"),
       gene    = plot_sankey3(df, "gene"),
       four    = plot_sankey4(df),
       data    = df)
}

# targeted therapies
df_tar <- sankey_df("Max response", drug_tar)
message("Targeted | patients: ", nrow(df_tar),
        " | CR: ", sum(df_tar$outcome == "Complete response"),
        " | PR: ", sum(df_tar$outcome == "Partial response"))
tar <- build_bundle(df_tar)

# conventional therapies
df_conv <- sankey_df("Max response", drug_conv)
message("Conventional | patients: ", nrow(df_conv),
        " | CR: ", sum(df_conv$outcome == "Complete response"),
        " | PR: ", sum(df_conv$outcome == "Partial response"))
conv <- build_bundle(df_conv)

# targeted plots
tar$pathway$plot
tar$gene$plot
tar$four$plot

# conventional plots
conv$pathway$plot
conv$gene$plot
conv$four$plot

#######7 response count for each gene and pathway at four stages (bar and pie plots)
library(openxlsx); library(dplyr); library(tidyr); library(ggplot2)

treat <- read.xlsx("E:\\Cohort PPT\\JIA\\code\\treatment data.xlsx", check.names = FALSE)
metainfo <- read.xlsx("E:\\Cohort PPT\\JIA\\0903_Clean case.xlsx")
colnames(treat) <- make.names(colnames(treat)); colnames(metainfo) <- make.names(colnames(metainfo))

stages <- c("Before genetic diagnosis", "Maximum disease activity", "Max response", "Last follow-up")
resp_levels <- c("Complete response", "Partial response", "Nonresponse")
resp_col <- c("Complete response" = "#BB0021", "Partial response" = "gray90", "Nonresponse" = "#8C8C8C")
pathway_order <- c("Inflammasome", "NFKB", "Interferon regulation", "Immune metabolism", "IECD", "Uncategoried")
group_opts <- c("pathway", "gene", "mechanism", "inheritance")

plot_response_stack <- function(group = "pathway", facet_stage = TRUE) {
  group <- match.arg(group, group_opts)
  out_col <- grep("Response", colnames(treat), value = TRUE)[1]
  d <- treat
  d$Number <- trimws(as.character(d$Number))
  for (v in c("pathway", "gene", "mechanism", "inheritance"))
    d[[v]] <- metainfo[[v]][match(d$Number, metainfo$ID)]
  d$gene <- toupper(trimws(as.character(d$gene)))
  d <- d[d$Stage %in% stages, ]
  d$Stage <- factor(d$Stage, levels = stages)
  d <- d[trimws(as.character(d[[out_col]])) %in% resp_levels, ]
  d$resp <- factor(trimws(as.character(d[[out_col]])), levels = resp_levels)
  d[[group]] <- as.character(d[[group]])
  d <- d[!is.na(d[[group]]), ]
  agg <- d %>% count(.data[[group]], pathway, Stage, resp, name = "n")
  if (group == "pathway") {
    agg[[group]] <- factor(agg[[group]], levels = intersect(pathway_order, unique(agg[[group]])))
  } else if (group == "gene") {
    gord <- agg %>% group_by(pathway, gene) %>% summarise(t = sum(n), .groups = "drop") %>%
      arrange(factor(pathway, levels = pathway_order), desc(t)) %>% pull(gene)
    agg[[group]] <- factor(agg[[group]], levels = gord)
  }
  p <- ggplot(agg, aes(x = .data[[group]], y = n, fill = resp)) +
    geom_col(width = 0.7, color = "white") +
    geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 2.6, color = "black") +
    scale_fill_manual(values = resp_col, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = "No. of patients") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 7),
          axis.text.y = element_text(color = "black", size = 7),
          axis.ticks = element_line(color = "black"),
          axis.line = element_line(color = "black"),
          legend.position = "top")
  if (facet_stage) p <- p + facet_wrap(~ Stage, nrow = 1, scales = "free_x")
  p
}

plot_pathway_pie <- function() {
  out_col <- grep("Response", colnames(treat), value = TRUE)[1]
  d <- treat
  d$Number <- trimws(as.character(d$Number))
  d$pathway <- metainfo$pathway[match(d$Number, metainfo$ID)]
  d <- d[d$Stage %in% stages, ]
  d$Stage <- factor(d$Stage, levels = stages)
  d <- d[trimws(as.character(d[[out_col]])) %in% resp_levels, ]
  d$resp <- factor(trimws(as.character(d[[out_col]])), levels = resp_levels)
  d <- d[!is.na(d$pathway), ]
  agg <- d %>% count(pathway, Stage, resp, name = "n") %>%
    group_by(pathway, Stage) %>%
    mutate(pct = round(100 * n / sum(n), 2), total = sum(n),
           resp_rate = round(100 * sum(n[resp != "Nonresponse"]) / total, 2)) %>% ungroup() %>%
    filter(n > 0)
  agg$pathway <- factor(agg$pathway, levels = intersect(pathway_order, unique(agg$pathway)))
  lab <- agg %>% distinct(pathway, Stage, total, resp_rate)
  ggplot(agg, aes(x = 1, y = pct, fill = resp)) +
    geom_col(width = 1, color = "white", position = "stack") +
    geom_text(aes(label = paste0(pct, "%")), position = position_stack(vjust = 0.5), size = 2.2, color = "black") +
    geom_text(data = lab, inherit.aes = FALSE, aes(x = 1, y = 0, label = paste0("n=", total, "\n", resp_rate, "%")),
              size = 2.2, color = "black") +
    coord_polar(theta = "y") +
    scale_y_continuous(expand = c(0, 0)) +
    facet_grid(Stage ~ pathway) +
    scale_fill_manual(values = resp_col, name = NULL) +
    theme_void() +
    theme(strip.background = element_blank(),
          strip.text = element_text(color = "black", size = 8),
          legend.position = "top")
}

p_resp_gene <- plot_response_stack("gene", facet_stage = TRUE)
p_resp_gene

p_pathway_pie <- plot_pathway_pie()
p_pathway_pie

p_resp_pathway <- plot_response_stack("pathway", facet_stage = TRUE)
p_resp_pathway

########8 top 1  nonconvential biological therapy for 4 stages
bio_classes <- c("Anti-TNF", "Anti-IL-1", "Anti-IL-6", "B-cell", "JAKi")
bio_whitelist <- c("Etanercept", "Adalimumab", "Infliximab", "Golimumab", "Yisaipu",
                   "Anakinra", "Canakinumab", "Firsekibart", "Tocilizumab", "Rituximab", "Belimumab",
                   "Tofacitinib", "Baricitinib", "Ruxolitinib", "Upadacitinib")
bio_cols <- make.names(c("Anti-TNF", "Anti-IL-1", "Anti-IL-6", "B-cell targeted therapy", "JAK inhibitors"))
bio_pal <- c("#6699CC", "#FEC260", "#AF478A", "#EC706E", "#847AB3", "#9CD2ED")
bio_classes <- c("Anti-TNF", "Anti-IL-1", "Anti-IL-6", "B-cell", "JAKi")
bio_whitelist <- c("Etanercept", "Adalimumab", "Infliximab", "Golimumab", "Yisaipu",
                   "Anakinra", "Canakinumab", "Firsekibart", "Tocilizumab", 
                   "Rituximab", "Belimumab",
                   "Tofacitinib", "Baricitinib", "Ruxolitinib", "Upadacitinib")
drug_cols <- make.names(c("Antibiotics", "Non steroidal Anti-Inflammatory Drugs (NSAIDs)",
                          "Glucocorticoids", "Conventional synthetic DMARDs (csDMARDs)", "Anti-TNF", "Anti-IL-1",
                          "Anti-IL-6", "B-cell targeted therapy", "JAK inhibitors"))
drug_labs <- c("Antibiotics", "NSAIDs", "Glucocorticoids", "csDMARDs", "Anti-TNF", "Anti-IL-1",
               "Anti-IL-6", "B-cell", "JAKi")
invalid_drug <- c("unused", "no", "unknown", "yes", "")



plot_bio_main <- function(group = "pathway", kind = c("bar", "lolly"), facet_stage = TRUE,
                          fill_cols = bio_pal, alpha = 0.9, bar_width = 0.8,
                          stem_lw = 0.8, point_size = 6.5) {
  kind <- match.arg(kind)
  group <- match.arg(group, group_opts)
  eff_col <- grep("Effective", colnames(treat), value = TRUE)[1]
  d <- treat
  d$Number <- trimws(as.character(d$Number))
  for (v in c("pathway", "gene"))
    d[[v]] <- metainfo[[v]][match(d$Number, metainfo$ID)]
  d$gene <- toupper(trimws(as.character(d$gene)))
  d <- d[d$Stage %in% stages, ]
  d$Stage <- factor(d$Stage, levels = stages)
  d <- d[!is.na(d[[group]]), ]
  
  recs <- list()
  for (i in seq_len(nrow(d))) {
    eff <- d[[eff_col]][i]
    if (is.na(eff) || trimws(as.character(eff)) %in% invalid_drug) next
    parts <- strsplit(as.character(eff), ",|、|;|；")[[1]]
    for (pt in parts) {
      pt <- trimws(pt)
      if (pt == "") next
      m <- regmatches(pt, regexpr("\\([^)]*\\)", pt))
      cls <- if (length(m) > 0) gsub("[()]", "", m) else NA_character_
      drug <- trimws(gsub("\\([^)]*\\)", "", pt))
      drug <- gsub("\\s+", " ", drug)
      is_bio <- (!is.na(cls) && cls %in% bio_classes) || tolower(drug) %in% tolower(bio_whitelist)
      if (is_bio) recs[[length(recs) + 1]] <- data.frame(
        grp = d[[group]][i], pathway = d$pathway[i], Stage = d$Stage[i],
        drug = drug, stringsAsFactors = FALSE)
    }
  }
  long5 <- d %>%
    pivot_longer(all_of(bio_cols), names_to = "bcol", values_to = "drug") %>%
    mutate(drug = trimws(as.character(drug))) %>%
    filter(tolower(drug) %in% tolower(bio_whitelist)) %>%
    transmute(grp = .data[[group]], pathway = pathway, Stage = Stage, drug = drug)
  recs_df <- do.call(rbind, c(recs, list(long5)))
  
  agg <- recs_df %>% count(grp, pathway, Stage, drug, name = "n")
  main <- agg %>% group_by(grp, Stage) %>%
    arrange(desc(n), .by_group = TRUE) %>% slice_head(n = 1) %>% ungroup()
  
  if (group == "pathway") {
    main$grp <- factor(main$grp, levels = intersect(pathway_order, unique(main$grp)))
  } else {
    gord <- main %>% group_by(pathway, grp) %>% summarise(t = sum(n), .groups = "drop") %>%
      arrange(factor(pathway, levels = pathway_order), desc(t)) %>% pull(grp)
    main$grp <- factor(main$grp, levels = gord)
  }
  drug_levels <- sort(unique(main$drug))
  main$drug <- factor(main$drug, levels = drug_levels)
  pal <- setNames(rep(fill_cols, length.out = length(drug_levels)), drug_levels)
  
  if (kind == "bar") {
    p <- ggplot(main, aes(x = grp, y = n, fill = drug)) +
      geom_col(width = bar_width, alpha = alpha, color = "white") +
      geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 2.2, color = "black")
  } else {
    p <- ggplot(main, aes(x = grp, y = n, fill = drug)) +
      geom_segment(aes(x = grp, xend = grp, y = 0, yend = n), color = "gray90", linewidth = stem_lw) +
      geom_point(size = point_size, shape = 21, color = "black", stroke = 0.5, alpha = alpha) +
      geom_text(aes(label = n), size = 2.2, color = "black")
  }
  p <- p +
    scale_fill_manual(values = pal, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = "No. of treatments") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 7),
          axis.text.y = element_text(color = "black", size = 7),
          axis.ticks = element_line(color = "black"),
          axis.line = element_line(color = "black"),
          legend.position = "top")
  if (facet_stage) p <- p + facet_wrap(~ Stage, nrow = 1, scales = "free_x")
  p
}

p_bio_gene_bar <- plot_bio_main("gene", kind = "bar")
p_bio_gene_bar

p_bio_pathway_bar <- plot_bio_main("pathway", kind = "bar")
p_bio_pathway_bar

p_bio_gene_lolly <- plot_bio_main("gene", kind = "lolly", stem_lw = 0.8, point_size = 4.5)
p_bio_gene_lolly

p_bio_pathway_lolly <- plot_bio_main("pathway", kind = "lolly")
p_bio_pathway_lolly

library(patchwork)
p_bio_pathway_lolly / p_resp_pathway +
  plot_layout(heights = c(0.85, 1.35))
p_bio_gene_lolly/p_resp_gene+
  plot_layout(heights = c(0.68, 1.32))

####9  detail drug information for each patient at the max response stage (replace upset plots)
library(openxlsx); library(dplyr); library(pheatmap)
library(gtable); library(grid)

treat <- read.xlsx("E:/Cohort PPT/JIA/code/treatment data.xlsx")
clin  <- read.xlsx("E:/Cohort PPT/JIA/0903_Clean case.xlsx")
colnames(treat) <- make.names(colnames(treat))
colnames(clin)  <- make.names(colnames(clin))

stopifnot(all(c("ID", "gene", "pathway", "mechanism") %in% colnames(clin)))
gene_lk  <- setNames(clin$gene, clin$ID)
pw_lk    <- setNames(clin$pathway, clin$ID)
mech_lk  <- setNames(clin$mechanism, clin$ID)

gene_order <- c("LPIN2", "MVK", "NLRP3", "PSTPIP1", "TNFAIP3", "COPA", "SOCS1",
                "UNC93B1", "LACC1", "XIAP", "ADA2", "ELF4")
pathway_col <- c(NFKB = "#B3D1E7", Inflammasome = "#6699CC", `Immune metabolism` = "#847AB3",
                 `Interferon regulation` = "#EC706E", IECD = "#FEC260", Uncategoried = "#EBB1A4")

target_cols <- c("JAK inhibitors", "Anti-IL-6", "Anti-IL-1", "Anti-TNF", "B-cell targeted therapy")
conv_cols  <- c("Non steroidal Anti-Inflammatory Drugs (NSAIDs)", "Glucocorticoids",
                "Conventional synthetic DMARDs (csDMARDs)")
class_short <- c(`JAK inhibitors` = "JAKi", `Anti-IL-6` = "Anti-IL-6", `Anti-IL-1` = "Anti-IL-1",
                 `Anti-TNF` = "Anti-TNF", `B-cell targeted therapy` = "B-cell",
                 `Non steroidal Anti-Inflammatory Drugs (NSAIDs)` = "NSAIDs",
                 `Glucocorticoids` = "GC",
                 `Conventional synthetic DMARDs (csDMARDs)` = "csDMARDs")
class_order <- c("JAKi", "Anti-IL-6", "Anti-IL-1", "Anti-TNF", "B-cell",
                 "NSAIDs", "GC", "csDMARDs")
target_short <- unname(class_short[target_cols])

invalid_drug <- c("unused", "no", "unknown", "yes", "")
resp_map     <- c(`Complete response` = "CR", `Partial response` = "PR")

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

plot_patient_heatmap <- function(stage = "Max response",
                                 therapy = c("split", "all", "targeted", "conv"),
                                 used_col = "#EC706E", empty_col = "gray85",
                                 cellwidth = 13, cellheight = 11, fontsize = 8,
                                 resp_colors = c(CR = "#BB0021", PR = "#BFD3E6"),
                                 mech_colors = c(deficiency = "#6699CC",
                                                 `gain-of-function` = "#FEC260",
                                                 haploinsufficiency = "#AF478A"),
                                 class_colors = c(JAKi = "#EC706E", `Anti-IL-6` = "#FEC260",
                                                  `Anti-IL-1` = "#847AB3", `Anti-TNF` = "#6699CC",
                                                  `B-cell` = "#9CD2ED", NSAIDs = "#EBB1A4",
                                                  GC = "#B3D1E7", csDMARDs = "#D9C2D9")) {
  therapy <- match.arg(therapy)
  out_col <- grep("Response", colnames(treat), value = TRUE)[1]
  d <- treat[treat$Stage == stage, ]
  d$Number <- trimws(as.character(d$Number))
  d$gene    <- unname(gene_lk[d$Number])
  d$pathway <- unname(pw_lk[d$Number])
  d$mech    <- unname(mech_lk[d$Number])
  d$resp    <- trimws(as.character(d[[out_col]]))
  
  if (length(d$gene) != nrow(d)) stop("gene lookup length mismatch")
  if (all(is.na(d$gene))) stop("no gene matched: check clean case ID vs treatment Number")
  
  raw_cols  <- c(target_cols, conv_cols)
  drug_cols <- make.names(raw_cols)
  short_vec <- unname(class_short[raw_cols])
  
  recs <- list()
  for (i in seq_len(nrow(d))) {
    for (k in seq_along(drug_cols)) {
      cc <- drug_cols[k]; cl <- short_vec[k]
      v <- trimws(as.character(d[[cc]][i]))
      if (is.na(v) || tolower(v) %in% tolower(invalid_drug)) next
      for (pt in strsplit(v, ",|、|;|；|\n")[[1]]) {
        pt <- trimws(pt)
        if (pt == "") next
        recs[[length(recs) + 1]] <- data.frame(
          Number = d$Number[i], gene = d$gene[i], pathway = d$pathway[i],
          mech = d$mech[i], resp = d$resp[i], drug = pt, class = cl,
          used = 1L, stringsAsFactors = FALSE)
      }
    }
  }
  lm <- do.call(rbind, recs)
  lm <- lm[lm$resp %in% names(resp_map) & !is.na(lm$pathway), ]
  lm$resp_short <- resp_map[lm$resp]
  
  meta <- lm %>% distinct(Number, gene, pathway, mech, resp_short)
  dc   <- lm %>% distinct(drug, class)
  
  tar_d <- dc %>% filter(class %in% target_short) %>%
    mutate(o = match(class, class_order)) %>% arrange(o, drug) %>% distinct(drug) %>% pull(drug)
  conv_d <- dc %>% filter(!class %in% target_short) %>%
    mutate(o = match(class, class_order)) %>% arrange(o, drug) %>% distinct(drug) %>% pull(drug)
  
  gene_pw <- meta %>% distinct(gene, pathway)
  gene_pal <- setNames(pathway_col[gene_pw$pathway], gene_pw$gene)
  
  draw_hm <- function(drug_lv, tag = "") {
    used_pat <- unique(lm$Number[lm$drug %in% drug_lv])
    pat_lv <- meta %>% filter(Number %in% used_pat) %>%
      mutate(gene = factor(gene, levels = intersect(gene_order, unique(gene))),
             num_id = suppressWarnings(as.numeric(gsub("\\D", "", Number)))) %>%
      arrange(gene, num_id, Number) %>% pull(Number)
    
    mat <- matrix(0L, nrow = length(drug_lv), ncol = length(pat_lv),
                  dimnames = list(drug_lv, pat_lv))
    for (i in seq_len(nrow(lm))) if (lm$drug[i] %in% drug_lv) {
      mat[lm$drug[i], lm$Number[i]] <- 1L
    }
    
    col_anno <- meta %>% filter(Number %in% pat_lv) %>%
      arrange(match(Number, pat_lv)) %>% select(Number, resp_short, mech, gene) %>%
      tibble::column_to_rownames("Number")
    colnames(col_anno)[1] <- "Response"
    row_anno <- dc %>% filter(drug %in% drug_lv) %>% select(drug, class) %>%
      tibble::column_to_rownames("drug")
    
    common_cols <- intersect(colnames(mat), rownames(col_anno))
    common_rows <- intersect(rownames(mat), rownames(row_anno))
    mat <- mat[common_rows, common_cols, drop = FALSE]
    col_anno <- col_anno[common_cols, , drop = FALSE]
    row_anno <- row_anno[common_rows, , drop = FALSE]
    
    labels_col <- paste0(rownames(col_anno), "_", col_anno$gene)
    
    anno_colors <- list(Response = resp_colors, mech = mech_colors,
                        gene = gene_pal, class = class_colors)
    anno_colors$Response <- anno_colors$Response[intersect(names(anno_colors$Response), unique(col_anno$Response))]
    anno_colors$mech     <- anno_colors$mech[intersect(names(anno_colors$mech), unique(col_anno$mech))]
    anno_colors$gene     <- anno_colors$gene[intersect(names(anno_colors$gene), unique(col_anno$gene))]
    anno_colors$class    <- anno_colors$class[intersect(names(anno_colors$class), unique(row_anno$class))]
    
    rle_gene <- rle(col_anno$gene)
    gaps_col <- cumsum(rle_gene$lengths); gaps_col <- gaps_col[-length(gaps_col)]
    
    rle_class <- rle(row_anno$class)
    gaps_row <- cumsum(rle_class$lengths); gaps_row <- gaps_row[-length(gaps_row)]
    
    p <- pheatmap(mat, cluster_rows = FALSE, cluster_cols = FALSE,
                  annotation_row = row_anno, annotation_col = col_anno,
                  annotation_colors = anno_colors,
                  gaps_row = gaps_row, gaps_col = gaps_col,
                  color = c(empty_col, used_col),
                  cellwidth = cellwidth, cellheight = cellheight,
                  fontsize_row = fontsize, fontsize_col = fontsize,
                  border_color = "white", legend = FALSE,
                  show_rownames = TRUE, show_colnames = TRUE,
                  labels_col = labels_col, angle_col = 90)
    p <- remove_anno_border(p)
    
    message(stage, " | ", tag, "patients: ", ncol(mat), " | drugs: ", nrow(mat),
            " | classes: ", length(rle_class$values),
            " | used=1: ", sum(mat == 1), " | total cells: ", length(mat))
    list(plot = p, mat = mat, col_anno = col_anno, row_anno = row_anno)
  }
  
  res <- switch(therapy,
                all      = list(combined = draw_hm(c(tar_d, conv_d), tag = "combined | ")),
                targeted = list(targeted = draw_hm(tar_d, tag = "targeted | ")),
                conv     = list(conv    = draw_hm(conv_d, tag = "conv | ")),
                split    = list(targeted = draw_hm(tar_d, tag = "targeted | "),
                                conv    = draw_hm(conv_d, tag = "conv | ")))
  res
}

res_split <- plot_patient_heatmap("Max response",
                                  cellwidth =11.5, cellheight =13.9)
res_split$targeted$plot
res_split$conv$plot
res_split$targeted$mat
res_split$conv$mat
