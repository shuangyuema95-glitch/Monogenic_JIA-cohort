library("DESeq2")
library(dplyr)
library(openxlsx)
library(data.table)

setwd("E:\\Cohort PPT\\JIA\\bulkdata")
exp <- as.data.frame(fread("bulkexp"))
rownames(exp) <- exp$Geneid; exp$Geneid <- NULL
colnames(exp)

exp<-exp[,c(1:9,16:18,13:15)]
colnames(exp)
gs <- rep(c("C1","C2","C3","P15","P18"), each = 3)
colnames(exp) <- paste0(gs, "_", rep(1:3, 5))
hc_samples <- colnames(exp)[grepl("^C", colnames(exp))]
hc_samples
colnames(exp)
exp2<-exp[,-grep("P18",colnames(exp))]#P15
exp3<-exp[,-grep("P15",colnames(exp))]#P18

######1 DESeq2 normalization
NorRNA <- function(mat, ref_samples){
  sam <- data.frame(sample_id = colnames(mat))
  sam$group <- factor(ifelse(sam$sample_id %in% ref_samples, "ref", "nonref"), levels = c("ref","nonref"))
  dds <- DESeqDataSetFromMatrix(mat, colData = sam, design = ~ group)
  dds <- DESeq(dds)
  res <- results(dds)
  merge(as.data.frame(res), as.data.frame(counts(dds, normalized = TRUE)), by = 0, sort = FALSE)
}
deg <- NorRNA(exp, ref_samples = hc_samples)
deg2 <- NorRNA(exp2, ref_samples = hc_samples)
deg3 <- NorRNA(exp3, ref_samples = hc_samples)

######2 remove low expressed genes
remove_low <- function(data){
  rownames(data) <- data$Row.names
  drop_n <- c("Row.names","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj")
  data <- data[, -match(drop_n, colnames(data))]
  z <- apply(data, 1, function(x) sum(as.numeric(x) == 0))
  data <- data[z < ceiling(ncol(data) * 0.7), ]
  ord <- unlist(lapply(c("C1","C2","C3","P15","P18"), function(x) grep(paste0("^", x, "_"), colnames(data), value = TRUE)))
  data[, ord]
}
expr <- remove_low(deg)
expr2 <- remove_low(deg2)
expr3 <- remove_low(deg3)



######3 heatmaps of IFN-I / IFN-II / NFKB
suppressMessages({library(pheatmap); library(RColorBrewer); library(ggplotify); library(patchwork); library(ggplot2)})

col2 <- colorRampPalette(c("#375093","#4E70AF","#7091C7","#9EBCDB","#C8D6E7","#E8EDF1","#F2EBE5","#ECD0B4","#EFD59F","#EFAA80","#ED9573","#DF6C63","#D55E5F"))(101)
load("E:/通路基因集合/gene4pathway.Rdata")

IFN28 <- c("DDX60","EPSTI1","HERC5","HERC6","IFI27","IFI44","IFI44L","IFI6","IFIT1","IFIT2","IFIT3","IFIT5","ISG15","LAMP3","LY6E","MX1","OAS1","OAS2","OAS3","OASL","RSAD2","RTP4","SIGLEC1","SPATS2L","USP18","CXCL10","GBP1","SOCS1")
bk <- seq(-2, 2, length.out = 101)

pheatFunction <- function(data, genes, main, cell_h){
  d <- data[na.omit(match(genes, rownames(data))), ]
  colnames(d) <- sub("_", "-", colnames(d))
  as.ggplot(pheatmap(log2(d + 1), scale = "row", cluster_cols = FALSE, cluster_rows = TRUE,
                     show_rownames = TRUE, border_color = NA, main = main, fontsize = 7,
                     legend = TRUE, treeheight_col = 0, treeheight_row = 0,
                     legend_breaks = seq(-2, 2, 0.5), color = col2, breaks = bk,
                     cellwidth = 9, cellheight = cell_h, fontsize_col = 7, fontsize_row = 7,
                     clustering_distance_rows = "correlation", clustering_method = "average"))
}
h1 <- pheatFunction(expr3, IFN28, "Type I interferon", 9.75)
h2 <- pheatFunction(expr3, IFN2$gene, "Type II interferon", 9.75)
h3 <- pheatFunction(expr3, NFKB$gene, "NF-KB", 4.75)
wrap_plots(list(h1, h2, h3), nrow = 1)

######4 pathway scores
IFN_cal <- function(data, genelist){
  genelist <- as.character(genelist)
  gi <- na.omit(match(genelist, rownames(data)))
  if (length(gi) < 2) stop("matched genes < 2 for this set: ", length(gi))
  m <- as.matrix(data[gi, , drop = FALSE])
  ref <- colnames(m)[grepl("^C", colnames(m))]
  mu <- rowMeans(m[, ref, drop = FALSE])
  s <- apply(m[, ref, drop = FALSE], 1, sd)
  keep <- is.finite(mu) & is.finite(s) & s > 0
  if (sum(keep) < 2) stop("usable genes < 2 after zero-variance filter: ", sum(keep))
  m <- m[keep, , drop = FALSE]; mu <- mu[keep]; s <- s[keep]
  score <- colSums(sweep(sweep(m, 1, mu, "-"), 1, s, "/"))
  data.frame(score = score, sample = colnames(data), stringsAsFactors = FALSE)
}
score_list <- list(`IFN-I` = IFN_cal(expr, IFN28),
                   `IFN-II` = IFN_cal(expr, IFN2$gene),
                   NFKB = IFN_cal(expr, NFKB$gene),
                   MAPK = IFN_cal(expr, MAPK$gene))

grp_pal <- c(HC = "gray90", Patient = "#EC706E")
sub_pal <- c(C1 = "#6699CC", C2 = "#B5BBE3", C3 = "#9CD2ED", 
    P15 = "#CBDAA9", P18 = "#FFEFC1")# "#DF5734" "#AF478A"
sub_shape <- c(C1 = 17, C2 = 16, C3 = 8, P15 = 17, P18 = 16)

plot_score <- function(df, ylab, pt_size = 2.8, pt_col = sub_pal, pt_shape = sub_shape){
  stopifnot(is.data.frame(df), all(c("score","sample") %in% names(df)), nrow(df) > 0)
  df$sample <- as.character(df$sample)
  df <- df[is.finite(df$score) & !is.na(df$sample), ]
  df$group <- factor(ifelse(grepl("^P", df$sample), "Patient", "HC"), levels = c("HC","Patient"))
  df$subject <- factor(sub("_[0-9]+$", "", df$sample), levels = names(pt_col))
  ref <- mean(df$score[df$group == "HC"]); if (!is.finite(ref)) ref <- 0
  pv <- if (nlevels(droplevels(df$group)) == 2) wilcox.test(score ~ group, data = df, exact = FALSE)$p.value else NA_real_
  yr <- diff(range(df$score))
  if (!is.finite(yr) || yr == 0) yr <- 1
  brk <- max(df$score) + 0.06 * yr
  p_lab <- ifelse(is.na(pv), "NA", ifelse(pv < 2.2e-16, "p < 2.2e-16", paste0("p = ", formatC(pv, format = "e", digits = 2))))
  ggplot(df, aes(group, score, fill = group)) +
    geom_boxplot(width = .42, outlier.shape = NA, linewidth = .35, alpha = .55) +
    geom_hline(yintercept = ref, linetype = "dashed", linewidth = .35) +
    geom_jitter(aes(color = subject, shape = subject), width = .12, size = pt_size, alpha = .9) +
    annotate("segment", x = 1, xend = 2, y = brk, yend = brk, linewidth = .35) +
    annotate("segment", x = c(1, 2), xend = c(1, 2), y = brk - 0.02 * yr, yend = brk, linewidth = .35) +
    annotate("text", x = 1.5, y = brk + 0.03 * yr, label = p_lab, size = 3) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
    scale_fill_manual(values = grp_pal) +
    scale_color_manual(values = pt_col, name = NULL) +
    scale_shape_manual(values = pt_shape, name = NULL) +
    labs(x = NULL, y = ylab) + theme_classic() +
    theme(axis.text = element_text(colour = "black", size = 8),
          axis.text.x = element_text(color="black"),
          axis.line = element_line(colour = "black"), legend.title = element_blank())
}
p_ifn1 <- plot_score(score_list[["IFN-I"]], "IFN-I response score")
p_ifn2 <- plot_score(score_list[["IFN-II"]], "IFN-II response score")
p_nfkb <- plot_score(score_list[["NFKB"]], "NFKB response score")
p_mapk <- plot_score(score_list[["MAPK"]], "MAPK response score")

p_tight <- (p_ifn1 | p_ifn2 | p_nfkb) +
  plot_layout(guides = "collect", widths = c(1, 1, 1)) &
  theme(legend.position = "right",
        legend.title = element_blank(),
        plot.margin = margin(2, 2, 2, 2))
p_tight


######5 hyperbolic volcano (up-regulated genes only)
volcano_hyper <- function(deg,
                          sets = list(NFKB = NFKB$gene, `IFN-II` = IFN2$gene, `IFN-I` = IFN28),
                          lvl = c("NS", rev(names(sets))),
                          pal = c(NS = "grey80", `IFN-I` = "#BB0021",
                                  `IFN-II` = "#FEC260", NFKB = "#6699CC"),
                          x0 = .5, c_curv = 2, p0 = .05, y_cut = 80,
                          size_range = c(.6, 3), lab_size = 2.4,
                          title = NULL, xlab = "log2 fold change (Patient vs HC)") {
  
  v <- as.data.frame(deg)
  v$gene <- v$Row.names
  v <- v[is.finite(v$log2FoldChange) & is.finite(v$padj) & !is.na(v$baseMean) & v$baseMean > 0, ]
  v$nlp <- -log10(v$padj)
  v <- v[v$nlp <= y_cut, ]
  
  v$set <- "NS"
  for (k in names(sets)) v$set[v$log2FoldChange > 0 & v$gene %in% sets[[k]]] <- k
  v$set <- factor(v$set, levels = lvl)
  
  h0  <- -log10(p0)
  v$thr <- ifelse(abs(v$log2FoldChange) > x0, c_curv / (abs(v$log2FoldChange) - x0) + h0, Inf)
  v$sig <- v$nlp > v$thr
  
  xs <- seq(x0 + .01, max(abs(v$log2FoldChange)) + .3, length.out = 500)
  curve_df <- data.frame(x = c(xs, -xs), y = rep(c_curv / (xs - x0) + h0, 2))
  curve_df <- curve_df[curve_df$y <= y_cut + 20, ]
  
  p <- ggplot() +
    geom_point(data = v[v$set == "NS", ], aes(log2FoldChange, nlp, size = nlp),
               colour = pal[["NS"]], alpha = .45) +
    geom_point(data = v[v$set != "NS", ], aes(log2FoldChange, nlp, size = nlp, colour = set),
               alpha = .9) +
    ggrepel::geom_text_repel(data = v[v$set != "NS" & v$sig & v$log2FoldChange > 0, ],
                             aes(log2FoldChange, nlp, label = gene), size = lab_size,
                             max.overlaps = 30, segment.size = .2, min.segment.length = 0) +
    geom_path(data = curve_df, aes(x, y), linetype = "dashed", linewidth = .4, colour = "grey40") +
    scale_size_continuous(range = size_range, name = NULL) +
    scale_colour_manual(values = pal, name = NULL) +
    labs(x = xlab, y = expression(-log[10]~"adjusted p"), title = title) +
    theme_classic() +
    theme(axis.text = element_text(colour = "black", size = 8),
          axis.title = element_text(colour = "black"),
          axis.line = element_line(colour = "black"),
          plot.title = element_text(hjust = .5, size = 9),
          legend.position = "top", legend.title = element_blank())
  p
}
v_all <- volcano_hyper(deg,  title = "All patients", xlab = "Patient vs HC")
v_p15 <- volcano_hyper(deg2, title = "P15",          xlab = "P15 vs HC")
v_p18 <- volcano_hyper(deg3, title = "P18",          xlab = "P18 vs HC")


######6 GSEA on patient vs HC
suppressMessages({library(clusterProfiler); library(msigdbr); library(enrichplot)
  library(purrr); library(openxlsx); library(ggplotify); library(patchwork)})

run_gsea_symbol <- function(de_df, gs_db = "H", minGSSize = 10, maxGSSize = 1000, pCutoff = 1) {
  m_t2g <- purrr::map_dfr(gs_db, function(g) {
    d <- tryCatch(msigdbr(species = "Homo sapiens", collection = g),
                  error = function(e) msigdbr(species = "Homo sapiens", category = g))
    dplyr::select(d, gs_name, gene_symbol)
  })
  dc <- as.data.frame(de_df)
  dc$symbol <- dc$Row.names
  dc <- dc[!is.na(dc$log2FoldChange) & !is.na(dc$symbol), ]
  dc <- dc[order(-dc$log2FoldChange), ]
  rv <- dc$log2FoldChange
  names(rv) <- dc$symbol
  rv <- rv[!duplicated(names(rv))]
  GSEA(rv, TERM2GENE = m_t2g, minGSSize = minGSSize, maxGSSize = maxGSSize,
       pvalueCutoff = pCutoff, pAdjustMethod = "BH", verbose = FALSE)
}

plot_gsea_single <- function(gsea_obj, gs_name, colour = "#6699CC",
                             lab_x = .78, lab_y = .72, lab_size = 3.2) {
  i <- which(gsea_obj@result$ID == gs_name)
  if (!length(i)) stop(sprintf("pathway not found: %s", gs_name))
  r <- gsea_obj@result[i, ]
  lab <- paste0("NES = ", round(r$NES, 2), "\nFDR = ", formatC(r$p.adjust, format = "e", digits = 2))
  as.ggplot(gseaplot2(gsea_obj, geneSetID = i, color = colour, title = gs_name, subplots = 1:2)) +
    theme(panel.grid = element_blank()) +
    annotate("text", x = lab_x, y = lab_y, label = lab, hjust = 0, vjust = 1, size = lab_size)
}

gsea_report <- function(de_df, gs_db = "H", minGSSize = 10, maxGSSize = 1000,
                        pCutoff = 1, alpha = .05, ncol = 4, colour = "#6699CC",
                        out = "JIA_GSEA_HALLMARK.xlsx", save_xlsx = TRUE,
                        lab_x = .78, lab_y = .72, lab_size = 3.2) {
  gs <- run_gsea_symbol(de_df, gs_db = gs_db, minGSSize = minGSSize,
                        maxGSSize = maxGSSize, pCutoff = pCutoff)
  tab <- as.data.frame(gs)[, c("ID", "setSize", "enrichmentScore", "NES", "pvalue", "p.adjust")]
  tab$direction <- ifelse(tab$NES > 0, "Up", "Down")
  tab <- tab[order(tab$p.adjust, -abs(tab$NES)), ]
  if (save_xlsx && !is.null(out))
    tryCatch(write.xlsx(tab, out), error = function(e) message("xlsx write failed: ", conditionMessage(e)))
  hit <- tab$ID[tab$p.adjust < alpha]
  if (!length(hit)) {
    message(sprintf("no pathway passes FDR < %s", alpha))
    return(list(gsea = gs, tab = tab, hit = character(0), plot = NULL))
  }
  cols <- rep(colour, length.out = length(hit))
  pl <- lapply(seq_along(hit), function(k)
    plot_gsea_single(gs, hit[k], colour = cols[k], lab_x = lab_x, lab_y = lab_y, lab_size = lab_size))
  p <- patchwork::wrap_plots(pl, ncol = ncol)
  list(gsea = gs, tab = tab, hit = hit, plot = p)
}

g_all <- gsea_report(deg, gs_db = "H", alpha = .05, ncol = 4, out = "JIA_GSEA_HALLMARK.xlsx")
print(g_all$tab[g_all$tab$p.adjust < .05, ], row.names = FALSE, digits = 3)
g_all$plot
g15 <- gsea_report(deg2, gs_db = "H", alpha = .05, ncol = 4, out = "JIA_GSEA_H_P15.xlsx")
g18 <- gsea_report(deg3, gs_db = "H", alpha = .05, ncol = 4, out = "JIA_GSEA_H_P18.xlsx")


##(2) adding P14 (same results)
# exp2 <- as.data.frame(fread("bulkexp"))
# rownames(exp2) <- exp2$Geneid; exp2$Geneid <- NULL
# colnames(exp2)
# colnames(exp2)<-c("C1_1","C1_2","C1_3","C2_1","C2_2",
# "C2_3","C3_1","C3_2","C3_3",
# "P14_1","P14_2","P14_3","P18_1",
# "P18_2","P18_3","P15_1","P15_2","P15_3")
# deg2 <- NorRNA(exp2, ref_samples = hc_samples)
# gsea_deg2 <- run_gsea_symbol(deg2, gs_db = "H")
# data2<-as.data.frame(gsea_deg)[, c("ID","setSize","enrichmentScore","NES","pvalue","p.adjust")]
# View(data2[data2$p.adjust<0.05,])

#######7 Functional enrichment analysis, utilizing GO/KEGG/REACTOME gene sets as background
######(1) gene ids and entrez mapping
ids <- if ("Row.names" %in% names(deg)) as.character(deg$Row.names) else rownames(deg)
ids <- trimws(sub("\\..*$", "", ids))
deg$gene <- ids
m1 <- tryCatch(suppressWarnings(bitr(unique(ids), "SYMBOL", "ENTREZID", org.Hs.eg.db)),
               error = function(e) data.frame(SYMBOL = character(0), ENTREZID = character(0)))
m2 <- tryCatch(suppressWarnings(bitr(unique(ids), "ALIAS", "ENTREZID", org.Hs.eg.db)),
               error = function(e) data.frame(ALIAS = character(0), ENTREZID = character(0)))
map <- rbind(data.frame(key = m1$SYMBOL, ez = m1$ENTREZID),
             data.frame(key = m2$ALIAS, ez = m2$ENTREZID))
map <- map[!is.na(map$ez) & !duplicated(map), ]
entrez <- map$ez[match(ids, map$key)]
cat("genes:", length(ids), "| mapped entrez:", sum(!is.na(entrez)), "\n")

######(2) up and down sets
lfc_cut <- 0
p_cut <- 0.05
ok <- !is.na(deg$padj) & !is.na(deg$log2FoldChange) & !is.na(deg$gene)
up_sym <- unique(deg$gene[ok & deg$padj < p_cut & deg$log2FoldChange >  lfc_cut])
dn_sym <- unique(deg$gene[ok & deg$padj < p_cut & deg$log2FoldChange < -lfc_cut])
uni_sym <- unique(deg$gene[ok])
uni_ez  <- unique(na.omit(entrez[match(uni_sym, ids)]))
up_ez   <- na.omit(unique(entrez[match(up_sym, ids)]))
dn_ez   <- na.omit(unique(entrez[match(dn_sym, ids)]))
cat("up:", length(up_sym), "down:", length(dn_sym), "\n")

######(3) GO BP
go_fun <- function(g_sym){
  if (length(g_sym) < 5) return(NULL)
  enrichGO(gene = g_sym, universe = uni_sym, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
           ont = "BP", pAdjustMethod = "BH", pvalueCutoff = p_cut, qvalueCutoff = p_cut, readable = TRUE)
}
go_up <- go_fun(up_sym)
go_dn <- go_fun(dn_sym)

######(4) KEGG with offline fallback
kegg_t2g <- tryCatch({
  x  <- as.data.frame(msigdbr(species = "Homo sapiens"))
  ez <- intersect(c("entrez_gene", "ncbi_gene", "entrez"), names(x))[1]
  x  <- x[grepl("^KEGG_", x$gs_name), c("gs_name", ez)]
  names(x) <- c("term", "gene")
  x[!is.na(x$gene), ]
}, error = function(e) NULL)
cat("kegg offline sets:", if (is.null(kegg_t2g)) 0 else length(unique(kegg_t2g$term)), "\n")

kegg_fun <- function(g_ez){
  if (length(g_ez) < 5) return(NULL)
  on <- tryCatch(enrichKEGG(gene = g_ez, universe = uni_ez, organism = "hsa", keyType = "kegg",
                            pAdjustMethod = "BH", pvalueCutoff = p_cut, qvalueCutoff = p_cut),
                 error = function(e) NULL)
  if (!is.null(on) && nrow(as.data.frame(on)) > 0) return(on)
  if (is.null(kegg_t2g)) return(NULL)
  enricher(g_ez, universe = uni_ez, TERM2GENE = kegg_t2g, pAdjustMethod = "BH",
           pvalueCutoff = p_cut, qvalueCutoff = p_cut)
}
kg_up <- kegg_fun(up_ez)
kg_dn <- kegg_fun(dn_ez)

######(5) Reactome with local db fallback
rea_fun <- function(g_ez){
  if (length(g_ez) < 5) return(NULL)
  r <- tryCatch(ReactomePA::enrichPathway(gene = g_ez, universe = uni_ez, organism = "human",
                                          readable = TRUE, pAdjustMethod = "BH",
                                          pvalueCutoff = p_cut, qvalueCutoff = p_cut),
                error = function(e) NULL)
  if (!is.null(r) && nrow(as.data.frame(r)) > 0) return(r)
  t2g <- tryCatch({
    db <- as.data.frame(reactome.db::reactomeEXTID2PATHID)[, c("DB_ID", "PATHID")]
    nm <- as.data.frame(reactome.db::reactomePATHID2NAME)
    nm <- nm[grepl("Homo sapiens", nm$PATHNAME), ]
    m  <- merge(db, nm, by = "PATHID")
    data.frame(term = m$PATHNAME, gene = m$DB_ID)
  }, error = function(e) NULL)
  if (is.null(t2g)) return(NULL)
  enricher(g_ez, universe = uni_ez, TERM2GENE = t2g, pAdjustMethod = "BH",
           pvalueCutoff = p_cut, qvalueCutoff = p_cut)
}
re_up <- rea_fun(up_ez)
re_dn <- rea_fun(dn_ez)

######(6) export
sheet_df <- function(x){
  if (is.null(x)) return(data.frame(note = "no significant term"))
  as.data.frame(x)
}
wl <- c(list(genes = data.frame(symbol = c(up_sym, dn_sym),
                                direction = c(rep("up", length(up_sym)), rep("down", length(dn_sym))),
                                entrez = c(entrez[match(up_sym, ids)], entrez[match(dn_sym, ids)]),
                                log2FC = c(deg$log2FoldChange[match(up_sym, deg$gene)],
                                           deg$log2FoldChange[match(dn_sym, deg$gene)]),
                                padj   = c(deg$padj[match(up_sym, deg$gene)],
                                           deg$padj[match(dn_sym, deg$gene)])),
             params = data.frame(item = c("lfc_cut", "p_cut", "universe_sym", "universe_ez", "mapped_ez"),
                                 value = c(lfc_cut, p_cut, length(uni_sym), length(uni_ez), sum(!is.na(entrez))))),
        lapply(list(GO_up = go_up, GO_dn = go_dn, KEGG_up = kg_up, KEGG_dn = kg_dn,
                    REAC_up = re_up, REAC_dn = re_dn), sheet_df))
write.xlsx(wl, file.path("E:/Cohort PPT/JIA/bulkdata", "JIA_enrich_updown.xlsx"), overwrite = TRUE)

######8 CIBERSORT
tpm <- as.data.frame(fread("./TPM.txt"))
colnames(tpm) <- c("GeneSymbol", paste0(rep(c("C1", "C2", "C3", "P15", "P18"), each = 3), "_", rep(1:3, 5)))
tpm <- tpm[!duplicated(tpm$GeneSymbol) & tpm$GeneSymbol != "", ]
cat("genes:", nrow(tpm), "| samples:", ncol(tpm) - 1, "\n")
print(colnames(tpm))

source("E:/TLR7/CIBERSORT.R")
sig_file <- "E:/TLR7/LM22.txt"
lm22 <- read.table(sig_file, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)

run_ciber <- function(df, perm = 1000){
  m <- as.matrix(df[, -1, drop = FALSE])
  rownames(m) <- df[[1]]
  tmp <- tempfile(fileext = ".txt"); on.exit(unlink(tmp), add = TRUE)
  write.table(data.frame(GeneSymbol = rownames(m), m, check.names = FALSE),
              tmp, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("genes:", nrow(m), "| LM22 overlap:", sum(rownames(m) %in% rownames(lm22)), "\n")
  CIBERSORT(sig_file, tmp, perm = perm, QN = TRUE)
}
ciber <- run_ciber(tpm)
res  <- as.data.frame(t(ciber))
dim(res)


cells <- rownames(res)[1:22]
hc <- grepl("^C", colnames(res))
m <- as.matrix(res[cells, ])
tab <- data.frame(cell = cells,
                  HC = rowMeans(m[, hc]),
                  Pt = rowMeans(m[, !hc]),
                  delta = rowMeans(m[, !hc]) - rowMeans(m[, hc]),
                  p = apply(m, 1, function(x){
                    if (length(unique(x)) < 2) return(NA_real_)
                    tryCatch(wilcox.test(x[hc], x[!hc], exact = FALSE)$p.value, error = function(e) NA_real_)
                  }))
print(tab[order(tab$p), ], row.names = FALSE, digits = 3)


frac <- as.data.frame(t(res[1:22, , drop = FALSE]))
long <- frac %>% tibble::rownames_to_column("sample") %>%
  tidyr::pivot_longer(-sample, names_to = "cell", values_to = "frac")
long$cell <- factor(long$cell, levels = colnames(frac))
long$group <- factor(ifelse(grepl("^P", long$sample), "Patient", "HC"), levels = c("HC", "Patient"))
long$subject <- factor(sub("_\\d+$", "", long$sample), levels = names(sub_pal))

sig <- subset(tab, p < 0.05 & abs(delta) > 0.01)
sig <- sig[order(-sig$delta), ]

plot_one <- function(cl){
  d <- long[long$cell == cl, ]
  pv <- tab$p[match(cl, tab$cell)]
  yr <- diff(range(d$frac)); if (!is.finite(yr) || yr == 0) yr <- 1
  brk <- max(d$frac) + .06 * yr
  lab <- ifelse(pv < 2.2e-16, "p < 2.2e-16", paste0("p = ", formatC(pv, format = "e", digits = 2)))
  ggplot(d, aes(group, frac, fill = group)) +
    geom_boxplot(width = .4, outlier.shape = NA, linewidth = .35, alpha = .55) +
    geom_jitter(aes(color = subject), width = .12, size = 1.6, alpha = .9) +
    annotate("segment", x = 1, xend = 2, y = brk, yend = brk, linewidth = .35) +
    annotate("segment", x = c(1, 2), xend = c(1, 2), y = brk - .02 * yr, yend = brk, linewidth = .35) +
    annotate("text", x = 1.5, y = brk + .03 * yr, label = lab, size = 2.6) +
    scale_fill_manual(values = grp_pal) +
    scale_color_manual(values = sub_pal, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, .18))) +
    labs(x = NULL, y = "Estimated fraction", title = cl) + theme_classic() +
    theme(plot.title = element_text(hjust = .5, size = 8.5),
          axis.text = element_text(colour = "black", size = 7.5),
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.line = element_line(colour = "black"),
          legend.key.size = unit(.28, "cm"), legend.text = element_text(size = 7),
          legend.title = element_blank())
}

p_sig <- patchwork::wrap_plots(lapply(sig$cell, plot_one), ncol = 3, guides = "collect") &
  theme(legend.position = "top", legend.direction = "horizontal", legend.margin = margin(0, 0, 0, 0))
p_sig


#######9 GSVA test (not significant)
library(dplyr); library(tibble); library(limma); library(GSVA); library(msigdbr)
prep_expr <- function(mat) {
  m <- mat
  if (is.character(m[[1]]) || is.factor(m[[1]])) {
    rownames(m) <- as.character(m[[1]]); m <- m[, -1, drop = FALSE]
  }
  m <- as.matrix(m)
  rownames(m) <- sub("\\.\\d+$", "", rownames(m))
  m <- m[!duplicated(rownames(m)), , drop = FALSE]
  log2(m + 1)
}

expr_matrix <- prep_expr(expr)
grp <- factor(ifelse(grepl("^C", colnames(expr_matrix)), "HC", "Patient"), levels = c("HC", "Patient"))

make_hallmark <- function() {
  d <- tryCatch(msigdbr(species = "Homo sapiens", collection = "H"),
                error = function(e) msigdbr(species = "Homo sapiens", category = "H"))
  d <- as.data.frame(d)
  d <- unique(d[, c("gs_name", "gene_symbol")])
  split(d$gene_symbol, sub("^HALLMARK_", "", d$gs_name))
}
hallmark_sets <- make_hallmark()

custom_sets <- list(`IFN-I` = IFN28, `IFN-II` = IFN2$gene, NFKB = NFKB$gene, MAPK = MAPK$gene)
custom_sets <- lapply(custom_sets, function(x) unique(as.character(x)))

run_gsva <- function(expr, sets, group, min_size = 10, normalize = FALSE) {
  gp  <- ssgseaParam(expr, sets, minSize = min_size, maxSize = 500, normalize = normalize)
  sc  <- gsva(gp, verbose = FALSE)
  des <- model.matrix(~0 + group)
  colnames(des) <- levels(group)
  fit <- lmFit(sc, des)
  cm  <- makeContrasts(Patient - HC, levels = des)
  fit2 <- eBayes(contrasts.fit(fit, cm))
  tab <- topTable(fit2, coef = 1, number = Inf, adjust.method = "BH", sort.by = "P", confint = TRUE)
  list(scores = sc, tab = tab, contrast = "Patient - HC")
}

res_hm <- run_gsva(expr_matrix, hallmark_sets, grp, min_size = 10)
res_cu <- run_gsva(expr_matrix, custom_sets, grp, min_size = 5)

tab_out <- function(gs, sets, label, expr) {
  t <- gs$tab
  t$pathway <- rownames(t); rownames(t) <- NULL
  t$n_genes <- vapply(t$pathway, function(p) length(intersect(sets[[p]], rownames(expr))), integer(1))
  t$dataset <- label
  t$direction <- ifelse(t$logFC > 0, "higher_in_patient", "higher_in_HC")
  t$sig_p <- !is.na(t$P.Value) & t$P.Value < .05
  t$sig_padj <- !is.na(t$adj.P.Val) & t$adj.P.Val < .05
  t <- t[, c("dataset", "pathway", "n_genes", "logFC", "t", "P.Value", "adj.P.Val",
             "CI.L", "CI.R", "direction", "sig_p", "sig_padj")]
  t[order(t$adj.P.Val), ]
}

hm_tab  <- tab_out(res_hm, hallmark_sets, "HALLMARK", expr_matrix)
cu_tab  <- tab_out(res_cu, custom_sets,    "CORE",     expr_matrix)
all_tab <- rbind(hm_tab, cu_tab)

smry_tab <- all_tab %>%
  group_by(dataset) %>%
  summarise(n = n(),
            P05 = sum(sig_p),
            FDR05 = sum(sig_padj),
            up_P05 = sum(sig_p & logFC > 0),
            dn_P05 = sum(sig_p & logFC < 0),
            .groups = "drop") %>%
  as.data.frame()

opt <- getOption("digits"); options(digits = 3)
print(cu_tab, right = FALSE)
print(head(hm_tab, 25), right = FALSE)
print(smry_tab, right = FALSE)
options(digits = opt)

list(scores = list(HALLMARK = res_hm$scores, CORE = res_cu$scores),
     tabs = list(HALLMARK = hm_tab, CORE = cu_tab, all = all_tab, summary = smry_tab))


######10 ssGSEA
suppressMessages({library(GSVA); library(data.table); library(openxlsx); library(pheatmap); library(ggplotify)})
setwd("E:/Cohort PPT/JIA/bulkdata")

tpm_dt <- fread("TPM.txt", data.table = FALSE)
rownames(tpm_dt) <- tpm_dt[[1]]
tpm <- as.matrix(tpm_dt[, -1, drop = FALSE])
storage.mode(tpm) <- "double"
tpm <- tpm[complete.cases(tpm), , drop = FALSE]

rownames(tpm) <- sub("\\.\\d+$", "", rownames(tpm))
tpm <- tpm[!duplicated(rownames(tpm)), , drop = FALSE]
colnames(tpm)
colnames(tpm)<-c("C1_1","C1_2","C1_3","C2_1","C2_2","C2_3","C3_1","C3_2","C3_3",
                 "P15_1","P15_2","P15_3","P18_1","P18_2","P18_3")


mk <- read.xlsx("E:/TLR7/Xcell_34 add microg.xlsx", sheet = 1, check.names = FALSE)
gs_mk <- lapply(split(mk[, 3:ncol(mk)], mk[[1]]), function(d) unique(na.omit(unlist(d))))

sym_hit <- sum(rownames(tpm) %in% unlist(gs_mk))

gs_c <- lapply(gs_mk, intersect, rownames(tpm))
gs_c <- gs_c[lengths(gs_c) >= 5]

ss <- t(gsva(ssgseaParam(tpm, gs_c, normalize = TRUE), verbose = FALSE))
rownames(ss) <- colnames(tpm)

sel_ss <- c("B-cells", "naive B-cells", "Memory B-cells", "Class-switched memory B-cells",
            "Plasma cells", "CD4+ T-cells", "CD4+ naive T-cells", "CD4+ Tcm", "CD4+ Tem",
            "CD4+ memory T-cells", "Tregs", "CD8+ T-cells", "CD8+ naive T-cells",
            "CD8+ Tcm", "CD8+ Tem")

meta <- data.frame(sample = rownames(ss), row.names = rownames(ss))
meta$group <- factor(ifelse(grepl("^P", meta$sample), "Patient", "HC"), levels = c("HC", "Patient"))
meta$label <- sub("_", "-", meta$sample)

m_ss <- t(ss[meta$sample, sel_ss])
colnames(m_ss) <- meta$label
col2 <- colorRampPalette(c("#375093","#4E70AF","#7091C7","#9EBCDB","#C8D6E7","#E8EDF1",
                           "#F2EBE5","#ECD0B4","#EFD59F","#EFAA80","#ED9573","#DF6C63"))(101)
grp_pal <- c(HC = "gray90", Patient = "#6699CC")
as.ggplot(pheatmap(m_ss, scale = "row", cluster_cols = FALSE, cluster_rows = TRUE,
                   border_color = NA, color = col2,
                   annotation_col = data.frame(group = meta$group, row.names = meta$label),
                   annotation_colors = list(group = grp_pal),
                   cellwidth = 9, cellheight = 9, fontsize = 8,
                   treeheight_row = 0, treeheight_col = 0,
                   main = "ssGSEA immune cells"))
