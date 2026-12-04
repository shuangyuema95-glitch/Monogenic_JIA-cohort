suppressPackageStartupMessages({library(Seurat); library(ggplot2); library(dplyr); library(tidyr); library(Matrix)})
setwd("E:\\Cohort PPT\\JIA\\code")
pbmc1 <- readRDS("pbmc1.RDS")

######1 settings
grp_hc <- "Healthy controls"
grp_lp <- "I67R/K781TfsTer7"
grp_ps <- "E250K"
L1 <- c("IFNG");  R1 <- c("IFNGR1", "IFNGR2")
L2 <- c("IL1B");  R2 <- c("IL1R1", "IL1RAP")
min_cells <- 20; wR <- 0.5; wT <- 0.5
score_var <- "S_all"

######2 gene sets
all_tar <- c("ADAR","B4GALT5","BMPR2","BTN3A1","BTN3A2","CASP1","CCL5","CD47","CEBPD",
             "CHST11","CITED2","DDX58","DUSP6","ERAP2","FOS","GADD45B","GALNT10","GBP1","GBP2",
             "HLA-A","HLA-C","HLA-DRA","HLA-E","ICAM1","IFI16","IFITM3","IL15","IRF1","IRF2",
             "ISG15","JAK2","JUN","JUNB","KLF4","KLF6","KLF7","LAP3","MAP3K5","MICAL2","MX1",
             "NEDD9","PFKFB3","PLAUR","PLSCR1","PMAIP1","PSMB8","PSME1","PSTPIP2","RBCK1",
             "SECTM1","SMURF2","SOD2","SP100","SP110","STAT1","STAT3","STK38L","TBC1D8","TGFBI",
             "TNFAIP2","TNFSF10","VCAN")
part_tar <- c("DDX58","GBP1","JAK2","MX1","FOS","JUNB","KLF4",
              "ERAP2","GADD45B","KLF6","SMURF2")
all_tar2 <- c("ADAM19","AHR","ALOX5AP","AMPD3","BHLHE40","BID","BIRC2","BMPR2","CD82",
              "CFLAR","CHST11","DDIT4","ELK3","FOS","HMOX1","ICAM1","IER3","IFNGR2","IRF1",
              "ITGA5","ITGAV","IVNS1ABP","KLF10","KLF7","LIMK2","LYN","MAP3K5","MICAL2","NAMPT",
              "NEDD9","NFKB1","NFKB2","NFKBIA","NFKBIZ","NINJ1","PALLD","PDLIM7","PFKFB3","PLAUR",
              "S100A8","S100A9","SAT1","SKIL","SLC25A37","SMAD3","SMAD7","SMURF2","STAT5A",
              "STK38L","SUSD6","TBC1D8","TGFBI","TGFBR1","TNFAIP2","TNFAIP3","TNFAIP8","TNIP1",
              "TNS1","ULK1","VDR","VEGFA","WTAP")
part_tar2 <- c("ALOX5AP","ICAM1","ITGAV","ITGA5","VEGFA","BHLHE40","HMOX1",
               "BIRC2","CD82","IER3","SMAD3","STAT5A","ULK1","VDR",
               "KLF10","SMAD7","SMURF2","DDIT4","ELK3","BMPR2")

######3 subset and expression
sub <- subset(pbmc1, subset = celltype %in% c("Cytotoxic CD8 T","NK","CD16 Monocyte","pDC","CD14 Monocyte") &
                mutation %in% c(grp_hc, grp_lp, grp_ps))
sub$celltype <- droplevels(sub$celltype)
expr <- GetAssayData(sub, assay = "RNA", slot = "data")

######4 gene statistics per cell type, pooled across all groups
gs <- intersect(unique(c(L1, R1, L2, R2, all_tar, part_tar, all_tar2, part_tar2)), rownames(expr))
stat <- do.call(rbind, lapply(unique(as.character(sub$celltype)), function(ct){
  cc <- colnames(sub)[sub$celltype == ct]
  m <- Matrix::rowMeans(expr[gs, cc, drop = FALSE])
  s <- sqrt(pmax(Matrix::rowMeans(expr[gs, cc, drop = FALSE]^2) - m^2, 0))
  data.frame(ct = ct, gene = gs, mu = as.numeric(m), sd = as.numeric(s), stringsAsFactors = FALSE)
}))
stat$key <- paste(stat$ct, stat$gene, sep = "|")
mu_vec <- setNames(stat$mu, stat$key)
sd_vec <- setNames(stat$sd, stat$key)

######5 helpers
zvec <- function(ct, g, cells){
  k <- paste(ct, g, sep = "|")
  if (!k %in% names(mu_vec) || !is.finite(sd_vec[k]) || sd_vec[k] == 0) return(rep(0, length(cells)))
  (as.numeric(expr[g, cells]) - mu_vec[k]) / sd_vec[k]
}
zset <- function(ct, gs_in, cells){
  gs_in <- intersect(gs_in, gs)
  gs_in <- gs_in[is.finite(sd_vec[paste(ct, gs_in, sep = "|")]) & sd_vec[paste(ct, gs_in, sep = "|")] > 0]
  if (length(gs_in) < 5) return(rep(0, length(cells)))
  colMeans(do.call(rbind, lapply(gs_in, zvec, ct = ct, cells = cells)))
}
get_cells <- function(group, celltype) colnames(sub)[sub$mutation == group & sub$celltype == celltype]

######6 single sender scoring
run_one <- function(sender, receiver, ligand, receptors, case_grp, tar_all, tar_part, tag){
  one <- function(g, tg, ts){
    rc <- get_cells(g, receiver); sc <- get_cells(g, sender)
    if (length(rc) < min_cells || length(sc) < min_cells) return(NULL)
    rec_g <- intersect(receptors, rownames(expr))
    if (length(rec_g) < 1) return(NULL)
    Kk <- mean(zvec(sender, ligand, sc))
    Rz <- if (length(rec_g) == 1) zvec(receiver, rec_g, rc) else
      colMeans(do.call(rbind, lapply(rec_g, zvec, ct = receiver, cells = rc)))
    Tg <- zset(receiver, tg, rc)
    data.frame(cell = rc, group = g, block = tag, ligand = ligand, sender = sender,
               n_sender = length(sc), K = Kk, R = Rz, T = Tg,
               S_int = Kk * Rz, S_all = Kk * (wR * Rz + wT * Tg), tar_set = ts,
               stringsAsFactors = FALSE)
  }
  do.call(rbind, lapply(c("all","part"), function(ts){
    tg <- if (ts == "all") tar_all else tar_part
    do.call(rbind, lapply(c(case_grp, grp_hc), function(g) one(g, tg, ts)))
  }))
}

######7 four independent blocks
A1 <- run_one("Cytotoxic CD8 T", "CD14 Monocyte", L1, R1, grp_lp, all_tar,  part_tar,  "LPIN2_CD8")
A2 <- run_one("NK",              "CD14 Monocyte", L1, R1, grp_lp, all_tar,  part_tar,  "LPIN2_NK")
B1 <- run_one("CD16 Monocyte",   "CD14 Monocyte", L2, R2, grp_ps, all_tar2, part_tar2, "PSTPIP1_CD16")
B2 <- run_one("pDC",             "CD14 Monocyte", L2, R2, grp_ps, all_tar2, part_tar2, "PSTPIP1_pDC")

save(A1,A2,B2,B2,file="./CellCom/Interscore4.Rdata")

######8 visualization (boxplot and scatter)
suppressPackageStartupMessages({library(ggplot2); library(dplyr)})

suppressPackageStartupMessages({library(ggplot2); library(dplyr)})

plot_comm <- function(pos, titles, box_width = 0.45,
                      fill = c(HC = "gray90", Patient = "#FEC260"),
                      pt_size = 0.6, pt_col = "#FEC260", pt_alpha = 0.45,
                      split_by = c("none", "R", "T"),
                      split_pal = c(Low = "#B5BBE3", High = "#DF6C63"),
                      show_legend = FALSE,
                      line_col = "black", band_fill = "grey75",
                      band_alpha = 0.30, band_level = 0.99) {
  split_by <- match.arg(split_by)
  score_var <- "S_all"; inflam_col <- "auc_Inflammatory"
  pos$grp <- factor(ifelse(pos$group == grp_hc, "HC", "Patient"), levels = c("HC", "Patient"))
  pos$block <- factor(pos$block, levels = names(titles))
  blk <- levels(pos$block)
  thm <- theme_bw() + theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
                            panel.grid = element_blank(), text = element_text(colour = "black"),
                            axis.text = element_text(colour = "black"),
                            plot.title = element_text(hjust = 0.5, size = 10),
                            plot.subtitle = element_text(hjust = 0.5, size = 8),
                            legend.position = if (show_legend) "right" else "none",
                            legend.title = element_text(size = 8),
                            legend.text = element_text(size = 7))
  mk_box <- function(d, ti, st) {
    p <- tryCatch(wilcox.test(d[[score_var]] ~ d$grp)$p.value, error = function(e) NA_real_)
    ggplot(d, aes(x = grp, y = .data[[score_var]], fill = grp)) +
      geom_boxplot(width = box_width, outlier.size = 0.2, outlier.alpha = 0.3,
                   colour = "black", linewidth = 0.4) +
      scale_fill_manual(values = fill) +
      annotate("text", x = 1.5, y = Inf, vjust = 1.6, size = 3.2,
               label = paste0("Wilcoxon p = ", signif(p, 3))) +
      scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
      labs(title = ti, subtitle = paste0("target set: ", st), x = NULL, y = "Interaction score") + thm
  }
  mk_sc <- function(d, ti, st) {
    x <- d[[score_var]]; y <- d$inflam; ok <- is.finite(x) & is.finite(y)
    rho <- if (sum(ok) > 3) suppressWarnings(cor(x[ok], y[ok], method = "spearman")) else NA_real_
    pv <- tryCatch(suppressWarnings(cor.test(x[ok], y[ok], method = "spearman")$p.value),
                   error = function(e) NA_real_)
    lab <- paste0("rho = ", signif(rho, 2), ", p = ", signif(pv, 2), ", n = ", sum(ok))
    if (split_by != "none") {
      v <- d[[split_by]]
      d$split <- factor(ifelse(v > median(v, na.rm = TRUE), "High", "Low"), levels = c("Low", "High"))
    }
    base_aes <- aes(x = .data[[score_var]], y = inflam)
    g <- if (split_by == "none") {
      ggplot(d, base_aes) + geom_point(colour = pt_col, size = pt_size, alpha = pt_alpha)
    } else {
      ggplot(d, aes(x = .data[[score_var]], y = inflam, colour = split)) +
        geom_point(size = pt_size, alpha = pt_alpha) +
        scale_colour_manual(values = split_pal, name = paste0(split_by, " level"))
    }
    g +
      geom_smooth(data = d, mapping = base_aes, method = "lm", formula = y ~ x, se = TRUE,
                  level = band_level, colour = NA, fill = band_fill, alpha = band_alpha) +
      geom_smooth(data = d, mapping = base_aes, method = "lm", formula = y ~ x, se = FALSE,
                  colour = line_col, linewidth = 0.5) +
      geom_vline(xintercept = median(x, na.rm = TRUE), linetype = "dashed",
                 colour = "grey40", linewidth = 0.35) +
      geom_hline(yintercept = median(y, na.rm = TRUE), linetype = "dashed",
                 colour = "grey40", linewidth = 0.35) +
      annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.5, size = 3, label = lab) +
      labs(title = ti, subtitle = paste0("target set: ", st, " | Patient only"),
           x = "Interaction score", y = "auc_Inflammatory") + thm
  }
  pat <- subset(pos, grp == "Patient")
  pat$inflam <- as.numeric(pbmc1@meta.data[pat$cell, inflam_col])
  figs <- list()
  for (b in blk) for (ts in c("all", "part")) {
    figs[[paste(b, ts, "box", sep = "_")]] <- mk_box(subset(pos, block == b & tar_set == ts), titles[[b]], ts)
    figs[[paste(b, ts, "sc", sep = "_")]] <- mk_sc(subset(pat, block == b & tar_set == ts), titles[[b]], ts)
  }
  box_tab <- do.call(rbind, lapply(blk, function(b) do.call(rbind, lapply(c("all","part"), function(ts) {
    d <- subset(pos, block == b & tar_set == ts)
    a <- d[[score_var]][d$grp == "HC"]; c <- d[[score_var]][d$grp == "Patient"]
    data.frame(block = b, tar_set = ts, n_HC = sum(is.finite(a)), n_Patient = sum(is.finite(c)),
               median_HC = median(a, na.rm = TRUE), median_Patient = median(c, na.rm = TRUE),
               p = tryCatch(wilcox.test(a, c)$p.value, error = function(e) NA_real_))
  }))))
  cor_tab <- do.call(rbind, lapply(blk, function(b) do.call(rbind, lapply(c("all","part"), function(ts) {
    d <- subset(pat, block == b & tar_set == ts)
    x <- d[[score_var]]; y <- d$inflam; ok <- is.finite(x) & is.finite(y)
    data.frame(block = b, tar_set = ts, n = sum(ok),
               rho = if (sum(ok) > 3) suppressWarnings(cor(x[ok], y[ok], method = "spearman")) else NA_real_,
               p = tryCatch(suppressWarnings(cor.test(x[ok], y[ok], method = "spearman")$p.value),
                            error = function(e) NA_real_))
  }))))
  list(figs = figs, box_tab = box_tab, cor_tab = cor_tab)
}

ttl <- c(LPIN2_CD8 = "LPIN2 | Cytotoxic CD8 T -> CD14 Mono",
         LPIN2_NK  = "LPIN2 | NK -> CD14 Mono",
         PSTPIP1_CD16 = "PSTPIP1 | CD16 Monocyte -> CD14 Mono",
         PSTPIP1_pDC  = "PSTPIP1 | pDC -> CD14 Mono")

out <- plot_comm(rbind(A1, A2, B1, B2), ttl,
                 box_width = 0.45,
                 fill = c(HC = "gray90", Patient = "#FEC260"),
                 pt_size = 0.63, pt_col = "#FEC260", pt_alpha = 0.45,
                 split_by = "T",
                 split_pal = c(Low = "#B5BBE3", High = "#EC706E"),
                 show_legend = TRUE,
                 line_col = "black", band_fill = "grey75",
                 band_alpha = 0.30, band_level = 0.99)



out$figs$LPIN2_CD8_all_sc/out$figs$LPIN2_NK_all_sc/out$figs$PSTPIP1_pDC_all_sc


#out$figs$LPIN2_CD8_all_box
#out$figs$LPIN2_CD8_part_box
out$figs$LPIN2_CD8_all_sc
#out$figs$LPIN2_CD8_part_sc

#out$figs$LPIN2_NK_all_box
#out$figs$LPIN2_NK_part_box
out$figs$LPIN2_NK_all_sc
#out$figs$LPIN2_NK_part_sc

# out$figs$PSTPIP1_CD16_all_box
# out$figs$PSTPIP1_CD16_part_box
# out$figs$PSTPIP1_CD16_all_sc
# out$figs$PSTPIP1_CD16_part_sc

#out$figs$PSTPIP1_pDC_all_box
#out$figs$PSTPIP1_pDC_part_box
out$figs$PSTPIP1_pDC_all_sc
#out$figs$PSTPIP1_pDC_part_sc
out$box_tab
out$cor_tab


#######9 boxplot and density scatter plot
suppressPackageStartupMessages({library(ggplot2); library(dplyr)})

plot_comm_dens <- function(pos, titles, box_width = 0.45,
                           fill = c(HC = "gray90", Patient = "#EC706E"),
                           pt_size = 0.6, pt_col = "#EC706E",
                           dens_pal = "Spectral", dens_bins = 8,
                           dens_alpha = c(0.25, 0.85)) {
  score_var <- "S_all"
  inflam_col <- "auc_Inflammatory"
  pos$grp <- factor(ifelse(pos$group == grp_hc, "HC", "Patient"), levels = c("HC", "Patient"))
  pos$block <- factor(pos$block, levels = names(titles))
  blk <- levels(pos$block)
  thm <- theme_bw() + theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
                            panel.grid = element_blank(), text = element_text(colour = "black"),
                            axis.text = element_text(colour = "black"),
                            plot.title = element_text(hjust = 0.5, size = 10),
                            plot.subtitle = element_text(hjust = 0.5, size = 8),
                            legend.position = "none")
  mk_box <- function(d, ti, st) {
    p <- tryCatch(wilcox.test(d[[score_var]] ~ d$grp)$p.value, error = function(e) NA_real_)
    ggplot(d, aes(x = grp, y = .data[[score_var]], fill = grp)) +
      geom_boxplot(width = box_width, outlier.size = 0.2, outlier.alpha = 0.3,
                   colour = "black", linewidth = 0.4) +
      scale_fill_manual(values = fill) +
      annotate("text", x = 1.5, y = Inf, vjust = 1.6, size = 3.2,
               label = paste0("Wilcoxon p = ", signif(p, 3))) +
      scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
      labs(title = ti, subtitle = paste0("target set: ", st), x = NULL, y = "Interaction score") + thm
  }
  mk_sc <- function(d, ti, st) {
    x <- d[[score_var]]; y <- d$inflam; ok <- is.finite(x) & is.finite(y)
    rho <- if (sum(ok) > 3) suppressWarnings(cor(x[ok], y[ok], method = "spearman")) else NA_real_
    pv <- tryCatch(suppressWarnings(cor.test(x[ok], y[ok], method = "spearman")$p.value),
                   error = function(e) NA_real_)
    dd <- d[ok, ]
    ggplot(dd, aes(x = .data[[score_var]], y = inflam)) +
      stat_density_2d(geom = "polygon", bins = dens_bins,
                      aes(fill = after_stat(level), alpha = after_stat(level))) +
      geom_point(colour = pt_col, size = pt_size, alpha = 0.40) +
      scale_fill_distiller(palette = dens_pal, direction = 1) +
      scale_alpha_continuous(range = dens_alpha) +
      geom_vline(xintercept = median(x, na.rm = TRUE), linetype = "dashed",
                 colour = "grey40", linewidth = 0.35) +
      geom_hline(yintercept = median(y, na.rm = TRUE), linetype = "dashed",
                 colour = "grey40", linewidth = 0.35) +
      annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.5, size = 3,
               label = paste0("rho = ", signif(rho, 2), ", p = ", signif(pv, 2), ", n = ", sum(ok))) +
      labs(title = ti, subtitle = paste0("target set: ", st, " | Patient only"),
           x = "Interaction score", y = "auc_Inflammatory") + thm
  }
  pat <- subset(pos, grp == "Patient")
  pat$inflam <- as.numeric(pbmc1@meta.data[pat$cell, inflam_col])
  figs <- list()
  for (b in blk) for (ts in c("all", "part")) {
    figs[[paste(b, ts, "box", sep = "_")]] <- mk_box(subset(pos, block == b & tar_set == ts), titles[[b]], ts)
    figs[[paste(b, ts, "sc", sep = "_")]] <- mk_sc(subset(pat, block == b & tar_set == ts), titles[[b]], ts)
  }
  box_tab <- do.call(rbind, lapply(blk, function(b) do.call(rbind, lapply(c("all","part"), function(ts) {
    d <- subset(pos, block == b & tar_set == ts)
    a <- d[[score_var]][d$grp == "HC"]; c <- d[[score_var]][d$grp == "Patient"]
    data.frame(block = b, tar_set = ts, n_HC = sum(is.finite(a)), n_Patient = sum(is.finite(c)),
               median_HC = median(a, na.rm = TRUE), median_Patient = median(c, na.rm = TRUE),
               p = tryCatch(wilcox.test(a, c)$p.value, error = function(e) NA_real_))
  }))))
  cor_tab <- do.call(rbind, lapply(blk, function(b) do.call(rbind, lapply(c("all","part"), function(ts) {
    d <- subset(pat, block == b & tar_set == ts)
    x <- d[[score_var]]; y <- d$inflam; ok <- is.finite(x) & is.finite(y)
    data.frame(block = b, tar_set = ts, n = sum(ok),
               rho = if (sum(ok) > 3) suppressWarnings(cor(x[ok], y[ok], method = "spearman")) else NA_real_,
               p = tryCatch(suppressWarnings(cor.test(x[ok], y[ok], method = "spearman")$p.value),
                            error = function(e) NA_real_))
  }))))
  list(figs = figs, box_tab = box_tab, cor_tab = cor_tab)
}

ttl <- c(LPIN2_CD8 = "LPIN2 | Cytotoxic CD8 T -> CD14 Mono",
         LPIN2_NK  = "LPIN2 | NK -> CD14 Mono",
         PSTPIP1_CD16 = "PSTPIP1 | CD16 Monocyte -> CD14 Mono",
         PSTPIP1_pDC  = "PSTPIP1 | pDC -> CD14 Mono")

out_d <- plot_comm_dens(rbind(A1, A2, B1, B2), ttl,
                        box_width = 0.45,
                        fill = c(HC = "gray90", Patient = "#EC706E"),
                        pt_size = 0.6, pt_col = "#EC706E",
                        dens_pal = "Spectral", dens_bins = 8,
                        dens_alpha = c(0.25, 0.85))


out_d$figs$LPIN2_CD8_all_sc/out_d$figs$LPIN2_NK_all_sc/out_d$figs$PSTPIP1_pDC_all_sc


# out_d$figs$LPIN2_CD8_all_box
# out_d$figs$LPIN2_CD8_part_box
# out_d$figs$LPIN2_CD8_all_sc
# out_d$figs$LPIN2_CD8_part_sc
# 
# out_d$figs$LPIN2_NK_all_box
# out_d$figs$LPIN2_NK_part_box
# out_d$figs$LPIN2_NK_all_sc
# out_d$figs$LPIN2_NK_part_sc
# 
# out_d$figs$PSTPIP1_CD16_all_box
# out_d$figs$PSTPIP1_CD16_part_box
# out_d$figs$PSTPIP1_CD16_all_sc
# out_d$figs$PSTPIP1_CD16_part_sc
# 
# out_d$figs$PSTPIP1_pDC_all_box
# out_d$figs$PSTPIP1_pDC_part_box
# out_d$figs$PSTPIP1_pDC_all_sc
# out_d$figs$PSTPIP1_pDC_part_sc
# 
# out_d$box_tab
# out_d$cor_tab
