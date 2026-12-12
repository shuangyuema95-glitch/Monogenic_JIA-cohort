suppressPackageStartupMessages({library(Seurat); library(data.table); library(Matrix); library(ggplot2); library(dplyr); library(patchwork)})
setwd("E:\\Cohort PPT\\JIA\\code")
pbmc1 <- readRDS("pbmc1.RDS")

grp_hc <- "Healthy controls"; grp_lp <- "I67R/K781TfsTer7"; grp_ps <- "E250K"
L1 <- "IFNG"; R1 <- c("IFNGR1", "IFNGR2")
L2 <- "IL1B"; R2 <- c("IL1R1", "IL1RAP")
min_cells <- 20; wR <- 0.5; wT <- 0.5

house_keep <- fread("./CellCom/house_keep.txt", header = FALSE)
house_keep <- intersect(house_keep$V1, rownames(pbmc1))

all_tar <- c("ADAR","B4GALT5","BMPR2","BTN3A1","BTN3A2","CASP1","CCL5","CD47","CEBPD",
             "CHST11","CITED2","DDX58","DUSP6","ERAP2","FOS","GADD45B","GALNT10","GBP1","GBP2",
             "HLA-A","HLA-C","HLA-DRA","HLA-E","ICAM1","IFI16","IFITM3","IL15","IRF1","IRF2",
             "ISG15","JAK2","JUN","JUNB","KLF4","KLF6","KLF7","LAP3","MAP3K5","MICAL2","MX1",
             "NEDD9","PFKFB3","PLAUR","PLSCR1","PMAIP1","PSMB8","PSME1","PSTPIP2","RBCK1",
             "SECTM1","SMURF2","SOD2","SP100","SP110","STAT1","STAT3","STK38L","TBC1D8","TGFBI",
             "TNFAIP2","TNFSF10","VCAN")
all_tar2 <- c("ADAM19","AHR","ALOX5AP","AMPD3","BHLHE40","BID","BIRC2","BMPR2","CD82",
              "CFLAR","CHST11","DDIT4","ELK3","FOS","HMOX1","ICAM1","IER3","IFNGR2","IRF1",
              "ITGA5","ITGAV","IVNS1ABP","KLF10","KLF7","LIMK2","LYN","MAP3K5","MICAL2","NAMPT",
              "NEDD9","NFKB1","NFKB2","NFKBIA","NFKBIZ","NINJ1","PALLD","PDLIM7","PFKFB3","PLAUR",
              "S100A8","S100A9","SAT1","SKIL","SLC25A37","SMAD3","SMAD7","SMURF2","STAT5A",
              "STK38L","SUSD6","TBC1D8","TGFBI","TGFBR1","TNFAIP2","TNFAIP3","TNFAIP8","TNIP1",
              "TNS1","ULK1","VDR","VEGFA","WTAP")

ct_keep <- c("Cytotoxic CD8 T", "NK", "CD16 Monocyte", "pDC", "CD14 Monocyte")
sub <- subset(pbmc1, subset = celltype %in% ct_keep & mutation %in% c(grp_hc, grp_lp, grp_ps))
sub$celltype <- droplevels(sub$celltype)
expr <- GetAssayData(sub, assay = "RNA", slot = "data")

get_cells <- function(g, ct) colnames(sub)[sub$mutation == g & sub$celltype == ct]

######1 scoring
hk_gene <- intersect(house_keep, rownames(expr))                                     # HK genes present in expr
hk_lin <- Matrix::colMeans(expm1(as.matrix(expr[hk_gene, , drop = FALSE])))          # per-cell HK baseline in linear scale
stopifnot(all(is.finite(hk_lin)), min(hk_lin) > 0)                                   # baseline must be usable

score_block <- function(group, senders, receiver, ligand, receptors, tars, housenorm = TRUE) {
  sc <- colnames(sub)[sub$mutation == group & sub$celltype %in% senders]             # sender cells, types merged in-group
  rc <- get_cells(group, receiver)                                                   # receiver cells of the same group
  if (length(sc) < min_cells || length(rc) < min_cells) return(NULL)                 # drop block if too few cells
  
  cell_val <- function(genes, cells) {                                               # one value per cell for a gene set
    genes <- intersect(genes, rownames(expr))                                        # keep genes present in expr
    if (length(genes) < 1) return(rep(NA_real_, length(cells)))                      # empty set -> NA
    if (!housenorm) return(as.numeric(Matrix::colMeans(expr[genes, cells, drop = FALSE])))  # raw log-scale mean
    num <- colMeans(expm1(as.matrix(expr[genes, cells, drop = FALSE])))               # linear mean over the gene set
    as.numeric(num) / as.numeric(hk_lin[cells])                                       # divide by the cell's own HK baseline
  }
  
  K  <- mean(cell_val(ligand, sc))                                                   # ligand layer: scalar over all sender cells
  R  <- cell_val(receptors, rc)                                                      # receptor layer: per receiver cell
  T_ <- cell_val(tars, rc)                                                           # target layer: per receiver cell
  stopifnot(length(R) == length(rc), length(T_) == length(rc))                       # guard orientation
  
  data.frame(cell = rc, group = group,
             block = paste(if (ligand == "IFNG") "LPIN2" else "PSTPIP1", ligand),
             ligand = ligand, sender = paste(senders, collapse = " + "),
             n_sender = length(sc), K = K, R = R, T = T_,
             S_int = K * R, S_all = K * (wR * R + wT * T_),
             stringsAsFactors = FALSE)
}

build_res <- function(housenorm = TRUE) {                                            # four blocks, then rbind
  r <- rbind(
    score_block(grp_lp, c("Cytotoxic CD8 T", "NK"), "CD14 Monocyte", L1, R1, all_tar,  housenorm),
    score_block(grp_ps, c("CD16 Monocyte", "pDC"),   "CD14 Monocyte", L2, R2, all_tar2, housenorm),
    score_block(grp_hc, c("Cytotoxic CD8 T", "NK"), "CD14 Monocyte", L1, R1, all_tar,  housenorm),
    score_block(grp_hc, c("CD16 Monocyte", "pDC"),   "CD14 Monocyte", L2, R2, all_tar2, housenorm))
  r$housenorm <- housenorm                                                           # record which normalization was used
  rownames(r) <- NULL
  r
}

res1 <- build_res(TRUE)                                                              # HK ratio normalization
res2 <- build_res(FALSE)                                                             # plain log-scale mean, no HK

for (nm in c("res1", "res2")) {
  r <- get(nm)
  cat("=====", nm, "housenorm =", unique(r$housenorm), "=====\n")
  print(unique(r[, c("block", "group", "n_sender", "K")]))                           # K must be unique inside each block
  print(tapply(r$S_all, list(r$block, r$group), mean))                               # mean S_all per block x group
  cat("frac S_all < 0:", mean(r$S_all < 0), "\n")                                    # negatives expected only for res2
}

######2 visualization
plot_comm <- function(pos, titles, score_var = c("S_all", "S_int"), box_width = 0.45,
                      fill = c(HC = "gray90", Patient = "#FEC260"),
                      pt_size = 0.63, pt_col = "#FEC260", pt_alpha = 0.45,
                      split_by = c("none", "R", "T"),
                      split_pal = c(Low = "#6699CC", High = "#EC706E"),
                      size_by = c("none", "R", "T"), size_range = c(0.3, 1.8),
                      show_legend = FALSE,
                      line_col = "black", band_fill = "grey75",
                      band_alpha = 0.30, band_level = 0.99) {
  score_var <- match.arg(score_var); split_by <- match.arg(split_by); size_by <- match.arg(size_by)
  inflam_col <- "auc_Inflammatory"                                                   # inflammatory score column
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
  mk_box <- function(d, ti) {                                                        # HC vs patient boxplot
    p <- tryCatch(wilcox.test(d[[score_var]] ~ d$grp)$p.value, error = function(e) NA_real_)
    ggplot(d, aes(x = grp, y = .data[[score_var]], fill = grp)) +
      geom_boxplot(width = box_width, outlier.size = 0.2, outlier.alpha = 0.3,
                   colour = "black", linewidth = 0.4) +
      scale_fill_manual(values = fill) +
      annotate("text", x = 1.5, y = Inf, vjust = 1.6, size = 3.2,
               label = paste0("Wilcoxon p = ", signif(p, 3))) +
      scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
      labs(title = ti, x = NULL, y = score_var) + thm
  }
  mk_sc <- function(d, ti) {                                                         # score vs inflammatory scatter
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
    g <- ggplot(d, base_aes)
    if (split_by == "none" && size_by == "none") {
      g <- g + geom_point(colour = pt_col, size = pt_size, alpha = pt_alpha)
    } else if (split_by == "none") {
      g <- g + geom_point(aes(size = .data[[size_by]]), colour = pt_col, alpha = pt_alpha) +
        scale_size_continuous(range = size_range, name = paste0(size_by, " level"))
    } else if (size_by == "none") {
      g <- g + geom_point(aes(colour = split), size = pt_size, alpha = pt_alpha) +
        scale_colour_manual(values = split_pal, name = paste0(split_by, " level"))
    } else {
      g <- g + geom_point(aes(colour = split, size = .data[[size_by]]), alpha = pt_alpha) +
        scale_colour_manual(values = split_pal, name = paste0(split_by, " level")) +
        scale_size_continuous(range = size_range, name = paste0(size_by, " level"))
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
      labs(title = ti, subtitle = "Patient only",
           x = score_var, y = "auc_Inflammatory") + thm
  }
  pat <- subset(pos, grp == "Patient")
  pat$inflam <- as.numeric(pbmc1@meta.data[pat$cell, inflam_col])
  figs <- list()
  for (b in blk) {
    figs[[paste(b, "box", sep = "_")]] <- mk_box(subset(pos, block == b), titles[[b]])
    figs[[paste(b, "sc",  sep = "_")]] <- mk_sc(subset(pat, block == b), titles[[b]])
  }
  box_tab <- do.call(rbind, lapply(blk, function(b) {                                 # stats for the boxplots
    d <- subset(pos, block == b)
    a <- d[[score_var]][d$grp == "HC"]; c <- d[[score_var]][d$grp == "Patient"]
    data.frame(block = b, score = score_var,
               n_HC = sum(is.finite(a)), n_Patient = sum(is.finite(c)),
               median_HC = median(a, na.rm = TRUE), median_Patient = median(c, na.rm = TRUE),
               p = tryCatch(wilcox.test(a, c)$p.value, error = function(e) NA_real_))
  }))
  cor_tab <- do.call(rbind, lapply(blk, function(b) {                                 # stats for the scatters
    d <- subset(pat, block == b)
    x <- d[[score_var]]; y <- d$inflam; ok <- is.finite(x) & is.finite(y)
    data.frame(block = b, score = score_var, n = sum(ok),
               rho = if (sum(ok) > 3) suppressWarnings(cor(x[ok], y[ok], method = "spearman")) else NA_real_,
               p = tryCatch(suppressWarnings(cor.test(x[ok], y[ok], method = "spearman")$p.value),
                            error = function(e) NA_real_))
  }))
  list(figs = figs, box_tab = box_tab, cor_tab = cor_tab)
}

ttl <- c("LPIN2 IFNG"   = "LPIN2 | CD8 T + NK -> CD14 Mono",
         "PSTPIP1 IL1B" = "PSTPIP1 | CD16 Mono + pDC -> CD14 Mono")

run_plot <- function(r, score_var) plot_comm(r, ttl, score_var = score_var,
                                             box_width = 0.45,
                                             fill = c(HC = "gray90", Patient = "#FEC260"),
                                             pt_size = 0.63, pt_col = "#FEC260", pt_alpha = 0.45,
                                             split_by = "T",
                                             split_pal = c(Low = "#6699CC", High = "#EC706E"),
                                             size_by = "R", size_range = c(0.3, 1.8),
                                             show_legend = TRUE,
                                             line_col = "black", band_fill = "grey75",
                                             band_alpha = 0.30, band_level = 0.99)

out1_int <- run_plot(res1, "S_int")                                                  # HK ratio, ligand/receptor only
out1_all <- run_plot(res1, "S_all")                                                  # HK ratio, three-layer score
out2_int <- run_plot(res2, "S_int")                                                  # plain log mean, ligand/receptor only
out2_all <- run_plot(res2, "S_all")                                                  # plain log mean, three-layer score

panel <- function(out, tag) {                                                        # 2x2 layout for one score set
  p <- (out$figs$`LPIN2 IFNG_box`   / out$figs$`LPIN2 IFNG_sc`) |
    (out$figs$`PSTPIP1 IL1B_box` / out$figs$`PSTPIP1 IL1B_sc`)
  p + plot_annotation(title = tag)
}

p1_int <- panel(out1_int, "housenorm = TRUE | S_int")
p1_all <- panel(out1_all, "housenorm = TRUE | S_all")
p2_int <- panel(out2_int, "housenorm = FALSE | S_int")
p2_all <- panel(out2_all, "housenorm = FALSE | S_all")

p1_int
p1_all
p2_int
p2_all

out1_int$cor_tab; out1_all$cor_tab
out2_int$cor_tab; out2_all$cor_tab

b1 <- out1_all$figs$`LPIN2 IFNG_box`   + theme(legend.position = "none")              # box: drop legend
s1 <- out1_all$figs$`LPIN2 IFNG_sc`
b2 <- out1_all$figs$`PSTPIP1 IL1B_box` + theme(legend.position = "none")              # box: drop legend
s2 <- out1_all$figs$`PSTPIP1 IL1B_sc`

final_fig <- (b1 | s1 | b2 | s2) + plot_layout(widths = c(0.5, 1, 0.5, 1))           # one row, 0.7 / 1 / 0.7 / 1

final_fig

