# ============================================================
# Figure 5:
#   5a  RIBOSYN2-PWY (flavin biosynthesis): scatter plots
#         ΔB. uniformis vs ΔFMN ; ΔEC 2.7.1.161 vs ΔFAD
#   5b  L-tryptophan biosynthesis: scatter ΔEC 4.2.1.20 vs Δindole
#   5c  EC 4.1.99.1 (tryptophanase) x metabolites heatmap 
#   5d  HAllA species x fecal-metabolite change association heatmap 
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(ggplot2)
  library(cowplot)
  library(scales)
})

# Use dplyr versions
select    <- dplyr::select
filter    <- dplyr::filter
rename    <- dplyr::rename
mutate    <- dplyr::mutate
transmute <- dplyr::transmute
summarise <- dplyr::summarise
arrange   <- dplyr::arrange
count     <- dplyr::count
lead      <- dplyr::lead
recode    <- dplyr::recode


proj_dir <- "~/ddong/DIRECT-PLUS/Figures_script/"
setwd(proj_dir)
outdir <- "./results/Figure5/"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

halla_dir <- "./data/Figure5/"
fig5c_fun <- "./functions/Figure5c_EC_species_heatmap_function.R"

# ============================================================
# 5a / 5b  scatter plots of 0 -> 6 month changes
# ============================================================
## ---- metabolite change tables (HAllA inputs; rows = features, cols = B-sample IDs) ----
read_change <- function(f) {
  m <- fread(f) %>% as.data.frame() %>% column_to_rownames("#") %>% as.matrix()
  storage.mode(m) <- "numeric"
  m
}
met_change_EC  <- read_change(file.path(halla_dir, "Change_0_6_fecalmetabolites_match_EC_stratified.txt"))
met_change_spe <- read_change(file.path(halla_dir, "Change_0_6_fecalmetabolites_match_species.txt"))

## ---- EC change (time6 - time0), same as Figure5a_scatterplot_example.R ----
load("./data/Figure5/direct_0_6_fecal_metabolites.RData")   # data_meta_0_6
load("./data/Figure5/EC0_6_nocovariants.Rdata")                  # EC_qced.df
metadata_ec <- fread("./data/shared/0_6_metadata.tsv")
ec_name     <- fread("./data/shared/EC_information.csv")

overlap_sample <- intersect(colnames(EC_qced.df), rownames(data_meta_0_6))
ov_meta <- metadata_ec %>% filter(Sample_ID2 %in% overlap_sample)
ov_meta <- ov_meta %>% filter(Sample_ID %in% names(which(table(ov_meta$Sample_ID) == 2)))
Time0 <- ov_meta %>% filter(time == 0)
Time6 <- ov_meta %>% filter(time == 6)
Time6 <- Time6[match(Time0$Sample_ID, Time6$Sample_ID), ]
stopifnot(identical(Time0$Sample_ID, Time6$Sample_ID))

idx <- match(paste0("EC", rownames(EC_qced.df)), ec_name$ec_id)
EC_qced.df <- EC_qced.df[!is.na(idx), , drop = FALSE]
rownames(EC_qced.df) <- ec_name$ec_full[idx[!is.na(idx)]]


## ---- species (relative abundance, %) at 0 / 6 months for the structural-zero flag ----
load("./data/Figure5/spe0-6_nocorvariants.Rdata")                # spe (species x A/B sample IDs)

## ---- generic scatter ----
#   x0 / x1      : feature values at 0 / 6 months (B-ID names); dx = x1 - x0
#   drop_SZ      : remove subjects with the feature = 0 at both time points ("structural zeros")
#   method       : correlation shown on the panel
#   x_scale      : display scaling of dx (species: % -> proportion)
#   all four method x drop_SZ combinations are printed for reference
scatter_change <- function(x0, x1, ymat, yfeat, xlab, ylab,
                           method = "spearman", drop_SZ = TRUE, x_scale = 1) {
  if (!yfeat %in% rownames(ymat)) stop("not found: ", yfeat)
  ids <- intersect(names(x1), colnames(ymat))
  df <- data.frame(x0 = x0[ids], x1 = x1[ids], y = as.numeric(ymat[yfeat, ids])) %>%
    mutate(x = (x1 - x0) * x_scale, SZ = x0 == 0 & x1 == 0) %>%
    filter(is.finite(x), is.finite(y))
  for (m in c("spearman", "pearson")) for (sz in c(FALSE, TRUE)) {
    d <- if (sz) filter(df, !SZ) else df
    ct <- suppressWarnings(cor.test(d$x, d$y, method = m, exact = FALSE))
    cat(sprintf("  [%s | %s | drop_SZ=%s] n=%d R=%.3f p=%.3g\n", yfeat, m, sz, nrow(d), ct$estimate, ct$p.value))
  }
  if (drop_SZ) df <- filter(df, !SZ)
  ct <- suppressWarnings(cor.test(df$x, df$y, method = method, exact = FALSE))
  lab <- sprintf("R = %.2f, p = %s", ct$estimate, signif(ct$p.value, 2))
  cat(sprintf("[5a/b] %s vs %s : n = %d, %s (%s)\n", xlab, yfeat, nrow(df), lab, method))
  ggplot(df, aes(x, y)) +
    geom_point(size = 1.2, color = "#3d5a80", alpha = 0.8) +
    geom_smooth(method = "lm", se = FALSE, color = "#3d5a80", linewidth = 0.6) +
    annotate("text", x = -Inf, y = Inf, label = lab, hjust = -0.05, vjust = 1.3, size = 2.5, fontface = "italic") +
    labs(x = xlab, y = ylab) +
    theme_classic(base_size = 9)
}

ec_t0 <- function(ec) setNames(as.numeric(EC_qced.df[ec, Time0$Sample_ID2]), Time6$Sample_ID2)
ec_t6 <- function(ec) setNames(as.numeric(EC_qced.df[ec, Time6$Sample_ID2]), Time6$Sample_ID2)
spe_meta <- metadata_ec %>% filter(Sample_ID2 %in% colnames(spe))
spe_meta <- spe_meta %>% filter(Sample_ID %in% names(which(table(spe_meta$Sample_ID) == 2)))
spe_T0 <- spe_meta %>% filter(time == 0)
spe_T6 <- spe_meta %>% filter(time == 6)
spe_T6 <- spe_T6[match(spe_T0$Sample_ID, spe_T6$Sample_ID), ]
stopifnot(identical(spe_T0$Sample_ID, spe_T6$Sample_ID))
cat("[5a] species pairs:", nrow(spe_T0), " in met_change_spe:",
    sum(spe_T6$Sample_ID2 %in% colnames(met_change_spe)), "\n")
spe_t0 <- function(sp) setNames(as.numeric(spe[sp, spe_T0$Sample_ID2]), spe_T6$Sample_ID2)
spe_t6 <- function(sp) setNames(as.numeric(spe[sp, spe_T6$Sample_ID2]), spe_T6$Sample_ID2)


p5a_spe <- scatter_change(spe_t0("s__Bacteroides_uniformis"), spe_t6("s__Bacteroides_uniformis"),
                          met_change_spe, "flavin mononucleotide (FMN)",
                          "Bacteroides uniformis", "Flavin mononucleotide (FMN)",
                          method = "pearson", drop_SZ = FALSE, x_scale = 1 / 100)

ec_rk <- "2.7.1.161: CTP-dependent riboflavin kinase"
p5a_ec  <- scatter_change(ec_t0(ec_rk), ec_t6(ec_rk), met_change_EC, "flavin adenine dinucleotide (FAD)",
                          "EC: 2.7.1.161\nCTP dependent riboflavin kinase", "Flavin adenine dinucleotide (FAD)",
                          method = "spearman", drop_SZ = TRUE)

ec_trp <- grep("^4\\.2\\.1\\.20:", rownames(EC_qced.df), value = TRUE)[1]
p5b     <- scatter_change(ec_t0(ec_trp), ec_t6(ec_trp), met_change_EC, "indole",
                          "EC:4.2.1.20\nTryptophan synthase", "indole",
                          method = "pearson", drop_SZ = TRUE)

pdf(file.path(outdir, "Figure5ab_scatter.pdf"), width = 7.5, height = 2.8)
print(plot_grid(p5a_spe, p5a_ec, p5b, nrow = 1, labels = c("a", "", "b")))
dev.off()

# ============================================================
# 5c 
# ============================================================
fun_lines <- readLines(path.expand(fig5c_fun))
fun_end   <- grep("^}", fun_lines)   # first top-level "}" after the main function = its end
fun_end   <- fun_end[fun_end > grep("^plot_ec_then_species_heatmap_with_tree <- function", fun_lines)][1]
eval(parse(text = fun_lines[1:fun_end]))

fig5c_metabolites <- c("phenylalanine", "tryptophan", "tyramine", "o-tyrosine", "N-acetyltyrosine",
                       "N-acetylphenylalanine", "valerylphenylalanine", "N-butyryl-phenylalanine")

plot_ec_then_species_heatmap_with_tree(
  target_ec_input = "4.1.99.1: Tryptophanase",
  select_feature  = fig5c_metabolites,
  out_pdf         = file.path(path.expand(outdir), "Figure5c_EC41991_species_heatmap.pdf"),
  width = 12, height = 6,
  topN_species = 15,
  q_cut_point  = 0.25,
  fill_metric  = "assoc",
  show_contrib = TRUE,
  ec_qc_file        = "./data/Figure5/humann2_ecs_stratified.QC_ECs_0_6.tsv",
  ec_name_fp        = "./data/shared/EC_information.csv",
  asso_species_fp   = "./data/Figure5/halla_Species_SGB_fecalmetabolties_0_6_new/all_associations.txt",
  asso_ec_fp        = "./data/Figure5/halla_EC_fecalmetabolties_0_6_new/all_associations.txt",
  ec_species_fp     = "./data/Figure5/EC_species.txt",
  strain_tree_rdata = "./data/Figure5/strain_tree.Rdata"
)

# ============================================================
# 5d  HAllA species x fecal metabolites 
# ============================================================
hdir <- file.path(halla_dir, "halla_Species_fecalmetabolties_0_6_new")
sig_cluster <- fread(file.path(hdir, "sig_clusters.txt"))
allasso     <- fread(file.path(hdir, "all_associations.txt"))
select_meta <- fread(file.path(hdir, "select_metabolites.txt"), sep = ";", header = FALSE)
select_spe  <- fread(file.path(hdir, "select_species.txt"),     sep = ";", header = FALSE)

df_long <- sig_cluster %>%
  separate_rows(cluster_X, sep = ";") %>%
  separate_rows(cluster_Y, sep = ";")

select_cluster <- df_long %>%
  filter(cluster_X %in% select_meta$V1, !grepl("GGB", cluster_Y))

select_asso <- allasso %>%
  filter(X_features %in% select_cluster$cluster_X, Y_features %in% select_cluster$cluster_Y,
         !is.na(Y_features))
select_meta <- select_meta %>% filter(V1 %in% select_asso$X_features)
select_spe  <- select_spe  %>% filter(V1 %in% select_asso$Y_features)

select_asso <- select_asso %>%
  mutate(X_features = factor(X_features, levels = select_meta$V1),
         Y_features = factor(Y_features, levels = select_spe$V1),
         X_numeric  = as.numeric(X_features),
         Y_numeric  = as.numeric(Y_features))

select_cluster <- select_cluster %>%
  filter(cluster_X %in% levels(select_asso$X_features), cluster_Y %in% levels(select_asso$Y_features)) %>%
  mutate(new_cluster_rank = match(cluster_rank, sort(unique(cluster_rank))))

block_outline <- select_cluster %>%
  mutate(X_numeric = as.numeric(factor(cluster_X, levels = levels(select_asso$X_features))),
         Y_numeric = as.numeric(factor(cluster_Y, levels = levels(select_asso$Y_features)))) %>%
  group_by(new_cluster_rank) %>%
  summarise(xmin = min(Y_numeric) - 0.5, xmax = max(Y_numeric) + 0.5,
            ymin = min(X_numeric) - 0.5, ymax = max(X_numeric) + 0.5, .groups = "drop") %>%
  mutate(single_cell = (xmax - xmin) == 1 & (ymax - ymin) == 1) %>%  # block of one species x one metabolite
  filter(!single_cell) %>%                                            # single-cell blocks: no outline, no label
  arrange(new_cluster_rank) %>%
  mutate(display_rank = row_number(),                                 # HAllA order among the blocks drawn
         label = ifelse(display_rank <= 10, as.character(display_rank), "–"))

spe_lab <- gsub("_", " ", sub("^s__", "", levels(select_asso$Y_features)))
cat("[5d] metabolites:", nlevels(select_asso$X_features), " species:", nlevels(select_asso$Y_features),
    " blocks:", nrow(block_outline), " (multi-cell blocks drawn; single-cell blocks not drawn:",
    n_distinct(select_cluster$new_cluster_rank) - nrow(block_outline), ")\n")

p5d <- ggplot(select_asso, aes(x = Y_numeric, y = X_numeric, fill = association)) +
  geom_tile() +
  scale_fill_gradientn(name = "Association",
                       colors = c("#0077b6", "white", "#e63946"),
                       values = rescale(c(-0.5, 0, 0.52)),
                       breaks = c(-0.4, -0.2, 0, 0.2, 0.4),
                       limits = c(-0.5, 0.52)) +
  geom_rect(data = block_outline, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            inherit.aes = FALSE, color = "black", fill = NA, linewidth = 0.6) +
  geom_text(data = block_outline, aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = label),
            inherit.aes = FALSE, size = 2.5) +
  scale_y_continuous(breaks = seq_len(nlevels(select_asso$X_features)),
                     labels = levels(select_asso$X_features), expand = c(0, 0)) +
  scale_x_continuous(breaks = seq_len(nlevels(select_asso$Y_features)),
                     labels = spe_lab, expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, vjust = 1, face = "italic"),
        panel.grid = element_blank())

pdf(file.path(outdir, "Figure5d_halla_species_metabolites.pdf"), width = 10, height = 7)
print(p5d)
dev.off()
