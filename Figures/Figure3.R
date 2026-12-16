# ============================================================
# Figure 3: 
#   3a  Mantel correlations between omics layers
#   3b  Microbiome PCoA with metabolite correlation 
#   3c  PERMANOVA
#   3d  Fecal-plasma correlation of the same metabolite
#   3e  PCoA of paired fecal and plasma metabolomes
# ============================================================

library(data.table)
library(dplyr)
library(tidyr)
library(tibble)
library(vegan)
library(ggplot2)
library(ggrepel)
library(ggnewscale)
library(ggridges)
library(cowplot)
library(scales)
library(stringr)

proj_dir <- "~/ddong/DIRECT-PLUS/Figures_script/"
setwd(proj_dir)
fig_dir <- "./results/Figure3/"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# PATHS
# ------------------------------------------------------------
path_mgx_map      <- "./data/Figure3/MGX_BB4_sample.txt"
path_micro        <- "./data/shared/all_micro_QCed_beforebatchrm.Rdata"         
path_ec           <- "./data/shared/EC_qced.Rdata"                              
path_path         <- "./data/shared/PATH_qced.Rdata"                         
path_micro_pcoa   <- "./data/Figure3/baseline_micro_PCoA.Rdata"                 
path_genetic_vec  <- "./data/Figure3/DIRECT_PLUS_PCA.eigenvec"
path_genetic_val  <- "./data/Figure3/DIRECT_PLUS_PCA.eigenval"
path_mbx_samples  <- "./data/shared/metabolic_samples.txt"
path_plasma       <- "./data/shared/filtered_plasma_metabolites_all_afterOrthogonal.txt"
path_fecal        <- "./data/shared/filtered_fecal_metabolites_baseline.txt"
path_fecal_names  <- "./data/shared/fecal_metabolites.txt"               
path_plasma_names <- "./data/shared/plasma_metabolites.txt"
path_superpath_col<- "./data/Figure3/superpath_color.Rdata"                    
path_covariates   <- "./data/Figure3/direct_info.Rdata"                         

# ------------------------------------------------------------
# Shared inputs
# ------------------------------------------------------------
mbx_samples <- fread(path_mbx_samples)  
genetic <- fread(path_genetic_vec)
genetic$Sample_ID <- paste0("A", sprintf("%03d", as.numeric(gsub("\\D", "", genetic$IID))))

# Baseline metabolites of one type, rows = Sample_ID
read_mbx <- function(file, type) {
  ids <- mbx_samples %>% filter(Type == type, TIME_POINT == "Month 0") %>%
    select(PARENT_SAMPLE_NAME, Sample_ID)
  fread(file, header = TRUE) %>% inner_join(ids, by = "PARENT_SAMPLE_NAME")
}

load(path_superpath_col)                   

# ============================================================
# 3a, 3c: Mantel tests and PERMANOVA 
# ============================================================
mgx_baseline <- fread(path_mgx_map) %>% filter(TIME_POINT == "Month 0", !duplicated(Sample_ID))
plasma_3ac <- read_mbx(path_plasma, "Plasma")
fecal_3ac  <- read_mbx(path_fecal, "Fecal")

ids <- Reduce(intersect, list(mgx_baseline$Sample_ID, plasma_3ac$Sample_ID,
                              fecal_3ac$Sample_ID, genetic$Sample_ID))

load(path_micro); load(path_ec); load(path_path)
fix_id <- function(x) { colnames(x)[colnames(x) %in% c("A918", "A918-218D")] <- "A218"; x }
species <- fix_id(all_micro_QCed.df)[, ids]
colnames(PATH_qced.df) <- gsub("_Abundance", "", colnames(PATH_qced.df))
ec      <- fix_id(EC_qced.df)[, ids]
pathway <- fix_id(PATH_qced.df)[, ids]

to_matrix <- function(x) x %>% select(-PARENT_SAMPLE_NAME) %>%
  slice(match(ids, Sample_ID)) %>% column_to_rownames("Sample_ID")
plasma_m <- to_matrix(plasma_3ac)
fecal_m  <- to_matrix(fecal_3ac)

genetic_val <- fread(path_genetic_val)
n_pc <- which(cumsum(genetic_val$V1) > 50)[1]
genetic_m <- genetic %>% slice(match(ids, Sample_ID)) %>%
  select(all_of(paste0("PC", seq_len(n_pc))))

# ---- 3a: Mantel (Pearson, 999 permutations) ----
# Bray-Curtis for microbiome layers; Euclidean for metabolites and genetic PCs
dist_list <- list(
  "Microbial species"               = vegdist(t(species), "bray"),
  "Microbial enzymes"               = vegdist(t(ec), "bray"),
  "Microbial biochemical pathways"  = vegdist(t(pathway), "bray"),
  "Fecal metabolites"               = vegdist(fecal_m, "euclidean"),
  "Plasma metabolites"              = vegdist(plasma_m, "euclidean"),
  "Host genetics"                   = vegdist(genetic_m, "euclidean"))
layers <- names(dist_list)

set.seed(2025)
mantel_df <- bind_rows(lapply(seq_along(layers), function(i) {
  bind_rows(lapply(seq_along(layers)[-(1:i)], function(j) {
    m <- mantel(dist_list[[i]], dist_list[[j]], method = "pearson", permutations = 999)
    data.frame(Type1 = layers[i], Type2 = layers[j], statistic = m$statistic, pvalue = m$signif)
  }))
}))
mantel_df <- mantel_df %>%
  mutate(significant = case_when(pvalue <= 0.001 ~ "***", pvalue < 0.01 ~ "**",
                                 pvalue <= 0.05 ~ "*", TRUE ~ ""),
         Type1 = factor(Type1, levels = layers),
         Type2 = factor(Type2, levels = rev(layers)))

p3a <- ggplot(mantel_df, aes(x = Type1, y = Type2, fill = statistic)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.2f", statistic)), size = 3.5, fontface = "bold") +
  geom_text(aes(label = significant), size = 3.5, fontface = "bold", vjust = 2) +
  scale_fill_gradientn(colors = c("#333d29", "white", "#582f0e"),
                       values = rescale(c(-0.1, 0, 0.9)), limits = c(-0.1, 0.9),
                       breaks = c(0, 0.4, 0.8), name = "statistic") +
  labs(x = NULL, y = NULL) +
  theme_cowplot() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

# ---- 3c: PERMANOVA (Bray-Curtis on species, 999 permutations) ----
pcoa_axes <- function(x, k = 10) cmdscale(vegdist(x, "euclidean"), k = k)
cov_load <- new.env(); load(path_covariates, envir = cov_load)
to_A <- function(x) paste0("A", sprintf("%03d", as.numeric(gsub("S", "", x))))
ids_cov <- intersect(to_A(cov_load$direct_info$V1), ids)
covar <- cov_load$dat_direct_t %>%
  mutate(Sample_ID = to_A(id)) %>%
  slice(match(ids_cov, Sample_ID))
species_cov <- t(species[, covar$Sample_ID])

run_permanova <- function(y, x) {
  set.seed(123)
  r <- adonis2(y ~ x, permutations = 999, method = "bray")
  c(R2 = r$R2[1], p = r$`Pr(>F)`[1])
}
permanova <- rbind(
  "Fecal metabolites"  = run_permanova(t(species), pcoa_axes(fecal_m)),
  "Plasma metabolites" = run_permanova(t(species), pcoa_axes(plasma_m)),
  "Host genetics"      = run_permanova(t(species), as.matrix(genetic_m[, 1:10])),
  "Age"                = run_permanova(species_cov, covar$age),
  "Sex"                = run_permanova(species_cov, covar$sex),
  "BMI"                = run_permanova(species_cov, covar$bmi),
  "Metformin"          = run_permanova(species_cov, covar$metformin))
permanova <- data.frame(type = rownames(permanova), variance = permanova[, "R2"] * 100,
                        pvalue = permanova[, "p"]) %>%
  mutate(significant = case_when(pvalue <= 0.001 ~ "***", pvalue < 0.01 ~ "**",
                                 pvalue <= 0.05 ~ "*", TRUE ~ "")) %>%
  arrange(variance) %>%
  mutate(type = factor(type, levels = type))

p3c <- ggplot(permanova, aes(x = variance, y = type)) +
  geom_col(fill = "#a0574f", width = 0.6) +
  geom_text(aes(label = significant), hjust = -0.2) +
  labs(x = "% variance in microbiome", y = NULL) +
  theme_cowplot()

# ============================================================
# 3b: microbiome PCoA + metabolite correlation arrows
# ============================================================
load(path_micro_pcoa)                        
micro_pc <- PCoA_micro_base[, 1:3]
colnames(micro_pc) <- c("Sample_ID", "PCo1", "PCo2")

gen_q <- genetic %>% select(Sample_ID, PC1) %>%
  mutate(PC1_Q = cut(PC1, quantile(PC1, seq(0, 1, 0.25), na.rm = TRUE),
                     include.lowest = TRUE, labels = paste0("Q", 1:4)))


metabolite_arrows <- function(mbx, annotation) {
  d <- micro_pc %>% inner_join(mbx, by = "Sample_ID")
  mets <- setdiff(colnames(mbx), c("Sample_ID", "PARENT_SAMPLE_NAME", "TIME_POINT", "Type"))
  data.frame(CHEM_ID = as.numeric(mets),
             corPC1 = sapply(mets, function(m) cor(d$PCo1, d[[m]], method = "spearman", use = "complete.obs")),
             corPC2 = sapply(mets, function(m) cor(d$PCo2, d[[m]], method = "spearman", use = "complete.obs"))) %>%
    left_join(annotation, by = "CHEM_ID") %>%
    filter(!is.na(SUPER_PATHWAY)) %>%
    group_by(SUPER_PATHWAY) %>%
    mutate(rankPC1 = rank(-abs(corPC1)), rankPC2 = rank(-abs(corPC2)),
           mean_rank = (rankPC1 + rankPC2) / 2) %>%
    filter(mean_rank == min(mean_rank)) %>%
    arrange(rankPC1) %>%
    filter(!duplicated(SUPER_PATHWAY)) %>%
    ungroup()
}

plot_3b <- function(mbx, annotation, label) {
  arrows <- metabolite_arrows(mbx, annotation)
  pts <- micro_pc %>% filter(Sample_ID %in% mbx$Sample_ID) %>% inner_join(gen_q, by = "Sample_ID")
  ggplot() +
    geom_point(data = pts, aes(x = PCo1, y = PCo2, fill = PC1_Q),
               size = 3, alpha = 0.8, shape = 21, color = "black") +
    scale_fill_manual(values = c("#f3d5b5", "#8b5e34", "#583101", "#001219"), name = "Genetic PC1") +
    new_scale_colour() +
    geom_segment(data = arrows, aes(x = 0, y = 0, xend = corPC1, yend = corPC2, color = SUPER_PATHWAY),
                 arrow = arrow(length = unit(0.08, "inches")), linewidth = 0.6, show.legend = FALSE) +
    geom_point(data = data.frame(SUPER_PATHWAY = names(SUPER_PATHWAY_col)),
               aes(x = 0, y = 0, color = SUPER_PATHWAY), shape = 15, alpha = 0) +
    geom_label_repel(data = arrows, aes(x = corPC1, y = corPC2, label = CHEMICAL_NAME, color = SUPER_PATHWAY),
                     size = 2.5, box.padding = unit(0.35, "lines"), point.padding = unit(0.3, "lines"),
                     show.legend = FALSE) +
    scale_color_manual(values = SUPER_PATHWAY_col, limits = names(SUPER_PATHWAY_col),
                       name = "Superclass of metabolites") +
    guides(fill  = guide_legend(order = 1, ncol = 2, title.position = "top"),
           color = guide_legend(order = 2, ncol = 4, title.position = "top",
                                override.aes = list(alpha = 1, size = 5))) +
    scale_y_continuous(sec.axis = dup_axis(name = paste0("Correlation r (", label, ")"))) +
    labs(x = "PCo1 (microbiome)", y = "PCo2 (microbiome)",
         title = paste0("Correlation r (", label, ")")) +
    theme_cowplot() +
    theme(plot.title = element_text(hjust = 0.5, face = "plain", size = 11),
          legend.position = "bottom")
}

fecal_all <- read_mbx(path_fecal, "Fecal")
p3b_fecal  <- plot_3b(fecal_all, fread(path_fecal_names),  "Fecal")
p3b_plasma <- plot_3b(read_mbx(path_plasma, "Plasma"), fread(path_plasma_names), "plasma")

legend_3b <- get_plot_component(p3b_fecal, "guide-box-bottom")
p3b <- plot_grid(plot_grid(p3b_fecal + theme(legend.position = "none"),
                           p3b_plasma + theme(legend.position = "none"), nrow = 1),
                 legend_3b, ncol = 1, rel_heights = c(1, 0.25))

# ============================================================
# 3d: fecal-plasma correlation of the same metabolite 
# ============================================================
plasma_3de <- read_mbx(path_plasma, "Plasma")
fecal_3de  <- read_mbx(path_fecal, "Fecal")
pair_ids  <- intersect(plasma_3de$Sample_ID, fecal_3de$Sample_ID)
pair_mets <- setdiff(intersect(colnames(plasma_3de), colnames(fecal_3de)),
                     c("PARENT_SAMPLE_NAME", "Sample_ID"))
pl <- plasma_3de[match(pair_ids, plasma_3de$Sample_ID), ]
fe <- fecal_3de[match(pair_ids, fecal_3de$Sample_ID), ]

fecal_names <- fread(path_fecal_names)
pair_cor <- data.frame(CHEM_ID = as.numeric(pair_mets),
                       cor = sapply(pair_mets, function(m)
                         cor(fe[[m]], pl[[m]], method = "spearman", use = "complete.obs"))) %>%
  left_join(fecal_names, by = "CHEM_ID")

p3d_density <- ggplot(pair_cor %>% filter(!is.na(SUPER_PATHWAY),
                                          SUPER_PATHWAY != "Partially Characterized Molecules"),
                      aes(x = cor, y = SUPER_PATHWAY, fill = SUPER_PATHWAY)) +
  geom_density_ridges(scale = 1.5, alpha = 0.8) +
  scale_fill_manual(values = SUPER_PATHWAY_col, guide = "none") +
  scale_y_discrete(limits = rev) +
  labs(x = "Correlation between fecal-plasma metabolite pairs", y = NULL) +
  theme_cowplot()

# Wrap long metabolite names at spaces or after hyphens
wrap_name <- function(x, width = 25) gsub("- ", "-", str_wrap(gsub("-", "- ", x), width = width))
top_pairs <- pair_cor %>% arrange(desc(cor)) %>% slice_head(n = 11) %>%
  mutate(label = wrap_name(CHEMICAL_NAME),
         label = factor(label, levels = rev(label)))
p3d_top <- ggplot(top_pairs, aes(x = cor, y = label, color = SUPER_PATHWAY)) +
  geom_point(size = 3) +
  scale_color_manual(values = SUPER_PATHWAY_col, guide = "none") +
  labs(x = NULL, y = NULL) +
  theme_cowplot() +
  theme(panel.grid.major = element_line(color = "gray90"))

p3d <- plot_grid(p3d_density, p3d_top, nrow = 1, rel_widths = c(1, 1))

# ============================================================
# 3e: paired fecal vs plasma metabolome PCoA
# ============================================================
inverse_normal_transform <- function(x) qnorm((rank(x) - 0.5) / length(x))
to_int <- function(d) {
  m <- data.frame(apply(d %>% select(all_of(pair_mets)), 2, inverse_normal_transform),
                  check.names = FALSE)
  rownames(m) <- d$PARENT_SAMPLE_NAME
  m
}
joint <- bind_rows(to_int(pl), to_int(fe)) %>% select(where(~ !any(is.na(.x))))
mod <- cmdscale(vegdist(scale(joint), "euclidean"), k = 2, eig = TRUE)
var_exp <- round(mod$eig[1:2] / sum(mod$eig[mod$eig > 0]) * 100, 1)
joint_pcoa <- data.frame(PARENT_SAMPLE_NAME = rownames(joint),
                         PCo1 = mod$points[, 1], PCo2 = mod$points[, 2]) %>%
  left_join(mbx_samples, by = "PARENT_SAMPLE_NAME")


print(joint_pcoa %>% group_by(Type) %>%
        summarise(n = n(), mean_dist_to_centroid =
                    mean(sqrt((PCo1 - mean(PCo1))^2 + (PCo2 - mean(PCo2))^2))))

p3e <- ggplot(joint_pcoa, aes(x = PCo1, y = PCo2)) +
  geom_line(aes(group = SUBJECT_ID2), color = "grey75", linewidth = 0.3) +
  geom_point(aes(color = Type), size = 1.2) +
  scale_color_manual(values = c(Fecal = "#bb9457", Plasma = "#6096ba"), name = NULL) +
  labs(x = paste0("PCo1 (Metabolome, ", var_exp[1], "%)"),
       y = paste0("PCo2 (Metabolome, ", var_exp[2], "%)")) +
  theme_cowplot() +
  theme(legend.position = "inside", legend.position.inside = c(0.75, 0.12))

# ============================================================
# Output
# ============================================================
pdf(paste0(fig_dir, "Fig3.pdf"), 18, 10)
print(plot_grid(
  plot_grid(p3a, p3b, nrow = 1,
            rel_widths = c(1.5, 2), labels = c("a", "b")),
  plot_grid(p3c, p3d, p3e, nrow = 1, rel_widths = c(0.8, 1.6, 1), labels = c("c", "d", "e")),
  ncol = 1,rel_heights = c(1.2,1)))
dev.off()

fwrite(mantel_df, paste0(fig_dir, "Fig3a_mantel.csv"))
fwrite(permanova, paste0(fig_dir, "Fig3c_permanova.csv"))
fwrite(pair_cor,  paste0(fig_dir, "Fig3d_fecal_plasma_correlation.csv"))
