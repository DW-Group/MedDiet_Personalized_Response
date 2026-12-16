# ============================================================
# Extended Data Fig. 3  
#   a  Mantel correlations between omics layers 
#   b  PERMANOVA: % variance in species composition (Bray-Curtis) explained by each factor
# ============================================================

library(data.table)
library(dplyr)
library(tibble)
library(vegan)
library(ggplot2)
library(cowplot)
library(scales)
library(haven)
library(readxl)

select    <- dplyr::select
filter    <- dplyr::filter
rename    <- dplyr::rename
mutate    <- dplyr::mutate
summarise <- dplyr::summarise
arrange   <- dplyr::arrange


proj_dir <- "~/ddong/DIRECT-PLUS/Figures_script/"
setwd(proj_dir)
set.seed(123)

# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------
mind_dir          <- "./data/Extended_Figure3/"
path_micro        <- paste0(mind_dir, "MIND_0_4_micro_QCed.Rdata")     # MIND_0_4_micro_QCed.df
path_mgx_meta     <- paste0(mind_dir, "MGX_sample_meta.Rdata")         # samples_Y0_4
path_ec           <- paste0(mind_dir, "EC_qced.Rdata")                 # EC_qced.df
path_path         <- paste0(mind_dir, "PATH_qced.Rdata")               # PATH_qced.df
path_fecal        <- paste0(mind_dir, "Known_allfecalMBX_QCed_afterOrthogonal.txt")
path_fecal_meta   <- paste0(mind_dir, "Fecal_samples.Rdata")           # sample_meta_fecal
path_serum        <- paste0(mind_dir, "Known_allserumMBX_QCed_afterOrthogonal.txt")
path_serum_meta   <- paste0(mind_dir, "serum_samples.Rdata")           # sample_meta_serum
path_assign       <- "./data/shared/MIND/assignment/duamindrand.sas7bdat"
path_basechar     <- "./data/Extended_Figure3/duabasechar.sas7bdat"
path_genetic      <- "./data/Extended_Figure3/MIND4.map_pcs.xlsx"
out_dir           <- "./results/Extended_Figure3/"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Load data
# ------------------------------------------------------------
load(path_micro); load(path_mgx_meta); load(path_ec); load(path_path)
load(path_fecal_meta); load(path_serum_meta)
fecal_mbx <- fread(path_fecal, header = TRUE)
serum_mbx <- fread(path_serum, header = TRUE)

assign_df <- read_sas(path_assign) %>%
  transmute(mid = as.character(mid), age, Group = assignment)
pheno_df <- read_sas(path_basechar) %>%
  transmute(mid = as.character(mid), Female = psv_gender == "Female", basebmi)

genetic <- read_xlsx(path_genetic) %>%
  filter(if_all(PC1:PC10, ~ !is.na(.))) %>%
  mutate(MIND_ID = as.character(MID...12))

# Baseline MGX samples with diet group, age, sex and BMI
mgx_meta <- samples_Y0_4 %>%
  mutate(MIND_ID = as.character(MIND_ID)) %>%
  select(-any_of(c("age", "Group"))) %>%
  left_join(assign_df, by = c("MIND_ID" = "mid")) %>%
  filter(Time %in% c("BL", "Bsl", "Baseline"),
         Group %in% c("Control", "Control Diet Group", "Control Diet", "MIND", "MIND Diet Group", "MIND Diet"))
if (!all(c("Female", "basebmi") %in% colnames(mgx_meta))) {
  mgx_meta <- mgx_meta %>% select(-any_of(c("Female", "basebmi"))) %>%
    left_join(pheno_df, by = c("MIND_ID" = "mid"))
}
mgx_meta <- mgx_meta %>%
  filter(colname %in% colnames(MIND_0_4_micro_QCed.df)) %>%
  mutate(age = as.numeric(age), sex = factor(Female), bmi = as.numeric(basebmi))

fecal_meta <- sample_meta_fecal %>% filter(Group %in% c("Control", "MIND"), Time == "Bsl")
serum_meta <- sample_meta_serum %>% filter(Group %in% c("Control", "MIND"), Time == "Bsl")

# Participants with all layers at baseline
ids <- sort(Reduce(intersect, list(mgx_meta$MIND_ID, fecal_meta$SUBJECT_ID,
                                   serum_meta$SUBJECT_ID, genetic$MIND_ID)))
cat("ED3: baseline participants with all layers:", length(ids), "\n")

mgx_meta   <- mgx_meta   %>% filter(MIND_ID %in% ids)    %>% arrange(MIND_ID) %>% distinct(MIND_ID, .keep_all = TRUE)
fecal_meta <- fecal_meta %>% filter(SUBJECT_ID %in% ids) %>% arrange(SUBJECT_ID)
serum_meta <- serum_meta %>% filter(SUBJECT_ID %in% ids) %>% arrange(SUBJECT_ID)
stopifnot(identical(mgx_meta$MIND_ID, fecal_meta$SUBJECT_ID),
          identical(mgx_meta$MIND_ID, serum_meta$SUBJECT_ID))

micro0 <- MIND_0_4_micro_QCed.df[, mgx_meta$colname, drop = FALSE]
ec0    <- EC_qced.df[,   mgx_meta$colname, drop = FALSE]
path0  <- PATH_qced.df[, mgx_meta$colname, drop = FALSE]
mbx_matrix <- function(d, samples) {
  d <- as.data.frame(d)
  m <- as.matrix(d[match(samples, d$PARENT_SAMPLE_NAME), setdiff(colnames(d), "PARENT_SAMPLE_NAME")])
  rownames(m) <- samples
  m
}
fecal0 <- mbx_matrix(fecal_mbx, fecal_meta$PARENT_SAMPLE_NAME)
serum0 <- mbx_matrix(serum_mbx, serum_meta$PARENT_SAMPLE_NAME)
genetic_pcs <- genetic[match(mgx_meta$MIND_ID, genetic$MIND_ID), paste0("PC", 1:10)] %>% as.data.frame()
stopifnot(!anyNA(fecal0[, 1]), !anyNA(serum0[, 1]), !anyNA(genetic_pcs$PC1))

# ============================================================
# b  PERMANOVA 
# ============================================================
pcoa_axes <- function(X, kmax = 10) {
  m <- cmdscale(vegdist(X, method = "euclidean"), k = min(100, nrow(X) - 1), eig = TRUE)
  var_per <- m$eig / sum(m$eig) * 100
  k <- min(kmax, which(cumsum(var_per) > 50)[1])
  m$points[, 1:k, drop = FALSE]
}
X_fecal <- pcoa_axes(fecal0)
X_serum <- pcoa_axes(serum0)

permanova_one <- function(X) {
  res <- adonis2(t(micro0) ~ as.matrix(X), permutations = 999, method = "bray")
  c(R2 = res$R2[1], p = res$`Pr(>F)`[1])
}
factors <- list(`fecal metabolites (PCoA)` = X_fecal,
                `serum metabolites (PCoA)` = X_serum,
                age = data.frame(age = mgx_meta$age),
                sex = data.frame(sex = as.numeric(mgx_meta$sex)),
                BMI = data.frame(BMI = mgx_meta$bmi),
                `genetics (PC)` = genetic_pcs)
perm <- bind_rows(lapply(names(factors), function(f) {
  r <- permanova_one(factors[[f]])
  data.frame(type = f, variance = 100 * r[["R2"]], pvalue = r[["p"]])
})) %>%
  mutate(significant = case_when(pvalue <= 0.001 ~ "***", pvalue < 0.01 ~ "**",
                                 pvalue <= 0.05 ~ "*", TRUE ~ "")) %>%
  arrange(desc(variance)) %>%
  mutate(type = factor(type, levels = rev(type)))
print(perm)

p_ed3b <- ggplot(perm, aes(x = variance, y = type)) +
  geom_col(fill = "#9e6f62", width = 0.6) +
  geom_text(aes(label = significant), hjust = -0.2, vjust = 0.75) +
  labs(x = "% variance explained (PERMANOVA)", y = NULL) +
  theme_cowplot()

# ============================================================
# a  Mantel correlations
# ============================================================
dist_list <- list(`Species`           = vegdist(t(micro0), "bray"),
                  `EC`                = vegdist(t(ec0),    "bray"),
                  `Pathway`           = vegdist(t(path0),  "bray"),
                  `Fecal metabolites` = vegdist(fecal0,    "euclidean"),
                  `Serum metabolites` = vegdist(serum0,    "euclidean"),
                  `Host genetic`      = vegdist(as.matrix(genetic_pcs), "euclidean"))
lv <- names(dist_list)
mantel_df <- bind_rows(lapply(seq_along(lv)[-length(lv)], function(i) {
  bind_rows(lapply((i + 1):length(lv), function(j) {
    mt <- mantel(dist_list[[i]], dist_list[[j]], method = "pearson", permutations = 999)
    data.frame(Type1 = lv[i], Type2 = lv[j], statistic = mt$statistic, pvalue = mt$signif)
  }))
})) %>%
  mutate(significant = case_when(pvalue <= 0.001 ~ "***", pvalue < 0.01 ~ "**",
                                 pvalue <= 0.05 ~ "*", TRUE ~ ""),
         Type1 = factor(Type1, levels = lv), Type2 = factor(Type2, levels = rev(lv)))
print(mantel_df)

p_ed3a <- ggplot(mantel_df, aes(x = Type1, y = Type2, fill = statistic)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.2f", statistic)), size = 4, fontface = "bold") +
  geom_text(aes(label = significant), size = 4, fontface = "bold", vjust = 2) +
  scale_fill_gradientn(colors = c("#333d29", "white", "#582f0e"),
                       values = rescale(c(-0.1, 0, 0.92)), breaks = c(0, 0.4, 0.8),
                       limits = c(-0.1, 0.92), name = "Mantel r") +
  labs(x = NULL, y = NULL) +
  theme_cowplot() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

# ============================================================
# Output
# ============================================================
pdf(paste0(out_dir, "ExtendedFig3a_Mantel.pdf"), 7, 6);      print(p_ed3a); dev.off()
pdf(paste0(out_dir, "ExtendedFig3b_PERMANOVA.pdf"), 5, 4.8); print(p_ed3b); dev.off()
save(ids, perm, mantel_df, file = paste0(out_dir, "MIND_baseline_PERMANOVA_Mantel_objects.Rdata"))
