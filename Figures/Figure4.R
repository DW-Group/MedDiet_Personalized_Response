# ============================================================
# Figure 4 
#   4a  PCoA centroid trajectories (baseline, 6 and 18 months) per diet group
#   4b  Heatmap of selected features
#   4c  Longitudinal trajectories of six example features
#   4d  GSEA bubble plot of anpan gene-model statistics
#   4e  Mediation heatmap
# ============================================================

library(data.table)
library(dplyr)
library(tidyr)
library(tibble)
library(stringr)
library(vegan)
library(ggplot2)
library(ggnewscale)
library(RColorBrewer)
library(cowplot)

# Use dplyr versions 
select    <- dplyr::select
filter    <- dplyr::filter
rename    <- dplyr::rename
recode    <- dplyr::recode
summarise <- dplyr::summarise
mutate    <- dplyr::mutate
arrange   <- dplyr::arrange
count     <- dplyr::count
lead      <- dplyr::lead


proj_dir <- "~/ddong/DIRECT-PLUS/Figures_script/"
setwd(proj_dir)
fig_dir <- "./results/Figure4/"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# PATHS
# ------------------------------------------------------------
path_meta         <- "./data/shared/personal_info_DIRECT_PLUS.csv"   
path_mgx_0_6      <- "./data/shared/0_6_metadata.tsv"       
path_mgx_0_18     <- "./data/Figure4/0_18_metadata.tsv"
path_micro        <- "./data/shared/all_micro_QCed_beforebatchrm.Rdata"   
path_ec           <- "./data/shared/EC_qced.Rdata"                        
path_path         <- "./data/shared/PATH_qced.Rdata"                      
path_mbx_samples  <- "./data/shared/metabolic_samples.txt"
path_fecal        <- "./data/Figure4/filtered_metabolites_allsample.txt"
path_plasma       <- "./data/shared/filtered_plasma_metabolites_all_afterOrthogonal.txt"
path_fecal_names  <- "./data/shared/fecal_metabolites.txt"
path_plasma_names <- "./data/shared/plasma_metabolites.txt"
path_select       <- "./data/Figure4/select_feature.txt"  
path_mediation    <- "./data/Figure4/mediation_features_results.Rdata"


path_allsample_4a  <- "./data/Figure4/allsample.txt"
path_fecal_xlsx_4a <- "./data/Figure4/BRIG-03-22PHML+ CO DATA TABLES.XLSX"
anpan_dir_4d <- "./data/Figure4/anpan_month6/"   

all_paths <- c(path_meta, path_mgx_0_6, path_mgx_0_18, path_micro, path_ec, path_path,
               path_mbx_samples, path_fecal, path_plasma, path_fecal_names, path_plasma_names,
               path_select, path_mediation, path_allsample_4a, path_fecal_xlsx_4a,
               paste0(anpan_dir_4d, "GSEA/sig_GO_select.csv"))
missing_paths <- all_paths[!file.exists(all_paths)]
if (length(missing_paths) > 0) stop("Missing input files:\n  ", paste(missing_paths, collapse = "\n  "))

complete_only_4a <- FALSE
zscore_4c        <- FALSE

# ------------------------------------------------------------
# Shared settings and metadata
# ------------------------------------------------------------
diet_levels <- c("HDG", "MedDiet", "MedDiet +Polyphenol")
diet_col    <- setNames(c("#c44536", "#e9c46a", "#2a9d8f"), diet_levels)
time_levels <- c(0, 6, 18)

meta <- fread(path_meta) %>%
  transmute(SUBJECT_ID2 = sprintf("DP0%03d", sno),
            Group = factor(diet_levels[group], levels = diet_levels))

# MGX samples: subject, sample, time
mgx_meta <- bind_rows(fread(path_mgx_0_6), fread(path_mgx_0_18)) %>%
  select(SUBJECT_ID2 = Sample_ID, Sample = Sample_ID2, time) %>%
  distinct() %>%
  inner_join(meta, by = "SUBJECT_ID2")
complete_subjects <- mgx_meta %>% count(SUBJECT_ID2) %>% filter(n == 3) %>% pull(SUBJECT_ID2)

# Metabolomics samples: subject, sample, time
mbx_meta <- fread(path_mbx_samples) %>%
  filter(TIME_POINT %in% c("Month 0", "Month 6", "Month 18")) %>%
  transmute(Sample = PARENT_SAMPLE_NAME, SUBJECT_ID2, Type,
            MGX_sample = Sample_ID,
            time = as.numeric(gsub("Month ", "", TIME_POINT))) %>%
  inner_join(meta, by = "SUBJECT_ID2")

# Sample names in the MGX tables that differ from the metadata
fix_mgx_names <- function(m) {
  colnames(m) <- gsub("_Abundance$", "", colnames(m))
  colnames(m) <- dplyr::recode(colnames(m), A900 = "A200", A902 = "A002",
                               A918 = "A218", `A918-218D` = "A218")
  m
}

# Feature tables 
species_mat <- fix_mgx_names(get(load(path_micro)))
ec_mat      <- fix_mgx_names(get(load(path_ec))) * 100
path_mat    <- fix_mgx_names(get(load(path_path))) * 100

read_mbx <- function(path) {
  d <- fread(path, header = TRUE)
  m <- as.matrix(d[, -"PARENT_SAMPLE_NAME"])
  rownames(m) <- d$PARENT_SAMPLE_NAME
  m
}
fecal_mat  <- read_mbx(path_fecal)
plasma_mat <- read_mbx(path_plasma)
fecal_names  <- fread(path_fecal_names)    
plasma_names <- fread(path_plasma_names)

log_ra <- function(m) { m <- as.matrix(m); m[m == 0] <- min(m[m > 0]); log10(m) }

# ============================================================
# 4a: PCoA centroid trajectories
# ============================================================

path_micro_4a     <- path_micro
path_ec_4a        <- path_ec
path_plasma_4a    <- path_plasma
path_mbx_4a       <- path_mbx_samples

samples_4a <- fread(path_allsample_4a) %>%
  filter(time != "Time14", !is.na(group)) %>%
  arrange(sno, sample) %>%
  distinct(sno, time, .keep_all = TRUE) %>%                       # 770 samples
  transmute(Sample = sample, SUBJECT_ID2 = sprintf("DP0%03d", sno),
            Group = factor(diet_levels[group], levels = diet_levels),
            time = c(time0 = 0, Time6 = 6, Time18 = 18)[time])
if (complete_only_4a) {
  samples_4a <- samples_4a %>% group_by(SUBJECT_ID2) %>% filter(n() == 3) %>% ungroup()
}
mbx_samples_4a <- fread(path_mbx_4a) %>%
  inner_join(samples_4a %>% rename(MGX = Sample), by = c("Sample_ID" = "MGX")) %>%
  select(Sample = PARENT_SAMPLE_NAME, Type, Group, time)

pcoa_trajectory <- function(d, smeta, title) {
  mod <- cmdscale(d, k = 2, eig = TRUE)
  var_exp <- round(mod$eig[1:2] / sum(mod$eig) * 100, 1)
  cent <- data.frame(Sample = rownames(as.matrix(d)),
                     PCo1 = mod$points[, 1], PCo2 = mod$points[, 2]) %>%
    inner_join(smeta, by = "Sample") %>%
    group_by(Group, time) %>%
    summarise(x = mean(PCo1), x_se = sd(PCo1) / sqrt(n()),
              y = mean(PCo2), y_se = sd(PCo2) / sqrt(n()), .groups = "drop") %>%
    mutate(Time = factor(time, levels = time_levels,
                         labels = c("Baseline", "6 month", "18 month")))
  segs <- cent %>% arrange(Group, time) %>% group_by(Group) %>%
    mutate(xend = lead(x), yend = lead(y)) %>% filter(!is.na(xend))
  
  ggplot(cent, aes(x = x, y = y, color = Group)) +
    geom_errorbar(aes(ymin = y - y_se, ymax = y + y_se), width = 0, alpha = 0.2) +
    geom_errorbarh(aes(xmin = x - x_se, xmax = x + x_se), height = 0, alpha = 0.2) +
    geom_segment(data = segs, aes(xend = xend, yend = yend),
                 arrow = arrow(length = unit(0.1, "inches")), linewidth = 0.6) +
    geom_point(aes(shape = Time), size = 2.5) +
    scale_color_manual(values = diet_col, name = "Diet Group") +
    scale_shape_manual(values = c(16, 17, 15), name = "Time Point") +
    guides(color = guide_legend(order = 1), shape = guide_legend(order = 2)) +
    labs(title = title, x = paste0("PCo1(", var_exp[1], "%)"),
         y = paste0("PCo2(", var_exp[2], "%)")) +
    theme_cowplot(font_size = 10) +
    theme(plot.title = element_text(size = 10))
}

# Microbiome
mgx_pcoa <- function(path, title) {
  m <- get(load(path))
  colnames(m) <- gsub("_Abundance$", "", colnames(m))
  colnames(m) <- dplyr::recode(colnames(m), `A918-218D` = "A918", `B323-223` = "B323")
  pcoa_trajectory(vegdist(t(m[, samples_4a$Sample]), "bray"), samples_4a, title)
}


mbx_pcoa <- function(path, type, title) {
  d <- fread(path, header = TRUE) %>%
    filter(PARENT_SAMPLE_NAME %in% mbx_samples_4a$Sample[mbx_samples_4a$Type == type])
  m <- as.matrix(d[, -1]); rownames(m) <- d$PARENT_SAMPLE_NAME
  pcoa_trajectory(vegdist(m, "euclidean"), mbx_samples_4a, title)
}

library(readxl)
fecal_sheet <- function(sheet) read_excel(path_fecal_xlsx_4a, sheet = sheet)
fecal_raw   <- fecal_sheet("Batch-normalized Data")
fecal_keep  <- names(which(colSums(is.na(fecal_raw[, -1])) / nrow(fecal_raw) <= 0.2))
fecal_keep  <- fecal_sheet("Chemical Annotation") %>%
  filter(as.character(CHEM_ID) %in% fecal_keep, !grepl("X-", CHEMICAL_NAME)) %>%
  pull(CHEM_ID) %>% as.character()
fecal_smeta <- fecal_sheet("Sample Meta Data") %>%
  filter(TIME_POINT != "Month 14") %>%
  inner_join(samples_4a, by = c("CLIENT_SAMPLE_ID" = "Sample")) %>%
  select(Sample = PARENT_SAMPLE_NAME, Group, time)
fecal_4a <- fecal_sheet("Log Transformed Data") %>%
  filter(PARENT_SAMPLE_NAME %in% fecal_smeta$Sample) %>%
  select(PARENT_SAMPLE_NAME, any_of(fecal_keep))                
fecal_m <- as.matrix(fecal_4a[, -1]); rownames(fecal_m) <- fecal_4a$PARENT_SAMPLE_NAME

p4a_list <- list(mgx_pcoa(path_micro_4a, "Microbial Species"),
                 mgx_pcoa(path_ec_4a, "Microbial Enzyme"),
                 pcoa_trajectory(vegdist(fecal_m, "euclidean"), fecal_smeta, "Fecal Metabolites"),
                 mbx_pcoa(path_plasma_4a, "Plasma", "Plasma Metabolites"))
legend_4a <- get_plot_component(p4a_list[[1]], "guide-box-right")
p4a <- plot_grid(plotlist = c(lapply(p4a_list, `+`, theme(legend.position = "none")),
                              list(legend_4a)),
                 nrow = 1, rel_widths = c(1, 1, 1, 1, 0.5))

# ============================================================
# 4b / 4c: selected features
# ============================================================
select_feat <- fread(path_select) %>% mutate(Feature = gsub("−", "-", Feature))

use_published_subset_4b <- TRUE
ms_ec   <- c("6.3.1.12", "5.4.2.8", "3.5.4.3", "3.5.1.52", "3.2.1.183", "3.2.1.156", "3.1.3.46",
             "3.1.3.37", "3.1.2.27", "2.7.1.16", "2.4.1.7", "2.4.1.243", "2.3.1.38")
ms_path <- c("PWY66-430", "SULFATE-CYS-PWY", "PWY-5345", "PWY0-881", "DAPLYSINESYN-PWY", "PWY-8004",
             "PWY-2942", "GLUDEG-II-PWY", "PWY-6309")
ms_met  <- c("cysteine", "4-methyl-2-oxopentanoate", "2-oxoarginine*", "paraxanthine", "N-acetylhistidine",
             "succinate", "beta-alanine", "2,3-dihydroxyisovalerate", "catechol sulfate",
             "heptadecatrienoate (17:3)*", "2,4-di-tert-butylphenol",
             "linolenate [alpha or gamma; (18:3n3 or 6)]", "urolithin A",
             "octadecanedioylcarnitine (C18-DC)*", "10-undecenoate (11:1n1)", "2-aminobutyrate",
             "S-methylcysteine sulfoxide", "3-hydroxybutyrate (BHBA)", "p-cresol sulfate",
             "4-methylcatechol sulfate", "pipecolate", "2-aminophenol sulfate")
select_feat_4b <- select_feat
if (use_published_subset_4b) {
  select_feat_4b <- select_feat %>% filter(
    Type == "Species" |
      (Type == "EC"      & sub(":.*", "", Feature) %in% ms_ec) |
      (Type == "Pathway" & sub(":.*", "", Feature) %in% ms_path) |
      (Type %in% c("Fecal Metabolites", "Plasma Metabolites") & Feature %in% ms_met))
}
print(table(select_feat_4b$Type))
sel <- function(type) select_feat_4b %>% filter(Type == type)

mgx_c <- mgx_meta %>% filter(SUBJECT_ID2 %in% complete_subjects)
mbx_c <- mbx_meta %>% filter(MGX_sample %in% mgx_c$Sample)

mgx_long <- function(m, rows, labels, type) {
  s <- intersect(colnames(m), mgx_c$Sample)
  v <- log_ra(m)[rows, s, drop = FALSE]
  as.data.frame(v) %>% mutate(Feature = labels) %>%
    pivot_longer(-Feature, names_to = "Sample", values_to = "value") %>%
    inner_join(mgx_c, by = "Sample") %>% mutate(Type = type)
}
mbx_long <- function(m, names, wanted, type, mtype) {
  ids <- names %>% filter(CHEMICAL_NAME %in% wanted, as.character(CHEM_ID) %in% colnames(m))
  s <- intersect(rownames(m), mbx_c$Sample[mbx_c$Type == mtype])
  v <- m[s, as.character(ids$CHEM_ID), drop = FALSE]
  colnames(v) <- ids$CHEMICAL_NAME
  as.data.frame(v) %>% rownames_to_column("Sample") %>%
    pivot_longer(-Sample, names_to = "Feature", values_to = "value") %>%
    inner_join(mbx_c, by = "Sample") %>% mutate(Type = type)
}

# Species rows are matched by name 
species_rows <- function(m, wanted) {
  sapply(wanted, function(w) grep(paste0("^", w, "($|_t__)"), rownames(m), value = TRUE)[1])
}
ec_sel <- sel("EC") %>% mutate(EC_ID = sub(":.*", "", Feature))

long_4b <- bind_rows(
  mgx_long(species_mat, species_rows(species_mat, sel("Species")$Feature),
           sel("Species")$Feature, "Species"),
  mgx_long(ec_mat, ec_sel$EC_ID, ec_sel$Feature, "EC"),
  mgx_long(path_mat, sel("Pathway")$Feature, sel("Pathway")$Feature, "Pathway"),
  mbx_long(fecal_mat,  fecal_names,  sel("Fecal Metabolites")$Feature,  "Fecal Metabolites",  "Fecal"),
  mbx_long(plasma_mat, plasma_names, sel("Plasma Metabolites")$Feature, "Plasma Metabolites", "Plasma")
) %>%
  left_join(select_feat_4b %>% select(Feature, Type, Category), by = c("Feature", "Type"))


drop_categories <- c("Antioxidant Defense", "Nucleic Acid Metabolism", "Nucleotide Metabolism",
                     "Sulfate and Sulfur Metabolism", "Energy Metabolism")
type_labels <- c(Species = "Microbial\nSpecies", EC = "Microbial\nEnzyme",
                 Pathway = "Microbial\nBiochemical Pathways",
                 `Fecal Metabolites` = "Fecal\nMetabolites", `Plasma Metabolites` = "Plasma\nMetabolites")

heat_df <- long_4b %>%
  filter(!Category %in% drop_categories) %>%
  group_by(Type, Category, Feature, Group, time) %>%
  summarise(mean = mean(value, na.rm = TRUE), .groups = "drop") %>%
  group_by(Type, Feature) %>%
  mutate(z = as.numeric(scale(mean))) %>%
  ungroup()

row_order <- heat_df %>%
  filter(Group == "MedDiet +Polyphenol") %>%
  select(Type, Feature, time, z) %>%
  pivot_wider(names_from = time, values_from = z) %>%
  group_by(Type) %>%
  group_modify(~ {
    m <- as.matrix(.x[, -1])
    ord <- if (nrow(m) > 1) hclust(dist(m))$order else 1
    tibble(Feature = .x$Feature[ord])
  }) %>% ungroup()

category_col <- setNames(brewer.pal(4, "Set3"), sort(unique(heat_df$Category)))

plot_4b_layer <- function(type, top = FALSE) {
  d <- heat_df %>% filter(Type == type) %>%
    mutate(Feature = factor(Feature, levels = row_order$Feature[row_order$Type == type]),
           Type = type_labels[type], time = factor(time, levels = time_levels))
  cat_d <- d %>% distinct(Type, Feature, Category) %>% mutate(Group = " ", time = factor("cat"))
  label_fun <- if (type == "Species") function(x) gsub("_", " ", gsub("^s__", "", x)) else waiver()
  ggplot(d, aes(x = time, y = Feature)) +
    geom_tile(aes(fill = z)) +
    scale_fill_viridis_c(option = "viridis", direction = -1, name = "Normalized Value") +
    new_scale_fill() +
    geom_tile(data = cat_d, aes(fill = Category)) +
    scale_fill_manual(values = category_col, limits = names(category_col), name = "Category") +
    facet_grid(Type ~ factor(Group, levels = c(diet_levels, " ")),
               scales = "free_x", space = "free_x") +
    scale_y_discrete(labels = label_fun) +
    labs(x = NULL, y = NULL) +
    theme_cowplot(font_size = 8) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = element_text(size = 7,
                                     face = if (type == "Species") "italic" else "plain"),
          strip.text.x = if (top) element_text(size = 9) else element_blank(),
          strip.background = element_blank(), panel.spacing.x = unit(1, "pt"),
          legend.position = "none")
}
layers_4b <- intersect(names(type_labels), unique(heat_df$Type))
p4b_layers <- lapply(seq_along(layers_4b), function(i) plot_4b_layer(layers_4b[i], top = i == 1))
legend_4b <- get_plot_component(
  plot_4b_layer(layers_4b[1]) + theme(legend.position = "left"), "guide-box-left")
p4b <- plot_grid(
  legend_4b,
  plot_grid(plotlist = p4b_layers, ncol = 1, align = "v", axis = "lr",
            rel_heights = as.numeric(table(factor(heat_df$Type, levels = layers_4b))[layers_4b]) /
              length(time_levels) / length(diet_levels) + c(0.8, rep(0, length(layers_4b) - 1))),
  nrow = 1, rel_widths = c(0.25, 1))

# ============================================================
# 4c: example features over time
# ============================================================
examples_4c <- tribble(
  ~Type,                ~Feature,                                     ~title,
  "Species",            "s__Bifidobacterium_longum",                  "Bifidobacterium longum",
  "Species",            "s__Faecalibacterium_prausnitzii",            "Faecalibacterium prausnitzii",
  "EC",                 "1.1.1.103",                                  "L-threonine 3-dehydrogenase",
  "Pathway",            "DAPLYSINESYN-PWY: L-lysine biosynthesis I",  "L-lysine biosynthesis I",
  "Fecal Metabolites",  "urolithin A",                                "urolithin A",
  "Plasma Metabolites", "2-aminophenol sulfate",                      "2-aminophenol sulfate")
panel_title <- c(Species = "Species", EC = "Microbial Enzyme", Pathway = "Microbial Pathway",
                 `Fecal Metabolites` = "Fecal metabolites", `Plasma Metabolites` = "Plasma Metabolites")

ex <- examples_4c %>% filter(Type == "Species")
long_4c <- bind_rows(
  mgx_long(species_mat, species_rows(species_mat, ex$Feature), ex$Feature, "Species"),
  mgx_long(ec_mat, "1.1.1.103", "1.1.1.103", "EC"),
  mgx_long(path_mat, examples_4c$Feature[4], examples_4c$Feature[4], "Pathway"),
  mbx_long(fecal_mat,  fecal_names,  "urolithin A",           "Fecal Metabolites",  "Fecal"),
  mbx_long(plasma_mat, plasma_names, "2-aminophenol sulfate", "Plasma Metabolites", "Plasma"))
if (zscore_4c) long_4c <- long_4c %>% group_by(Feature) %>% mutate(value = as.numeric(scale(value))) %>% ungroup()

plot_4c <- function(type, feature, title) {
  d <- long_4c %>% filter(Type == type, Feature == feature) %>%
    mutate(Time = factor(time, levels = time_levels))
  ggplot(d, aes(x = Time, y = value, color = Group)) +
    geom_boxplot(aes(group = interaction(Time, Group)), position = position_dodge(0.8),
                 width = 0.7, outlier.shape = NA, fill = NA) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
               size = 0.6, alpha = 0.3) +
    geom_smooth(aes(x = as.numeric(Time), group = Group), method = "lm",
                formula = y ~ poly(x, 2), se = FALSE, linewidth = 0.9) +
    scale_color_manual(values = diet_col, name = "Diet Group") +
    labs(title = panel_title[type], subtitle = str_wrap(title, 22),
         x = "TIME POINT (month)", y = NULL) +
    theme_cowplot(font_size = 9) +
    theme(plot.title = element_text(hjust = 0.5, size = 10),
          plot.subtitle = element_text(hjust = 0.5, size = 9,
                                       face = if (type == "Species") "italic" else "plain"),
          axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none")
}
p4c_list <- lapply(seq_len(nrow(examples_4c)), function(i)
  plot_4c(examples_4c$Type[i], examples_4c$Feature[i], examples_4c$title[i]))
legend_4c <- get_plot_component(p4c_list[[1]] + theme(legend.position = "bottom"),
                                "guide-box-bottom")
p4c <- plot_grid(plot_grid(plotlist = p4c_list, ncol = 2), legend_4c,
                 ncol = 1, rel_heights = c(1, 0.05))

# ============================================================
# 4d: GSEA of the anpan gene model 
# ============================================================

path_gsea_saved_4d <- "./data/Figure4/all_gsea_intervention6month.csv"
path_gsea_out_4d   <- if (file.exists(path_gsea_saved_4d)) path_gsea_saved_4d else
  paste0(fig_dir, "all_gsea_intervention6month_rerun.csv")
sym_strong <- "#"     
sym_weak   <- "*"     

if (!file.exists(path_gsea_out_4d)) {
  message("4d: no saved GSEA output, rerunning fgsea from ", anpan_dir_4d)
  library(fgsea)
  set.seed(2025)
  species_4d <- fread(paste0(anpan_dir_4d, "GSEA/species.txt"), header = FALSE)$V1
  skipped <- character(0)
  gsea_all <- bind_rows(lapply(species_4d, function(sp) {
    go_file   <- paste0(anpan_dir_4d, "model_states_unirefGO_informative/", sp, "_GO.txt")
    stat_file <- paste0(anpan_dir_4d, "model_stats/", sp, "_gene_terms.tsv.gz")
    why <- if (!file.exists(go_file)) "no GO file" else if (!file.exists(stat_file)) "no model_stats file" else
      if (isTRUE(file.size(go_file) == 0)) "empty GO file" else NA
    if (!is.na(why)) { skipped[sp] <<- why; return(NULL) }
    tryCatch({
      go <- melt(fread(go_file, header = FALSE, fill = TRUE), "V1")[value != ""]
      gene_sets <- split(go$value, go$V1)
      st <- fread(stat_file)
      ranks <- setNames(st$statistic, st$gene)
      fgsea(pathways = gene_sets, stats = ranks, minSize = 15, maxSize = 100) %>%
        mutate(species = sp)
    }, error = function(e) { skipped[sp] <<- paste("error:", conditionMessage(e)); NULL })
  }))
  if (length(skipped) > 0) {
    message("4d: skipped ", length(skipped), " of ", length(species_4d), " species")
    print(table(skipped))
    print(head(skipped, 5))
  }
  if (nrow(gsea_all) == 0) stop("No GSEA results: check anpan_dir_4d (", anpan_dir_4d, ")")
  fwrite(gsea_all %>% mutate(leadingEdge = sapply(leadingEdge, paste, collapse = "|")),
         path_gsea_out_4d)
}
message("4d: GSEA results from ", path_gsea_out_4d)
go_cat_4d <- fread(paste0(anpan_dir_4d, "GSEA/sig_GO_select.csv")) %>% select(pathway, category)

gsea_4d <- fread(path_gsea_out_4d) %>%
  filter(grepl("[BP]", pathway, fixed = TRUE), padj < 0.10, !grepl("GGB", species)) %>%
  left_join(go_cat_4d, by = "pathway") %>%
  mutate(GO_Name = sub("^GO:[0-9]+: ", "", pathway),
         species_label = paste0(gsub("_", " ", sub("\\.t__.*", "", species)),
                                " (", sub(".*t__", "", sub("_group$", "", species)), ")"),
         label = ifelse(padj < 0.05, sym_strong, sym_weak)) %>%
  arrange(category, GO_Name)
gsea_4d <- gsea_4d %>%
  mutate(GO_Name = factor(GO_Name, levels = unique(GO_Name)),
         species_label = factor(species_label, levels = sort(unique(species_label))),   # A at bottom, as published
         category = factor(category))

color_nature <- c("#3B4992FF", "#EE0000FF", "#008B45FF", "#631879FF", "#008280FF", "#BB0021FF",
                  "#5F559BFF", "#A20056FF", "#808180FF", "#1B1919FF", "#E18727FF", "#BC3C29FF",
                  "#4294C1FF", "#B26084FF", "#9B972CFF", "#7E6148FF")
col_red_blue <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(2001)

# Category bar as an extra bottom row (" ") of the bubble plot
cat_4d <- gsea_4d %>% distinct(GO_Name, category) %>%
  mutate(species_label = factor(" ", levels = c(" ", levels(gsea_4d$species_label))))
gsea_4d <- gsea_4d %>%
  mutate(species_label = factor(species_label, levels = c(" ", levels(species_label))))

p4d <- ggplot(gsea_4d, aes(x = GO_Name, y = species_label)) +
  geom_tile(data = cat_4d, aes(fill = category), height = 0.5) +
  geom_point(aes(color = ES, size = size), alpha = 0.7) +
  geom_text(aes(label = label), size = 3) +
  scale_fill_manual(values = setNames(color_nature[seq_along(levels(gsea_4d$category))],
                                      levels(gsea_4d$category)), name = "category") +
  scale_color_gradientn(colours = col_red_blue, name = "Enrichment score") +
  scale_size(range = c(4, 8), guide = "none") +
  scale_y_discrete(drop = FALSE,
                   labels = function(x) ifelse(x == " ", "", x)) +
  labs(x = NULL, y = NULL,
       caption = paste0(sym_strong, " FDR < 0.05   ", sym_weak, " FDR < 0.10")) +
  theme_bw(base_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(face = "italic"),
        axis.ticks.y = element_blank())

# ============================================================
# 4e: mediation heatmap 
# ============================================================
library(mma)
load(path_mediation)  

summary_fit <- function(fit) {               
  s <- summary(fit)
  indirect <- data.frame(s$bin.result$results$indirect.effect$pred) %>% rename(indrect = y1.all)
  direct   <- data.frame(s$bin.result$results$direct.effect) %>% rename(direct = y1.pred)
  total    <- data.frame(s$bin.result$results$total.effect) %>% rename(total = y1.pred)
  all <- cbind(total, direct, indirect)
  colnames(all) <- gsub("y1.", "", colnames(all))
  all <- data.frame(t(all))
  all$feature <- rownames(all)
  all %>% mutate(mean_percentage_abs = abs(mean) / (abs(all[2, 2]) + abs(all[3, 2])),
                 type = sub("_.*", "", rownames(all)[4]))
}

outcomes_4e <- c(BMI = "BMI", Triglycerides = "Triglycerides", Cholesterol = "Cholesterol",
                 HDLc = "HDL", LDLc = "LDL", Glucose = "Glucose", Insulin = "Insulin", CRP = "hs-CRP")
layer_4e <- c(Plasma = "Plasma Metabolites", Fecal = "Fecal Metabolites",
              EC = "Microbial Enzyme", Species = "Species")

med_4e <- bind_rows(lapply(names(outcomes_4e), function(b) {
  mb <- paste0("Meta_", b)
  bind_rows(summary_fit(fit_fecal_mma[[mb]]), summary_fit(fit_plasma_mma[[mb]]),
            summary_fit(fit_microbiome_mma[[mb]]), summary_fit(fit_EC_mma[[mb]])) %>%
    filter(feature == "indrect") %>%
    mutate(biomarker = b)
})) %>%
  mutate(sig = sign(upbd) * sign(lwbd) == 1,                 # 95% CI excludes 0
         biomarker = factor(outcomes_4e[biomarker], levels = outcomes_4e),
         type = factor(layer_4e[type], levels = layer_4e))

p4e_heat <- ggplot(med_4e, aes(x = type, y = biomarker, fill = mean_percentage_abs * 100)) +
  geom_tile() +
  geom_text(aes(label = ifelse(sig, "*", "")), size = 4) +
  scale_fill_gradient(low = "white", high = "#905d29", name = "Median Effect (%)") +
  labs(x = NULL, y = NULL) +
  theme_cowplot(font_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

nodes <- data.frame(x = c(0, 1, 2), y = c(0, 1.2, 0),
                    lab = c("Diet intervention", "Mediator", "Outcome"),
                    vj = c(2, -1, 2))
p4e_scheme <- ggplot(nodes, aes(x, y)) +
  annotate("segment", x = c(0.05, 1.05, 0.08), y = c(0.06, 1.14, 0),
           xend = c(0.95, 1.95, 1.92), yend = c(1.14, 0.06, 0),
           arrow = arrow(length = unit(0.08, "in"))) +
  annotate("text", x = 0.6, y = 0.6, label = "Indirect", size = 3) +
  annotate("text", x = 1, y = 0.1, label = "Direct", size = 3) +
  geom_point(size = 5, color = "#1d4e89") +
  geom_text(aes(label = lab, vjust = vj), size = 3) +
  coord_cartesian(xlim = c(-0.5, 2.5), ylim = c(-0.4, 1.6)) +
  theme_void()
p4e <- plot_grid(p4e_heat, p4e_scheme, nrow = 1, rel_widths = c(1, 0.7))

# ============================================================
# Output
# ============================================================
pdf(paste0(fig_dir, "Fig4a_PCoA_trajectories.pdf"), 14, 3.5); print(p4a); dev.off()
pdf(paste0(fig_dir, "Fig4b_feature_heatmap.pdf"), 9, 9);       print(p4b); dev.off()
pdf(paste0(fig_dir, "Fig4c_feature_trajectories.pdf"), 6, 10); print(p4c); dev.off()
pdf(paste0(fig_dir, "Fig4d_GSEA.pdf"), 11, 9);                 print(p4d); dev.off()
pdf(paste0(fig_dir, "Fig4e_mediation_heatmap.pdf"), 7, 4);     print(p4e); dev.off()
