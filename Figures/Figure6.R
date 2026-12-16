# ============================================================
# Figure 6: 
#   6a  Per-subject strain swap percentage by responder status
#   6b  Odds ratio of subclade switching (responders vs non-responders), per species
# ============================================================

proj_dir <- "~/ddong/DIRECT-PLUS/Figures_script/"
setwd(proj_dir)
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(ggplot2)
  library(ggpubr)
  library(cowplot)
  library(patchwork)
  library(ggnewscale)
  library(ape)
  library(dynamicTreeCut)
  library(vegan)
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

outdir <- "./results/Figure6/"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 6a  swap percentage by responder status
# ============================================================
load("./data/Figure6/swap_0_6.Rdata")   

resp_cols <- c("#b85954", "#4a6475", "grey")
swap_box <- function(var, xlab, resp_level) {
  d <- individual_changes_0_62
  d$grp <- factor(as.character(d[[var]]), levels = c("0", resp_level, "Mid"))
  d <- d %>% filter(!is.na(grp))
  cat("[6a]", var, ":", paste(names(table(d$grp)), table(d$grp), sep = "=", collapse = " "), "\n")
  ggplot(d, aes(x = grp, y = swap, fill = grp)) +
    geom_boxplot(outlier.size = 1) +
    stat_compare_means(comparisons = list(c(1, 2), c(2, 3), c(1, 3)),
                       label.y = c(0.6, 0.65, 0.7), size = 3, method = "wilcox.test") +
    scale_x_discrete(labels = c("0" = "Non-Responder", "1" = "Responder", "2" = "Responder", "Mid" = "Others")) +
    scale_fill_manual(values = resp_cols) +
    scale_y_continuous(limits = c(0, 0.75), breaks = seq(0, 0.6, 0.2)) +
    labs(x = xlab, y = "Swap percentage") +
    guides(fill = "none") +
    theme_cowplot(font_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
}

p6a <- plot_grid(
  swap_box("responder",                  "Responder (Jointly-defined)", "2"),
  swap_box("BMI_percent_adjusted",       "BMI responder",               "1"),
  swap_box("R_LDL_HDL_percent_adjusted", "LDL/HDL responder",           "1"),
  nrow = 1)

pdf(file.path(outdir, "Figure6a_swap_responder.pdf"), width = 9, height = 4.5)
print(p6a)
dev.off()

# ============================================================
# 6b  subclade switching odds ratio
# ============================================================
fisher_clade <- fread("./data/Figure6/fisher_dynamic_per_clade_switchout.csv")

fisher_6b <- fisher_clade %>%
  filter(is.finite(odds_ratio), odds_ratio != 0) %>%
  filter(!duplicated(speName)) %>%               
  filter(odds_ratio > 1) %>%
  arrange(desc(odds_ratio)) %>%
  mutate(sp    = gsub("_", " ", sub("\\.t__SGB.*$", "", speName)),
         sgb   = sub("^.*\\.t__SGB", "", speName),
         label = paste0("<i>", sp, "</i>(", sgb, ")"))
fisher_6b$label <- factor(fisher_6b$label, levels = rev(fisher_6b$label))
print(fisher_6b %>% select(speName, clade, odds_ratio, pvalue))

p6b <- ggplot(fisher_6b, aes(x = odds_ratio, y = label)) +
  geom_point(size = 2) +
  labs(x = "Odds ratio of subclade switching\n(responders vs. non-responders)", y = "Species") +
  theme_cowplot(font_size = 11) +
  theme(panel.grid.major = element_line(color = "grey90"),
        axis.text.y = ggtext::element_markdown())

pdf(file.path(outdir, "Figure6b_subclade_switch_OR.pdf"), width = 6, height = 5)
print(p6b)
dev.off()
