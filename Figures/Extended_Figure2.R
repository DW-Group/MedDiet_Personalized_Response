# ============================================================
# Extended Data Figure 2
# ============================================================

library(haven)
library(dplyr)
library(tidyr)
library(stringr)
library(tibble)
library(ggplot2)
library(ggbeeswarm)


proj_dir <- "~/ddong/DIRECT-PLUS/Figures_script/"
setwd(proj_dir)
out_dir <- "./results/Extended_Figure2/"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Responder groups 
# ------------------------------------------------------------
load("./data/shared/MIND/MultiMetric_responder_3year.Rdata")  
responder <- responder_wide %>%
  transmute(mid,
            responder_group = factor(case_when(responder == "2" ~ "Responder",
                                               responder == "0" ~ "non-Responder",
                                               TRUE ~ "Others"),
                                     levels = c("Responder", "non-Responder", "Others")))

# ------------------------------------------------------------
# Baseline characteristics 
# ------------------------------------------------------------
BMI_baseline <- read_sas("./data/shared/MIND/bmi/duabasepm.sas7bdat")

alllabels <- data.frame(Label = sapply(BMI_baseline, function(x) {
  l <- attr(x, "label"); if (is.null(l)) NA_character_ else l
})) %>% rownames_to_column("colname")

target_labels <- c("Age", "BMI", "LDL", "LDLc", "LDL/HDL", "hs_CRP", "HOMA-IR")
target_cols <- alllabels %>%
  filter(str_detect(Label, regex(paste(target_labels, collapse = "|"), ignore_case = TRUE))) %>%
  pull(colname) %>%
  unique()

plot_long <- BMI_baseline %>%
  select(any_of(c("mid", target_cols))) %>%
  inner_join(responder, by = "mid") %>%
  pivot_longer(-c(mid, responder_group), names_to = "feature", values_to = "value") %>%
  filter(!is.na(value)) %>%
  left_join(alllabels, by = c("feature" = "colname")) %>%
  mutate(feature_label = ifelse(is.na(Label), feature, Label))

# ------------------------------------------------------------
# Responder vs non-Responder
# ------------------------------------------------------------
p_df <- plot_long %>%
  group_by(feature_label) %>%
  summarise(p = t.test(value[responder_group == "Responder"],
                       value[responder_group == "non-Responder"])$p.value,
            y = max(value), .groups = "drop") %>%
  mutate(label = ifelse(p < 0.05, sprintf("p = %.2f", p), "NS"))
print(p_df)

# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------
cols <- c("Responder" = "#9e2a2b", "non-Responder" = "#335c67", "Others" = "#bdbdbd")

p <- ggplot(plot_long, aes(x = responder_group, y = value, color = responder_group)) +
  geom_boxplot(outlier.shape = NA, width = 0.65, linewidth = 0.6) +
  geom_quasirandom(width = 0.25, alpha = 0.85, size = 1.2) +
  geom_text(data = p_df, aes(x = 1.5, y = y, label = label),
            inherit.aes = FALSE, vjust = 0, size = 3) +
  facet_wrap(~ feature_label, scales = "free_y", nrow = 1) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  scale_color_manual(values = cols) +
  labs(x = NULL, y = NULL, color = NULL) +
  theme_classic(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        axis.text.x = element_text(angle = 35, hjust = 1),
        legend.position = "none")

pdf(paste0(out_dir, "ExtendedFig2_baseline_by_multimetric_responder.pdf"), 14, 5)
print(p)
dev.off()
