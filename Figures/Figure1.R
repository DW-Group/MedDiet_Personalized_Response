# ============================================================
# Figure 1b-d
#   1b  Individual BMI trajectories + CV       (DIRECT-PLUS top, MIND bottom)
#   1c  Multi-metric responder proportions      (DIRECT-PLUS top, MIND bottom)
#   1d  Baseline characteristics by responder group (DIRECT-PLUS)
# ============================================================

library(haven)
library(data.table)
library(dplyr)
library(tidyr)
library(reshape2)
library(ggplot2)
library(ggbeeswarm)
library(cowplot)


proj_dir <- "~/ddong/DIRECT-PLUS/Figures_script/"
setwd(proj_dir)
outdir <- "./results/Figure1/"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

resp_colors <- c(Responder = "#a06662", `non-responder` = "#4d5c6a", Others = "#bfbebe")


# CV 
calc_cv <- function(delta) {
  delta %>%
    group_by(arm, month) %>%
    summarise(cv = 100 * sd(delta_bmi, na.rm = TRUE) / mean(abs(delta_bmi), na.rm = TRUE),
              .groups = "drop") %>%
    group_by(arm) %>%
    summarise(cv = mean(cv, na.rm = TRUE), .groups = "drop") %>%
    mutate(label = sprintf("CV = %.1f", cv))
}

plot_trajectory <- function(df_long, cv_anno, breaks, colors, ylim = NULL) {
  p <- ggplot(df_long, aes(x = month, y = bmi, color = arm)) +
    geom_line(aes(group = id), alpha = 0.15, linewidth = 0.4) +
    geom_point(alpha = 0.6, size = 1.2) +
    geom_text(data = cv_anno, aes(x = 0, y = Inf, label = label),
              inherit.aes = FALSE, hjust = 0, vjust = 1.2, size = 3.5) +
    facet_wrap(~ arm, nrow = 1) +
    scale_x_continuous(breaks = breaks) +
    scale_color_manual(values = colors) +
    guides(color = "none") +
    labs(x = "Time (Month)", y = "BMI (kg/m^2)") +
    theme_cowplot() +
    theme(strip.background = element_blank())
  if (!is.null(ylim)) p <- p + coord_cartesian(ylim = ylim)
  p
}

# Responder and non-responder
define_responder <- function(change, markers) {
  change <- change %>%
    group_by(arm) %>%
    mutate(across(all_of(markers), ~ .x - mean(.x, na.rm = TRUE))) %>%
    ungroup()
  
  calls <- change %>%
    select(id, arm, all_of(markers)) %>%
    melt(id.vars = c("id", "arm")) %>%
    filter(!is.na(value)) %>%
    group_by(variable, decrease = value < 0) %>%
    mutate(top = quantile(abs(value), 0.5)) %>%
    ungroup() %>%
    mutate(call = case_when(abs(value) > top & value < 0 ~ 1,
                            abs(value) > top & value > 0 ~ 0)) %>%
    dcast(id + arm ~ variable, value.var = "call")
  
  n_up   <- rowSums(calls[, markers] == 1, na.rm = TRUE)
  n_down <- rowSums(calls[, markers] == 0, na.rm = TRUE)
  calls %>%
    mutate(responder = case_when(n_up > 1 & n_down <= 1 ~ "Responder",
                                 n_up <= 1 & n_down > 1 ~ "non-responder",
                                 TRUE ~ "Others"),
           responder = factor(responder, levels = c("Others", "non-responder", "Responder")))
}

plot_responder_frac <- function(responder) {
  frac <- responder %>%
    count(arm, responder) %>%
    group_by(arm) %>%
    mutate(frac = n / sum(n)) %>%
    ungroup()
  ggplot(frac, aes(y = arm, x = frac * 100, fill = responder)) +
    geom_bar(stat = "identity", color = "black") +
    scale_fill_manual(values = resp_colors, breaks = names(resp_colors)) +
    labs(x = "Percentage", y = NULL, fill = "Type") +
    theme_cowplot()
}

# ============================================================
# DIRECT-PLUS
# ============================================================
dp <- fread("./data/shared/biomarkers_data_DIRECT_PLUS.csv") %>%
  left_join(fread("./data/shared/personal_info_DIRECT_PLUS.csv"), by = "sno") %>%
  mutate(id = sno,
         arm = factor(group, levels = 1:3, labels = c("HDG", "MedDiet", "Green-MedDiet")),
         R_LDL_HDL = LDLc / HDLc,
         HOMAIR    = Glucose * Insulin / 405)
dp_colors <- c("#bc4b51", "#f4a259", "#5b8e7d")

# ---- 1b: BMI trajectories (0, 6, 18 months) ----
dp_long <- dp %>% select(id, arm, month = time, bmi = BMI) %>% filter(!is.na(bmi))
dp_cv <- dp_long %>%
  group_by(id) %>%
  mutate(delta_bmi = bmi - bmi[month == 0][1]) %>%
  ungroup() %>%
  filter(month != 0) %>%
  calc_cv()
p1b_dp <- plot_trajectory(dp_long, dp_cv, c(0, 6, 18), dp_colors)

# ---- 1c: responder  ----
dp_markers <- c("BMI", "HOMAIR", "R_LDL_HDL", "CRP")
dp_wide <- dp %>%
  filter(time %in% c(0, 18)) %>%
  select(id, arm, time, all_of(dp_markers)) %>%
  pivot_wider(names_from = time, values_from = all_of(dp_markers), names_sep = "_")
dp_change <- dp_wide %>% select(id, arm)
for (b in dp_markers) dp_change[[b]] <- dp_wide[[paste0(b, "_18")]] / dp_wide[[paste0(b, "_0")]]

dp_responder <- define_responder(dp_change, dp_markers)
p1c_dp <- plot_responder_frac(dp_responder)

# ---- 1d: baseline characteristics by responder group ----
d_features <- c(Age = "Age (year)", BMI = "BMI (kg/m^2)", LDL = "LDL (mg/dL)",
                LDL_HDL = "LDL/HDL", hsCRP = "hs-CRP (mg/L)", HOMAIR = "HOMA-IR")
dp_base <- dp %>%
  filter(time == 0) %>%
  transmute(id, Age = age, BMI, LDL = LDLc, LDL_HDL = R_LDL_HDL, hsCRP = CRP, HOMAIR) %>%
  inner_join(dp_responder %>% select(id, responder), by = "id") %>%
  pivot_longer(names(d_features), names_to = "feature", values_to = "value") %>%
  filter(!is.na(value)) %>%
  mutate(responder = factor(responder, levels = c("Responder", "non-responder", "Others")),
         feature   = factor(feature, levels = names(d_features), labels = d_features))

# t test, Responder vs non-responder
d_p <- dp_base %>%
  group_by(feature) %>%
  summarise(p = t.test(value[responder == "Responder"],
                       value[responder == "non-responder"])$p.value,
            y = max(value), .groups = "drop") %>%
  mutate(label = ifelse(p < 0.05, sprintf("p = %.2f", p), "NS"))

p1d_dp <- ggplot(dp_base, aes(x = responder, y = value, color = responder)) +
  geom_boxplot(outlier.shape = NA, width = 0.65, linewidth = 0.6) +
  geom_quasirandom(width = 0.25, alpha = 0.85, size = 1.2) +
  geom_text(data = d_p, aes(x = 1.5, y = y, label = label),
            inherit.aes = FALSE, vjust = 0, size = 3) +
  facet_wrap(~ feature, scales = "free_y", nrow = 1) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  scale_color_manual(values = resp_colors) +
  labs(x = NULL, y = NULL, color = NULL) +
  theme_cowplot() +
  theme(strip.background = element_blank(),
        axis.text.x = element_text(angle = 35, hjust = 1),
        legend.position = "bottom")

# ============================================================
# MIND
# ============================================================
assignment <- read_sas("./data/shared/MIND/assignment/duamindrand.sas7bdat")
bmi_files <- c(basebmi = "duabasepm", m6bmi = "duamonth6pm", m12bmi = "duamonth12pm",
               m24bmi = "duamonth24pm", m36bmi = "duamonth36pm")
mind_bmi <- assignment %>% select(mid, assignment)
for (v in names(bmi_files)) {
  mind_bmi <- mind_bmi %>%
    left_join(read_sas(paste0("./data/shared/MIND/bmi/", bmi_files[v], ".sas7bdat")) %>%
                select(mid, all_of(v)), by = "mid")
}
mind_bmi <- mind_bmi %>%
  mutate(id = mid,
         arm = factor(assignment, levels = c("Control Diet Group", "MIND Diet Group"),
                      labels = c("Control Diet", "MIND Diet")))
mind_colors <- c("#e76f51", "#2a9d8f")

# ---- 1b: BMI trajectories (0, 6, 12, 24, 36 months) ----
mind_long <- mind_bmi %>%
  select(id, arm, all_of(names(bmi_files))) %>%
  pivot_longer(all_of(names(bmi_files)), names_to = "timepoint", values_to = "bmi") %>%
  mutate(month = c(basebmi = 0, m6bmi = 6, m12bmi = 12, m24bmi = 24, m36bmi = 36)[timepoint]) %>%
  filter(!is.na(bmi))
mind_cv <- mind_long %>%
  group_by(id) %>%
  mutate(delta_bmi = bmi - bmi[month == 0][1]) %>%
  ungroup() %>%
  filter(month != 0) %>%
  calc_cv()
p1b_mind <- plot_trajectory(mind_long, mind_cv, c(0, 6, 12, 24, 36), mind_colors, ylim = c(19, 60))

# ---- 1c: responder ----
prep_lab <- function(lab) {
  dcast(lab, mid ~ LABTEST, value.var = "RESULT") %>%
    transmute(mid,
              Ratio_LDL_HDL = `LDL - Cholesterol (ppt calc)` / `HDL - Cholesterol (ppt)`,
              hsCRP         = `hs-C-Reactive Protein`,
              HbA1c         = `Hemoglobin A1c`)
}
lab_base  <- prep_lab(read_sas("./data/shared/MIND/lab/duabasemindlabres.sas7bdat") %>%
                        filter(LABID == "MEDPACE"))
lab_3year <- prep_lab(read_sas("./data/shared/MIND/lab/duam36mindlabres.sas7bdat"))

mind_markers <- c("BMI", "LDL_HDL", "hsCRP", "HbA1c")
mind_change <- mind_bmi %>%
  transmute(id, mid, arm, BMI = m36bmi - basebmi) %>%
  left_join(lab_base %>% left_join(lab_3year, by = "mid", suffix = c("_base", "_3y")) %>%
              transmute(mid,
                        LDL_HDL = Ratio_LDL_HDL_3y - Ratio_LDL_HDL_base,
                        hsCRP   = log(hsCRP_3y) - log(hsCRP_base),
                        HbA1c   = HbA1c_3y - HbA1c_base),
            by = "mid") %>%
  filter(!is.na(LDL_HDL))                

mind_responder <- define_responder(mind_change, mind_markers)
p1c_mind <- plot_responder_frac(mind_responder)

# ============================================================
# Output
# ============================================================
pdf(paste0(outdir, "Fig1b_BMI_trajectory.pdf"), 9, 7)
print(plot_grid(p1b_dp, plot_grid(p1b_mind, NULL, rel_widths = c(2, 1)),
                ncol = 1, labels = c("DIRECT-PLUS", "MIND"), label_size = 12))
dev.off()

pdf(paste0(outdir, "Fig1c_responder_proportion.pdf"), 5, 5)
print(plot_grid(p1c_dp, p1c_mind, ncol = 1, align = "v",
                labels = c("DIRECT-PLUS", "MIND"), label_size = 12))
dev.off()

pdf(paste0(outdir, "Fig1d_baseline_by_responder.pdf"), 14, 4)
print(p1d_dp)
dev.off()

