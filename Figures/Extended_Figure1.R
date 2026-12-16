library(haven)
library(data.table)
library(reshape2)  
library(dplyr)
library(ggplot2)
library(ggpubr)


proj_dir <- "~/ddong/DIRECT-PLUS/Figures_script/"
setwd(proj_dir)
out_dir <- "./results/Extended_Figure1/"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# DIRECT-PLUS
# ============================================================
metadata <- fread("./data/shared/biomarkers_data_DIRECT_PLUS.csv")
basemeta <- fread("./data/shared/personal_info_DIRECT_PLUS.csv")
metadata <- metadata %>% left_join(basemeta, by = "sno")
metadata <- metadata %>% mutate(group_type = case_when(
  group == 1 ~ "Healthy Dietary Guidelines",
  group == 2 ~ "MedDiet",
  group == 3 ~ "Green-MedDiet"
))
metadata$group_type <- factor(metadata$group_type,
                              levels = c("Healthy Dietary Guidelines", "MedDiet", "Green-MedDiet"))
metadata <- metadata %>% mutate(R_LDL_HDL = LDLc / HDLc)
metadata <- metadata %>% mutate(HOMAIR = Glucose * Insulin / 405)

bio_dp <- c("HOMAIR", "R_LDL_HDL", "CRP")

select.df <- metadata %>% select(sno, time, group_type, one_of(bio_dp))
select.df$time <- as.numeric(as.character(select.df$time))   
select.df$sno <- factor(select.df$sno)

melt_dp <- melt(select.df, id.vars = c("sno", "time", "group_type"),
                variable.name = "outcome", value.name = "value")
melt_dp <- melt_dp %>% filter(!is.na(value))

plot_dp <- list()
for (i in bio_dp) {
  data <- melt_dp %>% filter(outcome == i)
  plot_dp[[i]] <- ggplot(data, aes(x = time, y = value, color = group_type)) +
    geom_line(aes(group = sno), alpha = 0.1) +
    geom_point(alpha = 0.6, size = 1) +
    facet_wrap(~group_type, ncol = 3) +
    scale_color_manual(values = c("#bc4b51", "#f4a259", "#5b8e7d")) +
    theme_classic() + scale_x_continuous(breaks = c(0, 6, 18))+
    theme(
      strip.background = element_blank(),
      strip.text = element_text(size = 11, face = "bold"),
      legend.position = "none"
    ) +
    ylab(i) +
    xlab("Time (Month)")
}

# ============================================================
# MIND
# ============================================================
baseline_lab_measure <- read_sas("./data/shared/MIND/lab/duabasemindlabres.sas7bdat")
month3_lab_measure   <- read_sas("./data/shared/MIND/lab/duam3mindlabres.sas7bdat")
year3_lab_measure    <- read_sas("./data/shared/MIND/lab/duam36mindlabres.sas7bdat")
assignment <- read_sas("./data/shared/MIND/assignment/duamindrand.sas7bdat")

baseline_lab_MEDPACE <- baseline_lab_measure %>% filter(LABID == "MEDPACE")
lab_base.df <- dcast(baseline_lab_MEDPACE, mid ~ LABTEST, value.var = "RESULT")
lab_3month.df <- dcast(month3_lab_measure, mid ~ LABTEST, value.var = "RESULT")
lab_3year.df <- dcast(year3_lab_measure, mid ~ LABTEST, value.var = "RESULT")

extract_lab <- function(df, time_label) {
  df %>%
    mutate(
      Ratio_LDL_HDL = `LDL - Cholesterol (ppt calc)` / `HDL - Cholesterol (ppt)`,
      hsCRP         = `hs-C-Reactive Protein`,
      HbA1c         = `Hemoglobin A1c`
    ) %>%
    select(mid, Ratio_LDL_HDL, hsCRP, HbA1c) %>%
    mutate(time = time_label)
}

lab_long <- bind_rows(
  extract_lab(lab_base.df, "Baseline"),
  extract_lab(lab_3month.df, "3 Months"),
  extract_lab(lab_3year.df, "36 Months")
)

lab_long <- lab_long %>% left_join(assignment, by = "mid")
lab_long$time <- factor(lab_long$time, 
                        levels = c("Baseline", "3 Months", "36 Months"),
                        labels = c("0", "3", "36"))
lab_long$assignment <- factor(lab_long$assignment,
                              levels = c("Control Diet Group", "MIND Diet Group"),
                              labels = c("Control Diet", "MIND Diet"))

bio_mind <- c("HbA1c", "Ratio_LDL_HDL", "hsCRP")

melt_mind <- lab_long %>%
  select(mid, time, assignment, all_of(bio_mind)) %>%
  melt(id.vars = c("mid", "time", "assignment"),
       variable.name = "outcome", value.name = "value")
melt_mind <- melt_mind %>%
  filter(!(outcome == "hsCRP" & value > 25)) %>%
  filter(!is.na(value))

plot_mind <- list()
for (i in bio_mind) {
  data <- melt_mind %>% filter(outcome == i)
  plot_mind[[i]] <- ggplot(data, aes(x = time, y = value, color = assignment)) +
    geom_line(aes(group = mid), alpha = 0.1) +
    geom_point(alpha = 0.6, size = 1) +
    facet_wrap(~assignment, ncol = 2) +
    scale_color_manual(values = c("#e8927c", "#5ba08a")) +
    theme_classic() +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(size = 11, face = "bold"),
      legend.position = "none"
    ) +
    ylab(i) +
    xlab("Time (Month)")
  
}

# ============================================================
# Combine: left = DIRECT-PLUS, right = MIND
# ============================================================
col_dp   <- ggarrange(plotlist = plot_dp[bio_dp], ncol = 1)
col_mind <- ggarrange(plotlist = plot_mind[bio_mind], ncol = 1)

pdf(paste0(out_dir, "Extend_figure1_combined_biomarker_DIRECTPLUS_MIND.pdf"), 11, 8)
ggarrange(col_dp, col_mind, ncol = 2, widths = c(3, 2),
          labels = c("DIRECT-PLUS", "MIND"), font.label = list(size = 14))
dev.off()
