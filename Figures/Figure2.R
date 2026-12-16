# ============================================================
# Figure 2: prediction of responders from baseline multi-omics
#   2a  AUC by data type, responder (DIRECT-PLUS)
#   2b  ROC curves, responder (DIRECT-PLUS)
#   2c  Summed feature importance by data type, model 7 (DIRECT-PLUS)
#   2d  Mean AUC by data type for each outcome (DIRECT-PLUS)
#   2e  AUC by data type, responder (MIND)
#   2f  Summed feature importance by data type, model 7 (MIND)
# ============================================================

library(data.table)
library(dplyr)
library(tidyr)
library(tibble)
library(stringr)
library(ggplot2)
library(cowplot)
library(caret)
library(randomForest)
library(mRMRe)
library(pROC)

proj_dir <- "~/ddong/DIRECT-PLUS/Figures_script/"
setwd(proj_dir)
run_models <- FALSE

dp_dir   <- "./data/Figure2/DP_mRMR_RF/"
mind_dir <- "./data/Figure2/MIND_GlobalFeatureCV/"
mind_feature_file <- "./data/Figure2/model_inputs/MIND_allfeature.Rdata"
fig_dir  <- "./results/Figure2/"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

topN_list <- seq(5, 100, 5)

# ------------------------------------------------------------
# Model labels and colors
# ------------------------------------------------------------
dp_group <- function(x) str_extract(x, "^[^_]+_[^_]+")
dp_models <- c("1_ACM"          = "1. Participants' characteristics",
               "2_1+Diet"       = "2. 1+Food from FFQ",
               "4_2+Host"       = "3. 2+Host genetics",
               "5_2+Microbiome" = "4. 2+Microbiome",
               "6_2+Fecal"      = "5. 2+Fecal metabolites",
               "7_2+Plasma"     = "6. 2+Plasma metabolites",
               "8_All"          = "7. All")
mind_models <- c("ACM"                = "1. Participants' characteristics",
                 "ACM+FFQ"            = "2. 1+Food from FFQ",
                 "ACM+FFQ+Genetics"   = "3. 2+Host genetics",
                 "ACM+FFQ+Microbiome" = "4. 2+Microbiome",
                 "ACM+FFQ+Fecal"      = "5. 2+Fecal metabolites",
                 "ACM+FFQ+Serum"      = "6. 2+Serum metabolites",
                 "AllOmics"           = "7. All")
model_colors <- c("#6C6E68", "#C19F77", "#FF9D5C", "#B07AA1", "#76B7B2", "#59A14F", "#7C8FB5")

type_colors <- c("Participants' characteristics" = "#6C6E68",
                 "Food from FFQ"                 = "#C19F77",
                 "Host Genetics"                 = "#FF9D5C",
                 "Microbiome Species"            = "#B07AA1",
                 "Fecal metabolites"             = "#76B7B2",
                 "Plasma metabolites"            = "#59A14F",
                 "Serum metabolites"             = "#59A14F")

dp_outcomes <- c(BMI_percent_adjusted       = "BMI",
                 CRP_percent_adjusted       = "hs-CRP",
                 HOMAIR_percent_adjusted    = "HOMA-IR",
                 R_LDL_HDL_percent_adjusted = "LDL/HDL",
                 responder                  = "Responder")

# ------------------------------------------------------------
# Random forest with 5-fold CV.
# ------------------------------------------------------------
run_rf <- function(data, target = "responder") {
  y <- factor(ifelse(data[[target]] == 1, "yes", "no"))
  data[[target]] <- NULL
  data$responder <- y
  tc <-trainControl(method = "cv", number = 5, classProbs = TRUE,
                    summaryFunction = twoClassSummary, savePredictions = "final")
  set.seed(2025)
  m <- train(responder ~ ., data = data, method = "rf", metric = "ROC",
             trControl = tc, ntree = 100)
  list(auc  = max(m$results$ROC),
       imp  = varImp(m)$importance %>% rownames_to_column("feature"),
       pred = m$pred %>% select(obs, yes))
}

# mRMR
mrmr_select <- function(data, target, n) {
  a <- mRMR.classic(data = mRMR.data(data = data),
                    target_indices = which(colnames(data) == target),
                    feature_count = n)
  colnames(data)[as.numeric(a@filters[[1]])]
}

# ============================================================
# 1. Models (run_models = TRUE)
# ============================================================
if (run_models) {
  library(compositions)
  library(openxlsx)
  
  # ---------------- DIRECT-PLUS: baseline features ----------------
  load("./data/Figure2/model_inputs/all_micro_QCed_beforebatchrm.Rdata")
  all_micro_QCed.df[all_micro_QCed.df == 0] <- min(all_micro_QCed.df[all_micro_QCed.df != 0]) / 2
  clr_data <- data.frame(t(data.frame(clr(t(all_micro_QCed.df)))))
  clr_data <- clr_data %>% select(grep("A", colnames(clr_data)))
  micro <- data.frame(scale(t(clr_data))) %>% rownames_to_column("Sample_ID") %>%
    filter(grepl("A", Sample_ID))
  micro_meta <- fread("./data/Figure2/model_inputs/MGX_BB4_sample.txt")
  micro$Sample_ID <- micro_meta$Sample_ID[match(micro$Sample_ID, micro_meta$sample)]
  
  # Metabolites (already log-transformed): z-score
  mbx_samples <- fread("./data/shared/metabolic_samples.txt") %>%
    select(PARENT_SAMPLE_NAME, TIME_POINT, Sample_ID)
  fecal <- fread("./data/Figure2/model_inputs/Known_fecalMBX_QCed_afterOrthogonal.txt", header = TRUE) %>%
    left_join(mbx_samples) %>%
    filter(TIME_POINT == "Month 0") %>%
    column_to_rownames("Sample_ID") %>%
    select(-TIME_POINT, -PARENT_SAMPLE_NAME)
  colnames(fecal) <- paste0("Fecal_", colnames(fecal))
  fecal <- data.frame(scale(fecal)) %>% rownames_to_column("Sample_ID")
  
  plasma <- fread("./data/Figure2/model_inputs/Known_plasmaMBX_QCed_afterOrthogonal_removebatch.txt") %>%
    column_to_rownames("V1")
  colnames(plasma) <- mbx_samples$Sample_ID[match(colnames(plasma),
                                                  gsub("-", ".", mbx_samples$PARENT_SAMPLE_NAME))]
  plasma <- plasma %>% select(grep("A", colnames(plasma)))
  rownames(plasma) <- paste0("Plasma_", rownames(plasma))
  plasma <- data.frame(scale(t(plasma))) %>% rownames_to_column("Sample_ID")
  
  # Diet (FFQ items), food groups and diet categories: z-score
  read_diet <- function(file, prefix, id = "SNO", drop_last = FALSE) {
    x <- read.xlsx(file)
    if (drop_last) x <- x[, -ncol(x)]
    x <- x %>% select(-any_of("energy"))
    ids <- x[[id]]
    x <- data.frame(scale(x[, colnames(x) != id]))
    colnames(x) <- paste0(prefix, colnames(x))
    data.frame(sno = ids, x)
  }
  diet     <- read_diet("./data/Figure2/model_inputs/FFQ_all_items_servings_day.xlsx", "Diet_")
  food     <- read_diet("./data/Figure2/model_inputs/Diet_Food_groups.xlsx", "Food_")
  diet_cat <- read_diet("./data/Figure2/model_inputs/food_intake_fenglei.xlsx", "DietCat_", drop_last = TRUE)
  
  # Host genetic PCs: z-score
  load("./data/Figure2/model_inputs/geneticPC.Rdata")
  geneticPC_data <- geneticPC_data %>% select(-c("#FID", "IID"))
  genetic <- data.frame(scale(geneticPC_data[, -1]), sno = geneticPC_data$sno)
  
  # Participants' characteristics (baseline clinical measures, sex, smoking): z-score
  metadata <- fread("./data/Figure2/model_inputs/metadata_personal_biomarker_medication.csv") %>%
    filter(time == 0) %>%
    mutate(SmokeNever = ifelse(Smoking == 1, "Yes", "No"))
  info <- metadata %>% select(Sample_ID, Subject_ID, sno, sex = gender, aFMT, group_type, SmokeNever)
  acm <- data.frame(scale(metadata %>% select(age:Chemerin)))
  colnames(acm) <- paste0("ACM_", colnames(acm))
  acm$sno <- metadata$sno
  
  # Responder (multi-metric, 18 months) and single-marker outcomes
  load("./data/Figure2/model_inputs/responder.Rdata")
  responder <- responder %>%
    mutate(responder = case_when(responder == 0 ~ 0, responder == 2 ~ 1)) %>%
    select(-group_type)
  
  # Participants with all data types
  features <- info %>% inner_join(acm) %>% inner_join(diet) %>% inner_join(food) %>%
    inner_join(genetic) %>% inner_join(micro) %>% inner_join(fecal) %>% inner_join(plasma) %>%
    inner_join(responder) %>% inner_join(diet_cat) %>%
    filter(!duplicated(sno))
  fn <- colnames(features)
  
  # Feature sets; glucose, insulin, BMI, CRP, HDL and LDL are left out of model 1
  load("./data/Figure2/model_inputs/cor_metabolites_high.Rdata")   # highly correlated plasma metabolites
  high_cor_plasma <- paste0("Plasma_", high_cor$CHEM_ID)
  m1 <- c(setdiff(colnames(acm), c("sno", "ACM_Glucose", "ACM_Insulin", "ACM_BMI",
                                   "ACM_CRP", "ACM_HDLc", "ACM_LDLc")), "SmokeNever", "sex")
  m2 <- c(m1, fn[grepl("Diet_", fn)])
  dp_sets <- list(
    "1_ACM"                  = m1,
    "2_1+Diet"               = m2,
    "4_2+Host_genetics"      = c(m2, fn[grepl("geneticPC", fn)]),
    "5_2+Microbiome"         = c(m2, fn[grepl("s__", fn)]),
    "6_2+Fecal_Metabolites"  = c(m2, fn[grepl("Fecal", fn)]),
    "7_2+Plasma_Metabolites" = setdiff(c(m2, fn[grepl("Plasma", fn)]), high_cor_plasma))
  dp_sets[["8_All"]] <- setdiff(unique(unlist(dp_sets)), high_cor_plasma)
  
  # ---------------- DIRECT-PLUS: mRMR + random forest ----------------
  for (outcome in names(dp_outcomes)) {
    out_dir <- paste0(dp_dir, outcome, "/")
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    auc_results <- data.frame(); importance <- data.frame(); predictions <- data.frame()
    
    for (model in names(dp_sets)) {
      d <- features %>% select(sno, all_of(dp_sets[[model]]), all_of(outcome)) %>%
        mutate(across(c(any_of(c("sex", "SmokeNever"))), ~ as.numeric(as.factor(.x)))) %>%
        mutate(across(everything(), as.numeric))
      d <- d[complete.cases(d), ]
      ids <- paste0("ID_", d$sno); d$sno <- NULL
      
      for (n in topN_list) {
        if (n >= ncol(d)) next
        sel <- data.frame(d[, mrmr_select(d, outcome, n), drop = FALSE],
                          responder = d[[outcome]] == 1, row.names = ids, check.names = FALSE)
        file <- paste0(model, "_", n, "_dataall.txt")
        fwrite(sel %>% rownames_to_column("ID"), paste0(out_dir, file), sep = "\t")
        
        rf <- run_rf(sel)
        auc_results <- rbind(auc_results, data.frame(file = file, AUC = rf$auc, number = n, group = dp_group(model)))
        importance  <- rbind(importance, rf$imp %>% mutate(file = file, group = dp_group(model), number = n))
        predictions <- rbind(predictions, rf$pred %>% mutate(file = file, group = dp_group(model), number = n))
      }
    }
    fwrite(auc_results, paste0(out_dir, "RandomForest_all.csv"))
    fwrite(importance,  paste0(out_dir, "allfeature_importance.csv"))
    save(predictions, file = paste0(out_dir, "CV_predictions.Rdata"))
  }
  
  # ---------------- MIND: mRMR + random forest ----------------
  load(mind_feature_file)                                   
  load("./data/shared/MIND/MultiMetric_responder_3year.Rdata")
  mind <- all_feature_intersect.df %>%
    left_join(responder_wide %>%
                transmute(mid = as.character(mid),
                          responder_multi = case_when(responder == "2" ~ 1, responder == "0" ~ 0)),
              by = "mid")
  cn <- colnames(mind)
  acm_m <- cn[grepl("^Lab_", cn)]
  ffq_m <- c(acm_m, cn[grepl("FFQ_", cn)])
  mind_sets <- list(
    "ACM"                = acm_m,
    "ACM+FFQ"            = ffq_m,
    "ACM+FFQ+Genetics"   = c(ffq_m, cn[grepl("Genetic_", cn)]),
    "ACM+FFQ+Microbiome" = c(ffq_m, cn[grepl("s__", cn)]),
    "ACM+FFQ+Fecal"      = c(ffq_m, cn[grepl("Fecal", cn)]),
    "ACM+FFQ+Serum"      = c(ffq_m, cn[grepl("serum_", cn)]))
  mind_sets[["AllOmics"]] <- unique(unlist(mind_sets))
  
  dir.create(mind_dir, recursive = TRUE, showWarnings = FALSE)
  auc_results <- data.frame(); importance <- data.frame()
  for (model in names(mind_sets)) {
    d <- mind %>% select(mid, all_of(mind_sets[[model]]), responder_multi) %>%
      filter(!is.na(responder_multi), !duplicated(mid))
    rownames(d) <- paste0("ID_", d$mid); d$mid <- NULL
    d <- d %>% mutate(across(where(Negate(is.numeric)), ~ as.numeric(as.factor(.x))))
    d <- d[complete.cases(d), ]
    
    done <- c()
    for (n in topN_list) {
      n_use <- min(n, ncol(d) - 2)        
      if (n_use %in% done) next           
      done <- c(done, n_use)
      feats <- mrmr_select(d, "responder_multi", n_use)
      write.csv(feats, file.path(mind_dir, paste0("features_", model, "_Top", n, ".csv")), row.names = FALSE)
      rf <- run_rf(d[, c(feats, "responder_multi")], target = "responder_multi")
      auc_results <- rbind(auc_results, data.frame(Group = model, TopN = n, Fold = "mean", AUC = rf$auc))
      importance  <- rbind(importance, rf$imp %>% mutate(Group = model, TopN = n))
    }
  }
  write.csv(auc_results, file.path(mind_dir, "GlobalFeature_CV_AUCs.csv"), row.names = FALSE)
  write.csv(importance,  file.path(mind_dir, "allimportance.csv"), row.names = FALSE)
}

# ============================================================
# 2. Figures
# ============================================================
auc_boxplot <- function(auc, labels) {
  auc$model <- factor(labels[auc$group], levels = labels)
  ggplot(auc, aes(x = model, y = AUC, fill = model)) +
    geom_boxplot() +
    scale_fill_manual(values = setNames(model_colors, labels), name = "Data Type") +
    labs(x = NULL, y = "AUC") +
    theme_cowplot() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          legend.position = "bottom", legend.direction = "vertical") +
    guides(fill = guide_legend(ncol = 2))
}

importance_bar <- function(imp, type_levels) {
  imp <- imp %>%
    group_by(type) %>% summarise(sum_importance = sum(Overall), .groups = "drop") %>%
    right_join(data.frame(type = type_levels), by = "type") %>%
    mutate(sum_importance = coalesce(sum_importance, 0)) %>%
    arrange(sum_importance) %>%
    mutate(type = factor(type, levels = type))
  ggplot(imp, aes(x = sum_importance, y = type, fill = type)) +
    geom_bar(stat = "identity") +
    scale_fill_manual(values = type_colors, guide = "none") +
    labs(x = "Summed feature importance", y = NULL) +
    theme_cowplot()
}

# ---------------- 2a: DP AUC, responder ----------------
dp_auc <- lapply(names(dp_outcomes), function(o)
  fread(paste0(dp_dir, o, "/RandomForest_all.csv")) %>% mutate(outcome = o)) %>%
  bind_rows() %>%
  filter(group %in% names(dp_models))
p2a <- auc_boxplot(dp_auc %>% filter(outcome == "responder"), dp_models)

# ---------------- 2b: DP ROC, responder ----------------
pred_file <- paste0(dp_dir, "responder/CV_predictions.Rdata")
if (file.exists(pred_file)) {
  load(pred_file)
} else {
  files <- list.files(paste0(dp_dir, "responder"), pattern = "_dataall\\.txt$")
  files <- files[dp_group(files) %in% names(dp_models)]
  predictions <- bind_rows(lapply(files, function(f) {
    d <- fread(paste0(dp_dir, "responder/", f)) %>% column_to_rownames("ID")
    m <- str_match(f, "^(.*)_(\\d+)_dataall\\.txt$")
    run_rf(d)$pred %>% mutate(file = f, group = dp_group(f), number = as.numeric(m[3]))
  }))
  save(predictions, file = pred_file)
}
predictions <- predictions %>% mutate(group = dp_group(group)) %>% filter(group %in% names(dp_models))

roc_df <- predictions %>%
  group_by(group, file) %>%
  group_modify(~ {
    r <- roc(response = .x$obs, predictor = .x$yes, levels = c("no", "yes"),
             direction = "<", quiet = TRUE)
    data.frame(fpr = rev(1 - r$specificities), tpr = rev(r$sensitivities))
  }) %>%
  ungroup()

# Mean curve per model
grid <- seq(0, 1, length.out = 100)
roc_mean <- roc_df %>%
  group_by(group, file) %>%
  group_modify(~ data.frame(fpr = grid,
                            tpr = approx(.x$fpr, .x$tpr, xout = grid, ties = max)$y)) %>%
  group_by(group, fpr) %>%
  summarise(tpr = mean(tpr, na.rm = TRUE), .groups = "drop")

roc_df$model   <- factor(dp_models[roc_df$group], levels = dp_models)
roc_mean$model <- factor(dp_models[roc_mean$group], levels = dp_models)
p2b <- ggplot() +
  geom_line(data = roc_df, aes(x = fpr, y = tpr, color = model, group = file), alpha = 0.2) +
  geom_line(data = roc_mean, aes(x = fpr, y = tpr, color = model), linewidth = 1) +
  scale_color_manual(values = setNames(model_colors, dp_models), name = NULL) +
  labs(x = "1 - Specificity", y = "Sensitivity") +
  theme_cowplot() +
  theme(legend.position = "inside", legend.position.inside = c(0.45, 0.25),
        legend.text = element_text(size = 8))

# ---------------- 2c---------------
load("./data/Figure2/allfeature_name.Rdata")  
dp_types <- c(ACM = "Participants' characteristics", FFQ = "Food from FFQ",
              Genetics = "Host Genetics", Microbiome_Species = "Microbiome Species",
              Fecal_metabolites = "Fecal metabolites", Plasma_metabolites = "Plasma metabolites")
feature_type <- bind_rows(all_feature_names_rename.df %>% select(feature, type),
                          data.frame(feature = c("sexMale", "SmokeNeverYes"), type = "ACM"))
dp_imp <- fread(paste0(dp_dir, "responder/allfeature_importance.csv")) %>%
  filter(group == "8_All") %>%
  filter(number == max(number)) %>%
  left_join(feature_type, by = "feature") %>%
  mutate(type = dp_types[type])
p2c <- importance_bar(dp_imp, unname(dp_types))

# ---------------- 2d----------------
auc_mean <- dp_auc %>%
  group_by(outcome, group) %>%
  summarise(AUC = mean(AUC), .groups = "drop") %>%
  mutate(model   = factor(dp_models[group], levels = dp_models),
         outcome = factor(dp_outcomes[outcome], levels = rev(dp_outcomes)))
p2d <- ggplot(auc_mean, aes(x = model, y = outcome, fill = AUC)) +
  geom_tile(color = "black") +
  geom_text(aes(label = sprintf("%.2f", AUC)), size = 3) +
  scale_fill_gradientn(colors = c("#294869", "#4E79A7", "#76B7B2", "#b3ed9d"), name = NULL) +
  labs(x = NULL, y = NULL) +
  theme_cowplot() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), axis.line = element_blank(),
        axis.ticks = element_blank(), legend.position = "left")

# ---------------- 2e ----------------
mind_auc <- read.csv(file.path(mind_dir, "GlobalFeature_CV_AUCs.csv")) %>%
  rename(group = Group) %>%
  mutate(n_features = mapply(function(g, n)
    nrow(read.csv(file.path(mind_dir, paste0("features_", g, "_Top", n, ".csv")))), group, TopN)) %>%
  arrange(group, TopN) %>%
  distinct(group, n_features, .keep_all = TRUE)
p2e <- auc_boxplot(mind_auc, mind_models)

# ---------------- 2f ----------------
mind_types <- c(Lab = "Participants' characteristics", FFQ = "Food from FFQ",
                Genetic = "Host Genetics", s = "Microbiome Species",
                Fecal = "Fecal metabolites", serum = "Serum metabolites")
mind_imp <- read.csv(file.path(mind_dir, "allimportance.csv")) %>%
  filter(Group == "AllOmics") %>%
  filter(TopN == max(TopN)) %>%
  mutate(type = mind_types[sub("_.*", "", gsub("`", "", feature))])
p2f <- importance_bar(mind_imp, unname(mind_types))

# ---------------- Output ----------------
pdf(paste0(fig_dir, "Fig2.pdf"), 16, 10)
print(plot_grid(p2a, p2b, p2c, p2d, p2e, p2f, ncol = 3, labels = letters[1:6],
                rel_heights = c(1, 1), align = "h", axis = "b"))
dev.off()

# Numbers behind the panels
fwrite(auc_mean %>% select(outcome, model, AUC), paste0(fig_dir, "Fig2d_mean_AUC.csv"))
