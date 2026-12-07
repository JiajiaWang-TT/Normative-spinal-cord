
# install.packages('gamlss')
rm(list = ls())

library(gamlss)
library(ggplot2)
library(reshape2)
library(grid)
library(raincloudplots)
library(commonmark)
library(lmerTest)
library(effectsize)
library(ggrain)
library(ggsci)
library(ggdist)
library(hrbrthemes)
library(coin)
library(bayestestR)
library(MatchIt)
library(dplyr)

# ============================================================
# Paths
# ============================================================
# Run from the repository root. Adjust these paths to match your layout.
project_root <- normalizePath(".", winslash = "/", mustWork = TRUE)
datapath <- file.path(project_root, "data")
setwd(datapath)

source("100.common-variables.r")
source("101.common-functions.r")
source("ZZZ_function.R")
source("300.variables.r")
source("301.functions.r")

feature_path0 <- file.path(project_root, "results")
savepath <- file.path(feature_path0, "statistical_analysis_deviations_across_diseases")

i_zzz_feature <- file.path("Normative_model_fit", "spinalcord")
feature_path <- file.path(feature_path0, i_zzz_feature)

if (!dir.exists(savepath)) {
  dir.create(savepath, recursive = TRUE)
}

setwd(feature_path)
myfile <- list.files()
RDSfile_all <- myfile[grep(myfile, pattern = "our_model.rds$")]

# Excluded variables
Exd_var <- c(
  "Global_feature_meanCT2_lhMeanThickness_loop_our_model.rds",
  "Global_feature_meanCT2_lhVertex_loop_our_model.rds",
  "Global_feature_meanCT2_rhMeanThickness_loop_our_model.rds",
  "Global_feature_meanCT2_rhVertex_loop_our_model.rds",
  "Global_feature_totalSA2_lh_loop_our_model.rds",
  "Global_feature_totalSA2_rh_loop_our_model.rds",
  "aseg.vol.table_EstimatedTotalIntraCranialVol_loop_our_model.rds",
  "aseg.vol.table_cerebellum_WM_loop_our_model.rds",
  "aseg.vol.table_cerebellum_GM_loop_our_model.rds",
  "lh.aparc.thickness.table_eTIV_loop_our_model.rds",
  "rh.aparc.thickness.table_eTIV_loop_our_model.rds",
  "lh.aparc.area.table_eTIV_loop_our_model.rds",
  "rh.aparc.area.table_eTIV_loop_our_model.rds",
  "lh.aparc.volume.table_eTIV_loop_our_model.rds",
  "rh.aparc.volume.table_eTIV_loop_our_model.rds"
)

# ============================================================
# Monte Carlo permutation tests
# ============================================================
monte_carlo_permutation_test <- function(data, feature, group_var, n_perm = 10000) {
  group1 <- data[data[[group_var]] == levels(data[[group_var]])[1], feature]
  group2 <- data[data[[group_var]] == levels(data[[group_var]])[2], feature]
  
  obs_diff <- mean(group2, na.rm = TRUE) - mean(group1, na.rm = TRUE)
  
  all_data <- c(group1, group2)
  n1 <- length(group1)
  n2 <- length(group2)
  
  perm_diffs <- numeric(n_perm)
  for (i in seq_len(n_perm)) {
    permuted_data <- sample(all_data)
    perm_group1 <- permuted_data[1:n1]
    perm_group2 <- permuted_data[(n1 + 1):(n1 + n2)]
    perm_diffs[i] <- mean(perm_group2, na.rm = TRUE) - mean(perm_group1, na.rm = TRUE)
  }
  
  p_value <- (sum(abs(perm_diffs) >= abs(obs_diff)) + 1) / (n_perm + 1)
  
  return(list(
    p_value = p_value,
    obs_diff = obs_diff,
    perm_diffs = perm_diffs
  ))
}

monte_carlo_rank_permutation_test <- function(data, feature, group_var, n_perm = 10000) {
  group1 <- data[data[[group_var]] == levels(data[[group_var]])[1], feature]
  group2 <- data[data[[group_var]] == levels(data[[group_var]])[2], feature]
  
  obs_wilcox <- wilcox.test(group2, group1, exact = FALSE)$statistic
  
  all_data <- c(group1, group2)
  n1 <- length(group1)
  n2 <- length(group2)
  
  perm_stats <- numeric(n_perm)
  for (i in seq_len(n_perm)) {
    permuted_data <- sample(all_data)
    perm_group1 <- permuted_data[1:n1]
    perm_group2 <- permuted_data[(n1 + 1):(n1 + n2)]
    perm_stats[i] <- wilcox.test(perm_group2, perm_group1, exact = FALSE)$statistic
  }
  
  p_value <- (sum(abs(perm_stats - mean(perm_stats)) >= abs(obs_wilcox - mean(perm_stats))) + 1) / (n_perm + 1)
  
  return(list(
    p_value = p_value,
    obs_statistic = obs_wilcox
  ))
}

get_sig <- function(p_values_fdr) {
  ifelse(
    p_values_fdr < 0.001, "***",
    ifelse(p_values_fdr < 0.01, "**", ifelse(p_values_fdr < 0.05, "*", ""))
  )
}

# ============================================================
# Main loop
# ============================================================
for (RDSfile_loop in RDSfile_all) {
  if (RDSfile_loop %in% Exd_var) next
  
  # ----------------------------------------------------------
  # Reference feature block
  # For spinal cord analysis, use the same RDS file as reference.
  # Data source is changed from Quant_data to Zscore.
  # ----------------------------------------------------------
  if (i_zzz_feature %in% c("aseg.vol.table", "lh.aparc.volume.table", "rh.aparc.volume.table", "Global_feature")) {
    results0 <- readRDS(file.path(feature_path0, "Global_feature", "Global_feature_TCV_loop_our_model.rds"))
  }
  
  if (i_zzz_feature %in% c("lh.aparc.area.table", "rh.aparc.area.table")) {
    results0 <- readRDS(file.path(feature_path0, "Global_feature", "Global_feature_total_surface_arrea_loop_our_model.rds"))
  }
  
  if (i_zzz_feature %in% c("lh.aparc.thickness.table", "rh.aparc.thickness.table")) {
    results0 <- readRDS(file.path(feature_path0, "Global_feature", "Global_feature_mean_thickness_loop_our_model.rds"))
  }
  
  if (i_zzz_feature %in% c("Normative_model_fit\\spinalcord")) {
    results0 <- readRDS(file.path(feature_path, RDSfile_loop))
  }
  
  feature0 <- results0$i
  data0 <- results0$Zscore[feature0]
  data0 <- cbind(results0$all_data, data0)
  colnames(data0)[ncol(data0)] <- feature0
  
  bootstrap_num <- 10000
  setwd(feature_path)
  results <- readRDS(RDSfile_loop)
  
  disease <- c("MCI", "AD", "PD", "SVD", "MS", "AQP4Pos_NMOSD", "MOGAD")
  feature <- results$i
  
  # ----------------------------------------------------------
  # Main analysis data source changed from Quant_data to Zscore
  # ----------------------------------------------------------
  data <- results$Zscore[feature]
  data <- data.frame(data)
  
  ind_sel <- intersect(rownames(results$all_data_original), rownames(data))
  data <- cbind(results$all_data_original[ind_sel, ], data)
  colnames(data)[ncol(data)] <- feature
  
  ind_sel <- intersect(rownames(data), rownames(data0))
  data <- cbind(data[ind_sel, ], data0[ind_sel, feature0])
  colnames(data)[ncol(data)] <- "global_feature"
  
  data <- data[
    (data$Diagnosis == "HC" |
       data$Diagnosis == "MCI" |
       data$Diagnosis == "AD" |
       data$Diagnosis == "PD" |
       data$Diagnosis == "SVD" |
       data$Diagnosis == "MS" |
       data$Diagnosis == "AQP4Pos_NMOSD" |
       data$Diagnosis == "MOGAD") & !is.na(data$Diagnosis),
  ]
  
  print(RDSfile_loop)
  
  # global_feature currently not used in downstream statistics
  data <- select(data, -c("global_feature"))
  
  data_hc <- data[data$Diagnosis == "HC", ]
  
  res_table <- data.frame(matrix(NA, nrow = length(disease), ncol = 40))
  colnames(res_table) <- c(
    "feature", "disease", "pvalue", "tvalue", "degree", "Fvalue", "Adjust_R2",
    "cohens_d", "cohens_d_CI_low", "cohens_d_CI_high",
    "hedges_g", "hedges_g_CI_low", "hedges_g_CI_high",
    "glass_delta", "glass_delta_CI_low", "glass_delta_CI_high",
    "Eta2", "Eta2_CI_low", "Eta2_CI_high",
    "logit_beta", "logit_beta_CI_low", "logit_beta_CI_high",
    "Overlap", "Overlap_CI_low", "Overlap_CI_high",
    "rank_biserial", "rank_biserial_CI_low", "rank_biserial_CI_high",
    "cliffs_delta", "cliffs_delta_CI_low", "cliffs_delta_CI_high",
    "cohens_u1", "cohens_u1_CI_low", "cohens_u1_CI_high",
    "wilcox_test_W", "wilcox_test_p",
    "pvalue_fdr", "wilcox_test_p_fdr", "sig_labels"
  )
  
  data_hc <- data_hc[, c(1:18, ncol(data_hc))]
  data <- data[, c(1:18, ncol(data))]
  data0_hc <- data_hc
  
  raw_pvalues <- rep(NA_real_, length(disease))
  raw_wilcox_pvalues <- rep(NA_real_, length(disease))
  
  for (idx in seq_along(disease)) {
    dx <- disease[idx]
    
    data1 <- data0_hc
    data1 <- rbind(data1, data[data$Diagnosis == dx, ])
    
    if (sum(data1$Diagnosis == dx, na.rm = TRUE) == 0) {
      next
    }
    
    tem_data1 <- data1[
      data1$Age >= min(data1[data1$Diagnosis == dx, "Age"], na.rm = TRUE) &
        data1$Age <= max(data1[data1$Diagnosis == dx, "Age"], na.rm = TRUE),
    ]
    
    tem_data1 <- na.omit(tem_data1)
    
    if (nrow(tem_data1) == 0) next
    
    tem_data1$Diagnosis <- factor(tem_data1$Diagnosis, levels = c("HC", dx))
    
    match.it <- matchit(
      Diagnosis ~ Age + Sex + Site_ZZZ,
      data = tem_data1,
      method = "nearest",
      ratio = 1
    )
    
    matched_ids <- c(rownames(match.it$match.matrix), match.it$match.matrix)
    matched_ids <- as.vector(matched_ids)
    matched_ids <- matched_ids[!is.na(matched_ids)]
    tem_data1 <- tem_data1[matched_ids, ]
    tem_data1 <- na.omit(tem_data1)
    tem_data1$Diagnosis <- factor(tem_data1$Diagnosis, levels = c("HC", dx))
    
    if (length(unique(tem_data1$Diagnosis)) < 2) next
    
    perm_result <- monte_carlo_permutation_test(tem_data1, feature, "Diagnosis", n_perm = bootstrap_num)
    rank_perm_result <- monte_carlo_rank_permutation_test(tem_data1, feature, "Diagnosis", n_perm = bootstrap_num)
    
    raw_pvalues[idx] <- perm_result$p_value
    raw_wilcox_pvalues[idx] <- rank_perm_result$p_value
    
    tem_d <- cohens_d(tem_data1[, feature] ~ tem_data1[, "Diagnosis"], data = tem_data1, na.action = "na.omit")
    tem_g <- hedges_g(tem_data1[, feature] ~ tem_data1[, "Diagnosis"], data = tem_data1, na.action = "na.omit")
    tem_delta <- glass_delta(tem_data1[, feature] ~ tem_data1[, "Diagnosis"], data = tem_data1, na.action = "na.omit")
    
    model <- aov(tem_data1[, feature] ~ tem_data1[, "Diagnosis"], data = tem_data1, na.action = "na.omit")
    tem_eta2 <- eta_squared(model)
    
    G1 <- tem_data1[tem_data1$Diagnosis == "HC", feature]
    G2 <- tem_data1[tem_data1$Diagnosis == dx, feature]
    
    tem_op <- p_overlap(G1, G2, parametric = FALSE)
    tem_rb <- rank_biserial(G1, G2, paired = FALSE)
    tem_cld <- cliffs_delta(G1, G2, paired = FALSE)
    tem_u1 <- cohens_u1(G1, G2, parametric = TRUE)
    
    tem_data1[tem_data1$Diagnosis == "HC", "label"] <- 0
    tem_data1[tem_data1$Diagnosis == dx, "label"] <- 1
    
    tem_logs <- glm(
      tem_data1[, "label"] ~ tem_data1[, feature],
      family = binomial(link = "logit"),
      data = tem_data1,
      na.action = "na.omit"
    )
    tem_logs_CI <- suppressMessages(confint(tem_logs))
    
    res_table[idx, "feature"] <- RDSfile_loop
    res_table[idx, "disease"] <- dx
    res_table[idx, "pvalue"] <- perm_result$p_value
    res_table[idx, "tvalue"] <- NA
    res_table[idx, "degree"] <- NA
    res_table[idx, "Fvalue"] <- NA
    res_table[idx, "Adjust_R2"] <- NA
    
    res_table[idx, "cohens_d"] <- tem_d$Cohens_d
    res_table[idx, "cohens_d_CI_low"] <- tem_d$CI_low
    res_table[idx, "cohens_d_CI_high"] <- tem_d$CI_high
    res_table[idx, "hedges_g"] <- tem_g$Hedges_g
    res_table[idx, "hedges_g_CI_low"] <- tem_g$CI_low
    res_table[idx, "hedges_g_CI_high"] <- tem_g$CI_high
    res_table[idx, "glass_delta"] <- tem_delta$Glass_delta
    res_table[idx, "glass_delta_CI_low"] <- tem_delta$CI_low
    res_table[idx, "glass_delta_CI_high"] <- tem_delta$CI_high
    res_table[idx, "Eta2"] <- tem_eta2$Eta2
    res_table[idx, "Eta2_CI_low"] <- tem_eta2$CI_low
    res_table[idx, "Eta2_CI_high"] <- tem_eta2$CI_high
    res_table[idx, "logit_beta"] <- coef(tem_logs)[2]
    res_table[idx, "logit_beta_CI_low"] <- tem_logs_CI[2, 1]
    res_table[idx, "logit_beta_CI_high"] <- tem_logs_CI[2, 2]
    res_table[idx, "Overlap"] <- tem_op$Overlap
    res_table[idx, "Overlap_CI_low"] <- tem_op$CI_low
    res_table[idx, "Overlap_CI_high"] <- tem_op$CI_high
    res_table[idx, "rank_biserial"] <- tem_rb$r_rank_biserial
    res_table[idx, "rank_biserial_CI_low"] <- tem_rb$CI_low
    res_table[idx, "rank_biserial_CI_high"] <- tem_rb$CI_high
    res_table[idx, "cliffs_delta"] <- tem_cld$r_rank_biserial
    res_table[idx, "cliffs_delta_CI_low"] <- tem_cld$CI_low
    res_table[idx, "cliffs_delta_CI_high"] <- tem_cld$CI_high
    res_table[idx, "cohens_u1"] <- tem_u1$Cohens_U1
    res_table[idx, "cohens_u1_CI_low"] <- tem_u1$CI_low
    res_table[idx, "cohens_u1_CI_high"] <- tem_u1$CI_high
    res_table[idx, "wilcox_test_W"] <- rank_perm_result$obs_statistic
    res_table[idx, "wilcox_test_p"] <- rank_perm_result$p_value
  }
  
  res_table$pvalue_fdr <- p.adjust(raw_pvalues, method = "fdr")
  res_table$wilcox_test_p_fdr <- p.adjust(raw_wilcox_pvalues, method = "fdr")
  res_table$sig_labels <- get_sig(res_table$wilcox_test_p_fdr)
  
  results$disease_comparison_global_unregression <- res_table
  saveRDS(results, file = file.path(feature_path, RDSfile_loop))
  
  cat("FDR correction results for", RDSfile_loop, ":\n")
  for (ii in seq_len(nrow(res_table))) {
    if (!is.na(res_table$disease[ii])) {
      cat(sprintf(
        "  %s: raw p=%.4f, FDR-adjusted p=%.4f, significance: %s\n",
        res_table$disease[ii],
        res_table$wilcox_test_p[ii],
        res_table$wilcox_test_p_fdr[ii],
        res_table$sig_labels[ii]
      ))
    }
  }
  cat("\n")
  
  plot_data <- data0_hc
  for (dx in disease) {
    plot_data <- rbind(plot_data, data[data$Diagnosis == dx, ])
  }
  
  plot_data$Diagnosis <- factor(plot_data$Diagnosis, levels = c("HC", disease))
  colnames(plot_data)[ncol(plot_data)] <- "feature"
  
  setwd(savepath)
  plot_data <- plot_data[plot_data$Diagnosis != "HC", ]
  plot_data <- plot_data[!is.na(plot_data$Diagnosis), ]
  
  png(
    filename = paste0(results$str, "_", results$i, "_between_group_comparison_Zscore.png"),
    width = 2500,
    height = 1400,
    units = "px",
    bg = "white",
    res = 300
  )
  
  plot01 <- ggplot(data = plot_data, aes(Diagnosis, feature)) +
    ggdist::stat_halfeye(
      aes(color = Diagnosis, fill = Diagnosis),
      alpha = 0.5,
      adjust = 1,
      width = 0.5,
      .width = 0,
      scale = 1,
      justification = 0,
      point_colour = NA,
      density = "unbounded"
    ) +
    stat_summary(
      fun = "median",
      geom = "point",
      shape = 16,
      size = 10,
      alpha = 1,
      aes(color = Diagnosis)
    ) +
    stat_summary(
      fun = "median",
      geom = "point",
      shape = 16,
      size = 5,
      alpha = 1,
      color = "white"
    ) +
    ggsci::scale_color_npg() +
    ggsci::scale_fill_npg() +
    labs(
      title = paste0(results$str, "_", results$i),
      x = "",
      y = "Normative Z score"
    ) +
    geom_hline(yintercept = 0, linetype = "solid", linewidth = 1, alpha = 0.3) +
    scale_y_continuous(breaks = seq(-4, 4, by = 1)) +
    theme(
      legend.position = "none",
      panel.background = element_blank(),
      axis.text = element_text(size = 16),
      axis.line = element_line(colour = "#000000", linewidth = 0.2)
    ) +
    scale_x_discrete(labels = c(
      "MCI" = "MCI",
      "AD" = "AD",
      "PD" = "PD",
      "SVD" = "CSVD",
      "MS" = "MS",
      "AQP4Pos_NMOSD" = "NMOSD",
      "MOGAD" = "MOGAD"
    )) +
    theme(
      axis.title = element_text(size = 16, color = "black"),
      axis.text.x = element_text(size = 16, color = "black", family = "serif"),
      axis.text.y = element_text(size = 16, color = "black")
    )
  
  y_max <- max(plot_data$feature, na.rm = TRUE)
  y_min <- min(plot_data$feature, na.rm = TRUE)
  y_span <- y_max - y_min
  if (!is.finite(y_span) || y_span == 0) y_span <- 1
  y_annotate <- y_max + 0.08 * y_span
  
  for (ii in seq_len(nrow(res_table))) {
    if (!is.na(res_table$sig_labels[ii]) && res_table$sig_labels[ii] != "") {
      plot01 <- plot01 + annotation_custom(
        grob = textGrob(
          label = res_table$sig_labels[ii],
          gp = gpar(fontsize = 20, fontface = "bold", col = "black")
        ),
        xmin = ii - 0.3,
        xmax = ii + 0.3,
        ymin = y_annotate,
        ymax = y_annotate
      )
    }
  }
  
  print(plot01)
  dev.off()
  
  write.csv(
    res_table,
    file = paste0(results$str, "_", results$i, "_FDR_corrected_results_Zscore.csv"),
    row.names = FALSE
  )
}
