# load needed library
library(tidyverse)
library(viridis)

library(readxl)#read excel
library(rcompanion)#check variance
library(car)#anova
library(emmeans)#multiple comparison
library(multcomp)#multiple comparison
library(multcompView)#multiple comparison
library(dplyr)#getting the means and standard error
library(ggthemes) #畫圖
library(ggplot2) #畫圖
library(scales) #畫圖
library(ggbreak)
library(cowplot)#排圖
library(ggpubr) #存圖
library(dplyr)
library(FSA)
library(ggplot2)
library(rstatix)
library(zoo)
library(patchwork)   # for plot_layout / arranging

aphid_soil_microclimate_data_clean_for_model <- 
  read_excel("C:/Users/hp/Desktop/aphid soil paper/aphid_soil_microclimate_data_clean_20250801.xlsx")

#aphid soil temp
#daily

# use soybean stage as residual
# Make sure soybean stage is a factor

# Residuals - soybean growing stage
aphid_soil_microclimate_data_clean_for_model$new_soybean_stage <- factor(aphid_soil_microclimate_data_clean_for_model$new_soybean_stage, ordered = FALSE)

# Model aphid abundance by growth stage
model_stage <- lm(aphid_abundance_log ~ new_soybean_stage, data = aphid_soil_microclimate_data_clean_for_model)

# Extract residuals
aphid_soil_microclimate_data_clean_for_model$resid_stage <- residuals(model_stage)
#------------------------------------------------------------------------------------------------------------------------------------------------------------------

spring<-c("2024 spring")
fall <- c("2024 fall")

aphid_soil_microclimate_data_clean_for_model_spring <- aphid_soil_microclimate_data_clean_for_model %>%
  filter (`growing season` == spring)

aphid_soil_microclimate_data_clean_for_model_fall <- aphid_soil_microclimate_data_clean_for_model %>%
  filter (`growing season` == fall)

# 2. Calculate previous week aphid abundance
df <- aphid_soil_microclimate_data_clean_for_model %>%
  arrange(`growing season`, week, block, plot) %>%
  group_by(`growing season`, week, block, plot) %>%
  summarise(mean_abundance = mean(abundance), .groups = "drop") %>%
  mutate(log_mean_abundance = log10(mean_abundance + 1)) %>%
  arrange(`growing season`, week, block, plot) %>%
  group_by(`growing season`, block, plot) %>%
  mutate(prev_week_log_mean_abundance = lag(log_mean_abundance, 1)) %>%
  ungroup() %>%
  replace_na(list(prev_week_log_mean_abundance = 0))

# 3. Prepare soil abiotic data
soil_microclimate_data <- aphid_soil_microclimate_data_clean_for_model %>%
  select(Date, `growing season`, week, block, plot,
         daily_mean_soil_temp, three_day_mean_soil_temp, seven_day_mean_soil_temp,
         daily_mean_soil_moisture, three_day_mean_soil_moisture, seven_day_mean_soil_moisture,
         daily_mean_soil_conductivity, three_day_mean_soil_conductivity, seven_day_mean_soil_conductivity)

# 4. Merge all data
model_data <- soil_microclimate_data %>%
  left_join(df, by = c("growing season", "week", "block", "plot")) %>%
  mutate(`growing season` = as.factor(`growing season`)) %>%
  drop_na(log_mean_abundance)  # remove incomplete cases

# --- Assumes you already ran steps 1–4 and created `model_data` and `folds` ---

# If MAP and Stage exist in the raw table, bring them into model_data

dev_vars <- aphid_soil_microclimate_data_clean_for_model %>%
  select(Date, `growing season`, week, block, plot,
         MAP, WAP, new_soybean_stage)

model_data <- model_data %>%
  left_join(dev_vars,
            by = c("Date", "growing season", "week", "block", "plot")) %>%
  mutate(across(any_of(c("MAP","WAP","new_soybean_stage")),
                ~ factor(.x, ordered = FALSE)))



# Utility: evaluate one model spec with optional stepwise
evaluate_cv <- function(data, folds, formula, use_stepwise = TRUE, outcome = "log_mean_abundance") {
  r2s <- rmses <- numeric(length(folds))
  picked <- vector("list", length(folds))
  
  for (i in seq_along(folds)) {
    idx  <- folds[[i]]
    trn  <- data[-idx, , drop = FALSE]
    tst  <- data[ idx, , drop = FALSE]
    
    fm <- as.formula(formula)
    fit <- lm(fm, data = trn)
    if (use_stepwise) fit <- MASS::stepAIC(fit, trace = FALSE)
    
    pred <- predict(fit, newdata = tst)
    y    <- tst[[outcome]]
    
    rmses[i] <- caret::RMSE(pred, y)
    r2s[i]   <- caret::R2(pred, y)
    
    cn <- names(coef(fit))
    picked[[i]] <- if (length(cn) > 1) cn[-1] else character(0)
  }
  
  tibble(
    RMSE = mean(rmses),
    R2   = mean(r2s),
    selected_vars = list(picked)
  )
}

# Utility: residualize INSIDE each fold (prevents leakage)
# control_var is a string: "MAP" or "new_soybean_stage"
evaluate_residualized_cv <- function(data, folds, control_var,
                                     soil_formula_rhs,     # e.g., "(daily_mean_soil_temp + three_day_mean_soil_temp + seven_day_mean_soil_temp) * `growing season` + prev_week_log_mean_abundance"
                                     use_stepwise = TRUE) {
  
  r2s <- rmses <- numeric(length(folds))
  picked <- vector("list", length(folds))
  
  for (i in seq_along(folds)) {
    idx  <- folds[[i]]
    trn  <- data[-idx, , drop = FALSE]
    tst  <- data[ idx, , drop = FALSE]
    
    # 1) Fit development/time model on TRAIN only
    dev_fm <- as.formula(paste("log_mean_abundance ~", control_var))
    dev_fit <- lm(dev_fm, data = trn)
    
    # 2) Compute residuals for train & test using TRAIN coefficients
    trn$yhat_dev <- predict(dev_fit, newdata = trn)
    tst$yhat_dev <- predict(dev_fit, newdata = tst)
    trn$y_resid  <- trn$log_mean_abundance - trn$yhat_dev
    tst$y_resid  <- tst$log_mean_abundance - tst$yhat_dev
    
    # 3) Fit soil model on TRAIN residuals
    soil_fm <- as.formula(paste("y_resid ~", soil_formula_rhs))
    soil_fit <- lm(soil_fm, data = trn)
    if (use_stepwise) soil_fit <- MASS::stepAIC(soil_fit, trace = FALSE)
    
    # 4) Predict residuals on TEST and score vs true residuals
    pred_resid <- predict(soil_fit, newdata = tst)
    rmses[i] <- caret::RMSE(pred_resid, tst$y_resid)
    r2s[i]   <- caret::R2(pred_resid, tst$y_resid)
    
    cn <- names(coef(soil_fit))
    picked[[i]] <- if (length(cn) > 1) cn[-1] else character(0)
  }
  
  tibble(
    RMSE = mean(rmses),
    R2   = mean(r2s),
    selected_vars = list(picked)
  )
}

# -------------------------
# Model sets to compare
# -------------------------

# RHS building blocks
rhs_moisture <- "(daily_mean_soil_moisture + three_day_mean_soil_moisture + seven_day_mean_soil_moisture) * `growing season`"
rhs_ec       <- "(daily_mean_soil_conductivity + three_day_mean_soil_conductivity + seven_day_mean_soil_conductivity) * `growing season`"
rhs_water    <- paste(rhs_moisture, rhs_ec, sep = " + ")



# Baseline (your current): soil + prev week + season

stage_specs_predictors <- list(
  Moisture_only    = paste("log_mean_abundance ~ prev_week_log_mean_abundance + new_soybean_stage *", rhs_moisture),
  EC_only          = paste("log_mean_abundance ~ prev_week_log_mean_abundance + new_soybean_stage *", rhs_ec),
  
  Water_only       = paste("log_mean_abundance ~ prev_week_log_mean_abundance + new_soybean_stage *", rhs_water)
)


# set seeds folds
set.seed(123)
folds <- caret::createFolds(model_data$log_mean_abundance, k = 10, returnTrain = FALSE)
length(folds); sapply(folds, length)  # quick check


# Evaluate predictor models


stage_results_predictors <- purrr::map_dfr(names(stage_specs_predictors), function(nm) {
  evaluate_cv(model_data, folds, stage_specs_predictors[[nm]], use_stepwise = TRUE) %>%
    mutate(setting = nm)
})

# Residualized outcomes (no leakage), soil model uses prev_week + soil + season
soil_rhs_moisture_with_prev <- paste("prev_week_log_mean_abundance +", rhs_moisture)

soil_rhs_ec_with_prev <- paste("prev_week_log_mean_abundance +", rhs_ec)

soil_rhs_water_with_prev <- paste("prev_week_log_mean_abundance +", rhs_water)

results_residualized <- bind_rows(
  evaluate_residualized_cv(model_data, folds, control_var = "new_soybean_stage",
                           soil_formula_rhs = soil_rhs_moisture_with_prev, use_stepwise = TRUE) %>%
    mutate(setting = "Residual_by_Stage -> Soil Moisture"),
  evaluate_residualized_cv(model_data, folds, control_var = "new_soybean_stage",
                           soil_formula_rhs = soil_rhs_ec_with_prev, use_stepwise = TRUE) %>%
    mutate(setting = "Residual_by_Stage -> Soil EC"),
  evaluate_residualized_cv(model_data, folds, control_var = "new_soybean_stage",
                           soil_formula_rhs = soil_rhs_water_with_prev, use_stepwise = TRUE) %>%
    mutate(setting = "Residual_by_Stage -> Soil Water")
)



# Combine and view
stage_results <- bind_rows(stage_results_predictors, results_residualized) %>%
  arrange(desc(R2))

print(stage_results)




# 10. Save as CSV or prepare Markdown table for report
write_csv(stage_results, "stage_results_20250903.csv")



library(tidyverse)
library(MASS)
library(caret)
library(patchwork)

# ==== 工具函數：CV out-of-fold 預測 ====
evaluate_cv_with_preds <- function(data, folds, formula, use_stepwise = TRUE,
                                   outcome = "log_mean_abundance", setting = "Model") {
  all_preds <- vector("list", length(folds))
  fm <- as.formula(formula)
  
  for (i in seq_along(folds)) {
    idx <- folds[[i]]
    trn <- data[-idx, , drop = FALSE]
    tst <- data[ idx, , drop = FALSE]
    
    fit <- lm(fm, data = trn)
    if (use_stepwise) fit <- MASS::stepAIC(fit, trace = FALSE)
    
    pred <- predict(fit, newdata = tst)
    y    <- tst[[outcome]]
    
    all_preds[[i]] <- tst %>%
      mutate(observed  = y,
             predicted = pred,
             setting   = setting,
             fold      = i)
  }
  bind_rows(all_preds)
}

# ==== 工具函數：預測平均線 (每日 × 季節) ====
summarize_pred_mean <- function(pred_df) {
  pred_df %>%
    mutate(Date = as.Date(Date)) %>%
    group_by(`growing season`, Date) %>%
    summarise(pred_mean = mean(predicted, na.rm = TRUE), .groups = "drop")
}

# ==== 工具函數：繪製單一模型圖 ====

# scale_color_manual(values = c("2024 spring" = "#006600", "2024 fall" = "#867052"))
plot_panel <- function(pred_df, predline_df, title_text) {
  pred_df <- pred_df %>% mutate(Date = as.Date(Date))
  predline_df <- predline_df %>% mutate(Date = as.Date(Date))
  
  # 観測每日平均
  obs_line <- pred_df %>%
    group_by(`growing season`, Date) %>%
    summarise(obs_mean = mean(observed, na.rm=TRUE), .groups="drop")
  
  ggplot() +
    # 観測散點
    geom_point(data = pred_df %>% filter(`growing season`=="2024 spring"),
               aes(x = Date, y = observed), color = "#006600", size=2, alpha = 0.05) +
    geom_point(data = pred_df %>% filter(`growing season`=="2024 fall"),
               aes(x = Date, y = observed), color = "#867052", size=2, alpha = 0.05) +
    # 観測平均線
    geom_line(data = obs_line %>% filter(`growing season`=="2024 spring"),
              aes(x = Date, y = obs_mean),
              color="#006600", linewidth=1.1, alpha = 0.55) +
    geom_line(data = obs_line %>% filter(`growing season`=="2024 fall"),
              aes(x = Date, y = obs_mean),
              color="#867052", linewidth=1.1, alpha = 0.55) +
    # 模型預測虛線 (平滑)
    geom_smooth(data = predline_df %>% filter(`growing season`=="2024 spring"),
                aes(x = Date, y = pred_mean), method="loess", span=0.4,
                color="red", linetype="solid", linewidth=1.2, se=FALSE) +
    geom_smooth(data = predline_df %>% filter(`growing season`=="2024 fall"),
                aes(x = Date, y = pred_mean), method="loess", span=0.4,
                color="red", linetype="solid", linewidth=1.2, se=FALSE) +
    facet_wrap(~ factor(`growing season`, levels=c("2024 spring","2024 fall")),
               nrow=1, scales="free_x",
               labeller = as_labeller(c("2024 spring"="2024 Spring",
                                        "2024 fall"="2024 Fall"))) +
    scale_x_date(date_labels="%m/%d") +
    labs(y=expression(paste("Aphids - log"[10], "(counts+1)/m"^2)),
         x=NULL,
         title=title_text) +
    theme_classic(base_size=10) +
    theme(strip.background = element_blank(),
          strip.text = element_text(face="bold"),
          plot.title = element_text(hjust=0.5, face="bold"))
}

# ==== 產生三個模型的預測資料 ====
preds_moisture <- evaluate_cv_with_preds(model_data, folds,
                                         stage_specs_predictors[["Moisture_only"]],
                                         setting="Moisture")
preds_ec <- evaluate_cv_with_preds(model_data, folds,
                                   stage_specs_predictors[["EC_only"]],
                                   setting="EC")
preds_water <- evaluate_cv_with_preds(model_data, folds,
                                      stage_specs_predictors[["Water_only"]],
                                      setting="Water")

predline_moisture <- summarize_pred_mean(preds_moisture)
predline_ec       <- summarize_pred_mean(preds_ec)
predline_water    <- summarize_pred_mean(preds_water)

# ==== 繪圖 ====
pA <- plot_panel(preds_moisture, predline_moisture, "Moisture")
pB <- plot_panel(preds_ec,       predline_ec,       "EC")
pC <- plot_panel(preds_water,    predline_water,    "Moisture + EC")

final_fig <- (pA / pB / pC) + plot_annotation(tag_levels = "A")

# ==== 輸出 ====

# scale_color_manual(values = c("2024 spring" = "#006600", "2024 fall" = "#867052"))
plot_panel <- function(pred_df, predline_df, title_text) {
  pred_df <- pred_df %>% mutate(Date = as.Date(Date))
  predline_df <- predline_df %>% mutate(Date = as.Date(Date))
  
  # 観測每日平均
  obs_line <- pred_df %>%
    group_by(`growing season`, Date) %>%
    summarise(obs_mean = mean(observed, na.rm=TRUE), .groups="drop")
  
  ggplot() +
  
    # 観測平均線
    geom_line(data = obs_line %>% filter(`growing season`=="2024 spring"),
              aes(x = Date, y = obs_mean),
              color="#006600", linewidth=1.1, alpha = 0.7) +
    geom_line(data = obs_line %>% filter(`growing season`=="2024 fall"),
              aes(x = Date, y = obs_mean),
              color="#867052", linewidth=1.1, alpha = 0.7) +
    # 模型預測虛線 (平滑)
    geom_smooth(data = predline_df %>% filter(`growing season`=="2024 spring"),
                aes(x = Date, y = pred_mean), method="loess", span=0.4,
                color="red", linetype="solid", linewidth=1.2, se=FALSE) +
    geom_smooth(data = predline_df %>% filter(`growing season`=="2024 fall"),
                aes(x = Date, y = pred_mean), method="loess", span=0.4,
                color="red", linetype="solid", linewidth=1.2, se=FALSE) +
    facet_wrap(~ factor(`growing season`, levels=c("2024 spring","2024 fall")),
               nrow=1, scales="free_x",
               labeller = as_labeller(c("2024 spring"="2024 Spring",
                                        "2024 fall"="2024 Fall"))) +
    scale_x_date(date_labels="%m/%d") +
    labs(y=expression(paste("Aphids - log"[10], "(counts+1)/m"^2)),
         x=NULL,
         title=title_text) +
    theme_classic(base_size=10) +
    theme(strip.background = element_blank(),
          strip.text = element_text(face="bold"),
          plot.title = element_text(hjust=0.5, face="bold"))
}

# ==== 產生三個模型的預測資料 ====
preds_moisture <- evaluate_cv_with_preds(model_data, folds,
                                         stage_specs_predictors[["Moisture_only"]],
                                         setting="Moisture")
preds_ec <- evaluate_cv_with_preds(model_data, folds,
                                   stage_specs_predictors[["EC_only"]],
                                   setting="EC")
preds_water <- evaluate_cv_with_preds(model_data, folds,
                                      stage_specs_predictors[["Water_only"]],
                                      setting="Water")

predline_moisture <- summarize_pred_mean(preds_moisture)
predline_ec       <- summarize_pred_mean(preds_ec)
predline_water    <- summarize_pred_mean(preds_water)

# ==== 繪圖 ====
pA <- plot_panel(preds_moisture, predline_moisture, "Moisture")
pB <- plot_panel(preds_ec,       predline_ec,       "EC")
pC <- plot_panel(preds_water,    predline_water,    "Moisture + EC")

final_fig <- (pA / pB / pC) + plot_annotation(tag_levels = "A")

ggsave("predicted_vs_observed_panels_vertical_no_points_2025_09_18.png", plot = final_fig, width = 18, height = 21, units = "cm", dpi = 300)+
  theme(plot.margin = margin(1, 1, 1, 1, "cm"))



full_stage_formula <- as.formula(
  paste("log_mean_abundance ~ prev_week_log_mean_abundance + new_soybean_stage *", rhs_water)
)

full_stage_model <- lm(full_stage_formula, data = model_data)
full_stage_step <- MASS::stepAIC(full_stage_model, trace = TRUE)

summary(full_stage_step)


broom::tidy(full_stage_step) %>%
  select(term, estimate, std.error, statistic, p.value)


picked_vars <- unlist(unlist(stage_results_predictors$selected_vars, recursive = FALSE))
table(picked_vars) %>% sort(decreasing = TRUE)


# Packages
library(broom)
library(dplyr)
library(stringr)
install.packages("gt")
library(gt)

# 產出 tidy 係數表（排除截距、加上信賴區間與顯著星號）
coefs_tbl <- tidy(full_stage_step, conf.int = TRUE) %>%
  filter(term != "(Intercept)") %>%
  mutate(
    # 讓變數名稱更可讀（依你實際喜好再調整）
    term = term %>%
      str_replace_all("`growing season`", " ") %>%
      str_replace_all("new_soybean_stage", " ") %>%
      str_replace_all("daily_mean_soil_moisture",  "Moisture (daily)") %>%
      str_replace_all("three_day_mean_soil_moisture","Moisture (3-day)") %>%
      str_replace_all("seven_day_mean_soil_moisture","Moisture (7-day)") %>%
      str_replace_all("daily_mean_soil_conductivity",  "EC (daily)") %>%
      str_replace_all("three_day_mean_soil_conductivity","EC (3-day)") %>%
      str_replace_all("seven_day_mean_soil_conductivity","EC (7-day)")
  ) %>%
  mutate(
    signif = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      p.value < 0.1   ~ ".",
      TRUE            ~ ""
    )
  ) %>%
  # 依效果量大小排序（你也可改成 p 值）
  arrange(desc(abs(estimate)))

# 存成 CSV（論文附檔很好用）
write.csv(coefs_tbl, "full_stage_step_coefficients.csv", row.names = FALSE)

# 漂亮的 gt 表（RMarkdown/HTML 友善）
gt_tbl <- coefs_tbl %>%
  select(term, estimate, conf.low, conf.high, std.error, statistic, p.value, signif) %>%
  gt() %>%
  fmt_number(columns = c(estimate, conf.low, conf.high, std.error, statistic, p.value),
             decimals = 3) %>%
  cols_label(
    term = "Term",
    estimate = "Estimate",
    conf.low = "CI Low",
    conf.high = "CI High",
    std.error = "SE",
    statistic = "t",
    p.value = "p",
    signif = "Sig."
  ) %>%
  tab_header(
    title = "StepAIC Full-Data Model (Stage × Soil × Season)"
  )

gt_tbl  # 在互動環境會渲染出表格

# Packages
library(purrr)
library(tidyr)
library(ggplot2)
library(forcats)
library(stringr)

# 設定：總折數 × 模型數（stage_results_predictors 有 3 個規格）
total_folds <- length(folds) * nrow(stage_results_predictors)

# 抽出並計數每個 term 被挑中的次數
stage_freq <- stage_results_predictors %>%
  transmute(setting, picked = selected_vars) %>%
  mutate(fold_terms = map(picked, ~ unlist(.x))) %>%     # 展平成向量（每折被留下的變數）
  select(setting, fold_terms) %>%
  unnest_longer(fold_terms, values_to = "term") %>%
  filter(term != "(Intercept)") %>%
  # 清理名稱，與係數表一致，最後比較方便對照
  mutate(
    term = term %>%
      str_replace_all("`growing season`", " ") %>%
      str_replace_all("new_soybean_stage", " ") %>%
      str_replace_all("daily_mean_soil_moisture",  "Moisture (daily)") %>%
      str_replace_all("three_day_mean_soil_moisture","Moisture (3-day)") %>%
      str_replace_all("seven_day_mean_soil_moisture","Moisture (7-day)") %>%
      str_replace_all("daily_mean_soil_conductivity",  "EC (daily)") %>%
      str_replace_all("three_day_mean_soil_conductivity","EC (3-day)") %>%
      str_replace_all("seven_day_mean_soil_conductivity","EC (7-day)")
  ) %>%
  count(term, sort = TRUE, name = "n_selected") %>%
  mutate(freq = n_selected / total_folds)

# 畫入選比例長條圖（由高到低）
# 使用前面整理好的 stage_freq，但這次直接畫 n_selected
p_freq_count <- ggplot(stage_freq, aes(x = fct_reorder(term, n_selected), y = n_selected)) +
  geom_col() +
  coord_flip() +
  labs(
    x = NULL, y = "Selection count (times)",
    title = "Stage models: StepAIC selection count (10-fold CV × 3 specs)"
  )+
  theme(
    plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.title.x = element_text(size = 10),
    axis.title.y = element_text(size = 10),
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    legend.position = "none",
    legend.key.size = unit(10, "points"),
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    
    # Background and gridlines
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(), # Remove minor gridlines
    axis.line = element_line(color = "black", linewidth = 0.8)
  )

p_freq_count


# Save as PNG
ggsave("selection_count_plot.png", p_freq_count, width = 18, height = 27, units = "cm", dpi = 300)

# Save as PDF
ggsave("selection_count_plot.pdf", p_freq_count, width = 8, height = 6)


library(gridExtra)
library(grid)


