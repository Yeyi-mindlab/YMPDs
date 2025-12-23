library(dplyr)

#brain <- read.csv("D:/Data_all/DATA_from_hospital/statistic/forcode/result/202503/brain_scores.csv")
#behavior <- read.csv("D:/Data_all/DATA_from_hospital/statistic/forcode/result/202503/behavior_scores.csv")
combined_data <- read.csv("D:/Data_all/DATA_from_hospital/statistic/forcode/scca/scca_teenager/withage_withoutage/regressage/result/scca_results/subject_scores_significant_components.csv")
social <- read.csv("E:/all_environment_and_remote_pt.csv")


social_factor_names <- names(social)[2:5]
positive_factors <- social_factor_names[3]
negative_factors <-social_factor_names[4]

positive_data <- social[, positive_factors]
negative_data <- social[, negative_factors]

positive_pca <- prcomp(social[, positive_factors], center = TRUE, scale. = TRUE)
negative_pca <- prcomp(social[, negative_factors], center = TRUE, scale. = TRUE)

cat("Positive factors PCA summary:\n")
print(summary(positive_pca))
cat("\nNegative factors PCA summary:\n")
print(summary(negative_pca))

positive_loadings <- data.frame(Variable = positive_factors, Loading = positive_pca$rotation[, 1])
negative_loadings <- data.frame(Variable = negative_factors, Loading = negative_pca$rotation[, 1])
positive_pc1 <- positive_pca$x[, 1]
negative_pc1 <- negative_pca$x[, 1]


data_clean <- combined_data %>%
  inner_join(social, by = "participant")%>%
  mutate(
    brain_score = scale(Brain_Mode4, center = TRUE, scale = FALSE),
    behavior_score = scale(Clinical_Mode4, center = TRUE, scale = FALSE),
    positive_pc1 = scale(positive_data, center = TRUE, scale = FALSE),
    negative_pc1 = scale(negative_data, center = TRUE, scale = FALSE)
  )%>%
  na.omit()



groups <- split(data_clean, data_clean$diagnosis)

# regress_all
model_all <- lm(behavior_score ~ brain_score, data = data_clean)
summary(model_all)

# regress by diagnosis
diagnosis_groups <- list(
  "BD I" = 1, "BD II" = 2, "MDD" =3, "SCZ" = 4
)
results <- list()
for (group_name in names(diagnosis_groups)) {
  group_data <- subset(data_clean, diagnosis == diagnosis_groups[[group_name]])
  model <- lm(behavior_score ~ brain_score, data = group_data)
  results[[group_name]] <- summary(model)
}
results

#social_factors <- paste0("centered_", social_factor_names)
social_factors <- c("positive_pc1", "negative_pc1")
# 初始化结果存储
moderation_results <- list()

for (group_name in names(diagnosis_groups)) {
  group_data <- subset(data_clean, diagnosis == diagnosis_groups[[group_name]])
  group_results <- list()
  
  for (factor in social_factors) {
    formula <- as.formula(paste("behavior_score ~ brain_score *", factor,"+age +sex" ))
    model <- lm(formula, data = group_data)
    coef_table <- coef(summary(model))
    
    # interaction
    interaction_term <- paste0("brain_score:", factor)
    interaction_effect <- coef_table[interaction_term, c("Estimate","t value", "Pr(>|t|)")]
    
    group_results[[factor]] <- interaction_effect
  }
  
  moderation_results[[group_name]] <- group_results
}

moderation_results$BD_I[[1]]

results_df <- data.frame(
  Diagnosis = character(),
  SocialFactor = character(),
  Estimate = numeric(),
  Pvalue = numeric(),
  Tvalue = numeric(),
  stringsAsFactors = FALSE
)

for (group in names(moderation_results)) {
  for (factor in names(moderation_results[[group]])) {
    estimate <- moderation_results[[group]][[factor]]["Estimate"]
    pvalue <- moderation_results[[group]][[factor]]["Pr(>|t|)"]
    tvalue <- moderation_results[[group]][[factor]]["t value"]
    results_df <- rbind(results_df, data.frame(
      Diagnosis = group,
      SocialFactor = factor,
      Estimate = estimate,
      Tvalue = tvalue,
      Pvalue = pvalue
    ))
  }
}
# calculate p
#results_df$Pvalue_FDR <- p.adjust(results_df$Pvalue, method = "fdr")
results_df <- results_df %>%
  # 原始按诊断组校正
  group_by(Diagnosis) %>%
  mutate(Pvalue_FDR_Diagnosis = p.adjust(Pvalue, method = "fdr")) %>%
  # 新增按社会因素校正
  group_by(SocialFactor) %>%
  mutate(Pvalue_FDR_Factor = p.adjust(Pvalue, method = "fdr")) %>%
  ungroup()

significant_diagnosis <- results_df %>% filter(Pvalue_FDR_Diagnosis < 0.05)
significant_factor <- results_df %>% filter(Pvalue_FDR_Factor < 0.05)


## save
write.csv(results_df, file = "D:/Data_all/DATA_from_hospital/statistic/forcode/scca/scca_teenager/withage_withoutage/regressage/result/scca_results/moderation/V4_natural.csv", row.names = TRUE)
write.csv(positive_loadings, file = "D:/Data_all/DATA_from_hospital/statistic/forcode/scca/scca_teenager/result/20250427/moderation/positive_pca_loadings.csv", row.names = FALSE)
write.csv(negative_loadings, file = "D:/Data_all/DATA_from_hospital/statistic/forcode/scca/scca_teenager/result/20250427/moderation/negative_pca_loadings.csv", row.names = FALSE)
