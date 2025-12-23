library(dplyr)
library(mediation)
library(MASS)
library(broom)

combined_data <- read.csv("D:/Data_all/DATA_from_hospital/statistic/forcode/scca/scca_teenager/withage_withoutage/regressage/result/scca_results/subject_scores_significant_components.csv")
social <- read.csv("E:/all_environment_and_remote_pt.csv")

# 1. normalinze
social[, 2:5] <- scale(social[, 2:5])
social_factor_names <- names(social)[2:5]
positive_factors <- social_factor_names[3]
negative_factors <- social_factor_names[4]

data_clean <- combined_data %>%
  inner_join(social, by = "participant") %>%
  mutate(
    brain_score = as.numeric(scale(Brain_Mode2)),
    behavior_score = as.numeric(scale(Clinical_Mode2)),
    diagnosis = factor(diagnosis, levels = c(1, 2, 3, 4), 
                       labels = c("BDI", "BDII", "MDD", "SCZ"))  # 直接使用标签
  ) %>%
  na.omit()

run_mediation_general <- function(env_var, mediator_var, outcome_var, data){
  if (!(env_var %in% names(data))) {
    return(list(error = paste("env dont exist:", env_var)))
  }
  if (!(mediator_var %in% names(data))) {
    return(list(error = paste("med dont exist:", mediator_var)))
  }
  if (!(outcome_var %in% names(data))) {
    return(list(error = paste("out dont exist:", outcome_var)))
  }
  
  tryCatch({
    fmla_a <- as.formula(paste(mediator_var, "~", env_var))
    fmla_b <- as.formula(paste(outcome_var, "~", mediator_var, "+", env_var))
    assign("fmla_a", fmla_a, envir = .GlobalEnv)
    assign("fmla_b", fmla_b, envir = .GlobalEnv)
    environment(fmla_a) <- .GlobalEnv
    environment(fmla_b) <- .GlobalEnv

    model_a <- lm(fmla_a, data = data)
    model_b <- lm(fmla_b, data = data)
    
    set.seed(123)
    med <- mediate(
      model.m  = model_a,
      model.y  = model_b,
      treat    = env_var,
      mediator = mediator_var,
      boot     = TRUE,
      sims     = 5000
    )
    
    return(list(model_a = model_a, model_b = model_b, med = med, error = NULL))
  }, error = function(e) {
    return(list(error = paste("wrong:", e$message)))
  })
}
extract_summary <- function(med_obj, env_name, mediator, outcome, diagnosis_group){
  if (!is.null(med_obj$error)) {
    return(data.frame(
      Diagnosis = diagnosis_group,
      Env = env_name,
      Mediator = mediator,
      Outcome = outcome,
      Error = med_obj$error,
      stringsAsFactors = FALSE
    ))
  }
  
  tryCatch({
    s <- summary(med_obj$med)
    
    # extract efficient
    extract_coef <- function(model, term) {
      coef_df <- coef(summary(model))
      if (term %in% rownames(coef_df)) {
        return(list(
          coef = coef_df[term, "Estimate"],
          se = coef_df[term, "Std. Error"],
          p = coef_df[term, "Pr(>|t|)"]
        ))
      } else {
        return(list(coef = NA, se = NA, p = NA))
      }
    }
    
    a_path <- extract_coef(med_obj$model_a, env_name)
    
    b_path <- extract_coef(med_obj$model_b, mediator)
  
    ACME <- if (!is.null(s$d.avg)) s$d.avg else NA
    ACME_p <- if (!is.null(s$d.avg.p)) s$d.avg.p else NA
    ACME_CI <- if (!is.null(s$d.avg.ci)) s$d.avg.ci else c(NA, NA)
    
    ADE <- if (!is.null(s$z.avg)) s$z.avg else NA
    ADE_p <- if (!is.null(s$z.avg.p)) s$z.avg.p else NA
    ADE_CI <- if (!is.null(s$z.avg.ci)) s$z.avg.ci else c(NA, NA)
    
    Total <- if (!is.null(s$tau.coef)) s$tau.coef else NA
    Total_p <- if (!is.null(s$tau.p)) s$tau.p else NA
    Prop_Med <- if (!is.null(s$n.avg)) s$n.avg else NA
    
    result_df <- data.frame(
      Diagnosis = diagnosis_group,
      Env = env_name,
      Mediator = mediator,
      Outcome = outcome,
      Error = NA_character_,
      
      # a path (X→M)
      a_coef = a_path$coef,
      a_se = a_path$se,
      a_p = a_path$p,
      
      # b path (M→Y|X)
      b_coef = b_path$coef,
      b_se = b_path$se,
      b_p = b_path$p,
      
      #  (c)
      c_coef = Total,
      c_se = NA,  # 标准误需要额外计算
      c_p = Total_p,
      
      # direct (c')
      c_prime_coef = ADE,
      c_prime_se = NA,  # 标准误需要额外计算
      c_prime_p = ADE_p,
      
      # ACME (indirect)
      ACME = ACME,
      ACME_p = ACME_p,
      ACME_CI_low = ACME_CI[1],
      ACME_CI_high = ACME_CI[2],
      
      # ADE (direct)
      ADE = ADE,
      ADE_p = ADE_p,
      ADE_CI_low = ADE_CI[1],
      ADE_CI_high = ADE_CI[2],
      
      Total = Total,
      Total_p = Total_p,
      
      Prop_Med = Prop_Med,
      
      stringsAsFactors = FALSE
    )
    
    return(result_df)
  }, error = function(e) {
    return(data.frame(
      Diagnosis = diagnosis_group,
      Env = env_name,
      Mediator = mediator,
      Outcome = outcome,
      Error = paste("wrong:", e$message),
      stringsAsFactors = FALSE
    ))
  })
}

# mediation by diagnosis
diagnosis_groups <- unique(data_clean$diagnosis)
all_results <- data.frame()

for (diag in diagnosis_groups) {
  message(paste("\n===== group:", diag, "====="))
  
  diag_data <- data_clean %>% filter(diagnosis == diag)
  
  if (nrow(diag_data) < 30) {
    message(paste("! group", diag, "insufficient sample size (n =", nrow(diag_data), ")，skip"))
    next
  } else {
    message(paste("group", diag, "sample size:", nrow(diag_data)))
  }
  
  # 检查变量是否存在
    required_vars <- c("NDVI", "PM2.5", "brain_score", "behavior_score")
  missing_vars <- setdiff(required_vars, names(diag_data))
  if (length(missing_vars) > 0) {
    message(paste("! Missing variables:", paste(missing_vars, collapse = ", "), "，skip"))
    next
  }
  
  # 1) penv-brain-behavior
  message("positive_pc1 → brain_score → behavior_score")
  pos_brain_mediated <- run_mediation_general(
    env_var      = "NDVI",
    mediator_var = "brain_score",
    outcome_var  = "behavior_score",
    data         = diag_data
  )
  
  # 2) penv-behavior-brain
  message("positive_pc1 → behavior_score → brain_score")
  pos_behavior_mediated <- run_mediation_general(
    env_var      = "NDVI",
    mediator_var = "behavior_score",
    outcome_var  = "brain_score",
    data         = diag_data
  )
  
  # 3) npenv-brain-behavior
  message("negative_pc1 → brain_score → behavior_score")
  neg_brain_mediated <- run_mediation_general(
    env_var      = "PM2.5",
    mediator_var = "brain_score",
    outcome_var  = "behavior_score",
    data         = diag_data
  )
  
  # 4) nenv-behavior-brain
  message("negative_pc1 → behavior_score → brain_score")
  neg_behavior_mediated <- run_mediation_general(
    env_var      = "PM2.5",
    mediator_var = "behavior_score",
    outcome_var  = "brain_score",
    data         = diag_data
  )
  
  # 提取结果并添加到总结果中
  diag_results <- bind_rows(
    extract_summary(pos_brain_mediated,    "NDVI", "brain_score", "behavior_score", diag),
    extract_summary(pos_behavior_mediated, "NDVI", "behavior_score", "brain_score", diag),
    extract_summary(neg_brain_mediated,    "PM2.5", "brain_score", "behavior_score", diag),
    extract_summary(neg_behavior_mediated, "PM2.5", "behavior_score", "brain_score", diag)
  )
  
  all_results <- bind_rows(all_results, diag_results)
}

# Multiple correction
apply_multiple_testing_correction <- function(results_df) {
  valid_results <- results_df %>% filter(is.na(Error))
  
  if (nrow(valid_results) == 0) {
    message("no result。")
    return(results_df)
  }
  
  pcols <- c("a_p", "b_p", "c_p", "c_prime_p", "ACME_p", "ADE_p", "Total_p")
  pcols_exist <- intersect(pcols, names(valid_results))
  valid_results[pcols_exist] <- lapply(valid_results[pcols_exist], function(x) as.numeric(as.character(x)))
  
  valid_results <- valid_results %>%
    group_by(Diagnosis) %>%
    mutate(
      a_p_bonf       = if("a_p" %in% names(.)) p.adjust(a_p, method = "bonferroni") else NA_real_,
      b_p_bonf       = if("b_p" %in% names(.)) p.adjust(b_p, method = "bonferroni") else NA_real_,
      c_p_bonf       = if("c_p" %in% names(.)) p.adjust(c_p, method = "bonferroni") else NA_real_,
      c_prime_p_bonf = if("c_prime_p" %in% names(.)) p.adjust(c_prime_p, method = "bonferroni") else NA_real_,
      ACME_p_bonf    = if("ACME_p" %in% names(.)) p.adjust(ACME_p, method = "bonferroni") else NA_real_,
      ADE_p_bonf     = if("ADE_p" %in% names(.)) p.adjust(ADE_p, method = "bonferroni") else NA_real_,
      Total_p_bonf   = if("Total_p" %in% names(.)) p.adjust(Total_p, method = "bonferroni") else NA_real_,
      
      # FDR
      a_p_fdr       = if("a_p" %in% names(.)) p.adjust(a_p, method = "fdr") else NA_real_,
      b_p_fdr       = if("b_p" %in% names(.)) p.adjust(b_p, method = "fdr") else NA_real_,
      c_p_fdr       = if("c_p" %in% names(.)) p.adjust(c_p, method = "fdr") else NA_real_,
      c_prime_p_fdr = if("c_prime_p" %in% names(.)) p.adjust(c_prime_p, method = "fdr") else NA_real_,
      ACME_p_fdr    = if("ACME_p" %in% names(.)) p.adjust(ACME_p, method = "fdr") else NA_real_,
      ADE_p_fdr     = if("ADE_p" %in% names(.)) p.adjust(ADE_p, method = "fdr") else NA_real_,
      Total_p_fdr   = if("Total_p" %in% names(.)) p.adjust(Total_p, method = "fdr") else NA_real_
    ) %>%
    ungroup()
  
  results_out <- results_df %>%
    filter(!is.na(Error)) %>%  
    arrange(Diagnosis, Env)
  
  return(results_out)
}


