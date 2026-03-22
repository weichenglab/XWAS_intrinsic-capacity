# mediation analysis

# mediation_exposure_ic_biomarker----
library(mediation)
library(dplyr)
library(data.table)
library(Hmisc)

# 加载数据
load("~/biomarker_analysis_data.RData")
for (i in c(1:5)) {
  all_data[[i]]$ic_cfa <- -all_data[[i]]$ic_cfa
}

load("~/covariate_imputed.RData")
covariate_imputed$n_eid <- as.character(covariate_imputed$n_eid)
colnames(covariate_imputed)[colnames(covariate_imputed) != "n_eid"] <-
  paste0("cov_", colnames(covariate_imputed)[colnames(covariate_imputed) != "n_eid"])

# 使用第一个插补数据集
dat <- all_data[[1]]
dat <- merge(dat, covariate_imputed, by = "n_eid")

# 定义变量
# load significant exposures
load("~/ic_cfa_cluster_multivariable_long_range_new.RData")
exposures_ic_cfa <- cluster.reduce_long$sig.vars

load("~/ic_sum_cluster_multivariable_long_range_new.RData")
exposures_ic_sum <- cluster.reduce_long$sig.vars

exposures <- intersect(exposures_ic_cfa, exposures_ic_sum)
missing_vars <- exposures[!exposures %in% names(all_data[[1]])]
print(missing_vars)
exposures <- setdiff(exposures, c("ethnicityAsian", "ethnicityMixed"))
exposures <- c(exposures, "ethnicity")

mediators <- c("ic_cfa", "ic_sum")  
biomarkers <-
  c(
    Cs(
      alanine_aminotransferase,
      albumin,
      alkaline_phosphatase,
      apolipoprotein_A,
      apolipoprotein_B,
      aspartate_aminotransferase,
      C_reactive_protein,
      cholesterol,
      creatinine,
      cystatin_C,
      direct_bilirubin,
      gamma_glutamyltransferase,
      glucose,
      hbA1c,
      HDL_cholesterol,
      IGF1,
      LDL_direct,
      lipoprotein_A,
      phosphate,
      total_bilirubin,
      triglycerides,
      urate,
      urea,
      vitamin_D
    )
  )


# 定义协变量（根据您之前的模型）
# base_covariates <- c("birth_cohort", "sex", "recruitment_centre", 
#                      "education_years", "hshld_income", "ethnicity", 
#                      "number_medications", "IPAQ_activity_group", "smoking_status",
#                      setdiff(colnames(covariate_imputed), c("n_eid", "cov_sex", "cov_location_of_assessment_centre",
#                                                             "cov_smoking_status")))

# IGF1特殊协变量（包含身高）
# igf1_covariates <- c(base_covariates, "standing_height")

# 创建结果存储列表
results_list <- list()
counter <- 1

# 设置模拟次数
sims <- 500

# 开始中介分析循环
cat("开始中介分析...\n")
total_combinations <- length(exposures) * length(mediators) * length(biomarkers)
current_combo <- 0

for (exposure in exposures) {
  for (mediator in mediators) {
    for (biomarker in biomarkers) {
      
      current_combo <- current_combo + 1
      cat(sprintf("\r进度: %d/%d - 当前: %s -> %s -> %s", 
                  current_combo, total_combinations, exposure, mediator, biomarker))
      
      # 根据生物标志物类型选择协变量
      # if (biomarker == "IGF1") {
      #   covariates <- igf1_covariates
      # } else {
      #   covariates <- base_covariates
      # }
      
      # 构建变量名（使用残差变量）
      resid_biomarker <- paste0("rlog_", biomarker)
      
      # 检查所需变量是否存在
      # required_vars <- c(exposure, mediator, resid_biomarker, covariates)
      
      required_vars <- c(exposure, mediator, resid_biomarker)
      missing_vars <- required_vars[!required_vars %in% names(dat)]
      
      if (length(missing_vars) > 0) {
        warning(paste("缺失变量:", paste(missing_vars, collapse = ", "), "- 跳过此组合"))
        next
      }
      
      # 创建完整数据集（删除缺失值）
      # analysis_vars <- c(exposure, mediator, resid_biomarker, covariates)
      
      analysis_vars <- c(exposure, mediator, resid_biomarker)
      modeling_data <- dat[complete.cases(dat[, analysis_vars]), ]
      
      # 检查是否有足够的数据
      if (nrow(modeling_data) < 50) {
        warning(paste("数据量不足 (n =", nrow(modeling_data), ") - 跳过此组合"))
        next
      }
      
      # 构建模型公式
      ## 模型1: 暴露 -> 中介
      # m_formula <- as.formula(
      #   paste(mediator, "~", exposure, "+", paste(covariates, collapse = " + "))
      # )
      
      m_formula <- as.formula(
        paste(mediator, "~", exposure)
      )
      
      ## 模型2: 暴露 + 中介 -> 生物标志物
      # y_formula <- as.formula(
      #   paste(resid_biomarker, "~", exposure, "+", mediator, "+", 
      #         paste(covariates, collapse = " + "))
      # )
      
      y_formula <- as.formula(
        paste(resid_biomarker, "~", exposure, "+", mediator)
      )
      
      # 拟合模型
      tryCatch({
        # 拟合中介模型
        m_model <- lm(m_formula, data = modeling_data)
        
        # 拟合结局模型
        y_model <- lm(y_formula, data = modeling_data)
        
        # 进行中介分析
        med_result <- mediate(
          model.m = m_model,
          model.y = y_model,
          treat = exposure,
          mediator = mediator,
          # robustSE = TRUE,
          boot = TRUE,
          sims = sims
        )
        
        # 提取结果
        result_row <- data.frame(
          Exposure = exposure,
          Mediator = mediator,
          Biomarker = biomarker,
          ACME_Estimate = med_result$d0,
          ACME_CI_Lower = med_result$d0.ci[1],
          ACME_CI_Upper = med_result$d0.ci[2],
          ACME_pvalue = med_result$d0.p,
          ADE_Estimate = med_result$z0,
          ADE_CI_Lower = med_result$z0.ci[1],
          ADE_CI_Upper = med_result$z0.ci[2],
          ADE_pvalue = med_result$z0.p,
          Total_Effect = med_result$tau.coef,
          Total_CI_Lower = med_result$tau.ci[1],
          Total_CI_Upper = med_result$tau.ci[2],
          Total_pvalue = med_result$tau.p,
          Prop_Mediated = med_result$n0,
          Prop_CI_Lower = med_result$n0.ci[1],
          Prop_CI_Upper = med_result$n0.ci[2],
          Prop_pvalue = med_result$n0.p,
          N = nrow(modeling_data),
          StringsAsFactors = FALSE
        )
        
        # 存储结果
        results_list[[counter]] <- result_row
        counter <- counter + 1
        
      }, error = function(e) {
        # 如果出错，创建包含NA的结果行
        error_result <- data.frame(
          Exposure = exposure,
          Mediator = mediator,
          Biomarker = biomarker,
          ACME_Estimate = NA,
          ACME_CI_Lower = NA,
          ACME_CI_Upper = NA,
          ACME_pvalue = NA,
          ADE_Estimate = NA,
          ADE_CI_Lower = NA,
          ADE_CI_Upper = NA,
          ADE_pvalue = NA,
          Total_Effect = NA,
          Total_CI_Lower = NA,
          Total_CI_Upper = NA,
          Total_pvalue = NA,
          Prop_Mediated = NA,
          Prop_CI_Lower = NA,
          Prop_CI_Upper = NA,
          Prop_pvalue = NA,
          N = nrow(modeling_data),
          StringsAsFactors = FALSE
        )
        
        results_list[[counter]] <- error_result
        counter <- counter + 1
        
        warning(paste("中介分析出错:", e$message, "- 组合:", exposure, mediator, biomarker))
      })
    }
  }
}

# 合并所有结果
cat("\n合并结果...\n")
final_results <- do.call(rbind, results_list)

# 添加显著性标记
final_results$ACME_Significant <- ifelse(final_results$ACME_pvalue < 0.05, "Yes", "No")
final_results$ADE_Significant <- ifelse(final_results$ADE_pvalue < 0.05, "Yes", "No")
final_results$Total_Significant <- ifelse(final_results$Total_pvalue < 0.05, "Yes", "No")

# 保存结果
output_file <- "~/mediation_exposure_ic_biomarker_results_new.csv"
write.csv(final_results, file = output_file, row.names = FALSE)

cat("\n分析完成! 结果已保存至:", output_file, "\n")


# mediation_exposure_ic_disease----
library(survival)
library(Hmisc)
library(glue)
library(mediation)
library(data.table)

## laod_data----
# load analysis datasets
load("~/final_recoded_analysis_data.RData")
for (i in c(1:5)) {
  all_data[[i]]$ic_cfa <- -all_data[[i]]$ic_cfa
}

# load NCD data
load("~/NCD_all_subsets.RData")

# load variable categories
categories <- read.csv("~/Argentieri UKB dataset data dictionary.csv")
categories$Category[which(categories$Variable == "gym")] <- "Physical activity"

# load significant exposures
load("~/ic_cfa_cluster_multivariable_long_range_new.RData")
exposures_ic_cfa <- cluster.reduce_long$sig.vars

load("~/ic_sum_cluster_multivariable_long_range_new.RData")
exposures_ic_sum <- cluster.reduce_long$sig.vars

# load covariate data
load("~/covariate_imputed.RData")
covariate_imputed$n_eid <- as.character(covariate_imputed$n_eid)
colnames(covariate_imputed)[colnames(covariate_imputed) != "n_eid"] <-
  paste0("cov_", colnames(covariate_imputed)[colnames(covariate_imputed) != "n_eid"])
colnames(covariate_imputed)[4] <- "BMI"

## survival_vars----
exposures <- intersect(exposures_ic_cfa, exposures_ic_sum)
missing_vars <- exposures[!exposures %in% names(all_data[[1]])]
print(missing_vars)
exposures <- setdiff(exposures, c("ethnicityAsian", "ethnicityMixed"))
exposures <- c(exposures, "ethnicity")


### Create 5-year birth cohorts ----

# function to calculate birth cohorts
split_birth_year <- function(x){
  x$birth_cohort <- ifelse(
    x$birth_year >= 1935 & x$birth_year < 1940,
    "1935-1940",
    ifelse(
      x$birth_year >= 1940 & x$birth_year < 1945,
      "1940-1945",
      ifelse(
        x$birth_year >= 1945 & x$birth_year < 1950,
        "1945-1950",
        ifelse(
          x$birth_year >= 1950 & x$birth_year < 1955,
          "1950-1955",
          ifelse(
            x$birth_year >= 1955 & x$birth_year < 1960,
            "1955-1960",
            ifelse(
              x$birth_year >= 1960 & x$birth_year < 1965,
              "1960-1965",
              ifelse(
                x$birth_year >= 1965 & x$birth_year <= 1970, 
                "1965-1970", 
                NA
              )
            )
          )
        )
      )
    )
  )
  
  x$birth_cohort <- as.factor(x$birth_cohort)
  return(x)
}

# execute function across imputed datasets to create 5-year age bands
all_data <- lapply(all_data, split_birth_year)

### Scale -----

# scale function
scale_numeric <- function(x) { 
  # create logical vector of numeric columns
  nums <- sapply(x, is.numeric)
  
  # list of numeric variables to exclude from scaling
  scale_exclude <- c(
    Cs(
      recruitment_age,
      censor_age,
      n_eid,
      time,
      ACM_survival_time,
      hazard,
      birth_year,
      BMI
    )
  )
  
  # exclude those columns I don't want to scale
  nums[names(nums) %in% scale_exclude] <- FALSE # don't want to scale these
  
  # don't bother scaling other numeric cols not in analysis
  nums[names(nums) %nin% exposures] <- FALSE 
  
  # perform scale
  x[nums] <- scale(x[nums],
                   scale = TRUE)
  
  # return entire dataset
  return(x)
}

# scale desired numeric columns
all_data <- lapply(all_data, scale_numeric)

# set contrasts for regression
set_contrasts <- function(x) {
  
  # find ordered variables
  ord <- sapply(x, is.ordered)
  
  # set contrasts to only linear
  for (k in seq(ncol(x[ord]))) {
    contrasts(x[ord][[k]], how.many = 1) <- contr.poly(nlevels(x[ord][[k]]))
  }
  
  return(x)
  
}

# run in datasets
all_data <- lapply(all_data, set_contrasts)


## merge_disease_data----
# merge ICD-10 data with ACM datasets
all_data_ncd <- lapply(all_data, function(x)
  as.data.frame(
    merge(x, 
          dat_NCD_all,
          by = "n_eid",
          all = FALSE,
          sort = FALSE)
  )
)

# merge covarites data
all_data_ncd <- lapply(all_data_ncd, function(x)
  as.data.frame(
    merge(x, 
          covariate_imputed,
          by = "n_eid",
          all = FALSE,
          sort = FALSE)
  )
)

rm(dat_NCD_all, all_data)


## make_lists----
disease_list <- c(
  "Colorectal cancer",
  "Lung cancer",
  "Esophageal cancer",
  "Liver cancer",
  "Pancreatic cancer",
  "Brain cancer",
  "Leukemia",
  "Lymphoma",
  "Breast cancer",
  "Ovarian cancer",
  "Prostate cancer",
  "Type II diabetes",
  "Ischemic heart disease",
  "Cerebrovascular diseases",
  "Emphysema, COPD",
  "Chronic liver diseases",
  "Chronic kidney diseases",
  "All-cause dementia",
  "Vascular dementia",
  "Alzheimer's disease",
  "Parkinson's disease",
  "Rheumatoid arthritis",
  "Macular degeneration",
  "Osteoporosis",
  "Osteoarthritis",
  "Hypertension",
  "Obesity",
  "Dyslipidemia"
)

outcomes <- c(
  Cs(
    colon_cancer,
    lung_cancer,
    eso_cancer,
    liver_cancer,
    pancreatic_cancer,
    brain_cancer,
    leukemia,
    lymphoma,
    breast_cancer,
    ovarian_cancer,
    prostate_cancer,
    diabetes,
    CVD,
    cerebro,
    COPD,
    liver,
    kidney,
    all_dementia,
    vasc_dementia,
    alzheimers,
    parkinsons,
    rheumatoid,
    macular,
    osteoporosis,
    osteoarthritis,
    hypertension,
    obesity,
    dyslipidemia
  )
)

disease_results <- as.list(seq(1, length(disease_list)))
names(disease_results) <- disease_list

# load list of functions to identify and exclude prevalent cases
source("~/identify_prev_cases.R")

identify_prev_cases <- identify_prev_cases_list[2:29]
names(identify_prev_cases) <- outcomes

exposures <- exposures
mediators <- c("ic_cfa", "ic_sum")
outcomes <- outcomes

# 设置模拟次数
sims <- 500  # 使用500次进行初步分析

# 设置输出文件路径
output_file <- "~/mediation_exposure_ic_disease_all_cases_survreg_new.csv"

# 检查是否已存在结果文件，如果存在则读取已分析的疾病
completed_diseases <- c()
if (file.exists(output_file)) {
  existing_results <- read.csv(output_file)
  completed_diseases <- unique(existing_results$Disease)
  cat("已找到现有结果文件，已完成的疾病:", paste(completed_diseases, collapse = ", "), "\n")
} else {
  cat("未找到现有结果文件，将创建新文件\n")
}

# 确定从哪个疾病开始
# 设置要跳过的疾病
skip_diseases <- c("Lung cancer", "Rheumatoid arthritis")  # 可以添加多个要跳过的疾病

# 确定从哪个疾病开始
start_index <- 1
if (length(completed_diseases) > 0) {
  last_completed <- tail(completed_diseases, 1)
  start_index <- which(disease_list == last_completed) + 1
  cat("将从第", start_index, "个疾病开始:", disease_list[start_index], "\n")
}

# 跳过指定的疾病
while (start_index <= length(disease_list) && disease_list[start_index] %in% skip_diseases) {
  cat("跳过疾病:", disease_list[start_index], "\n")
  start_index <- start_index + 1
}

if (start_index > length(disease_list)) {
  cat("所有疾病都已分析完成或跳过\n")
  quit()
}

cat("实际从第", start_index, "个疾病开始:", disease_list[start_index], "\n")

# 开始中介分析循环（按疾病循环）
cat("开始中介分析: exposures -> IC -> diseases\n")
total_diseases <- length(disease_list)
current_disease_idx <- 0

for (disease_idx in start_index:total_diseases) {
  disease <- disease_list[disease_idx]
  outcome <- outcomes[disease_idx]
  current_disease_idx <- disease_idx
  
  cat(sprintf("\n=== 正在分析疾病 %d/%d: %s ===\n", 
              disease_idx, total_diseases, disease))
  
  # 为当前疾病创建结果存储列表
  disease_results_list <- list()
  counter <- 1
  
  # function to identify prevalent disease cases at baseline
  data <- lapply(all_data_ncd, identify_prev_cases[[outcome]])
  dat <- data[[1]]
  
  # 循环暴露和中介变量
  for (mediator in mediators) {
    for (exposure in exposures) {
      
      cat(sprintf("  分析: %s -> %s -> %s\n", exposure, mediator, disease))
      
      # 获取事件和生存时间变量名
      event_var <- glue('{outcome}_event')
      survival_var <- glue('{outcome}_survival_time')
      
      # 根据疾病类型创建分析数据集
      if (disease %in% c("Hypertension", "Obesity", "Dyslipidemia")) {
        # 横向疾病 - 使用完整数据
        analysis_data <- dat
      } else {
        # 生存分析疾病 - 筛选生存时间 > 0 的观测
        analysis_data <- subset(dat, get(survival_var) > 0)
      }
      
      # 检查所需变量是否存在
      required_vars <- c(exposure, mediator, event_var, survival_var)
      missing_vars <- required_vars[!required_vars %in% names(dat)]
      
      if (length(missing_vars) > 0) {
        warning(paste("缺失变量:", paste(missing_vars, collapse = ", "), "- 跳过此组合"))
        next
      }
      
      tryCatch({
        # 模型1: exposure -> mediator (线性模型，无协变量)
        m_formula <- as.formula(paste(mediator, "~", exposure))
        m_model <- lm(m_formula, data = analysis_data)
        
        # 模型2: exposure + mediator -> disease (根据疾病类型选择模型)
        if (disease %in% c("Hypertension", "Obesity", "Dyslipidemia")) {
          # 横向数据 - 使用逻辑回归
          y_formula <- as.formula(paste(event_var, "~", exposure, "+", mediator))
          y_model <- glm(y_formula, family = "binomial", data = analysis_data)
          
        } else {
          # 生存数据 - 使用参数生存模型 (survreg)
          y_formula <- as.formula(paste("Surv(", survival_var, ",", event_var, ") ~", 
                                        exposure, "+", mediator))
          y_model <- survreg(y_formula, data = analysis_data, dist = "weibull")
        }
        
        # 进行中介分析
        med_result <- mediate(
          model.m = m_model,
          model.y = y_model,
          treat = exposure,
          mediator = mediator,
          robustSE = TRUE,
          boot = TRUE,
          sims = sims,
          outcome = survival_var
        )
        
        rm(m_model, y_model)
        
        # 提取结果
        result_row <- data.frame(
          Exposure = exposure,
          Mediator = mediator,
          Disease = disease,
          Outcome = outcome,
          ACME_Estimate = med_result$d0,
          ACME_CI_Lower = med_result$d0.ci[1],
          ACME_CI_Upper = med_result$d0.ci[2],
          ACME_pvalue = med_result$d0.p,
          ADE_Estimate = med_result$z0,
          ADE_CI_Lower = med_result$z0.ci[1],
          ADE_CI_Upper = med_result$z0.ci[2],
          ADE_pvalue = med_result$z0.p,
          Total_Effect = med_result$tau.coef,
          Total_CI_Lower = med_result$tau.ci[1],
          Total_CI_Upper = med_result$tau.ci[2],
          Total_pvalue = med_result$tau.p,
          Prop_Mediated = med_result$n0,
          Prop_CI_Lower = med_result$n0.ci[1],
          Prop_CI_Upper = med_result$n0.ci[2],
          Prop_pvalue = med_result$n0.p,
          N = nrow(analysis_data),
          Model_Type = ifelse(disease %in% c("Hypertension", "Obesity", "Dyslipidemia"), 
                              "Logistic", "Weibull"),
          Baseline_Cases_Included = "Yes",
          StringsAsFactors = FALSE
        )
        
        # 存储结果到当前疾病的结果列表
        disease_results_list[[counter]] <- result_row
        counter <- counter + 1
        
      }, error = function(e) {
        # 如果出错，创建包含NA的结果行
        error_result <- data.frame(
          Exposure = exposure,
          Mediator = mediator,
          Disease = disease,
          Outcome = outcome,
          ACME_Estimate = NA,
          ACME_CI_Lower = NA,
          ACME_CI_Upper = NA,
          ACME_pvalue = NA,
          ADE_Estimate = NA,
          ADE_CI_Lower = NA,
          ADE_CI_Upper = NA,
          ADE_pvalue = NA,
          Total_Effect = NA,
          Total_CI_Lower = NA,
          Total_CI_Upper = NA,
          Total_pvalue = NA,
          Prop_Mediated = NA,
          Prop_CI_Lower = NA,
          Prop_CI_Upper = NA,
          Prop_pvalue = NA,
          N = nrow(analysis_data),
          Model_Type = ifelse(disease %in% c("Hypertension", "Obesity", "Dyslipidemia"), 
                              "Logistic", "Weibull"),
          Baseline_Cases_Included = "Yes",
          StringsAsFactors = FALSE
        )
        
        disease_results_list[[counter]] <- error_result
        counter <- counter + 1
        
        warning(paste("中介分析出错:", e$message, "- 组合:", exposure, mediator, disease))
        
        rm(med_result)
      })
    }
  }
  
  # 合并当前疾病的所有结果
  if (length(disease_results_list) > 0) {
    disease_final_results <- do.call(rbind, disease_results_list)
    
    # 添加显著性标记
    disease_final_results$ACME_Significant <- ifelse(disease_final_results$ACME_pvalue < 0.05, "Yes", "No")
    disease_final_results$ADE_Significant <- ifelse(disease_final_results$ADE_pvalue < 0.05, "Yes", "No")
    disease_final_results$Total_Significant <- ifelse(disease_final_results$Total_pvalue < 0.05, "Yes", "No")
    
    # 保存当前疾病的结果（追加到文件）
    write.table(disease_final_results, 
                file = output_file, 
                sep = ",",
                row.names = FALSE, 
                col.names = !file.exists(output_file),  # 如果文件不存在则写表头，否则不写
                append = file.exists(output_file))
    
    cat(sprintf("已完成疾病 %s 的分析，结果已保存\n", disease))
  } else {
    cat(sprintf("疾病 %s 没有有效结果可保存\n", disease))
  }
}

cat("\n所有疾病分析完成! 最终结果已保存至:", output_file, "\n")


# mediation_exposure_ic_death----
library(survival)
library(Hmisc)
library(glue)
library(mediation)
library(data.table)

## laod_data----
# load analysis datasets
load("~/final_recoded_analysis_data.RData")
for (i in c(1:5)) {
  all_data[[i]]$ic_cfa <- -all_data[[i]]$ic_cfa
}

# load NCD data
load("~/NCD_all_subsets.RData")

# load variable categories
categories <- read.csv("~/Argentieri UKB dataset data dictionary.csv")
categories$Category[which(categories$Variable == "gym")] <- "Physical activity"

# load significant exposures
load("~/ic_cfa_cluster_multivariable_long_range_new.RData")
exposures_ic_cfa <- cluster.reduce_long$sig.vars

load("~/ic_sum_cluster_multivariable_long_range_new.RData")
exposures_ic_sum <- cluster.reduce_long$sig.vars

# load covariate data
load("~/covariate_imputed.RData")
covariate_imputed$n_eid <- as.character(covariate_imputed$n_eid)
colnames(covariate_imputed)[colnames(covariate_imputed) != "n_eid"] <-
  paste0("cov_", colnames(covariate_imputed)[colnames(covariate_imputed) != "n_eid"])
colnames(covariate_imputed)[4] <- "BMI"

# load death data
load("~/ukb_death.RData")
death <- data
rm(data)
colnames(death)
death <- death[, c("n_eid", "event", "event_time")]
colnames(death) <- c("n_eid", "death_event", "death_survival_time")


## survival_vars----
exposures <- intersect(exposures_ic_cfa, exposures_ic_sum)
missing_vars <- exposures[!exposures %in% names(all_data[[1]])]
print(missing_vars)
exposures <- setdiff(exposures, c("ethnicityAsian", "ethnicityMixed"))
exposures <- c(exposures, "ethnicity")


### Create 5-year birth cohorts ----

# function to calculate birth cohorts
split_birth_year <- function(x){
  x$birth_cohort <- ifelse(
    x$birth_year >= 1935 & x$birth_year < 1940,
    "1935-1940",
    ifelse(
      x$birth_year >= 1940 & x$birth_year < 1945,
      "1940-1945",
      ifelse(
        x$birth_year >= 1945 & x$birth_year < 1950,
        "1945-1950",
        ifelse(
          x$birth_year >= 1950 & x$birth_year < 1955,
          "1950-1955",
          ifelse(
            x$birth_year >= 1955 & x$birth_year < 1960,
            "1955-1960",
            ifelse(
              x$birth_year >= 1960 & x$birth_year < 1965,
              "1960-1965",
              ifelse(
                x$birth_year >= 1965 & x$birth_year <= 1970, 
                "1965-1970", 
                NA
              )
            )
          )
        )
      )
    )
  )
  
  x$birth_cohort <- as.factor(x$birth_cohort)
  return(x)
}

# execute function across imputed datasets to create 5-year age bands
all_data <- lapply(all_data, split_birth_year)

### Scale -----

# scale function
scale_numeric <- function(x) { 
  # create logical vector of numeric columns
  nums <- sapply(x, is.numeric)
  
  # list of numeric variables to exclude from scaling
  scale_exclude <- c(
    Cs(
      recruitment_age,
      censor_age,
      n_eid,
      time,
      ACM_survival_time,
      hazard,
      birth_year,
      BMI
    )
  )
  
  # exclude those columns I don't want to scale
  nums[names(nums) %in% scale_exclude] <- FALSE # don't want to scale these
  
  # don't bother scaling other numeric cols not in analysis
  nums[names(nums) %nin% exposures] <- FALSE 
  
  # perform scale
  x[nums] <- scale(x[nums],
                   scale = TRUE)
  
  # return entire dataset
  return(x)
}

# scale desired numeric columns
all_data <- lapply(all_data, scale_numeric)

# set contrasts for regression
set_contrasts <- function(x) {
  
  # find ordered variables
  ord <- sapply(x, is.ordered)
  
  # set contrasts to only linear
  for (k in seq(ncol(x[ord]))) {
    contrasts(x[ord][[k]], how.many = 1) <- contr.poly(nlevels(x[ord][[k]]))
  }
  
  return(x)
  
}

# run in datasets
all_data <- lapply(all_data, set_contrasts)


## merge_disease_data----
# merge ICD-10 data with ACM datasets
all_data_ncd <- lapply(all_data, function(x)
  as.data.frame(
    merge(x, 
          dat_NCD_all,
          by = "n_eid",
          all = FALSE,
          sort = FALSE)
  )
)

# merge covarites data
all_data_ncd <- lapply(all_data_ncd, function(x)
  as.data.frame(
    merge(x, 
          covariate_imputed,
          by = "n_eid",
          all = FALSE,
          sort = FALSE)
  )
)

# merge death data
all_data_ncd <- lapply(all_data_ncd, function(x)
  as.data.frame(
    merge(x, 
          death,
          by = "n_eid",
          all = FALSE,
          sort = FALSE)
  )
)

# merge baseline dx data with ACM datasets
# all_data_ncd <- lapply(all_data_ncd, function(x)
#   as.data.frame(
#     merge(x, 
#           dat_dx,
#           by = "eid",
#           all = FALSE,
#           sort = FALSE)
#   )
# )

# rm(dat_dx, dat_NCD_all, all_data)
rm(dat_NCD_all, all_data)


## make_lists----
disease_list <- c(
  "Death"
)

outcomes <- c(
  Cs(
    death
  )
)

disease_results <- as.list(seq(1, length(disease_list)))
names(disease_results) <- disease_list

# load list of functions to identify and exclude prevalent cases
source("~/identify_prev_cases.R")

identify_prev_cases <- identify_prev_cases_list[2:29]
names(identify_prev_cases) <- outcomes

exposures <- exposures
mediators <- c("ic_cfa", "ic_sum")
outcomes <- outcomes

# 设置模拟次数
sims <- 500  # 使用500次进行初步分析

# 设置输出文件路径
output_file <- "~/mediation_exposure_ic_death.csv"

# 检查是否已存在结果文件，如果存在则读取已分析的疾病
completed_diseases <- c()
if (file.exists(output_file)) {
  existing_results <- read.csv(output_file)
  completed_diseases <- unique(existing_results$Disease)
  cat("已找到现有结果文件，已完成的疾病:", paste(completed_diseases, collapse = ", "), "\n")
} else {
  cat("未找到现有结果文件，将创建新文件\n")
}

# 确定从哪个疾病开始
# 设置要跳过的疾病
skip_diseases <- c()  # 可以添加多个要跳过的疾病

# 确定从哪个疾病开始
start_index <- 1
if (length(completed_diseases) > 0) {
  last_completed <- tail(completed_diseases, 1)
  start_index <- which(disease_list == last_completed) + 1
  cat("将从第", start_index, "个疾病开始:", disease_list[start_index], "\n")
}

# 跳过指定的疾病
while (start_index <= length(disease_list) && disease_list[start_index] %in% skip_diseases) {
  cat("跳过疾病:", disease_list[start_index], "\n")
  start_index <- start_index + 1
}

if (start_index > length(disease_list)) {
  cat("所有疾病都已分析完成或跳过\n")
  quit()
}

cat("实际从第", start_index, "个疾病开始:", disease_list[start_index], "\n")

# 开始中介分析循环（按疾病循环）
cat("开始中介分析: exposures -> IC -> diseases\n")
total_diseases <- length(disease_list)
current_disease_idx <- 0

for (disease_idx in start_index:total_diseases) {
  disease <- disease_list[disease_idx]
  outcome <- outcomes[disease_idx]
  current_disease_idx <- disease_idx
  
  cat(sprintf("\n=== 正在分析疾病 %d/%d: %s ===\n", 
              disease_idx, total_diseases, disease))
  
  # 为当前疾病创建结果存储列表
  disease_results_list <- list()
  counter <- 1
  
  # function to identify prevalent disease cases at baseline
  # data <- lapply(all_data_ncd, identify_prev_cases[[outcome]])
  data <- all_data_ncd
  dat <- data[[1]]
  
  # 循环暴露和中介变量
  for (mediator in mediators) {
    for (exposure in exposures) {
      
      cat(sprintf("  分析: %s -> %s -> %s\n", exposure, mediator, disease))
      
      # 获取事件和生存时间变量名
      event_var <- glue('{outcome}_event')
      survival_var <- glue('{outcome}_survival_time')
      
      # 根据疾病类型创建分析数据集
      if (disease %in% c("Hypertension", "Obesity", "Dyslipidemia")) {
        # 横向疾病 - 使用完整数据
        analysis_data <- dat
      } else {
        # 生存分析疾病 - 筛选生存时间 > 0 的观测
        analysis_data <- subset(dat, get(survival_var) > 0)
      }
      
      # 检查所需变量是否存在
      required_vars <- c(exposure, mediator, event_var, survival_var)
      missing_vars <- required_vars[!required_vars %in% names(dat)]
      
      if (length(missing_vars) > 0) {
        warning(paste("缺失变量:", paste(missing_vars, collapse = ", "), "- 跳过此组合"))
        next
      }
      
      tryCatch({
        # 模型1: exposure -> mediator (线性模型，无协变量)
        m_formula <- as.formula(paste(mediator, "~", exposure))
        m_model <- lm(m_formula, data = analysis_data)
        
        # 模型2: exposure + mediator -> disease (根据疾病类型选择模型)
        if (disease %in% c("Hypertension", "Obesity", "Dyslipidemia")) {
          # 横向数据 - 使用逻辑回归
          y_formula <- as.formula(paste(event_var, "~", exposure, "+", mediator))
          y_model <- glm(y_formula, family = "binomial", data = analysis_data)
          
        } else {
          # 生存数据 - 使用参数生存模型 (survreg)
          y_formula <- as.formula(paste("Surv(", survival_var, ",", event_var, ") ~", 
                                        exposure, "+", mediator))
          y_model <- survreg(y_formula, data = analysis_data, dist = "weibull")
        }
        
        # 进行中介分析
        med_result <- mediate(
          model.m = m_model,
          model.y = y_model,
          treat = exposure,
          mediator = mediator,
          robustSE = TRUE,
          boot = TRUE,
          sims = sims,
          outcome = survival_var
        )
        
        rm(m_model, y_model)
        
        # 提取结果
        result_row <- data.frame(
          Exposure = exposure,
          Mediator = mediator,
          Disease = disease,
          Outcome = outcome,
          ACME_Estimate = med_result$d0,
          ACME_CI_Lower = med_result$d0.ci[1],
          ACME_CI_Upper = med_result$d0.ci[2],
          ACME_pvalue = med_result$d0.p,
          ADE_Estimate = med_result$z0,
          ADE_CI_Lower = med_result$z0.ci[1],
          ADE_CI_Upper = med_result$z0.ci[2],
          ADE_pvalue = med_result$z0.p,
          Total_Effect = med_result$tau.coef,
          Total_CI_Lower = med_result$tau.ci[1],
          Total_CI_Upper = med_result$tau.ci[2],
          Total_pvalue = med_result$tau.p,
          Prop_Mediated = med_result$n0,
          Prop_CI_Lower = med_result$n0.ci[1],
          Prop_CI_Upper = med_result$n0.ci[2],
          Prop_pvalue = med_result$n0.p,
          N = nrow(analysis_data),
          Model_Type = ifelse(disease %in% c("Hypertension", "Obesity", "Dyslipidemia"), 
                              "Logistic", "Weibull"),
          Baseline_Cases_Included = "Yes",
          StringsAsFactors = FALSE
        )
        
        # 存储结果到当前疾病的结果列表
        disease_results_list[[counter]] <- result_row
        counter <- counter + 1
        
      }, error = function(e) {
        # 如果出错，创建包含NA的结果行
        error_result <- data.frame(
          Exposure = exposure,
          Mediator = mediator,
          Disease = disease,
          Outcome = outcome,
          ACME_Estimate = NA,
          ACME_CI_Lower = NA,
          ACME_CI_Upper = NA,
          ACME_pvalue = NA,
          ADE_Estimate = NA,
          ADE_CI_Lower = NA,
          ADE_CI_Upper = NA,
          ADE_pvalue = NA,
          Total_Effect = NA,
          Total_CI_Lower = NA,
          Total_CI_Upper = NA,
          Total_pvalue = NA,
          Prop_Mediated = NA,
          Prop_CI_Lower = NA,
          Prop_CI_Upper = NA,
          Prop_pvalue = NA,
          N = nrow(analysis_data),
          Model_Type = ifelse(disease %in% c("Hypertension", "Obesity", "Dyslipidemia"), 
                              "Logistic", "Weibull"),
          Baseline_Cases_Included = "Yes",
          StringsAsFactors = FALSE
        )
        
        disease_results_list[[counter]] <- error_result
        counter <- counter + 1
        
        warning(paste("中介分析出错:", e$message, "- 组合:", exposure, mediator, disease))
        
        rm(med_result)
      })
    }
  }
  
  # 合并当前疾病的所有结果
  if (length(disease_results_list) > 0) {
    disease_final_results <- do.call(rbind, disease_results_list)
    
    # 添加显著性标记
    disease_final_results$ACME_Significant <- ifelse(disease_final_results$ACME_pvalue < 0.05, "Yes", "No")
    disease_final_results$ADE_Significant <- ifelse(disease_final_results$ADE_pvalue < 0.05, "Yes", "No")
    disease_final_results$Total_Significant <- ifelse(disease_final_results$Total_pvalue < 0.05, "Yes", "No")
    
    # 保存当前疾病的结果（追加到文件）
    write.table(disease_final_results, 
                file = output_file, 
                sep = ",",
                row.names = FALSE, 
                col.names = !file.exists(output_file),  # 如果文件不存在则写表头，否则不写
                append = file.exists(output_file))
    
    cat(sprintf("已完成疾病 %s 的分析，结果已保存\n", disease))
  } else {
    cat(sprintf("疾病 %s 没有有效结果可保存\n", disease))
  }
}

# 最终完成信息
cat("\n所有疾病分析完成! 最终结果已保存至:", output_file, "\n")


# mediation_exposure_ic_organbioage----
# exposure_IC_organs_mediation_analysis
library(mediation)
library(dplyr)
library(data.table)
library(Hmisc)


## load----
# load analysis datasets
load("~/final_recoded_analysis_data.RData")
for (i in c(1:5)) {
  all_data[[i]]$ic_cfa <- -all_data[[i]]$ic_cfa
}

# load organs mortality bioage
org_data <- read.csv("~/AllOrgans_BioAge_merged.csv")
organs <- setdiff(colnames(org_data), "n_eid")

# load variable categories
categories <- read.csv("~/Argentieri UKB dataset data dictionary.csv")
categories$Category[which(categories$Variable == "gym")] <- "Physical activity"

load("~/covariate_imputed.RData")
covariate_imputed$n_eid <- as.character(covariate_imputed$n_eid)
colnames(covariate_imputed)[colnames(covariate_imputed) != "n_eid"] <-
  paste0("cov_", colnames(covariate_imputed)[colnames(covariate_imputed) != "n_eid"])


## merge----
# merge in organs mortality bioage
for (k in seq_along(all_data)) {
  all_data[[k]] <- merge(
    all_data[[k]],
    org_data,
    by = "n_eid",
    all.x = TRUE,
    all.y = FALSE,
    sort = FALSE)
}


## set vars----
dat <- all_data[[1]]
dat <- merge(dat, covariate_imputed, by = "n_eid")

# 定义变量
# load significant exposures
load("~/ic_cfa_cluster_multivariable_long_range_new.RData")
exposures_ic_cfa <- cluster.reduce_long$sig.vars

load("~/ic_sum_cluster_multivariable_long_range_new.RData")
exposures_ic_sum <- cluster.reduce_long$sig.vars

exposures <- intersect(exposures_ic_cfa, exposures_ic_sum)
missing_vars <- exposures[!exposures %in% names(all_data[[1]])]
print(missing_vars)
exposures <- setdiff(exposures, c("ethnicityAsian", "ethnicityMixed"))
exposures <- c(exposures, "ethnicity")

mediators <- c("ic_cfa", "ic_sum")


## mediation_analysis----
# 创建结果存储列表
results_list <- list()
counter <- 1

# 设置模拟次数
sims <- 500

# 开始中介分析循环
cat("开始中介分析...\n")
total_combinations <- length(exposures) * length(mediators) * length(organs)
current_combo <- 0

for (exposure in exposures) {
  for (mediator in mediators) {
    for (organ in organs) {
      
      current_combo <- current_combo + 1
      cat(sprintf("\r进度: %d/%d - 当前: %s -> %s -> %s", 
                  current_combo, total_combinations, exposure, mediator, organ))
      
      # 构建变量名
      resid_organ <- organ
      
      # 检查所需变量是否存在
      # required_vars <- c(exposure, mediator, resid_organ, covariates)
      
      required_vars <- c(exposure, mediator, resid_organ)
      missing_vars <- required_vars[!required_vars %in% names(dat)]
      
      if (length(missing_vars) > 0) {
        warning(paste("缺失变量:", paste(missing_vars, collapse = ", "), "- 跳过此组合"))
        next
      }
      
      # 创建完整数据集（删除缺失值）
      # analysis_vars <- c(exposure, mediator, resid_organ, covariates)
      
      analysis_vars <- c(exposure, mediator, resid_organ)
      modeling_data <- dat[complete.cases(dat[, analysis_vars]), ]
      
      # 检查是否有足够的数据
      if (nrow(modeling_data) < 50) {
        warning(paste("数据量不足 (n =", nrow(modeling_data), ") - 跳过此组合"))
        next
      }
      
      m_formula <- as.formula(
        paste(mediator, "~", exposure)
      )
      
      y_formula <- as.formula(
        paste(resid_organ, "~", exposure, "+", mediator)
      )
      
      # 拟合模型
      tryCatch({
        # 拟合中介模型
        m_model <- lm(m_formula, data = modeling_data)
        
        # 拟合结局模型
        y_model <- lm(y_formula, data = modeling_data)
        
        # 进行中介分析
        med_result <- mediate(
          model.m = m_model,
          model.y = y_model,
          treat = exposure,
          mediator = mediator,
          # robustSE = TRUE,
          boot = TRUE,
          sims = sims
        )
        
        # 提取结果
        result_row <- data.frame(
          Exposure = exposure,
          Mediator = mediator,
          Organ = organ,
          ACME_Estimate = med_result$d0,
          ACME_CI_Lower = med_result$d0.ci[1],
          ACME_CI_Upper = med_result$d0.ci[2],
          ACME_pvalue = med_result$d0.p,
          ADE_Estimate = med_result$z0,
          ADE_CI_Lower = med_result$z0.ci[1],
          ADE_CI_Upper = med_result$z0.ci[2],
          ADE_pvalue = med_result$z0.p,
          Total_Effect = med_result$tau.coef,
          Total_CI_Lower = med_result$tau.ci[1],
          Total_CI_Upper = med_result$tau.ci[2],
          Total_pvalue = med_result$tau.p,
          Prop_Mediated = med_result$n0,
          Prop_CI_Lower = med_result$n0.ci[1],
          Prop_CI_Upper = med_result$n0.ci[2],
          Prop_pvalue = med_result$n0.p,
          N = nrow(modeling_data),
          StringsAsFactors = FALSE
        )
        
        # 存储结果
        results_list[[counter]] <- result_row
        counter <- counter + 1
        
      }, error = function(e) {
        # 如果出错，创建包含NA的结果行
        error_result <- data.frame(
          Exposure = exposure,
          Mediator = mediator,
          Organ = organ,
          ACME_Estimate = NA,
          ACME_CI_Lower = NA,
          ACME_CI_Upper = NA,
          ACME_pvalue = NA,
          ADE_Estimate = NA,
          ADE_CI_Lower = NA,
          ADE_CI_Upper = NA,
          ADE_pvalue = NA,
          Total_Effect = NA,
          Total_CI_Lower = NA,
          Total_CI_Upper = NA,
          Total_pvalue = NA,
          Prop_Mediated = NA,
          Prop_CI_Lower = NA,
          Prop_CI_Upper = NA,
          Prop_pvalue = NA,
          N = nrow(modeling_data),
          StringsAsFactors = FALSE
        )
        
        results_list[[counter]] <- error_result
        counter <- counter + 1
        
        warning(paste("中介分析出错:", e$message, "- 组合:", exposure, mediator, organ))
      })
    }
  }
}

# 合并所有结果
cat("\n合并结果...\n")
final_results <- do.call(rbind, results_list)

# 添加显著性标记
final_results$ACME_Significant <- ifelse(final_results$ACME_pvalue < 0.05, "Yes", "No")
final_results$ADE_Significant <- ifelse(final_results$ADE_pvalue < 0.05, "Yes", "No")
final_results$Total_Significant <- ifelse(final_results$Total_pvalue < 0.05, "Yes", "No")

# 保存结果
output_file <- "~/mediation_exposure_ic_organ_results.csv"
write.csv(final_results, file = output_file, row.names = FALSE)

cat("\n分析完成! 结果已保存至:", output_file, "\n")

