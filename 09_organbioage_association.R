# using IC factor score(ic_cfa) as the reference

# exposure ~ organs mortality bioage

# load----
# load analysis datasets
load("~/all_data_disc_rep_scotwales.RData")

# load organs mortality bioage
org_data <- read.csv("~/AllOrgans_BioAge_merged.csv")
organs <- setdiff(colnames(org_data), "n_eid")

# load XWAS results
load("~/XWAS_ic_cfa_lm_3models_result_new.RData")
rm(model1, model2, model3)
exposures <- c(exposures, "education_years", "ethnicity")

# load variable categories
categories <- read.csv("~/Argentieri UKB dataset data dictionary.csv")
categories$Category[which(categories$Variable == "gym")] <- "Physical activity"


# merge----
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


# variable_prep----
## Create 5-year birth cohorts ----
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

## Scale ----
library(Hmisc)

# scale function
scale_numeric <- function(x) { 
  # create logical vector of numeric columns
  nums <- sapply(x, is.numeric)
  
  # list of numeric variables to exclude from scaling
  scale_exclude <- c(
    Cs(
      predicted_values,
      predicted_scores,
      protAgeAccel,
      recruitment_age,
      age_granular,
      censor_age,
      ACM_event_indicator,
      eid,
      n_eid,
      time,
      ACM_survival_time,
      hazard,
      birth_year,
      ic_cfa
    ),
    organs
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


# run associations----
library(pbapply)
library(mice)
library(data.table)

# 设置全局选项
options(scipen = 999) 
pboptions(type = "timer", char = "=") 

# 定义协变量列表
covar_list <- c("recruitment_age", "recruitment_centre", "education_years", "ethnicity", "sex")

## 模型函数 ----
# 为每个器官年龄创建模型函数
model_function_factory <- function(organ_var) {
  function(exposure_var) {
    models <- lapply(all_data, function(data_df) {
      if (length(covar_list) > 0) {
        # 有协变量
        formula_str <- paste0(
          organ_var, " ~ ", exposure_var, " + ",
          paste(covar_list, collapse = " + ")
        )
      } else {
        # 没有协变量
        formula_str <- paste0(organ_var, " ~ ", exposure_var)
      }
      
      lm(as.formula(formula_str), data = data_df)
    })
    
    pool_result <- mice::pool(models)
    rm(models)
    return(pool_result)
  }
}

## 运行模型 ----

# 为每个器官年龄运行所有暴露变量的分析
all_organ_results <- list()

for (organ in organs) {
  cat("正在分析器官年龄:", organ, "\n")
  
  # 创建该器官的模型函数
  organ_model_function <- model_function_factory(organ)
  
  # 运行该器官的所有暴露变量模型
  pool_models <- pblapply(
    exposures, 
    FUN = organ_model_function
  )
  
  ## 结果汇总 ----
  
  # 获取所有汇总结果
  smry <- lapply(pool_models,
                 summary,
                 conf.int = TRUE,
                 conf.level = 0.95)
  
  # 提取每个模型的暴露变量结果
  for (k in seq_along(exposures)) {
    # 使用固定匹配来确保准确提取暴露变量行
    exposure_pattern <- exposures[k]
    smry[[k]] <- smry[[k]][grepl(exposure_pattern, smry[[k]]$term, fixed = TRUE), ]
    
    # 如果找不到匹配，创建一个空行
    if (nrow(smry[[k]]) == 0) {
      smry[[k]] <- data.frame(
        term = exposures[k],
        estimate = NA,
        std.error = NA,
        statistic = NA,
        df = NA,
        p.value = NA,
        `2.5 %` = NA,
        `97.5 %` = NA,
        check.names = FALSE
      )
    }
  }
  
  # 合并所有结果
  organ_results <- rbindlist(smry, fill = TRUE)
  
  # 重命名列
  names(organ_results)[names(organ_results) == "term"] <- "Exposure"
  names(organ_results)[names(organ_results) == "estimate"] <- "Beta"
  names(organ_results)[names(organ_results) == "2.5 %"] <- "Beta_2.5%"
  names(organ_results)[names(organ_results) == "97.5 %"] <- "Beta_97.5%"
  
  # 添加器官年龄信息
  organ_results$Organ <- organ
  
  ## 添加变量信息 ----
  
  # 映射变量名到结果
  organ_results$Variable <- NA
  variables <- sort(exposures)
  
  for(j in seq_along(variables)) {
    organ_results$Variable[organ_results$Exposure %in% 
                             organ_results$Exposure[substring(
                               organ_results$Exposure,
                               1,
                               nchar(variables[[j]])) == variables[[j]]]] <- variables[[j]]
  }
  
  ## 添加分类信息 ----
  organ_results <- merge(organ_results,  
                         subset(categories, select = c("Variable", "Category")), 
                         by = "Variable", 
                         all.x = TRUE,  # 使用左连接确保所有行都保留
                         sort = FALSE)
  
  ## FDR校正 ----
  # 对每个器官年龄单独进行FDR校正
  organ_results$FDR <- p.adjust(organ_results$p.value, method = "BH")
  
  # 存储该器官的结果
  all_organ_results[[organ]] <- organ_results
  
  # 清理内存
  rm(pool_models, smry, organ_results)
  gc()
}

## 合并所有器官的结果 ----

# 将所有器官的结果合并到一个数据框
models_total <- rbindlist(all_organ_results, fill = TRUE)

## 最终整理和保存 ----

# 重新排序列
models_total <- subset(models_total,
                       select = c("Organ",
                                  "Exposure",
                                  "Variable",
                                  "Category",
                                  "Beta",
                                  "Beta_2.5%",
                                  "Beta_97.5%",
                                  "p.value",
                                  "FDR",
                                  "std.error",
                                  "statistic",
                                  "df"
                       ))

# 创建用于展示的表格
models_table <- subset(models_total,
                       select = c("Organ",
                                  "Exposure",
                                  "Variable",
                                  "Category",
                                  "Beta",
                                  "Beta_2.5%",
                                  "Beta_97.5%",
                                  "p.value",
                                  "FDR"))

# 添加显著性标记
models_table$Significant <- ifelse(models_table$FDR < 0.05, "Yes", "No")

# 美化列名
colnames(models_table) <- c("Organ",
                            "Exposure",
                            "Variable",
                            "Category",
                            "Beta",
                            "Beta 2.5% CI",
                            "Beta 97.5% CI",
                            "P-value",
                            "FDR",
                            "Significant")

# 移除有序变量的".L"后缀
models_table$Exposure <- gsub(".L", "", models_table$Exposure, fixed = TRUE)

# 按器官和分类排序
models_table <- models_table[order(models_table$Organ, models_table$Category, models_table$Variable), ]

## 保存结果 ----

# 保存详细结果
save(
  models_total,
  file = "~/organ_bioage_exposure_associations_detailed_new.RData"
)

# 保存表格
write.csv(
  models_table,
  file = "~/organ_bioage_exposure_associations_table_new.csv",
  row.names = FALSE
)

# 保存显著结果
significant_results <- models_table[models_table$Significant == "Yes", ]
write.csv(
  significant_results,
  file = "~/organ_bioage_exposure_associations_significant_new.csv",
  row.names = FALSE
)
