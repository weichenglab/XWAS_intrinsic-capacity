library(Hmisc)
library(dplyr)
library(pbapply)
library(mice)
library(data.table)
library(glue)


# prepare_data----
# duplicate dataset for PCA
load("~/all_data_disc_rep_scotwales.RData")
data_pca <- all_data

# make rownames n_eid
for (k in seq_along(data_pca)) {
  rownames(data_pca[[k]]) <- data_pca[[k]]$n_eid
}

# all pollution vars significant in XWAS
pollution_vars <- 
  c(
    Cs(
      NO_2010,
      NO2_2005,
      NO2_2006,
      NO2_2007,
      NO2_2010,
      PM10_2007,
      PM10_2010,
      PM2.5_2010,
      PM2.5_absorbance_2010
    )
  )

# all greenspace and natural environment vars significant in XWAS
greenspace_vars <- 
  c(
    Cs(
      greenspace_buffer_1000m,
      greenspace_buffer_300m,
      natural_environment_buffer_1000m,
      natural_environment_buffer_300m
    )
  )

# all noise pollution vars
noise_pollution_vars <-
  c(
    Cs(
      daytime_sound_average,
      evening_sound_average,
      night_sound_average,
      sound_average_16hr,
      sound_average_24hr
    )
  )

# all traffic vars
traffic_vars <-
  c(
    Cs(
      road_length_sum_100m,
      traffic_load_major_roads
    )
  )


# run PCA in each imputed dataset - set scale to F because already scaled above
set.seed(3456)
pollution_PCA_list <- 
  lapply(data_pca, function(x) {
    prcomp(x[which(names(x) %in% pollution_vars)], 
           scale = FALSE)
  }
  )

set.seed(3456)
greenspace_PCA_list <- 
  lapply(data_pca, function(x) {
    prcomp(x[which(names(x) %in% greenspace_vars)], 
           scale = FALSE)
  }
  )

set.seed(3456)
noise_pollution_PCA_list <- 
  lapply(data_pca, function(x) {
    prcomp(x[which(names(x) %in% noise_pollution_vars)], 
           scale = FALSE)
  }
  )

set.seed(3456)
traffic_PCA_list <- 
  lapply(data_pca, function(x) {
    prcomp(x[which(names(x) %in% traffic_vars)], 
           scale = FALSE)
  }
  )

# summary to see explained variance per PC
summary(pollution_PCA_list[[1]])
summary(pollution_PCA_list[[2]])
summary(pollution_PCA_list[[3]])
summary(pollution_PCA_list[[4]])
summary(pollution_PCA_list[[5]])

summary(greenspace_PCA_list[[1]])
summary(greenspace_PCA_list[[2]])
summary(greenspace_PCA_list[[3]])
summary(greenspace_PCA_list[[4]])
summary(greenspace_PCA_list[[5]])

summary(noise_pollution_PCA_list[[1]])
summary(noise_pollution_PCA_list[[2]])
summary(noise_pollution_PCA_list[[3]])
summary(noise_pollution_PCA_list[[4]])
summary(noise_pollution_PCA_list[[5]])

summary(traffic_PCA_list[[1]])
summary(traffic_PCA_list[[2]])
summary(traffic_PCA_list[[3]])
summary(traffic_PCA_list[[4]])
summary(traffic_PCA_list[[5]])

# get df of pollution PC scores for each participant
pollution_PCA_dfs <- 
  lapply(pollution_PCA_list, function(x) {
    # get individual PC scores
    df <- data.frame(x$x)
    # subset to just 3 PCs
    df <- df[1:3]
    # rename columns
    colnames(df) <- c("air_pollution_PC1", 
                      "air_pollution_PC2",
                      "air_pollution_PC3")
    # return df
    return(df)
  }
  )

# get df of greenspace PC scores for each participant
greenspace_PCA_dfs <- 
  lapply(greenspace_PCA_list, function(x) {
    # get individual PC scores
    df <- data.frame(x$x)
    # subset to just 2 PCs
    df <- df[1:2]
    # rename columns
    colnames(df) <- c("greenspace_PC1", 
                      "greenspace_PC2")
    # return df
    return(df)
  }
  )

# get df of noise pollution PC scores for each participant
noise_pollution_PCA_dfs <- 
  lapply(noise_pollution_PCA_list, function(x) {
    # get individual PC scores
    df <- data.frame(x$x)
    # subset to just 1 PC
    df <- df[1:1]
    # rename columns
    colnames(df) <- c("noise_pollution_PC1")
    # return df
    return(df)
  }
  )

# get df of traffic PC scores for each participant
traffic_PCA_dfs <- 
  lapply(traffic_PCA_list, function(x) {
    # get individual PC scores
    df <- data.frame(x$x)
    # subset to just 1 PC
    df <- df[1:1]
    # rename columns
    colnames(df) <- c("traffic_PC1")
    # return df
    return(df)
  }
  )

# make n_eids a column again for merge with larger dataset
for (k in seq_along(pollution_PCA_dfs)) {
  pollution_PCA_dfs[[k]]$n_eid <- rownames(pollution_PCA_dfs[[k]])
}

# make n_eids a column again for merge with larger dataset
for (k in seq_along(greenspace_PCA_dfs)) {
  greenspace_PCA_dfs[[k]]$n_eid <- rownames(greenspace_PCA_dfs[[k]])
}

# make n_eids a column again for merge with larger dataset
for (k in seq_along(noise_pollution_PCA_dfs)) {
  noise_pollution_PCA_dfs[[k]]$n_eid <- rownames(noise_pollution_PCA_dfs[[k]])
}

# make n_eids a column again for merge with larger dataset
for (k in seq_along(traffic_PCA_dfs)) {
  traffic_PCA_dfs[[k]]$n_eid <- rownames(traffic_PCA_dfs[[k]])
}

# merge PCA dfs together and save
pca_dfs <- as.list(seq_along(greenspace_PCA_dfs))
for (k in seq_along(pca_dfs)) {
  pca_dfs[[k]] <- 
    merge(pollution_PCA_dfs[[k]],
          greenspace_PCA_dfs[[k]],
          by = "n_eid",
          sort = FALSE)
}

for (k in seq_along(pca_dfs)) {
  pca_dfs[[k]] <- 
    merge(pca_dfs[[k]],
          noise_pollution_PCA_dfs[[k]],
          by = "n_eid",
          sort = FALSE)
}

for (k in seq_along(pca_dfs)) {
  pca_dfs[[k]] <- 
    merge(pca_dfs[[k]],
          traffic_PCA_dfs[[k]],
          by = "n_eid",
          sort = FALSE)
}

# check
colnames(pca_dfs[[1]])
nrow(pca_dfs[[1]])


# save_PCA
# according to loadings, PC1 is inversely related to the pollution vars. So flip sign for sensible interpretation.
for (k in seq_along(pca_dfs)) {
  pca_dfs[[k]]$air_pollution_PC1 <- pca_dfs[[k]]$air_pollution_PC1 * (-1)
}

# save
save(pca_dfs, file = "~/physical_environment_PCA_all_sexes.RData")


# merge_PCA
# load 
load("~/physical_environment_PCA_all_sexes.RData")

# scale for analyses
for (k in seq_along(pca_dfs)) {
  pca_dfs[[k]][-1] <- scale(pca_dfs[[k]][-1], scale = TRUE)
}


# merge with analysis data
for (k in seq_along(all_data)) {
  all_data[[k]] <- 
    merge(all_data[[k]],
          pca_dfs[[k]],
          by = "n_eid",
          sort = FALSE)
}

#check
nrow(all_data[[1]])

# merge ic data
# load ic_cfa data
load("~/IC20250603.rdata") # N=59346
ic_cfa <- data_with_scores
colnames(ic_cfa)
ic_cfa <- ic_cfa[, c("n_eid", "all")]
colnames(ic_cfa) <- c("n_eid", "ic_cfa")
ic_cfa$n_eid <- as.character(ic_cfa$n_eid)
rm(data_with_scores)

all_data <- lapply(all_data, function(x)
  as.data.frame(
    merge(x, 
          ic_cfa,
          by = "n_eid")
  )
)

# load ic_sum data
load("~/ic_sum.rdata") # N=59346
ic_sum <- processed_data
colnames(ic_sum)
ic_sum <- ic_sum[, c("n_eid", "IC_sum")]
colnames(ic_sum) <- c("n_eid", "ic_sum")
ic_sum$n_eid <- as.character(ic_sum$n_eid)
rm(processed_data)

all_data <- lapply(all_data, function(x)
  as.data.frame(
    merge(x, 
          ic_sum,
          by = "n_eid")
  )
)

#check
nrow(all_data[[1]])

# save
save(all_data, file = "~/final_recoded_analysis_data.RData")


# laod_data----
# load analysis datasets
load("~/final_recoded_analysis_data.RData")

# load variable categories
categories <- read.csv("~/Argentieri UKB dataset data dictionary.csv")
categories$Category[which(categories$Variable == "gym")] <- "Physical activity"

# load significant exposures
load("~/cluster_multivariable_long_range_new.RData")
exposures_ic_cfa <- cluster.reduce_long$sig.vars

load("~/cluster_multivariable_long_range_new.RData")
exposures_ic_sum <- cluster.reduce_long$sig.vars


exposures <- union(exposures_ic_cfa, exposures_ic_sum)
missing_vars <- exposures[!exposures %in% names(all_data[[1]])]
print(missing_vars)
exposures <- setdiff(exposures, c("ethnicityAsian", "ethnicityBlack", "ethnicityMixed"))
exposures <- c(exposures, "ethnicity")

# load biomarker data
load("~/biomarker_disease/biomarker.RData")
biomarker <- data
rm(data)

# merge data
for (k in seq_along(all_data)) {
  all_data[[k]] <- merge(
    all_data[[k]],
    biomarker,
    by = "n_eid",
    all.x = TRUE,
    all.y = FALSE,
    sort = FALSE)
}


# set_biomarkers----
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

## Scale -----

# scale function
scale_numeric <- function(x) { 
  # create logical vector of numeric columns
  nums <- sapply(x, is.numeric)
  
  # list of numeric variables to exclude from scaling
  scale_exclude <- c(
    biomarkers, 
    Cs(
      recruitment_age,
      censor_age,
      n_eid,
      time,
      hazard,
      birth_year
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


# 生物标志物的对数转换
log_names <- paste0("log_", biomarkers)

# 逐个数据集进行对数转换
for(k in seq_along(all_data)) {
  # 对每个生物标志物进行对数转换
  for(i in seq_along(biomarkers)) {
    biomarker <- biomarkers[i]
    log_col <- log_names[i]
    
    if(biomarker %in% names(all_data[[k]])) {
      # 获取生物标志物值
      values <- all_data[[k]][[biomarker]]
      # 对数转换，处理非正数值
      all_data[[k]][[log_col]] <- ifelse(values > 0, log(values), NA)
    } else {
      warning(paste("在数据集", k, "中，生物标志物", biomarker, "不存在"))
      all_data[[k]][[log_col]] <- NA
    }
  }
}

# 验证转换结果
cat("对数转换完成，检查前几个观测值:\n")
if(length(log_names) > 0 && log_names[1] %in% names(all_data[[1]])) {
  print(head(all_data[[1]][, c(biomarkers[1], log_names[1])]))
}

# 计算年龄调整的残差（按性别分别计算）
cat("开始计算年龄调整残差...\n")

## 创建男性和女性数据集
male_dat <- lapply(all_data, function(x) x[x$sex == "1", ])
female_dat <- lapply(all_data, function(x) x[x$sex == "0", ])

## 运行回归并提取残差
residuals_men <- lapply(log_names, function(biomarker) {
  lapply(male_dat, function(dat) {
    # 检查是否有足够的数据点
    if(sum(!is.na(dat[[biomarker]])) > 10) {
      fit <- lm(as.formula(paste0(biomarker, " ~ recruitment_age")), 
                data = dat, na.action = na.exclude)
      ifelse(!is.na(resid(fit)), resid(fit) + fit$coefficients["(Intercept)"], NA)
    } else {
      rep(NA, nrow(dat))
    }
  })
})

residuals_women <- lapply(log_names, function(biomarker) {
  lapply(female_dat, function(dat) {
    # 检查是否有足够的数据点
    if(sum(!is.na(dat[[biomarker]])) > 10) {
      fit <- lm(as.formula(paste0(biomarker, " ~ recruitment_age")), 
                data = dat, na.action = na.exclude)
      ifelse(!is.na(resid(fit)), resid(fit) + fit$coefficients["(Intercept)"], NA)
    } else {
      rep(NA, nrow(dat))
    }
  })
})

## 创建残差变量名
resid_vars <- paste0("r", log_names)

## 将残差添加到数据集
for (j in seq_along(resid_vars)) {
  for (k in seq_along(male_dat)) {
    if(length(residuals_men[[j]][[k]]) == nrow(male_dat[[k]])) {
      male_dat[[k]][resid_vars[j]] <- residuals_men[[j]][[k]]
    }
    if(length(residuals_women[[j]][[k]]) == nrow(female_dat[[k]])) {
      female_dat[[k]][resid_vars[j]] <- residuals_women[[j]][[k]]
    }
  }
}

## 重新合并男性和女性数据
resid_dat <- lapply(seq_along(all_data), function(k) {
  male_subset <- subset(male_dat[[k]], select = c("n_eid", resid_vars))
  female_subset <- subset(female_dat[[k]], select = c("n_eid", resid_vars))
  rbind(male_subset, female_subset)
})

## 合并残差数据到主数据集
for (k in seq_along(all_data)) {
  all_data[[k]] <- merge(all_data[[k]], resid_dat[[k]], 
                         by = "n_eid", all = FALSE, sort = FALSE)
}

# 检查合并结果
cat("原始数据行数:", nrow(all_data[[1]]), "\n")
cat("残差变量:", resid_vars, "\n")

# 保存处理后的数据集
save(all_data, file = glue("~/biomarker_analysis_data.RData"))
cat("已保存生物标志物分析数据集\n")

# 运行生物标志物分析模型
cat("开始运行生物标志物分析模型...\n")

# 设置并行计算
options(scipen = 999)
pboptions(type = "timer", char = "=")
cores <- 24

# 准备结果变量名
names <- biomarkers

# 创建结果列表
biomarker_results <- as.list(seq_along(resid_vars))
names(biomarker_results) <- names

# 运行模型
for (k in seq_along(resid_vars)) {
  
  ## Model function ----
  
  # 根据生物标志物类型设置不同的协变量
  if (resid_vars[k] == "rlog_IGF1") {
    # IGF1特殊模型：包含standing_height
    model_function <- function(x) {
      models <- lapply(all_data, function(y) {
        lm(as.formula(
          paste(
            resid_vars[k],
            paste(x,
                  "birth_cohort + sex +
                              recruitment_centre + education_years + hshld_income + ethnicity + 
                              standing_height +
                              number_medications +
                              IPAQ_activity_group + smoking_status", sep = " + "),
            sep = " ~ ")
        ), data = y)
      })
      pool <- pool(models)
      rm(models)
      return(pool)
    }
  } else {
    # 普通生物标志物模型
    model_function <- function(x) {
      models <- lapply(all_data, function(y) {
        lm(as.formula(
          paste(
            resid_vars[k],
            paste(x,
                  "birth_cohort + sex +
                              recruitment_centre + education_years + hshld_income + ethnicity + 
                              number_medications +
                              IPAQ_activity_group + smoking_status", sep = " + "),
            sep = " ~ ")
        ), data = y)
      })
      pool <- pool(models)
      rm(models)
      return(pool)
    }
  }
  
  ## Run models ----
  
  # 创建列表存储模型结果
  pool_models <- as.list(seq(1,length(exposures))) 
  # 运行模型
  pool_models <- pblapply(
    exposures, 
    FUN = model_function, 
    cl = cores
  )
  
  ## Summaries ----
  
  # 获取所有汇总结果
  smry <- lapply(pool_models,
                 summary,
                 conf.int = TRUE,
                 conf.level = 0.95)
  
  # 只保留暴露变量的结果
  for (j in seq(1,length(exposures))) {
    smry[[j]] <- smry[[j]][grepl(exposures[j], smry[[j]]$term, fixed = TRUE), ]
  }
  
  # 合并所有结果
  models_total <- rbindlist(smry)
  
  # 重命名列
  names(models_total)[names(models_total) == "term"] <- "Exposure"
  names(models_total)[names(models_total) == "estimate"] <- "Beta"
  names(models_total)[names(models_total) == "2.5 %"] <- "Beta_2.5%"
  names(models_total)[names(models_total) == "97.5 %"] <- "Beta_97.5%"
  
  ## Categories ----
  
  ## 映射变量名到结果
  models_total$Variable <- NA
  variables <- sort(exposures)
  
  for(j in seq_along(variables)) {
    models_total$Variable[models_total$Exposure %in% models_total$Exposure[substring(
      models_total$Exposure,
      1,
      nchar(variables[[j]])) == variables[[j]]]] <- variables[[j]]
  }
  
  ## 根据变量名添加类别
  models_total <- merge(models_total,  
                        subset(categories, select = c("Variable", "Category")), 
                        by = "Variable", 
                        all = F, 
                        sort = F)
  
  ## FDR ----
  
  ## 使用Benjamini-Hochberg方法计算FDR
  models_total$FDR <- p.adjust(models_total$p.value, method = "BH")
  
  ## Save ----
  
  # 重新排序列
  models_total <- subset(models_total,
                         select = c("Exposure",
                                    "Beta",
                                    "Beta_2.5%",
                                    "Beta_97.5%",
                                    "p.value",
                                    "FDR",
                                    "std.error",
                                    "statistic",
                                    "df",
                                    "Variable",
                                    "Category"
                         ))
  
  ### 输出结果
  options(scipen = 999)
  # 为表格选择列
  models_table <-
    subset(models_total,
           select = c("Exposure",
                      "Variable",
                      "Category",
                      "Beta",
                      "Beta_2.5%",
                      "Beta_97.5%",
                      "p.value",
                      "FDR"))
  
  # 创建显著性列
  models_table$Significant <-
    ifelse(models_table$FDR < 0.05,
           "Yes",
           "No")
  
  # 创建更好的列名
  colnames(models_table) <-
    c("Exposure",
      "Variable",
      "Category",
      "Beta",
      "Beta 2.5% CI",
      "Beta 97.5% CI",
      "P-value",
      "FDR",
      "Significant"
    )
  
  # 添加到结果列表
  biomarker_results[[k]] <- models_table
  
  # 进度跟踪
  cat("\r", paste("已完成:", paste(k, length(biomarker_results), sep = "/")))
}

# 保存结果
save(biomarker_results, file = glue("~/biomarker_analysis_results_resid_new.RData"))
cat("\n生物标志物分析完成，结果已保存\n")

rm(list = ls())