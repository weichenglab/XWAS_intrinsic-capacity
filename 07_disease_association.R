library(survival)
library(Hmisc)
library(pbapply)
library(mice)
library(data.table)
library(glue)

# laod_data----
# load analysis datasets
load("~/final_recoded_analysis_data.RData")

# load NCD data
load("~/NCD_all_subsets.RData")

# load variable categories
categories <- read.csv("~/Argentieri UKB dataset data dictionary.csv")
categories$Category[which(categories$Variable == "gym")] <- "Physical activity"

# load significant exposures
load("~/cluster_multivariable_long_range_new.RData")
exposures_ic_cfa <- cluster.reduce_long$sig.vars

load("~/cluster_multivariable_long_range_new.RData")
exposures_ic_sum <- cluster.reduce_long$sig.vars

# load covariate data
load("~/covariate_imputed.RData")
covariate_imputed$n_eid <- as.character(covariate_imputed$n_eid)
colnames(covariate_imputed)[colnames(covariate_imputed) != "n_eid"] <-
  paste0("cov_", colnames(covariate_imputed)[colnames(covariate_imputed) != "n_eid"])
colnames(covariate_imputed)[4] <- "BMI"

# survival_vars----
exposures <- union(exposures_ic_cfa, exposures_ic_sum)
missing_vars <- exposures[!exposures %in% names(all_data[[1]])]
print(missing_vars)
exposures <- setdiff(exposures, c("ethnicityAsian", "ethnicityBlack", "ethnicityMixed"))
exposures <- c(exposures, "ethnicity")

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


# merge_disease_data----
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


# make_lists----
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


# run_models----
library(parallel)

# # list for results
# disease_results <- as.list(seq(1, length(disease_list)))
# names(disease_results) <- disease_list
# 
# # set global R options
# options(scipen = 999) # turn off scientific notation
# pboptions(type = "timer", char = "=") # initialize progress bar
# 
# # set number of cores for parallel running
# cores <- detectCores(logical = FALSE)
# cores <- cores/2

cores <- 64

# run models for each disease
# for (k in seq_along(disease_list)) {
for (k in seq(1,length(disease_list))) {
  
  event <- glue('{outcomes[k]}_event')
  survival_var <- glue('{outcomes[k]}_survival_time')
  
  ## Participant exclusions ----
  
  # function to identify prevalent disease cases at baseline
  data <- lapply(all_data_ncd, identify_prev_cases[[outcomes[k]]])
  
  ## Age at censoring ----
  
  if (disease_list[k] %nin% c("Hypertension", "Obesity", "Dyslipidemia")) {
    # create age at censoring variable for age-at-risk analysis
    for(j in seq_along(data)) {
      # divide survival time (days) by 365.25 to get time in years
      # change to numeric because survival time is a difftime object
      data[[j]]$time <- 
        as.numeric(data[[j]][[survival_var]] / 365.25) 
      # add time (years) to recruitment age to get censor age
      data[[j]]$censor_age <-
        data[[j]]$recruitment_age + data[[j]]$time 
    }
  }
  
  ## Model function ----
  
  ## add sex-specific variables
  
  # set glm for cross-sectional outcomes
  if (disease_list[k] %in% c("Hypertension", "Obesity", "Dyslipidemia")) {
    
    model_function <- function(x) {
      
      glm_formula <- glue("{event} ~ 
            {x} + 
            birth_cohort + sex +
            recruitment_centre + education_years + hshld_income + ethnicity + 
            IPAQ_activity_group + smoking_status")
      
      models <- lapply(data, function(y)
        glm(as.formula(glm_formula), family = "binomial", data = y)
      )
      
      pool <- pool(models)
      rm(models)
      return(pool)
    }
    
    # otherwise use Cox model
  } else if (disease_list[k] %in% c("Breast cancer", "Ovarian cancer", "Prostate cancer")) {
    
    model_function <- function(x) {
      
      model_formula <- glue("Surv({survival_var}, {event}) ~ 
            {x} + 
            birth_cohort + sex +
            recruitment_centre + education_years + hshld_income + ethnicity + 
            IPAQ_activity_group + smoking_status")
      
      models <- lapply(data, function(y)
        coxph(as.formula(model_formula), data = y)
      )
      
      pool <- pool(models)
      rm(models)
      return(pool)
    }
    
  } else {
    
    model_function <- function(x) {
      
      model_formula <- glue("Surv({survival_var}, {event}) ~ 
            {x} + 
            birth_cohort + sex +
            recruitment_centre + education_years + hshld_income + ethnicity + 
            IPAQ_activity_group + smoking_status")
      
      models <- lapply(data, function(y)
        coxph(as.formula(model_formula), data = y)
      )
      
      pool <- pool(models)
      rm(models)
      return(pool)
    }
  }
  
  ## Run models ----
  
  # create list to store model results
  pool_models <- as.list(seq(1,length(exposures))) 
  # run models
  pool_models <- pblapply(exposures, model_function, cl=cores)
  
  ## Summaries ----
  
  # get list of summaries for all pooled models (minus 3 above that overlap with covariates)
  smry <- lapply(pool_models,
                 summary,
                 conf.int = TRUE,
                 conf.level = 0.95)
  
  # get results just for exposure
  for (j in seq(1,length(exposures))) {
    smry[[j]] <- smry[[j]][grepl(exposures[j], smry[[j]]$term, fixed = TRUE), ]
  }
  
  # extract all model summaries from the lists and convert to single data frame of estimates
  models_total <- rbindlist(smry)
  
  # rename column for exposure
  names(models_total)[names(models_total) == "term"] <- "Exposure"
  
  # calculate Hazard Ratio
  models_total$"exp(Beta)" <- exp(models_total$estimate)
  
  # exponentiate beta 95% CIs for HR 95% CIs
  models_total$"exp(Beta)_2.5%" <- exp(models_total$`2.5 %`)
  models_total$"exp(Beta)_97.5%" <- exp(models_total$`97.5 %`)
  
  # rename column for betas
  names(models_total)[names(models_total) == "estimate"] <- "Beta"
  
  # rename column for beta 95% CIs
  names(models_total)[names(models_total) == "2.5 %"] <- "Beta_2.5%"
  names(models_total)[names(models_total) == "97.5 %"] <- "Beta_97.5%"
  
  ## Categories ----
  
  ## map variable names to results
  models_total$Variable <- NA
  # create vector of variable names
  variables <- sort(exposures)
  
  # add variable names based on partial match with XWAS output exposure column with variable response level 
  for(j in seq_along(variables)) {
    models_total$Variable[models_total$Exposure %in% models_total$Exposure[substring(
      models_total$Exposure,
      1,
      nchar(variables[[j]])) == variables[[j]]]] <- variables[[j]]
  }
  
  ## add in categories according to match with variable name
  models_total <- merge(models_total,  
                        subset(categories, select = c("Variable", "Category")), 
                        by = "Variable", 
                        all = F, 
                        sort = F)
  
  ## FDR ----
  
  ## calculate FDR in the discovery analyses using benjamini-hochberg method
  models_total$FDR <- p.adjust(models_total$p.value, method = "BH")
  
  ## Save ----
  
  # Re-order columns
  models_total <- subset(models_total,
                         select = c("Exposure",
                                    "Beta",
                                    "Beta_2.5%",
                                    "Beta_97.5%",
                                    "exp(Beta)",
                                    "exp(Beta)_2.5%",
                                    "exp(Beta)_97.5%",
                                    "p.value",
                                    "FDR",
                                    "std.error",
                                    "statistic",
                                    "df",
                                    "Variable",
                                    "Category"
                         ))
  
  ### output results
  options(scipen = 999)
  
  if (disease_list[[k]] %in% c("Hypertension", "Obesity", "Dyslipidemia")) {
    
    # subset results to columns for table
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
    
    # make column for replicated yes/no
    models_table$Significant <-
      ifelse(models_table$FDR < 0.05,
             "Yes",
             "No")
    
    # make nicer column names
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
    
  } else {
    
    # subset results to columns for table
    models_table <-
      subset(models_total,
             select = c("Exposure",
                        "Variable",
                        "Category",
                        "exp(Beta)",
                        "exp(Beta)_2.5%",
                        "exp(Beta)_97.5%",
                        "Beta",
                        "Beta_2.5%",
                        "Beta_97.5%",
                        "p.value",
                        "FDR"))
    
    # make column for replicated yes/no
    models_table$Significant <-
      ifelse(models_table$FDR < 0.05,
             "Yes",
             "No")
    
    # make nicer column names
    colnames(models_table) <-
      c("Exposure",
        "Variable",
        "Category",
        "Hazard Ratio",
        "HR 2.5% CI",
        "HR 97.5% CI",
        "Beta",
        "Beta 2.5% CI",
        "Beta 97.5% CI",
        "P-value",
        "FDR",
        "Significant"
      )
  }
  
  # add to list of results
  disease_results[[k]] <- models_table
  
  # remove disease-specific dataset from memory
  rm(data)
  
  # track progress
  cat("\r", paste("completed:", paste(k, length(disease_results), sep = "/")))
  
}


# save----
library(glue)
save(disease_results, file = glue("~/all_disease_analysis_output_with_exposures_new.RData")
)
rm(list = ls())
