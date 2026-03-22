# XWAS analysis, using IC factor score(ic_cfa) as the reference

# ic_cfa_XWAS_3models
# load----
load("~/all_data_20250709.RData")
load("~/scotwales_20250709.RData")

# combine discovery_replication and scotwales data sets
for (k in seq_along(all_data)) {
  all_data[[k]] <- rbind(all_data[[k]], scotwales[[k]])
}

save(all_data, file = "~/all_data_disc_rep_scotwales.RData")

# load analysis datasets
load("~/all_data_disc_rep_scotwales.RData")

# load ic_cfa data
load("~/IC20250603.rdata") # N=59346
ic_cfa <- data_with_scores
colnames(ic_cfa)
ic_cfa <- ic_cfa[, c("n_eid", "all")]
colnames(ic_cfa) <- c("n_eid", "ic_cfa")
ic_cfa$n_eid <- as.character(ic_cfa$n_eid)
ic_cfa$ic_cfa <- -ic_cfa$ic_cfa
rm(data_with_scores)

# load covariate data
load("~/covariate_imputed.RData")
covariate_imputed$n_eid <- as.character(covariate_imputed$n_eid)
colnames(covariate_imputed)[colnames(covariate_imputed) != "n_eid"] <-
  paste0("cov_", colnames(covariate_imputed)[colnames(covariate_imputed) != "n_eid"])

# load variable categories
categories <- read.csv("~/Argentieri UKB dataset data dictionary.csv")
categories$Category[which(categories$Variable == "gym")] <- "Physical activity"

# load XWAS function
source("~/XWAS_function.R") 


# merge_data----
# merge ic_cfa data
all_data <- lapply(all_data, function(x)
  as.data.frame(
    merge(x, 
          ic_cfa,
          by = "n_eid")
  )
)

# merge covariate data
all_data <- lapply(all_data, function(x)
  as.data.frame(
    merge(x, 
          covariate_imputed,
          by = "n_eid")
  )
)


# exposure----
library(survival)
library(mice)
library(Hmisc)
library(pbapply)
library(data.table)


## Setting exposures----
# create vector of exposure names
exposures <- as.vector(colnames(all_data[[1]]))

# make list of variables in dataset to exclude from analysis as exposures (including covariates in model)
exclude <- c(
  Cs(
    n_eid, # participant ID
    hazard, # outcome
    ACM_event_indicator, # outcome
    ACM_survival_time, # outcome
    birth_year, # used for creation of birth cohort strata
    recruitment_date, # recruitment metric only
    recruitment_age, # covariate/outcome
    recruitment_centre, # covariate
    education_years, # covariate
    ethnicity, # covariate
    sex, # covariate
    alcohol_freq_old, # only used to create NA for alcohol_freq
    alcohol_status_old, # only used to create NA for alcohol_freq
    alcohol_status, # only used to create NA for alcohol_freq
    sleep_hours, # old var before normalization
    education_college, # redundant to covariate
    education_A_levels, # redundant to covariate
    education_O_levels, # redundant to covariate
    education_CSEs, # redundant to covariate
    education_NVQ, # redundant to covariate
    education_other_professional, # redundant to covariate
    education_none, # redundant to covariate
    
    partial_fiber_score,
    skin_color,
    hair_color,
    cereal,
    bread,
    never_eat_sugar,
    never_eat_eggs,
    never_eat_wheat,
    never_eat_dairy,
    dairy_milk,
    head_side_phone,
    psychiatrist_visit_mental_health,
    doctor_visit_mental_health,
    
    # remove for any XWAS after mortality analysis.
    # hshld_parents,
    # hshld_siblings,
    # mobile_phone_use,
    # mobile_phone_duration,
    # mobile_phone_2yrs,
    # relative_illness_injury_assault,
    # fast_driving,
    # hshld_vehicles,
    # facial_aging,
    # number_sex_partners,
    # sex_age_first,
    
    hot_drink_temp, # not interpretable
    cereal_type, # only used for determining fiber
    bread_type, # only used for determining fiber
    milk_type, # only used to code dairy milk intake
    coffee_type, # only used for determining fiber
    spread_type, # only used for determining fiber
    beef, # component of total red meat
    lamb, # component of total red meat
    pork, # component of total red meat
    cooked_veg, # component of total veg
    salad_or_raw_veg, # component of total veg
    fresh_fruit, # component of total fruit
    dried_fruit, # component of total fruit
    beer_monthly,
    beer_weekly,
    fortified_wine_monthly,
    fortified_wine_weekly,
    other_alcohol_monthly, 
    other_alcohol_weekly,
    red_wine_monthly,
    red_wine_weekly,
    spirits_monthly,
    spirits_weekly,
    white_wine_monthly,
    white_wine_weekly,
    
    LTPA_raw, # numeric version of LTPA variable
    OPA_raw, # numeric version of OPA variable
    sedentary_raw, # numeric version of sedentary variable
    TV_time, # component of sedentary variable
    computer_time, # component of sedentary variable
    driving_time, # component of sedentary variable
    heavy_DIY_4wks, # component of LTPA
    light_DIY_4wks, # component of LTPA
    other_exercise_4wks, # component of LTPA
    pleasure_walks_4wks, # component of LTPA
    strenuous_sports_4wks, # component of LTPA
    above_activity_recommendation, # non-summary
    above_activity_recommendation_incl_walk, # non-summary
    
    MET_mins_moderate_activty, # components of IPAQ
    MET_mins_vigorous_activty, # components of IPAQ
    MET_mins_walking, # components of IPAQ
    MET_mins_sum, # components of IPAQ
    days_activity_sum, # components of IPAQ
    mins_activity_sum, # components of IPAQ
    moderate_activity_over_10mins_days, # components of IPAQ
    vigorous_activity_over_10mins_days, # components of IPAQ
    walked_over_10mins_days, # components of IPAQ
    
    portable_gas_heat, # remove after crosstab QC
    solid_fuel_heat, # remove after crosstab QC
    open_fire_no_central_heat, # remove after crosstab QC
    hshld_grandparent, # remove after crosstab QC
    hshld_other_related, # not interpretable
    hshld_other_unrelated, # not interpretable
    pregnant, # remove after crosstab QC
    
    # ic
    loneliness,
    neuroticism,
    mood_swings,
    miserableness,
    irritability,
    sensitivity,
    fed_up_feelings,
    nervous,
    worrier,
    tense,
    worry_embarassment,
    nerves,
    guilty_feelings,
    risk_taking,
    happiness,
    depressed_mood_freq,
    unenthusiasm_freq,
    tenseness_freq,
    tiredness_freq,
    depressed_whole_week,
    unenthusiastic_whole_week,
    manic,
    irritable,
    IPAQ_activity_group,
    sedentary,
    LTPA,
    OPA
  )
)

# remove variables I don't want to test in XWAS as exposures
exposures <- exposures[exposures %nin% exclude]

# add in categories to sort
exposures <- as.data.frame(exposures) # create df from exposure list
summary <- merge(exposures,
                 categories,
                 by.x = "exposures",
                 by.y = "Variable",
                 all = F) # merge with categories
summary <- summary[order(summary$Category), ] # order exposures by category

## separate out non-exposome variables

# get row positions for non-exposome
non_exposome <- which(
  # categories of non-exposome vars
  summary$Category %in% 
    c("Blood biomarkers",
      "Blood count",
      "Cognitive function",
      "General health",
      "Medical conditions",
      "Physical measures",
      "Urine biomarkers",
      "Medications",
      "Family medical history") |
    # individual disability or illness vars and response levels
    summary$exposures %in% 
    c("blue_badge",
      "attendance_allowance",
      "usual_walking_pace",
      "disability_allowance",
      "unemployed_disability",
      "health_satisfaction",
      "self_illness_injury_assault",
      "MDD",
      "bipolar",
      "narcolepsy")
)

# remove non-exposome variables
summary <- summary[-non_exposome, ]

# sex variables
sex_vars <- which(summary$Category %in% c("Female reproductive factors", "Male reproductive factors"))
male_vars <- which(summary$Category %in% c("Male reproductive factors"))
femmale_vars <- which(summary$Category %in% c("Female reproductive factors"))

# remove female variables
summary <- summary[-sex_vars, ]

# make final vector of exposures ordered by category
exposures <- as.vector(summary$exposures) 


# dict----
# load data dictionary
dict <- read.csv("~/Argentieri UKB dataset data dictionary.csv")

# subset data dictionary to just variables used in imputation
dict <- dict[which(dict$Variable %in% exposures), ]

# subset columns
dict <- dict[c(1:3,5:7)]

# save 
write.csv(dict, 
          row.names = FALSE, 
          "~/exposome_data_dictionary.csv")


# data_prep----
library(caret)

# disc and rep sets
split_disc <- function(x){
  set.seed(2345)
  
  # 将内生力分成几个组（例如5组），添加na.rm = TRUE
  x$ic_cfa_group <- cut(x$ic_cfa, 
                        breaks = quantile(x$ic_cfa, probs = seq(0, 1, 0.2), na.rm = TRUE), 
                        include.lowest = TRUE)
  
  train.rows <- createDataPartition(y = x$ic_cfa_group, p = 0.50, list = FALSE)
  
  dat_disc <- x[train.rows, ]
  dat_disc$ic_cfa_group <- NULL 
  return(dat_disc)
}

split_rep <- function(x){
  set.seed(2345)
  
  # 同样的分组方法，添加na.rm = TRUE
  x$ic_cfa_group <- cut(x$ic_cfa, 
                        breaks = quantile(x$ic_cfa, probs = seq(0, 1, 0.2), na.rm = TRUE), 
                        include.lowest = TRUE)
  
  train.rows <- createDataPartition(y = x$ic_cfa_group, p = 0.50, list = FALSE)
  
  dat_rep <- x[-train.rows, ]
  dat_rep$ic_cfa_group <- NULL 
  return(dat_rep)
}

disc <- lapply(all_data, split_disc)
rep <- lapply(all_data, split_rep)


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
disc <- lapply(disc, split_birth_year)
rep <- lapply(rep, split_birth_year)
all_data <- lapply(all_data, split_birth_year)

## Ordinal contrasts ----
# overriding default polynomial contrasts to only return linear contrasts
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
disc <- lapply(disc, set_contrasts)
rep <- lapply(rep, set_contrasts)
all_data <- lapply(all_data, set_contrasts)

# save_data_list----
# 检查合并后的样本量
cat("合并ic_cfa后的样本量:\n")
sapply(all_data, nrow)
# [1] 58420 58420 58420 58420 58420

# 检查分割后的样本量
cat("发现集样本量:\n")
sapply(disc, nrow)
# [1] 29210 29210 29210 29210 29210

cat("复制集样本量:\n") 
sapply(rep, nrow)
# [1] 29210 29210 29210 29210 29210

# 检查内生力变量的缺失情况
cat("内生力缺失值数量:\n")
sapply(all_data, function(x) sum(is.na(x$ic_cfa)))
# [1] 0 0 0 0 0

save(all_data, disc, rep,
     file = "~/alldata_disc_rep_ic_cfa.RData")


load("~/alldata_disc_rep_ic_cfa.RData")
# ic_cfa取反
for (i in c(1:5)) {
  all_data[[i]]$ic_cfa <- -all_data[[i]]$ic_cfa
  disc[[i]]$ic_cfa <- -disc[[i]]$ic_cfa
  rep[[i]]$ic_cfa <- -rep[[i]]$ic_cfa
}

# XWAS_model1----
# set parameters
outcome <- "ic_cfa"
covariates <- NULL

library(parallel)
# set cores for parallel computation
cores <- detectCores(logical = FALSE) - 1
cores <- 64

source("~/XWAS_function.R") 

XWAS_model1 <- XWAS(
  disc_data = disc,
  rep_data = rep,
  model_type = "lm",
  outcome = outcome,
  covariates = covariates,
  exposures = exposures,
  extra.covar = "overall_health",
  extra.var = "alcohol_freq",
  categories = categories,
  replication = TRUE,
  multi_imputation = TRUE,
  scale = TRUE,
  p_adjust = "BH",
  cores = cores,
  interaction = FALSE
)

# df of results
XWAS_total <- XWAS_model1$summary

# remove ".L" from exposure names for ordinal variables
XWAS_total$Exposure <- gsub(".L", "", XWAS_total$Exposure, fixed = TRUE)

library(glue)
filename <- glue("~/XWAS_ic_cfa_lm_model1.RData")

save(
  XWAS_total,
  file = filename
)


# XWAS_model2----
# set parameters
outcome <- "ic_cfa"
covariates <- c(Cs(cov_age, cov_sex, cov_BMI))

library(parallel)
# set cores for parallel computation
cores <- detectCores(logical = FALSE) - 1
cores <- 64

source("~/XWAS_function.R") 

XWAS_model2 <- XWAS(
  disc_data = disc,
  rep_data = rep,
  model_type = "lm",
  outcome = outcome,
  covariates = covariates,
  exposures = exposures,
  extra.covar = "overall_health",
  extra.var = "alcohol_freq",
  categories = categories,
  replication = TRUE,
  multi_imputation = TRUE,
  scale = TRUE,
  p_adjust = "BH",
  cores = cores,
  interaction = FALSE
)

# df of results
XWAS_total <- XWAS_model2$summary

# remove ".L" from exposure names for ordinal variables
XWAS_total$Exposure <- gsub(".L", "", XWAS_total$Exposure, fixed = TRUE)

library(glue)
filename <- glue("~/XWAS_ic_cfa_lm_model2.RData")

save(
  XWAS_total,
  file = filename
)


# XWAS_model3----
# set parameters
outcome <- "ic_cfa"
covariates <- setdiff(colnames(covariate_imputed), c("n_eid", "cov_townsend_deprivation_index", 
                                                     "cov_smoking_status", "cov_alcohol_intake_frequency",
                                                     "cov_physical_activity"))

library(parallel)
# set cores for parallel computation
cores <- detectCores(logical = FALSE) - 1
cores <- 64

source("~/XWAS_function.R") 

XWAS_model3 <- XWAS(
  disc_data = disc,
  rep_data = rep,
  model_type = "lm",
  outcome = outcome,
  covariates = covariates,
  exposures = exposures,
  extra.covar = "overall_health",
  extra.var = "alcohol_freq",
  categories = categories,
  replication = TRUE,
  multi_imputation = TRUE,
  scale = TRUE,
  p_adjust = "BH",
  cores = cores,
  interaction = FALSE
)

# df of results
XWAS_total <- XWAS_model3$summary

# remove ".L" from exposure names for ordinal variables
XWAS_total$Exposure <- gsub(".L", "", XWAS_total$Exposure, fixed = TRUE)

library(glue)
filename <- glue("~/XWAS_ic_cfa_lm_model3_new.RData")

save(
  XWAS_total,
  file = filename
)


# 3models_result----
load("~/XWAS_ic_cfa_lm_model1.RData")
model1 <- XWAS_total
exposures1 <- model1[which(model1$FDR.rep < 0.05), ]
exposures1 <- unique(exposures1$Variable)

load("~/XWAS_ic_cfa_lm_model2.RData")
model2 <- XWAS_total
exposures2 <- model2[which(model2$FDR.rep < 0.05), ]
exposures2 <- unique(exposures2$Variable)

load("~/XWAS_ic_cfa_lm_model3_new.RData")
model3 <- XWAS_total
exposures3 <- model3[which(model3$FDR.rep < 0.05), ]
exposures3 <- unique(exposures3$Variable)

exposures <- intersect(intersect(exposures1, exposures2), exposures3)
save(model1, model2, model3, exposures, file = "~/XWAS_ic_cfa_lm_3models_result_new.RData")