# XWAS sensitive analysis, using IC factor score(ic_cfa) as the reference

# sensitive_analysis----

## ethnicity_white----
# load("~/XWAS_ic_cfa_lm_3models_result_new.RData")
load("~/alldata_disc_rep_ic_cfa.RData")
# ic_cfa取反
for (i in c(1:5)) {
  all_data[[i]]$ic_cfa <- -all_data[[i]]$ic_cfa
  disc[[i]]$ic_cfa <- -disc[[i]]$ic_cfa
  rep[[i]]$ic_cfa <- -rep[[i]]$ic_cfa
}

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

# subset white
all_data_white <- lapply(all_data, function(x) {
  x <- x[which(x$ethnicity == "White"), ]
  return(x)
}
)

white_disc <- lapply(disc, function(x) {
  x <- x[which(x$ethnicity == "White"), ]
  return(x)
}
)

white_rep <- lapply(rep, function(x) {
  x <- x[which(x$ethnicity == "White"), ]
  return(x)
}
)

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
white_disc <- lapply(white_disc, split_birth_year)
white_rep <- lapply(white_rep, split_birth_year)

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
white_disc <- lapply(white_disc, set_contrasts)
white_rep <- lapply(white_rep, set_contrasts)

# set parameters
outcome <- "ic_cfa"
covariates <- setdiff(colnames(covariate_imputed), c("n_eid", "cov_townsend_deprivation_index", 
                                                     "cov_smoking_status", "cov_alcohol_intake_frequency",
                                                     "cov_physical_activity"))
cores <- 64

# run XWAS
XWAS_model_white <- XWAS(
  disc_data = white_disc,
  rep_data = white_rep,
  model_type = "lm",
  outcome = outcome,
  covariates = covariates,
  exposures = exposures,
  categories = categories,
  replication = TRUE,
  multi_imputation = TRUE,
  scale = TRUE,
  p_adjust = "BH",
  cores = cores,
  interaction = FALSE
)

# df of results
XWAS_total <- XWAS_model_white$summary

# remove ".L" from exposure names for ordinal variables
XWAS_total$Exposure <- gsub(".L", "", XWAS_total$Exposure, fixed = TRUE)

save(
  XWAS_total,
  file = "~/XWAS_ic_cfa_lm_white_new.RData"
)


## age----
### old----
# load("~/XWAS_ic_cfa_lm_3models_result_new.RData")
load("~/alldata_disc_rep_ic_cfa.RData")
# ic_cfa取反
for (i in c(1:5)) {
  all_data[[i]]$ic_cfa <- -all_data[[i]]$ic_cfa
  disc[[i]]$ic_cfa <- -disc[[i]]$ic_cfa
  rep[[i]]$ic_cfa <- -rep[[i]]$ic_cfa
}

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

# subset old
all_data_old <- lapply(all_data, function(x) {
  x <- x[which(x$cov_age >= 60), ]
  return(x)
}
)

old_disc <- lapply(disc, function(x) {
  x <- x[which(x$cov_age >= 60), ]
  return(x)
}
)

old_rep <- lapply(rep, function(x) {
  x <- x[which(x$cov_age >= 60), ]
  return(x)
}
)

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
old_disc <- lapply(old_disc, split_birth_year)
old_rep <- lapply(old_rep, split_birth_year)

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
old_disc <- lapply(old_disc, set_contrasts)
old_rep <- lapply(old_rep, set_contrasts)

# set parameters
outcome <- "ic_cfa"
covariates <- setdiff(colnames(covariate_imputed), c("n_eid", "cov_townsend_deprivation_index", 
                                                     "cov_smoking_status", "cov_alcohol_intake_frequency",
                                                     "cov_physical_activity"))
cores <- 64

# run XWAS
XWAS_model_old <- XWAS(
  disc_data = old_disc,
  rep_data = old_rep,
  model_type = "lm",
  outcome = outcome,
  covariates = covariates,
  exposures = exposures,
  categories = categories,
  replication = TRUE,
  multi_imputation = TRUE,
  scale = TRUE,
  p_adjust = "BH",
  cores = cores,
  interaction = FALSE
)

# df of results
XWAS_total <- XWAS_model_old$summary

# remove ".L" from exposure names for ordinal variables
XWAS_total$Exposure <- gsub(".L", "", XWAS_total$Exposure, fixed = TRUE)

save(
  XWAS_total,
  file = "~/XWAS_ic_cfa_lm_old_new.RData"
)

### young----
# load("~/XWAS_ic_cfa_lm_3models_result_new.RData")
load("~/alldata_disc_rep_ic_cfa.RData")
# ic_cfa取反
for (i in c(1:5)) {
  all_data[[i]]$ic_cfa <- -all_data[[i]]$ic_cfa
  disc[[i]]$ic_cfa <- -disc[[i]]$ic_cfa
  rep[[i]]$ic_cfa <- -rep[[i]]$ic_cfa
}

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

# subset young
all_data_young <- lapply(all_data, function(x) {
  x <- x[which(x$cov_age < 60), ]
  return(x)
}
)

young_disc <- lapply(disc, function(x) {
  x <- x[which(x$cov_age < 60), ]
  return(x)
}
)

young_rep <- lapply(rep, function(x) {
  x <- x[which(x$cov_age < 60), ]
  return(x)
}
)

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
young_disc <- lapply(young_disc, split_birth_year)
young_rep <- lapply(young_rep, split_birth_year)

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
young_disc <- lapply(young_disc, set_contrasts)
young_rep <- lapply(young_rep, set_contrasts)

# set parameters
outcome <- "ic_cfa"
covariates <- setdiff(colnames(covariate_imputed), c("n_eid", "cov_townsend_deprivation_index", 
                                                     "cov_smoking_status", "cov_alcohol_intake_frequency",
                                                     "cov_physical_activity"))
cores <- 64

# run XWAS
XWAS_model_young <- XWAS(
  disc_data = young_disc,
  rep_data = young_rep,
  model_type = "lm",
  outcome = outcome,
  covariates = covariates,
  exposures = exposures,
  categories = categories,
  replication = TRUE,
  multi_imputation = TRUE,
  scale = TRUE,
  p_adjust = "BH",
  cores = cores,
  interaction = FALSE
)

# df of results
XWAS_total <- XWAS_model_young$summary

# remove ".L" from exposure names for ordinal variables
XWAS_total$Exposure <- gsub(".L", "", XWAS_total$Exposure, fixed = TRUE)

save(
  XWAS_total,
  file = "~/XWAS_ic_cfa_lm_young_new.RData"
)


## sex----
# load result data
load("~/XWAS_ic_cfa_lm_3models_result_new.RData")
load("~/alldata_disc_rep_ic_cfa.RData")

# load covariate data
load("~/covariate_imputed.RData")
covariate_imputed$n_eid <- as.character(covariate_imputed$n_eid)
colnames(covariate_imputed)[colnames(covariate_imputed) != "n_eid"] <-
  paste0("cov_", colnames(covariate_imputed)[colnames(covariate_imputed) != "n_eid"])

# load variable categories
categories <- read.csv("~/Argentieri UKB dataset data dictionary.csv")
categories$Category[which(categories$Variable == "gym")] <- "Physical activity"

# add in categories to sort
exposures <- as.data.frame(exposures) # create df from exposure list
summary <- merge(exposures,
                 categories,
                 by.x = "exposures",
                 by.y = "Variable",
                 all = F) # merge with categories
summary <- summary[order(summary$Category), ] # order exposures by category

# get vector of just exposure names
exposures <- as.vector(summary$exposures) # make final vector of exposures ordered by category

# load XWAS function
source("~/XWAS_function.R") 

library(survival)
library(mice)
library(Hmisc)
library(pbapply)
library(data.table)


# men_data
all_data_man <- lapply(all_data, function(x) {
  x <- x[which(x$sex == "1"), ]
  return(x)
})

mult_disc <- lapply(disc, function(x) {
  x <- x[which(x$sex == "1"), ]
  return(x)
}
)

mult_rep <- lapply(rep, function(x) {
  x <- x[which(x$sex == "1"), ]
  return(x)
}
)

# women_data
all_data_women <- lapply(all_data, function(x) {
  x <- x[which(x$sex == "0"), ]
  return(x)
})

fmult_disc <- lapply(disc, function(x) {
  x <- x[which(x$sex == "0"), ]
  return(x)
}
)

fmult_rep <- lapply(rep, function(x) {
  x <- x[which(x$sex == "0"), ]
  return(x)
}
)

### save_sex_data_list----
# 检查分割后的样本量
cat("男性发现集样本量:\n")
sapply(mult_disc, nrow)
# [1] 13370 13370 13370 13370 13370

cat("男性复制集样本量:\n") 
sapply(mult_rep, nrow)
# [1] 13577 13577 13577 13577 13577

# 检查分割后的样本量
cat("女性发现集样本量:\n")
sapply(fmult_disc, nrow)
# [1] 15840 15840 15840 15840 15840

cat("女性复制集样本量:\n") 
sapply(fmult_rep, nrow)
# [1] 15633 15633 15633 15633 15633

save(mult_disc, mult_rep, fmult_disc, fmult_rep,
     file = "~/sexdata_disc_rep_ic_cfa.RData")

### XWAS_men----
load("~/sexdata_disc_rep_ic_cfa.RData")

# create vector of exposure names
exposures <- as.vector(colnames(mult_disc[[1]]))

# make list of variables in dataset to exclude from analysis as exposures (including covariates in model)
exclude <- c(
  Cs(
    eid, # participant ID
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

# female variables
female_vars <- which(summary$Category == "Female reproductive factors")

# remove female variables
summary <- summary[-female_vars, ]

# make final vector of exposures ordered by category
exposures <- as.vector(summary$exposures) 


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
mult_disc <- lapply(mult_disc, split_birth_year)
mult_rep <- lapply(mult_rep, split_birth_year)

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
mult_disc <- lapply(mult_disc, set_contrasts)
mult_rep <- lapply(mult_rep, set_contrasts)

# set parameters
outcome <- "ic_cfa"
covariates <- setdiff(colnames(covariate_imputed), c("n_eid", "cov_townsend_deprivation_index", 
                                                     "cov_smoking_status", "cov_alcohol_intake_frequency",
                                                     "cov_physical_activity", "cov_sex"))
cores <- 64

# run XWAS
XWAS_model_men <- XWAS(
  disc_data = mult_disc,
  rep_data = mult_rep,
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
XWAS_total <- XWAS_model_men$summary

# remove ".L" from exposure names for ordinal variables
XWAS_total$Exposure <- gsub(".L", "", XWAS_total$Exposure, fixed = TRUE)

# save
save(
  XWAS_total,
  file = "~/XWAS_ic_cfa_lm_man_new.RData")


### XWAS_women----
# create vector of exposure names
exposures <- as.vector(colnames(fmult_disc[[1]]))

# make list of variables in dataset to exclude from analysis as exposures (including covariates in model)
exclude <- c(
  Cs(
    eid, # participant ID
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
    
    menopause_age, # only subset of dataset - nested
    birth_age, # only subset of dataset - nested
    first_birth_age, # only subset of dataset - nested
    last_birth_age, # only subset of dataset - nested
    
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

# male variables
male_vars <- which(summary$Category == "Male reproductive factors")

# remove male variables
summary <- summary[-male_vars, ]

# make final vector of exposures ordered by category
exposures <- as.vector(summary$exposures) 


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
fmult_disc <- lapply(fmult_disc, split_birth_year)
fmult_rep <- lapply(fmult_rep, split_birth_year)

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
fmult_disc <- lapply(fmult_disc, set_contrasts)
fmult_rep <- lapply(fmult_rep, set_contrasts)

# set parameters
outcome <-  "ic_cfa"
covariates <- setdiff(colnames(covariate_imputed), c("n_eid", "cov_townsend_deprivation_index", 
                                                     "cov_smoking_status", "cov_alcohol_intake_frequency",
                                                     "cov_physical_activity", "cov_sex"))
cores <- 64

# run XWAS
XWAS_model_women <- XWAS(
  disc_data = fmult_disc,
  rep_data = fmult_rep,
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
XWAS_total <- XWAS_model_women$summary

# remove ".L" from exposure names for ordinal variables
XWAS_total$Exposure <- gsub(".L", "", XWAS_total$Exposure, fixed = TRUE)

# save
save(
  XWAS_total,
  file = "~/XWAS_ic_cfa_lm_women_new.RData")


save(all_data, all_data_man, all_data_old, all_data_white, all_data_women, all_data_young, 
     file = "~/all_data_for_sensitive_ic_cfa.RData")


## 
