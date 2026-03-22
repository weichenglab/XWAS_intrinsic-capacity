library(Hmisc)
library(dplyr)
library(mice)
library(survival)
library(missRanger)
library(plotly)
library(readr)

# load recoded dataset
load("~/exposome_baseline_processed_20250704.RData")
load("~/exposome.RData")

# load OA data
OA <- data.table::fread("~/UKB_Osteoarthritis_V1_XJ.csv")

# load covariates data
# cox <- data.table::fread("~/ukb_covariates_xc.csv")

# merge full dataset with OA outcome data
OA <- OA[,c(1,11)]
dat <- merge(dat, OA, by = "n_eid", all = TRUE)


### subset dataset to those who weren't adopted 
# row count before
rows1 <- nrow(dat)
# subset dataset to only those that weren't adopted
dat <- dat[which(dat$adopted == "0"), ]
# row count after
rows2 <- nrow(dat)
# check sample sizes before/after removing adopted participants 
paste("n removed excluding adopted:", (rows1 - rows2))


### subset dataset to those with OA data 
# row count before
rows1 <- nrow(dat)
# subset dataset to only those with valid ICD data
dat <- dat[which(!is.na(dat$OA)), ]
# row count after
rows2 <- nrow(dat)
# check sample sizes before/after ICD data exclusion
paste("n removed excluding those without OA data:", (rows1 - rows2))

### subset dataset to those 40 years or older at baseline 
# row count before
rows1 <- nrow(dat)
# subset dataset to only those >= 40 at baseline
dat <- dat[which(dat$recruitment_age >= 40), ]
# row count after
rows2 <- nrow(dat)
# check sample sizes before/after age exclusion 
paste("n removed excluding those <= 40:", (rows1 - rows2))


# recode_nested----
### recoding pack years (it's a nested variable) so that those who answered never to smoking status have a 0 instead of NA
dat$pack_years <- 
  ifelse(!is.na(dat$pack_years), 
         dat$pack_years, 
         ifelse(dat$ever_smoked == "0", 
                0,
                NA
         )
  )

dat$pack_years_prop <- 
  ifelse(!is.na(dat$pack_years_prop), 
         dat$pack_years_prop,
         ifelse(dat$ever_smoked == "0",
                0,
                NA
         )
  )

### recode home population density to urban/rural
# home population density
# recode to urban / rural
dat$population_density <-
  ifelse(
    dat$population_density == "9",
    "Postcode not linkable",
    ifelse(
      dat$population_density %in% c("1","5","11","12"),
      "Urban",
      "Rural"
    )
  )

# make factor 
dat$population_density <- 
  factor(dat$population_density,
         ordered = FALSE,
         levels = c("Urban", "Rural", "Postcode not linkable"))

# relevel
dat$population_density <- 
  relevel(dat$population_density, ref = "Urban")


### recode some nested female reproduction variables 
### I want to keep for later analyses and don't want excluded in the next step
dat$menopause_age <- 
  ifelse(!is.na(dat$menopause_age),
         dat$menopause_age, 
         ifelse(dat$sex == "1",
                777,
                ifelse(dat$menopause == "No", 
                       # code nested missing as 777
                       777, 
                       # response to menopause is 1, but menopause age is truly missing
                       NA)))
dat$menopause_age <- as.numeric(dat$menopause_age)

dat$birth_age <- 
  ifelse(!is.na(dat$birth_age),
         dat$birth_age,
         ifelse(dat$sex == "1",
                777,
                ifelse(dat$number_births != 1,
                       777,
                       NA)))
dat$birth_age <- as.numeric(dat$birth_age)

dat$first_birth_age <- 
  ifelse(!is.na(dat$first_birth_age), 
         dat$first_birth_age,
         ifelse(dat$sex == "1",
                777,
                ifelse(dat$number_births <= 1, 
                       777,
                       NA)))
dat$first_birth_age <- as.numeric(dat$first_birth_age)

dat$last_birth_age <- 
  ifelse(!is.na(dat$last_birth_age),
         dat$last_birth_age,
         ifelse(dat$sex == "1",
                777,
                ifelse(dat$number_births <= 1,
                       777,
                       NA)))
dat$last_birth_age <- as.numeric(dat$last_birth_age)


# recode----
#re-code "can't walk" as 0 mins
dat$walked_over_10mins_days[which(dat$walked_over_10mins_days == "-2")] <- 0 


# ethnicity
dat$ethnicity_old <- dat$ethnicity
dat$ethnicity <- NA

dat$ethnicity <-
  ifelse(
    dat$ethnicity_old == "4" |
      dat$ethnicity_old == "4001" |
      dat$ethnicity_old == "4002" |
      dat$ethnicity_old == "4003",
    "Black",
    ifelse(
      dat$ethnicity_old == "1" |
        dat$ethnicity_old == "1001" |
        dat$ethnicity_old == "1002" |
        dat$ethnicity_old == "1003",
      "White",
      ifelse(
        dat$ethnicity_old == "2" |
          dat$ethnicity_old == "2001" |
          dat$ethnicity_old == "2002" |
          dat$ethnicity_old == "2003" |
          dat$ethnicity_old == "2004",
        "Mixed",
        ifelse(
          dat$ethnicity_old == "3" |
            dat$ethnicity_old == "5" |
            dat$ethnicity_old == "3001" |
            dat$ethnicity_old == "3002" |
            dat$ethnicity_old == "3003" |
            dat$ethnicity_old == "3004",
          "Asian",
          ifelse(dat$ethnicity_old == "6",
                 "Other",
                 NA)
        )
      )
    )
  )

dat$ethnicity <- factor(dat$ethnicity, ordered = FALSE)
dat$ethnicity <- relevel(dat$ethnicity, ref = "White")

# remove old ethnicity variable
dat <- subset(dat, select = -c(ethnicity_old))


# missing_percent----
# identify variables with more than 80% missing
dat_missing <- sapply(dat, function(x){(length(x[which(is.na(x))])/length(x)) < 0.8})

# list of nested vars for OPA summary
OPA_vars <-
  c(
    Cs(
      pleasure_walks_duration,
      pleasure_walks_freq_4wks,
      strenuous_sports_duration,
      strenuous_sports_freq_4wks,
      other_exercise_duration,
      other_exercise_freq_4wks,
      heavy_DIY_duration,
      heavy_DIY_freq_4wks,
      light_DIY_duration,
      light_DIY_freq_4wks,
      employment_standing,
      employment_heavy_manual,
      employment_hours
    )
  )

# retain OPA variables
dat_missing[names(dat_missing) %in% OPA_vars] <- TRUE

# remove variable columns with >= 80% missing
dat_nomiss <- dat[dat_missing]


# nested, results='hide'----
### remove all nested variables 
# list of all nested variables
nested <- c(
  Cs(
    glasses_age,
    MI_diagnosis_age,
    angina_diagnosis_age,
    stroke_diagnosis_age,
    bp_diagnosis_age,
    DVT_diagnosis_age,
    pulm_embolism_diagnosis_age,
    emphysema_diagnosis_age,
    asthma_diagnosis_age,
    rhinitis_diagnosis_age,
    gest_diabetes_only,
    diabetes_diagnosis_age,
    diabetes_insulin_1yr,
    myopia_eye,
    hypertropia_eye,
    presbyopia_eye,
    astigmatism_eye,
    strabismus_eye,
    amblyopia_eye,
    other_eye,
    other_serious_eye,
    diabetes_eye,
    glaucoma_eye,
    injury_eye,
    cataract_eye,
    macular_degeneration_eye,
    diabetes_eye_age,
    glaucoma_age,
    injury_eye_age,
    cataract_age,
    macular_degeneration_age,
    other_serious_eye_age,
    bowel_cancer_screening_recent,
    PSA_test_time_since,
    light_smoking,
    smoking_start_age_former,
    tobacco_type_previous,
    number_cigarettes_previous,
    smoking_stop_age,
    ever_stop_smoking_6months,
    number_quit_attempts,
    light_smoking,
    smoking_start_age_current,
    tobacco_type,
    previous_smoker,
    number_cigarettes,
    cigarettes_stop_age,
    previous_number_cigarettes,
    waking_smoke_time,
    difficulty_not_smoking_1day,
    stop_smoking_attempt,
    stop_smoking_desire,
    smoking_10yrs,
    smoking_start_age_former,
    tobacco_type_previous,
    number_cigarettes_previous,
    smoking_stop_age,
    ever_stop_smoking_6months,
    number_quit_attempts,
    alcohol_former,
    red_wine_monthly,
    white_wine_monthly,
    beer_monthly,
    spirits_monthly,
    fortified_wine_monthly,
    other_alcohol_monthly,
    red_wine_weekly,
    white_wine_weekly,
    beer_weekly,
    spirits_weekly,
    fortified_wine_weekly,
    other_alcohol_weekly,
    alcohol_with_meals,
    alcohol_10yrs,
    reason_reducing_alcohol,
    reason_stopped_alcohol,
    glasses_myopia,
    glasses_presbyopia,	
    glasses_hypermetropia,	
    glasses_amblyopia,	
    glasses_astigmatism,	
    glasses_strabismus,	
    glasses_other,
    glaucoma,
    headaches_3months,
    facial_pain_3months,
    neck_pain_3months,
    stomach_pain_3months,
    hip_pain_3months,
    knee_pain_3months,
    general_pain_3months,
    chest_pain_walking_normal,
    chest_pain_ceases_still,
    chest_pain_walking_uphill,
    father_age,
    father_age_death,
    mother_age,
    mother_age_death,
    moderate_activity_duration,
    vigorous_activity_duration,
    walks_duration,
    stair_climbing_freq_4wks,
    menstruating_today,
    oral_contraceptive_age_first,
    oral_contraceptive_age_last,
    HRT_age_first,
    HRT_age_last,
    hysterectomy_age,
    bilateral_oophorectomy_age,
    mammogram_years_since,
    cervical_smear_years_since,
    first_child_birth_weight,
    number_stillbirths,
    number_miscarriages,
    number_pregnancy_terminations,
    period_time_since,
    resume_smoking_likelihood,
    stopped_smoking_health,
    stopped_smoking_illness,
    stopped_smoking_financial,
    stopped_smoking_doctor,
    reduced_smoking_health,
    reduced_smoking_illness,
    reduced_smoking_financial,
    reduced_smoking_doctor,
    education_age_complete,
    country_birth_non_UK,
    past_tobacco,
    spread_type_details,
    tobacco_exposure_outside,
    tobacco_exposure_home,
    hshld_smokers,
    employment_distance, # nested
    employment_years, # nested
    employment_travel_freq, # nested
    car_commute, # nested
    walk_commute, # nested
    public_transport_commute, # nested
    cycle_commute, # nested
    shift_work, # nested
    night_shift_work, # nested
    noisy_workplace, # nested
    car_transport_4wks, # nested
    walk_transport_4wks, # nested
    public_transport_4wks, # nested
    cycle_transport_4wks # nested
    
    # employment_hours, # nested
    # employment_standing, # nested
    # employment_heavy_manual, # nested
    
    # pleasure_walks_duration,
    # other_exercise_duration,
    # strenuous_sports_duration,
    # heavy_DIY_duration,
    # light_DIY_duration,
    # 
    # pleasure_walks_freq_4wks,
    # other_exercise_freq_4wks,
    # strenuous_sports_freq_4wks,
    # heavy_DIY_freq_4wks,
    # light_DIY_freq_4wks,
    
  )
)

other_remove <- c(
  Cs(
    # vars that are country-specific
    IMD_services_Scotland,
    IMD_services_Wales,
    IMD_community_safety_Wales,
    IMD_crime_England,
    IMD_crime_Scotland,
    IMD_education_England,
    IMD_education_Scotland,
    IMD_education_Wales,
    IMD_employment_England,
    IMD_employment_Scotland,
    IMD_employment_Wales,
    IMD_health_England,
    IMD_health_Scotland,
    IMD_health_Wales,
    IMD_housing_England,
    IMD_housing_Scotland,
    IMD_housing_Wales,
    IMD_income_England,
    IMD_income_Scotland,
    IMD_income_Wales,
    IMD_total_England,
    IMD_total_Scotland,
    IMD_total_Wales,
    IMD_living_environ_England,
    IMD_phsyical_environ_Wales,
    childhood_love,
    childhood_physical_abuse,
    childhood_hate,
    childhood_sex_abuse,
    childhood_doctor,
    birth_weight_known,
    ankle_spacing_width_left,
    ankle_spacing_width_right,
    heel_bone_mineral_density_left,
    heel_bone_mineral_density_right,
    heel_bone_mineral_density_t_score_left,
    heel_bone_mineral_density_t_score_right,
    heel_broadband_attenuation_left,
    heel_broadband_attenuation_right,
    heel_QUI_left,
    heel_QUI_right,
    heel_sound_speed_left,
    heel_sound_speed_right,
    heel_bone_mineral_density_t_score,
    heel_QUI,
    heel_broadband_attenuation,
    heel_sound_speed,
    ankle_spacing_width,
    bone_density_measure_foot,
    fractured_heel_left,
    fractured_heel_right,
    other_diagnosis,
    other_eye_problems, # not interpretable
    other_meds, # not interpretable
    other_group_activity, # not interpretable
    other_serious_eye_condition, # not interpretable
    hshld_other_related, # not interpretable
    hshld_other_unrelated # not interpretable
  )
)

# remove all columns with nested variables
dat_nonest <- dat_nomiss[, which(colnames(dat_nomiss) %nin% nested)]

# remove all columns with other variables to exclude
dat_nonest <- dat_nonest[, which(colnames(dat_nonest) %nin% other_remove)] 


# ordinal_vars----
### re-classing ordinal categorical variables as ordinal
# get position of all factor variables
factors <- sapply(dat_nonest, is.factor)
# subset dataset to just factors
data <- dat_nonest[factors]
# make list of levels for each factor
factor_list <- sapply(data, nlevels)
# get position of all factors with >2 responses
non_binary <- factor_list > 2
# subset data to non-binary factors
data_cat <- data[non_binary]
# get names of non-binary factors to check if ordinal 
colnames(data_cat)
# function to order ordinal factors
make_ordered <- function(x) {
  
  #x$number_operations <- as.numeric(x$number_operations)
  
  x$family_visit_freq <-
    factor(x$family_visit_freq,
           ordered = TRUE,
           levels = c("7","6","5","4","3","2","1"))
  
  x$beef <-
    factor(x$beef,
           ordered = TRUE,
           levels = c("0","1","2","3","4","5"))
  
  x$lamb <-
    factor(x$lamb,
           ordered = TRUE,
           levels = c("0","1","2","3","4","5"))
  
  x$pork <-
    factor(x$pork,
           ordered = TRUE,
           levels = c("0","1","2","3","4","5"))
  
  x$overall_health <-
    factor(x$overall_health,
           ordered = TRUE,
           levels = c("4","3","2","1"))
  
  x$confide_freq <-
    factor(x$confide_freq,
           ordered = TRUE,
           levels = c("0","1","2","3","4","5"))
  
  x$hshld_income <-
    factor(x$hshld_income,
           ordered = TRUE,
           levels = c("1","2","3","4","5"))
  
  x$private_healthcare <-
    factor(x$private_healthcare,
           ordered = TRUE,
           levels = c("4","3","2","1"))
  
  x$depressed_mood_freq <-
    factor(x$depressed_mood_freq,
           ordered = TRUE,
           levels = c("1","2","3","4"))
  
  x$unenthusiasm_freq <-
    factor(x$unenthusiasm_freq,
           ordered = TRUE,
           levels = c("1","2","3","4"))
  
  x$tenseness_freq <-
    factor(x$tenseness_freq,
           ordered = TRUE,
           levels = c("1","2","3","4"))
  
  x$tiredness_freq <-
    factor(x$tiredness_freq,
           ordered = TRUE,
           levels = c("1","2","3","4"))
  
  x$mobile_phone_weekly_usage <-
    factor(x$mobile_phone_weekly_usage,
           ordered = TRUE,
           levels = c("0","1","2","3","4","5"))
  
  x$speakerphone <-
    factor(x$speakerphone,
           ordered = TRUE,
           levels = c("0","1","2","3","4"))
  
  x$computer_games <-
    factor(x$computer_games,
           ordered = TRUE,
           levels = c("0","1","2"))
  
  x$easy_wake <-
    factor(x$easy_wake,
           ordered = TRUE,
           levels = c("1","2","3","4"))
  
  x$nap <-
    factor(x$nap,
           ordered = TRUE,
           levels = c("1","2","3"))
  
  x$sleep_difficulty <-
    factor(x$sleep_difficulty,
           ordered = TRUE,
           levels = c("1","2","3"))
  
  x$tobacco <-
    factor(x$tobacco,
           ordered = TRUE,
           levels = c("0","2","1"))
  
  x$oily_fish <-
    factor(x$oily_fish,
           ordered = TRUE,
           levels = c("0","1","2","3","4","5"))
  
  x$non_oily_fish <-
    factor(x$non_oily_fish,
           ordered = TRUE,
           levels = c("0","1","2","3","4","5"))
  
  x$processed_meat <-
    factor(x$processed_meat,
           ordered = TRUE,
           levels = c("0","1","2","3","4","5"))
  
  x$poultry <-
    factor(x$poultry,
           ordered = TRUE,
           levels = c("0","1","2","3","4","5"))
  
  x$cheese <-
    factor(x$cheese,
           ordered = TRUE,
           levels = c("0","1","2","3","4","5"))
  
  x$salt <-
    factor(x$salt,
           ordered = TRUE,
           levels = c("1","2","3","4"))
  
  x$diet_variation <-
    factor(x$diet_variation,
           ordered = TRUE,
           levels = c("1","2","3"))
  
  x$skin_tan_ease <-
    factor(x$skin_tan_ease,
           ordered = TRUE,
           levels = c("4","3","2","1"))
  
  x$sun_protection_use <-
    factor(x$sun_protection_use,
           ordered = TRUE,
           levels = c("5","1","2","3","4"))
  
  x$IPAQ_activity_group <-
    factor(x$IPAQ_activity_group,
           ordered = TRUE,
           levels = c("0","1","2"))
  
  x$happiness <-
    factor(x$happiness,
           ordered = TRUE,
           levels = c("6","5","4","3","2","1"))
  
  x$job_satisfaction <-
    factor(x$job_satisfaction,
           ordered = TRUE,
           levels = c("7","6","5","4","3","2","1"))
  
  x$family_satisfaction <-
    factor(x$family_satisfaction,
           ordered = TRUE,
           levels = c("6","5","4","3","2","1"))
  
  x$friends_satisfaction <-
    factor(x$friends_satisfaction,
           ordered = TRUE,
           levels = c("6","5","4","3","2","1"))
  
  x$financial_satisfaction <-
    factor(x$financial_satisfaction,
           ordered = TRUE,
           levels = c("6","5","4","3","2","1"))
  
  return(x)
}


# apply to male and female datasets
dat_nonest <- make_ordered(dat_nonest)


# final_exclusions, results='hide'----
rows1 <- nrow(dat_nonest)

# remove participant rows who still have >80% missing after excluding nested vars
dat_final <- dat_nonest[which(rowMeans(is.na(dat_nonest)) < 0.8), ]

rows2 <- nrow(dat_final)

# check sample sizes after removing vars 
paste("n removed excluding missing >80% of vars:", rows1 - rows2)

# check final sample sizes
paste("final men analytic sample:", nrow(dat_final[which(dat_final$sex == "1"), ]))
paste("final women analytic sample:", nrow(dat_final[which(dat_final$sex == "0"), ]))
paste("final total analytic sample:", nrow(dat_final))


# save after also excluding all nested variables except select female reproduction vars
dat_final <- subset(dat_final, select = -c(adopted))


# save_data_dictionary-----
# get variables in datasets used for imputation
total_cols <- colnames(dat_final)
# remove eid
total_cols <- total_cols[which(total_cols != "n_eid")]
# load data dictionary
dict <- read.csv("~/Argentieri UKB dataset data dictionary.csv")
# rename to match
dict$Variable[which(dict$Description == "Lipoprotein A")] <- "lipoprotein_A"
# subset data dictionary to just variables used in imputation
dict <- dict[which(dict$Variable %in% total_cols), ]
# save 
write.csv(dict, "~/imputation_data_dictionary_20250704.csv",row.names = F)

## rates of missing in datasets
missings <- sapply(dat_final, function(x) length(x[which(is.na(x))]))
missings <- sapply(missings, function(x) x/nrow(dat_final))
range(missings)
mean(missings)


# England_split----
### subset datasets to england vs. scotland/wales participants
# vector of recruitment centres from scotland & wales
scot_wales <- c(
  # edinburgh
  "11005", 
  # glasgow
  "11004", 
  # cardiff
  "11003", 
  # wrexham
  "11023", 
  # swansea
  "11022" 
) 

scot_wales <- as.vector(scot_wales)

### subset to just scotland/wales participants
dat_scotwales <- dat_final[which(dat_final$recruitment_centre %in% scot_wales), ]

# check number of responses per center
sort(table(dat_scotwales$recruitment_centre), decreasing = TRUE)

# remove empty recruitment centre response levels and set reference
dat_scotwales$recruitment_centre <- 
  factor(dat_scotwales$recruitment_centre, 
         levels = c(scot_wales),
         ordered = FALSE)

dat_scotwales$recruitment_centre <- 
  relevel(dat_scotwales$recruitment_centre, 
          ref = "11004")

### subset to just england participants
dat_final <- dat_final[which(dat_final$recruitment_centre %nin% scot_wales), ]

# check number of responses per center
sort(table(dat_final$recruitment_centre), decreasing = TRUE)

# remove empty recruitment centre response levels
levels <- levels(dat_final$recruitment_centre)
england <- levels[which(levels %nin% scot_wales)]

dat_final$recruitment_centre <- 
  factor(dat_final$recruitment_centre, 
         levels = c(england),
         ordered = FALSE)

dat_final$recruitment_centre <- 
  relevel(dat_final$recruitment_centre, 
          ref = "11010")

# check sample sizes after removing participants 
paste("England n:", (nrow(dat_final)))

# check sample sizes after removing participants 
paste("Scotwales n:", (nrow(dat_scotwales)))



### create random sample of discovery and validation 
### random sampling occurs within each level of the event indicator
### should preserve the overall outcome distribution of the data
### https://www.r-bloggers.com/2016/08/data-splitting/
library(caret)
set.seed(2345) # set the seed to make partition reproducible
train.rows <- createDataPartition(y = dat_final$OA, 
                                  p = 0.50, # 50% random subsample
                                  list = FALSE) # do not return data as list
# subset the data
dat_disc <- dat_final[train.rows, ]
dat_rep <- dat_final[-train.rows, ]
# check that proportion of cases is maintained
prop.table(table(dat_disc$OA))
prop.table(table(dat_rep$OA))
prop.table(table(dat_final$OA))
prop.table(table(dat_scotwales$OA))
# check sample sizes after removing participants 
paste("discovery set n:", (nrow(dat_disc)))
# check sample sizes after removing participants 
paste("replication set n:", (nrow(dat_rep)))


save(dat_final,
     dat_disc,
     dat_rep,
     dat_scotwales,
     file = "~/dat_before_imputation_20250704.RData")


# more instructions here: https://cran.r-project.org/web/packages/missRanger/vignettes/vignette_missRanger.html
load("~/dat_before_imputation_20250704.RData")
library(missRanger)
library(Hmisc)
library(mice)

exclude_vars <- c(
  Cs(
    n_eid,
    menopause_age,
    birth_age,
    first_birth_age,
    last_birth_age,
    balding,
    age_facial_hair,
    age_voice,
    number_children,
    mammogram,
    cervical_smear,
    menopause,
    stillbirth,
    oral_contraceptive,
    HRT,
    hysterectomy,
    bilateral_oophorectomy,
    menarche_age,
    number_births,
    pleasure_walks_duration,
    other_exercise_duration,
    strenuous_sports_duration,
    heavy_DIY_duration,
    light_DIY_duration,
    pleasure_walks_freq_4wks,
    other_exercise_freq_4wks,
    strenuous_sports_freq_4wks,
    heavy_DIY_freq_4wks,
    light_DIY_freq_4wks
  )
)

exclude_vars <- paste0(exclude_vars, collapse = " - ")
formula <- as.formula(paste0(". ~ . - ", exclude_vars))
# create case weights to weight down the contribution of rows with many missings during the imputation
non_miss <- rowSums(!is.na(dat_disc))

# multiple imputation in men
disc <- lapply(3456:3460, function(x)
  missRanger(
    dat_disc,
    formula = formula,
    maxiter = 10,
    pmm.k = 3,
    verbose = 1,
    seed = x,
    num.trees = 200,
    returnOOB = TRUE,
    case.weights = non_miss
  )
)
save(disc, file = "~/dat_imputation_disc_20250704.RData")


### rep
# create case weights to weight down the contribution of rows with many missings during the imputation
non_miss <- rowSums(!is.na(dat_rep))
rep <- lapply(3456:3460, function(x)
  missRanger(
    dat_rep,
    formula = formula,
    maxiter = 10,
    pmm.k = 3,
    verbose = 1,
    seed = x,
    num.trees = 200,
    returnOOB = TRUE,
    case.weights = non_miss
  )
)
save(rep, file = "~/dat_imputation_rep_20250704.RData")


# create case weights to weight down the contribution of rows with many missings during the imputation
non_miss <- rowSums(!is.na(dat_scotwales))
scotwales <- lapply(3456:3460, function(x)
  missRanger(
    dat_scotwales,
    formula = formula,
    maxiter = 10,
    pmm.k = 3,
    verbose = 1,
    seed = x,
    num.trees = 200,
    returnOOB = TRUE,
    case.weights = non_miss
  )
)
save(scotwales, file = "~/dat_imputation_scotwales_20250704.RData")


### Checking OOB error rates from multiple imputation
load("~/dat_imputation_disc.RData")
load("~/dat_imputation_rep.RData")
load("~/dat_imputation_scotwales.RData")

library(tidyverse)
library(Hmisc)
library(dplyr)
### disc
## Retrieve OOB error rates to compare
error_200t <- lapply(disc, function(x) as.data.frame(attr(x, "oob")))
for(j in seq_along(error_200t)) { 
  colnames(error_200t[[j]]) <- c(paste("Imputation", j))
  error_200t[[j]]$Exposure <- rownames(error_200t[[j]])
}
error_200t <-
  error_200t %>% 
  reduce(left_join, by = "Exposure")
cols <- c("Exposure",
          "Imputation 1",
          "Imputation 2",
          "Imputation 3",
          "Imputation 4",
          "Imputation 5")
error_200t <- error_200t[cols]
avg_oob_err_200t <- c(
  mean(error_200t[ ,2]),
  mean(error_200t[ ,3]),
  mean(error_200t[ ,4]),
  mean(error_200t[ ,5]),
  mean(error_200t[ ,6])
)
range_oob_err_200t <- c(
  range(error_200t[ ,2]),
  range(error_200t[ ,3]),
  range(error_200t[ ,4]),
  range(error_200t[ ,5]),
  range(error_200t[ ,6])
)
total_avg_error <- mean(avg_oob_err_200t)
total_avg_range_high <- mean(range_oob_err_200t[c(2,4,6,8,10)])

### rep
## Retrieve OOB error rates to compare
error_200t <- lapply(rep, function(x) as.data.frame(attr(x, "oob")))
for(j in seq_along(error_200t)) { 
  colnames(error_200t[[j]]) <- c(paste("Imputation", j))
  error_200t[[j]]$Exposure <- rownames(error_200t[[j]])
}
error_200t <-
  error_200t %>% 
  reduce(left_join, by = "Exposure")
cols <- c("Exposure",
          "Imputation 1",
          "Imputation 2",
          "Imputation 3",
          "Imputation 4",
          "Imputation 5")
error_200t <- error_200t[cols]
favg_oob_err_200t <- c(
  mean(error_200t[ ,2]),
  mean(error_200t[ ,3]),
  mean(error_200t[ ,4]),
  mean(error_200t[ ,5]),
  mean(error_200t[ ,6])
)
frange_oob_err_200t <- c(
  range(error_200t[ ,2]),
  range(error_200t[ ,3]),
  range(error_200t[ ,4]),
  range(error_200t[ ,5]),
  range(error_200t[ ,6])
)
ftotal_avg_error <- mean(favg_oob_err_200t)
ftotal_avg_range_high <- mean(frange_oob_err_200t[c(2,4,6,8,10)])

### Scotwales
## Retrieve OOB error rates to compare
error_200t <- lapply(scotwales, function(x) as.data.frame(attr(x, "oob")))
for(j in seq_along(error_200t)) { 
  colnames(error_200t[[j]]) <- c(paste("Imputation", j))
  error_200t[[j]]$Exposure <- rownames(error_200t[[j]])
}
error_200t <-
  error_200t %>% 
  reduce(left_join, by = "Exposure")
cols <- c("Exposure",
          "Imputation 1",
          "Imputation 2",
          "Imputation 3",
          "Imputation 4",
          "Imputation 5")
error_200t <- error_200t[cols]
favg_oob_err_200t <- c(
  mean(error_200t[ ,2]),
  mean(error_200t[ ,3]),
  mean(error_200t[ ,4]),
  mean(error_200t[ ,5]),
  mean(error_200t[ ,6])
)
frange_oob_err_200t <- c(
  range(error_200t[ ,2]),
  range(error_200t[ ,3]),
  range(error_200t[ ,4]),
  range(error_200t[ ,5]),
  range(error_200t[ ,6])
)
sctotal_avg_error <- mean(favg_oob_err_200t)
sctotal_avg_range_high <- mean(frange_oob_err_200t[c(2,4,6,8,10)])

# disc
total_avg_error # avg OBB error in disc: 
total_avg_range_high # avg OBB error range in disc: 
# rep
ftotal_avg_error # avg OBB error in rep: 
ftotal_avg_range_high # avg OBB error range in rep: 
# scotwales
sctotal_avg_error # avg OBB error in rep: 
sctotal_avg_range_high # avg OBB error range in rep: 


# derived_vars----
make_derived <- function(x) {  
  
  # create empty columns for new derived variables
  x$sleep_hours_categorical <- NA
  x$education_years <- NA
  x$hand_grip_strength_left_normalized <- NA
  x$hand_grip_strength_right_normalized <- NA
  x$FEV1_standardized <- NA
  x$FVC_standardized <- NA
  
  # sleep hours categorical
  x$sleep_hours_categorical <- 
    ifelse(
      x$sleep_hours < 7, 
      '<7 hours', 
      ifelse(
        x$sleep_hours >= 7 & 
          x$sleep_hours < 9, 
        '7-9 hours',
        ifelse(
          x$sleep_hours >= 9, 
          '>9 hours',
          NA
        )
      )
    )
  
  x$sleep_hours_categorical <- 
    factor(x$sleep_hours_categorical, 
           levels = c('<7 hours',
                      '7-9 hours',
                      '>9 hours'),
           ordered = FALSE)
  
  x$sleep_hours_categorical <- 
    relevel(x$sleep_hours_categorical, 
            ref = '7-9 hours')
  
  # education years
  x$education_years <-
    ifelse(
      x$education_college == 'Yes',
      '20 years',
      ifelse(
        x$education_NVQ == 'Yes',
        '19 years',
        ifelse(
          x$education_other_professional == 'Yes',
          '15 years',
          ifelse(
            x$education_A_levels == 'Yes',
            '13 years',
            ifelse(
              x$education_O_levels == 'Yes' |
                x$education_CSEs == 'Yes',
              '10 years',
              ifelse(
                x$education_none == 'Yes',
                '7 years',
                '7 years'
              )
            )
          )
        )
      )
    )
  
  x$education_years <- 
    factor(x$education_years, 
           levels = c('7 years',
                      '10 years',
                      '13 years',
                      '15 years',
                      '19 years',
                      '20 years'),
           ordered = TRUE)
  
  # hand grip strength normalized by body weight
  x$hand_grip_strength_left_normalized <- 
    (x$hand_grip_strength_left / x$weight)
  
  x$hand_grip_strength_right_normalized <- 
    (x$hand_grip_strength_right / x$weight)
  
  x$hand_grip_strength_left_normalized <- 
    as.numeric(x$hand_grip_strength_left_normalized)
  
  x$hand_grip_strength_right_normalized <- 
    as.numeric(x$hand_grip_strength_right_normalized)
  
  # lung function standardized by height
  x$FEV1_standardized <- 
    # divide by 100 to get m instead of cm
    (x$FEV1_best / (x$standing_height / 100)^2) 
  
  x$FVC_standardized <- 
    # divide by 100 to get m instead of cm
    (x$FVC_best / (x$standing_height / 100)^2) 
  
  x$FEV1_standardized <- as.numeric(x$FEV1_standardized)
  x$FVC_standardized <- as.numeric(x$FVC_standardized)
  
  # home population density
  # recode postcode not linkable as NA
  x$population_density[which(x$population_density == "Postcode not linkable")] <- NA
  
  # make factor 
  x$population_density <- 
    factor(x$population_density,
           ordered = FALSE,
           levels = c("Urban", "Rural"))
  
  # relevel
  x$population_density <- 
    relevel(x$population_density, ref = "Urban")
  
  # average two blood pressure/pulse readings  
  x$diastolic_bp <- rowMeans(x[,c('diastolic_bp1', 'diastolic_bp2')])
  x$systolic_bp <- rowMeans(x[,c('systolic_bp1', 'systolic_bp2')])
  x$pulse_rate <- rowMeans(x[,c('pulse_rate1', 'pulse_rate2')])
  
  return(x)
  
}

# run in datasets
disc <- lapply(disc, make_derived)
rep <- lapply(rep, make_derived)
scotwales <- lapply(scotwales, make_derived)


household_recode <- function(x) {
  # set hshld_number to NA if accommodation type is NA (care home) or sheltered accommodation 
  # (it was not asked to these participants)
  x$hshld_number[which(is.na(x$accommodation_type))] <- 0
  #x$hshld_number[which(x$accommodation_type == "Sheltered accommodation")] <- 0
  
  # set household variables to "No" if only 1 person (self) in the house
  # set household variables to "No" if accommodation type is NA (care home) or sheltered accommodation 
  # (it was not asked to these participants)
  x$hshld_partner[which(x$hshld_number == 1)] <- "No"
  x$hshld_partner[which(is.na(x$accommodation_type))] <- "No"
  #x$hshld_partner[which(x$accommodation_type == "Sheltered accommodation")] <- "No"
  
  x$hshld_parents[which(x$hshld_number == 1)] <- "No"
  x$hshld_parents[which(is.na(x$accommodation_type))] <- "No"
  #x$hshld_parents[which(x$accommodation_type == "Sheltered accommodation")] <- "No"
  
  x$hshld_grandparent[which(x$hshld_number == 1)] <- "No"
  x$hshld_grandparent[which(is.na(x$accommodation_type))] <- "No"
  #x$hshld_grandparent[which(x$accommodation_type == "Sheltered accommodation")] <- "No"
  
  x$hshld_grandchild[which(x$hshld_number == 1)] <- "No"
  x$hshld_grandchild[which(is.na(x$accommodation_type))] <- "No"
  #x$hshld_grandchild[which(x$accommodation_type == "Sheltered accommodation")] <- "No"
  
  x$hshld_siblings[which(x$hshld_number == 1)] <- "No"
  x$hshld_siblings[which(is.na(x$accommodation_type))] <- "No"
  #x$hshld_siblings[which(x$accommodation_type == "Sheltered accommodation")] <- "No"
  return(x)
}
disc <- lapply(disc, household_recode)
rep <- lapply(rep, household_recode)
scotwales <- lapply(scotwales, household_recode)


## re-coding variables after checking exposure and mortality crosstabs
crosstab_recode <- function(x) {
  # usual_walking_pace
  x$usual_walking_pace[which(x$usual_walking_pace == "-7")] <- NA
  old_levels <- levels(x$usual_walking_pace)
  x$usual_walking_pace <- factor(x$usual_walking_pace,
                                 ordered = TRUE,
                                 levels = c("3",
                                            "2",
                                            "1"))
  
  # job_satisfaction
  x$job_satisfaction[which(x$job_satisfaction == "7")] <- NA
  old_levels <- levels(x$job_satisfaction)
  x$job_satisfaction <- 
    factor(x$job_satisfaction,
           ordered = TRUE,
           levels = old_levels[which(old_levels != "7")])
  
  # narcolepsy
  x$narcolepsy[which(x$narcolepsy == "3")] <- "Often"
  old_levels <- levels(x$narcolepsy)
  x$narcolepsy <- 
    factor(x$narcolepsy,
           ordered = TRUE,
           levels = old_levels[which(old_levels != "3")])
  
  # fast_driving
  x$fast_driving[which(x$fast_driving == "5")] <- NA
  old_levels <- levels(x$fast_driving)
  x$fast_driving <- 
    factor(x$fast_driving,
           ordered = TRUE,
           levels = old_levels[which(old_levels != "5")])
  
  # bipolar
  x$bipolar <- NA
  x$bipolar[which(x$bipolar_MDD == "0")] <- "No"
  x$bipolar[which(x$bipolar_MDD == "5")] <- "No"
  x$bipolar[which(x$bipolar_MDD == "4")] <- "No"
  x$bipolar[which(x$bipolar_MDD == "3")] <- "No"
  x$bipolar[which(x$bipolar_MDD == "1")] <- "Yes"  
  x$bipolar[which(x$bipolar_MDD == "2")] <- "Yes"
  x$bipolar <- factor(x$bipolar, ordered = FALSE)
  x$bipolar <- relevel(x$bipolar, ref = "No")
  
  # MDD
  x$MDD <- NA
  x$MDD[which(x$bipolar_MDD == "0")] <- "No depression"
  x$MDD[which(x$bipolar_MDD == "1")] <- "No depression"  
  x$MDD[which(x$bipolar_MDD == "2")] <- "No depression"
  x$MDD[which(x$bipolar_MDD == "5")] <- "Single episode"
  x$MDD[which(x$bipolar_MDD == "4")] <- "Moderate"
  x$MDD[which(x$bipolar_MDD == "3")] <- "Severe"
  x$MDD <- factor(x$MDD,
                  ordered = TRUE,
                  levels = c("No depression",
                             "Single episode", 
                             "Moderate", 
                             "Severe"))
  
  # remove old bipolar_MDD var from dataset
  x <- subset(x, select = -c(bipolar_MDD))
  
  # hair_color
  x$hair_color[which(x$hair_color == "6")] <- NA
  old_levels <- levels(x$hair_color)
  x$hair_color <- factor(x$hair_color,
                         ordered = FALSE,
                         levels = old_levels[which(old_levels != "6")])
  x$hair_color <- relevel(x$hair_color, ref = "3")
  
  # hearing_difficulty
  x$hearing_difficulty[which(x$hearing_difficulty == "99")] <- "Yes"
  old_levels <- levels(x$hearing_difficulty)
  x$hearing_difficulty <- 
    factor(x$hearing_difficulty,
           ordered = FALSE,
           levels = old_levels[which(old_levels != "99")])
  x$hearing_difficulty <- relevel(x$hearing_difficulty, ref = "No")
  
  # sun_protection_use
  x$sun_protection_use[which(x$sun_protection_use == "5")] <- NA
  old_levels <- levels(x$sun_protection_use)
  x$sun_protection_use <- 
    factor(x$sun_protection_use,
           ordered = TRUE,
           levels = old_levels[which(old_levels != "5")])
  
  # own_or_rent
  x$own_or_rent[which(x$own_or_rent == "None of the above")] <- NA
  old_levels <- levels(x$own_or_rent)
  x$own_or_rent <- factor(x$own_or_rent,
                          ordered = FALSE,
                          levels = old_levels[which(old_levels != "None of the above")])
  x$own_or_rent <- 
    relevel(x$own_or_rent,
            ref = "Own outright (by you or someone in your household)")
  
  # accommodation_type
  x$accommodation_type[which(x$accommodation_type == "None of the above")] <- NA
  x$accommodation_type[which(x$accommodation_type == "Care home")] <- NA
  x$accommodation_type[which(x$accommodation_type == "Sheltered accommodation")] <- NA
  old_levels <- levels(x$accommodation_type)
  x$accommodation_type <- 
    factor(x$accommodation_type,
           ordered = FALSE,
           levels = old_levels[which(old_levels %nin% c("None of the above",
                                                        "Care home",
                                                        "Sheltered accommodation"))])
  x$accommodation_type <- 
    relevel(x$accommodation_type, ref = "A house or bungalow")
  
  # home population density
  x$population_density[which(x$population_density == "Postcode not linkable")] <- NA
  x$population_density <- factor(x$population_density,
                                 ordered = FALSE,
                                 levels = c("Urban", "Rural"))
  x$population_density <- relevel(x$population_density, ref = "Urban")
  
  # diet_change_5yrs
  x$diet_change_5yrs[which(x$diet_change_5yrs == "1")] <- NA
  old_levels <- levels(x$diet_change_5yrs)
  x$diet_change_5yrs <- factor(x$diet_change_5yrs,
                               ordered = FALSE,
                               levels = old_levels[which(old_levels != "1")])
  x$diet_change_5yrs <- relevel(x$diet_change_5yrs, ref = "0")
  return(x)
}
# run in datasets
disc <- lapply(disc, crosstab_recode)
rep <- lapply(rep, crosstab_recode)
scotwales <- lapply(scotwales, crosstab_recode)


### Intake vars recode ------------------------------------------------------------------
intake_vars <- function(x) {
  # oily fish
  levels(x$oily_fish) <- c(levels(x$oily_fish), ">=2 times per week")
  x$oily_fish[which(x$oily_fish == "5")] <- ">=2 times per week"
  x$oily_fish[which(x$oily_fish == "4")] <- ">=2 times per week"
  x$oily_fish[which(x$oily_fish == "3")] <- ">=2 times per week"
  x$oily_fish <- recode_factor(x$oily_fish, 
                               "0" = "Never",
                               "1" = "Less than once a week",
                               "2" = "Once a week",
                               ">=2 times per week" = ">=2 times per week")
  x$oily_fish <- factor(x$oily_fish,
                        ordered = TRUE,
                        levels = c("Never",
                                   "Less than once a week",
                                   "Once a week",
                                   ">=2 times per week"))
  
  # non oily fish
  levels(x$non_oily_fish) <- c(levels(x$non_oily_fish), ">=2 times per week")
  x$non_oily_fish[which(x$non_oily_fish == "5")] <- ">=2 times per week"
  x$non_oily_fish[which(x$non_oily_fish == "4")] <- ">=2 times per week"
  x$non_oily_fish[which(x$non_oily_fish == "3")] <- ">=2 times per week"
  x$non_oily_fish <- recode_factor(x$non_oily_fish, 
                                   "0" = "Never",
                                   "1" = "Less than once a week",
                                   "2" = "Once a week",
                                   ">=2 times per week" = ">=2 times per week")
  x$non_oily_fish <- factor(x$non_oily_fish,
                            ordered = TRUE,
                            levels = c("Never",
                                       "Less than once a week",
                                       "Once a week",
                                       ">=2 times per week"))
  
  # processed meat
  levels(x$processed_meat) <- c(levels(x$processed_meat), ">=2 times per week")
  x$processed_meat[which(x$processed_meat == "5")] <- ">=2 times per week"
  x$processed_meat[which(x$processed_meat == "4")] <- ">=2 times per week"
  x$processed_meat[which(x$processed_meat == "3")] <- ">=2 times per week"
  x$processed_meat <- recode_factor(x$processed_meat, 
                                    "0" = "Never",
                                    "1" = "Less than once a week",
                                    "2" = "Once a week",
                                    ">=2 times per week" = ">=2 times per week")
  x$processed_meat <- factor(x$processed_meat,
                             ordered = TRUE,
                             levels = c("Never",
                                        "Less than once a week",
                                        "Once a week",
                                        ">=2 times per week"))
  
  # poultry
  levels(x$poultry) <- c(levels(x$poultry), ">=2 times per week")
  x$poultry[which(x$poultry == "5")] <- ">=2 times per week"
  x$poultry[which(x$poultry == "4")] <- ">=2 times per week"
  x$poultry[which(x$poultry == "3")] <- ">=2 times per week"
  x$poultry <- recode_factor(x$poultry,
                             "0" = "Never",
                             "1" = "Less than once a week",
                             "2" = "Once a week",
                             ">=2 times per week" = ">=2 times per week")
  x$poultry <- factor(x$poultry,
                      ordered = TRUE,
                      levels = c("Never",
                                 "Less than once a week",
                                 "Once a week",
                                 ">=2 times per week"))
  
  # cheese
  levels(x$cheese) <- c(levels(x$cheese), "<1 time per week", ">=5 times per week")
  x$cheese[which(x$cheese == "5")] <- ">=5 times per week"
  x$cheese[which(x$cheese == "4")] <- ">=5 times per week"
  x$cheese[which(x$cheese == "0")] <- "<1 time per week"
  x$cheese[which(x$cheese == "1")] <- "<1 time per week"
  x$cheese <- recode_factor(x$cheese,
                            "<1 time per week" = "<1 time per week",
                            "2" = "Once a week",
                            "3" = "2-4 times a week",
                            ">=5 times per week" = ">=5 times per week")
  x$cheese <- factor(x$cheese,
                     ordered = TRUE,
                     levels = c("<1 time per week",
                                "Once a week",
                                "2-4 times a week",
                                ">=5 times per week"))
  
  # coffee
  x$coffee <- ifelse(
    x$coffee == 0,
    "0 cups/day",
    ifelse(
      x$coffee > 0 & x$coffee < 2,
      "0.5-1.9 cups/day",
      ifelse(
        x$coffee >= 2 & x$coffee < 3,
        "2-2.9 cups/day",
        ifelse(
          x$coffee >= 3,
          ">=3 cups/day",
          NA
        )
      )
    )
  )
  
  # make factor
  x$coffee <- 
    factor(x$coffee,
           ordered = TRUE,
           levels = c(
             "0 cups/day",
             "0.5-1.9 cups/day",
             "2-2.9 cups/day",
             ">=3 cups/day"
           ))
  
  # tea
  x$tea <- ifelse(
    x$tea < 2,
    "<2 cups/day",
    ifelse(
      x$tea >= 2 & x$tea < 4,
      "2-3.9 cups/day",
      ifelse(
        x$tea >= 4 & x$tea < 6,
        "4-5.9 cups/day",
        ifelse(
          x$tea >= 6,
          ">=6 cups/day",
          NA
        )
      )
    )
  )
  
  # make factor
  x$tea <- 
    factor(x$tea,
           ordered = TRUE,
           levels = c(
             "<2 cups/day",
             "2-3.9 cups/day",
             "4-5.9 cups/day",
             ">=6 cups/day"
           ))
  
  return(x)
}

disc <- lapply(disc, intake_vars)
rep <- lapply(rep, intake_vars)
scotwales <- lapply(scotwales, intake_vars)

table(disc[[1]]$oily_fish, useNA = "always")
table(disc[[1]]$non_oily_fish, useNA = "always")
table(disc[[1]]$processed_meat, useNA = "always")
table(disc[[1]]$cheese, useNA = "always")
table(disc[[1]]$coffee, useNA = "always")
table(disc[[1]]$tea, useNA = "always")


### Bread and cereal ------------------------------------------------------------------
### recode bread and cereal into quartiles

# check quartiles
quantile(disc[[1]]$cereal)
quantile(disc[[1]]$bread)
quantile(disc[[1]]$water)

bread_cereal <- function(x) {
  
  # cereal
  x$cereal <- ifelse(
    x$cereal < 2,
    "<2 bowls/week",
    ifelse(
      x$cereal >= 2 & x$cereal < 5,
      "2-4.9 bowls/week",
      ifelse(
        x$cereal >= 5 & x$cereal < 7,
        "5-6.9 bowls/week",
        ifelse(
          x$cereal >= 7,
          ">=7 bowls/week",
          NA
        )
      )
    )
  )
  
  # make factor
  x$cereal <- 
    factor(x$cereal,
           ordered = TRUE,
           levels = c(
             "<2 bowls/week",
             "2-4.9 bowls/week",
             "5-6.9 bowls/week",
             ">=7 bowls/week"
           ))
  
  # bread
  x$bread <- ifelse(
    x$bread < 8,
    "<8 slices/week",
    ifelse(
      x$bread >= 8 & x$bread < 14,
      "8-13.9 slices/week",
      ifelse(
        x$bread >= 14 & x$bread < 20,
        "14-19.9 slices/week",
        ifelse(
          x$bread >= 20,
          ">=20 slices/week",
          NA
        )
      )
    )
  )
  
  # make factor
  x$bread <- 
    factor(x$bread,
           ordered = TRUE,
           levels = c(
             "<8 slices/week",
             "8-13.9 slices/week",
             "14-19.9 slices/week",
             ">=20 slices/week"
           ))
  
  # water
  x$water <- ifelse(
    x$water < 1,
    "<1 glass/day",
    ifelse(
      x$water >= 1 & x$water < 2,
      "1-1.9 glass/day",
      ifelse(
        x$water >= 2 & x$water < 3,
        "2-2.9 glass/day",
        ifelse(
          x$water >= 3,
          ">=3 glass/day",
          NA
        )
      )
    )
  )
  
  # make factor
  x$water <- 
    factor(x$water,
           ordered = TRUE,
           levels = c(
             "<1 glass/day",
             "1-1.9 glass/day",
             "2-2.9 glass/day",
             ">=3 glass/day"
           ))
  
  return(x)
}

disc <- lapply(disc, bread_cereal)
rep <- lapply(rep, bread_cereal)
scotwales <- lapply(scotwales, bread_cereal)

table(disc[[1]]$bread, useNA = "always")
table(disc[[1]]$cereal, useNA = "always")
table(disc[[1]]$water, useNA = "always")


### Dairy milk intake ------------------------------------------------------------------
### dairy milk intake

dairy_milks <-c("2","1","3")

# cut into categories
dairy_milk_recode <- function(x) {
  
  x$dairy_milk <- ifelse(
    x$milk_type == "6",
    0,
    ifelse(
      x$milk_type %in% dairy_milks,
      # divide cereal by 7 to get daily intake
      ((x$cereal / 7) * 100) + 
        (x$tea * 35) + 
        (x$coffee * 25),
      0
    )
  )
  
  
  x$dairy_milk <- ifelse(
    x$milk_type == "6" | x$dairy_milk == 0,
    "Never have milk",
    ifelse(
      x$dairy_milk < 150,
      "<150 mL",
      ifelse(
        x$dairy_milk >= 150 & x$dairy_milk < 300,
        "150-299 mL",
        ifelse(
          x$dairy_milk >= 300,
          ">= 300 mL",
          NA
        )
      )
    )
  )
  
  # make factor
  x$dairy_milk <- 
    factor(x$dairy_milk,
           ordered = TRUE,
           levels = c(
             "Never have milk",
             "<150 mL",
             "150-299 mL",
             ">= 300 mL"
           ))
  
  return(x)
}

disc <- lapply(disc, dairy_milk_recode)
rep <- lapply(rep, dairy_milk_recode)
scotwales <- lapply(scotwales, dairy_milk_recode)

# check
table(disc[[1]]$dairy_milk, useNA = "always")
with(disc[[1]], table(dairy_milk, ACM_event_indicator))
with(disc[[1]], prop.table(table(dairy_milk, ACM_event_indicator),1))


### Red meat ------------------------------------------------------------------

### red meat
levels(disc[[1]]$beef)

red_meat <- function(x) {
  
  ## convert to frequency per week
  
  # beef
  x$beef_freq <- ifelse(
    x$beef == "0",
    0,
    ifelse(
      x$beef == "1",
      0.5,
      ifelse(
        x$beef == "2" ,
        1,
        ifelse(
          x$beef == "3",
          3,
          ifelse(
            x$beef == "4",
            5.5,
            ifelse(
              x$beef == "5" ,
              7,
              NA
            )
          )
        )
      )
    )
  )
  
  # lamb
  x$lamb_freq <- ifelse(
    x$lamb == "0",
    0,
    ifelse(
      x$lamb == "1",
      0.5,
      ifelse(
        x$lamb == "2" ,
        1,
        ifelse(
          x$lamb == "3",
          3,
          ifelse(
            x$lamb == "4",
            5.5,
            ifelse(
              x$lamb == "5" ,
              7,
              NA
            )
          )
        )
      )
    )
  )
  
  # pork
  x$pork_freq <- ifelse(
    x$pork == "0",
    0,
    ifelse(
      x$pork == "1",
      0.5,
      ifelse(
        x$pork == "2" ,
        1,
        ifelse(
          x$pork == "3",
          3,
          ifelse(
            x$pork == "4",
            5.5,
            ifelse(
              x$pork == "5" ,
              7,
              NA
            )
          )
        )
      )
    )
  )
  
  
  meat_vars <-
    c(
      Cs(
        beef_freq,
        lamb_freq,
        pork_freq
      )
    )
  
  # sum red meat intake across all vars         
  x$red_meat_raw <- 
    rowSums(
      x[which(colnames(x) %in% meat_vars)]
    )
  
  # cut into categories
  x$red_meat <- ifelse(
    x$red_meat_raw < 1,
    "<1 time per week",
    ifelse(
      x$red_meat_raw >= 1 & x$red_meat_raw < 2,
      "1-1.9 times per week",
      ifelse(
        x$red_meat_raw >= 2 & x$red_meat_raw < 3,
        "2-2.9 times per week",
        ifelse(
          x$red_meat_raw >=3,
          ">=3 times per week",
          NA
        )
      )
    )
  )
  
  # make factor
  x$red_meat <- 
    factor(x$red_meat, 
           ordered = TRUE, 
           levels = c("<1 time per week", 
                      "1-1.9 times per week", 
                      "2-2.9 times per week", 
                      ">=3 times per week")) 
  
  return(x)
}

disc <- lapply(disc, red_meat)
rep <- lapply(rep, red_meat)
scotwales <- lapply(scotwales, red_meat)

# check
summary(disc[[1]]$red_meat_raw)
table(disc[[1]]$red_meat, useNA = "always")#未处理
with(disc[[1]], table(red_meat, ACM_event_indicator))
with(disc[[1]], prop.table(table(red_meat, ACM_event_indicator),1))


### Alcohol ------------------------------------------------------------------
alcohol_recode <- function(x) {
  # recode to nominal
  x$alcohol_freq <- factor(x$alcohol_freq, ordered = FALSE)
  x$alcohol_freq <- relevel(x$alcohol_freq, ref = "6")
  # remove previous drinkers from reference category
  x$alcohol_freq[which(x$alcohol_status == "1")] <- NA
  
  # recode to only current drinkers
  x$alcohol_freq_old <- x$alcohol_freq
  old_levels <- levels(x$alcohol_freq)
  x$alcohol_freq <- 
    factor(x$alcohol_freq,
           ordered = FALSE,
           levels = old_levels[old_levels %nin% c("6", "5")])
  x$alcohol_freq <- relevel(x$alcohol_freq, ref = "4")
  
  # remove previous drinkers from reference category
  x$alcohol_freq[which(x$alcohol_status %in% c("0", "1"))] <- NA
  x$alcohol_freq[which(x$alcohol_freq_old == "5")] <- NA
  
  # make new dichotomous alcohol status
  x$alcohol_status_old <- x$alcohol_status
  # remove previous drinkers from reference category
  x$alcohol_status[which(x$alcohol_status == "1")] <- NA
  x$alcohol_status <- factor(x$alcohol_status, ordered = FALSE, levels = c("0", "2"))
  x$alcohol_status <- relevel(x$alcohol_status, ref = "0")
  return(x)
}

disc <- lapply(disc, alcohol_recode)
rep <- lapply(rep, alcohol_recode)
scotwales <- lapply(scotwales, alcohol_recode)

# remove extra vars made
remove_vars <- function(x) {
  
  x <- subset(
    x, 
    select = -c(
      fresh_fruit_fiber,
      dried_fruit_fiber,
      cooked_veg_fiber,
      salad_or_raw_veg_fiber,
      # bread_fiber,
      # cereal_fiber,
      partial_fiber_score_raw,
      beef_freq,
      lamb_freq,
      pork_freq
    )
  )
  
  return(x)
}

disc <- lapply(disc, remove_vars)
rep <- lapply(rep, remove_vars)
scotwales <- lapply(scotwales, remove_vars)



# physical_activity_recode----
### make leisure time physical activity variable
LTPA_recode <- function(x) {
  
  x$pleasure_walks_duration[which(x$pleasure_walks_4wks == "No")] <- NA
  x$other_exercise_duration[which(x$other_exercise_4wks == "No")] <- NA
  x$strenuous_sports_duration[which(x$strenuous_sports_4wks == "No")] <- NA
  x$heavy_DIY_duration[which(x$heavy_DIY_4wks == "No")] <- NA
  x$light_DIY_duration[which(x$light_DIY_4wks == "No")] <- NA
  
  x$pleasure_walks_freq_4wks[which(x$pleasure_walks_4wks == "No")] <- NA
  x$other_exercise_freq_4wks[which(x$other_exercise_4wks == "No")] <- NA
  x$strenuous_sports_freq_4wks[which(x$strenuous_sports_4wks == "No")] <- NA
  x$heavy_DIY_freq_4wks[which(x$heavy_DIY_4wks == "No")] <- NA
  x$light_DIY_freq_4wks[which(x$light_DIY_4wks == "No")] <- NA
  
  
  # pleasure walks - mins per activity session
  x$walk_mins <- NA
  x$walk_mins[which(x$pleasure_walks_duration == "1")] <- 7.5
  x$walk_mins[which(x$pleasure_walks_duration == "2")] <- 22.5
  x$walk_mins[which(x$pleasure_walks_duration == "3")] <- 45
  x$walk_mins[which(x$pleasure_walks_duration == "4")] <- 75
  x$walk_mins[which(x$pleasure_walks_duration == "5")] <- 105
  x$walk_mins[which(x$pleasure_walks_duration == "6")] <- 150
  x$walk_mins[which(x$pleasure_walks_duration == "7")] <- 180
  x$walk_mins[which(is.na(x$pleasure_walks_duration))] <- 0
  
  # numeric days per week of activity (convert from # per every 4 weeks)
  x$walk_days <- NA
  x$walk_days[which(x$pleasure_walks_freq_4wks == "1")] <- 0.25
  x$walk_days[which(x$pleasure_walks_freq_4wks == "2")] <- 0.625
  x$walk_days[which(x$pleasure_walks_freq_4wks == "3")] <- 1
  x$walk_days[which(x$pleasure_walks_freq_4wks == "4")] <- 2.5
  x$walk_days[which(x$pleasure_walks_freq_4wks == "5")] <- 4.5
  x$walk_days[which(x$pleasure_walks_freq_4wks == "6")] <- 7
  x$walk_days[which(is.na(x$pleasure_walks_freq_4wks))] <- 0
  
  # fmultiply mins x week x 3.3 METs
  x$walks_MET_week <- (x$walk_mins * x$walk_days) * 3.3
  
  # strenuous sports - mins per activity session
  x$sports_mins <- NA
  x$sports_mins[which(x$strenuous_sports_duration == "1")] <- 7.5
  x$sports_mins[which(x$strenuous_sports_duration == "2")] <- 22.5
  x$sports_mins[which(x$strenuous_sports_duration == "3")] <- 45
  x$sports_mins[which(x$strenuous_sports_duration == "4")] <- 75
  x$sports_mins[which(x$strenuous_sports_duration == "5")] <- 105
  x$sports_mins[which(x$strenuous_sports_duration == "6")] <- 150
  x$sports_mins[which(x$strenuous_sports_duration == "7")] <- 180
  x$sports_mins[which(is.na(x$strenuous_sports_duration))] <- 0
  
  # numeric days per week of activity (convert from # per every 4 weeks)
  x$sports_days <- NA
  x$sports_days[which(x$strenuous_sports_freq_4wks == "1")] <- 0.25
  x$sports_days[which(x$strenuous_sports_freq_4wks == "2")] <- 0.625
  x$sports_days[which(x$strenuous_sports_freq_4wks == "3")] <- 1
  x$sports_days[which(x$strenuous_sports_freq_4wks == "4")] <- 2.5
  x$sports_days[which(x$strenuous_sports_freq_4wks == "5")] <- 4.5
  x$sports_days[which(x$strenuous_sports_freq_4wks == "6")] <- 7
  x$sports_days[which(is.na(x$strenuous_sports_freq_4wks))] <- 0
  
  # fmultiply mins x week x 8 METs
  x$sports_MET_week <- (x$sports_mins * x$sports_days) * 8
  
  # other exercise - mins per activity session
  x$other_mins <- NA
  x$other_mins[which(x$other_exercise_duration == "1")] <- 7.5
  x$other_mins[which(x$other_exercise_duration == "2")] <- 22.5
  x$other_mins[which(x$other_exercise_duration == "3")] <- 45
  x$other_mins[which(x$other_exercise_duration == "4")] <- 75
  x$other_mins[which(x$other_exercise_duration == "5")] <- 105
  x$other_mins[which(x$other_exercise_duration == "6")] <- 150
  x$other_mins[which(x$other_exercise_duration == "7")] <- 180
  x$other_mins[which(is.na(x$other_exercise_duration))] <- 0
  
  # numeric days per week of activity (convert from # per every 4 weeks)
  x$other_days <- NA
  x$other_days[which(x$other_exercise_freq_4wks == "1")] <- 0.25
  x$other_days[which(x$other_exercise_freq_4wks == "2")] <- 0.625
  x$other_days[which(x$other_exercise_freq_4wks == "3")] <- 1
  x$other_days[which(x$other_exercise_freq_4wks == "4")] <- 2.5
  x$other_days[which(x$other_exercise_freq_4wks == "5")] <- 4.5
  x$other_days[which(x$other_exercise_freq_4wks == "6")] <- 7
  x$other_days[which(is.na(x$other_exercise_freq_4wks))] <- 0
  
  # fmultiply mins x week x 4.5 METs
  x$other_MET_week <- (x$other_mins * x$other_days) * 4.5
  
  # heavy DIY - mins per activity session
  x$heavy_DIY_mins <- NA
  x$heavy_DIY_mins[which(x$heavy_DIY_duration == "1")] <- 7.5
  x$heavy_DIY_mins[which(x$heavy_DIY_duration == "2")] <- 22.5
  x$heavy_DIY_mins[which(x$heavy_DIY_duration == "3")] <- 45
  x$heavy_DIY_mins[which(x$heavy_DIY_duration == "4")] <- 75
  x$heavy_DIY_mins[which(x$heavy_DIY_duration == "5")] <- 105
  x$heavy_DIY_mins[which(x$heavy_DIY_duration == "6")] <- 150
  x$heavy_DIY_mins[which(x$heavy_DIY_duration == "7")] <- 180
  x$heavy_DIY_mins[which(is.na(x$heavy_DIY_duration))] <- 0
  
  # numeric days per week of activity (convert from # per every 4 weeks)
  x$heavy_DIY_days <- NA
  x$heavy_DIY_days[which(x$heavy_DIY_freq_4wks == "1")] <- 0.25
  x$heavy_DIY_days[which(x$heavy_DIY_freq_4wks == "2")] <- 0.625
  x$heavy_DIY_days[which(x$heavy_DIY_freq_4wks == "3")] <- 1
  x$heavy_DIY_days[which(x$heavy_DIY_freq_4wks == "4")] <- 2.5
  x$heavy_DIY_days[which(x$heavy_DIY_freq_4wks == "5")] <- 4.5
  x$heavy_DIY_days[which(x$heavy_DIY_freq_4wks == "6")] <- 7
  x$heavy_DIY_days[which(is.na(x$heavy_DIY_freq_4wks))] <- 0
  
  # fmultiply mins x week x 4.5 METs
  x$heavy_DIY_MET_week <- (x$heavy_DIY_mins * x$heavy_DIY_days) * 4.5
  
  # light DIY - mins per activity session
  x$light_DIY_mins <- NA
  x$light_DIY_mins[which(x$light_DIY_duration == "1")] <- 7.5
  x$light_DIY_mins[which(x$light_DIY_duration == "2")] <- 22.5
  x$light_DIY_mins[which(x$light_DIY_duration == "3")] <- 45
  x$light_DIY_mins[which(x$light_DIY_duration == "4")] <- 75
  x$light_DIY_mins[which(x$light_DIY_duration == "5")] <- 105
  x$light_DIY_mins[which(x$light_DIY_duration == "6")] <- 150
  x$light_DIY_mins[which(x$light_DIY_duration == "7")] <- 180
  x$light_DIY_mins[which(is.na(x$light_DIY_duration))] <- 0
  
  # numeric days per week of activity (convert from # per every 4 weeks)
  x$light_DIY_days <- NA
  x$light_DIY_days[which(x$light_DIY_freq_4wks == "Once in the last 4 weeks")] <- 0.25#未处理
  x$light_DIY_days[which(x$light_DIY_freq_4wks == "2-3 times in the last 4 weeks")] <- 0.625
  x$light_DIY_days[which(x$light_DIY_freq_4wks == "Once a week")] <- 1
  x$light_DIY_days[which(x$light_DIY_freq_4wks == "2-3 times a week")] <- 2.5
  x$light_DIY_days[which(x$light_DIY_freq_4wks == "4-5 times a week")] <- 4.5
  x$light_DIY_days[which(x$light_DIY_freq_4wks == "Every day")] <- 7
  x$light_DIY_days[which(is.na(x$light_DIY_freq_4wks))] <- 0
  
  # fmultiply mins x week x 2.25 METs
  x$light_DIY_MET_week <- (x$light_DIY_mins * x$light_DIY_days) * 2.25
  
  # list of vars used to make summary
  ltpa_vars <- 
    c(
      Cs(
        walks_MET_week,
        sports_MET_week,
        other_MET_week,
        heavy_DIY_MET_week,
        light_DIY_MET_week
      )
    )
  
  # make summary
  x$LTPA_raw <- 
    rowSums(
      x[which(colnames(x) %in% ltpa_vars)]
    )
  
  # make categorical
  x$LTPA <- NA
  x$LTPA[which(x$LTPA_raw >= 3000)] <- "high"
  x$LTPA[which(x$LTPA_raw >= 600 & x$LTPA_raw < 3000)] <- "moderate"
  x$LTPA[which(is.na(x$LTPA))] <- "low"
  
  # class as factor
  x$LTPA <- factor(x$LTPA,
                   ordered = TRUE,
                   levels = c("low", "moderate", "high"))
  
  return(x)
}

disc <- lapply(disc, LTPA_recode)
rep <- lapply(rep, LTPA_recode)
scotwales <- lapply(scotwales, LTPA_recode)

table(disc[[1]]$IPAQ_activity_group, useNA = "always")
table(disc[[1]]$LTPA, useNA = "always")
with(disc[[1]], table(IPAQ_activity_group, LTPA))
with(disc[[1]], prop.table(table(LTPA, ACM_event_indicator),1))

summary(disc[[1]]$LTPA_raw)
summary(disc[[1]]$walks_MET_week)
summary(disc[[1]]$other_days)

### occupational physical activity summary----
OPA_recode <- function(x) {
  
  # minutes per week of employment
  x$employment_mins <- (x$employment_hours * 60)
  
  # heavy manual work - use 2/3 and 1/3 because those are the values if you rescale to be between 0-1
  # this assumes that the responses never to always are ordinal
  x$hman_mins <- 
    ifelse(
      x$employment_heavy_manual == "Always",
      x$employment_mins,
      ifelse(
        x$employment_heavy_manual == "Usually",
        x$employment_mins*(2/3),
        ifelse(
          x$employment_heavy_manual == "Sometimes",
          x$employment_mins*(1/3),
          ifelse(
            x$employment_heavy_manual == "Never/rarely",
            0,
            NA
          )
        )
      )
    )
  
  # set all those who are not employed to 0
  x$hman_mins[which(x$employed == "No")] <- 0
  # multiply mins/week x 4.5 METs 
  x$hman_mins <- x$hman_mins * 4.5
  
  # employment standing
  x$employment_standing_mins <- 
    ifelse(
      x$employment_standing == "Always",
      x$employment_mins,
      ifelse(
        x$employment_standing == "Usually",
        x$employment_mins*(2/3),
        ifelse(
          x$employment_standing == "Sometimes",
          x$employment_mins*(1/3),
          ifelse(
            x$employment_standing == "Never/rarely",
            0,
            NA
          )
        )
      )
    )
  
  # set all those who are not employed to 0
  x$employment_standing_mins[which(x$employed == "No")] <- 0
  # multiply mins/week x 2.25 METs 
  x$employment_standing_mins <- x$employment_standing_mins * 2.25
  
  # list of vars used to make OPA summary
  opa_vars <- 
    c(
      Cs(
        hman_mins,
        employment_standing_mins
      )
    )
  
  # make OPA summary 
  x$OPA_raw <- 
    rowSums(
      x[which(colnames(x) %in% opa_vars)],
      # na.rm will set all people with NA in both cols to 0
      na.rm = TRUE
    )
  
  # make categorical
  x$OPA <- NA
  x$OPA[which(x$OPA_raw >= 3000)] <- "high"
  x$OPA[which(x$OPA_raw >= 600 & x$OPA_raw < 3000)] <- "moderate"
  x$OPA[which(x$OPA_raw >= 0 & x$OPA_raw < 600)] <- "low"
  
  # class as factor
  x$OPA <- factor(x$OPA,
                  ordered = TRUE,
                  levels = c("low", "moderate", "high"))
  
  return(x)
}

disc <- lapply(disc, OPA_recode)
rep <- lapply(rep, OPA_recode)
scotwales <- lapply(scotwales, OPA_recode)

table(disc[[1]]$IPAQ_activity_group, useNA = "always")
table(disc[[1]]$LTPA, useNA = "always")
table(disc[[1]]$OPA, useNA = "always")
with(disc[[1]], prop.table(table(OPA, ACM_event_indicator),1))

summary(disc[[1]]$OPA_raw)
summary(disc[[1]]$hman_mins)
summary(disc[[1]]$employment_standing_mins)


### sedentary behavior variable
# check tertile distribution
quantile(disc[[1]]$sedentary_raw, na.rm = TRUE, probs = seq(0,1,1/3))
quantile(rep[[1]]$sedentary_raw, na.rm = TRUE, probs = seq(0,1,1/3))

sed_vars <- 
  c(
    Cs(
      TV_time,
      computer_time,
      driving_time
    )
  )


sedentary_recode <- function(x) {
  
  x$sedentary_raw <- 
    rowSums(
      x[which(colnames(x) %in% sed_vars)]
    )
  
  x$sedentary_raw[which(x$sedentary_raw > 24)] <- NA
  # x$sedentary_raw[which(x$sedentary_raw > 16)] <- 16
  
  x$sedentary <- NA
  x$sedentary[which(x$sedentary_raw < 4)] <- "<4 hours"
  x$sedentary[which(x$sedentary_raw >= 4 & x$sedentary_raw < 6)] <- "4-5.9 hours"
  x$sedentary[which(x$sedentary_raw >= 6)] <- ">=6 hours"
  
  x$sedentary <- 
    factor(x$sedentary,
           ordered = TRUE,
           levels = c("<4 hours",
                      "4-5.9 hours",
                      ">=6 hours"
           ))
  
  return(x)
}

disc <- lapply(disc, sedentary_recode)
rep <- lapply(rep, sedentary_recode)
scotwales <- lapply(scotwales, sedentary_recode)

table(disc[[1]]$sedentary, useNA = "always")
with(disc[[1]], table(sedentary, IPAQ_activity_group))
with(disc[[1]], prop.table(table(sedentary, ACM_event_indicator),1))

# remove intermediate variables created
remove_vars <- function(x) {
  
  x <- subset(
    x, 
    select = -c(
      walks_MET_week,
      walk_mins,
      walk_days,
      sports_MET_week,
      sports_mins,
      sports_days,
      other_MET_week,
      other_mins,
      other_days,
      heavy_DIY_MET_week,
      heavy_DIY_mins,
      heavy_DIY_days,
      light_DIY_MET_week,
      light_DIY_mins,
      light_DIY_days,
      employment_mins,
      hman_mins,
      employment_standing_mins,
      pleasure_walks_duration,
      pleasure_walks_freq_4wks,
      strenuous_sports_duration,
      strenuous_sports_freq_4wks,
      other_exercise_duration,
      other_exercise_freq_4wks,
      heavy_DIY_duration,
      heavy_DIY_freq_4wks,
      light_DIY_duration,
      light_DIY_freq_4wks,
      employment_standing,
      employment_heavy_manual,
      employment_hours
    ))
  
  return(x)
}

disc <- lapply(disc, remove_vars)
rep <- lapply(rep, remove_vars)
scotwales <- lapply(scotwales, remove_vars)

# merge_medications----
# medication intake information was asked separately in men and women:
## https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=6177
## https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=6153

# recombine into single variable
merge_meds <- function(x) {
  
  # recode
  x$insulin <- 
    ifelse(
      x$sex == "1" & x$insulin == "Yes",
      "Yes",
      ifelse(
        x$sex == "1" & x$insulin == "No",
        "No",
        ifelse(
          x$sex == "0" & x$insulin_v2 == "Yes",
          "Yes",
          ifelse(
            x$sex == "0" & x$insulin_v2 == "No",
            "No",
            NA
          )
        )
      )
    )
  
  # code as factor
  x$insulin <- factor(x$insulin,
                      ordered = FALSE,
                      levels = c("No", "Yes"))
  
  # set reference
  x$insulin <- relevel(x$insulin, 
                       ref = "No")
  
  # recode
  x$blood_pressure_meds <- 
    ifelse(
      x$sex == "1" & x$blood_pressure_meds == "Yes",
      "Yes",
      ifelse(
        x$sex == "1" & x$blood_pressure_meds == "No",
        "No",
        ifelse(
          x$sex == "0" & x$blood_pressure_meds_v2 == "Yes",
          "Yes",
          ifelse(
            x$sex == "0" & x$blood_pressure_meds_v2 == "No",
            "No",
            NA
          )
        )
      )
    )
  
  # code as factor
  x$blood_pressure_meds <- factor(x$blood_pressure_meds,
                                  ordered = FALSE,
                                  levels = c("No", "Yes"))
  
  # set reference
  x$blood_pressure_meds <- relevel(x$blood_pressure_meds, 
                                   ref = "No")
  
  # recode
  x$cholesterol_meds <- 
    ifelse(
      x$sex == "1" & x$cholesterol_meds == "Yes",
      "Yes",
      ifelse(
        x$sex == "1" & x$cholesterol_meds == "No",
        "No",
        ifelse(
          x$sex == "0" & x$cholesterol_meds_v2 == "Yes",
          "Yes",
          ifelse(
            x$sex == "0" & x$cholesterol_meds_v2 == "No",
            "No",
            NA
          )
        )
      )
    )
  
  # code as factor
  x$cholesterol_meds <- factor(x$cholesterol_meds,
                               ordered = FALSE,
                               levels = c("No", "Yes"))
  
  # set reference
  x$cholesterol_meds <- relevel(x$cholesterol_meds, 
                                ref = "No")
  
  return(x)
}

disc <- lapply(disc, merge_meds)
rep <- lapply(rep, merge_meds)
scotwales <- lapply(scotwales, merge_meds)


### Diet type vars ----------------------------------------------------------------

## recode diet type variables to account for nested


# check for most common response type
prop.table(table(disc[[1]]$bread_type))
prop.table(table(rep[[1]]$bread_type))

# check for most common response type
prop.table(table(disc[[1]]$cereal_type))
prop.table(table(rep[[1]]$cereal_type))

# check for most common response type
prop.table(table(disc[[1]]$coffee_type))
prop.table(table(rep[[1]]$coffee_type))

diet_type_recode <- function(x) {
  
  ## bread type
  levels(x$bread_type) <- 
    c("Wholemeal or wholegrain",#未处理
      "White",
      "Brown",
      "Other type of bread",
      "Never eat bread")
  x$bread_type[which(x$bread == 0)] <- "Never eat bread"
  
  
  # set reference to most common
  x$bread_type <- 
    relevel(x$bread_type, ref = "Wholemeal or wholegrain")
  
  
  ## cereal type
  levels(x$cereal_type) <- 
    c("Oat cereal (e.g. Ready Brek, porridge)",#未处理
      "Bran cereal (e.g. All Bran, Branflakes)",
      "Biscuit cereal (e.g. Weetabix)",
      "Muesli",
      "Other (e.g. Cornflakes, Frosties)",
      "Never eat cereal")
  x$cereal_type[which(x$cereal == 0)] <- "Never eat cereal"
  
  ## set reference to most common
  x$cereal_type <- 
    relevel(x$cereal_type, ref = "Other (e.g. Cornflakes, Frosties)")
  
  # coffee type
  levels(x$coffee_type) <- 
    c("Instant coffee",
      "Decaffeinated coffee (any type)",
      "Ground coffee (include espresso, filter etc)",#未处理
      "Other type of coffee",
      "Never drink coffee")
  x$coffee_type[which(x$coffee == 0)] <- "Never drink coffee"
  
  # set reference to most common
  x$coffee_type <- 
    relevel(x$coffee_type, ref = "Instant coffee")
  
  return(x)
  
}

disc <- lapply(disc, diet_type_recode)
rep <- lapply(rep, diet_type_recode)
scotwales <- lapply(scotwales, diet_type_recode)


### Partial fiber score ------------------------------------------------------------------
partial_fiber <- function(x) {
  
  # 2 grams fiber per fresh fruit serving
  x$fresh_fruit_fiber <- x$fresh_fruit * 2
  # 0.5 grams fiber per dried fruit serving
  x$dried_fruit_fiber <- x$dried_fruit * 0.5
  # 1 grams fiber per cooked vegetable serving
  x$cooked_veg_fiber <- x$cooked_veg * 1
  # 1 grams fiber per serving
  x$salad_or_raw_veg_fiber <- x$salad_or_raw_veg * 1
  
  x$bread_fiber <-
    ifelse(
      x$bread_type == "3",
      (x$bread / 7) * 1.80,
      ifelse(
        x$bread_type == "2",
        (x$bread / 7) * 1.26,
        ifelse(
          x$bread_type == "1",
          (x$bread / 7) * 0.68,
          ifelse(
            x$bread_type == "4",
            (x$bread / 7) * 1.25,
            ifelse(
              x$bread_type == "Never eat bread",#未处理
              0,
              0
            )
          )
        )
      )
    )
  
  # divide by 7 to get daily intake
  x$bread_fiber <- (x$bread_fiber / 7)
  
  x$cereal_fiber <-
    ifelse(
      x$cereal_type == "Bran cereal (e.g. All Bran, Branflakes)",#未处理
      (x$cereal / 7) * 7.16,
      ifelse(
        x$cereal_type == "Muesli",
        (x$cereal / 7) * 4.18,
        ifelse(
          x$cereal_type == "Biscuit cereal (e.g. Weetabix)",
          (x$cereal / 7) * 2.92,
          ifelse(
            x$cereal_type == "Oat cereal (e.g. Ready Brek, porridge)",
            (x$cereal / 7) * 1.92,
            ifelse(
              x$cereal_type == "Other (e.g. Cornflakes, Frosties)",
              (x$cereal / 7) * 0.54,
              ifelse(
                x$cereal_type == "Never eat cereal",
                0,
                0
              )
            )
          )
        )
      )
    )
  
  fiber_vars <-
    c(
      Cs(
        fresh_fruit_fiber,
        dried_fruit_fiber,
        cooked_veg_fiber,
        salad_or_raw_veg_fiber,
        bread_fiber,
        cereal_fiber
      )
    )
  
  # sum fiber intake across all vars
  x$partial_fiber_score_raw <-
    rowSums(
      x[which(colnames(x) %in% fiber_vars)]
    )
  
  # create quintiles
  x$partial_fiber_score <-
    cut(x$partial_fiber_score_raw,
        breaks = c(quantile(x$partial_fiber_score_raw,
                            probs = seq(0, 1, 1/5),
                            na.rm = TRUE)),
        labels = c("quintile 1", "quintile 2", "quintile 3", "quintile 4", "quintile 5"),
        include.lowest = TRUE
    )
  
  # make factor
  x$partial_fiber_score <-
    factor(x$partial_fiber_score,
           ordered = TRUE,
           levels = c("quintile 1", "quintile 2", "quintile 3", "quintile 4", "quintile 5"))
  
  
  # create quintiles - bread
  x$bread_fiber <-
    cut(x$bread_fiber,
        breaks = c(quantile(x$bread_fiber,
                            probs = seq(0, 1, 1/5),
                            na.rm = TRUE)),
        labels = c("quintile 1", "quintile 2", "quintile 3", "quintile 4", "quintile 5"),
        include.lowest = TRUE
    )
  
  # make factor
  x$bread_fiber <-
    factor(x$bread_fiber,
           ordered = TRUE,
           levels = c("quintile 1", "quintile 2", "quintile 3", "quintile 4", "quintile 5"))
  
  
  # create quintiles
  x$cereal_fiber <-
    cut(x$cereal_fiber,
        breaks = c(quantile(x$cereal_fiber,
                            probs = seq(0, 1, 1/5),
                            na.rm = TRUE)),
        labels = c("quintile 1", "quintile 2", "quintile 3", "quintile 4", "quintile 5"),
        include.lowest = TRUE
    )
  
  # make factor
  x$cereal_fiber <-
    factor(x$cereal_fiber,
           ordered = TRUE,
           levels = c("quintile 1", "quintile 2", "quintile 3", "quintile 4", "quintile 5"))
  
  return(x)
}

disc <- lapply(disc, partial_fiber)
rep <- lapply(rep, partial_fiber)
scotwales <- lapply(scotwales, partial_fiber)


# check
table(disc[[1]]$partial_fiber_score, useNA = "always")
with(disc[[1]], table(partial_fiber_score, ACM_event_indicator))
with(disc[[1]], prop.table(table(partial_fiber_score, ACM_event_indicator),1))#未处理

# check against averages in published paper (14.6 in women, 14 in men)

disc_fiber <- disc[[1]]$partial_fiber_score_raw
rep_fiber <- rep[[1]]$partial_fiber_score_raw
men_fiber <- c(disc_fiber[which(disc[[1]]$sex == "Male")], rep_fiber[which(rep[[1]]$sex == "Male")])#未处理
women_fiber <- c(disc_fiber[which(disc[[1]]$sex == "Female")], rep_fiber[which(rep[[1]]$sex == "Female")])
total_fiber <- c(disc_fiber, rep_fiber)

summary(men_fiber)
summary(women_fiber)
summary(total_fiber)


### total fruit intake

total_fruit <- function(x) {
  
  # get total number of servings (dried fruit is 2 pieces per serving)
  x$total_fruit <- x$fresh_fruit + (x$dried_fruit / 2)
  
  # cut into categories
  x$total_fruit <- ifelse(
    x$total_fruit < 2,
    "<2 servings",
    ifelse(
      x$total_fruit >= 2 & x$total_fruit < 3,#未处理
      "2-2.9 servings",
      ifelse(
        x$total_fruit >= 3 & x$total_fruit < 4,
        "3-3.9 servings",
        ifelse(
          x$total_fruit >= 4,
          ">=4 servings",
          NA
        )
      )
    )
  )
  
  # make factor
  x$total_fruit <- 
    factor(x$total_fruit,
           ordered = TRUE,
           levels = c(
             "<2 servings",
             "2-2.9 servings",#未处理
             "3-3.9 servings",
             ">=4 servings"
           ))
  
  return(x)
}

disc <- lapply(disc, total_fruit)
rep <- lapply(rep, total_fruit)
scotwales <- lapply(scotwales, total_fruit)

# check
table(disc[[1]]$total_fruit, useNA = "always")#未处理
with(disc[[1]], table(total_fruit, ACM_event_indicator))
with(disc[[1]], prop.table(table(total_fruit, ACM_event_indicator),1))


### total vegetable intake

total_vegetables <- function(x) {
  
  # get total number of servings (2 heaped tablespoons per serving)
  x$total_veg <- (x$cooked_veg / 2) + (x$salad_or_raw_veg / 2)
  
  
  # cut into categories
  x$total_veg <- ifelse(
    x$total_veg < 2,
    "<2 servings",
    ifelse(
      x$total_veg >= 2 & x$total_veg < 3,#未处理
      "2-2.9 servings",
      ifelse(
        x$total_veg >= 3 & x$total_veg < 4,
        "3-3.9 servings",
        ifelse(
          x$total_veg >= 4,
          ">=4 servings",
          NA
        )
      )
    )
  )
  
  # make factor
  x$total_veg <- 
    factor(x$total_veg,
           ordered = TRUE,
           levels = c(
             "<2 servings",
             "2-2.9 servings",#未处理
             "3-3.9 servings",
             ">=4 servings"
           ))
  
  return(x)
}

disc <- lapply(disc, total_vegetables)
rep <- lapply(rep, total_vegetables)
scotwales <- lapply(scotwales, total_vegetables)

# check
table(disc[[1]]$total_veg, useNA = "always")
with(disc[[1]], table(total_veg, ACM_event_indicator))#未处理
with(disc[[1]], prop.table(table(total_veg, ACM_event_indicator),1))


# combine discovery and replication sets
all_data <- as.list(rep(1, length(disc)))
for (k in seq_along(disc)) {
  all_data[[k]] <- rbind(disc[[k]], rep[[k]])
}


# save----
save(
  disc,
  rep,
  file = "~/disc_rep_data_20250709.RData")

save(
  all_data,
  file = "~/all_data_20250709.RData")

save(
  mult_disc,
  mult_rep,
  fmult_disc,
  fmult_rep,
  file = "~/sex_data_20250709.RData")

save(
  scotwales,
  file = "~/scotwales_20250709.RData")