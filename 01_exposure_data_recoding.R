# exposure_data_recoding

library(Hmisc)
library(dplyr)
load("~/exposome.RData")
load("~/n_6145.RData")

# baseline data filtering
exposome_ukb <- as.data.frame(exposome_ukb)
exposome_baseline <- exposome_ukb[, c("n_eid", grep("_0_", names(exposome_ukb), value = TRUE))]

# data cleaning
## single-column baseline data
exposome_baseline$country_birth <- ifelse(
  exposome_baseline$n_1647_0_0 %in% c(-1, -3),
  NA,
  exposome_baseline$n_1647_0_0
)
exposome_baseline$country_birth <- factor(exposome_baseline$country_birth, ordered = FALSE)
exposome_baseline$country_birth <- relevel(exposome_baseline$country_birth, ref = "1")

exposome_baseline$breastfed <- ifelse(
  exposome_baseline$n_1677_0_0 %in% c(-1, -3),
  NA,
  exposome_baseline$n_1677_0_0
)
exposome_baseline$breastfed <- factor(exposome_baseline$breastfed, ordered = FALSE)
exposome_baseline$breastfed <- relevel(exposome_baseline$breastfed, ref = "0")

exposome_baseline$body_size_10yrs_old <- ifelse(
  exposome_baseline$n_1687_0_0 %in% c(-1, -3),
  NA,
  exposome_baseline$n_1687_0_0
)
exposome_baseline$body_size_10yrs_old <- factor(exposome_baseline$body_size_10yrs_old, ordered = FALSE)
exposome_baseline$body_size_10yrs_old <- relevel(exposome_baseline$body_size_10yrs_old, ref = "3")

exposome_baseline$height_10yrs_old <- ifelse(
  exposome_baseline$n_1697_0_0 %in% c(-1, -3),
  NA,
  exposome_baseline$n_1697_0_0
)
exposome_baseline$height_10yrs_old <- factor(exposome_baseline$height_10yrs_old, ordered = FALSE)
exposome_baseline$height_10yrs_old <- relevel(exposome_baseline$height_10yrs_old, ref = "3")

exposome_baseline$handedness <- ifelse(
  exposome_baseline$n_1707_0_0 %in% c(-3),
  NA,
  exposome_baseline$n_1707_0_0
)
exposome_baseline$handedness <- factor(exposome_baseline$handedness, ordered = FALSE)
exposome_baseline$handedness <- relevel(exposome_baseline$handedness, ref = "1")

exposome_baseline$part_multiple_birth <- ifelse(
  exposome_baseline$n_1777_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1777_0_0
)
exposome_baseline$part_multiple_birth <- factor(exposome_baseline$part_multiple_birth, ordered = FALSE)
exposome_baseline$part_multiple_birth <- relevel(exposome_baseline$part_multiple_birth, ref = "0")

exposome_baseline$maternal_smoking <- ifelse(
  exposome_baseline$n_1787_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1787_0_0
)
exposome_baseline$maternal_smoking <- factor(exposome_baseline$maternal_smoking, ordered = FALSE)
exposome_baseline$maternal_smoking <- relevel(exposome_baseline$maternal_smoking, ref = "0")

exposome_baseline$birth_weight <- exposome_baseline$n_20022_0_0

exposome_baseline$family_visit_freq <- ifelse(
  exposome_baseline$n_1031_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1031_0_0
)
exposome_baseline$family_visit_freq <- factor(exposome_baseline$family_visit_freq, ordered = FALSE)
exposome_baseline$family_visit_freq <- relevel(exposome_baseline$family_visit_freq, ref = "7")  

exposome_baseline$confide_freq <- ifelse(
  exposome_baseline$n_2110_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2110_0_0
)
exposome_baseline$confide_freq <- factor(exposome_baseline$confide_freq, ordered = FALSE)
exposome_baseline$confide_freq <- relevel(exposome_baseline$confide_freq, ref = "0")      

exposome_baseline$loneliness <- ifelse(
  exposome_baseline$n_2020_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2020_0_0
)
exposome_baseline$loneliness <- factor(exposome_baseline$loneliness, ordered = FALSE)
exposome_baseline$loneliness <- relevel(exposome_baseline$loneliness, ref = "0")  

exposome_baseline$accommodation_type <- ifelse(
  exposome_baseline$n_670_0_0 %in% c(-3),
  NA,
  exposome_baseline$n_670_0_0
)
exposome_baseline$accommodation_type <- recode_factor(exposome_baseline$accommodation_type, 
                                                      "1" = "A house or bungalow", 
                                                      "2" = "A flat, maisonette or apartment",
                                                      "3" = "Mobile or temporary structure (i.e. caravan)",
                                                      "4" = "Sheltered accommodation",
                                                      "5" = "Care home",
                                                      "-7" = "None of the above")
exposome_baseline$accommodation_type <- factor(exposome_baseline$accommodation_type, ordered = FALSE)
exposome_baseline$accommodation_type <- relevel(exposome_baseline$accommodation_type, ref = "A house or bungalow")

exposome_baseline$own_or_rent <- ifelse(
  exposome_baseline$n_680_0_0 == -3,
  NA,
  exposome_baseline$n_680_0_0
)
exposome_baseline$own_or_rent <- recode_factor(exposome_baseline$own_or_rent, 
                                               "1" = "Own outright (by you or someone in your household)", 
                                               "2" = "Own with a mortgage",
                                               "3" = "Rent - from local authority, local council, housing association",
                                               "4" = "Rent - from private landlord or letting agency",
                                               "5" = "Pay part rent and part mortgage (shared ownership)",
                                               "6" = "Live in accommodation rent free",
                                               "-7" = "None of the above")
exposome_baseline$own_or_rent <- factor(exposome_baseline$own_or_rent, ordered = FALSE)
exposome_baseline$own_or_rent <- relevel(exposome_baseline$own_or_rent, ref = "Own outright (by you or someone in your household)")

exposome_baseline$years_at_address <- ifelse(
  exposome_baseline$n_699_0_0 %in% c(-1,-3),
  NA,
  ifelse(
    exposome_baseline$n_699_0_0 == -10,
    0.5,
    exposome_baseline$n_699_0_0
  )
)
exposome_baseline$years_at_address <- as.numeric(exposome_baseline$years_at_address)

exposome_baseline$hshld_number <- ifelse(
  exposome_baseline$n_709_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_709_0_0
)
exposome_baseline$hshld_number <- as.numeric(exposome_baseline$hshld_number)

exposome_baseline$hshld_income <- ifelse(
  exposome_baseline$n_738_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_738_0_0
)
exposome_baseline$hshld_income <- factor(exposome_baseline$hshld_income, ordered = FALSE)
exposome_baseline$hshld_income <- relevel(exposome_baseline$hshld_income, ref = "1")

exposome_baseline$private_healthcare <- ifelse(
  exposome_baseline$n_4674_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_4674_0_0
)
exposome_baseline$private_healthcare <- factor(exposome_baseline$private_healthcare, ordered = FALSE)
exposome_baseline$private_healthcare <- relevel(exposome_baseline$private_healthcare, ref = "4")

exposome_baseline$age_facial_hair <- ifelse(
  exposome_baseline$n_2375_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2375_0_0
)
exposome_baseline$age_facial_hair <- factor(exposome_baseline$age_facial_hair, ordered = FALSE)
exposome_baseline$age_facial_hair <- relevel(exposome_baseline$age_facial_hair, ref = "2")

exposome_baseline$age_voice <- ifelse(
  exposome_baseline$n_2385_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2385_0_0
)
exposome_baseline$age_voice <- factor(exposome_baseline$age_voice, ordered = FALSE)
exposome_baseline$age_voice <- relevel(exposome_baseline$age_voice, ref = "2")

exposome_baseline$balding <- ifelse(
  exposome_baseline$n_2395_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2395_0_0
)
exposome_baseline$balding <- factor(exposome_baseline$balding, ordered = FALSE)
exposome_baseline$balding <- relevel(exposome_baseline$balding, ref = "1")

exposome_baseline$number_children <- ifelse(
  exposome_baseline$n_2405_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2405_0_0
)
exposome_baseline$number_children <- as.numeric(exposome_baseline$number_children)

exposome_baseline$mammogram <- ifelse(
  exposome_baseline$n_2674_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2674_0_0
)
exposome_baseline$mammogram <- factor(exposome_baseline$mammogram, ordered = FALSE)
exposome_baseline$mammogram <- relevel(exposome_baseline$mammogram, ref = "0")

exposome_baseline$cervical_smear <- ifelse(
  exposome_baseline$n_2694_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2694_0_0
)
exposome_baseline$cervical_smear <- factor(exposome_baseline$cervical_smear, ordered = FALSE)
exposome_baseline$cervical_smear <- relevel(exposome_baseline$cervical_smear, ref = "0")

exposome_baseline$menarche_age <- ifelse(
  exposome_baseline$n_2714_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2714_0_0
)
exposome_baseline$menarche_age <- as.numeric(exposome_baseline$menarche_age)

exposome_baseline$menopause <- ifelse(
  exposome_baseline$n_2724_0_0 %in% c(2,3,-3),
  NA,
  exposome_baseline$n_2724_0_0
)
exposome_baseline$menopause <- factor(exposome_baseline$menopause, ordered = FALSE)
exposome_baseline$menopause <- relevel(exposome_baseline$menopause, ref = "0")

exposome_baseline$menopause_age <- ifelse(
  exposome_baseline$n_3581_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_3581_0_0
)
exposome_baseline$menopause_age <- as.numeric(exposome_baseline$menopause_age)

exposome_baseline$number_births <- ifelse(
  exposome_baseline$n_2734_0_0 %in% c(-3),
  NA,
  exposome_baseline$n_2734_0_0
)
exposome_baseline$number_births <- as.numeric(exposome_baseline$number_births)

exposome_baseline$birth_age <- ifelse(
  exposome_baseline$n_3872_0_0 %in% c(-4,-3),
  NA,
  exposome_baseline$n_3872_0_0
)
exposome_baseline$birth_age <- as.numeric(exposome_baseline$birth_age)

exposome_baseline$first_birth_age <- ifelse(
  exposome_baseline$n_2754_0_0 %in% c(-4,-3),
  NA,
  exposome_baseline$n_2754_0_0
)
exposome_baseline$first_birth_age <- as.numeric(exposome_baseline$first_birth_age)

exposome_baseline$last_birth_age <- ifelse(
  exposome_baseline$n_2764_0_0 %in% c(-4,-3),
  NA,
  exposome_baseline$n_2764_0_0
)
exposome_baseline$last_birth_age <- as.numeric(exposome_baseline$last_birth_age)

exposome_baseline$stillbirth <- ifelse(
  exposome_baseline$n_2774_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2774_0_0
)
exposome_baseline$stillbirth <- factor(exposome_baseline$stillbirth, ordered = FALSE)
exposome_baseline$stillbirth <- relevel(exposome_baseline$stillbirth, ref = "0")

exposome_baseline$oral_contraceptive <- ifelse(
  exposome_baseline$n_2784_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2784_0_0
)
exposome_baseline$oral_contraceptive <- factor(exposome_baseline$oral_contraceptive, ordered = FALSE)
exposome_baseline$oral_contraceptive <- relevel(exposome_baseline$oral_contraceptive, ref = "0")

exposome_baseline$HRT <- ifelse(
  exposome_baseline$n_2814_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2814_0_0
)
exposome_baseline$HRT <- factor(exposome_baseline$HRT, ordered = FALSE)
exposome_baseline$HRT <- relevel(exposome_baseline$HRT, ref = "0")

exposome_baseline$hysterectomy <- ifelse(
  exposome_baseline$n_3591_0_0 %in% c(-5,-3),
  NA,
  exposome_baseline$n_3591_0_0
)
exposome_baseline$hysterectomy <- factor( exposome_baseline$hysterectomy, ordered = FALSE)
exposome_baseline$hysterectomy <- relevel( exposome_baseline$hysterectomy, ref = "0")

exposome_baseline$bilateral_oophorectomy <- ifelse(
  exposome_baseline$n_2834_0_0 %in% c(-5,-3),
  NA,
  exposome_baseline$n_2834_0_0
)
exposome_baseline$bilateral_oophorectomy <- factor(exposome_baseline$bilateral_oophorectomy, ordered = FALSE)
exposome_baseline$bilateral_oophorectomy <- relevel(exposome_baseline$bilateral_oophorectomy, ref = "0")

exposome_baseline$neuroticism <- exposome_baseline$n_20127_0_0
exposome_baseline$neuroticism <- as.numeric(exposome_baseline$neuroticism)

exposome_baseline$mood_swings <- ifelse(
  exposome_baseline$n_1920_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1920_0_0
)
exposome_baseline$mood_swings <- factor(exposome_baseline$mood_swings, ordered = FALSE)
exposome_baseline$mood_swings <- relevel(exposome_baseline$mood_swings, ref = "0")

exposome_baseline$miserableness <- ifelse(
  exposome_baseline$n_1930_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1930_0_0
)
exposome_baseline$miserableness <- factor(exposome_baseline$miserableness, ordered = FALSE)
exposome_baseline$miserableness <- relevel(exposome_baseline$miserableness, ref = "0")

exposome_baseline$irritability <- ifelse(
  exposome_baseline$n_1940_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1940_0_0
)
exposome_baseline$irritability <- factor(exposome_baseline$irritability, ordered = FALSE)
exposome_baseline$irritability <- relevel(exposome_baseline$irritability, ref = "0")

exposome_baseline$sensitivity <- ifelse(
  exposome_baseline$n_1950_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1950_0_0
)
exposome_baseline$sensitivity <- factor(exposome_baseline$sensitivity, ordered = FALSE)
exposome_baseline$sensitivity <- relevel(exposome_baseline$sensitivity, ref = "0")

exposome_baseline$fed_up_feelings <- ifelse(
  exposome_baseline$n_1960_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1960_0_0
)
exposome_baseline$fed_up_feelings <- factor(exposome_baseline$fed_up_feelings, ordered = FALSE)
exposome_baseline$fed_up_feelings <- relevel(exposome_baseline$fed_up_feelings, ref = "0")

exposome_baseline$nervous <- ifelse(
  exposome_baseline$n_1970_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1970_0_0
)
exposome_baseline$nervous <- factor(exposome_baseline$nervous, ordered = FALSE)
exposome_baseline$nervous <- relevel(exposome_baseline$nervous, ref = "0")

exposome_baseline$worrier <- ifelse(
  exposome_baseline$n_1980_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1980_0_0
)
exposome_baseline$worrier <- factor(exposome_baseline$worrier, ordered = FALSE)
exposome_baseline$worrier <- relevel(exposome_baseline$worrier, ref = "0")

exposome_baseline$tense <- ifelse(
  exposome_baseline$n_1990_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1990_0_0
)
exposome_baseline$tense <- factor(exposome_baseline$tense, ordered = FALSE)
exposome_baseline$tense <- relevel(exposome_baseline$tense, ref = "0")

exposome_baseline$worry_embarassment <- ifelse(
  exposome_baseline$n_2000_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2000_0_0
)
exposome_baseline$worry_embarassment <- factor(exposome_baseline$worry_embarassment, ordered = FALSE)
exposome_baseline$worry_embarassment <- relevel(exposome_baseline$worry_embarassment, ref = "0")

exposome_baseline$nerves <- ifelse(
  exposome_baseline$n_2010_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2010_0_0
)
exposome_baseline$nerves <- factor(exposome_baseline$nerves, ordered = FALSE)
exposome_baseline$nerves <- relevel(exposome_baseline$nerves, ref = "0")

exposome_baseline$guilty_feelings <- ifelse(
  exposome_baseline$n_2030_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2030_0_0
)
exposome_baseline$guilty_feelings <- factor(exposome_baseline$guilty_feelings, ordered = FALSE)
exposome_baseline$guilty_feelings <- relevel(exposome_baseline$guilty_feelings, ref = "0")

exposome_baseline$risk_taking <- ifelse(
  exposome_baseline$n_2040_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2040_0_0
)
exposome_baseline$risk_taking <- factor(exposome_baseline$risk_taking, ordered = FALSE)
exposome_baseline$risk_taking <- relevel(exposome_baseline$risk_taking, ref = "0")

exposome_baseline$happiness <- ifelse(
  exposome_baseline$n_4526_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_4526_0_0
)
exposome_baseline$happiness <- factor(exposome_baseline$happiness, 
                                      levels = c("6","5","4","3","2","1"), ordered = FALSE)
exposome_baseline$happiness <- relevel(exposome_baseline$happiness, ref = "6")

exposome_baseline$job_satisfaction <- ifelse(
  exposome_baseline$n_4537_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_4537_0_0
)
exposome_baseline$job_satisfaction <- factor(exposome_baseline$job_satisfaction,
                                             levels = c("6","5","4","3","2","1"), ordered = FALSE)
exposome_baseline$job_satisfaction <- relevel(exposome_baseline$job_satisfaction, ref = "6")

exposome_baseline$family_satisfaction <- ifelse(
  exposome_baseline$n_4559_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_4559_0_0
)
exposome_baseline$family_satisfaction <- factor(exposome_baseline$family_satisfaction, 
                                                levels = c("6","5","4","3","2","1"), ordered = FALSE)
exposome_baseline$family_satisfaction <- relevel(exposome_baseline$family_satisfaction, ref = "6")

exposome_baseline$friends_satisfaction <- ifelse(
  exposome_baseline$n_4570_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_4570_0_0
)
exposome_baseline$friends_satisfaction <- factor(exposome_baseline$friends_satisfaction, 
                                                 levels = c("6","5","4","3","2","1"), ordered = FALSE)
exposome_baseline$friends_satisfaction <- relevel(exposome_baseline$friends_satisfaction, ref = "6")

exposome_baseline$financial_satisfaction <- ifelse(
  exposome_baseline$n_4581_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_4581_0_0
)
exposome_baseline$financial_satisfaction <- factor(exposome_baseline$financial_satisfaction,
                                                   levels = c("6","5","4","3","2","1"), ordered = FALSE)
exposome_baseline$financial_satisfaction <- relevel(exposome_baseline$financial_satisfaction, ref = "6")

exposome_baseline$depressed_mood_freq <- ifelse(
  exposome_baseline$n_2050_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2050_0_0
)
exposome_baseline$depressed_mood_freq <- factor(exposome_baseline$depressed_mood_freq, ordered = FALSE)
exposome_baseline$depressed_mood_freq <- relevel(exposome_baseline$depressed_mood_freq, ref = "1")

exposome_baseline$unenthusiasm_freq <- ifelse(
  exposome_baseline$n_2060_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2060_0_0
)
exposome_baseline$unenthusiasm_freq <- factor(exposome_baseline$unenthusiasm_freq, ordered = FALSE)
exposome_baseline$unenthusiasm_freq <- relevel(exposome_baseline$unenthusiasm_freq, ref = "1")

exposome_baseline$tenseness_freq <- ifelse(
  exposome_baseline$n_2070_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2070_0_0
)
exposome_baseline$tenseness_freq <- factor(exposome_baseline$tenseness_freq, ordered = FALSE)
exposome_baseline$tenseness_freq <- relevel(exposome_baseline$tenseness_freq, ref = "1")

exposome_baseline$tiredness_freq <- ifelse(
  exposome_baseline$n_2080_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2080_0_0
)
exposome_baseline$tiredness_freq <- factor(exposome_baseline$tiredness_freq, ordered = FALSE)
exposome_baseline$tiredness_freq <- relevel(exposome_baseline$tiredness_freq, ref = "1")

exposome_baseline$depressed_whole_week <- ifelse(
  exposome_baseline$n_4598_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_4598_0_0
)
exposome_baseline$depressed_whole_week <- factor(exposome_baseline$depressed_whole_week, ordered = FALSE)
exposome_baseline$depressed_whole_week <- relevel(exposome_baseline$depressed_whole_week, ref = "0")

exposome_baseline$unenthusiastic_whole_week <- ifelse(
  exposome_baseline$n_4631_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_4631_0_0
)
exposome_baseline$unenthusiastic_whole_week <- factor(exposome_baseline$unenthusiastic_whole_week, ordered = FALSE)
exposome_baseline$unenthusiastic_whole_week <- relevel(exposome_baseline$unenthusiastic_whole_week, ref = "0")

exposome_baseline$manic <- ifelse(
  exposome_baseline$n_4642_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_4642_0_0
)
exposome_baseline$manic <- factor(exposome_baseline$manic, ordered = FALSE)
exposome_baseline$manic <- relevel(exposome_baseline$manic, ref = "0")

exposome_baseline$irritable <- ifelse(
  exposome_baseline$n_4653_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_4653_0_0
)
exposome_baseline$irritable <- factor(exposome_baseline$irritable, ordered = FALSE)
exposome_baseline$irritable <- relevel(exposome_baseline$irritable, ref = "0")

exposome_baseline$mobile_phone_weekly_usage <- ifelse(
  exposome_baseline$n_1120_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1120_0_0
)
exposome_baseline$mobile_phone_weekly_usage <- factor(exposome_baseline$mobile_phone_weekly_usage, ordered = FALSE)
exposome_baseline$mobile_phone_weekly_usage <- relevel(exposome_baseline$mobile_phone_weekly_usage, ref = "0")

exposome_baseline$speakerphone <- ifelse(
  exposome_baseline$n_1130_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1130_0_0
)
exposome_baseline$speakerphone <- factor(exposome_baseline$speakerphone, ordered = FALSE)
exposome_baseline$speakerphone <- relevel(exposome_baseline$speakerphone, ref = "0")

exposome_baseline$computer_games <- ifelse(
  exposome_baseline$n_2237_0_0 %in% c(-3),
  NA,
  exposome_baseline$n_2237_0_0
)
exposome_baseline$computer_games <- factor(exposome_baseline$computer_games, ordered = FALSE)
exposome_baseline$computer_games <- relevel(exposome_baseline$computer_games, ref = "0")

exposome_baseline$easy_wake <- ifelse(
  exposome_baseline$n_1170_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1170_0_0
)
exposome_baseline$easy_wake <- factor(exposome_baseline$easy_wake, ordered = FALSE)
exposome_baseline$easy_wake <- relevel(exposome_baseline$easy_wake, ref = "1")

exposome_baseline$chronotype <- ifelse(
  exposome_baseline$n_1180_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1180_0_0
)
exposome_baseline$chronotype <- factor( exposome_baseline$chronotype, ordered = FALSE)
exposome_baseline$chronotype <- relevel( exposome_baseline$chronotype, ref = "2")

exposome_baseline$nap <- ifelse(
  exposome_baseline$n_1190_0_0 %in% c(-3),
  NA,
  exposome_baseline$n_1190_0_0
)
exposome_baseline$nap <- factor(exposome_baseline$nap, ordered = FALSE)
exposome_baseline$nap <- relevel(exposome_baseline$nap, ref = "1")

exposome_baseline$sleep_difficulty <- ifelse(
  exposome_baseline$n_1200_0_0 %in% c(-3),
  NA,
  exposome_baseline$n_1200_0_0
)
exposome_baseline$sleep_difficulty <- factor( exposome_baseline$sleep_difficulty, ordered = FALSE)
exposome_baseline$sleep_difficulty <- relevel( exposome_baseline$sleep_difficulty, ref = "1")

exposome_baseline$snoring <- ifelse(
  exposome_baseline$n_1210_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1210_0_0
)
exposome_baseline$snoring <- factor(exposome_baseline$snoring, ordered = FALSE)
exposome_baseline$snoring <- relevel(exposome_baseline$snoring, ref = "2")

exposome_baseline$ever_smoked <- exposome_baseline$n_20160_0_0
exposome_baseline$ever_smoked <- factor(exposome_baseline$ever_smoked, ordered = FALSE)
exposome_baseline$ever_smoked <- relevel(exposome_baseline$ever_smoked, ref = "0")

exposome_baseline$pack_years_prop <- exposome_baseline$n_20162_0_0
exposome_baseline$pack_years_prop <- as.numeric(exposome_baseline$pack_years_prop)

exposome_baseline$pack_years <- exposome_baseline$n_20161_0_0
exposome_baseline$pack_years <- as.numeric(exposome_baseline$pack_years)

exposome_baseline$smoking_status <- ifelse(
  exposome_baseline$n_20116_0_0 %in% c(-3),
  NA,
  exposome_baseline$n_20116_0_0
)
exposome_baseline$smoking_status <- factor(exposome_baseline$smoking_status, ordered = FALSE)
exposome_baseline$smoking_status <- relevel(exposome_baseline$smoking_status, ref = "0")

exposome_baseline$tobacco <- ifelse(
  exposome_baseline$n_1239_0_0 %in% c(-3),
  NA,
  exposome_baseline$n_1239_0_0
)
exposome_baseline$tobacco <- factor(exposome_baseline$tobacco, 
                                    levels = c("0","2","1"), ordered = FALSE)
exposome_baseline$tobacco <- relevel(exposome_baseline$tobacco, ref = "0")

exposome_baseline$alcohol_freq <- ifelse(
  exposome_baseline$n_1558_0_0 %in% c(-3),
  NA,
  exposome_baseline$n_1558_0_0
)
exposome_baseline$alcohol_freq <- factor(exposome_baseline$alcohol_freq, 
                                         levels = c("6","5","4","3","2","1"), ordered = FALSE)
exposome_baseline$alcohol_freq <- relevel(exposome_baseline$alcohol_freq, ref = "6")

exposome_baseline$oily_fish <- ifelse(
  exposome_baseline$n_1329_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1329_0_0
)
exposome_baseline$oily_fish <- factor(exposome_baseline$oily_fish, ordered = FALSE)
exposome_baseline$oily_fish <- relevel(exposome_baseline$oily_fish, ref = "0")


exposome_baseline$non_oily_fish <- ifelse(
  exposome_baseline$n_1339_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1339_0_0
)
exposome_baseline$non_oily_fish <- factor(exposome_baseline$non_oily_fish, ordered = FALSE)
exposome_baseline$non_oily_fish <- relevel(exposome_baseline$non_oily_fish, ref = "0")


exposome_baseline$processed_meat <- ifelse(
  exposome_baseline$n_1349_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1349_0_0
)
exposome_baseline$processed_meat <- factor(exposome_baseline$processed_meat, ordered = FALSE)
exposome_baseline$processed_meat <- relevel(exposome_baseline$processed_meat, ref = "0")

exposome_baseline$poultry <- ifelse(
  exposome_baseline$n_1359_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1359_0_0
)
exposome_baseline$poultry <- factor(exposome_baseline$poultry, ordered = FALSE)
exposome_baseline$poultry <- relevel(exposome_baseline$poultry, ref = "0")

exposome_baseline$cheese <- ifelse(
  exposome_baseline$n_1408_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1408_0_0
)
exposome_baseline$cheese <- factor(exposome_baseline$cheese, ordered = FALSE)
exposome_baseline$cheese <- relevel(exposome_baseline$cheese, ref = "0")

exposome_baseline$salt <- ifelse(
  exposome_baseline$n_1478_0_0 %in% c(-3),
  NA,
  exposome_baseline$n_1478_0_0
)
exposome_baseline$salt <- factor(exposome_baseline$salt, ordered = FALSE)
exposome_baseline$salt <- relevel(exposome_baseline$salt, ref = "1")

exposome_baseline$tea <- ifelse(
  exposome_baseline$n_1488_0_0 == -10,
  0.5,
  ifelse(
    exposome_baseline$n_1488_0_0 %in% c(-1,-3),
    NA,
    exposome_baseline$n_1488_0_0
  )
)
exposome_baseline$tea <- as.numeric(exposome_baseline$tea)

exposome_baseline$coffee <- ifelse(
  exposome_baseline$n_1498_0_0 == -10,
  0.5,
  ifelse(
    exposome_baseline$n_1498_0_0 %in% c(-1,-3),
    NA,
    exposome_baseline$n_1498_0_0
  )
)
exposome_baseline$coffee <- as.numeric(exposome_baseline$coffee)

exposome_baseline$water <- ifelse(
  exposome_baseline$n_1528_0_0 == -10,
  0.5,
  ifelse(
    exposome_baseline$n_1528_0_0 %in% c(-1,-3),
    NA,
    exposome_baseline$n_1528_0_0
  )
)
exposome_baseline$water <- as.numeric(exposome_baseline$water)

exposome_baseline$diet_change_5yrs <- ifelse(
  exposome_baseline$n_1538_0_0 %in% c(-3),
  NA,
  exposome_baseline$n_1538_0_0
)
exposome_baseline$diet_change_5yrs <- factor(exposome_baseline$diet_change_5yrs, ordered = FALSE)
exposome_baseline$diet_change_5yrs <- relevel(exposome_baseline$diet_change_5yrs, ref = "0")

exposome_baseline$diet_variation <- ifelse(
  exposome_baseline$n_1548_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1548_0_0
)
exposome_baseline$diet_variation <- factor(exposome_baseline$diet_variation, ordered = FALSE)
exposome_baseline$diet_variation <- relevel(exposome_baseline$diet_variation, ref = "1")

exposome_baseline$summer_outdoors_time <- ifelse(
  exposome_baseline$n_1050_0_0 == -10,
  0.5,
  ifelse(
    exposome_baseline$n_1050_0_0 %in% c(-1,-3),
    NA,
    exposome_baseline$n_1050_0_0
  )
)
exposome_baseline$summer_outdoors_time <- as.numeric(exposome_baseline$summer_outdoors_time)

exposome_baseline$winter_outdoors_time <- ifelse(
  exposome_baseline$n_1060_0_0 == -10,
  0.5,
  ifelse(
    exposome_baseline$n_1060_0_0 %in% c(-1,-3),
    NA,
    exposome_baseline$n_1060_0_0
  )
)
exposome_baseline$winter_outdoors_time <- as.numeric(exposome_baseline$winter_outdoors_time)

exposome_baseline$skin_tan_ease <- ifelse(
  exposome_baseline$n_1727_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1727_0_0
)
exposome_baseline$skin_tan_ease <- factor(exposome_baseline$skin_tan_ease, ordered = FALSE)
exposome_baseline$skin_tan_ease <- relevel(exposome_baseline$skin_tan_ease, ref = "2")

exposome_baseline$childhood_sunburn_number <- ifelse(
  exposome_baseline$n_1737_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_1737_0_0
)
exposome_baseline$childhood_sunburn_number <- as.numeric(exposome_baseline$childhood_sunburn_number)

exposome_baseline$sun_protection_use <- ifelse(
  exposome_baseline$n_2267_0_0 %in% c(-1,-3),
  NA,
  exposome_baseline$n_2267_0_0
)
exposome_baseline$sun_protection_use <- factor(exposome_baseline$sun_protection_use, ordered = FALSE)
exposome_baseline$sun_protection_use <- relevel(exposome_baseline$sun_protection_use, ref = "1")

exposome_baseline$solarium_freq <- ifelse(
  exposome_baseline$n_2277_0_0 == -10,
  0.5,
  ifelse(
    exposome_baseline$n_2277_0_0 %in% c(-1,-3),
    NA,
    exposome_baseline$n_2277_0_0
  )
)
exposome_baseline$solarium_freq <- as.numeric(exposome_baseline$solarium_freq)

exposome_baseline$same_sex_intercourse <- ifelse(
  exposome_baseline$n_2159_0_0 %in% c(-3),
  NA,
  exposome_baseline$n_2159_0_0
)
exposome_baseline$same_sex_intercourse <- factor(exposome_baseline$same_sex_intercourse, ordered = FALSE)
exposome_baseline$same_sex_intercourse <- relevel(exposome_baseline$same_sex_intercourse, ref = "0")

exposome_baseline$IPAQ_activity_group <- exposome_baseline$n_22032_0_0
exposome_baseline$IPAQ_activity_group <- factor(exposome_baseline$IPAQ_activity_group, ordered = FALSE)
exposome_baseline$IPAQ_activity_group <- relevel(exposome_baseline$IPAQ_activity_group, ref = "0")

exposome_baseline$close_to_major_road <- exposome_baseline$n_24014_0_0
exposome_baseline$close_to_major_road <- factor(exposome_baseline$close_to_major_road, ordered = FALSE)
exposome_baseline$close_to_major_road <- relevel(exposome_baseline$close_to_major_road, ref = "0")

exposome_baseline$inverse_distance_nearest_major_road <- exposome_baseline$n_24012_0_0
exposome_baseline$inverse_distance_nearest_major_road <- as.numeric(exposome_baseline$inverse_distance_nearest_major_road)

exposome_baseline$inverse_distance_nearest_road <- exposome_baseline$n_24010_0_0
exposome_baseline$inverse_distance_nearest_road <- as.numeric(exposome_baseline$inverse_distance_nearest_road)

exposome_baseline$NO2_2005 <- exposome_baseline$n_24016_0_0
exposome_baseline$NO2_2005 <- as.numeric(exposome_baseline$NO2_2005)

exposome_baseline$NO2_2006 <- exposome_baseline$n_24017_0_0
exposome_baseline$NO2_2006 <- as.numeric(exposome_baseline$NO2_2006)

exposome_baseline$NO2_2007 <- exposome_baseline$n_24018_0_0
exposome_baseline$NO2_2007 <- as.numeric(exposome_baseline$NO2_2007 )

exposome_baseline$NO2_2010 <- exposome_baseline$n_24003_0_0
exposome_baseline$NO2_2010 <- as.numeric(exposome_baseline$NO2_2010)

exposome_baseline$NO_2010 <- exposome_baseline$n_24004_0_0
exposome_baseline$NO_2010 <- as.numeric(exposome_baseline$NO_2010 )

exposome_baseline$PM10_2007 <- exposome_baseline$n_24019_0_0
exposome_baseline$PM10_2007 <- as.numeric(exposome_baseline$PM10_2007 )

exposome_baseline$PM10_2010 <- exposome_baseline$n_24005_0_0
exposome_baseline$PM10_2010 <- as.numeric(exposome_baseline$PM10_2010)

exposome_baseline$PM2.5_absorbance_2010 <- exposome_baseline$n_24007_0_0
exposome_baseline$PM2.5_absorbance_2010 <- as.numeric(exposome_baseline$PM2.5_absorbance_2010 )

exposome_baseline$PM2.5_2010 <- exposome_baseline$n_24006_0_0
exposome_baseline$PM2.5_2010 <- as.numeric(exposome_baseline$PM2.5_2010 )

exposome_baseline$PM2.5_to_10_2010 <- exposome_baseline$n_24008_0_0
exposome_baseline$PM2.5_to_10_2010 <- as.numeric(exposome_baseline$PM2.5_to_10_2010 )

exposome_baseline$road_length_sum_100m <- exposome_baseline$n_24015_0_0
exposome_baseline$road_length_sum_100m <- as.numeric(exposome_baseline$road_length_sum_100m )

exposome_baseline$traffic_load_major_roads <- exposome_baseline$n_24013_0_0
exposome_baseline$traffic_load_major_roads <- as.numeric(exposome_baseline$traffic_load_major_roads )

exposome_baseline$traffic_intensity_nearest_major_road <- exposome_baseline$n_24011_0_0
exposome_baseline$traffic_intensity_nearest_major_road <- as.numeric(exposome_baseline$traffic_intensity_nearest_major_road )

exposome_baseline$traffic_intensity_nearest_road <- exposome_baseline$n_24009_0_0
exposome_baseline$traffic_intensity_nearest_road <- as.numeric(exposome_baseline$traffic_intensity_nearest_road )

exposome_baseline$sound_average_16hr <- exposome_baseline$n_24023_0_0
exposome_baseline$sound_average_16hr <- as.numeric(exposome_baseline$sound_average_16hr )

exposome_baseline$sound_average_24hr <- exposome_baseline$n_24024_0_0
exposome_baseline$sound_average_24hr <- as.numeric(exposome_baseline$sound_average_24hr )

exposome_baseline$daytime_sound_average <- exposome_baseline$n_24020_0_0
exposome_baseline$daytime_sound_average <- as.numeric(exposome_baseline$daytime_sound_average )

exposome_baseline$evening_sound_average <- exposome_baseline$n_24021_0_0
exposome_baseline$evening_sound_average <- as.numeric(exposome_baseline$evening_sound_average )

exposome_baseline$night_sound_average <- exposome_baseline$n_24022_0_0
exposome_baseline$night_sound_average <- as.numeric(exposome_baseline$night_sound_average )

exposome_baseline$natural_environment_buffer_1000m <- exposome_baseline$n_24506_0_0
exposome_baseline$natural_environment_buffer_1000m <- as.numeric(exposome_baseline$natural_environment_buffer_1000m )

exposome_baseline$natural_environment_buffer_300m <- exposome_baseline$n_24507_0_0
exposome_baseline$natural_environment_buffer_300m <- as.numeric(exposome_baseline$natural_environment_buffer_300m )

exposome_baseline$greenspace_buffer_1000m <- exposome_baseline$n_24500_0_0
exposome_baseline$greenspace_buffer_1000m <- as.numeric(exposome_baseline$greenspace_buffer_1000m)

exposome_baseline$greenspace_buffer_300m <- exposome_baseline$n_24503_0_0
exposome_baseline$greenspace_buffer_300m <- as.numeric(exposome_baseline$greenspace_buffer_300m )

exposome_baseline$domestic_garden_buffer_1000m <- exposome_baseline$n_24501_0_0
exposome_baseline$domestic_garden_buffer_1000m <- as.numeric(exposome_baseline$domestic_garden_buffer_1000m )

exposome_baseline$domestic_garden_buffer_300m <- exposome_baseline$n_24504_0_0
exposome_baseline$domestic_garden_buffer_300m <- as.numeric(exposome_baseline$domestic_garden_buffer_300m )

exposome_baseline$water_buffer_1000m <- exposome_baseline$n_24502_0_0
exposome_baseline$water_buffer_1000m <- as.numeric(exposome_baseline$water_buffer_1000m )

exposome_baseline$water_buffer_300m <- exposome_baseline$n_24505_0_0
exposome_baseline$water_buffer_300m <- as.numeric(exposome_baseline$water_buffer_300m )

exposome_baseline$distance_to_coast <- exposome_baseline$n_24508_0_0
exposome_baseline$distance_to_coast <- as.numeric(exposome_baseline$distance_to_coast )

exposome_baseline$population_density <- exposome_baseline$n_20118_0_0
exposome_baseline$population_density <- as.numeric(exposome_baseline$population_density )


## multi-column baseline data
exposome_baseline_6160 <- exposome_baseline[, grep("^n_6160", names(exposome_baseline))]
exposome_baseline_6160 <- lapply(exposome_baseline_6160, function(x) {
  x[x == -7] <- 0
  x[x == -3] <- NA
  return(x)
})
exposome_baseline_6160 <- as.data.frame(exposome_baseline_6160)
exposome_baseline$gym <- apply(exposome_baseline_6160[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$gym <- recode_factor(exposome_baseline$gym, "0" = "No", "1" = "Yes")
exposome_baseline$pub <- apply(exposome_baseline_6160[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$pub <- recode_factor(exposome_baseline$pub, "0" = "No", "1" = "Yes")
exposome_baseline$religious_group <- apply(exposome_baseline_6160[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$religious_group <- recode_factor(exposome_baseline$religious_group, "0" = "No", "1" = "Yes")
exposome_baseline$adult_education <- apply(exposome_baseline_6160[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$adult_education <- recode_factor(exposome_baseline$adult_education, "0" = "No", "1" = "Yes")
exposome_baseline$other_group_activity <- apply(exposome_baseline_6160[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$other_group_activity <- recode_factor(exposome_baseline$other_group_activity, "0" = "No", "1" = "Yes")


exposome_baseline_6139 <- exposome_baseline[, grep("^n_6139", names(exposome_baseline))]
exposome_baseline_6139 <- lapply(exposome_baseline_6139, function(x) {
  x[x == -7] <- 0
  x[x %in% c(-1, -3)] <- NA
  return(x)
})
exposome_baseline_6139 <- as.data.frame(exposome_baseline_6139)
exposome_baseline$gas_hob_heat <- apply(exposome_baseline_6139[, 1:3], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$gas_hob_heat <- recode_factor(exposome_baseline$gas_hob_heat, "0" = "No", "1" = "Yes")
exposome_baseline$gas_fire_heat <- apply(exposome_baseline_6139[, 1:3], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$gas_fire_heat <- recode_factor(exposome_baseline$gas_fire_heat, "0" = "No", "1" = "Yes")
exposome_baseline$open_fire_heat <- apply(exposome_baseline_6139[, 1:3], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$open_fire_heat <- recode_factor(exposome_baseline$open_fire_heat, "0" = "No", "1" = "Yes")


exposome_baseline_6140 <- exposome_baseline[, grep("^n_6140", names(exposome_baseline))]
exposome_baseline_6140 <- lapply(exposome_baseline_6140, function(x) {
  x[x == -7] <- 0
  x[x %in% c(-1, -3)] <- NA
  return(x)
})
exposome_baseline_6140 <- as.data.frame(exposome_baseline_6140)
exposome_baseline$gas_central_heat <- apply(exposome_baseline_6140[, 1:3], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$gas_central_heat  <- recode_factor(exposome_baseline$gas_central_heat, "0" = "No", "1" = "Yes")
exposome_baseline$electric_storage_heat <- apply(exposome_baseline_6140[, 1:3], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$electric_storage_heat <- recode_factor(exposome_baseline$electric_storage_heat, "0" = "No", "1" = "Yes")
exposome_baseline$oil_central_heat <- apply(exposome_baseline_6140[, 1:3], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$oil_central_heat <- recode_factor(exposome_baseline$oil_central_heat, "0" = "No", "1" = "Yes")
exposome_baseline$portable_gas_heat <- apply(exposome_baseline_6140[, 1:3], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$portable_gas_heat <- recode_factor(exposome_baseline$portable_gas_heat, "0" = "No", "1" = "Yes")
exposome_baseline$solid_fuel_heat <- apply(exposome_baseline_6140[, 1:3], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$solid_fuel_heat <- recode_factor(exposome_baseline$solid_fuel_heat, "0" = "No", "1" = "Yes")
exposome_baseline$open_fire_no_central_heat <- apply(exposome_baseline_6140[, 1:3], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 6, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$open_fire_no_central_heat <- recode_factor(exposome_baseline$open_fire_no_central_heat, "0" = "No", "1" = "Yes")


exposome_baseline_6141 <- exposome_baseline[, grep("^n_6141", names(exposome_baseline))]
exposome_baseline_6141 <- lapply(exposome_baseline_6141, function(x) {
  x[x == -3] <- NA
  return(x)
})
exposome_baseline_6141 <- as.data.frame(exposome_baseline_6141)
exposome_baseline$hshld_partner <- apply(exposome_baseline_6141[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$hshld_partner <- recode_factor(exposome_baseline$hshld_partner, "0" = "No", "1" = "Yes")
exposome_baseline$hshld_children <- apply(exposome_baseline_6141[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$hshld_children <- recode_factor(exposome_baseline$hshld_children, "0" = "No", "1" = "Yes")
exposome_baseline$hshld_siblings <- apply(exposome_baseline_6141[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$hshld_siblings <- recode_factor(exposome_baseline$hshld_siblings, "0" = "No", "1" = "Yes")
exposome_baseline$hshld_parents <- apply(exposome_baseline_6141[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$hshld_parents <- recode_factor(exposome_baseline$hshld_parents, "0" = "No", "1" = "Yes")
exposome_baseline$hshld_grandparent <- apply(exposome_baseline_6141[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$hshld_grandparent <- recode_factor(exposome_baseline$hshld_grandparent, "0" = "No", "1" = "Yes")
exposome_baseline$hshld_grandchild <- apply(exposome_baseline_6141[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 6, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$hshld_grandchild <- recode_factor(exposome_baseline$hshld_grandchild, "0" = "No", "1" = "Yes")
exposome_baseline$hshld_other_related <- apply(exposome_baseline_6141[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 7, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$hshld_other_related <- recode_factor(exposome_baseline$hshld_other_related, "0" = "No", "1" = "Yes")
exposome_baseline$hshld_other_unrelated <- apply(exposome_baseline_6141[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 8, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$hshld_other_unrelated <- recode_factor(exposome_baseline$hshld_other_unrelated, "0" = "No", "1" = "Yes")


exposome_baseline_6142 <- exposome_baseline[, grep("^n_6142", names(exposome_baseline))]
exposome_baseline_6142 <- lapply(exposome_baseline_6142, function(x) {
  x[x == -7] <- 0
  x[x == -3] <- NA
  return(x)
})
exposome_baseline_6142 <- as.data.frame(exposome_baseline_6142)
exposome_baseline$employed <- apply(exposome_baseline_6142[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$employed <- recode_factor(exposome_baseline$employed, "0" = "No", "1" = "Yes")
exposome_baseline$retired <- apply(exposome_baseline_6142[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$retired <- recode_factor(exposome_baseline$retired, "0" = "No", "1" = "Yes")
exposome_baseline$home_maker <- apply(exposome_baseline_6142[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$home_maker <- recode_factor(exposome_baseline$home_maker, "0" = "No", "1" = "Yes")
exposome_baseline$unemployed_disability <- apply(exposome_baseline_6142[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$unemployed_disability <- recode_factor(exposome_baseline$unemployed_disability, "0" = "No", "1" = "Yes")
exposome_baseline$unemployed <- apply(exposome_baseline_6142[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$unemployed <- recode_factor(exposome_baseline$unemployed, "0" = "No", "1" = "Yes")
exposome_baseline$volunteer <- apply(exposome_baseline_6142[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 6, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$volunteer <- recode_factor(exposome_baseline$volunteer, "0" = "No", "1" = "Yes")
exposome_baseline$student <- apply(exposome_baseline_6142[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 7, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$student <- recode_factor(exposome_baseline$student, "0" = "No", "1" = "Yes")


exposome_baseline_6155 <- exposome_baseline[, grep("^n_6155", names(exposome_baseline))]
exposome_baseline_6155 <- lapply(exposome_baseline_6155, function(x) {
  x[x == -7] <- 0
  x[x == -3] <- NA
  return(x)
})
exposome_baseline_6155 <- as.data.frame(exposome_baseline_6155)
exposome_baseline$vitamin_A_supplements <- apply(exposome_baseline_6155[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$vitamin_A_supplements <- recode_factor(exposome_baseline$vitamin_A_supplements, "0" = "No", "1" = "Yes")
exposome_baseline$vitamin_B_supplements <- apply(exposome_baseline_6155[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$vitamin_B_supplements <- recode_factor(exposome_baseline$vitamin_B_supplements, "0" = "No", "1" = "Yes")
exposome_baseline$vitamin_C_supplements <- apply(exposome_baseline_6155[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$vitamin_C_supplements <- recode_factor(exposome_baseline$vitamin_C_supplements, "0" = "No", "1" = "Yes")
exposome_baseline$vitamin_D_supplements <- apply(exposome_baseline_6155[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$vitamin_D_supplements <- recode_factor(exposome_baseline$vitamin_D_supplements, "0" = "No", "1" = "Yes")
exposome_baseline$vitamin_E_supplements <- apply(exposome_baseline_6155[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$vitamin_E_supplements <- recode_factor(exposome_baseline$vitamin_E_supplements, "0" = "No", "1" = "Yes")
exposome_baseline$folate_supplements <- apply(exposome_baseline_6155[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 6, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$folate_supplements <- recode_factor(exposome_baseline$folate_supplements, "0" = "No", "1" = "Yes")
exposome_baseline$multivitamin_supplements <- apply(exposome_baseline_6155[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 7, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$multivitamin_supplements <- recode_factor(exposome_baseline$multivitamin_supplements, "0" = "No", "1" = "Yes")


exposome_baseline_6179 <- exposome_baseline[, grep("^n_6179", names(exposome_baseline))]
exposome_baseline_6179 <- lapply(exposome_baseline_6179, function(x) {
  x[x == -7] <- 0
  x[x == -3] <- NA
  return(x)
})
exposome_baseline_6179 <- as.data.frame(exposome_baseline_6179)
exposome_baseline$fish_oil_supplements <- apply(exposome_baseline_6179[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$fish_oil_supplements <- recode_factor(exposome_baseline$fish_oil_supplements, "0" = "No", "1" = "Yes")
exposome_baseline$glucosamine_supplements <- apply(exposome_baseline_6179[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$glucosamine_supplements <- recode_factor(exposome_baseline$glucosamine_supplements, "0" = "No", "1" = "Yes")
exposome_baseline$calcium_supplements <- apply(exposome_baseline_6179[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$calcium_supplements <- recode_factor(exposome_baseline$calcium_supplements, "0" = "No", "1" = "Yes")
exposome_baseline$zinc_supplements <- apply(exposome_baseline_6179[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$zinc_supplements <- recode_factor(exposome_baseline$zinc_supplements, "0" = "No", "1" = "Yes")
exposome_baseline$iron_supplements <- apply(exposome_baseline_6179[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$iron_supplements <- recode_factor(exposome_baseline$iron_supplements, "0" = "No", "1" = "Yes")
exposome_baseline$selenium_supplements <- apply(exposome_baseline_6179[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 6, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$selenium_supplements <- recode_factor(exposome_baseline$selenium_supplements, "0" = "No", "1" = "Yes")


exposome_baseline_6147 <- exposome_baseline[, grep("^n_6147", names(exposome_baseline))]
exposome_baseline_6147 <- lapply(exposome_baseline_6147, function(x) {
  x[x %in% c(-1, -3)] <- NA
  return(x)
})
exposome_baseline_6147 <- as.data.frame(exposome_baseline_6147)
exposome_baseline$glasses_myopia <- apply(exposome_baseline_6147[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$glasses_myopia <- recode_factor(exposome_baseline$glasses_myopia, "0" = "No", "1" = "Yes")
exposome_baseline$glasses_hypermetropia <- apply(exposome_baseline_6147[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$glasses_hypermetropia <- recode_factor(exposome_baseline$glasses_hypermetropia, "0" = "No", "1" = "Yes")
exposome_baseline$glasses_presbyopia <- apply(exposome_baseline_6147[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$glasses_presbyopia <- recode_factor(exposome_baseline$glasses_presbyopia, "0" = "No", "1" = "Yes")
exposome_baseline$glasses_astigmatism <- apply(exposome_baseline_6147[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$glasses_astigmatism <- recode_factor(exposome_baseline$glasses_astigmatism, "0" = "No", "1" = "Yes")
exposome_baseline$glasses_strabismus <- apply(exposome_baseline_6147[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$glasses_strabismus <- recode_factor(exposome_baseline$glasses_strabismus, "0" = "No", "1" = "Yes")
exposome_baseline$glasses_amblyopia <- apply(exposome_baseline_6147[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 6, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$glasses_amblyopia <- recode_factor(exposome_baseline$glasses_amblyopia, "0" = "No", "1" = "Yes")
exposome_baseline$glasses_other <- apply(exposome_baseline_6147[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 7, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$glasses_other <- recode_factor(exposome_baseline$glasses_other, "0" = "No", "1" = "Yes")


exposome_baseline_6148 <- exposome_baseline[, grep("^n_6148", names(exposome_baseline))]
exposome_baseline_6148 <- lapply(exposome_baseline_6148, function(x) {
  x[x == -7] <- 0
  x[x %in% c(-1, -3)] <- NA
  return(x)
})
exposome_baseline_6148 <- as.data.frame(exposome_baseline_6148)
exposome_baseline$diabetes_eye <- apply(exposome_baseline_6148[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$diabetes_eye <- recode_factor(exposome_baseline$diabetes_eye, "0" = "No", "1" = "Yes")
exposome_baseline$glaucoma <- apply(exposome_baseline_6148[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$glaucoma <- recode_factor(exposome_baseline$glaucoma, "0" = "No", "1" = "Yes")
exposome_baseline$trauma_vision_loss <- apply(exposome_baseline_6148[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$trauma_vision_loss <- recode_factor(exposome_baseline$trauma_vision_loss, "0" = "No", "1" = "Yes")
exposome_baseline$cataract <- apply(exposome_baseline_6148[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$cataract <- recode_factor(exposome_baseline$cataract, "0" = "No", "1" = "Yes")
exposome_baseline$macular_degeneration <- apply(exposome_baseline_6148[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$macular_degeneration <- recode_factor(exposome_baseline$macular_degeneration, "0" = "No", "1" = "Yes")
exposome_baseline$other_serious_eye_condition <- apply(exposome_baseline_6148[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 6, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$other_serious_eye_condition <- recode_factor(exposome_baseline$other_serious_eye_condition, "0" = "No", "1" = "Yes")


exposome_baseline_6149 <- exposome_baseline[, grep("^n_6149", names(exposome_baseline))]
exposome_baseline_6149 <- lapply(exposome_baseline_6149, function(x) {
  x[x == -7] <- 0
  x[x == -3] <- NA
  return(x)
})
exposome_baseline_6149 <- as.data.frame(exposome_baseline_6149)
exposome_baseline$mouth_ulcers <- apply(exposome_baseline_6149[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$mouth_ulcers <- recode_factor(exposome_baseline$mouth_ulcers, "0" = "No", "1" = "Yes")
exposome_baseline$painful_gums <- apply(exposome_baseline_6149[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$painful_gums <- recode_factor(exposome_baseline$painful_gums, "0" = "No", "1" = "Yes")
exposome_baseline$bleeding_gums <- apply(exposome_baseline_6149[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$bleeding_gums <- recode_factor(exposome_baseline$bleeding_gums, "0" = "No", "1" = "Yes")
exposome_baseline$loose_teeth <- apply(exposome_baseline_6149[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$loose_teeth <- recode_factor(exposome_baseline$loose_teeth, "0" = "No", "1" = "Yes")
exposome_baseline$toothache <- apply(exposome_baseline_6149[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$toothache <- recode_factor(exposome_baseline$toothache, "0" = "No", "1" = "Yes")
exposome_baseline$dentures <- apply(exposome_baseline_6149[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 6, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$dentures <- recode_factor(exposome_baseline$dentures, "0" = "No", "1" = "Yes")


exposome_baseline_6150 <- exposome_baseline[, grep("^n_6150", names(exposome_baseline))]
exposome_baseline_6150 <- lapply(exposome_baseline_6150, function(x) {
  x[x == -7] <- 0
  x[x == -3] <- NA
  return(x)
})
exposome_baseline_6150 <- as.data.frame(exposome_baseline_6150)
exposome_baseline$heart_attack_diagnosis <- apply(exposome_baseline_6150[, 1:4], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$heart_attack_diagnosis <- recode_factor(exposome_baseline$heart_attack_diagnosis, "0" = "No", "1" = "Yes")
exposome_baseline$angina_diagnosis <- apply(exposome_baseline_6150[, 1:4], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$angina_diagnosis <- recode_factor(exposome_baseline$angina_diagnosis, "0" = "No", "1" = "Yes")
exposome_baseline$stroke_diagnosis <- apply(exposome_baseline_6150[, 1:4], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$stroke_diagnosis <- recode_factor(exposome_baseline$stroke_diagnosis, "0" = "No", "1" = "Yes")
exposome_baseline$high_blood_pressure_diagnosis <- apply(exposome_baseline_6150[, 1:4], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$high_blood_pressure_diagnosis <- recode_factor(exposome_baseline$high_blood_pressure_diagnosis, "0" = "No", "1" = "Yes")


exposome_baseline_6162 <- exposome_baseline[, grep("^n_6162", names(exposome_baseline))]
exposome_baseline_6162 <- lapply(exposome_baseline_6162, function(x) {
  x[x == -7] <- 0
  x[x == -3] <- NA
  return(x)
})
exposome_baseline_6162 <- as.data.frame(exposome_baseline_6162)
exposome_baseline$car_transport_4wks <- apply(exposome_baseline_6162[, 1:4], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$car_transport_4wks <- recode_factor(exposome_baseline$car_transport_4wks, "0" = "No", "1" = "Yes")
exposome_baseline$walk_transport_4wks <- apply(exposome_baseline_6162[, 1:4], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$walk_transport_4wks <- recode_factor(exposome_baseline$walk_transport_4wks, "0" = "No", "1" = "Yes")
exposome_baseline$public_transport_4wks <- apply(exposome_baseline_6162[, 1:4], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$public_transport_4wks <- recode_factor(exposome_baseline$public_transport_4wks, "0" = "No", "1" = "Yes")
exposome_baseline$cycle_transport_4wks <- apply(exposome_baseline_6162[, 1:4], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$cycle_transport_4wks <- recode_factor(exposome_baseline$cycle_transport_4wks, "0" = "No", "1" = "Yes")


exposome_baseline_6145 <- lapply(n_6145, function(x) {
  x[x == -7] <- 0
  x[x == -3] <- NA
  return(x)
})
exposome_baseline_6145 <- as.data.frame(exposome_baseline_6145)
exposome_baseline$self_illness_injury_assault <- apply(exposome_baseline_6145[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$self_illness_injury_assault <- recode_factor(exposome_baseline$self_illness_injury_assault, "0" = "No", "1" = "Yes")
exposome_baseline$relative_illness_injury_assault <- apply(exposome_baseline_6145[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$relative_illness_injury_assault <- recode_factor(exposome_baseline$relative_illness_injury_assault, "0" = "No", "1" = "Yes")
exposome_baseline$death_relative <- apply(exposome_baseline_6145[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$death_relative <- recode_factor(exposome_baseline$death_relative, "0" = "No", "1" = "Yes")
exposome_baseline$death_partner <- apply(exposome_baseline_6145[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$death_partner <- recode_factor(exposome_baseline$death_partner, "0" = "No", "1" = "Yes")
exposome_baseline$divorce <- apply(exposome_baseline_6145[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$divorce <- recode_factor(exposome_baseline$divorce, "0" = "No", "1" = "Yes")
exposome_baseline$financial_difficulty <- apply(exposome_baseline_6145[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 6, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
exposome_baseline$financial_difficulty <- recode_factor(exposome_baseline$financial_difficulty, "0" = "No", "1" = "Yes")

exposome_baseline_processed <- exposome_baseline[, c(1,189:389)]
save(exposome_baseline_processed, file = "~/exposome_baseline_processed_20250627.RData")


# supplementary data recoding
library(Hmisc)
library(dplyr)
load("/Users/anchor/Desktop/环境暴露与骨关节炎/流行病学/data_recode/exposome_sup_baseline.RData")
dat <- as.data.frame(dat)

# turn all "Do not know/Prefer not to answer" to NA
dat[] <- lapply(dat, function(x) {
  if (is.factor(x)) x <- as.character(x)
  x[x %in% c(-1, -3, "-1", "-3")] <- NA
  return(x)
})


# data cleaning
dat_6146 <- dat[, grep("^n_6146", names(dat))]
dat_6146 <- lapply(dat_6146, function(x) {
  x[x == -7] <- 0
  x[x == -3] <- NA
  return(x)
})
dat_6146 <- as.data.frame(dat_6146)
dat$attendance_allowance <- apply(dat_6146[, 1:3], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$attendance_allowance <- recode_factor(dat$attendance_allowance, "0" = "No", "1" = "Yes")
dat$disability_allowance <- apply(dat_6146[, 1:3], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$disability_allowance <- recode_factor(dat$disability_allowance, "0" = "No", "1" = "Yes")
dat$blue_badge <- apply(dat_6146[, 1:3], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$blue_badge <- recode_factor(dat$blue_badge, "0" = "No", "1" = "Yes")


dat$hshld_vehicles <- dat$n_728_0_0
dat$hshld_vehicles <- factor(dat$hshld_vehicles, ordered = FALSE)
dat$hshld_vehicles <- relevel(dat$hshld_vehicles, ref = "1")


dat_6138 <- dat[, grep("^n_6138", names(dat))]
dat_6138 <- lapply(dat_6138, function(x) {
  x[x == -3] <- NA
  return(x)
})
dat_6138 <- as.data.frame(dat_6138)
dat$education_college <- apply(dat_6138[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$education_college <- recode_factor(dat$education_college, "0" = "No", "1" = "Yes")
dat$education_A_levels <- apply(dat_6138[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$education_A_levels <- recode_factor(dat$education_A_levels, "0" = "No", "1" = "Yes")
dat$education_O_levels <- apply(dat_6138[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$education_O_levels <- recode_factor(dat$education_O_levels, "0" = "No", "1" = "Yes")
dat$education_CSEs <- apply(dat_6138[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$education_CSEs <- recode_factor(dat$education_CSEs, "0" = "No", "1" = "Yes")
dat$education_NVQ <- apply(dat_6138[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$education_NVQ <- recode_factor(dat$education_NVQ, "0" = "No", "1" = "Yes")
dat$education_other_professional <- apply(dat_6138[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 6, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$education_other_professional <- recode_factor(dat$education_other_professional, "0" = "No", "1" = "Yes")
dat$education_none <- apply(dat_6138[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 7, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$education_none <- recode_factor(dat$education_none, "0" = "No", "1" = "Yes")


dat$employment_hours <- dat$n_767_0_0
dat$employment_hours <- as.numeric(dat$employment_hours)


dat$employment_standing <- dat$n_806_0_0
dat$employment_standing <- factor(dat$employment_standing, ordered = FALSE)
dat$employment_standing <- relevel(dat$employment_standing, ref = "1")

dat$employment_heavy_manual <- dat$n_816_0_0
dat$employment_heavy_manual <- factor(dat$employment_heavy_manual, ordered = FALSE)
dat$employment_heavy_manual <- relevel(dat$employment_heavy_manual, ref = "1")


dat$ethnicity <- dat$n_21000_0_0
dat$ethnicity <- factor(dat$ethnicity, ordered = FALSE)
dat$ethnicity <- relevel(dat$ethnicity, ref = "1001")


dat$recruitment_age <- dat$n_21022_0_0
dat$recruitment_age <- as.numeric(dat$recruitment_age)


dat$birth_year <- dat$n_34_0_0
dat$birth_year <- as.numeric(dat$birth_year)


dat$sex <- dat$n_31_0_0
dat$sex <- factor(dat$sex, ordered = FALSE)
dat$sex <- relevel(dat$sex, ref = "0")


dat$recruitment_centre <- dat$n_54_0_0
dat$recruitment_centre <- as.factor(dat$recruitment_centre)
dat$recruitment_centre <- relevel(dat$recruitment_centre, ref = "11010")


dat$recruitment_date <- dat$s_53_0_0
dat$recruitment_date <- as.numeric(dat$recruitment_date)


dat_20107 <- dat[, grep("^n_20107", names(dat))]
dat$father_alzheimers <- apply(dat_20107[, 1:10], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 10, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$father_alzheimers <- recode_factor(dat$father_alzheimers, "0" = "No", "1" = "Yes")
dat$father_severe_depression <- apply(dat_20107[, 1:10], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 12, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$father_severe_depression <- recode_factor(dat$father_severe_depression, "0" = "No", "1" = "Yes")
dat$father_parkinsons <- apply(dat_20107[, 1:10], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 11, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$father_parkinsons <- recode_factor(dat$father_parkinsons, "0" = "No", "1" = "Yes")
dat$father_diabetes <- apply(dat_20107[, 1:10], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 9, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$father_diabetes <- recode_factor(dat$father_diabetes, "0" = "No", "1" = "Yes")
dat$father_high_blood_pressure <- apply(dat_20107[, 1:10], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 8, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$father_high_blood_pressure <- recode_factor(dat$father_high_blood_pressure, "0" = "No", "1" = "Yes")
dat$father_bronchitis_emphysema <- apply(dat_20107[, 1:10], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 6, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$father_bronchitis_emphysema <- recode_factor(dat$father_bronchitis_emphysema, "0" = "No", "1" = "Yes")
dat$father_prostate_cancer <- apply(dat_20107[, 1:10], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 13, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$father_prostate_cancer <- recode_factor(dat$father_prostate_cancer, "0" = "No", "1" = "Yes")
dat$father_bowel_cancer <- apply(dat_20107[, 1:10], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$father_bowel_cancer <- recode_factor(dat$father_bowel_cancer, "0" = "No", "1" = "Yes")
dat$father_lung_cancer <- apply(dat_20107[, 1:10], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$father_lung_cancer <- recode_factor(dat$father_lung_cancer, "0" = "No", "1" = "Yes")
dat$father_stroke <- apply(dat_20107[, 1:10], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$father_stroke <- recode_factor(dat$father_stroke, "0" = "No", "1" = "Yes")
dat$father_heart_disease <- apply(dat_20107[, 1:10], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$father_heart_disease <- recode_factor(dat$father_heart_disease, "0" = "No", "1" = "Yes")


dat_20110 <- dat[, grep("^n_20110", names(dat))]
dat$mother_alzheimers <- apply(dat_20110[, 1:11], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 10, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$mother_alzheimers <- recode_factor(dat$mother_alzheimers, "0" = "No", "1" = "Yes")
dat$mother_severe_depression <- apply(dat_20110[, 1:11], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 12, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$mother_severe_depression <- recode_factor(dat$mother_severe_depression, "0" = "No", "1" = "Yes")
dat$mother_parkinsons <- apply(dat_20110[, 1:11], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 11, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$mother_parkinsons <- recode_factor(dat$mother_parkinsons, "0" = "No", "1" = "Yes")
dat$mother_diabetes <- apply(dat_20110[, 1:11], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 9, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$mother_diabetes <- recode_factor(dat$mother_diabetes, "0" = "No", "1" = "Yes")
dat$mother_high_blood_pressure <- apply(dat_20110[, 1:11], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 8, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$mother_high_blood_pressure <- recode_factor(dat$mother_high_blood_pressure, "0" = "No", "1" = "Yes")
dat$mother_bronchitis_emphysema <- apply(dat_20110[, 1:11], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 6, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$mother_bronchitis_emphysema <- recode_factor(dat$mother_bronchitis_emphysema, "0" = "No", "1" = "Yes")
dat$mother_prostate_cancer <- apply(dat_20110[, 1:11], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 13, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$mother_prostate_cancer <- recode_factor(dat$mother_prostate_cancer, "0" = "No", "1" = "Yes")
dat$mother_bowel_cancer <- apply(dat_20110[, 1:11], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$mother_bowel_cancer <- recode_factor(dat$mother_bowel_cancer, "0" = "No", "1" = "Yes")
dat$mother_lung_cancer <- apply(dat_20110[, 1:11], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$mother_lung_cancer <- recode_factor(dat$mother_lung_cancer, "0" = "No", "1" = "Yes")
dat$mother_stroke <- apply(dat_20110[, 1:11], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$mother_stroke <- recode_factor(dat$mother_stroke, "0" = "No", "1" = "Yes")
dat$mother_heart_disease <- apply(dat_20110[, 1:11], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$mother_heart_disease <- recode_factor(dat$mother_heart_disease, "0" = "No", "1" = "Yes")


dat_20111 <- dat[, grep("^n_20111", names(dat))]
dat$sibling_alzheimers <- apply(dat_20111[, 1:12], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 10, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$sibling_alzheimers <- recode_factor(dat$sibling_alzheimers, "0" = "No", "1" = "Yes")
dat$sibling_severe_depression <- apply(dat_20111[, 1:12], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 12, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$sibling_severe_depression <- recode_factor(dat$sibling_severe_depression, "0" = "No", "1" = "Yes")
dat$sibling_parkinsons <- apply(dat_20111[, 1:12], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 11, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$sibling_parkinsons <- recode_factor(dat$sibling_parkinsons, "0" = "No", "1" = "Yes")
dat$sibling_diabetes <- apply(dat_20111[, 1:12], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 9, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$sibling_diabetes <- recode_factor(dat$sibling_diabetes, "0" = "No", "1" = "Yes")
dat$sibling_high_blood_pressure <- apply(dat_20111[, 1:12], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 8, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$sibling_high_blood_pressure <- recode_factor(dat$sibling_high_blood_pressure, "0" = "No", "1" = "Yes")
dat$sibling_bronchitis_emphysema <- apply(dat_20111[, 1:12], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 6, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$sibling_bronchitis_emphysema <- recode_factor(dat$sibling_bronchitis_emphysema, "0" = "No", "1" = "Yes")
dat$sibling_prostate_cancer <- apply(dat_20111[, 1:12], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 13, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$sibling_prostate_cancer <- recode_factor(dat$sibling_prostate_cancer, "0" = "No", "1" = "Yes")
dat$sibling_bowel_cancer <- apply(dat_20111[, 1:12], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$sibling_bowel_cancer <- recode_factor(dat$sibling_bowel_cancer, "0" = "No", "1" = "Yes")
dat$sibling_lung_cancer <- apply(dat_20111[, 1:12], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$sibling_lung_cancer <- recode_factor(dat$sibling_lung_cancer, "0" = "No", "1" = "Yes")
dat$sibling_stroke <- apply(dat_20111[, 1:12], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$sibling_stroke <- recode_factor(dat$sibling_stroke, "0" = "No", "1" = "Yes")
dat$sibling_heart_disease <- apply(dat_20111[, 1:12], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$sibling_heart_disease <- recode_factor(dat$sibling_heart_disease, "0" = "No", "1" = "Yes")


dat$death_close_family <- dat$n_4501_0_0
dat$death_close_family <- factor(dat$death_close_family, ordered = FALSE)
dat$death_close_family <- relevel(dat$death_close_family, ref = "0")


dat$father_alive <- dat$n_1797_0_0
dat$father_alive <- factor(dat$father_alive, ordered = FALSE)
dat$father_alive <- relevel(dat$father_alive, ref = "0")


dat$mother_alive <- dat$n_1835_0_0
dat$mother_alive <- factor(dat$mother_alive,  ordered = FALSE)
dat$mother_alive <- relevel(dat$mother_alive, ref = "0")


dat$number_brothers <- dat$n_1873_0_0
dat$number_brothers <- as.numeric(dat$number_brothers)


dat$number_sisters <- dat$n_1883_0_0
dat$number_sisters <- as.numeric(dat$number_sisters)


dat$number_older_siblings <- dat$n_5057_0_0
dat$number_older_siblings <- as.numeric(dat$number_older_siblings)


dat_6152 <- dat[, grep("^n_6152", names(dat))]
dat_6152 <- lapply(dat_6152, function(x) {
  x[x == -7] <- 0
  x[x == -3] <- NA
  return(x)
})
dat_6152 <- as.data.frame(dat_6152)
dat$asthma_diagnosis <- apply(dat_6152[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 8, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$asthma_diagnosis <- recode_factor(dat$asthma_diagnosis, "0" = "No", "1" = "Yes")
dat$DVT_diagnosis <- apply(dat_6152[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$DVT_diagnosis <- recode_factor(dat$DVT_diagnosis, "0" = "No", "1" = "Yes")
dat$hayfever_diagnosis <- apply(dat_6152[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 9, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$hayfever_diagnosis <- recode_factor(dat$hayfever_diagnosis, "0" = "No", "1" = "Yes")
dat$bronchitis_emphysema_diagnosis <- apply(dat_6152[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 6, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$bronchitis_emphysema_diagnosis <- recode_factor(dat$bronchitis_emphysema_diagnosis, "0" = "No", "1" = "Yes")
dat$blood_clot_lung_diagnosis <- apply(dat_6152[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 7, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$blood_clot_lung_diagnosis <- recode_factor(dat$blood_clot_lung_diagnosis, "0" = "No", "1" = "Yes")


dat$diabetes_diagnosis <- dat$n_2443_0_0
dat$diabetes_diagnosis <- factor(dat$diabetes_diagnosis, ordered = FALSE)
dat$diabetes_diagnosis <- relevel(dat$diabetes_diagnosis, ref = "0")


dat$cancer_diagnosis <- dat$n_2453_0_0
dat$cancer_diagnosis <- factor(dat$cancer_diagnosis, ordered = FALSE)
dat$cancer_diagnosis <- recode_factor(dat$cancer_diagnosis, 
                                      "0" = "No",
                                      "1" = "Yes")
dat$cancer_diagnosis <- relevel(dat$cancer_diagnosis, ref = "No")


dat$fracture_last_5yrs <- dat$n_2463_0_0
dat$fracture_last_5yrs <- factor(dat$fracture_last_5yrs, ordered = FALSE)
dat$fracture_last_5yrs <- relevel(dat$fracture_last_5yrs, ref = "0")


dat$number_cancers <- dat$n_134_0_0
dat$number_cancers <- as.numeric(dat$number_cancers)


dat$number_illnesses <- dat$n_135_0_0
dat$number_illnesses <- as.numeric(dat$number_illnesses)


dat$glasses <- dat$n_2207_0_0
dat$glasses <- factor(dat$glasses, ordered = FALSE)
dat$glasses <- relevel(dat$glasses, ref = "0")


dat$overall_health <- dat$n_2178_0_0
dat$overall_health <- factor(dat$overall_health, ordered = FALSE)
dat$overall_health <- relevel(dat$overall_health, ref = "4")


dat$chronic_illness <- dat$n_2188_0_0
dat$chronic_illness <- factor(dat$chronic_illness, ordered = FALSE)
dat$chronic_illness <- relevel(dat$chronic_illness, ref = "0")


dat$falls_last_1yr <- dat$n_2296_0_0
dat$falls_last_1yr <- factor(dat$falls_last_1yr, ordered = FALSE)
dat$falls_last_1yr <- relevel(dat$falls_last_1yr, ref = "1")


dat$weight_change_last_1yr <- dat$n_2306_0_0
dat$weight_change_last_1yr <- factor(dat$weight_change_last_1yr, ordered = FALSE)
dat$weight_change_last_1yr <- relevel(dat$weight_change_last_1yr, ref = "0")


dat$chest_weeze_last_1yr <- dat$n_2316_0_0
dat$chest_weeze_last_1yr <- factor(dat$chest_weeze_last_1yr, ordered = FALSE)
dat$chest_weeze_last_1yr <- relevel(dat$chest_weeze_last_1yr, ref = "0")


dat$shortness_breath <- dat$n_4717_0_0
dat$shortness_breath <- factor(dat$shortness_breath, ordered = FALSE)
dat$shortness_breath <- relevel(dat$shortness_breath, ref = "0")

dat$leg_pain_walking <- dat$n_4728_0_0
dat$leg_pain_walking <- factor(dat$leg_pain_walking, ordered = FALSE)
dat$leg_pain_walking <- relevel(dat$leg_pain_walking, ref = "0")


dat$back_pain_3months <- dat$n_3571_0_0
dat$back_pain_3months <- factor(dat$back_pain_3months, ordered = FALSE)
dat$back_pain_3months <- relevel(dat$back_pain_3months, ref = "0")


dat$chest_pain <- dat$n_2335_0_0
dat$chest_pain <- factor(dat$chest_pain, ordered = FALSE)
dat$chest_pain <- relevel(dat$chest_pain, ref = "0")


dat_6159 <- dat[, grep("^n_6159", names(dat))]
dat_6159 <- lapply(dat_6159, function(x) {
  x[x == -7] <- 0
  x[x == -3] <- NA
  return(x)
})
dat_6159 <- as.data.frame(dat_6159)
dat$neck_pain_1month <- apply(dat_6159[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$neck_pain_1month <- recode_factor(dat$neck_pain_1month, "0" = "No", "1" = "Yes")
dat$whole_body_pain_1month <- apply(dat_6159[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 8, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$whole_body_pain_1month <- recode_factor(dat$whole_body_pain_1month, "0" = "No", "1" = "Yes")
dat$headaches_1month <- apply(dat_6159[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$headaches_1month <- recode_factor(dat$headaches_1month, "0" = "No", "1" = "Yes")
dat$knee_pain_1month <- apply(dat_6159[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 7, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$knee_pain_1month <- recode_factor(dat$knee_pain_1month, "0" = "No", "1" = "Yes")
dat$stomach_pain_1month <- apply(dat_6159[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$stomach_pain_1month <- recode_factor(dat$stomach_pain_1month, "0" = "No", "1" = "Yes")
dat$facial_pain_1month <- apply(dat_6159[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$facial_pain_1month <- recode_factor(dat$facial_pain_1month, "0" = "No", "1" = "Yes")
dat$back_pain_1month <- apply(dat_6159[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$back_pain_1month <- recode_factor(dat$back_pain_1month, "0" = "No", "1" = "Yes")
dat$hip_pain_1month <- apply(dat_6159[, 1:7], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 6, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$hip_pain_1month <- recode_factor(dat$hip_pain_1month, "0" = "No", "1" = "Yes")


dat$major_operations <- dat$n_2415_0_0
dat$major_operations <- factor(dat$major_operations, ordered = FALSE)
dat$major_operations <- recode_factor(dat$major_operations, 
                                      "0" = "No",
                                      "1" = "Yes")
dat$major_operations <- relevel(dat$major_operations, ref = "No")


dat$other_operations <- dat$n_2844_0_0
dat$other_operations <- factor(dat$other_operations, ordered = FALSE)
dat$other_operations <- recode_factor(dat$other_operations, 
                                      "0" = "No",
                                      "1" = "Yes")
dat$other_operations <- relevel(dat$other_operations, ref = "No")


dat$number_operations <- dat$n_136_0_0
dat$number_operations <- as.numeric(dat$number_operations)


dat$pace_maker <- dat$n_3079_0_0
dat$pace_maker <- factor(dat$pace_maker, ordered = FALSE)
dat$pace_maker <- relevel(dat$pace_maker, ref = "0")


dat$hearing_difficulty <- dat$n_2247_0_0
dat$hearing_difficulty <- factor(dat$hearing_difficulty, ordered = FALSE)
dat$hearing_difficulty <- relevel(dat$hearing_difficulty, ref = "0")


dat$hearing_difficulty_background <- dat$n_2257_0_0
dat$hearing_difficulty_background <- factor(dat$hearing_difficulty_background, ordered = FALSE)
dat$hearing_difficulty_background <- relevel(dat$hearing_difficulty_background, ref = "0")


dat$hearing_aid <- dat$n_3393_0_0
dat$hearing_aid <- factor(dat$hearing_aid, ordered = FALSE)
dat$hearing_aid <- relevel(dat$hearing_aid, ref = "0")


dat$cochlear_implant <- dat$n_4792_0_0
dat$cochlear_implant <- factor(dat$cochlear_implant, ordered = FALSE)
dat$cochlear_implant <- relevel(dat$cochlear_implant, ref = "0")


dat$tinnitus <- dat$n_4803_0_0
dat$tinnitus <- factor(dat$tinnitus, levels = c("0",
                                                "14",
                                                "13",
                                                "12",
                                                "11"), ordered = FALSE)
dat$tinnitus <- relevel(dat$tinnitus, ref = "0")


dat$loud_music_exposure <- dat$n_4836_0_0
dat$loud_music_exposure <- factor(dat$loud_music_exposure, levels = c("0",
                                                                      "13",
                                                                      "12",
                                                                      "11"), ordered = FALSE)
dat$loud_music_exposure <- relevel(dat$loud_music_exposure, ref = "0")


dat$bowel_cancer_screening <- dat$n_2345_0_0
dat$bowel_cancer_screening <- factor(dat$bowel_cancer_screening, ordered = FALSE)
dat$bowel_cancer_screening <- relevel(dat$bowel_cancer_screening, ref = "0")


dat$PSA_test <- dat$n_2365_0_0
dat$PSA_test <- factor(dat$PSA_test, ordered = FALSE)
dat$PSA_test <- relevel(dat$PSA_test, ref = "0")


dat_6177 <- dat[, grep("^n_6177", names(dat))]
dat_6177 <- lapply(dat_6177, function(x) {
  x[x == -7] <- 0
  x[x == -3] <- NA
  x[x == -1] <- NA
  return(x)
})
dat_6177 <- as.data.frame(dat_6177)
dat$cholesterol_meds <- apply(dat_6177[, 1:3], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$cholesterol_meds <- recode_factor(dat$cholesterol_meds, "0" = "No", "1" = "Yes")
dat$blood_pressure_meds <- apply(dat_6177[, 1:3], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$blood_pressure_meds <- recode_factor(dat$blood_pressure_meds, "0" = "No", "1" = "Yes")
dat$insulin <- apply(dat_6177[, 1:3], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$insulin <- recode_factor(dat$insulin, "0" = "No", "1" = "Yes")


dat_6153 <- dat[, grep("^n_6153", names(dat))]
dat_6153 <- lapply(dat_6153, function(x) {
  x[x == -7] <- 0
  x[x == -3] <- NA
  x[x == -1] <- NA
  return(x)
})
dat_6153 <- as.data.frame(dat_6153)
dat$cholesterol_meds_v2 <- apply(dat_6153[, 1:4], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$cholesterol_meds_v2 <- recode_factor(dat$cholesterol_meds_v2, "0" = "No", "1" = "Yes")
dat$blood_pressure_meds_v2 <- apply(dat_6153[, 1:4], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$blood_pressure_meds_v2 <- recode_factor(dat$blood_pressure_meds_v2, "0" = "No", "1" = "Yes")
dat$insulin_v2 <- apply(dat_6153[, 1:4], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$insulin_v2 <- recode_factor(dat$insulin_v2, "0" = "No", "1" = "Yes")


dat_6154 <- dat[, grep("^n_6154", names(dat))]
dat_6154 <- lapply(dat_6154, function(x) {
  x[x == -7] <- 0
  x[x == -3] <- NA
  x[x == -1] <- NA
  return(x)
})
dat_6154 <- as.data.frame(dat_6154)
dat$aspirin <- apply(dat_6154[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$aspirin <- recode_factor(dat$aspirin, "0" = "No", "1" = "Yes")
dat$paracetamol <- apply(dat_6154[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$paracetamol <- recode_factor(dat$paracetamol, "0" = "No", "1" = "Yes")
dat$ibuprofen <- apply(dat_6154[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$ibuprofen <- recode_factor(dat$ibuprofen, "0" = "No", "1" = "Yes")
dat$omeprazole <- apply(dat_6154[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$omeprazole <- recode_factor(dat$omeprazole, "0" = "No", "1" = "Yes")
dat$ranitidine <- apply(dat_6154[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$ranitidine <- recode_factor(dat$ranitidine, "0" = "No", "1" = "Yes")
dat$laxatives <- apply(dat_6154[, 1:6], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 6, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$laxatives <- recode_factor(dat$laxatives, "0" = "No", "1" = "Yes")


dat$number_medications <- dat$n_137_0_0
dat$number_medications <- as.numeric(dat$number_medications)


dat$pregnant <- dat$n_3140_0_0
dat$pregnant[which(dat$pregnant == "2")] <- NA  
dat$pregnant <- factor(dat$pregnant, ordered = FALSE)
dat$pregnant <- relevel(dat$pregnant, ref = "0")


dat$bipolar_MDD <- dat$n_20126_0_0
dat$bipolar_MDD <- factor(dat$bipolar_MDD, ordered = FALSE)
dat$bipolar_MDD <- relevel(dat$bipolar_MDD, ref = "0")


dat$health_satisfaction <- dat$n_4548_0_0
dat$health_satisfaction <- factor(dat$health_satisfaction, 
                                  levels = c("6","5","4","3","2","1"), ordered = FALSE)
dat$health_satisfaction <- relevel(dat$health_satisfaction, 
                                   ref = "6")


dat$doctor_visit_mental_health <- dat$n_2090_0_0
dat$doctor_visit_mental_health <- factor(dat$doctor_visit_mental_health, ordered = FALSE)
dat$doctor_visit_mental_health <- relevel(dat$doctor_visit_mental_health, ref = "0")


dat$psychiatrist_visit_mental_health <- dat$n_2100_0_0
dat$psychiatrist_visit_mental_health <- factor(dat$psychiatrist_visit_mental_health, ordered = FALSE)
dat$psychiatrist_visit_mental_health <- relevel(dat$psychiatrist_visit_mental_health, ref = "0")


dat$mobile_phone_duration <- dat$n_1110_0_0
dat$mobile_phone_duration <- factor(dat$mobile_phone_duration, ordered = FALSE)
dat$mobile_phone_duration <- relevel(dat$mobile_phone_duration, ref = "0")


dat$mobile_phone_2yrs <- dat$n_1140_0_0
dat$mobile_phone_2yrs <- factor(dat$mobile_phone_2yrs, ordered = FALSE)
dat$mobile_phone_2yrs <- relevel(dat$mobile_phone_2yrs, ref = "0")


dat$head_side_phone <- dat$n_1150_0_0
dat$head_side_phone <- factor(dat$head_side_phone, ordered = FALSE)
dat$head_side_phone <- relevel(dat$head_side_phone, ref = "2")


dat$sleep_hours <- dat$n_1160_0_0
dat$sleep_hours <- as.numeric(dat$sleep_hours)


dat$narcolepsy <- dat$n_1220_0_0
dat$narcolepsy <- factor(dat$narcolepsy, ordered = FALSE)
dat$narcolepsy <- relevel(dat$narcolepsy, ref = "0")


dat$alcohol_status <- dat$n_20117_0_0
dat$alcohol_status <- factor(dat$alcohol_status, ordered = FALSE)
dat$alcohol_status <- relevel(dat$alcohol_status, ref = "0")


dat$cooked_veg <- dat$n_1289_0_0
dat$cooked_veg <- as.numeric(dat$cooked_veg)
dat$cooked_veg[which(dat$cooked_veg == "-10")] <- 0.5   


dat$salad_or_raw_veg <- dat$n_1299_0_0
dat$salad_or_raw_veg <- as.numeric(dat$salad_or_raw_veg)
dat$salad_or_raw_veg[which(dat$salad_or_raw_veg == "-10")] <- 0.5  


dat$fresh_fruit <- dat$n_1309_0_0
dat$fresh_fruit <- as.numeric(dat$fresh_fruit)
dat$fresh_fruit[which(dat$fresh_fruit == "-10")] <- 0.5         


dat$dried_fruit <- dat$n_1319_0_0
dat$dried_fruit <- as.numeric(dat$dried_fruit)
dat$dried_fruit[which(dat$dried_fruit == "-10")] <- 0.5       


dat$beef <- dat$n_1369_0_0
dat$beef <- factor(dat$beef, ordered = FALSE)
dat$beef <- relevel(dat$beef, ref = "0")


dat$lamb <- dat$n_1379_0_0
dat$lamb <- factor(dat$lamb, ordered = FALSE)
dat$lamb <- relevel(dat$lamb, ref = "0")


dat$pork <- dat$n_1389_0_0
dat$pork <- factor(dat$pork, ordered = FALSE)
dat$pork <- relevel(dat$pork, ref = "0")


dat_6144 <- dat[, grep("^n_6144", names(dat))]
dat_6144 <- lapply(dat_6144, function(x) {
  x[x == -3] <- NA
  return(x)
})
dat_6144 <- as.data.frame(dat_6144)
dat$never_eat_sugar <- apply(dat_6144[, 1:4], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$never_eat_sugar <- recode_factor(dat$never_eat_sugar, "0" = "No", "1" = "Yes")
dat$never_eat_eggs <- apply(dat_6144[, 1:4], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$never_eat_eggs <- recode_factor(dat$never_eat_eggs, "0" = "No", "1" = "Yes")
dat$never_eat_wheat <- apply(dat_6144[, 1:4], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$never_eat_wheat <- recode_factor(dat$never_eat_wheat, "0" = "No", "1" = "Yes")
dat$never_eat_dairy <- apply(dat_6144[, 1:4], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$never_eat_dairy <- recode_factor(dat$never_eat_dairy, "0" = "No", "1" = "Yes")


dat$milk_type <- dat$n_1418_0_0
dat$milk_type <- factor(dat$milk_type, ordered = FALSE)
dat$milk_type <- relevel(dat$milk_type, ref = "2")


dat$spread_type <- dat$n_1428_0_0
dat$spread_type <- factor(dat$spread_type, ordered = FALSE)
dat$spread_type <- relevel(dat$spread_type, ref = "3")


dat$bread <- dat$n_1438_0_0
dat$bread <- as.numeric(dat$bread)
dat$bread[which(dat$bread == "-10")] <- 0.5 


dat$bread_type <- dat$n_1448_0_0
dat$bread_type <- factor(dat$bread_type, ordered = FALSE)
dat$bread_type <- relevel(dat$bread_type, ref = "3")


dat$cereal <- dat$n_1458_0_0
dat$cereal <- as.numeric(dat$cereal)
dat$cereal[which(dat$cereal == "-10")] <- 0.5  


dat$cereal_type <- dat$n_1468_0_0
dat$cereal_type <- factor(dat$cereal_type, ordered = FALSE)
dat$cereal_type <- relevel(dat$cereal_type, ref = "5")

dat$coffee_type <- dat$n_1508_0_0
dat$coffee_type <- factor(dat$coffee_type, ordered = FALSE)
dat$coffee_type <- relevel(dat$coffee_type, ref = "2")


dat$hot_drink_temp <- dat$n_1518_0_0
dat$hot_drink_temp <- factor(dat$hot_drink_temp, ordered = FALSE)
dat$hot_drink_temp <- relevel(dat$hot_drink_temp, ref = "2")


dat$skin_color <- dat$n_1717_0_0
dat$skin_color <- factor(dat$skin_color, ordered = FALSE)
dat$skin_color <- relevel(dat$skin_color, ref = "2")


dat$hair_color <- dat$n_1747_0_0
dat$hair_color <- factor(dat$hair_color, ordered = FALSE)
dat$hair_color <- relevel(dat$hair_color, ref = "3")


dat$facial_aging <- dat$n_1757_0_0
dat$facial_aging <- factor(dat$facial_aging, ordered = FALSE)
dat$facial_aging <- relevel(dat$facial_aging, ref = "1")


dat$sex_age_first <- dat$n_2139_0_0
dat$sex_age_first <- as.numeric(dat$sex_age_first)
dat$sex_age_first[which(dat$sex_age_first == "-2")] <- NA    


dat$number_sex_partners <- dat$n_2149_0_0
dat$number_sex_partners <- as.numeric(dat$number_sex_partners)


dat$above_activity_recommendation <- dat$n_22035_0_0
dat$above_activity_recommendation <- factor(dat$above_activity_recommendation, ordered = FALSE)
dat$above_activity_recommendation <- relevel(dat$above_activity_recommendation, ref = "0")


dat$above_activity_recommendation_incl_walk <- dat$n_22036_0_0
dat$above_activity_recommendation_incl_walk <- factor(dat$above_activity_recommendation_incl_walk, ordered = FALSE)
dat$above_activity_recommendation_incl_walk <- relevel(dat$above_activity_recommendation_incl_walk, ref = "0")


dat$MET_mins_moderate_activty <- dat$n_22038_0_0
dat$MET_mins_moderate_activty <- as.numeric(dat$MET_mins_moderate_activty)


dat$MET_mins_vigorous_activty <- dat$n_22039_0_0
dat$MET_mins_vigorous_activty <- as.numeric(dat$MET_mins_vigorous_activty)


dat$MET_mins_walking <- dat$n_22037_0_0
dat$MET_mins_walking <- as.numeric(dat$MET_mins_walking)


dat$MET_mins_sum <- dat$n_22040_0_0
dat$MET_mins_sum <- as.numeric(dat$MET_mins_sum)


dat$days_activity_sum <- dat$n_22033_0_0
dat$days_activity_sum <- as.numeric(dat$days_activity_sum)


dat$mins_activity_sum <- dat$n_22034_0_0
dat$mins_activity_sum <- as.numeric(dat$mins_activity_sum)


dat$fast_driving <- dat$n_1100_0_0
dat$fast_driving <- factor(dat$fast_driving, 
                           ordered = FALSE)
dat$fast_driving <- relevel(dat$fast_driving, 
                            ref = "1")


dat$heavy_DIY_duration <- dat$n_2634_0_0
dat$heavy_DIY_duration <- factor(dat$heavy_DIY_duration, 
                                 ordered = FALSE)
dat$heavy_DIY_duration <- relevel(dat$heavy_DIY_duration, 
                                  ref = "1")


dat$light_DIY_duration <- dat$n_1021_0_0
dat$light_DIY_duration <- factor(dat$light_DIY_duration, 
                                 ordered = FALSE)
dat$light_DIY_duration <- relevel(dat$light_DIY_duration, 
                                  ref = "1")


dat$other_exercise_duration <- dat$n_3647_0_0
dat$other_exercise_duration <- factor(dat$other_exercise_duration, ordered = FALSE)
dat$other_exercise_duration <- relevel(dat$other_exercise_duration, ref = "1")


dat$strenuous_sports_duration <- dat$n_1001_0_0
dat$strenuous_sports_duration <- factor(dat$strenuous_sports_duration, ordered = FALSE)
dat$strenuous_sports_duration <- relevel(dat$strenuous_sports_duration, ref = "1")


dat$pleasure_walks_duration <- dat$n_981_0_0
dat$pleasure_walks_duration <- factor(dat$pleasure_walks_duration, ordered = FALSE)
dat$pleasure_walks_duration <- relevel(dat$pleasure_walks_duration, ref = "1")


dat$heavy_DIY_freq_4wks <- dat$n_2624_0_0
dat$heavy_DIY_freq_4wks <- factor(dat$heavy_DIY_freq_4wks, ordered = FALSE)
dat$heavy_DIY_freq_4wks <- relevel(dat$heavy_DIY_freq_4wks, ref = "1")


dat$light_DIY_freq_4wks <- dat$n_1011_0_0
dat$light_DIY_freq_4wks <- factor(dat$light_DIY_freq_4wks, ordered = FALSE)
dat$light_DIY_freq_4wks <- relevel(dat$light_DIY_freq_4wks, ref = "1")


dat$other_exercise_freq_4wks <- dat$n_3637_0_0
dat$other_exercise_freq_4wks <- factor(dat$other_exercise_freq_4wks, ordered = FALSE)
dat$other_exercise_freq_4wks <- relevel(dat$light_DIY_freq_4wks, ref = "1")


dat$strenuous_sports_freq_4wks <- dat$n_991_0_0
dat$strenuous_sports_freq_4wks <- factor(dat$strenuous_sports_freq_4wks, ordered = FALSE)
dat$strenuous_sports_freq_4wks <- relevel(dat$strenuous_sports_freq_4wks, ref = "1")


dat$pleasure_walks_freq_4wks <- dat$n_971_0_0
dat$pleasure_walks_freq_4wks <- factor(dat$pleasure_walks_freq_4wks, ordered = FALSE)
dat$pleasure_walks_freq_4wks <- relevel(dat$pleasure_walks_freq_4wks, ref = "1")


dat$moderate_activity_over_10mins_days <- dat$n_884_0_0
dat$moderate_activity_over_10mins_days <- as.numeric(dat$moderate_activity_over_10mins_days)


dat$vigorous_activity_over_10mins_days <- dat$n_904_0_0
dat$vigorous_activity_over_10mins_days <- as.numeric(dat$vigorous_activity_over_10mins_days)


dat$walked_over_10mins_days <- dat$n_864_0_0
dat$walked_over_10mins_days <- as.numeric(dat$walked_over_10mins_days)


dat$driving_time <- dat$n_1090_0_0
dat$driving_time <- as.numeric(dat$driving_time)
dat$driving_time[which(dat$driving_time == "-10")] <- 0.5         


dat$computer_time <- dat$n_1080_0_0
dat$computer_time <- as.numeric(dat$computer_time)
dat$computer_time[which(dat$computer_time == "-10")] <- 0.5         


dat$TV_time <- dat$n_1070_0_0
dat$TV_time <- as.numeric(dat$TV_time)
dat$TV_time[which(dat$TV_time == "-10")] <- 0.5   


dat_6164 <- dat[, grep("^n_6164", names(dat))]
dat_6164 <- lapply(dat_6164, function(x) {
  x[x == -7] <- 0
  x[x == -3] <- NA
  return(x)
})
dat_6164 <- as.data.frame(dat_6164)
dat$light_DIY_4wks <- apply(dat_6164[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 4, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$light_DIY_4wks <- recode_factor(dat$light_DIY_4wks, "0" = "No", "1" = "Yes")
dat$pleasure_walks_4wks <- apply(dat_6164[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 1, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$pleasure_walks_4wks <- recode_factor(dat$pleasure_walks_4wks, "0" = "No", "1" = "Yes")
dat$other_exercise_4wks <- apply(dat_6164[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 2, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$other_exercise_4wks <- recode_factor(dat$other_exercise_4wks, "0" = "No", "1" = "Yes")
dat$heavy_DIY_4wks <- apply(dat_6164[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 5, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$heavy_DIY_4wks <- recode_factor(dat$heavy_DIY_4wks, "0" = "No", "1" = "Yes")
dat$strenuous_sports_4wks <- apply(dat_6164[, 1:5], 1, function(row) {
  if (all(is.na(row))) {
    return(NA)
  } else if (any(row == 3, na.rm = TRUE)) {
    return(1)
  } else {
    return(0)
  }
})
dat$strenuous_sports_4wks <- recode_factor(dat$strenuous_sports_4wks, "0" = "No", "1" = "Yes")


dat$usual_walking_pace <- dat$n_924_0_0
dat$usual_walking_pace <- factor(dat$usual_walking_pace, ordered = FALSE)
dat$usual_walking_pace <- relevel(dat$usual_walking_pace, ref = "2") 


dat$visual_acuity_left <- dat$n_5208_0_0
dat$visual_acuity_left <- as.numeric(dat$visual_acuity_left)


dat$visual_acuity_right <- dat$n_5201_0_0
dat$visual_acuity_right <- as.numeric(dat$visual_acuity_right)


dat$speech_reception_threshold_left <- dat$n_20019_0_0
dat$speech_reception_threshold_left <- as.numeric(dat$speech_reception_threshold_left)


dat$speech_reception_threshold_right <- dat$n_20021_0_0
dat$speech_reception_threshold_right <- as.numeric(dat$speech_reception_threshold_right)


dat$pulse_wave_notch_position <- dat$n_4199_0_0
dat$pulse_wave_notch_position <- as.numeric(dat$pulse_wave_notch_position)


dat$pulse_wave_peak_position <- dat$n_4198_0_0
dat$pulse_wave_peak_position <- as.numeric(dat$pulse_wave_peak_position)


dat$pulse_wave_shoulder_position <- dat$n_4200_0_0
dat$pulse_wave_shoulder_position <- as.numeric(dat$pulse_wave_shoulder_position)


dat$pulse_wave_arterial_stiffness_index <- dat$n_21021_0_0
dat$pulse_wave_arterial_stiffness_index <- as.numeric(dat$pulse_wave_arterial_stiffness_index)


dat$pulse_wave_peak_to_peak_time <- dat$n_4196_0_0
dat$pulse_wave_peak_to_peak_time <- as.numeric(dat$pulse_wave_peak_to_peak_time)


dat$pulse_wave_reflection_index <- dat$n_4195_0_0
dat$pulse_wave_reflection_index <- as.numeric(dat$pulse_wave_reflection_index)


dat$waist_circumference <- as.numeric(dat$n_48_0_0)
dat$weight <- as.numeric(dat$n_21002_0_0)
dat$BMI <- as.numeric(dat$n_21001_0_0)
dat$hip_circumference <- as.numeric(dat$n_49_0_0)
dat$standing_height <- as.numeric(dat$n_50_0_0)
dat$seated_height <- as.numeric(dat$n_51_0_0)
dat$sitting_height <- as.numeric(dat$n_20015_0_0)
dat$hand_grip_strength_left <- as.numeric(dat$n_46_0_0)
dat$hand_grip_strength_right <- as.numeric(dat$n_47_0_0)
dat$leg_fat_free_mass_right <- as.numeric(dat$n_23113_0_0)
dat$leg_predicted_mass_left <- as.numeric(dat$n_23118_0_0)
dat$leg_predicted_mass_right <- as.numeric(dat$n_23114_0_0)
dat$arm_fat_percentage_left <- as.numeric(dat$n_23123_0_0)
dat$arm_fat_percentage_right <- as.numeric(dat$n_23119_0_0)
dat$arm_fat_mass_left <- as.numeric(dat$n_23124_0_0)
dat$arm_fat_mass_right <- as.numeric(dat$n_23120_0_0)
dat$arm_fat_free_mass_right <- as.numeric(dat$n_23121_0_0)
dat$arm_fat_free_mass_left <- as.numeric(dat$n_23125_0_0)
dat$arm_predicted_mass_left <- as.numeric(dat$n_23126_0_0)
dat$arm_predicted_mass_right <- as.numeric(dat$n_23122_0_0)
dat$trunk_fat_percentage <- as.numeric(dat$n_23127_0_0)
dat$trunk_fat_mass <- as.numeric(dat$n_23128_0_0)
dat$trunk_fat_free_mass <- as.numeric(dat$n_23129_0_0)
dat$trunk_predicted_mass <- as.numeric(dat$n_23130_0_0)
dat$basal_metabolic_rate <- as.numeric(dat$n_23105_0_0)
dat$body_fat_percent <- as.numeric(dat$n_23099_0_0)
dat$whole_body_fat_mass <- as.numeric(dat$n_23100_0_0)
dat$whole_body_fat_free_mass <- as.numeric(dat$n_23101_0_0)
dat$whole_body_water_mass <- as.numeric(dat$n_23102_0_0)
dat$leg_fat_percentage_left <- as.numeric(dat$n_23115_0_0)
dat$leg_fat_percentage_right <- as.numeric(dat$n_23111_0_0)
dat$leg_fat_mass_left <- as.numeric(dat$n_23116_0_0)
dat$leg_fat_mass_right <- as.numeric(dat$n_23112_0_0)
dat$leg_fat_free_mass_left <- as.numeric(dat$n_23117_0_0)
dat$whole_body_impedance <- as.numeric(dat$n_23106_0_0)
dat$arm_left_impedance <- as.numeric(dat$n_23110_0_0)
dat$arm_right_impedance <- as.numeric(dat$n_23109_0_0)
dat$leg_left_impedance <- as.numeric(dat$n_23108_0_0)
dat$leg_right_impedance <- as.numeric(dat$n_23107_0_0)


dat$FVC_best <- dat$n_20151_0_0
dat$FVC_best <- as.numeric(dat$FVC_best)
dat$FVC_z_score <- dat$n_20257_0_0
dat$FVC_z_score <- as.numeric(dat$FVC_z_score)
dat$FEV1_best <- dat$n_20150_0_0
dat$FEV1_best <- as.numeric(dat$FEV1_best)
dat$FEV1_predicted <- dat$n_20153_0_0
dat$FEV1_predicted <- as.numeric(dat$FEV1_predicted)
dat$FEV1_predicted_percentage <- dat$n_20154_0_0
dat$FEV1_predicted_percentage <- as.numeric(dat$FEV1_predicted_percentage)
dat$FEV1_z_score <- dat$n_20256_0_0
dat$FEV1_z_score <- as.numeric(dat$FEV1_z_score)
dat$FEV1_FVC_ratio_z_score <- dat$n_20258_0_0
dat$FEV1_FVC_ratio_z_score <- as.numeric(dat$FEV1_FVC_ratio_z_score)


dat$fractured_heel <- dat$n_3082_0_0
dat$fractured_heel <- factor(dat$fractured_heel, ordered = FALSE)
dat$fractured_heel <- relevel(dat$fractured_heel, ref = "0")


dat$heel_bone_mineral_density <- dat$n_3148_0_0
dat$heel_bone_mineral_density <- as.numeric(dat$heel_bone_mineral_density)


dat$identify_matches_mean_time <- dat$n_20023_0_0
dat$identify_matches_mean_time <- as.numeric(dat$identify_matches_mean_time)


dat$fluid_intelligence <- dat$n_20016_0_0
dat$fluid_intelligence <- as.numeric(dat$fluid_intelligence)


dat$prospective_memory <- dat$n_20018_0_0
dat$prospective_memory <- factor(dat$prospective_memory, 
                                 ordered = FALSE)
dat$prospective_memory <- relevel(dat$prospective_memory, 
                                  ref = "0")


dat$incorrect_matches_round1 <- dat$n_399_0_1
dat$incorrect_matches_round1 <- as.numeric(dat$incorrect_matches_round1)
dat$incorrect_matches_round2 <- dat$n_399_0_2
dat$incorrect_matches_round2 <- as.numeric(dat$incorrect_matches_round2)


dat$alanine_aminotransferase <- as.numeric(dat$n_30620_0_0)
dat$albumin <- as.numeric(dat$n_30600_0_0)
dat$alkaline_phosphatase <- as.numeric(dat$n_30610_0_0)
dat$apolipoprotein_A <- as.numeric(dat$n_30630_0_0)
dat$apolipoprotein_B <- as.numeric(dat$n_30640_0_0)
dat$aspartate_aminotransferase <- as.numeric(dat$n_30650_0_0)
dat$C_reactive_protein <- as.numeric(dat$n_30710_0_0)
dat$calcium <- as.numeric(dat$n_30680_0_0)
dat$cholesterol <- as.numeric(dat$n_30690_0_0)
dat$creatinine <- as.numeric(dat$n_30700_0_0)
dat$cystatin_C <- as.numeric(dat$n_30720_0_0)
dat$direct_bilirubin <- as.numeric(dat$n_30660_0_0)
dat$gamma_glutamyltransferase <- as.numeric(dat$n_30730_0_0)
dat$glucose <- as.numeric(dat$n_30740_0_0)
dat$hbA1c <- as.numeric(dat$n_30750_0_0)
dat$HDL_cholesterol <- as.numeric(dat$n_30760_0_0)
dat$IGF1 <- as.numeric(dat$n_30770_0_0)
dat$LDL_direct <- as.numeric(dat$n_30780_0_0)
dat$lipoprotein_A <- as.numeric(dat$n_30790_0_0)
dat$phosphate <- as.numeric(dat$n_30810_0_0)
dat$SHBG <- as.numeric(dat$n_30830_0_0)
dat$testosterone <- as.numeric(dat$n_30850_0_0)
dat$total_bilirubin <- as.numeric(dat$n_30840_0_0)
dat$total_protein <- as.numeric(dat$n_30860_0_0)
dat$triglycerides <- as.numeric(dat$n_30870_0_0)
dat$urate <- as.numeric(dat$n_30880_0_0)
dat$urea <- as.numeric(dat$n_30670_0_0)
dat$vitamin_D <- as.numeric(dat$n_30890_0_0)
dat$basophill_count <- as.numeric(dat$n_30160_0_0)
dat$basophill_percentage <- as.numeric(dat$n_30220_0_0)
dat$eosinophill_count <- as.numeric(dat$n_30150_0_0)
dat$eosinophill_percentage <- as.numeric(dat$n_30210_0_0)
dat$haematocrit_percentage <- as.numeric(dat$n_30030_0_0)
dat$haemoglobin_concentration <- as.numeric(dat$n_30020_0_0)
dat$high_light_scatter_reticulocyte_count <- as.numeric(dat$n_30300_0_0)
dat$high_light_scatter_reticulocyte_percentage <- as.numeric(dat$n_30290_0_0)
dat$immature_reticulocyte_fraction <- as.numeric(dat$n_30280_0_0)
dat$lymphocyte_count <- as.numeric(dat$n_30120_0_0)
dat$lymphocyte_percentage <- as.numeric(dat$n_30180_0_0)
dat$mean_corpuscular_haemoglobin <- as.numeric(dat$n_30050_0_0)
dat$mean_corpuscular_haemoglobin_concentration <- as.numeric(dat$n_30060_0_0)
dat$mean_corpuscular_volume <- as.numeric(dat$n_30040_0_0)
dat$mean_platelet_volume <- as.numeric(dat$n_30100_0_0)
dat$mean_reticulocyte_volume <- as.numeric(dat$n_30260_0_0)
dat$mean_sphered_cell_volume <- as.numeric(dat$n_30270_0_0)
dat$monocyte_count <- as.numeric(dat$n_30130_0_0)
dat$monocyte_percentage <- as.numeric(dat$n_30190_0_0)
dat$neutrophill_count <- as.numeric(dat$n_30140_0_0)
dat$neutrophill_percentage <- as.numeric(dat$n_30200_0_0)
dat$nucleated_red_blood_cell_count <- as.numeric(dat$n_30170_0_0)
dat$nucleated_red_blood_cell_percentage <- as.numeric(dat$n_30230_0_0)
dat$platelet_count <- as.numeric(dat$n_30080_0_0)
dat$platelet_crit <- as.numeric(dat$n_30090_0_0)
dat$platelet_distribution_width <- as.numeric(dat$n_30110_0_0)
dat$erythrocyte_count <- as.numeric(dat$n_30010_0_0)
dat$erythrocyte_distribution_width <- as.numeric(dat$n_30070_0_0)
dat$reticulocyte_count <- as.numeric(dat$n_30250_0_0)
dat$reticulocyte_percentage <- as.numeric(dat$n_30240_0_0)
dat$leukocyte_count <- as.numeric(dat$n_30000_0_0)
dat$creatinine_urine <- as.numeric(dat$n_30510_0_0)
dat$microalbumin_urine <- as.numeric(dat$n_30500_0_0)
dat$potassium_urine <- as.numeric(dat$n_30520_0_0)
dat$sodium_urine <- as.numeric(dat$n_30530_0_0)


dat <- dat[, c(1,359:662)]


# field_id = 189
TD_index <- data.table::fread("~/ukb_covariates_xc.csv")
TD_index <- TD_index[,c(1,11)]
colnames(TD_index) <- c("n_eid", "townsend_deprivation_index")
TD_index$townsend_deprivation_index <- as.numeric(TD_index$townsend_deprivation_index)
dat <- merge(dat, TD_index, by = "n_eid")


# exposure_adopted
adopted <- data.table::fread("~/UKB_derived_YZ20250624_toZW_adopted.csv")
adopted <- adopted[,c(1,2)]
colnames(adopted) <- c("n_eid", "adopted")
adopted[adopted %in% c(-1, -3)] <- NA
adopted$adopted <- factor(adopted$adopted, levels = c("0", "1"), ordered = FALSE)
adopted$adopted <- relevel(adopted$adopted, ref = "0")
dat <- merge(dat, adopted, by = "n_eid")


save(dat, file = "~/data_recode/exposome_sup_20250625.RData")


# merge recoded data
load("~/exposome_baseline_processed_20250627.RData")
load("~/data_recode/exposome_sup_20250625.RData")
dat <- merge(exposome_baseline_processed, dat, by = "n_eid")

save(dat, file = "~/exposome_baseline_processed_20250627.RData")


load("~/exposome_sup_20250625.RData")
sup <- dat[, c("n_eid", "townsend_deprivation_index", "adopted", "recruitment_age", "walked_over_10mins_days",
               "ethnicity", "recruitment_centre", "overall_health", "bread", "bread_type", "cereal", 
               "cereal_type", "heavy_DIY_duration", "light_DIY_duration", "other_exercise_duration", 
               "strenuous_sports_duration", "pleasure_walks_duration", "heavy_DIY_freq_4wks", "light_DIY_freq_4wks", 
               "other_exercise_freq_4wks", "strenuous_sports_freq_4wks", "pleasure_walks_freq_4wks", 
               "employment_hours", "employment_standing", "employment_heavy_manual", "beef", "lamb", "pork", 
               "driving_time", "computer_time", "TV_time", "sleep_hours", "fresh_fruit", "dried_fruit", "cooked_veg", 
               "salad_or_raw_veg", "birth_year", "sex", "education_college", "education_NVQ", "education_none",
               "education_other_professional", "education_A_levels", "education_O_levels", "education_CSEs")]
save(dat, file = "~/exposome_baseline_processed_20250704.RData")
