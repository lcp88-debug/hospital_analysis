library(tidyverse)
library(janitor)
library(pROC)
library(mgcv)

setwd("/Users/Sabrinagerson/R project")

# 1. Read the main dataset, converting "?" and "Unknown/Invalid" directly into true NAs
data_set <- read_csv(
  "data/diabetic_data.csv",
  na = c("?", "NA", "", "Unknown/Invalid")
) |> 
  clean_names()

# 2. Read and split IDS_mapping.csv (it contains 3 stacked tables separated by blank rows)
raw_lines <- read_lines("data/IDS_mapping.csv")

# Find the header rows where each lookup section starts
type_start   <- which(str_starts(raw_lines, "admission_type_id"))
disp_start   <- which(str_starts(raw_lines, "discharge_disposition_id"))
source_start <- which(str_starts(raw_lines, "admission_source_id"))

# Parse each section into its own clean lookup table
admission_type_map <- read_csv(I(raw_lines[type_start:(disp_start - 1)]), show_col_types = FALSE) |> 
  drop_na() |> 
  rename(admission_type = description)

discharge_disp_map <- read_csv(I(raw_lines[disp_start:(source_start - 1)]), show_col_types = FALSE) |> 
  drop_na() |> 
  rename(discharge_disposition = description)

admission_source_map <- read_csv(I(raw_lines[source_start:length(raw_lines)]), show_col_types = FALSE) |> 
  drop_na() |> 
  rename(admission_source = description)

# 3. Clean the main dataset and join the mapped descriptions
clean_diabetes <- data_set |>
  # Sort by encounter_id so the earliest visit is first for each patient
  arrange(patient_nbr, encounter_id) |>
  # Keep only the first encounter per patient (71,518 unique patients)
  distinct(patient_nbr, .keep_all = TRUE) |>
  # Remove encounters ending in death or hospice (IDs 11, 13, 14, 19, 20, 21) -> leaves 69,984 rows
  filter(!discharge_disposition_id %in% c(11, 13, 14, 19, 20, 21)) |>
  
  # Join the mapped text descriptions from IDS_mapping.csv
  left_join(admission_type_map, by = "admission_type_id") |>
  left_join(discharge_disp_map, by = "discharge_disposition_id") |>
  left_join(admission_source_map, by = "admission_source_id") |>
  
  # Drop sparse columns and raw numeric IDs now that text descriptions are joined
  select(-any_of(c(
    "weight", "payer_code", "examide", "citoglipton",
    "admission_type_id", "discharge_disposition_id", "admission_source_id"
  ))) |>
  mutate(
    race = replace_na(as.character(race), "Missing"),
    
    medical_specialty = replace_na(as.character(medical_specialty), "Missing") |> factor(),
    
    readmitted_30d = if_else(readmitted == "<30", 1, 0),
    
    a1c_group = case_when(
      a1cresult == "None"                 ~ "not_measured",
      a1cresult %in% c("Norm", ">7")      ~ "normal",
      a1cresult == ">8" & change == "Ch"  ~ "high_changed",
      a1cresult == ">8"                   ~ "high_not_changed"
    ) |> factor(levels = c("not_measured", "normal",
                           "high_changed", "high_not_changed")),
    
    age_num = as.numeric(str_extract(as.character(age), "\\d+")) + 5,   # "[60-70)" -> 65
    
    age_grp = case_when(
      age_num < 30 ~ "<30",
      age_num < 60 ~ "30-60",
      TRUE         ~ "60+"
    ) |> factor(levels = c("30-60", "<30", "60+")),
    
    code = suppressWarnings(floor(as.numeric(diag_1))),
    diag_group = case_when(
      code == 250                ~ "Diabetes",
      code %in% c(390:459, 785)  ~ "Circulatory",
      code %in% c(460:519, 786)  ~ "Respiratory",
      code %in% c(520:579, 787)  ~ "Digestive",
      code %in% 800:999          ~ "Injury",
      code %in% 710:739          ~ "Musculoskeletal",
      code %in% c(580:629, 788)  ~ "Genitourinary",
      code %in% 140:239          ~ "Neoplasms",
      TRUE                       ~ "Other"
    ) |> factor(levels = c("Diabetes", "Circulatory", "Respiratory", "Digestive",
                           "Injury", "Musculoskeletal", "Genitourinary",
                           "Neoplasms", "Other")),
    
    home = if_else(discharge_disposition == "Discharged to home",
                   "home", "other") |> factor(levels = c("home", "other")),
    
    adm_source = case_when(
      admission_source == "Emergency Room" ~ "ER",
      admission_source %in% c("Physician Referral", "Clinic Referral") ~ "referral",
      TRUE ~ "other"
    ) |> factor(levels = c("ER", "referral", "other"))
  )
  

clean_diabetes <- clean_diabetes |>
  mutate(medical_specialty = fct_lump_min(medical_specialty, min = 100,
                                          other_level = "Other"))

# numeric age from brackets, e.g. "60-70" -> 65

set.seed(1)

pos <- which(clean_diabetes$readmitted_30d == 1)
neg <- which(clean_diabetes$readmitted_30d == 0)
train_idx <- c(sample(pos, 0.8 * length(pos)), sample(neg, 0.8 * length(neg)))

# Training and testing data
train <- clean_diabetes[train_idx, ]
test  <- clean_diabetes[-train_idx, ]

# Cross-validation on the training data. Each row receives one out-of-fold
# prediction, which is used to choose a classification threshold.
train$readmit_stratum <- factor(train$readmitted_30d)
folds <- rsample::vfold_cv(train, v = 5, strata = readmit_stratum)

gam_formula <- readmitted_30d ~
  a1c_group + diag_group + home + race + adm_source + medical_specialty +
  s(age_num, k = 6) + s(time_in_hospital, k = 8) +
  s(num_medications) + s(num_lab_procedures) +
  s(number_inpatient, k = 6) + s(number_emergency, k = 5) +
  s(number_diagnoses, k = 8)

oof_predictions <- purrr::map_dfr(folds$splits, function(split) {
  analysis_data <- rsample::analysis(split)
  assessment_data <- rsample::assessment(split)

  fold_fit <- mgcv::bam(
    gam_formula,
    data = analysis_data,
    family = binomial(link = "logit"),
    method = "fREML",
    discrete = TRUE,
    select = TRUE
  )

  tibble::tibble(
    truth = assessment_data$readmitted_30d,
    probability = predict(fold_fit, newdata = assessment_data, type = "response")
  )
})

# Select the threshold that maximizes Youden's index on out-of-fold predictions.
roc_oof <- pROC::roc(
  oof_predictions$truth,
  oof_predictions$probability,
  levels = c(0, 1),
  direction = "<",
  quiet = TRUE
)
chosen_threshold <- as.numeric(pROC::coords(
  roc_oof,
  x = "best",
  best.method = "youden",
  ret = "threshold"
)[1])

# Refit on all training data, then evaluate once on the untouched test set.
fit <- mgcv::bam(
  gam_formula,
  data = train,
  family = binomial(link = "logit"),
  method = "fREML",
  discrete = TRUE,
  select = TRUE
)

test$p <- predict(fit, newdata = test, type = "response")
test$predicted_readmitted_30d <- as.integer(test$p >= chosen_threshold)

cm <- table(predicted = test$predicted_readmitted_30d, actual = test$readmitted_30d)
cm

tp <- cm["1","1"]; fp <- cm["1","0"]; fn <- cm["0","1"]; tn <- cm["0","0"]
c(sensitivity = tp / (tp + fn),
  specificity = tn / (tn + fp),
  precision   = tp / (tp + fp),
  accuracy    = (tp + tn) / sum(cm))
k.check(fit) 
