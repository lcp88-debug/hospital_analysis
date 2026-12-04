# pre_lasso.R
# Model-ready preparation on top of "Data cleaning.R" (which is left untouched).
# None of these steps use the outcome, so running them before the train/test
# split does not leak information.
#
# Produces: `model_data` -- one row per patient, factors for categoricals,
# numeric `readmitted_30d` (0/1) as the target.

source("data_cleaning.R")

MIN_COUNT <- 500  # threshold for rare specialty levels and near-constant drug columns

# --- 1. Group ICD-9 diagnosis codes (Strack et al., 2014) ---------------------
icd9_group <- function(code) {
  num <- suppressWarnings(as.numeric(as.character(code)))  # V/E codes -> NA
  case_when(
    is.na(code)                                        ~ "Missing",
    is.na(num)                                         ~ "Other",      # V and E codes
    floor(num) == 250                                  ~ "Diabetes",
    (num >= 390 & num < 460) | floor(num) == 785       ~ "Circulatory",
    (num >= 460 & num < 520) | floor(num) == 786       ~ "Respiratory",
    (num >= 520 & num < 580) | floor(num) == 787       ~ "Digestive",
    num >= 800 & num < 1000                            ~ "Injury",
    num >= 710 & num < 740                             ~ "Musculoskeletal",
    (num >= 580 & num < 630) | floor(num) == 788       ~ "Genitourinary",
    num >= 140 & num < 240                             ~ "Neoplasms",
    TRUE                                               ~ "Other"
  )
}

# --- 2. Drug columns with almost no variation ----------------------------------
drug_cols <- c(
  "metformin", "repaglinide", "nateglinide", "chlorpropamide", "glimepiride",
  "acetohexamide", "glipizide", "glyburide", "tolbutamide", "pioglitazone",
  "rosiglitazone", "acarbose", "miglitol", "troglitazone", "tolazamide",
  "insulin", "glyburide_metformin", "glipizide_metformin",
  "glimepiride_pioglitazone", "metformin_rosiglitazone", "metformin_pioglitazone"
)
drug_cols <- intersect(drug_cols, names(clean_diabetes))

near_constant_drugs <- drug_cols[
  map_lgl(drug_cols, \(col) sum(clean_diabetes[[col]] != "No", na.rm = TRUE) < MIN_COUNT)
]

# --- 3. Build model_data ------------------------------------------------------
model_data <- clean_diabetes |>
  # IDs are not predictors; raw `readmitted` is the target in another form
  select(-any_of(c("encounter_id", "patient_nbr", "readmitted"))) |>
  select(-all_of(near_constant_drugs)) |>
  mutate(
    across(c(diag_1, diag_2, diag_3), icd9_group),
    medical_specialty = fct_lump_min(medical_specialty, min = MIN_COUNT, other_level = "Other"),
    # Remaining missing categoricals become an explicit level
    across(where(\(x) is.character(x) || is.factor(x)),
           \(x) fct_na_value_to_level(as.factor(x), level = "Missing")),
    across(where(is.factor), \(x) fct_lump_min(x, min = MIN_COUNT, other_level = "Other")),
    readmitted_30d = as.integer(readmitted_30d)
  )

model_data <- droplevels(model_data)
stopifnot(!anyNA(model_data))

message(
  "pre_lasso.R: ", nrow(model_data), " rows, ", ncol(model_data) - 1, " predictors. ",
  "Dropped near-constant drug columns: ",
  if (length(near_constant_drugs)) paste(near_constant_drugs, collapse = ", ") else "none"
)
