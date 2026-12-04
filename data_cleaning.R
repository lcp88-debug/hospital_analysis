library(tidyverse)
library(janitor)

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
    # Maintain medical_specialty and label missing values as "Missing"
    medical_specialty = replace_na(as.character(medical_specialty), "Missing"),
    medical_specialty = if_else(medical_specialty == "?", "Missing", medical_specialty),
    medical_specialty = as.factor(medical_specialty),
    
    # Create binary target for 30-day readmission
    readmitted_30d = if_else(readmitted == "<30", 1, 0),
    
    # Clean age brackets
    age = as.factor(str_remove_all(age, "\\[|\\)"))
  )

# 4. Inspect the cleaned result
glimpse(clean_diabetes)
