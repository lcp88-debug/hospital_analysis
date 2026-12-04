# Hospital readmission analysis

Which patient and encounter characteristics help predict whether a diabetic
patient is readmitted to hospital within 30 days? This project cleans the
*Diabetes 130-US Hospitals (1999-2008)* dataset and uses a cross-validated
logistic lasso to select features for later models (logistic regression, LDA).

## Results so far

![Cross-validated AUC along the lasso path](lasso_cv_plot.png)

| Model | CV AUC | Columns kept (of 33) | Model terms |
|---|---|---|---|
| Selected (`lambda.1se`) | 0.639 | 8 | 13 |
| Highest AUC (`lambda.min`) | 0.645 | 27 | 87 |

![GLM and LDA AUC](glm_auc_plot.png)

| Model | CV AUC | Columns kept (of 33) | Model terms |
|---|---|---|---|
| LDA | 0.6384 |
| GLM| 0.6376 |

The selected columns are `feature`, `age`, `time_in_hospital`, `num_lab_procedures`,
`number_inpatient`, `diag_2`, `number_diagnoses`, `diabetes_med`, and 
`discharge_disposition`.

An AUC of about 0.64 is modest (0.5 is random guessing). These are
cross-validation results on the training set; the test set is reserved for the
final model comparison.

## Getting started

1. Install R (developed on 4.4.2) and the packages:

   ```r
   install.packages(c("tidyverse", "janitor", "glmnet"))
   ```

2. Download the dataset from the
   [UCI Machine Learning Repository](https://archive.ics.uci.edu/dataset/296/diabetes+130-us+hospitals+for+years+1999-2008)
   and put `diabetic_data.csv` and `IDS_mapping.csv` in `data/`.

3. From the project folder, run:

   ```sh
   Rscript glm_and_lda.R
   ```

   This runs the whole pipeline, since the files depend on each other. 
   `glm_and_lda.R` calls lasso, which calls `pre_lasso.R`, which calls `data_cleaning.R`.
   Running the code takes a minute or two.

## Files

| File | Purpose |
|---|---|
| `Data cleaning.R` | Keeps each patient's first encounter, removes death/hospice discharges, joins ID descriptions, creates the `readmitted_30d` target |
| `prelasso.R` | Groups ICD-9 codes and rare specialties, drops near-constant drug columns, makes missing values an explicit level |
| `lasso.R` | Stratified 70/30 split (fixed seed), 10-fold CV lasso, feature selection, plot |
| `glm_and_lda.R` | Logistic regression and linear discriminant analysis methods using test/training split from lasso.R. AUC comparison of the two using test data. |


Each script sources the one above it, so only `glm_and_lda.R` needs to be run.

### Generated outputs

| Output | Contents |
|---|---|
| `data/train.rds`, `data/test.rds` | 48,980 training and 20,993 test patients |
| `data/selected_features.rds` | Names of the selected columns |
| `data/*.csv` copies of the above | For viewing in Excel and similar |
| `lasso_cv_plot.png` | The plot above |
| `lda_auc_plot.png` | Plots AUC of LDA |
| `glm_auc_plot.png` | Plots AUC of logistic regression |
| `lda_git_plot.png` | Shows how poorly separated the response classes are |


`.rds` is R's binary format: read it with `readRDS("data/train.rds")`. Use the
`.rds` files for modelling, since the CSVs do not preserve factor levels.

Nothing in `data/` is tracked by git.

## Data source

Clore, J., Cios, K., DeShazo, J., & Strack, B. (2014). *Diabetes 130-US
Hospitals for Years 1999-2008* [Dataset]. UCI Machine Learning Repository.
https://doi.org/10.24432/C5230J

The ICD-9 grouping follows Strack et al. (2014), *Impact of HbA1c Measurement on
Hospital Readmission Rates*, BioMed Research International.
https://doi.org/10.1155/2014/781670

## License

Code is under the [MIT License](LICENSE). The dataset has its own terms; see
the UCI page.
