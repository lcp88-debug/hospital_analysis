# lasso.R
# Logistic lasso as a feature-selection step for later logistic regression / LDA.
#
# Outputs:
#   data/train.rds, data/test.rds   -- stratified 70/30 split (fixed seed)
#   data/selected_features.rds      -- character vector of columns to keep
#   lasso_cv_plot.png               -- annotated CV AUC vs. -log(lambda)
#   data/*.csv                      -- CSV copies of the .rds files, for viewing in
#                                      Excel etc. (use the .rds files in R: they
#                                      preserve factor levels)
#
# Lasso only ever sees the training set. The test set is reserved for the final
# comparison of later models.

library(glmnet)
source("pre_lasso.R")

SEED <- 2026
set.seed(SEED)

# stratified 70 30 split
model_data <- model_data |> mutate(.row = row_number())

train <- model_data |>
  group_by(readmitted_30d) |>
  slice_sample(prop = 0.7) |>
  ungroup()
test <- model_data |> filter(!.row %in% train$.row)

train <- train |> select(-.row)
test  <- test  |> select(-.row)

saveRDS(train, "data/train.rds")
saveRDS(test,  "data/test.rds")
write_csv(train, "data/train.csv")
write_csv(test,  "data/test.csv")

# making the feature matrix
predictors <- setdiff(names(train), "readmitted_30d")
factor_cols <- predictors[map_lgl(train[predictors], is.factor)]

X <- model.matrix(
  ~ . - 1,
  data = train[predictors],
  contrasts.arg = map(set_names(factor_cols), \(col) contrasts(train[[col]], contrasts = FALSE))
)
y <- train$readmitted_30d

dummy_to_col <- predictors[attr(X, "assign")]

# lasso-time!
# Stratified fold assignment so every fold has similar readmission rate
foldid <- integer(length(y))
for (cls in unique(y)) {
  idx <- which(y == cls)
  foldid[idx] <- sample(rep_len(1:10, length(idx)))
}

cv_fit <- cv.glmnet(
  X, y,
  family = "binomial",
  alpha = 1,
  type.measure = "auc",
  foldid = foldid
)

# column-level selection
kept_columns <- function(s) {
  b <- coef(cv_fit, s = s)[-1, 1]           # drop intercept
  unique(dummy_to_col[match(names(b)[b != 0], colnames(X))])
}

selected_1se <- kept_columns("lambda.1se")
selected_min <- kept_columns("lambda.min")

# preserve original column order
selected_features <- predictors[predictors %in% selected_1se]
saveRDS(selected_features, "data/selected_features.rds")
write_csv(tibble(feature = selected_features), "data/selected_features.csv")
