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

# --- 1. Stratified 70/30 split -------------------------------------------------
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

# --- 2. Design matrix (one dummy per level, so any level can be selected) ------
predictors <- setdiff(names(train), "readmitted_30d")
factor_cols <- predictors[map_lgl(train[predictors], is.factor)]

X <- model.matrix(
  ~ . - 1,
  data = train[predictors],
  contrasts.arg = map(set_names(factor_cols), \(col) contrasts(train[[col]], contrasts = FALSE))
)
y <- train$readmitted_30d

# Map each dummy column back to its original column
dummy_to_col <- predictors[attr(X, "assign")]

# --- 3. Cross-validated logistic lasso -----------------------------------------
# Stratified fold assignment so every fold has ~the same readmission rate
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

# --- 4. Column-level selection --------------------------------------------------
kept_columns <- function(s) {
  b <- coef(cv_fit, s = s)[-1, 1]           # drop intercept
  unique(dummy_to_col[match(names(b)[b != 0], colnames(X))])
}

selected_1se <- kept_columns("lambda.1se")
selected_min <- kept_columns("lambda.min")

# Preserve original column order
selected_features <- predictors[predictors %in% selected_1se]
saveRDS(selected_features, "data/selected_features.rds")
write_csv(tibble(feature = selected_features), "data/selected_features.csv")

# --- 5. Annotated CV plot -------------------------------------------------------
auc_at <- function(s) cv_fit$cvm[cv_fit$lambda == cv_fit[[s]]]

cv_df <- tibble(
  x = -log(cv_fit$lambda), auc = cv_fit$cvm,
  lo = cv_fit$cvlo, hi = cv_fit$cvup, terms = cv_fit$nzero
)

picks <- tibble(
  s     = c("lambda.1se", "lambda.min"),
  name  = c("Selected model\n(lambda.1se)", "Highest AUC\n(lambda.min)"),
  ncols = c(length(selected_1se), length(selected_min)),
  color = c("#257de0", "#666666")
) |>
  mutate(
    x     = map_dbl(s, \(k) -log(cv_fit[[k]])),
    auc   = map_dbl(s, auc_at),
    terms = map_dbl(s, \(k) cv_fit$nzero[cv_fit$lambda == cv_fit[[k]]]),
    label = sprintf("%s\nAUC %.3f\n%d of %d columns\n(%d model terms)",
                    name, auc, ncols, length(predictors), as.integer(terms))
  )

# Top axis: number of non-zero terms at evenly spaced points along the path
top_idx <- unique(round(seq(1, nrow(cv_df), length.out = 10)))

cv_plot <- ggplot(cv_df, aes(x, auc)) +
  geom_hline(yintercept = 0.5, color = "#c2c2c2") +
  annotate("text", x = max(cv_df$x), y = 0.5, label = "0.5 = random guessing",
           hjust = 1, vjust = -0.6, size = 3.6, color = "#666666") +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#257de0", alpha = 0.15) +
  geom_segment(data = picks, aes(x = x, xend = x, y = 0.5, yend = auc),
               color = picks$color, linetype = "dashed") +
  geom_line(color = "#257de0", linewidth = 0.9) +
  geom_point(data = picks, color = "white", size = 5.5) +
  geom_point(data = picks, color = picks$color, size = 4) +
  geom_text(data = picks, aes(x = x + 0.08, y = 0.585, label = label),
            hjust = 0, size = 3.9, lineheight = 1.1, color = "#191919") +
  scale_x_continuous(
    name = "\u2190 stronger penalty, simpler model      -log(lambda)      weaker penalty, more complex model \u2192",
    sec.axis = dup_axis(
      name = "Number of terms in the model (each category level counts as one term)",
      breaks = cv_df$x[top_idx], labels = cv_df$terms[top_idx]
    )
  ) +
  scale_y_continuous(name = "Cross-validated AUC (higher is better)",
                     breaks = seq(0.5, 0.7, 0.02), labels = \(v) sprintf("%.2f", v)) +
  labs(
    title = sprintf("%d of %d columns predict 30-day readmission nearly as well as %d",
                    length(selected_1se), length(predictors), length(selected_min)),
    subtitle = sprintf(
      "Logistic lasso, 10-fold cross-validation on %s training patients (%.1f%% readmitted within 30 days)",
      format(nrow(train), big.mark = ","), 100 * mean(train$readmitted_30d)),
    caption = paste0(
      "Line: mean AUC across folds. Shaded band: \u00b11 standard error. ",
      "AUC is the chance that a random readmitted patient is scored above a random non-readmitted one.\n",
      "lambda.1se is the simplest model whose AUC is within one standard error of the highest. ",
      "Vertical axis starts at 0.5, not 0.\n",
      str_wrap(paste("Selected columns:", paste(selected_features, collapse = ", ")), 145))
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", color = "#191919", size = 17),
    plot.subtitle = element_text(color = "#666666", margin = margin(b = 12)),
    plot.caption = element_text(color = "#666666", hjust = 0, size = 9.5,
                                lineheight = 1.2, margin = margin(t = 12)),
    plot.title.position = "plot", plot.caption.position = "plot",
    axis.title = element_text(color = "#666666", size = 11),
    axis.title.x.top = element_text(margin = margin(b = 8)),
    axis.title.x.bottom = element_text(margin = margin(t = 8)),
    axis.text = element_text(color = "#666666"),
    panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "#e7e7e7", linewidth = 0.3),
    plot.margin = margin(16, 20, 12, 16)
  )

ggsave("lasso_cv_plot.png", cv_plot, width = 11, height = 7.5, dpi = 200, bg = "white")

# --- 6. Summary -----------------------------------------------------------------

cat("\n================ LASSO SUMMARY ================\n")
cat(sprintf("Train: %d rows (%.1f%% readmitted)  |  Test: %d rows (%.1f%% readmitted)\n",
            nrow(train), 100 * mean(train$readmitted_30d),
            nrow(test),  100 * mean(test$readmitted_30d)))
cat(sprintf("lambda.1se = %.5f  (CV AUC %.4f)  <- used for selection\n",
            cv_fit$lambda.1se, auc_at("lambda.1se")))
cat(sprintf("lambda.min = %.5f  (CV AUC %.4f)\n",
            cv_fit$lambda.min, auc_at("lambda.min")))

cat(sprintf("\nKEPT (%d of %d columns):\n", length(selected_features), length(predictors)))
cat(paste0("  ", selected_features, collapse = "\n"), "\n")

dropped <- setdiff(predictors, selected_features)
cat(sprintf("\nDROPPED (%d columns):\n", length(dropped)))
cat(paste0("  ", dropped, collapse = "\n"), "\n")

borderline <- setdiff(selected_min, selected_1se)
cat("\nBORDERLINE (kept at lambda.min, dropped at lambda.1se):\n")
cat(if (length(borderline)) paste0("  ", borderline, collapse = "\n") else "  none", "\n")

nz <- coef(cv_fit, s = "lambda.1se")[, 1]
nz <- nz[nz != 0]
cat("\nNON-ZERO COEFFICIENTS at lambda.1se (log-odds, sorted by size):\n")
print(round(nz[order(-abs(nz))], 4))

cat("\nSaved: data/train.rds, data/test.rds, data/selected_features.rds (plus .csv copies), lasso_cv_plot.png\n")
