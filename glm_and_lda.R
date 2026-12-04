
source("lasso.R")

# test data and training data
train <- readRDS("data/train.rds")
test  <- readRDS("data/test.rds")
selected_features <- readRDS("data/selected_features.rds")

train$readmitted_30d <- as.factor(train$readmitted_30d)  
test$readmitted_30d <- as.factor(test$readmitted_30d)  

names(train)
dim(train)
summary(train)

# Logistic Regression

glm.fit=glm(readmitted_30d~.,data = train[, c(selected_features, "readmitted_30d")],family=binomial)
summary(glm.fit)
coef(glm.fit)
glm.fit$coefficients
summary(glm.fit)$coef
summary(glm.fit)$coef[,4]
glm.probs=predict(glm.fit,test, type="response")
glm.pred=rep("0",nrow(test))
glm.pred[glm.probs>.5]="1"
contrasts(train$readmitted_30d)

table(Predicted = glm.pred, Actual = test$readmitted_30d)
#          Actual
# Predicted     0     1
#         0 19095  1878
#         1    14     6
(19095+6)/20993 # percentage of correct predictions for test samples
mean(glm.pred==test$readmitted_30d) # 0.9098747 = (19095+6)/20993

# Linear Discriminant Analysis

lda.fit=MASS::lda(readmitted_30d~.,data = train[, c(selected_features, "readmitted_30d")])
lda.fit
lda.pred=predict(lda.fit, test)
names(lda.pred)
lda.class=lda.pred$class
table(Predicted = lda.class, Actual = test$readmitted_30d)
#          Actual
# Predicted     0     1
#         0 19024  1842
#         1    85    42
(19024+42)/20993 # percentage of correct predictions for test samples
mean(lda.class==test$readmitted_30d) # 0.9082075 = (19024+42)/20993

# Because the two histograms overlap heavily, we can see that the response
# classes are poorly separated.
plot(lda.fit)

# It seems as though the LDA and logistic regression are not very effective,
# because as a baseline, only about 9% of patients are readmitted, so our
# models fail to beat a model that always classifies as not readmitted.
mean(test$readmitted_30d == "0") 

# Analysis using AUC

library(pROC)

roc_lda <- roc(test$readmitted_30d, lda.pred$posterior[, "1"], levels = c("0", "1"))
roc_glm <- roc(test$readmitted_30d, glm.probs, levels = c("0", "1"))

# Plot of AUC: false positive rate (1-specificity) on the x-axis, and true positive
# rate (sensitivity) on the y-axis. Both AUCs are very similar, meaning the
# models perform practically the same on this data.
plot(roc_lda, legacy.axes = TRUE, col = "black", lwd = 2,
     main = "ROC Curves for Predicting 30-Day Readmission\n(Test Set)",
     xlab = "False positive rate (1 - specificity)",
     ylab = "True positive rate (sensitivity)",)
plot(roc_glm, add = TRUE, col = "red", lwd = 2)

legend("bottomright", bty = "n", lwd = 2, col = c("black", "red"),
       legend = c(sprintf("LDA (AUC = %.4f)", auc(roc_lda)),
                  sprintf("Logistic regression (AUC = %.4f)", auc(roc_glm))))

auc(roc_lda) # Area under the curve: 0.6384
auc(roc_glm) # Area under the curve: 0.6376

# Confidence intervals
ci.auc(roc_glm)
ci.auc(roc_lda)

# Model comparison
roc.test(roc_lda, roc_glm)
# 	DeLong's test for two correlated ROC curves
# 
# data:  roc_lda and roc_glm
# Z = 0.85668, p-value = 0.3916
# alternative hypothesis: true difference in AUC is not equal to 0
# 95 percent confidence interval:
#  -0.001004073  0.002563347
# sample estimates:
# AUC of roc1 AUC of roc2 
#   0.6384098   0.6376301 
