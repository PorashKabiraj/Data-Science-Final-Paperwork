missing_tokens <- c("[Not Available]", "[Not Applicable]", "[Discrepancy]",
                    "[Unknown]", "[Not Evaluated]", "NA", "#N/A", "")

cancer_df <- read.csv("CancerdataOS(TCGA-CDR).csv",
                      stringsAsFactors = FALSE,
                      na.strings = missing_tokens)

head(cancer_df)
str(cancer_df)

cancer_df <- cancer_df[is.na(cancer_df$Redaction) | cancer_df$Redaction != "Redacted", ]
cancer_df <- cancer_df[!is.na(cancer_df$OS), ]

s <- cancer_df$ajcc_pathologic_tumor_stage
s[is.na(s)] <- cancer_df$clinical_stage[is.na(s)]
s <- trimws(s)

stage_clean <- rep("Other", length(s))
stage_clean[is.na(s)] <- "Missing"
stage_clean[s %in% c("Stage IV", "Stage IVA", "Stage IVB", "Stage IVC", "IVa", "IVb")] <- "Stage_IV"
stage_clean[s %in% c("Stage III", "Stage IIIA", "Stage IIIB", "Stage IIIC", "Stage IIIC1", "Stage IIIC2", "III")] <- "Stage_III"
stage_clean[s %in% c("Stage II", "Stage IIA", "Stage IIA1", "Stage IIA2", "Stage IIB", "Stage IIC", "IIa", "IIb")] <- "Stage_II"
stage_clean[s %in% c("Stage I", "Stage IA", "Stage IA1", "Stage IA2", "Stage IB", "Stage IB1", "Stage IB2", "Stage IC", "Stage 0", "IS", "Stage IS", "I")] <- "Stage_I_0_IS"
cancer_df$stage_unified <- stage_clean


keep_cols <- c("OS", "type", "age_at_initial_pathologic_diagnosis",
               "gender", "race", "stage_unified", "histological_grade")
cancer_df <- cancer_df[, keep_cols]

cancer_df$OS <- factor(ifelse(cancer_df$OS == 1, "Deceased", "Alive"),
                       levels = c("Alive", "Deceased"))

print(table(cancer_df$OS))
print(table(cancer_df$stage_unified))
print(colSums(is.na(cancer_df)))

head(cancer_df)

set.seed(42)
alive_idx    <- which(cancer_df$OS == "Alive")
deceased_idx <- which(cancer_df$OS == "Deceased")

train_idx <- c(
  sample(alive_idx,    size = round(0.80 * length(alive_idx))),
  sample(deceased_idx, size = round(0.80 * length(deceased_idx)))
)

train_df <- cancer_df[train_idx, ]
test_df  <- cancer_df[-train_idx, ]

train_df$age_at_initial_pathologic_diagnosis <- as.numeric(train_df$age_at_initial_pathologic_diagnosis)
test_df$age_at_initial_pathologic_diagnosis  <- as.numeric(test_df$age_at_initial_pathologic_diagnosis)

age_median <- median(train_df$age_at_initial_pathologic_diagnosis, na.rm = TRUE)
train_df$age_at_initial_pathologic_diagnosis[is.na(train_df$age_at_initial_pathologic_diagnosis)] <- age_median
test_df$age_at_initial_pathologic_diagnosis[is.na(test_df$age_at_initial_pathologic_diagnosis)]   <- age_median

age_mean <- mean(train_df$age_at_initial_pathologic_diagnosis)
age_sd   <- sd(train_df$age_at_initial_pathologic_diagnosis)

train_df$age_at_initial_pathologic_diagnosis <- (train_df$age_at_initial_pathologic_diagnosis - age_mean) / age_sd
test_df$age_at_initial_pathologic_diagnosis  <- (test_df$age_at_initial_pathologic_diagnosis - age_mean) / age_sd

cat_cols <- c("type", "gender", "race", "stage_unified", "histological_grade")
for (col in cat_cols) {
  train_df[[col]][is.na(train_df[[col]])] <- "Missing"
  test_df[[col]][is.na(test_df[[col]])]   <- "Missing"
  
  lvls <- union(unique(train_df[[col]]), unique(test_df[[col]]))
  train_df[[col]] <- factor(train_df[[col]], levels = lvls)
  test_df[[col]]  <- factor(test_df[[col]], levels = lvls)
}

cat("Train rows:", nrow(train_df), "| Test rows:", nrow(test_df), "\n")
cat("Total NAs in train:", sum(is.na(train_df)), "| Total NAs in test:", sum(is.na(test_df)), "\n")
print(prop.table(table(train_df$OS)))
print(prop.table(table(test_df$OS)))


plotdf <- rbind(train_df, test_df)


barplot(table(plotdf$OS),
        col = c("skyblue", "tomato"),
        main = "Overall Survival (OS) Count",
        xlab = "Status", ylab = "Patients")

slices <- table(plotdf$OS)
lbls   <- names(slices)
pct    <- round(slices / sum(slices) * 100)
lbls2  <- paste(lbls, " ", pct, "%", sep = "")
pie(slices, labels = lbls2,
    col = c("skyblue", "tomato"),
    main = "Overall Survival Percentage")


x <- na.omit(plotdf$age_at_initial_pathologic_diagnosis)
h <- hist(x, breaks = 15, col = "skyblue",
          xlab = "Age (Standardized)",
          main = "Age Histogram with Normal Curve")


top10 <- sort(table(plotdf$type), decreasing = TRUE)[1:10]
barplot(top10, horiz = TRUE, las = 1,
        col = "steelblue",
        main = "Top 10 Cancer Types by Patient Count",
        xlab = "Number of Patients")

install.packages("rpart")
install.packages("randomForest")
install.packages("naivebayes")

write.csv(plotdf, "Preprocessed_CancerdataOS.csv", row.names = FALSE)

install.packages("randomForest")
library(nnet)
library(e1071)
library(neuralnet)
library(naivebayes)
library(rpart)
library(randomForest)

log_model <- glm(OS ~ ., data = train_df, family = binomial)
log_prob  <- predict(log_model, newdata = test_df, type = "response")
log_pred  <- factor(ifelse(log_prob >= 0.5, "Deceased", "Alive"),
                    levels = c("Alive", "Deceased"))

log_cm <- table(Predicted = log_pred, Actual = test_df$OS)
print(log_cm)

log_acc  <- mean(log_pred == test_df$OS)
log_prec <- log_cm["Deceased", "Deceased"] / sum(log_cm["Deceased", ])
log_rec  <- log_cm["Deceased", "Deceased"] / sum(log_cm[, "Deceased"])
log_f1   <- 2 * log_prec * log_rec / (log_prec + log_rec)

print(log_acc)
print(log_prec)
print(log_rec)
print(log_f1)



nb_model <- naive_bayes(OS ~ ., data = train_df, laplace = 1)
nb_pred  <- predict(nb_model, newdata = test_df)

nb_cm <- table(Predicted = nb_pred, Actual = test_df$OS)
print(nb_cm)

nb_acc  <- mean(nb_pred == test_df$OS)
nb_prec <- nb_cm["Deceased", "Deceased"] / sum(nb_cm["Deceased", ])
nb_rec  <- nb_cm["Deceased", "Deceased"] / sum(nb_cm[, "Deceased"])
nb_f1   <- 2 * nb_prec * nb_rec / (nb_prec + nb_rec)
print(nb_acc)
print(nb_prec)
print(nb_rec)
print(nb_f1)


set.seed(42)
ann_model <- nnet(OS ~ ., data = train_df, size = 5, decay = 0.01, maxit = 300, trace = FALSE)
ann_pred  <- factor(predict(ann_model, newdata = test_df, type = "class"),
                    levels = c("Alive", "Deceased"))

ann_cm <- table(Predicted = ann_pred, Actual = test_df$OS)
print(ann_cm)

ann_acc  <- mean(ann_pred == test_df$OS)
ann_prec <- ann_cm["Deceased", "Deceased"] / sum(ann_cm["Deceased", ])
ann_rec  <- ann_cm["Deceased", "Deceased"] / sum(ann_cm[, "Deceased"])
ann_f1   <- 2 * ann_prec * ann_rec / (ann_prec + ann_rec)
print(ann_acc)
print(ann_prec)
print(ann_rec)
print(ann_f1)


set.seed(42)

svm_model <- svm(
  OS ~ .,
  data = train_df,
  kernel = "radial",
  probability = TRUE
)

svm_pred <- predict(
  svm_model,
  newdata = test_df,
  probability = TRUE
)

svm_prob <- attr(svm_pred, "probabilities")[, "Deceased"]

svm_cm <- table(Predicted = svm_pred, Actual = test_df$OS)
print(svm_cm)

svm_acc  <- mean(svm_pred == test_df$OS)
svm_prec <- svm_cm["Deceased", "Deceased"] / sum(svm_cm["Deceased", ])
svm_rec  <- svm_cm["Deceased", "Deceased"] / sum(svm_cm[, "Deceased"])
svm_f1   <- 2 * svm_prec * svm_rec / (svm_prec + svm_rec)

print(svm_acc)
print(svm_prec)
print(svm_rec)
print(svm_f1)


set.seed(42)

dt_model <- rpart(
  OS ~ .,
  data = train_df,
  method = "class"
)

dt_pred <- predict(
  dt_model,
  newdata = test_df,
  type = "class"
)

dt_prob <- predict(
  dt_model,
  newdata = test_df,
  type = "prob"
)[, "Deceased"]

dt_cm <- table(Predicted = dt_pred, Actual = test_df$OS)
print(dt_cm)

dt_acc  <- mean(dt_pred == test_df$OS)
dt_prec <- dt_cm["Deceased", "Deceased"] / sum(dt_cm["Deceased", ])
dt_rec  <- dt_cm["Deceased", "Deceased"] / sum(dt_cm[, "Deceased"])
dt_f1   <- 2 * dt_prec * dt_rec / (dt_prec + dt_rec)

print(dt_acc)
print(dt_prec)
print(dt_rec)
print(dt_f1)


set.seed(42)

rf_model <- randomForest(
  OS ~ .,
  data = train_df,
  ntree = 500,
  importance = TRUE
)

rf_pred <- predict(
  rf_model,
  newdata = test_df,
  type = "class"
)

rf_prob <- predict(
  rf_model,
  newdata = test_df,
  type = "prob"
)[, "Deceased"]

rf_cm <- table(Predicted = rf_pred, Actual = test_df$OS)
print(rf_cm)

rf_acc  <- mean(rf_pred == test_df$OS)
rf_prec <- rf_cm["Deceased", "Deceased"] / sum(rf_cm["Deceased", ])
rf_rec  <- rf_cm["Deceased", "Deceased"] / sum(rf_cm[, "Deceased"])
rf_f1   <- 2 * rf_prec * rf_rec / (rf_prec + rf_rec)

print(rf_acc)
print(rf_prec)
print(rf_rec)
print(rf_f1)


importance(rf_model)
varImpPlot(rf_model)



results <- data.frame(
  Model = c(
    "Logistic Regression",
    "Naive Bayes",
    "ANN",
    "SVM",
    "Decision Tree",
    "Random Forest"
  ),
  
  Accuracy = round(c(
    log_acc, nb_acc, ann_acc,
    svm_acc, dt_acc, rf_acc
  ) * 100, 2),
  
  Precision = round(c(
    log_prec, nb_prec, ann_prec,
    svm_prec, dt_prec, rf_prec
  ), 4),
  
  Recall = round(c(
    log_rec, nb_rec, ann_rec,
    svm_rec, dt_rec, rf_rec
  ), 4),
  
  F1_Score = round(c(
    log_f1, nb_f1, ann_f1,
    svm_f1, dt_f1, rf_f1
  ), 4)
)

print(results)


cutoff <- 0.35

log_prob <- predict(log_model, newdata = test_df, type = "response")

nb_prob <- predict(
  nb_model,
  newdata = test_df,
  type = "prob"
)[, "Deceased"]

ann_prob <- as.numeric(
  predict(ann_model, newdata = test_df, type = "raw")
)

score_model <- function(probs, actual, th) {
  pred <- factor(ifelse(probs >= th, "Deceased", "Alive"), levels = c("Alive", "Deceased"))
  cm   <- table(Predicted = pred, Actual = actual)
  acc  <- mean(pred == actual) * 100
  prec <- cm["Deceased", "Deceased"] / sum(cm["Deceased", ])
  rec  <- cm["Deceased", "Deceased"] / sum(cm[, "Deceased"])
  f1   <- 2 * prec * rec / (prec + rec)
  c(Accuracy = round(acc, 2), Precision = round(prec, 4),
    Recall = round(rec, 4), F1_Score = round(f1, 4))
}

resultsup <- rbind(
  
  Logistic_Regression =
    score_model(log_prob, test_df$OS, cutoff),
  
  Naive_Bayes =
    score_model(nb_prob, test_df$OS, cutoff),
  
  ANN =
    score_model(ann_prob, test_df$OS, cutoff),
  
  SVM =
    score_model(svm_prob, test_df$OS, cutoff),
  
  Decision_Tree =
    score_model(dt_prob, test_df$OS, cutoff),
  
  Random_Forest =
    score_model(rf_prob, test_df$OS, cutoff)
)

print(resultsup)


fourfoldplot(log_cm,
             color = c("tomato", "skyblue"),
             main = "Confusion Matrix: Logistic Regression (Cutoff:0.5)")

fourfoldplot(nb_cm,
             color = c("tomato", "skyblue"),
             main = "Confusion Matrix: Naive Bayes (Cutoff:0.5)")

fourfoldplot(ann_cm,
             color = c("tomato", "skyblue"),
             main = "Confusion Matrix: ANN (Cutoff:0.5)")

fourfoldplot(
  svm_cm,
  color = c("tomato", "skyblue"),
  main = "Confusion Matrix: SVM"
)


fourfoldplot(
  dt_cm,
  color = c("tomato", "skyblue"),
  main = "Confusion Matrix: Decision Tree"
)

fourfoldplot(
  rf_cm,
  color = c("tomato", "skyblue"),
  main = "Confusion Matrix: Random Forest"
)

f1_scores <- resultsup[, "F1_Score"]

names(f1_scores) <- c(
  "Logistic Reg",
  "Naive Bayes",
  "ANN",
  "SVM",
  "Decision Tree",
  "Random Forest"
)

barplot(
  f1_scores,
  col = c(
    "steelblue", "orange", "seagreen",
    "purple", "tomato", "gold"
  ),
  ylim = c(0, 1),
  main = "Model F1-Score Comparison (Cutoff = 0.35)",
  ylab = "F1-Score",
  las = 2
)



f1_scores0.5<- results[, "F1_Score"]

names(f1_scores0.5) <- c(
  "Logistic Reg",
  "Naive Bayes",
  "ANN",
  "SVM",
  "Decision Tree",
  "Random Forest"
)

barplot(
  f1_scores0.5,
  col = c(
    "steelblue", "orange", "seagreen",
    "purple", "tomato", "gold"
  ),
  ylim = c(0, 1),
  main = "Model F1-Score Comparison (Cutoff = 0.5)",
  ylab = "F1-Score",
  las = 2
)

write.csv(train_df, "Trained_CancerdataOS.csv", row.names = FALSE)
write.csv(test_df, "Testing_CancerdataOS.csv", row.names = FALSE)