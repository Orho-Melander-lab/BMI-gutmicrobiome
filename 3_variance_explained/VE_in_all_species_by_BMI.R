set.seed(1)

library(rio)
library(BiocParallel) 
library(glmnet)
library(caret)
library(tidyverse)
library(ggplot2)
library(readxl)
library(here)
library(vegan)

data <- readxl::read_xlsx(here::here("data_nds_filt_CLRtrans_9993_updated250208.xlsx"))


data <- data %>% 
  mutate(male = sex == 1)

data <- data %>%
  mutate(physical_activity_f = factor(physical_activity)) %>%
  relocate(physical_activity_f, .after = physical_activity)


#factor smoking
data <- data %>%
  mutate(smoking_f = factor(smoking)) %>%
  relocate(smoking_f, .after = smoking)


rownames(data) <- data$Data_sample_code
BMI <- data$BMI


## get the MGSs
# identify species columns
start <- which(colnames(data) == 'shannon_nds') + 1
species_cols <- colnames(data)[start:(ncol(data)-1)]

# species matrix
tax <- data[, species_cols]
Y <- as.matrix(tax)

# covariates
covariates <- data.frame(
  age = data$age,
  male = data$male,
  physical_activity_f = data$physical_activity_f,
  smoking_f = data$smoking_f,
  country_birth = data$country_birth,
  cohort = data$Cohort,
  metformin = data$metformin,
  diab_diag = data$diab_diag,
  fiber = data$Fiber
)

# phenotype
pheno <- data$BMI

X <- data.frame(
  BMI = pheno,
  age = covariates$age,
  male = covariates$male,
  physical_activity_f = covariates$physical_activity_f,
  smoking_f = covariates$smoking_f,
  country_birth = covariates$country_birth,
  cohort = covariates$cohort,
  metformin = covariates$metformin,
  diab_diag = covariates$diab_diag,
  fiber = covariates$fiber
)

rownames(Y) <- data$Data_sample_code

rownames(X) <- data$Data_sample_code

#identical(rownames(Y), rownames(X))

#participants with missing values --> omit
complete_idx <- complete.cases(X) & complete.cases(Y)

sum(complete_idx)

X_complete <- X[complete_idx, ]
Y_complete <- Y[complete_idx, ]


rda_bmi <- rda(Y_complete ~ BMI + Condition(age + male + physical_activity_f + smoking_f + country_birth + cohort + metformin + diab_diag + fiber), data = X_complete)

# significance test, BMI effect only
#anova_res <- anova(rda_bmi, by = "term", permutations = 999) #0.001 *** BMI was associated with gut microbial composition (permutation test, p = 0.001), explaining a small but statistically robust fraction of variance (adjusted R² = 0.46%)


##### bootstrapping
rda_boot_fun <- function(Y_complete, X_complete, idx) {
  
  Yb <- Y_complete[idx, , drop = FALSE]
  Xb <- X_complete[idx, , drop = FALSE]
  
  model <- rda(Yb ~ BMI + Condition(age + male + physical_activity_f + smoking_f + country_birth + cohort + metformin + diab_diag + fiber), data = Xb)
  
  RsquareAdj(model)$adj.r.squared
}


n_boot <- 500
n <- nrow(Y_complete)

boot_r2 <- numeric(n_boot)

# ensure directory exists
if (!dir.exists("results")) dir.create("results")

for (b in seq_len(n_boot)) {
  
  idx <- sample.int(n, replace = TRUE)
  
  boot_r2[b] <- rda_boot_fun(Y_complete, X_complete, idx)
  
  # progress print
  if (b %% 10 == 0) print(paste("Bootstrap", b))
  
  # save every 50 iterations
  if (b %% 50 == 0) {
    
    current <- data.frame(
      iteration = seq_len(b),
      adj_r2 = boot_r2[1:b]
    )
    
    file_name <- paste0("rda_bootstrap_up_to_", b, ".csv")
    
    write.csv(
      current,
      file.path("results","results_rda", file_name),
      row.names = FALSE
    )
    
    print(paste("Saved checkpoint at", b))
  }
}


boot_stats <- res_boot_df %>%
  dplyr::summarise(
    mean_boot = mean(adj_r2, na.rm = TRUE),
    stdev = sd(adj_r2, na.rm = TRUE)
  )

critical_value <- qnorm(0.975)  # two-sided 95% CI

rda_summary_df <- data.frame(
  term = "BMI",
  adj_r2 = RsquareAdj(rda_bmi)$adj.r.squared
) %>%
  dplyr::mutate(
    mean_r2_boot = boot_stats$mean_boot,
    ci_low = adj_r2 - critical_value * boot_stats$stdev,
    ci_high = adj_r2 + critical_value * boot_stats$stdev
  ) %>%
  dplyr::select(term, adj_r2, mean_r2_boot, ci_low, ci_high)

export(rda_summary_df, file = here::here("results/results_rda/VE_by_BMI_in_all_species_RDA_with_CI.xlsx"))


