# =============================================================================
# Reproducible Analysis Script
# Urban noise does not alter spectral characteristics but increases element 
# delivery rate in the territorial song of the Austral Thrush (Turdus falcklandii)
#
# Barrientos, Sandvig & Norambuena
# Nature Conservation
# =============================================================================

# -----------------------------------------------------------------------------
# 1. Setup and Load Packages
# -----------------------------------------------------------------------------

# install.packages(c("lme4", "lmerTest", "glmmTMB", "MuMIn", "DHARMa", 
#                    "performance", "ggplot2", "dplyr", "tidyr", "corrplot"))

library(lme4)
library(lmerTest)
library(glmmTMB)
library(MuMIn)
library(DHARMa)
library(performance)
library(ggplot2)
library(dplyr)
library(tidyr)
library(corrplot)

# -----------------------------------------------------------------------------
# 2. Load and Prepare Data
# -----------------------------------------------------------------------------

# Load the cleaned dataset
data <- read.csv("austral_thrush_song_data.csv")

# Convert categorical variables to factors
data$individual_id <- as.factor(data$individual_id)
data$ground_cover <- as.factor(data$ground_cover)

# Ground cover levels: 1 = grass, 2 = concrete, 3 = bare soil, 4 = mixture
levels(data$ground_cover) <- c("grass", "concrete", "bare_soil", "mixture")

# Verify data structure
str(data)

# -----------------------------------------------------------------------------
# 3. Descriptive Statistics
# -----------------------------------------------------------------------------

# Noise levels
cat("  Mean ± SE:", round(mean(data$noise_dba), 1), "±", 
    round(sd(data$noise_dba)/sqrt(length(unique(data$individual_id))), 1), "\n")
cat("  Range:", round(min(data$noise_dba), 1), "-", 
    round(max(data$noise_dba), 1), "\n")

# Bioacoustic variables
bioacoustic_vars <- c("duration_s", "min_freq_hz", "max_freq_hz", 
                       "peak_freq_hz", "n_elements", "elements_per_s")

cat("\nBioacoustic variables:\n")
for (var in bioacoustic_vars) {
  cat(sprintf("  %s: mean = %.2f, SD = %.2f\n", 
              var, mean(data[[var]]), sd(data[[var]])))
}

# Ground cover sample sizes
print(table(data$ground_cover))

# -----------------------------------------------------------------------------
# 4. Correlation Analysis
# -----------------------------------------------------------------------------

# Correlation among predictors
predictor_vars <- data[, c("noise_dba", "vegetation_cover", 
                            "built_up_area", "building_height_m")]
cor_predictors <- cor(predictor_vars)
print(round(cor_predictors, 3))

# Key correlation: vegetation vs built-up area
    round(cor(data$vegetation_cover, data$built_up_area), 3)

# Correlation among response variables
response_vars <- data[, c("duration_s", "n_elements")]
    
round(cor(data$duration_s, data$n_elements), 2)

# Save correlation plot
pdf("Figure_S3_correlation_matrix.pdf", width = 6, height = 6)
corrplot(cor_predictors, method = "number", type = "upper", 
         tl.col = "black", tl.srt = 45,
         title = "Correlation Matrix of Urban Disturbance Variables",
         mar = c(0, 0, 2, 0))
dev.off()

# -----------------------------------------------------------------------------
# 5. Principal Component Analysis
# -----------------------------------------------------------------------------

pca_result <- prcomp(predictor_vars, scale. = TRUE, center = TRUE)

# Summary
print(summary(pca_result))

# Loadings
print(round(pca_result$rotation, 3))

# Variance explained
eigenvalues <- pca_result$sdev^2
var_explained <- eigenvalues / sum(eigenvalues) * 100
round(var_explained[1], 1)
round(var_explained[2], 1)

# -----------------------------------------------------------------------------
# 6. Standardize Continuous Predictors
# -----------------------------------------------------------------------------

# Z-transform continuous predictors for model comparison
data$noise_z <- scale(data$noise_dba)[, 1]
data$veg_z <- scale(data$vegetation_cover)[, 1]
data$height_z <- scale(data$building_height_m)[, 1]

# -----------------------------------------------------------------------------
# 7. GLMM Analysis Function
# -----------------------------------------------------------------------------

run_glmm_analysis <- function(response_var, data, family = "gaussian") {
  
  cat("\n", paste(rep("=", 60), collapse = ""), "\n")
  cat("Response:", response_var, "\n")
  cat(paste(rep("=", 60), collapse = ""), "\n")
  
  # Build formula
  formula_str <- paste0(response_var, 
                        " ~ noise_z + veg_z + height_z + ground_cover + (1|individual_id)")
  
  # Fit global model
  if (family == "gaussian") {
    global_model <- lmer(as.formula(formula_str), 
                         data = data, 
                         REML = FALSE,
                         na.action = na.fail)
  } else if (family == "poisson") {
    global_model <- glmmTMB(as.formula(formula_str), 
                            data = data, 
                            family = poisson,
                            na.action = na.fail)
  }
  
  # Model selection with dredge
  model_set <- dredge(global_model, rank = "AICc")
  
  # Get models within delta AICc < 4
  top_models <- get.models(model_set, subset = delta < 4)
  cat("\nModels within delta AICc < 4:", length(top_models), "\n")
  
  # Model averaging
  if (length(top_models) > 1) {
    avg_model <- model.avg(top_models, fit = TRUE)
    cat("\nModel-averaged coefficients (full average):\n")
    print(summary(avg_model))
    coefficients <- coef(avg_model, full = TRUE)
    ci <- confint(avg_model, full = TRUE)
  } else {
    avg_model <- top_models[[1]]
    cat("\nSingle best model:\n")
    print(summary(avg_model))
    coefficients <- fixef(avg_model)
    ci <- confint(avg_model, method = "Wald")
  }
  
  # Calculate ICC
  if (family == "gaussian") {
    var_components <- as.data.frame(VarCorr(global_model))
    var_id <- var_components$vcov[1]
    var_resid <- var_components$vcov[2]
    icc <- var_id / (var_id + var_resid)
  } else {
    icc <- NA
  }
  cat("\nICC (individual):", round(icc, 3), "\n")
  
  # Return results
  return(list(
    global_model = global_model,
    model_set = model_set,
    avg_model = avg_model,
    coefficients = coefficients,
    ci = ci,
    icc = icc
  ))
}

# -----------------------------------------------------------------------------
# 8. Run GLMM Analyses for All Response Variables
# -----------------------------------------------------------------------------

# Duration
results_duration <- run_glmm_analysis("duration_s", data)

# Minimum frequency
results_min_freq <- run_glmm_analysis("min_freq_hz", data)

# Maximum frequency
results_max_freq <- run_glmm_analysis("max_freq_hz", data)

# Peak frequency
results_peak_freq <- run_glmm_analysis("peak_freq_hz", data)

# Number of elements (Poisson)
results_n_elements <- run_glmm_analysis("n_elements", data, family = "poisson")

# Elements per second
results_elements_per_s <- run_glmm_analysis("elements_per_s", data)

# -----------------------------------------------------------------------------
# 9. Test for Overdispersion (Poisson model)
# -----------------------------------------------------------------------------

poisson_model <- glmmTMB(n_elements ~ noise_z + veg_z + height_z + 
                           ground_cover + (1|individual_id),
                         data = data, family = poisson)
sim_resid <- simulateResiduals(poisson_model)
testDispersion(sim_resid)

# -----------------------------------------------------------------------------
# 10. Test Noise × Vegetation Interaction for Minimum Frequency
# -----------------------------------------------------------------------------

model_no_int <- lmer(min_freq_hz ~ noise_z + veg_z + height_z + 
                       ground_cover + (1|individual_id), 
                     data = data, REML = FALSE)
model_with_int <- lmer(min_freq_hz ~ noise_z * veg_z + height_z + 
                         ground_cover + (1|individual_id), 
                       data = data, REML = FALSE)

interaction_test <- anova(model_no_int, model_with_int)
print(interaction_test)
    round(interaction_test$Chisq[2], 2)
    round(interaction_test$`Pr(>Chisq)`[2], 3)

# -----------------------------------------------------------------------------
# 11. Power Analysis
# -----------------------------------------------------------------------------

# Calculate effective sample size
n_songs <- nrow(data)
n_individuals <- length(unique(data$individual_id))
mean_songs_per_ind <- n_songs / n_individuals
avg_icc <- 0.3  # Approximate average ICC across models

# Design effect
design_effect <- 1 + (mean_songs_per_ind - 1) * avg_icc
effective_n <- n_songs / design_effect

cat("Total songs:", n_songs, "\n")
cat("Number of individuals:", n_individuals, "\n")
cat("Mean songs per individual:", round(mean_songs_per_ind, 2), "\n")
cat("Assumed average ICC:", avg_icc, "\n")
cat("Design effect:", round(design_effect, 2), "\n")
cat("Effective sample size:", round(effective_n, 0), "\n")

# Power for detecting effect size f² = 0.088
# Using analytical formula for linear regression
k <- 4  # number of predictors
f2_threshold <- 0.088
lambda <- effective_n * f2_threshold
df1 <- k
df2 <- effective_n - k - 1

# Critical F value
f_crit <- qf(0.95, df1, df2)

# Power calculation using non-central F distribution
power <- 1 - pf(f_crit, df1, df2, ncp = lambda)
cat("\nPower to detect f² =", f2_threshold, ":", round(power * 100, 1), "%\n")

# -----------------------------------------------------------------------------
# 12. Figure 3: Noise vs Elements per Second
# -----------------------------------------------------------------------------

# Calculate individual means
ind_means <- data %>%
  group_by(individual_id) %>%
  summarise(
    noise = mean(noise_dba),
    elements_per_s = mean(elements_per_s),
    .groups = "drop"
  )

# Fit model for predictions
model_fig3 <- lmer(elements_per_s ~ noise_dba + (1|individual_id), 
                   data = data, REML = FALSE)

# Create prediction data
noise_range <- range(data$noise_dba)
pred_data <- data.frame(noise_dba = seq(noise_range[1], noise_range[2], length = 100))

# Get predictions with CI
pred_data$pred <- predict(model_fig3, newdata = pred_data, re.form = NA)
vcov_mat <- vcov(model_fig3)
X <- model.matrix(~ noise_dba, data = pred_data)
pred_var <- diag(X %*% vcov_mat %*% t(X))
pred_data$ci_lower <- pred_data$pred - 1.96 * sqrt(pred_var)
pred_data$ci_upper <- pred_data$pred + 1.96 * sqrt(pred_var)

# Create figure
fig3 <- ggplot() +
  geom_ribbon(data = pred_data, 
              aes(x = noise_dba, ymin = ci_lower, ymax = ci_upper),
              fill = "grey70", alpha = 0.5) +
  geom_line(data = pred_data, 
            aes(x = noise_dba, y = pred),
            color = "black", linewidth = 1) +
  geom_point(data = ind_means, 
             aes(x = noise, y = elements_per_s),
             size = 2.5, alpha = 0.7) +
  labs(x = "Ambient noise level (dBA)",
       y = "Element delivery rate (elements/s)") +
  scale_x_continuous(breaks = seq(40, 80, by = 10)) +
  theme_classic(base_size = 12) +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(color = "black"))

print(fig3)

# Save figure
ggsave("Figure_3_noise_vs_elements_per_s.pdf", fig3, 
       width = 5, height = 4, dpi = 300)
ggsave("Figure_3_noise_vs_elements_per_s.png", fig3, 
       width = 5, height = 4, dpi = 300)
ggsave("Figure_3_noise_vs_elements_per_s.tiff", fig3, 
       width = 5, height = 4, dpi = 300, compression = "lzw")

cat("Figure 3 saved.\n")

# -----------------------------------------------------------------------------
# 13. Figure S4: Noise vs Minimum Frequency (non-significant trend)
# -----------------------------------------------------------------------------

# Calculate individual means for min frequency
ind_means_freq <- data %>%
  group_by(individual_id) %>%
  summarise(
    noise = mean(noise_dba),
    min_freq = mean(min_freq_hz),
    .groups = "drop"
  )

# Fit model
model_figS4 <- lmer(min_freq_hz ~ noise_dba + (1|individual_id), 
                    data = data, REML = FALSE)

# Create prediction data
pred_data_freq <- data.frame(noise_dba = seq(noise_range[1], noise_range[2], length = 100))
pred_data_freq$pred <- predict(model_figS4, newdata = pred_data_freq, re.form = NA)
vcov_freq <- vcov(model_figS4)
X_freq <- model.matrix(~ noise_dba, data = pred_data_freq)
pred_var_freq <- diag(X_freq %*% vcov_freq %*% t(X_freq))
pred_data_freq$ci_lower <- pred_data_freq$pred - 1.96 * sqrt(pred_var_freq)
pred_data_freq$ci_upper <- pred_data_freq$pred + 1.96 * sqrt(pred_var_freq)

# Create figure
figS4 <- ggplot() +
  geom_ribbon(data = pred_data_freq, 
              aes(x = noise_dba, ymin = ci_lower, ymax = ci_upper),
              fill = "grey70", alpha = 0.5) +
  geom_line(data = pred_data_freq, 
            aes(x = noise_dba, y = pred),
            color = "black", linewidth = 1, linetype = "dashed") +
  geom_point(data = ind_means_freq, 
             aes(x = noise, y = min_freq),
             size = 2.5, alpha = 0.7) +
  labs(x = "Ambient noise level (dBA)",
       y = "Minimum frequency (Hz)") +
  scale_x_continuous(breaks = seq(40, 80, by = 10)) +
  theme_classic(base_size = 12) +
  theme(axis.title = element_text(face = "bold"),
        axis.text = element_text(color = "black"))

print(figS4)

ggsave("Figure_S4_noise_vs_min_freq.pdf", figS4, 
       width = 5, height = 4, dpi = 300)
ggsave("Figure_S4_noise_vs_min_freq.png", figS4, 
       width = 5, height = 4, dpi = 300)