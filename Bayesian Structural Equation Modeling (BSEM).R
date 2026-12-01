
# ============================================================
# Bayesian Structural Equation Modeling (BSEM)
# ============================================================

# 1. Load packages
library(blavaan)
library(lavaan)

set.seed(123)

# ============================================================
# 2. Read input data
# ============================================================

dat <- read.delim(
  "SEM1.txt",
  sep = "\t",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)

# Check observed variables
required_variables <- c(
  "XJ", "PRE", "v", "YSSX", "NMDS1", "fun"
)

missing_variables <- setdiff(
  required_variables,
  colnames(dat)
)

if (length(missing_variables) > 0) {
  stop(
    paste(
      "Missing observed variables:",
      paste(missing_variables, collapse = ", ")
    )
  )
}

# Check data type
if (!all(vapply(dat, is.numeric, logical(1)))) {
  stop("All input variables must be numeric.")
}

# Check missing and invalid values
if (
  anyNA(dat) ||
  !all(is.finite(as.matrix(dat)))
) {
  stop("Missing or invalid values detected in input data.")
}

# Check zero variance
if (any(vapply(dat, sd, numeric(1)) == 0)) {
  stop("Constant variables detected in input data.")
}

# ============================================================
# 3. Standardize data
# ============================================================

dat <- as.data.frame(scale(dat))

# ============================================================
# 4. Define Bayesian SEM
# ============================================================

model <- '
  Prbac ~ vel
  Xj ~ Prbac + vel
  Pre ~ Prbac + vel
  fod ~ Prbac + Xj + Pre
  Fun ~ fod

  Xj =~ XJ
  Pre =~ PRE
  vel =~ v
  Prbac =~ YSSX
  fod =~ NMDS1
  Fun =~ fun
'

# ============================================================
# 5. Fit Bayesian SEM
# ============================================================

cat("Running Bayesian structural equation model...\n")

bfit <- bsem(
  model,
  data = dat,
  n.chains = 4,
  burnin = 5000,
  sample = 10000,
  seed = 123,
  control = list(
    adapt_delta = 0.95,
    max_treedepth = 15
  )
)

cat("Bayesian SEM completed.\n")

# ============================================================
# 6. Parameter estimation
# ============================================================

summary_result <- summary(
  bfit,
  standardized = TRUE,
  ci = TRUE
)

print(summary_result)

capture.output(
  summary_result,
  file = "bsem_parameter_summary.txt"
)

# ============================================================
# 7. Model fit assessment
# ============================================================

fit_measures <- fitMeasures(bfit)

print(fit_measures)

fit_results <- data.frame(
  Metric = names(fit_measures),
  Value = as.numeric(fit_measures)
)

write.csv(
  fit_results,
  "bsem_model_fit_indices.csv",
  row.names = FALSE
)

# ============================================================
# 8. Convergence diagnostics
# ============================================================

convergence <- blavInspect(
  bfit,
  "psrf"
)

convergence_values <- unlist(
  convergence,
  use.names = TRUE
)

convergence_values <- as.numeric(
  convergence_values
)

convergence_values <- convergence_values[
  is.finite(convergence_values)
]

if (length(convergence_values) == 0) {
  stop("No valid PSRF values were returned.")
}

max_psrf <- max(
  convergence_values,
  na.rm = TRUE
)

min_psrf <- min(
  convergence_values,
  na.rm = TRUE
)

cat("Maximum PSRF:", max_psrf, "\n")
cat("Minimum PSRF:", min_psrf, "\n")

convergence_results <- data.frame(
  Metric = c(
    "Maximum_PS​​RF",
    "Minimum_PS​​RF"
  ),
  Value = c(
    max_psrf,
    min_psrf
  )
)

write.csv(
  convergence_results,
  "bsem_convergence_diagnostics.csv",
  row.names = FALSE
)

# ============================================================
# 9. Posterior predictive p-value
# ============================================================

ppp_value <- if ("ppp" %in% names(fit_measures)) {
  as.numeric(fit_measures["ppp"])
} else {
  NA_real_
}

cat(
  "Posterior Predictive P-value:",
  ppp_value,
  "\n"
)

write.csv(
  data.frame(PPP = ppp_value),
  "bsem_posterior_predictive_pvalue.csv",
  row.names = FALSE
)

# ============================================================
# 10. Export model
# ============================================================

saveRDS(
  bfit,
  "bsem_model.rds"
)

cat("Bayesian SEM analysis completed.\n")
