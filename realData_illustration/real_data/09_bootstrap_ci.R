##############################################################################
# Authors: Ana Radulovic and Rok Blagus
#
# 09_bootstrap_ci.R - confidence intervals that are valid under
#                     heteroscedasticity (pairs bootstrap)
#
# The residual variance in the BMI data depends on the calendar year
# (06_heteroscedasticity.R), so model-based standard errors, which assume a
# constant variance, may not be valid. Here, 95% confidence intervals are
# obtained by the nonparametric pairs (case) bootstrap: records are resampled
# with replacement, and the model is refitted to each bootstrap sample.
# Because each record keeps its own residual, the intervals do not assume a
# constant variance.
#  - segmented models with K = 1, 2, 3 changepoints (as selected on the
#    complete subset): refitted with the original estimates as starting
#    values (no bootstrap restarting, to avoid jumps between local optima);
#    intervals for all coefficients, including the changepoint locations;
#  - Davies-F: linear model with its fixed changepoint locations (intervals
#    are conditional on these locations).
# Percentile intervals; failed refits are counted and excluded.
# Requires: results of the main analysis (complete_models_by_K.csv,
# complete_nonperm.csv). Output: results/coefficients_bootstrap.csv
# Time: about 10-30 minutes.
##############################################################################

source("00_setup.R")
N_BOOT <- 500
dat    <- mydata$data
n      <- nrow(dat)

models <- read.csv("results/complete_models_by_K.csv", stringsAsFactors = FALSE)
cn     <- read.csv("results/complete_nonperm.csv", stringsAsFactors = FALSE)
cn$method <- as.character(cn$method)
parse_loc <- function(s) as.numeric(strsplit(as.character(s), ";")[[1]])

fit_seg <- function(d, start) {
  f0 <- lm(Y ~ SEX + AGE_YRS + X, data = d)
  segmented(f0, seg.Z = ~X, psi = list(X = start),
            control = seg.control(n.boot = 0, alpha = 0.01))
}
extract_seg <- function(f, K) {
  b <- coef(f)
  if (is.null(f$psi) || nrow(f$psi) != K) return(rep(NA_real_, 4 + 2 * K))
  o <- order(f$psi[, "Est."])
  c(b[c("(Intercept)", "SEXgirls", "AGE_YRS", "X")],
    b[paste0("U", seq_len(K), ".X")][o], f$psi[o, "Est."])
}
fit_fixed <- function(d, tau) {
  U <- matrix(sapply(tau, function(p) pmax(d$X - p, 0)), ncol = length(tau))
  coef(lm(d$Y ~ d$SEX + d$AGE_YRS + d$X + U))
}

out <- NULL
set.seed(2026)
boot_idx <- replicate(N_BOOT, sample.int(n, n, replace = TRUE), simplify = FALSE)

for (K in 1:3) {
  start <- parse_loc(models$locations[models$K == K])
  if (length(start) != K || any(is.na(start))) next
  f    <- fit_seg(dat, start)
  est  <- extract_seg(f, K)
  t0   <- Sys.time()
  bt   <- t(sapply(boot_idx, function(ii)
            tryCatch(extract_seg(fit_seg(dat[ii, ], start), K),
                     error = function(e) rep(NA_real_, 4 + 2 * K))))
  ok   <- complete.cases(bt)
  terms <- c("Intercept", "sex (girls)", "age", "gamma0 (Year)",
             paste0("gamma", seq_len(K)), paste0("tau", seq_len(K)))
  ci <- apply(bt[ok, , drop = FALSE], 2, quantile, probs = c(0.025, 0.975))
  out <- rbind(out, data.frame(model = sprintf("segmented, K = %d", K), term = terms,
                               est = round(est, 4), lower = round(ci[1, ], 4),
                               upper = round(ci[2, ], 4), n_boot_ok = sum(ok)))
  cat(sprintf("K = %d: %d of %d bootstrap refits successful (%.0f s)\n",
              K, sum(ok), N_BOOT, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

dF <- cn[cn$method == "Davies-F", ]
if (!is.na(dF$K) && dF$K > 0) {
  tau <- sort(parse_loc(dF$locations))
  est <- fit_fixed(dat, tau)
  bt  <- t(sapply(boot_idx, function(ii) fit_fixed(dat[ii, ], tau)))
  ci  <- apply(bt, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE)
  terms <- c("Intercept", "sex (girls)", "age", "gamma0 (Year)", paste0("gamma", seq_along(tau)))
  out <- rbind(out,
               data.frame(model = sprintf("Davies-F, K = %d (fixed locations)", dF$K), term = terms,
                          est = round(est, 4), lower = round(ci[1, ], 4),
                          upper = round(ci[2, ], 4), n_boot_ok = N_BOOT),
               data.frame(model = sprintf("Davies-F, K = %d (fixed locations)", dF$K),
                          term = paste0("tau", seq_along(tau)), est = round(tau, 2),
                          lower = NA, upper = NA, n_boot_ok = NA))
}
rownames(out) <- NULL
write.csv(out, "results/coefficients_bootstrap.csv", row.names = FALSE)
print(out, row.names = FALSE)
cat("\nSaved: results/coefficients_bootstrap.csv\n")
