################################################################################
## Bayes factors for the cardiac control analyses (Supp Fig S5A-C)
##
## Mean HR, log RMSSD and log LF/HF (all standardised) by drug: Bayesian mixed
## models with and without Drug (bridge sampling), plus Savage-Dickey BFs for
## pairwise drug contrasts.
################################################################################

library(tidyverse)
library(brms)
library(bridgesampling)

HRV_data <- read_csv("data/alldrugs_full_HRV.csv")

HRV_clean <- select(HRV_data, SubNo, VisitNo, Drug, RMSSD, meanHR, LFHF)

HRV_clean <- na.omit(HRV_clean)
HRV_clean <- HRV_clean %>%
mutate(
Drug       = relevel(factor(Drug), ref = "plac"),
Subject_ID = factor(SubNo),
# RMSSD and LF/HF are strictly positive and right-skewed; a Gaussian
# likelihood on the raw scale fits badly and will distort the marginal
# likelihood. Log-transform both. Mean HR is fine untransformed.
log_RMSSD  = log(RMSSD),
log_LF_HF  = log(LFHF),
# Standardise outcomes so a single prior scale applies to all three.
mean_HR_z   = as.numeric(scale(meanHR)),
log_RMSSD_z = as.numeric(scale(log_RMSSD)),
log_LF_HF_z = as.numeric(scale(log_LF_HF))
)
hrv_prior <- c(
set_prior("normal(0, 1)",   class = "b"),          # standardised outcome
set_prior("normal(0, 2)",   class = "Intercept"),
set_prior("exponential(1)", class = "sd"),
set_prior("exponential(1)", class = "sigma")
)
fit_hrv_models <- function(outcome, data, prior) {
f_full <- as.formula(paste(outcome, "~ Drug + (1 | Subject_ID)"))
f_null <- as.formula(paste(outcome, "~ 1 + (1 | Subject_ID)"))
full <- brm(f_full, data = data, family = gaussian(), prior = prior,
chains = 4, iter = 20000, warmup = 2000,
control = list(adapt_delta = 0.95),
save_pars = save_pars(all = TRUE),
seed = 1234, silent = TRUE, refresh = 0)
# Drop the coefficient prior from the null model, which has no b terms
null <- brm(f_null, data = data, family = gaussian(),
prior = prior[prior$class != "b", ],
chains = 4, iter = 20000, warmup = 2000,
control = list(adapt_delta = 0.95),
save_pars = save_pars(all = TRUE),
seed = 1234, silent = TRUE, refresh = 0)
list(full = full, null = null)
}
bf_for_outcome <- function(outcome, data, prior, reps = 10) {
m  <- fit_hrv_models(outcome, data, prior)
ml_full <- bridge_sampler(m$full, repetitions = reps, silent = TRUE)
ml_null <- bridge_sampler(m$null, repetitions = reps, silent = TRUE)
b <- bridgesampling::bf(ml_full, ml_null)
list(models = m, bf = b,
ml_full = ml_full, ml_null = ml_null)
}
res_HR    <- bf_for_outcome("mean_HR_z",   HRV_clean, hrv_prior)
res_RMSSD <- bf_for_outcome("log_RMSSD_z", HRV_clean, hrv_prior)
res_LFHF  <- bf_for_outcome("log_LF_HF_z", HRV_clean, hrv_prior)
print(res_HR$bf)
print(res_RMSSD$bf)
print(res_LFHF$bf)

library(emmeans)
library(bayestestR)
em  <- emmeans(res_HR$models$full, ~ Drug)
ctr <- contrast(em, method = "pairwise")
summary(ctr, point.est = median)

prior_HR   <- unupdate(res_HR$models$full)
prior_LFHF <- unupdate(res_LFHF$models$full)
prior_RMSSD <- unupdate(res_RMSSD$models$full)
contrast_bf <- function(fit, prior_fit) {
ctr_post  <- contrast(emmeans(fit,       ~ Drug), method = "pairwise")
ctr_prior <- contrast(emmeans(prior_fit, ~ Drug), method = "pairwise")
bayesfactor_parameters(ctr_post, prior = ctr_prior)
}
bf_HR_contrasts   <- contrast_bf(res_HR$models$full,   prior_HR)
bf_LFHF_contrasts <- contrast_bf(res_LFHF$models$full, prior_LFHF)
bf_RMSSD_contrasts <- contrast_bf(res_RMSSD$models$full, prior_RMSSD)
bf_HR_contrasts
bf_LFHF_contrasts
bf_RMSSD_contrasts
