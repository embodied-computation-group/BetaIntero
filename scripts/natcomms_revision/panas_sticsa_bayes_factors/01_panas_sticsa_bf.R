################################################################################
## Bayes factors for the PANAS/STICSA Drug x Time interaction
##
## Bayesian repeated-measures ANOVAs for PANAS positive affect, PANAS negative
## affect and STICSA, with JASP's defaults: BayesFactor::lmBF with subject as a
## random factor (fixed r = 0.5, random r = 1). BF10 for the interaction is
## BF(Drug * Time) / BF(Drug + Time), i.e. conditional on the main effects.
## Data preparation matches the PANAS/STICSA ezANOVAs in Analysis/Analysis.Rmd.
################################################################################

pacman::p_load(tidyverse, BayesFactor)

StateSurveys_scores <- read_csv(here::here("data", "StateSurveys_scores.csv"))

StateSurveys_clean <- StateSurveys_scores %>%
  select(Subject_ID, Drug, iteration, panas_positive, panas_negative, sticsa) %>%
  mutate(Drug = factor(Drug, levels = c("plac", "biso", "prop")),
         Measured_Time = factor(iteration, levels = c(0, 1), labels = c("Baseline", "Post-Drug")),
         Subject_ID = factor(Subject_ID)) %>%
  filter(!Subject_ID %in% c(4024, 4049)) %>%
  group_by(Subject_ID) %>%
  filter(!any(is.na(panas_positive) | is.na(panas_negative) | is.na(sticsa))) %>%
  ungroup() %>%
  as.data.frame()

bf_interaction <- function(outcome, data = StateSurveys_clean, iterations = 1e6) {
  fit <- function(rhs) {
    lmBF(as.formula(paste(outcome, "~", rhs, "+ Subject_ID")), data = data,
         whichRandom = "Subject_ID", rscaleFixed = 0.5, rscaleRandom = 1,
         iterations = iterations, progress = FALSE)
  }
  bf <- extractBF(fit("Drug * Measured_Time") / fit("Drug + Measured_Time"))
  tibble(outcome = outcome, BF10 = bf$bf, error_pct = 100 * bf$error)
}

set.seed(123)
bf_results <- map_dfr(c("panas_positive", "panas_negative", "sticsa"), bf_interaction)
print(bf_results)
cat("N subjects:", n_distinct(StateSurveys_clean$Subject_ID), "\n")
