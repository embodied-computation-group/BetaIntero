################################################################################
## Bayes factors for the IBQ Drug x Time interaction
##
## Bayesian ordinal (cumulative probit) mixed models for the four state IBQ
## items, comparing Drug * iteration against Drug + iteration with bridge
## sampling (BF10 for the interaction). Data preparation matches the IBQ
## ordinal models in Analysis/Analysis.Rmd.
################################################################################

pacman::p_load(tidyverse, brms, cmdstanr)

StateSurveys_scores <- read_csv(here::here("data", "StateSurveys_scores.csv"))

StateSurveys_ibq <- StateSurveys_scores %>%
  select(Subject_ID, Drug, iteration,
         heart_rate_sensitive, heartbeat_feeling, breathing_sensitive, breathing_feeling) %>%
  drop_na(heart_rate_sensitive, heartbeat_feeling, breathing_sensitive, breathing_feeling) %>%
  mutate(Drug = factor(Drug, levels = c("plac", "biso", "prop"), labels = c("placebo", "bisoprolol", "propranolol")),
         Drug = relevel(Drug, ref = "placebo"),
         iteration = factor(iteration, levels = c(0, 1), labels = c("Pre-Tasks", "Post-Tasks")),
         Subject_ID = factor(Subject_ID)) %>%
  filter(!Subject_ID %in% c(4024, 4049)) %>%
  mutate(
    breathing_feeling = factor(breathing_feeling, ordered = TRUE),
    breathing_sensitive = factor(breathing_sensitive, ordered = TRUE),
    heartbeat_feeling = factor(heartbeat_feeling, ordered = TRUE),
    heart_rate_sensitive = factor(heart_rate_sensitive, ordered = TRUE)
  )

bf_ibq_item <- function(item,
                        data = StateSurveys_ibq,
                        seed = 123,
                        iter = 4000, warmup = 2000,
                        chains = 4, cores = 4) {
  priors <- c(
    prior(normal(0, 1), class = "b"),      # fixed effects
    prior(exponential(1), class = "sd")    # random effect SDs
  )

  f_main <- as.formula(paste0(item, " ~ Drug + iteration + (1|Subject_ID)"))
  f_int  <- as.formula(paste0(item, " ~ Drug * iteration + (1|Subject_ID)"))

  m_main <- brm(
    formula = f_main,
    data = data,
    family = cumulative(link = "probit"),
    prior = priors,
    backend = "cmdstanr",
    seed = seed, iter = iter, warmup = warmup,
    chains = chains, cores = cores,
    save_pars = save_pars(all = TRUE)
  )
  m_int <- brm(
    formula = f_int,
    data = data,
    family = cumulative(link = "probit"),
    prior = priors,
    backend = "cmdstanr",
    seed = seed, iter = iter, warmup = warmup,
    chains = chains, cores = cores,
    save_pars = save_pars(all = TRUE)
  )

  # BF10 for interaction vs main-effects-only
  list(
    item = item,
    BF_int_given_main = bayes_factor(m_int, m_main),
    m_main = m_main,
    m_int = m_int
  )
}

res_breath_affect <- bf_ibq_item("breathing_feeling")
res_breath_sens   <- bf_ibq_item("breathing_sensitive")
res_cardio_affect <- bf_ibq_item("heartbeat_feeling")
res_cardio_sens   <- bf_ibq_item("heart_rate_sensitive")

res_breath_affect$BF_int_given_main
res_breath_sens$BF_int_given_main
res_cardio_affect$BF_int_given_main
res_cardio_sens$BF_int_given_main
