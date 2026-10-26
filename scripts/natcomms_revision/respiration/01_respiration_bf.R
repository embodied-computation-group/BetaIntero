################################################################################
## Respiration rate and depth by drug (Supp Fig S5D-E)
##
## Bayesian mixed models of per-session respiration rate and depth, with a
## Bayes factor for the Drug effect (Drug + (1|SubNo) vs (1|SubNo)).
## Input tables (respiration extracted by Daniel Kluger):
##   data/respfrequencies_tbl.csv, data/respdepths_tbl.csv
################################################################################

pacman::p_load(tidyverse, brms, cmdstanr)

recode_drug <- function(x) {
  case_when(x == "Plac" ~ "placebo",
            x == "Biso" ~ "bisoprolol",
            x == "Prop" ~ "propranolol",
            TRUE ~ NA_character_)
}

respfreq <- read_csv(here::here("data", "respfrequencies_tbl.csv"))
respdepth <- read_csv(here::here("data", "respdepths_tbl.csv"))

respfreq_summary <- respfreq %>%
  rename(RespRate = `Resp Rate`, SubNo = `Subject No.`) %>%
  mutate(Drug = recode_drug(Drug), SubNo = factor(SubNo)) %>%
  select(RespRate, Drug, SubNo) %>%
  drop_na(RespRate, Drug, SubNo) %>%
  mutate(Drug = droplevels(factor(Drug)))

respdepth_summary <- respdepth %>%
  rename(SubNo = Subject_No) %>%
  mutate(Drug = recode_drug(Drug), SubNo = factor(SubNo)) %>%
  select(RespDepth, Drug, SubNo) %>%
  drop_na(RespDepth, Drug, SubNo) %>%
  mutate(Drug = droplevels(factor(Drug)))

table(respfreq_summary$Drug)
table(respdepth_summary$Drug)

# Standardise outcomes so the priors below are on a sensible scale
respfreq_summary <- respfreq_summary %>% mutate(RespRate = as.numeric(scale(RespRate)))
respdepth_summary <- respdepth_summary %>% mutate(RespDepth = as.numeric(scale(RespDepth)))

# Priors shared by both models; the drug model adds Normal(0, 1) on the drug effects
priors_shared <- c(
  prior(student_t(3, 0, 2.5), class = "Intercept"),
  prior(exponential(1), class = "sd"),
  prior(exponential(1), class = "sigma")
)
priors <- c(priors_shared, prior(normal(0, 1), class = "b"))

fit_drug_bf <- function(outcome, data, iter, warmup) {
  m0 <- brm(
    as.formula(paste0(outcome, " ~ 1 + (1|SubNo)")),
    data = data,
    family = gaussian(),
    prior = priors_shared,
    backend = "cmdstanr",
    chains = 4, cores = 4, iter = iter, warmup = warmup,
    seed = 123,
    save_pars = save_pars(all = TRUE)
  )
  m1 <- brm(
    as.formula(paste0(outcome, " ~ Drug + (1|SubNo)")),
    data = data,
    family = gaussian(),
    prior = priors,
    backend = "cmdstanr",
    chains = 4, cores = 4, iter = iter, warmup = warmup,
    seed = 123,
    save_pars = save_pars(all = TRUE)
  )
  set.seed(123)
  list(m0 = m0, m1 = m1, bf = bayes_factor(m1, m0))
}

## Respiration rate
res_rate <- fit_drug_bf("RespRate", respfreq_summary, iter = 8000, warmup = 2000)
summary(res_rate$m1)
res_rate$bf

## Respiration depth
res_depth <- fit_drug_bf("RespDepth", respdepth_summary, iter = 8000, warmup = 2000)
summary(res_depth$m1)
res_depth$bf
