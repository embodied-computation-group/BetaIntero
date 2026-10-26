################################################################################
## Bayes factors for the confidence (metacognition) models, RRST + HRD
##
## Ordered beta regressions refitted in brms via ordbetareg with Normal(0, 1)
## coefficient priors. Savage-Dickey BFs for drug and drug x accuracy
## coefficients (bf_table) and for HRD drug-vs-placebo contrasts within
## correct/incorrect responses. Bridge-sampling BFs for whole terms are also
## computed. Input data come from metacognition/01_model.R.
################################################################################

source(here::here("scripts", "natcomms_revision", "metacognition", "01_model.R"))

library(tidyverse)
library(glmmTMB)
library(ordbetareg)   # install.packages("ordbetareg")
library(brms)
library(bridgesampling)
library(bayestestR)
library(emmeans)

library(tidyverse)
library(glmmTMB)
library(ordbetareg)   # install.packages("ordbetareg")
library(brms)
library(bridgesampling)
library(bayestestR)
library(emmeans)
options(mc.cores = parallel::detectCores())

bf_label <- function(bf) {
b <- ifelse(bf < 1, 1 / bf, bf)
lab <- cut(b,
breaks = c(0, 1, 3, 10, 30, 100, Inf),
labels = c("no evidence", "anecdotal", "moderate",
"strong", "very strong", "extreme"),
right = FALSE)
dir <- ifelse(bf >= 1, "for H1", "for H0")
paste0(as.character(lab), " ", dir)
}

RRST_fit_data <- RRST_trial_data %>%
drop_na(Conf, Stimulus, Drug, Accuracy, subject) %>%
droplevels()

HRD_fit_data <- HRD_trl_data %>%
drop_na(Conf, Drug, ResponseCorrect, BPM_scaled, subject) %>%
droplevels()

dir.create("models", showWarnings = FALSE)

coef_sd_default <- 1
n_iter          <- 6000     # per chain
n_warmup        <- 1000     # -> 4 chains x 5000 = 20000 draws
adapt_d         <- 0.95
fit_ordbeta <- function(formula, data, file, coef_sd = coef_sd_default, ...) {
ordbetareg(
formula        = formula,
data           = data,
coef_prior_mean = 0,
coef_prior_SD  = coef_sd,
chains         = 4,
cores          = 4,
iter           = n_iter,
warmup         = n_warmup,
control        = list(adapt_delta = adapt_d, max_treedepth = 12),
save_pars      = save_pars(all = TRUE),   # required for bridge sampling
seed           = 1234,
file           = file,
...
)
}

b_RRST_full <- fit_ordbeta(
brms::brmsformula(Conf ~ Stimulus + Drug * Accuracy + (1 + Stimulus + Accuracy | subject)),
data = RRST_fit_data, file = "models/b_RRST_full"
)
prior_summary(b_RRST_full)

b_RRST_no_int <- fit_ordbeta(
brms::brmsformula(Conf ~ Stimulus + Drug + Accuracy + (1 + Stimulus + Accuracy | subject)),
data = RRST_fit_data, file = "models/b_RRST_no_int"
)
b_RRST_no_drug <- fit_ordbeta(
brms::brmsformula(Conf ~ Stimulus + Accuracy + (1 + Stimulus + Accuracy | subject)),
data = RRST_fit_data, file = "models/b_RRST_no_drug"
)

check_conv <- function(m) {
s <- summary(m)
list(max_rhat = max(rhat(m), na.rm = TRUE),
min_bulk_ess = min(posterior::summarise_draws(m)$ess_bulk, na.rm = TRUE),
divergences = sum(subset(nuts_params(m), Parameter == "divergent__")$Value))
}
map(list(full = b_RRST_full, no_int = b_RRST_no_int, no_drug = b_RRST_no_drug),
check_conv)
## Marginal likelihoods. repetitions = 10 gives an error estimate; if the
## relative error is large (> ~5%), increase iterations rather than reporting it.
ml_RRST_full    <- bridge_sampler(b_RRST_full,    repetitions = 10, silent = FALSE)
ml_RRST_no_int  <- bridge_sampler(b_RRST_no_int,  repetitions = 10, silent = FALSE)
ml_RRST_no_drug <- bridge_sampler(b_RRST_no_drug, repetitions = 10, silent = FALSE)
error_measures(ml_RRST_full)
error_measures(ml_RRST_no_int)
error_measures(ml_RRST_no_drug)
bf_RRST_int  <- bridgesampling::bf(ml_RRST_full, ml_RRST_no_int)   # BF10 for interaction
bf_RRST_drug <- bridgesampling::bf(ml_RRST_full, ml_RRST_no_drug)  # BF10 for any drug effect
bf_RRST_int
bf_RRST_drug
RRST_bridge_bfs <- tibble(
test = c("Drug x Accuracy", "Any Drug effect"),
BF10 = c(bf_RRST_int$bf, bf_RRST_drug$bf)
) %>% mutate(BF01 = 1 / BF10, evidence = bf_label(BF10))

b_HRD_full <- fit_ordbeta(
brms::brmsformula(Conf ~ Drug * ResponseCorrect + BPM_scaled +
(1 + ResponseCorrect + BPM_scaled | subject)),
data = HRD_fit_data, file = "models/b_HRD_full"
)
b_HRD_no_int <- fit_ordbeta(
brms::brmsformula(Conf ~ Drug + ResponseCorrect + BPM_scaled +
(1 + ResponseCorrect + BPM_scaled | subject)),
data = HRD_fit_data, file = "models/b_HRD_no_int"
)
b_HRD_no_drug <- fit_ordbeta(
brms::brmsformula(Conf ~ ResponseCorrect + BPM_scaled +
(1 + ResponseCorrect + BPM_scaled | subject)),
data = HRD_fit_data, file = "models/b_HRD_no_drug"
)
map(list(full = b_HRD_full, no_int = b_HRD_no_int, no_drug = b_HRD_no_drug),
check_conv)
ml_HRD_full    <- bridge_sampler(b_HRD_full,    repetitions = 10, silent = FALSE)
ml_HRD_no_int  <- bridge_sampler(b_HRD_no_int,  repetitions = 10, silent = FALSE)
ml_HRD_no_drug <- bridge_sampler(b_HRD_no_drug, repetitions = 10, silent = FALSE)
bf_HRD_int  <- bridgesampling::bf(ml_HRD_full, ml_HRD_no_int)
bf_HRD_drug <- bridgesampling::bf(ml_HRD_full, ml_HRD_no_drug)
library(emmeans)
bf_HRD_int
bf_HRD_drug

prior_RRST <- bayestestR::unupdate(b_RRST_full)
prior_HRD  <- bayestestR::unupdate(b_HRD_full)

sd_bf <- function(model, prior_model, params = NULL) {
x <- bayesfactor_parameters(model, prior = prior_model, null = 0)
out <- as_tibble(as.data.frame(x)) %>%
mutate(BF10 = exp(log_BF),
BF01 = 1 / BF10,
evidence = bf_label(BF10))
if (!is.null(params)) out <- filter(out, Parameter %in% params)
out
}
variables(b_RRST_full) %>% str_subset("^b_")
RRST_sd <- sd_bf(b_RRST_full, prior_RRST, params = c(
"b_Drugpropranolol",
"b_Drugbisoprolol",
"b_Drugpropranolol:AccuracyIncorrect",
"b_Drugbisoprolol:AccuracyIncorrect"
))
RRST_sd
HRD_sd <- sd_bf(b_HRD_full, prior_HRD, params = c(
"b_Drugpropranolol",
"b_Drugbisoprolol",
"b_Drugpropranolol:ResponseCorrectIncorrect",
"b_Drugbisoprolol:ResponseCorrectIncorrect"
))
HRD_sd
HRD_all  <- as.data.frame(HRD_sd)
RRST_all <- as.data.frame(RRST_sd)

format_bf <- function(log_bf, cap_log = log(1000), digits = 2) {
ifelse(
log_bf >  cap_log, "> 1000",
ifelse(
log_bf < -cap_log, "< 0.001",
formatC(exp(log_bf), format = "g", digits = digits)
)
)
}
label_bf <- function(log_bf) {
bf <- exp(pmin(pmax(log_bf, -700), 700))
dplyr::case_when(
bf > 100      ~ "extreme for H1",
bf > 30       ~ "very strong for H1",
bf > 10       ~ "strong for H1",
bf > 3        ~ "moderate for H1",
bf > 1/3      ~ "inconclusive",
bf > 1/10     ~ "moderate for H0",
bf > 1/30     ~ "strong for H0",
bf > 1/100    ~ "very strong for H0",
TRUE          ~ "extreme for H0"
)
}
tidy_bf <- function(df, task) {
df %>%
dplyr::transmute(
Task      = task,
Parameter = Parameter,
log_BF    = round(log_BF, 3),
BF10      = format_bf(log_BF),
BF01      = format_bf(-log_BF),
Evidence  = label_bf(log_BF)
)
}
bf_table <- dplyr::bind_rows(
tidy_bf(HRD_all,  "HRDT"),
tidy_bf(RRST_all, "RRST")
)
print(bf_table, n = Inf)

prior_meta_hrdt <- unupdate(b_HRD_full)
ctr_post  <- contrast(emmeans(b_HRD_full,    ~ Drug | ResponseCorrect),
method = "trt.vs.ctrl", ref = "placebo")
ctr_prior <- contrast(emmeans(prior_meta_hrdt,  ~ Drug | ResponseCorrect),
method = "trt.vs.ctrl", ref = "placebo")
bayesfactor_parameters(ctr_post, prior = ctr_prior)

as.data.frame(prior_summary(b_HRD_full))[, c("prior", "class", "coef")]
as.data.frame(prior_summary(b_RRST_full))[, c("prior", "class", "coef")]
