################################################################################
## Participant blinding (Supp Methods S4)
##
## Group-level binomial test of correct drug guesses against chance (1/3), and
## a Bayes factor comparing a point null at 1/3 with a uniform Beta(1,1) prior
## on the guessing rate.
################################################################################

pacman::p_load(cmdstanr, tidyverse,posterior, bayesplot, tidybayes,grid,ez,
lsmeans, brms,lmerTest,glmmTMB,sjPlot,ggeffects, patchwork, cowplot,ggpubr,flextable, ordinal)
source(here::here("scripts","plots.R"))
StateSurveys_scores <- read_csv(here::here("data","StateSurveys_scores.csv"))
StateSurveys_scores <- StateSurveys_scores %>%
mutate(correct_guess = ifelse(Drug == PerceivedDrug, 1, 0)) %>%
filter(iteration == 0, !Subject_ID %in% c(4024, 4049))
correct_guess_summary <- StateSurveys_scores %>%
group_by(Subject_ID) %>%
summarize(
proportion_correct = mean(correct_guess, na.rm = TRUE),  # Proportion of correct guesses
total_correct = sum(correct_guess, na.rm = TRUE),        # Total correct guesses
n_sessions = n(),                                        # Total number of sessions
binomial_test_p = map2_dbl(total_correct, n_sessions,    # Binomial test p-value
~binom.test(.x, .y, p = 1/3)$p.value)
)
total_correct <- sum(StateSurveys_scores$correct_guess, na.rm = TRUE)
total_sessions <- nrow(StateSurveys_scores)
# Perform a binomial test to see if the overall guessing is better than chance
group_binomial_test <- binom.test(total_correct, total_sessions, p = 1/3)
group_p_value <- group_binomial_test$p.value
group_lower_ci <- group_binomial_test$conf.int[1]
group_upper_ci <- group_binomial_test$conf.int[2]
observed_rate <- round(group_binomial_test$estimate, 2)

c(total_correct, total_sessions)   # 50 and 150
total_correct / total_sessions     # 0.33
binom.test(total_correct, total_sessions, p = 1/3)   # p = 1.00
log_ml_null <- dbinom(total_correct, total_sessions, 1/3, log = TRUE)
log_ml_alt  <- lchoose(total_sessions, total_correct) +
lbeta(total_correct + 1, total_sessions - total_correct + 1)
bf10 <- exp(log_ml_alt - log_ml_null)
c(BF10 = bf10, BF01 = 1 / bf10)
