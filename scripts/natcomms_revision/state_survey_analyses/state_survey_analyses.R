
pacman::p_load(tidyverse, ez, boot)

# run the rmANOVA
run_anova <- function(data, dv) {
  data$score <- data[[dv]]
  ezANOVA(data = data, dv = score, wid = Subject_ID,
          within = .(Drug, Time), detailed = TRUE, type = 3)$ANOVA
}
boot_ges <- function(ids, indices, dv) {
  boot_data <- bind_rows(lapply(seq_along(indices), function(i) {
    d <- subject_data[[ids[indices[i]]]]
    d$Subject_ID <- i                      # new ID for participants drawn twice
    d
  }))
  boot_data$Subject_ID <- factor(boot_data$Subject_ID)
  boot_data$score <- boot_data[[dv]]
  
  res <- tryCatch(
    ezANOVA(data = boot_data, dv = score, wid = Subject_ID,
            within = .(Drug, iteration), detailed = TRUE, type = 3)$ANOVA,
    error = function(e) NULL)
  if (is.null(res)) return(rep(NA_real_, length(effects)))
  res$ges[match(c("Drug", "iteration", "Drug:iteration"), res$Effect)]
}
# ---- Full analysis for one measure ----
analyse_measure <- function(dv, R = 5000) {
  aov_tab <- run_anova(StateSurveys_clean, dv)
  aov_tab <- aov_tab[match(effects, aov_tab$Effect), ]
  
  set.seed(123)
  b  <- boot(data = subject_ids, statistic = boot_ges, R = R, dv = dv)
  ci <- apply(b$t, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE)
  
  tibble(measure  = dv,
         effect   = effects,
         F_value  = aov_tab$F,
         df1      = aov_tab$DFn,
         df2      = aov_tab$DFd,
         p        = aov_tab$p,
         ges      = aov_tab$ges,
         ci_low   = ci[1, ],
         ci_high  = ci[2, ],
         n_failed = sum(!complete.cases(b$t)))
}

# sig figs and p val functions
fmt_sig <- function(x, digits) formatC(x, digits = digits, format = "fg", flag = "#")
fmt_p <- function(p) {
  ifelse(p < .001, "p < .001",
         paste0("p = ", sub("^0", "", formatC(p, digits = 3, format = "f"))))
}

measures <- c("sticsa", "panas_positive", "panas_negative")
effects  <- c("Drug", "Time", "Drug:Time")

StateSurveys_scores <- read_csv(here::here("data", "StateSurveys_scores.csv"))

StateSurveys_clean <- StateSurveys_scores %>%
  select(Subject_ID, Drug, iteration, panas_positive, panas_negative, sticsa) %>%
  mutate(Drug = factor(Drug, levels = c("plac", "biso", "prop")),
         Time = factor(iteration, levels = c(0, 1), labels = c("Baseline", "Post-Drug")),
         Subject_ID = factor(Subject_ID)) %>%
  filter(!Subject_ID %in% c(4024, 4049)) %>%
  group_by(Subject_ID) %>%
  filter(!any(is.na(panas_positive) | is.na(panas_negative) | is.na(sticsa))) %>%
  ungroup() %>%
  as.data.frame()

# Identify participants
subject_ids <- as.character(unique(StateSurveys_clean$Subject_ID))
subject_data <- split(StateSurveys_clean, StateSurveys_clean$Subject_ID, drop = TRUE)

# ---- Run over all measures ----
results <- map_dfr(measures, analyse_measure)

results_formatted <- results %>%
  mutate(report = sprintf("F(%d, %d) = %.2f, %s, \u03b7G\u00b2 = %s, 95%% CI [%s, %s]",
                          as.integer(df1), as.integer(df2), F_value, fmt_p(p),
                          fmt_sig(ges, 2), fmt_sig(ci_low, 3), fmt_sig(ci_high, 3)))

print(select(results_formatted, measure, effect, report), n = Inf)

write_csv(results_formatted, "scripts/natcomms_revision/state_survey_analyses/statesurveys_anova_results.csv")

