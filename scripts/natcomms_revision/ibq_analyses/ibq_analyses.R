pacman::p_load(tidyverse, ordinal, emmeans, here, flextable, officer)

# model
fit_item <- function(item) {
  m <- clmm(reformulate(c("Drug * iteration", "(1 | Subject_ID)"), response = item),
            data = StateSurveys_ibq, link = "probit", Hess = TRUE)
  cat("\n========================================\n")
  cat("Model summary:", items[[item]], "(", item, ")\n")
  cat("========================================\n")
  print(summary(m))
  
  emm   <- emmeans(m, ~ Drug | iteration, mode = "latent")
  adj   <- summary(pairs(emm, reverse = TRUE, adjust = "tukey"), infer = c(TRUE, TRUE))
  unadj <- summary(pairs(emm, reverse = TRUE, adjust = "none"),  infer = c(TRUE, TRUE))
  
  label <- items[[item]]
  as.data.frame(adj) %>%
    as_tibble() %>%
    mutate(item = item, measure = label, .before = 1,
           p_unadjusted       = unadj$p.value,
           ci_low_unadjusted  = unadj$asymp.LCL,
           ci_high_unadjusted = unadj$asymp.UCL)
}
# p-value formatting
fmt_p <- function(p) {
  case_when(p < .001 ~ "p < .001",
            p > .999 ~ "p > .999",
            TRUE     ~ paste0("p = ", sub("^0", "", formatC(p, digits = 3, format = "f"))))
}
# formatting without 'p' for table
fmt_p_tab <- function(p) {
  case_when(p < .001 ~ "< .001",
            p > .999 ~ "> .999",
            TRUE     ~ sub("^0", "", formatC(p, digits = 3, format = "f")))
}

StateSurveys_scores <- read_csv(here::here("data", "StateSurveys_scores.csv"))

StateSurveys_ibq <- StateSurveys_scores %>%
  select(Subject_ID, Drug, iteration,
         heart_rate_sensitive, heartbeat_feeling, breathing_sensitive, breathing_feeling) %>%
  drop_na(heart_rate_sensitive, heartbeat_feeling, breathing_sensitive, breathing_feeling) %>%
  mutate(Drug = factor(Drug, levels = c("plac", "biso", "prop"),
                       labels = c("placebo", "bisoprolol", "propranolol")),
         Drug = relevel(Drug, ref = "placebo"),
         iteration = factor(iteration, levels = c(0, 1), labels = c("Pre-Tasks", "Post-Tasks")),
         Subject_ID = factor(Subject_ID)) %>%
  filter(!Subject_ID %in% c(4024, 4049)) %>%
  mutate(
    Subject_ID = droplevels(Subject_ID),   # remove the excluded participants' empty levels
    breathing_feeling    = factor(breathing_feeling, ordered = TRUE),
    breathing_sensitive  = factor(breathing_sensitive, ordered = TRUE),
    heartbeat_feeling    = factor(heartbeat_feeling, ordered = TRUE),
    heart_rate_sensitive = factor(heart_rate_sensitive, ordered = TRUE)
  )

items <- c(heart_rate_sensitive = "Heartbeat sensitivity",
           heartbeat_feeling    = "Heartbeat affect",
           breathing_sensitive  = "Breathing sensitivity",
           breathing_feeling    = "Breathing affect")

results <- map_dfr(names(items), fit_item) %>%
  mutate(
    report = sprintf("z = %.2f, %s, \u03b2 = %.2f, 95%% CI [%.2f, %.2f]",
                     z.ratio, fmt_p(p.value), estimate, asymp.LCL, asymp.UCL),
    report_unadjusted = sprintf("z = %.2f, %s, \u03b2 = %.2f, 95%% CI [%.2f, %.2f]",
                                z.ratio, fmt_p(p_unadjusted), estimate,
                                ci_low_unadjusted, ci_high_unadjusted)
  )

write_csv(results, "scripts/natcomms_revision/IBQ_analysis/IBQ_clmm_tukey_results.csv")

table_title <- paste("Supplementary Table 5: Pairwise comparisons between drug conditions for interoceptive beliefs")

tab <- results %>%
  transmute(Measure  = measure,
            Contrast = as.character(contrast) %>%
              str_replace_all(c("bisoprolol" = "biso", "placebo" = "plac",
                                "propranolol" = "prop")) %>%
              str_replace(" - ", " \u2212 "),
            Time     = as.character(iteration),
            z        = sprintf("%.2f", z.ratio),
            p        = fmt_p_tab(p.value),
            "\u03b2" = sprintf("%.2f", estimate),
            "95% CI" = sprintf("[%.2f, %.2f]", asymp.LCL, asymp.UCL))

ft <- flextable(tab) %>%
  theme_booktabs() %>%
  merge_v(j = "Measure") %>%
  valign(j = "Measure", valign = "top") %>%
  hline(i = c(6, 12, 18), border = officer::fp_border(width = 0.5)) %>%
  italic(j = c("z", "p"), part = "header") %>%
  align(j = 4:7, align = "center", part = "all") %>%
  font(fontname = "Times New Roman", part = "all") %>%
  fontsize(size = 10, part = "all") %>%
  add_footer_lines(paste(
    "Results from cumulative link mixed model for ordinal regression on participant responses to", 
    "the IBQ, with drug and time as within-participant factors. biso = bisoprolol; plac = placebo;", 
    "prop = propranolol. Contrasts are differences in estimated marginal means on the latent (probit)", 
    "scale (β), tested with two-sided Wald z tests. p values and 95% confidence intervals are Tukey-",
    "adjusted for multiple comparisons within each measure and time point.")) %>%
  autofit()

save_as_docx(values = setNames(list(ft), table_title), path = "scripts/natcomms_revision/ibq_analyses/Supplementary_Table_S5.docx")

