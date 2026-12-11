pacman::p_load(tidyverse, lmerTest)
library(gridExtra)

recode_drug <- function(x) {
  case_when(x == "Plac" ~ "placebo",
            x == "Biso" ~ "bisoprolol",
            x == "Prop" ~ "propranolol",
            TRUE ~ NA_character_)
}

# Partial eta squared with two-sided CI via the noncentral F distribution
eta2p_ci <- function(F, df1, df2, conf = 0.95) {
  a <- (1 - conf) / 2
  f <- function(ncp, prob) pf(F, df1, df2, ncp) - prob
  ncp_at <- function(prob) if (pf(F, df1, df2) < prob) 0 else
    uniroot(f, c(0, 10 + 5 * F * df1), prob = prob, extendInt = "downX")$root
  to_eta <- function(ncp) ncp / (ncp + df1 + df2 + 1)
  c(eta2p = F * df1 / (F * df1 + df2), low = to_eta(ncp_at(1 - a)), high = to_eta(ncp_at(a)))
}

# runs equiv of lmer(resp_metric ~ Drug + (1 | SubNo)) model but also getting CIs and extra metrics
lmm_test <- function(data, dv) {
  m  <- lmer(reformulate(c("Drug", "(1 | SubNo)"), response = dv), data = data)
  a  <- anova(m)                     # Type III, Satterthwaite df (lmerTest default)
  es <- eta2p_ci(a$`F value`, a$NumDF, a$DenDF)
  tibble(measure = dv, F_value = a$`F value`, df1 = a$NumDF, df2 = a$DenDF,
         p = a$`Pr(>F)`, eta2p = es[["eta2p"]], ci_low = es[["low"]], ci_high = es[["high"]])
}

# APA-style p-value
fmt_p <- function(p) {
  ifelse(p < .001, "p < .001",
         paste0("p = ", sub("^0", "", formatC(p, digits = 3, format = "f"))))
}

# Box and scatter plot
plot_drug <- function(data, dv, ylab_text = dv) {
  # one mean per subject per drug
  plot_df <- data %>%
    group_by(SubNo, Drug) %>%
    summarise(mean = mean(.data[[dv]], na.rm = TRUE), .groups = "drop") %>%
    mutate(Drug = factor(Drug, levels = drug_order))
  
  ggplot(plot_df, aes(x = Drug, y = mean)) +
    geom_point(aes(fill = Drug),
               alpha = 0.4, size = 5, col = "black", shape = 21,
               position = position_jitter(seed = 123, width = 0.2, height = 0)) +
    geom_boxplot(aes(col = Drug), alpha = 0.80, linewidth = 1.2, outliers = FALSE) +
    scale_fill_manual(values = colors) +
    scale_color_manual(values = colors) +
    ylab(ylab_text) +
    xlab(" ") +
    theme_classic() +
    theme(legend.position = "none",
          strip.background = element_rect(fill = box_color, color = "white"),
          text         = element_text(size = fontsize),
          axis.title   = element_text(size = fontsize),
          axis.text.x  = element_text(size = fontsize),
          axis.text.y  = element_text(size = fontsize),
          plot.title   = element_text(size = fontsize),
          axis.line.y  = element_line(linewidth = line_width),
          axis.line.x  = element_line(linewidth = line_width))
}

colors = c("#1200A8","#B00089","#009F73")
box_color = "#F2F2F2"
line_width = 1.3
fontsize = 30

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

# run models
results <- bind_rows(
  lmm_test(respfreq_summary,  "RespRate"),
  lmm_test(respdepth_summary, "RespDepth")
)

print(results, width = Inf)

results_formatted <- results %>%
  mutate(report = sprintf("F(%d, %.2f) = %.2f, %s, \u03b7p\u00b2 = %.2f, 95%% CI [%.2f, %.2f]",
                          as.integer(df1), df2, F_value, fmt_p(p), eta2p, ci_low, ci_high))

print(select(results_formatted, measure, report))

write_csv(results_formatted, "scripts/natcomms_revision/control_analyses/resp_lmm_results.csv")

# Plot
drug_order <- c("placebo", "propranolol", "bisoprolol")
p_rate  <- plot_drug(respfreq_summary,  "RespRate",  "Mean Respiration Rate (Hz)")
p_depth <- plot_drug(respdepth_summary, "RespDepth", "Mean Respiration Depth (a.u.)")

fullplot <- grid.arrange(p_rate, p_depth, ncol = 2)

ggsave("scripts/natcomms_revision/control_analyses/resp_physcontrols.png", fullplot, width = 20, height = 8, units = "in", dpi = 400)
