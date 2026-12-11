# Control analyses for cardiac metrics (i.e., HRV, LF/HF ratio, mean HR). Origianl analyses
# conducted in JASP, equivalent analyses here using same tests
# Ashley Tyrer 2026

pacman::p_load(tidyverse)

# Cohen's d_z with CI via the noncentral t distribution
dz_ci <- function(t, n, conf = 0.95) {
  df <- n - 1; a <- (1 - conf) / 2
  s  <- sqrt(1 + t^2 / (2 * df))            # approximate SE of the noncentrality parameter
  f  <- function(ncp, prob) pt(t, df, ncp) - prob
  lo <- uniroot(f, c(t - 5 * s, t), prob = 1 - a, extendInt = "yes")$root
  hi <- uniroot(f, c(t, t + 5 * s), prob = a,     extendInt = "yes")$root
  c(d = t / sqrt(n), low = lo / sqrt(n), high = hi / sqrt(n))
}

paired_t <- function(data, dv, cond1, cond2, id = "SubNo", cond = "Drug") {
  wide <- data %>%
    filter(.data[[cond]] %in% c(cond1, cond2)) %>%
    select(all_of(c(id, cond, dv))) %>%
    pivot_wider(names_from = all_of(cond), values_from = all_of(dv)) %>%
    drop_na()
  x  <- wide[[cond1]]; y <- wide[[cond2]]
  tt <- t.test(x, y, paired = TRUE)
  es <- dz_ci(unname(tt$statistic), nrow(wide))
  tibble(comparison = paste(cond1, "-", cond2), n = nrow(wide),
         t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value,
         d = es[["d"]], d_ci_low = es[["low"]], d_ci_high = es[["high"]],
         mean_diff = unname(tt$estimate),
         diff_ci_low = tt$conf.int[1], diff_ci_high = tt$conf.int[2])
}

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

# load data
HRV_data <- read_csv("data/alldrugs_full_HRV.csv")

HRV_clean <- select(HRV_data, SubNo, VisitNo, Drug, RMSSD, meanHR, LFHF)

HRV_clean <- na.omit(HRV_clean)
HRV_clean <- HRV_clean %>%
  mutate(
    Drug       = relevel(factor(Drug), ref = "plac"),
    Subject_ID = factor(SubNo),
    log_RMSSD  = log(RMSSD),
    log_LF_HF  = log(LFHF),
    # standardise
    mean_HR_z   = as.numeric(scale(meanHR)),
    log_RMSSD_z = as.numeric(scale(log_RMSSD)),
    log_LF_HF_z = as.numeric(scale(log_LF_HF))
  )


pairs_list <- list(c("plac", "prop"), c("plac", "biso"), c("prop", "biso"))

results <- map_dfr(c("meanHR", "RMSSD", "LFHF"), function(dv)
  map_dfr(pairs_list, ~ paired_t(HRV_clean, dv, .x[1], .x[2], id = "SubNo", cond = "Drug") %>%
            mutate(measure = dv, .before = 1)))

print(results, width = Inf)

results_formatted <- results %>%
  mutate(report = sprintf("t(%d) = %.2f, %s, d = %.2f, 95%% CI [%.2f, %.2f]",
                          as.integer(df), t, fmt_p(p), d, d_ci_low, d_ci_high))

write_csv(results_formatted, "scripts/natcomms_revision/control_analyses/hrv_paired_ttests_results.csv")

# Plot
drug_order <- c("placebo", "propranolol", "bisoprolol")

HRV_plot <- HRV_clean %>%
  mutate(Drug = recode(as.character(Drug),
                       plac = "placebo", prop = "propranolol", biso = "bisoprolol"))

p_BPM  <- plot_drug(HRV_plot,  "meanHR",  "Mean Heart Rate")
p_RMSSD <- plot_drug(HRV_plot, "RMSSD", "Heart Rate Variability (RMSSD)")
p_LFHF  <- plot_drug(HRV_plot,  "LFHF",  "Heart Rate Variability (LF/HF Ratio)")

fullplot <- grid.arrange(p_BPM, p_RMSSD, p_LFHF, ncol = 3)

ggsave("scripts/natcomms_revision/control_analyses/cardiac_physcontrols.png", fullplot, width = 24, height = 9, units = "in", dpi = 400)
