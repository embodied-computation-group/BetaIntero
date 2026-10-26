################################################################################
## Supplementary Figure S8: drug guesses by drug administered
##
## Proportion of each guessed drug, split by the drug actually taken, for the
## first-session guesses used in the blinding analysis (01_blinding_bf.R), with
## sub 4024 and 4049 excluded as in the other analyses.
################################################################################

pacman::p_load(tidyverse, scales)

OUT <- here::here("scripts", "natcomms_revision", "blinding", "results")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

drug_levels <- c(plac = "Placebo", prop = "Propranolol", biso = "Bisoprolol")
drug_colours <- c(Placebo = "#7166CE", Propranolol = "#CF66B8", Bisoprolol = "#67C5AB")

StateSurveys_scores <- read_csv(here::here("data", "StateSurveys_scores.csv"))

drug_guess <- StateSurveys_scores %>%
  filter(iteration == 0, !Subject_ID %in% c(4024, 4049)) %>%
  mutate(Drug = factor(drug_levels[Drug], levels = drug_levels),
         PerceivedDrug = factor(drug_levels[PerceivedDrug], levels = drug_levels))

drug_guess %>% count(Drug, PerceivedDrug) %>% group_by(Drug) %>% mutate(pct = round(100 * n / sum(n), 1)) %>% print()

p_s8 <- ggplot(drug_guess, aes(x = Drug, fill = PerceivedDrug)) +
  geom_bar(position = position_fill(reverse = TRUE)) +
  scale_fill_manual(values = drug_colours) +
  scale_y_continuous(labels = percent) +
  labs(x = "Actual Drug Administered", y = "Percentage of Participants", fill = "Guessed Drug") +
  theme_classic(base_size = 17.6) +
  theme(axis.text = element_text(size = 14.2),
        legend.text = element_text(size = 14.2))

ggsave(file.path(OUT, "supp_fig_S8_drug_guess.jpg"), p_s8,
       width = 2048 / 300, height = 1463 / 300, dpi = 300)
ggsave(file.path(OUT, "supp_fig_S8_drug_guess.png"), p_s8,
       width = 2048 / 300, height = 1463 / 300, dpi = 300)
