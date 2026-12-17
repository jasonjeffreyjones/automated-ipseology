#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(scales)
})

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
excluded <- c(
  "male", "female", "woman", "man", "guy", "she/her", "he/him",
  "daughter", "son", "girl", "boy", "sister"
)
rank_size <- 15L
minimum_answers <- 50L
minimum_respondents <- 20L
confidence <- 0.95

answers <- read_csv(
  data_path,
  col_types = cols(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(format = "%Y-%m-%d"),
    hashed_respondent_id = col_character(),
    sex = col_character(),
    .default = col_skip()
  ),
  show_col_types = FALSE,
  progress = FALSE
)
stopifnot(
  nrow(problems(answers)) == 0L,
  !anyNA(select(answers, -sex)),
  all(answers$endorsed %in% 0:1)
)

included <- answers |>
  filter(sex %in% c("Male", "Female"), !tolower(signifier) %in% excluded)

# An answer is the unit for the point estimate. Keep the totals for each
# respondent together so repeat answers contribute to one uncertainty score.
by_respondent <- included |>
  group_by(signifier, sex, hashed_respondent_id) |>
  summarise(answers = n(), yes = sum(endorsed), .groups = "drop")

by_sex <- by_respondent |>
  group_by(signifier, sex) |>
  summarise(
    answers = sum(answers),
    yes = sum(yes),
    respondents = n(),
    rate = yes / answers,
    .groups = "drop"
  )

gaps <- by_sex |>
  pivot_wider(
    names_from = sex,
    values_from = c(answers, yes, respondents, rate)
  ) |>
  filter(!is.na(rate_Male), !is.na(rate_Female)) |>
  mutate(
    gap = rate_Male - rate_Female,
    supported = pmin(answers_Male, answers_Female) >= minimum_answers &
      pmin(respondents_Male, respondents_Female) >= minimum_respondents
  ) |>
  arrange(desc(abs(gap)), signifier)

# The score for a respondent is that person's contribution to the difference
# of the two sample means. Group across sex as well as date so a respondent
# would still be one cluster if their recorded sex changed across dates.
cluster_errors <- by_respondent |>
  inner_join(by_sex, by = c("signifier", "sex"), suffix = c("", "_total")) |>
  mutate(
    score = (yes - answers * rate) / answers_total,
    signed_score = if_else(sex == "Male", score, -score)
  ) |>
  group_by(signifier, hashed_respondent_id) |>
  summarise(score = sum(signed_score), .groups = "drop") |>
  group_by(signifier) |>
  summarise(
    clusters = n(),
    score_squares = sum(score^2),
    .groups = "drop"
  )

# Bonferroni accounts for screening the whole list before reporting its
# extremes. Use the smaller group's cluster count for the t reference.
tail_probability <- (1 - confidence) / (2 * nrow(gaps))
ranked <- gaps |>
  filter(supported) |>
  left_join(cluster_errors, by = "signifier") |>
  mutate(
    standard_error = sqrt(score_squares * clusters / (clusters - 1)),
    critical = qt(1 - tail_probability, df = pmin(respondents_Male, respondents_Female) - 1),
    lower = pmax(-1, gap - critical * standard_error),
    upper = pmin(1, gap + critical * standard_error)
  ) |>
  slice_head(n = rank_size)

# The reported ranks must also be the first ranks before the support check.
stopifnot(
  nrow(ranked) == rank_size,
  identical(ranked$signifier, head(gaps$signifier, rank_size)),
  all(ranked$standard_error > 0)
)

# The article groups these literal kinship and spousal labels descriptively.
family_roles <- c(
  "brother", "niece", "aunt", "nephew", "uncle", "mom", "mama",
  "mother", "wife", "dad", "father", "husband"
)

sample_counts <- function(data) {
  sprintf(
    "%d response observations; %d respondent-days; %d unique respondents",
    nrow(data),
    n_distinct(data$hashed_respondent_id, data$observation_date),
    n_distinct(data$hashed_respondent_id)
  )
}

ranked_answers <- included |> semi_join(ranked, by = "signifier")
ranked_observations <- ranked_answers |>
  group_by(signifier) |>
  summarise(
    respondent_days = n_distinct(hashed_respondent_id, observation_date),
    respondents = n_distinct(hashed_respondent_id),
    .groups = "drop"
  )
ranked <- ranked |> left_join(ranked_observations, by = "signifier")

result_rows <- ranked |>
  transmute(
    line = sprintf(
      "%02d | %s | %d/%d | %d | %.1f | %d/%d | %d | %.1f | %+.1f | [%+.1f, %+.1f] | %d | %d",
      row_number(), signifier,
      yes_Male, answers_Male, respondents_Male, 100 * rate_Male,
      yes_Female, answers_Female, respondents_Female, 100 * rate_Female,
      100 * gap, 100 * lower, 100 * upper, respondent_days, respondents
    )
  ) |>
  pull(line)

result_lines <- c(
  "Ipseity Daily, Male and Female endorsement rates",
  sprintf(
    "Observation dates: %s through %s (%d dates)",
    min(answers$observation_date), max(answers$observation_date),
    n_distinct(answers$observation_date)
  ),
  paste("Full snapshot:", sample_counts(answers)),
  sprintf("Signifiers in the full snapshot: %d", n_distinct(answers$signifier)),
  sprintf("Requested exclusions: %d (%s)", length(excluded), paste(excluded, collapse = ", ")),
  sprintf("Requested exclusions present: %d", n_distinct(answers$signifier[tolower(answers$signifier) %in% excluded])),
  sprintf("Answers with missing sex: %d", sum(is.na(answers$sex))),
  sprintf("Answers with another recorded sex value: %d", sum(!is.na(answers$sex) & !answers$sex %in% c("Male", "Female"))),
  paste("Comparison sample after both filters:", sample_counts(included)),
  paste("Male comparison sample:", sample_counts(filter(included, sex == "Male"))),
  paste("Female comparison sample:", sample_counts(filter(included, sex == "Female"))),
  paste("Sample across the reported signifiers:", sample_counts(ranked_answers)),
  sprintf("Signifiers compared with answers in both groups: %d", nrow(gaps)),
  sprintf(
    "Signifiers with at least %d answers and %d unique respondents per group: %d",
    minimum_answers, minimum_respondents, sum(gaps$supported)
  ),
  sprintf("Signifiers reported, ranked by the absolute unrounded gap: %d", nrow(ranked)),
  sprintf("Reported signifiers with higher Male / higher Female rates: %d / %d", sum(ranked$gap > 0), sum(ranked$gap < 0)),
  sprintf("Reported signifiers naming kinship or spousal roles: %d", sum(ranked$signifier %in% family_roles)),
  sprintf(
    "Reported gaps whose Bonferroni-adjusted %.0f%% intervals exclude zero: %d",
    100 * confidence, sum(ranked$lower > 0 | ranked$upper < 0)
  ),
  "Rates are percentages of answered items. Gaps are Male minus Female in percentage points.",
  "Intervals use respondent-clustered standard errors and a t reference, adjusted across all compared signifiers.",
  "Rank | Signifier | Male Yes/answers | Male unique respondents | Male % | Female Yes/answers | Female unique respondents | Female % | Gap (pp) | Adjusted interval (pp) | Respondent-days | Unique respondents",
  result_rows
)

plot_data <- ranked |>
  mutate(
    label = factor(signifier, levels = rev(signifier)),
    higher_rate = if_else(gap > 0, "Male", "Female")
  )
figure <- ggplot(plot_data, aes(y = label)) +
  geom_vline(xintercept = 0, color = "#53616A", linewidth = 0.55) +
  geom_segment(
    aes(x = 100 * lower, xend = 100 * upper, yend = label, color = higher_rate),
    linewidth = 0.85, lineend = "round", show.legend = FALSE
  ) +
  geom_point(aes(x = 100 * gap, color = higher_rate), size = 3.0, show.legend = FALSE) +
  scale_color_manual(values = c(Female = "#A14020", Male = "#14616B")) +
  scale_x_continuous(
    limits = c(-100, 100),
    breaks = seq(-100, 100, by = 50),
    labels = label_number(style_positive = "plus", style_negative = "minus"),
    expand = expansion(mult = 0.02)
  ) +
  labs(
    title = "Largest gaps in self-description",
    subtitle = "Higher Female rate to the left, higher Male rate to the right",
    x = "Male minus Female rate (percentage points)",
    y = NULL,
    caption = sprintf("Lines show %.0f%% intervals adjusted for %d comparisons.", 100 * confidence, nrow(gaps))
  ) +
  theme_minimal(base_size = 15.5) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    plot.title.position = "plot",
    plot.caption.position = "plot",
    plot.title = element_text(face = "bold", size = 20, color = "#192A35"),
    plot.subtitle = element_text(size = 11.5, color = "#3C4B55", margin = margin(t = 4, b = 13)),
    plot.caption = element_text(size = 10.5, color = "#3C4B55", hjust = 0, margin = margin(t = 14)),
    axis.text = element_text(color = "#253644"),
    axis.text.y = element_text(margin = margin(r = 8)),
    axis.text.x = element_text(size = 12),
    axis.title.x = element_text(size = 12, margin = margin(t = 11)),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = "#E2E8EA", linewidth = 0.45),
    panel.grid.major.y = element_line(color = "#F0F3F4", linewidth = 0.4),
    plot.margin = margin(16, 20, 16, 16)
  )

ggsave("visualization.png", figure, width = 5.8, height = 7.5, dpi = 240, bg = "white")
write_lines(result_lines, "results.txt")
