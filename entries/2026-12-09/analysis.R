#!/usr/bin/env Rscript

library(tidyverse)

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
schema <- c(
  "endorsed", "signifier", "observation_date", "hashed_respondent_id",
  "demographics_status", "age", "sex", "ethnicity", "birth_country",
  "residence_country", "nationality", "language", "student", "employment",
  "time_on_task", "approvals"
)

responses <- read_csv(
  data_path,
  col_types = cols(
    .default = col_character(),
    endorsed = col_integer(),
    observation_date = col_date(),
    age = col_double()
  ),
  progress = FALSE
)
stopifnot(
  identical(names(responses), schema),
  nrow(problems(responses)) == 0L,
  all(responses$endorsed %in% 0:1),
  all(!is.na(responses$observation_date)),
  all(!is.na(responses$signifier) & str_trim(responses$signifier) != ""),
  all(str_detect(responses$hashed_respondent_id, "^[0-9a-f]{12}$") %in% TRUE),
  all(responses$demographics_status %in% c("available", "consent_revoked", "data_expired"))
)
revoked <- filter(responses, demographics_status == "consent_revoked")
stopifnot(all(is.na(select(revoked, age:employment))))

responses <- responses |>
  select(hashed_respondent_id, observation_date, signifier, endorsed)
person_day_keys <- c("hashed_respondent_id", "observation_date")
stopifnot(anyDuplicated(select(responses, all_of(person_day_keys), signifier)) == 0L)

dad_answers <- responses |>
  filter(signifier == "dad") |>
  transmute(hashed_respondent_id, observation_date, dad_yes = endorsed)

# A pair is two observed answers from the same person on the same date.
paired_answers <- responses |>
  filter(signifier != "dad") |>
  inner_join(dad_answers, by = person_day_keys, relationship = "many-to-one")

minimum_daily_pairs <- 2L
minimum_group_pairs <- 50L
minimum_group_people <- 20L
display_count <- 20L
confidence_level <- 0.95

# Date cells anchor the comparison to the same dates for both dad groups.
# Only the combined signifier estimates are interpreted.
shared_dates <- paired_answers |>
  group_by(signifier, observation_date) |>
  filter(
    sum(dad_yes == 1L) >= minimum_daily_pairs,
    sum(dad_yes == 0L) >= minimum_daily_pairs
  ) |>
  ungroup()

group_support <- shared_dates |>
  group_by(signifier, dad_yes) |>
  summarise(
    pairs = n(),
    people = n_distinct(hashed_respondent_id),
    .groups = "drop"
  ) |>
  group_by(signifier) |>
  filter(all(pairs >= minimum_group_pairs & people >= minimum_group_people)) |>
  ungroup()
eligible_signifiers <- distinct(group_support, signifier)
comparison_count <- nrow(eligible_signifiers)
stopifnot(comparison_count >= display_count)

eligible_pairs <- shared_dates |>
  semi_join(eligible_signifiers, by = "signifier")
date_cells <- eligible_pairs |>
  group_by(signifier, observation_date, dad_yes) |>
  summarise(
    cell_pairs = n(),
    cell_rate = mean(endorsed),
    .groups = "drop"
  ) |>
  group_by(signifier, observation_date) |>
  mutate(date_pairs = sum(cell_pairs)) |>
  group_by(signifier) |>
  mutate(date_weight = date_pairs / sum(cell_pairs)) |>
  ungroup()

# Both dad groups are standardized to the pooled paired-answer date distribution
# of the signifier. The difference is the weighted mean of the daily gaps.
standardized_rates <- date_cells |>
  group_by(signifier, dad_yes) |>
  summarise(rate = sum(date_weight * cell_rate), .groups = "drop") |>
  pivot_wider(names_from = dad_yes, values_from = rate, names_prefix = "rate_dad_")

# Sum the influence on each gap within person before computing the variance.
# Each person contributes at most once per date cell, so the diagonal
# small-cell leverage correction is sqrt(1 - 1 / cell_pairs).
cluster_errors <- eligible_pairs |>
  inner_join(
    date_cells,
    by = c("signifier", "observation_date", "dad_yes"),
    relationship = "many-to-one"
  ) |>
  mutate(
    influence = (2 * dad_yes - 1) * date_weight * (endorsed - cell_rate) /
      (cell_pairs * sqrt(1 - 1 / cell_pairs))
  ) |>
  group_by(signifier, hashed_respondent_id) |>
  summarise(person_influence = sum(influence), .groups = "drop") |>
  group_by(signifier) |>
  summarise(standard_error = sqrt(sum(person_influence^2)), .groups = "drop")

support_by_signifier <- group_support |>
  group_by(signifier) |>
  mutate(degrees_freedom = min(people) - 1L) |>
  ungroup() |>
  pivot_wider(
    names_from = dad_yes,
    values_from = c(pairs, people),
    names_prefix = "dad_"
  )

signifier_counts <- eligible_pairs |>
  group_by(signifier) |>
  summarise(
    dates = n_distinct(observation_date),
    people_total = n_distinct(hashed_respondent_id),
    .groups = "drop"
  )

# Bonferroni intervals cover the whole screened set, including the plotted items.
tail_probability <- (1 - confidence_level) / (2 * comparison_count)
estimates <- standardized_rates |>
  inner_join(cluster_errors, by = "signifier", relationship = "one-to-one") |>
  inner_join(support_by_signifier, by = "signifier", relationship = "one-to-one") |>
  inner_join(signifier_counts, by = "signifier", relationship = "one-to-one") |>
  mutate(
    difference = rate_dad_1 - rate_dad_0,
    margin = qt(1 - tail_probability, df = degrees_freedom) * standard_error,
    lower = pmax(-1, difference - margin),
    upper = pmin(1, difference + margin)
  ) |>
  arrange(desc(abs(difference)), signifier, .locale = "C") |>
  mutate(rank = row_number())

top_signifiers <- slice_head(estimates, n = display_count)
stopifnot(!any(str_detect(estimates$signifier, "[[:cntrl:]@]|\\b[[:xdigit:]]{12}\\b")))

plot_data <- top_signifiers |>
  mutate(
    signifier = factor(signifier, levels = rev(signifier)),
    direction = if_else(difference > 0, "Dad Yes", "Dad No")
  )

figure <- ggplot(plot_data, aes(x = 100 * difference, y = signifier)) +
  geom_vline(xintercept = 0, colour = "#8B97A3", linewidth = 0.55) +
  geom_segment(
    aes(x = 100 * lower, xend = 100 * upper, yend = signifier, colour = direction),
    linewidth = 0.75, alpha = 0.8, lineend = "round"
  ) +
  geom_point(aes(colour = direction), size = 2.8) +
  scale_colour_manual(values = c("Dad Yes" = "#176771", "Dad No" = "#A04428")) +
  scale_x_continuous(
    breaks = scales::breaks_width(20),
    labels = scales::label_number(style_negative = "minus", style_positive = "plus"),
    expand = expansion(mult = 0.06)
  ) +
  scale_y_discrete(labels = function(label) str_wrap(label, width = 24)) +
  labs(
    title = "What goes with saying Yes to dad?",
    subtitle = paste0(
      "Ranked by the size of the Yes-rate gap\n",
      "Lines show ", 100 * confidence_level, "% simultaneous intervals"
    ),
    x = "Yes-rate gap (percentage points)\n\u2190 Dad No                    Dad Yes \u2192",
    y = NULL
  ) +
  theme_minimal(base_family = "sans", base_size = 14) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 18, colour = "#142732"),
    plot.subtitle = element_text(size = 13, colour = "#415561", margin = margin(b = 11)),
    plot.margin = margin(18, 18, 16, 18),
    axis.text = element_text(size = 13, colour = "#182E39"),
    axis.title.x = element_text(size = 12, colour = "#182E39", margin = margin(t = 9)),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(colour = "#DFE6EA", linewidth = 0.35),
    legend.position = "none"
  )

ggsave("visualization.png", figure, width = 6.7, height = 9.2, units = "in", dpi = 180, bg = "white")

dad_yes_people <- unique(dad_answers$hashed_respondent_id[dad_answers$dad_yes == 1L])
dad_no_people <- unique(dad_answers$hashed_respondent_id[dad_answers$dad_yes == 0L])
eligible_person_days <- nrow(distinct(eligible_pairs, across(all_of(person_day_keys))))
description <- c(
  sprintf("Snapshot first date: %s", min(responses$observation_date)),
  sprintf("Snapshot last date: %s", max(responses$observation_date)),
  sprintf("Snapshot response observations: %d", nrow(responses)),
  sprintf("Snapshot respondent-days: %d", nrow(distinct(responses, across(all_of(person_day_keys))))),
  sprintf("Snapshot unique respondents: %d", n_distinct(responses$hashed_respondent_id)),
  sprintf("Snapshot signifiers: %d", n_distinct(responses$signifier)),
  sprintf("Dad response observations and respondent-days: %d", nrow(dad_answers)),
  sprintf("Dad observation dates: %d", n_distinct(dad_answers$observation_date)),
  sprintf("Dad unique respondents: %d", n_distinct(dad_answers$hashed_respondent_id)),
  sprintf("Dad Yes respondent-days: %d", sum(dad_answers$dad_yes == 1L)),
  sprintf("Dad No respondent-days: %d", sum(dad_answers$dad_yes == 0L)),
  sprintf("Dad Yes unique respondents: %d", length(dad_yes_people)),
  sprintf("Dad No unique respondents: %d", length(dad_no_people)),
  sprintf("Unique respondents with dad answers in both groups: %d", length(intersect(dad_yes_people, dad_no_people))),
  sprintf("Other signifiers paired with a dad answer: %d", n_distinct(paired_answers$signifier)),
  sprintf("Minimum pairs per dad group on a retained date: %d", minimum_daily_pairs),
  sprintf("Minimum paired respondent-days per dad group per signifier: %d", minimum_group_pairs),
  sprintf("Minimum unique respondents per dad group per signifier: %d", minimum_group_people),
  sprintf("Signifiers eligible for ranking: %d", comparison_count),
  sprintf("Paired signifier response observations across eligible comparisons: %d", nrow(eligible_pairs)),
  sprintf("Distinct respondent-days across eligible comparisons: %d", eligible_person_days),
  sprintf("Distinct respondents across eligible comparisons: %d", n_distinct(eligible_pairs$hashed_respondent_id)),
  sprintf("Ranked signifiers displayed: %d", display_count),
  sprintf("Displayed gaps favoring dad Yes: %d", sum(top_signifiers$difference > 0)),
  sprintf("Displayed gaps favoring dad No: %d", sum(top_signifiers$difference < 0)),
  sprintf("Displayed intervals excluding zero: %d", sum(top_signifiers$lower > 0 | top_signifiers$upper < 0)),
  sprintf("Familywise confidence level (percent): %g", 100 * confidence_level),
  "",
  "Rates are standardized by date among paired answers with same-date support in both dad groups.",
  "Gaps, standard errors, and interval limits are in percentage points.",
  "All estimates are ranked by absolute gap. Intervals are respondent-clustered and Bonferroni-adjusted.",
  "",
  paste(
    "rank", "signifier", "dad_yes_rate_pct", "dad_no_rate_pct", "gap_pp", "se_pp",
    "lower_pp", "upper_pp", "dad_yes_pairs", "dad_no_pairs", "dad_yes_people",
    "dad_no_people", "people_total", "dates", sep = "\t"
  )
)

write_lines(
  c(
    description,
    with(estimates, sprintf(
      "%d\t%s\t%.1f\t%.1f\t%+.1f\t%.1f\t%+.1f\t%+.1f\t%d\t%d\t%d\t%d\t%d\t%d",
      rank, signifier, 100 * rate_dad_1, 100 * rate_dad_0, 100 * difference,
      100 * standard_error, 100 * lower, 100 * upper, pairs_dad_1, pairs_dad_0,
      people_dad_1, people_dad_0, people_total, dates
    ))
  ),
  "results.txt"
)
