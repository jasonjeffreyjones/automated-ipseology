#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(tidyverse))

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
schema <- c(
  "endorsed", "signifier", "observation_date", "hashed_respondent_id",
  "demographics_status", "age", "sex", "ethnicity", "birth_country",
  "residence_country", "nationality", "language", "student", "employment",
  "time_on_task", "approvals"
)
header <- read_csv(data_path, n_max = 0, show_col_types = FALSE)
stopifnot(identical(names(header), schema))

responses <- read_csv(
  data_path,
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(),
    hashed_respondent_id = col_character()
  )
)
stopifnot(
  nrow(problems(responses)) == 0L,
  nrow(responses) == 853746L,
  max(responses$observation_date) == as.Date("2026-12-26"),
  all(responses$endorsed %in% c(0L, 1L)),
  !anyNA(responses$signifier),
  all(nzchar(responses$signifier)),
  !anyNA(responses$observation_date),
  !anyNA(responses$hashed_respondent_id),
  all(str_detect(responses$hashed_respondent_id, "^[0-9a-f]{12}$")),
  anyDuplicated(responses[c("hashed_respondent_id", "observation_date", "signifier")]) == 0L
)

# Pair only recorded answers from the same respondent and survey date.
democrat <- responses |>
  filter(signifier == "Democrat") |>
  transmute(hashed_respondent_id, observation_date, democrat_yes = endorsed)

paired <- responses |>
  filter(signifier != "Democrat") |>
  inner_join(democrat, by = c("hashed_respondent_id", "observation_date"))

# Only dates with paired answers in both groups can inform a within-date
# comparison. Single-group dates receive no weight and are excluded from counts.
date_counts <- paired |>
  group_by(signifier, observation_date) |>
  summarise(
    n = n(),
    n_yes = sum(democrat_yes),
    n_no = n - n_yes,
    yes_rate = sum(endorsed * democrat_yes) / n_yes,
    no_rate = sum(endorsed * (1L - democrat_yes)) / n_no,
    .groups = "drop"
  ) |>
  filter(n_yes > 0L, n_no > 0L) |>
  mutate(
    group_share = n_yes / n,
    day_mean = (n_yes * yes_rate + n_no * no_rate) / n,
    overlap_weight = n_yes * n_no / n
  )

comparable <- paired |>
  semi_join(date_counts, by = c("signifier", "observation_date"))

minimum_answers <- 50L
minimum_respondents <- 20L
rank_count <- 20L
family_alpha <- 0.05

eligible <- comparable |>
  group_by(signifier) |>
  summarise(
    answers = n(),
    dates = n_distinct(observation_date),
    respondents = n_distinct(hashed_respondent_id),
    yes_answers = sum(democrat_yes),
    no_answers = answers - yes_answers,
    yes_respondents = n_distinct(hashed_respondent_id[democrat_yes == 1L]),
    no_respondents = n_distinct(hashed_respondent_id[democrat_yes == 0L]),
    .groups = "drop"
  ) |>
  filter(
    yes_answers >= minimum_answers, no_answers >= minimum_answers,
    yes_respondents >= minimum_respondents, no_respondents >= minimum_respondents
  )
stopifnot(nrow(eligible) >= rank_count)

# Use the same date weights for both rates, emphasizing dates with more
# observations and better group overlap. The gap equals the coefficient on
# Democrat Yes in a linear probability model with survey-date fixed effects.
effects <- date_counts |>
  semi_join(eligible, by = "signifier") |>
  group_by(signifier) |>
  summarise(
    yes_rate = weighted.mean(yes_rate, overlap_weight),
    no_rate = weighted.mean(no_rate, overlap_weight),
    gap = yes_rate - no_rate,
    sum_squares = sum(overlap_weight),
    .groups = "drop"
  )

# Cluster the residual score by respondent, including respondents who appear
# on different dates or in both answer groups. The within-date residualization
# computes the date fixed-effects regression without a large model matrix.
variance <- comparable |>
  inner_join(select(date_counts, signifier, observation_date, group_share, day_mean),
             by = c("signifier", "observation_date")) |>
  inner_join(select(effects, signifier, gap), by = "signifier") |>
  mutate(
    centered_democrat = democrat_yes - group_share,
    residual = endorsed - day_mean - gap * centered_democrat,
    score = centered_democrat * residual
  ) |>
  group_by(signifier, hashed_respondent_id) |>
  summarise(cluster_score = sum(score), .groups = "drop") |>
  group_by(signifier) |>
  summarise(score_squares = sum(cluster_score^2), .groups = "drop")

# Bonferroni intervals cover the full eligible family, including the items
# selected for display by observed gap magnitude.
comparison_count <- nrow(eligible)
estimates <- eligible |>
  inner_join(effects, by = "signifier") |>
  inner_join(variance, by = "signifier") |>
  mutate(
    correction = (respondents / (respondents - 1L)) *
      ((answers - 1L) / (answers - dates - 1L)),
    se = sqrt(correction * score_squares) / sum_squares,
    critical = qt(1 - family_alpha / (2 * comparison_count), df = respondents - 1L),
    # A zero residual variance cannot support a zero-width interval.
    lower = if_else(se > 0, pmax(-1, gap - critical * se), -1),
    upper = if_else(se > 0, pmin(1, gap + critical * se), 1),
    excludes_zero = lower > 0 | upper < 0
  ) |>
  arrange(desc(abs(gap)), signifier)

top <- estimates |>
  slice_head(n = rank_count) |>
  mutate(rank = row_number())
stopifnot(
  all(is.finite(estimates$se)),
  !any(str_detect(top$signifier, "[[:cntrl:]@]"))
)

count_days <- function(data) {
  nrow(distinct(data, hashed_respondent_id, observation_date))
}

sample_lines <- function(label, data) {
  c(
    sprintf("%s response observations: %d", label, nrow(data)),
    sprintf("%s respondent-days: %d", label, count_days(data)),
    sprintf("%s unique respondents: %d", label, n_distinct(data$hashed_respondent_id))
  )
}

eligible_pairs <- comparable |>
  semi_join(eligible, by = "signifier")

both_groups <- democrat |>
  distinct(hashed_respondent_id, democrat_yes) |>
  count(hashed_respondent_id) |>
  filter(n == 2L) |>
  nrow()

results <- c(
  "Same-day signifiers ranked by the absolute Democrat Yes minus No gap",
  "Rates are overlap-weighted across days with both groups represented for the item.",
  "Intervals are respondent-clustered and Bonferroni-adjusted across eligible items.",
  "",
  sprintf("Snapshot first date: %s", min(responses$observation_date)),
  sprintf("Snapshot last date: %s", max(responses$observation_date)),
  sprintf("Snapshot observation dates: %d", n_distinct(responses$observation_date)),
  sprintf("Snapshot signifiers: %d", n_distinct(responses$signifier)),
  sample_lines("Snapshot", responses),
  sprintf("Democrat observation dates: %d", n_distinct(democrat$observation_date)),
  sample_lines("Democrat", democrat),
  sample_lines("Democrat Yes", filter(democrat, democrat_yes == 1L)),
  sample_lines("Democrat No", filter(democrat, democrat_yes == 0L)),
  sprintf("Respondents recorded in both Democrat groups: %d", both_groups),
  sprintf("Other signifiers paired on the same respondent-day: %d", n_distinct(paired$signifier)),
  sample_lines("Eligible comparisons (other item)", eligible_pairs),
  sprintf("Minimum paired observations per group: %d", minimum_answers),
  sprintf("Minimum unique respondents per group: %d", minimum_respondents),
  sprintf("Eligible comparisons: %d", comparison_count),
  sprintf("Ranked signifiers reported: %d", rank_count),
  sprintf("Simultaneous confidence level (percent): %.0f", 100 * (1 - family_alpha)),
  sprintf("Eligible comparisons with zero estimated variance: %d", sum(estimates$se == 0)),
  sprintf("Eligible comparisons with intervals excluding zero: %d", sum(estimates$excludes_zero)),
  sprintf("Reported comparisons with intervals excluding zero: %d", sum(top$excludes_zero)),
  sprintf("Reported gaps favoring Democrat Yes: %d", sum(top$gap > 0)),
  sprintf("Reported gaps favoring Democrat No: %d", sum(top$gap < 0)),
  "",
  paste(
    c("Rank", "Signifier", "Democrat Yes rate (%)", "Democrat No rate (%)",
      "Gap (pp)", "Lower (pp)", "Upper (pp)", "Paired answers", "Unique respondents",
      "Dates", "Democrat Yes answers", "Democrat No answers",
      "Democrat Yes unique respondents", "Democrat No unique respondents"),
    collapse = "\t"
  ),
  with(top, sprintf(
    "%d\t%s\t%.1f\t%.1f\t%+.1f\t%+.1f\t%+.1f\t%d\t%d\t%d\t%d\t%d\t%d\t%d",
    rank, signifier, 100 * yes_rate, 100 * no_rate, 100 * gap, 100 * lower, 100 * upper,
    answers, respondents, dates, yes_answers, no_answers, yes_respondents, no_respondents
  ))
)
write_lines(results, "results.txt")

plot_data <- top |>
  mutate(
    signifier = factor(signifier, levels = rev(signifier)),
    higher_rate = if_else(gap > 0, "Democrat Yes", "Democrat No")
  )

figure <- ggplot(plot_data, aes(x = 100 * gap, y = signifier)) +
  geom_vline(xintercept = 0, linewidth = 0.55, color = "#6E7684") +
  geom_errorbar(
    aes(xmin = 100 * lower, xmax = 100 * upper, color = higher_rate),
    orientation = "y", width = 0.24, linewidth = 0.6
  ) +
  geom_point(aes(color = higher_rate), size = 2.6) +
  scale_color_manual(values = c("Democrat Yes" = "#10696C", "Democrat No" = "#A44D24")) +
  scale_x_continuous(
    breaks = scales::breaks_width(20),
    labels = function(x) if_else(x > 0, sprintf("+%d", x), sprintf("%d", x)),
    expand = expansion(mult = 0.05)
  ) +
  labs(
    title = "Which signifiers distinguish Democrat Yes?",
    subtitle = paste(
      "Ranked by gap size among same-day answers.",
      "Lines show simultaneous 95% confidence intervals.", sep = "\n"
    ),
    x = "Yes-rate gap in percentage points (Democrat Yes minus No)",
    y = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    plot.background = element_rect(fill = "#FFFFFF", color = NA),
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 19, color = "#182333"),
    plot.subtitle = element_text(color = "#3F4C5D", lineheight = 1.16, margin = margin(b = 14)),
    axis.title.x = element_text(size = 11, color = "#293547", margin = margin(t = 12)),
    axis.text = element_text(color = "#293547"),
    axis.text.y = element_text(size = 12),
    panel.grid.major.y = element_line(color = "#F0F2F5", linewidth = 0.3),
    panel.grid.major.x = element_line(color = "#E0E5EB", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    plot.margin = margin(18, 21, 14, 18)
  )

ggsave("visualization.png", figure, width = 7.5, height = 9.6, dpi = 200, bg = "white")
