library(dplyr)
library(ggplot2)
library(readr)

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
confidence_level <- 0.95
expected_columns <- c(
  "endorsed", "signifier", "observation_date", "hashed_respondent_id",
  "demographics_status", "age", "sex", "ethnicity", "birth_country",
  "residence_country", "nationality", "language", "student", "employment",
  "time_on_task", "approvals"
)

stopifnot(file.exists(data_path))
header <- read_csv(data_path, n_max = 0, show_col_types = FALSE)
stopifnot(identical(names(header), expected_columns))
responses <- read_csv(
  data_path,
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(format = "%Y-%m-%d"),
    hashed_respondent_id = col_character()
  ),
  show_col_types = FALSE
)
stopifnot(
  nrow(problems(responses)) == 0L,
  !anyNA(responses),
  all(responses$endorsed %in% c(0L, 1L)),
  nrow(responses) == n_distinct(
    responses$hashed_respondent_id, responses$observation_date, responses$signifier
  )
)

# Each happy answer is one respondent-day. Use the recorded survey start date.
happy <- responses |>
  filter(signifier == "happy") |>
  transmute(
    respondent = hashed_respondent_id,
    observation_date,
    monday_offset = (as.POSIXlt(observation_date, tz = "UTC")$wday + 6L) %% 7L,
    week = observation_date - monday_offset,
    weekend = monday_offset >= 5L,
    endorsed
  ) |>
  select(-monday_offset)

summarize_day_types <- function(data) {
  data |>
    group_by(weekend) |>
    summarize(
      answers = n(),
      yes = sum(endorsed),
      share = mean(endorsed),
      respondents = n_distinct(respondent),
      dates = n_distinct(observation_date),
      .groups = "drop"
    )
}

weekend_difference <- function(rates) {
  rates$share[rates$weekend] - rates$share[!rates$weekend]
}

# Two-way cluster sandwich variance: add the respondent and week components
# and subtract their intersection, which was counted twice.
cluster_component <- function(data, ...) {
  totals <- data |>
    group_by(...) |>
    summarize(score = sum(score), .groups = "drop")
  clusters <- nrow(totals)
  stopifnot(clusters > 1L)
  list(
    clusters = clusters,
    variance = clusters / (clusters - 1) * sum(totals$score^2)
  )
}

cluster_interval <- function(data, estimate) {
  respondents <- cluster_component(data, respondent)
  weeks <- cluster_component(data, week)
  intersections <- cluster_component(data, respondent, week)
  variance <- respondents$variance + weeks$variance - intersections$variance
  stopifnot(is.finite(variance), variance > 0)
  degrees_freedom <- min(respondents$clusters, weeks$clusters) - 1L
  margin <- qt((1 + confidence_level) / 2, degrees_freedom) * sqrt(variance)
  tibble(estimate = estimate, lower = estimate - margin, upper = estimate + margin)
}

# Overall contrast: give every happy answer equal weight.
overall <- summarize_day_types(happy)
stopifnot(nrow(overall) == 2L)
overall_scores <- happy |>
  left_join(select(overall, weekend, answers, share), by = "weekend") |>
  mutate(score = if_else(weekend, 1, -1) * (endorsed - share) / answers)
overall_interval <- cluster_interval(overall_scores, weekend_difference(overall))

# Paired contrast: each respondent contributes their weekend mean minus
# their weekday mean. Repeated answers within a person and day type split
# that person's weight for the day type equally.
paired <- happy |>
  group_by(respondent) |>
  filter(any(weekend), any(!weekend)) |>
  ungroup() |>
  group_by(respondent, weekend) |>
  mutate(answers_in_day_type = n(), person_share = mean(endorsed)) |>
  ungroup()
person_day_type_rates <- distinct(paired, respondent, weekend, person_share)
paired_rates <- person_day_type_rates |>
  group_by(weekend) |>
  summarize(share = mean(person_share), .groups = "drop")
paired_difference <- weekend_difference(paired_rates)
paired_respondents <- n_distinct(paired$respondent)
person_midpoints <- person_day_type_rates |>
  group_by(respondent) |>
  summarize(midpoint = mean(person_share), .groups = "drop")

# Scores for the equivalent weighted respondent fixed effects model.
# The within-person weekend regressor is +/- 1/2, so the sum of its
# weighted squares is half the number of paired respondents.
paired_scores <- paired |>
  left_join(person_midpoints, by = "respondent") |>
  mutate(
    centered_weekend = if_else(weekend, 0.5, -0.5),
    residual = endorsed - (midpoint + centered_weekend * paired_difference),
    score = centered_weekend * residual /
      (answers_in_day_type * paired_respondents / 2)
  )
paired_interval <- cluster_interval(paired_scores, paired_difference)
paired_counts <- count(paired, weekend, name = "answers")

comparisons <- bind_rows(
  mutate(overall_interval, comparison = "All happy answers"),
  mutate(paired_interval, comparison = "Same respondents")
) |>
  mutate(comparison = factor(comparison, levels = rev(comparison)))
confidence_label <- sprintf("%.0f%%", 100 * confidence_level)

day_type_lines <- function(summary) {
  with(
    summary,
    sprintf(
      "%s: %d Yes / %d answers (%.1f%%); %d respondent-days; %d unique respondents; %d dates.",
      if_else(weekend, "Weekend", "Weekday"),
      yes, answers, 100 * share, answers, respondents, dates
    )
  )
}

interval_line <- function(interval) {
  with(
    interval,
    sprintf(
      "Weekend minus weekday: %+.1f percentage points (%s CI %+.1f to %+.1f).",
      100 * estimate, confidence_label, 100 * lower, 100 * upper
    )
  )
}

writeLines(
  c(
    "Study: weekday versus weekend answers to happy.",
    "Source: Ipseity Daily (CC BY 4.0).",
    sprintf(
      "Snapshot: %d response observations; %s through %s.",
      nrow(responses), min(responses$observation_date), max(responses$observation_date)
    ),
    sprintf(
      "Happy: %d answers; %d respondent-days; %d unique respondents; %d dates; %d calendar weeks.",
      nrow(happy), nrow(happy), n_distinct(happy$respondent),
      n_distinct(happy$observation_date), n_distinct(happy$week)
    ),
    "Day type: weekday is Monday through Friday; weekend is Saturday and Sunday.",
    sprintf(
      "Intervals use %s confidence and two-way clustering by respondent and Monday-start calendar week.",
      confidence_label
    ),
    "",
    "Overall comparison, weighted equally by answer",
    day_type_lines(overall),
    interval_line(overall_interval),
    "",
    "Paired comparison, weighted equally by respondent",
    sprintf(
      "Paired sample: %d answers; %d respondent-days; %d unique respondents.",
      nrow(paired), nrow(paired), paired_respondents
    ),
    sprintf(
      "Weekday: %d answers. Weekend: %d answers.",
      paired_counts$answers[!paired_counts$weekend],
      paired_counts$answers[paired_counts$weekend]
    ),
    sprintf(
      "Person-weighted Yes rates: %.1f%% on weekdays and %.1f%% on weekends.",
      100 * paired_rates$share[!paired_rates$weekend],
      100 * paired_rates$share[paired_rates$weekend]
    ),
    interval_line(paired_interval)
  ),
  "results.txt",
  useBytes = TRUE
)

figure <- ggplot(comparisons, aes(y = comparison, x = 100 * estimate)) +
  geom_vline(xintercept = 0, linewidth = 0.6, linetype = "dashed", color = "#536269") +
  geom_errorbar(
    aes(xmin = 100 * lower, xmax = 100 * upper),
    orientation = "y", width = 0.12, linewidth = 1.05, color = "#00685F"
  ) +
  geom_point(size = 4, color = "#00685F") +
  expand_limits(x = 0) +
  scale_x_continuous(
    breaks = scales::breaks_extended(n = 6),
    labels = scales::label_number(style_positive = "plus"),
    expand = expansion(mult = 0.13),
    minor_breaks = NULL
  ) +
  scale_y_discrete(expand = expansion(add = 0.72)) +
  labs(
    title = "Does “happy” describe you today?",
    subtitle = "Weekend minus weekday share answering Yes",
    x = "Difference (percentage points)",
    y = NULL,
    caption = paste(confidence_label, "confidence intervals")
  ) +
  theme_minimal(base_size = 15) +
  theme(
    text = element_text(color = "#172C36"),
    plot.background = element_rect(fill = "#FFFFFF", color = NA),
    plot.title = element_text(face = "bold", size = 23),
    plot.subtitle = element_text(size = 16, margin = margin(t = 7, b = 12)),
    plot.title.position = "plot",
    plot.caption.position = "plot",
    plot.caption = element_text(hjust = 0, size = 13, margin = margin(t = 14)),
    axis.title.x = element_text(size = 15, margin = margin(t = 9)),
    axis.text = element_text(color = "#243943", size = 15),
    axis.text.y = element_text(margin = margin(r = 10)),
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(color = "#E6ECEC", linewidth = 0.45),
    plot.margin = margin(20, 24, 17, 22)
  )

ggsave("visualization.png", figure, width = 7.8, height = 4.3, units = "in", dpi = 180)
