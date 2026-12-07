#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(ragg)
})

signifiers <- c("happy", "sad", "trusting", "anxious")
identity_signifier <- "Democrat"
election_day <- as.Date("2026-11-03")
snapshot_end <- as.Date("2026-12-06")
window_days <- as.integer(snapshot_end - election_day)
before_start <- election_day - window_days
before_end <- election_day - 1L
after_start <- election_day + 1L
family_alpha <- 0.05

responses <- read_csv(
  Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz"),
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(format = "%Y-%m-%d"),
    hashed_respondent_id = col_character()
  ),
  progress = FALSE,
  num_threads = 1
)

stopifnot(
  nrow(problems(responses)) == 0L,
  nrow(responses) == 820711L,
  max(responses$observation_date) == snapshot_end,
  all(responses$endorsed %in% c(0L, 1L)),
  n_distinct(responses$hashed_respondent_id, responses$observation_date,
             responses$signifier) == nrow(responses)
)

comparison_rows <- responses |>
  filter(between(observation_date, before_start, snapshot_end),
         observation_date != election_day) |>
  mutate(period = if_else(observation_date < election_day, "Before", "After"))

democrat_days <- comparison_rows |>
  filter(signifier == identity_signifier, endorsed == 1L) |>
  select(hashed_respondent_id, observation_date, period)

answers <- comparison_rows |>
  filter(signifier %in% signifiers) |>
  semi_join(democrat_days, by = c("hashed_respondent_id", "observation_date"))

observed_dates <- comparison_rows |> distinct(observation_date, period)
missing_before <- setdiff(seq(before_start, before_end, by = "day"),
                          observed_dates$observation_date)
missing_after <- setdiff(seq(after_start, snapshot_end, by = "day"),
                         observed_dates$observation_date)

# For each estimate the score measures an answer's contribution to the change.
# Sum scores within each respondent and each survey date. The usual two-way
# variance subtracts respondent-date intersections counted in both sums. A
# single intersection contains one answer because this runs separately by item.
cluster_variance <- function(score, cluster) {
  cluster_scores <- rowsum(score, cluster, reorder = FALSE)
  cluster_count <- nrow(cluster_scores)
  sum(cluster_scores^2) * cluster_count / (cluster_count - 1L)
}

summarize_change <- function(scored, rate_before, rate_after) {
  before <- scored$period == "Before"
  people_before <- n_distinct(scored$hashed_respondent_id[before])
  people_after <- n_distinct(scored$hashed_respondent_id[!before])
  people_total <- n_distinct(scored$hashed_respondent_id)
  dates_before <- n_distinct(scored$observation_date[before])
  dates_after <- n_distinct(scored$observation_date[!before])
  stopifnot(sum(before) >= 50L, sum(!before) >= 50L,
            people_before >= 20L, people_after >= 20L,
            dates_before >= 2L, dates_after >= 2L)

  respondent_variance <- cluster_variance(scored$score, scored$hashed_respondent_id)
  date_variance <- cluster_variance(scored$score, scored$observation_date)
  intersection_variance <- sum(scored$score^2) * nrow(scored) / (nrow(scored) - 1L)
  two_way_variance <- respondent_variance + date_variance - intersection_variance
  # Use the larger variance if subtracting intersections would make an interval
  # narrower than the estimate obtained by clustering in either dimension alone.
  standard_error <- sqrt(max(two_way_variance, respondent_variance, date_variance))
  degrees_freedom <- min(people_total, dates_before, dates_after) - 1L
  critical <- qt(1 - family_alpha / (2 * length(signifiers)), degrees_freedom)
  change <- rate_after - rate_before

  tibble(
    answers_before = sum(before), answers_after = sum(!before),
    yes_before = sum(scored$endorsed[before]), yes_after = sum(scored$endorsed[!before]),
    people_before, people_after, people_total,
    people_in_both = people_before + people_after - people_total,
    dates_before, dates_after, rate_before, rate_after, change,
    lower = change - critical * standard_error,
    upper = change + critical * standard_error,
    standard_error, degrees_freedom
  )
}

estimate_response_change <- function(item_answers) {
  before <- item_answers$period == "Before"
  rate_before <- mean(item_answers$endorsed[before])
  rate_after <- mean(item_answers$endorsed[!before])
  scored <- item_answers |>
    mutate(score = if_else(
      before,
      -(endorsed - rate_before) / sum(before),
      (endorsed - rate_after) / sum(!before)
    ))
  summarize_change(scored, rate_before, rate_after)
}

estimate_paired_change <- function(item_answers) {
  paired <- item_answers |>
    group_by(hashed_respondent_id) |>
    filter(n_distinct(period) == 2L) |>
    group_by(hashed_respondent_id, period) |>
    mutate(weight = 1 / n()) |>
    ungroup()

  before <- paired$period == "Before"
  rate_before <- weighted.mean(paired$endorsed[before], paired$weight[before])
  rate_after <- weighted.mean(paired$endorsed[!before], paired$weight[!before])
  change <- rate_after - rate_before
  # In a weighted respondent fixed-effects regression, each person contributes
  # equal weight in both periods. The post indicator centered within person is
  # +/- 0.5, and its slope is the mean of the individual changes.
  scored <- paired |>
    mutate(centered_post = if_else(period == "Before", -0.5, 0.5)) |>
    group_by(hashed_respondent_id) |>
    mutate(residual = endorsed - weighted.mean(endorsed, weight) - change * centered_post) |>
    ungroup() |>
    mutate(score = weight * centered_post * residual / sum(weight * centered_post^2))
  summarize_change(scored, rate_before, rate_after)
}

order_items <- function(estimates) {
  estimates |> arrange(match(signifier, signifiers))
}

primary <- answers |>
  group_by(signifier) |>
  group_modify(~ estimate_response_change(.x)) |>
  ungroup() |>
  order_items()

paired <- answers |>
  group_by(signifier) |>
  group_modify(~ estimate_paired_change(.x)) |>
  ungroup() |>
  order_items()

stopifnot(identical(primary$signifier, signifiers), identical(paired$signifier, signifiers))

count_sample <- function(data) {
  data |>
    summarise(
      responses = n(),
      respondent_days = n_distinct(hashed_respondent_id, observation_date),
      respondents = n_distinct(hashed_respondent_id),
      .groups = "drop"
    )
}

make_sample_lines <- function() {
  sample_by_period <- answers |> group_by(period) |> count_sample()
  sample_total <- count_sample(answers)
  identity_by_period <- democrat_days |> count(period, name = "democrat_yes_days")
  date_counts <- observed_dates |> count(period, name = "survey_dates")

  period_lines <- sample_by_period |>
    left_join(identity_by_period, by = "period") |>
    left_join(date_counts, by = "period") |>
    arrange(match(period, c("Before", "After"))) |>
    transmute(line = sprintf(
      "%s: %d survey dates; %d Democrat-Yes respondent-days; %d outcome responses on %d respondent-days from %d respondents.",
      period, survey_dates, democrat_yes_days, responses, respondent_days, respondents
    )) |>
    pull(line)
  c(period_lines, sprintf(
    "Both windows: %d outcome responses on %d respondent-days from %d unique respondents.",
    sample_total$responses, sample_total$respondent_days, sample_total$respondents
  ))
}

make_estimate_lines <- function(estimates) {
  with(estimates, sprintf(
    "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.1f%%\t%.1f%%\t%+.1f\t[%+.1f, %+.1f]\t%.2f\t%d",
    signifier, answers_before, answers_after, yes_before, yes_after, people_before,
    people_after, people_total, people_in_both, dates_before, dates_after,
    100 * rate_before, 100 * rate_after, 100 * change, 100 * lower, 100 * upper,
    100 * standard_error, degrees_freedom
  ))
}

format_dates <- function(dates) {
  if (length(dates) == 0L) return("none")
  paste(as.Date(dates, origin = "1970-01-01"), collapse = ", ")
}

headers <- paste(c(
  "Signifier", "Answers before", "Answers after", "Yes before", "Yes after",
  "People before", "People after", "People total", "People in both",
  "Dates before", "Dates after", "Rate before", "Rate after",
  "Change (pp)", "Simultaneous interval (pp)", "SE (pp)", "t df"
), collapse = "\t")

writeLines(c(
  "Data source: Ipseity Daily, CC BY 4.0.",
  sprintf("Snapshot: %d response observations from %s to %s.",
          nrow(responses), min(responses$observation_date), snapshot_end),
  sprintf("U.S. election day excluded: %s.", election_day),
  sprintf("Before: %s to %s. After: %s to %s. %d calendar days per window.",
          before_start, before_end, after_start, snapshot_end, window_days),
  sprintf("Dates with no survey rows before (%d): %s.", length(missing_before),
          format_dates(missing_before)),
  sprintf("Dates with no survey rows after (%d): %s.", length(missing_after),
          format_dates(missing_after)),
  make_sample_lines(),
  "",
  sprintf("%g%% simultaneous confidence intervals per set of %d changes (Bonferroni).",
          100 * (1 - family_alpha), length(signifiers)),
  "Standard errors cluster by respondent and survey date with a one-way variance floor.",
  "Each signifier answer also represents one respondent-day for that signifier.",
  "",
  "Primary comparison. Same-day Democrat Yes and an answered outcome. Each answer has equal weight.",
  headers,
  make_estimate_lines(primary),
  "",
  "Paired comparison. Respondents with eligible answers before and after for the same signifier.",
  "Rates average each respondent's period rate with equal weight per person. Yes counts are raw.",
  headers,
  make_estimate_lines(paired)
), "results.txt", useBytes = TRUE)

plot_data <- primary |>
  mutate(signifier = factor(str_to_title(signifier), levels = rev(str_to_title(signifiers))))

figure <- ggplot(plot_data, aes(x = 100 * change, y = signifier)) +
  geom_vline(xintercept = 0, colour = "#62727B", linewidth = 0.6, linetype = "dashed") +
  geom_errorbar(aes(xmin = 100 * lower, xmax = 100 * upper),
                orientation = "y", width = 0.13, colour = "#126C72", linewidth = 1) +
  geom_point(colour = "#104951", size = 3.5) +
  scale_x_continuous(breaks = scales::breaks_width(10),
                     labels = function(x) sprintf(ifelse(x > 0, "+%g", "%g"), x),
                     expand = expansion(mult = 0.10)) +
  labs(
    title = "Self-descriptions after the election",
    subtitle = "Among same-day Democrat endorsers\nOct 1–Nov 2 and Nov 4–Dec 6, 2026",
    x = "Change after the election (percentage points)", y = NULL,
    caption = "Bars show 95% simultaneous confidence intervals."
  ) +
  theme_minimal(base_family = "sans", base_size = 15) +
  theme(
    plot.background = element_rect(fill = "#FFFFFF", colour = NA),
    plot.title = element_text(size = 21, face = "bold", colour = "#152A34",
                              margin = margin(b = 8)),
    plot.subtitle = element_text(size = 14, colour = "#3F525D", lineheight = 1.17,
                                 margin = margin(b = 12)),
    plot.title.position = "plot",
    plot.caption = element_text(size = 11, colour = "#3F525D", hjust = 0,
                                margin = margin(t = 12)),
    plot.caption.position = "plot",
    axis.text = element_text(colour = "#233C48"),
    axis.text.y = element_text(face = "bold", margin = margin(r = 7)),
    axis.title.x = element_text(size = 13, colour = "#233C48", margin = margin(t = 8)),
    panel.grid = element_blank(),
    panel.grid.major.x = element_line(colour = "#DFE6E9", linewidth = 0.45),
    plot.margin = margin(16, 19, 13, 16)
  )

ggsave("visualization.png", plot = figure, device = agg_png,
       width = 6.8, height = 4.35, dpi = 220, bg = "white")
