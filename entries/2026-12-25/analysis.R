library(tidyverse)
library(sandwich)

Sys.setenv(TZ = "UTC")

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
election_date <- as.Date("2026-11-03")
window_days <- 49L
confidence <- 0.95
min_responses <- 50L
min_respondents <- 20L

responses <- read_csv(
  data_path,
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date("%Y-%m-%d"),
    hashed_respondent_id = col_character()
  ),
  progress = FALSE
)

stopifnot(
  nrow(problems(responses)) == 0L,
  nrow(responses) == 850446L,
  !anyNA(responses$observation_date),
  max(responses$observation_date) == as.Date("2026-12-24")
)

calendar <- tibble(
  days_from_election = seq.int(-window_days, window_days),
  observation_date = election_date + days_from_election
) |>
  mutate(
    post = as.integer(days_from_election > 0L),
    weeks_from_election = days_from_election / 7,
    weekday = factor(format(observation_date, "%u"), levels = 1:7),
    week = sign(days_from_election) * ceiling(abs(weeks_from_election)),
    survey_present = observation_date %in% responses$observation_date,
    gap_id = cumsum(survey_present)
  )

voter <- responses |>
  filter(signifier == "voter") |>
  inner_join(calendar, by = "observation_date")

# The canonical key gives one voter answer per responding person and date.
stopifnot(
  all(voter$endorsed %in% 0:1),
  !anyNA(voter$hashed_respondent_id),
  anyDuplicated(voter[c("hashed_respondent_id", "observation_date")]) == 0L
)

comparison <- voter |>
  filter(days_from_election != 0L)

summarize_answers <- function(data) {
  data |>
    summarize(
      responses = n(),
      respondents = n_distinct(hashed_respondent_id),
      dates = n_distinct(observation_date),
      yes = sum(endorsed),
      rate = mean(endorsed),
      .groups = "drop"
    )
}

periods <- comparison |>
  group_by(post) |>
  summarize_answers()

stopifnot(
  identical(periods$post, 0:1),
  all(periods$responses >= min_responses),
  all(periods$respondents >= min_respondents)
)

coverage <- calendar |>
  filter(days_from_election != 0L) |>
  group_by(post) |>
  summarize(
    start = min(observation_date),
    end = max(observation_date),
    survey_dates = sum(survey_present),
    no_survey = sum(!survey_present),
    .groups = "drop"
  ) |>
  left_join(select(periods, post, dates), by = "post") |>
  mutate(no_voter_with_survey = survey_dates - dates)

gaps <- calendar |>
  filter(!survey_present) |>
  group_by(gap_id) |>
  summarize(start = min(observation_date), end = max(observation_date),
            .groups = "drop")

on_election_day <- voter |>
  filter(days_from_election == 0L)

repeats <- comparison |>
  group_by(hashed_respondent_id) |>
  summarize(answer_dates = n(), both_periods = n_distinct(post) == 2L,
            .groups = "drop")

# A linear probability model expresses the contrast in percentage points.
# Two-way clustering allows dependence within a respondent and within a date.
# Respondent-date intersections are singletons for this signifier.
estimate_change <- function(formula, data, confidence) {
  model <- lm(formula, data = data, na.action = na.fail)
  variance <- vcovCL(
    model,
    cluster = data[c("hashed_respondent_id", "observation_date")],
    type = "HC1",
    multi0 = TRUE
  )
  df <- min(n_distinct(data$hashed_respondent_id),
            n_distinct(data$observation_date)) - 1L
  estimate <- unname(coef(model)["post"])
  standard_error <- unname(sqrt(variance["post", "post"]))
  stopifnot(is.finite(estimate), is.finite(standard_error))
  margin <- qt((1 + confidence) / 2, df) * standard_error

  tibble(
    estimate = estimate,
    lower = estimate - margin,
    upper = estimate + margin,
    df = df
  )
}

period_change <- estimate_change(
  endorsed ~ post + weekday, comparison, confidence
)

# Separate straight-line trends let the estimated level change at the
# election differ from the average difference between the two periods.
level_change <- estimate_change(
  endorsed ~ post * weeks_from_election + weekday, comparison, confidence
)

weekly <- comparison |>
  group_by(week, post) |>
  summarize(
    date = as.Date(mean(as.numeric(observation_date)), origin = "1970-01-01"),
    responses = n(),
    respondents = n_distinct(hashed_respondent_id),
    dates = n_distinct(observation_date),
    rate = mean(endorsed),
    .groups = "drop"
  ) |>
  mutate(
    week_start = election_date + if_else(
      week < 0, 7 * week, 7 * (week - 1) + 1
    ),
    week_end = week_start + 6,
    period = factor(post, levels = 0:1, labels = c("Before", "After"))
  ) |>
  filter(responses >= min_responses, respondents >= min_respondents)

pct <- function(x) sprintf("%.1f%%", 100 * x)
pp <- function(x) sprintf("%+.1f", 100 * x)

describe_change <- function(label, estimate) {
  sprintf(
    "%s: %s percentage points (%s CI %s to %s; t df = %d)",
    label, pp(estimate$estimate), pct(confidence),
    pp(estimate$lower), pp(estimate$upper), estimate$df
  )
}

describe_period <- function(index, label) {
  row <- periods[index, ]
  period_dates <- coverage[index, ]
  sprintf(
    paste0(
      "%s (%s to %s): %d calendar dates, %d survey dates, %d voter dates, ",
      "%d dates with no survey records, %d survey dates without voter answers; ",
      "%d Yes, %d voter answers, %d respondent-days, %d unique respondents; ",
      "%s Yes"
    ),
    label, format(period_dates$start), format(period_dates$end), window_days,
    period_dates$survey_dates, row$dates, period_dates$no_survey,
    period_dates$no_voter_with_survey, row$yes, row$responses,
    row$responses, row$respondents, pct(row$rate)
  )
}

writeLines(
  c(
    "Voter self-identification around the 2026 election",
    sprintf(
      "Canonical snapshot: %d response observations across all signifiers, through %s",
      nrow(responses), format(max(responses$observation_date))
    ),
    sprintf("Election date: %s", format(election_date)),
    sprintf("Calendar window on each side: %d days (%d weeks)",
            window_days, window_days / 7),
    sprintf("Minimum for interpreting a weekly rate: %d answers and %d respondents",
            min_responses, min_respondents),
    sprintf(
      "Election Day (excluded): %d voter answers, %d respondent-days, %d unique respondents",
      nrow(on_election_day), nrow(on_election_day),
      n_distinct(on_election_day$hashed_respondent_id)
    ),
    describe_period(1L, "Before"),
    describe_period(2L, "After"),
    sprintf(
      paste0(
        "Combined comparison: %d voter answers, %d respondent-days, ",
        "%d unique respondents across %d voter dates"
      ),
      nrow(comparison), nrow(comparison), nrow(repeats), sum(periods$dates)
    ),
    sprintf(
      "Repeat participation: %d respondents answered on multiple dates; %d answered in both periods",
      sum(repeats$answer_dates > 1L), sum(repeats$both_periods)
    ),
    sprintf("Dates with no survey records in the comparison: %d",
            sum(coverage$no_survey)),
    sprintf("Gaps without any survey records: %s to %s inclusive",
            format(gaps$start), format(gaps$end)),
    describe_change("Weekday-adjusted period difference (after minus before)",
                    period_change),
    describe_change("Weekday-adjusted level change at election with separate linear trends",
                    level_change),
    "",
    "Weekly rates plotted (calendar start to end, observed dates, answers, respondents, Yes rate):",
    sprintf(
      "%s to %s | %d dates | %d answers | %d respondents | %s",
      format(weekly$week_start), format(weekly$week_end), weekly$dates,
      weekly$responses, weekly$respondents, pct(weekly$rate)
    )
  ),
  "results.txt"
)

ink <- "#19283C"
muted <- "#45556B"
before_color <- "#1B5F89"
after_color <- "#9C4926"

chart <- ggplot(weekly, aes(date, rate)) +
  geom_rect(
    data = gaps, inherit.aes = FALSE,
    aes(xmin = start - 0.5, xmax = end + 0.5, ymin = -Inf, ymax = Inf),
    fill = "#E5E8EF"
  ) +
  geom_vline(xintercept = election_date, color = muted,
             linewidth = 0.55, linetype = "22") +
  geom_point(aes(color = period, shape = period), size = 3.6) +
  annotate(
    "text", x = election_date - 24, y = 0.96, label = "Before election",
    size = 4.15, color = before_color, fontface = "bold"
  ) +
  annotate(
    "text", x = election_date + 30, y = 0.96, label = "After election",
    size = 4.15, color = after_color, fontface = "bold"
  ) +
  scale_color_manual(values = c(Before = before_color, After = after_color)) +
  scale_shape_manual(values = c(Before = 16, After = 18)) +
  scale_x_date(
    limits = range(calendar$observation_date),
    breaks = election_date + c(-49, -28, 0, 21, 49),
    date_labels = "%b %d",
    expand = expansion(add = 2)
  ) +
  scale_y_continuous(
    breaks = seq(0.6, 1, 0.1),
    labels = scales::label_percent(accuracy = 1),
    expand = expansion(mult = c(0, 0.035))
  ) +
  coord_cartesian(ylim = c(0.6, 1)) +
  labs(
    title = "Who said “voter” described them?",
    subtitle = paste(
      "Dots show the share of Yes answers in each week.",
      "Shaded dates have no survey records.", sep = "\n"
    ),
    x = "Survey date in 2026",
    y = "Share answering Yes",
    caption = "The dashed line marks Election Day, which is excluded from the weekly rates."
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "#DCE2EA", linewidth = 0.4),
    axis.text = element_text(color = muted, size = 12),
    axis.title = element_text(color = ink, face = "bold", size = 12),
    axis.title.x = element_text(margin = margin(t = 11)),
    axis.title.y = element_text(margin = margin(r = 11)),
    plot.title.position = "plot",
    plot.title = element_text(color = ink, face = "bold", size = 23),
    plot.subtitle = element_text(color = muted, size = 13, margin = margin(b = 14),
                                 lineheight = 1.15),
    plot.caption.position = "plot",
    plot.caption = element_text(color = muted, size = 10.5, hjust = 0,
                                margin = margin(t = 13)),
    plot.margin = margin(20, 22, 16, 20)
  )

ggsave("visualization.png", chart, width = 7.5, height = 5.2, dpi = 192,
       bg = "white")
