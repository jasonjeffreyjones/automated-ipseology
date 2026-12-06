#!/usr/bin/env Rscript

library(tidyverse)

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
expected_columns <- c(
  "endorsed", "signifier", "observation_date", "hashed_respondent_id",
  "demographics_status", "age", "sex", "ethnicity", "birth_country",
  "residence_country", "nationality", "language", "student", "employment",
  "time_on_task", "approvals"
)

responses <- suppressWarnings(read_csv(
  data_path,
  col_types = cols(
    .default = col_character(),
    endorsed = col_integer(),
    observation_date = col_date(format = "%Y-%m-%d"),
    age = col_double()
  ),
  locale = locale(encoding = "UTF-8"),
  show_col_types = FALSE,
  progress = FALSE
))

response_key <- c("hashed_respondent_id", "observation_date", "signifier")
demographic_columns <- expected_columns[6:14]
stopifnot(
  identical(names(responses), expected_columns),
  nrow(problems(responses)) == 0L,
  nrow(responses) == 819070L,
  !anyNA(responses[response_key]),
  max(responses$observation_date) == as.Date("2026-12-05"),
  all(responses$endorsed %in% c(0L, 1L)),
  all(nzchar(responses$signifier)),
  all(str_detect(responses$hashed_respondent_id, "^[a-f0-9]{12}$")),
  all(responses$demographics_status %in%
    c("available", "consent_revoked", "data_expired")),
  all(is.na(responses[responses$demographics_status == "consent_revoked",
    demographic_columns])),
  anyDuplicated(responses[response_key]) == 0L
)

snapshot_start <- min(responses$observation_date)
snapshot_end <- max(responses$observation_date)
primary_start <- ceiling_date(snapshot_start, "month", change_on_boundary = FALSE)
primary_end <- floor_date(snapshot_end + 1, "month") - 1
trend_origin <- primary_start + floor(as.numeric(primary_end - primary_start) / 2)

answers <- responses |>
  filter(signifier == "app developer") |>
  transmute(
    endorsed,
    observation_date,
    hashed_respondent_id,
    month = floor_date(observation_date, "month"),
    years = as.numeric(observation_date - trend_origin) / 365.25
  ) |>
  arrange(observation_date, hashed_respondent_id)

primary_answers <- answers |>
  filter(between(observation_date, primary_start, primary_end))

first_answers <- primary_answers |>
  group_by(hashed_respondent_id) |>
  slice_min(observation_date, n = 1, with_ties = FALSE) |>
  ungroup()

summarize_answers <- function(data) {
  data |>
    summarize(
      observations = n(),
      respondent_days = n_distinct(hashed_respondent_id, observation_date),
      respondents = n_distinct(hashed_respondent_id),
      dates = n_distinct(observation_date),
      yes = sum(endorsed),
      rate = mean(endorsed),
      .groups = "drop"
    )
}

# The sandwich covariance lets a person's residuals be correlated across dates.
# The finite-sample adjustment and t reference use the number of respondents.
fit_clustered <- function(data, formula) {
  model <- lm(formula, data = data, na.action = na.fail)
  design <- model.matrix(model)
  scores <- rowsum(design * residuals(model), data$hashed_respondent_id)
  inverse_information <- solve(crossprod(design))
  observations <- nrow(design)
  clusters <- nrow(scores)
  parameters <- ncol(design)
  correction <- (clusters / (clusters - 1)) *
    ((observations - 1) / (observations - parameters))
  covariance <- correction *
    (inverse_information %*% crossprod(scores) %*% inverse_information)

  list(model = model, covariance = covariance, degrees_freedom = clusters - 1)
}

confidence_level <- 0.95

summarize_coefficient <- function(fit, coefficient) {
  estimate <- unname(coef(fit$model)[coefficient])
  standard_error <- sqrt(fit$covariance[coefficient, coefficient])
  critical <- qt((1 + confidence_level) / 2, fit$degrees_freedom)

  tibble(
    estimate = estimate,
    lower = estimate - critical * standard_error,
    upper = estimate + critical * standard_error,
    p_value = 2 * pt(-abs(estimate / standard_error), fit$degrees_freedom)
  )
}

monthly_all <- answers |>
  group_by(month) |>
  summarize_answers()

monthly_primary <- monthly_all |>
  filter(between(month, primary_start, primary_end))

primary_months <- nrow(monthly_primary)
stopifnot(
  primary_months %% 2L == 0L,
  identical(monthly_primary$month, seq(primary_start, primary_end, by = "month")),
  all(monthly_primary$observations >= 50L),
  all(monthly_primary$respondents >= 20L)
)
middle_month <- monthly_primary$month[primary_months / 2L + 1L]

primary_fit <- fit_clustered(primary_answers, endorsed ~ years)
primary_trend <- summarize_coefficient(primary_fit, "years")
all_dates_trend <- summarize_coefficient(fit_clustered(answers, endorsed ~ years), "years")
first_trend <- summarize_coefficient(fit_clustered(first_answers, endorsed ~ years), "years")

period_answers <- primary_answers |>
  mutate(later = as.integer(month >= middle_month))
period_totals <- period_answers |>
  group_by(later) |>
  summarize_answers()
period_difference <- summarize_coefficient(fit_clustered(period_answers, endorsed ~ later), "later")

all_totals <- summarize_answers(answers)
primary_totals <- summarize_answers(primary_answers)
first_totals <- summarize_answers(first_answers)
repeat_respondents <- primary_answers |>
  count(hashed_respondent_id) |>
  filter(n > 1L) |>
  nrow()

date_grid <- seq(min(primary_answers$observation_date),
  max(primary_answers$observation_date), by = "day")
plot_trend <- tibble(
  date = date_grid,
  years = as.numeric(date - trend_origin) / 365.25
)
prediction_design <- model.matrix(~ years, data = plot_trend)
prediction_se <- sqrt(rowSums((prediction_design %*% primary_fit$covariance) * prediction_design))
prediction_critical <- qt((1 + confidence_level) / 2, primary_fit$degrees_freedom)
plot_trend <- plot_trend |>
  mutate(
    rate = predict(primary_fit$model, newdata = plot_trend),
    lower = pmax(0, rate - prediction_critical * prediction_se),
    upper = pmin(1, rate + prediction_critical * prediction_se)
  )

endorsement_plot <- ggplot() +
  geom_ribbon(
    data = plot_trend,
    aes(x = date, ymin = lower, ymax = upper),
    fill = "#CDE5E3"
  ) +
  geom_line(data = plot_trend, aes(x = date, y = rate), linewidth = 1.0, color = "#17685F") +
  geom_point(
    data = monthly_primary,
    aes(x = month + 14, y = rate),
    shape = 21, fill = "#23314B", color = "white", size = 3.1, stroke = 0.6
  ) +
  scale_x_date(
    breaks = seq(primary_start, primary_end, by = "3 months") + 14,
    date_labels = "%b\n%Y",
    expand = expansion(mult = c(0.015, 0.025))
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    expand = expansion(mult = c(0, 0.08))
  ) +
  coord_cartesian(ylim = c(0, NA)) +
  labs(
    title = "Saying Yes to ‘app developer’",
    subtitle = "Dots show monthly Yes rates. The line shows the fitted trend.",
    x = "Survey month",
    y = "Share of answers that were Yes",
    caption = "The 95% confidence band accounts for repeat respondents.\nSource: Ipseity Daily."
  ) +
  theme_minimal(base_size = 15) +
  theme(
    text = element_text(color = "#182638"),
    plot.title = element_text(face = "bold", size = 23),
    plot.subtitle = element_text(margin = margin(t = 6, b = 16), size = 14),
    axis.text = element_text(color = "#364657"),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 12)),
    axis.text.x = element_text(margin = margin(t = 6)),
    panel.grid.major = element_line(color = "#DBE3E9", linewidth = 0.35),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line.x = element_line(color = "#A9B5BF", linewidth = 0.4),
    plot.caption = element_text(size = 11, hjust = 0, lineheight = 1.16,
      margin = margin(t = 13)),
    plot.margin = margin(20, 25, 16, 20)
  )

output_counts <- function(label, totals) {
  sprintf(
    "%s: %d response observations, %d respondent-days, %d unique respondents, %d dates, %d Yes, %.1f%% Yes",
    label, totals$observations, totals$respondent_days, totals$respondents,
    totals$dates, totals$yes, 100 * totals$rate
  )
}

output_estimate <- function(label, statistics, unit) {
  sprintf(
    "%s: %+.2f %s (%.0f%% CI %+.2f to %+.2f)",
    label, 100 * statistics$estimate, unit, 100 * confidence_level,
    100 * statistics$lower, 100 * statistics$upper
  )
}

results <- c(
  sprintf("Canonical snapshot: %d response observations from %s through %s",
    nrow(responses), snapshot_start, snapshot_end),
  "Signifier: app developer",
  output_counts("All app developer answers", all_totals),
  sprintf("Primary window: %s through %s, %d complete calendar months",
    primary_start, primary_end, primary_months),
  output_counts("Primary window", primary_totals),
  sprintf("Primary window respondents with more than one answer: %d", repeat_respondents),
  sprintf("Monthly chart cells: minimum %d response observations and %d unique respondents",
    min(monthly_primary$observations), min(monthly_primary$respondents)),
  output_estimate("Primary linear trend", primary_trend, "percentage points per year"),
  sprintf("Primary trend two-sided p-value: %.4f", primary_trend$p_value),
  output_estimate("Trend including both partial months", all_dates_trend, "percentage points per year"),
  output_counts("First app developer answer per respondent in the primary window", first_totals),
  output_estimate("First-answer trend", first_trend, "percentage points per year"),
  output_counts(sprintf("Earlier %d months (%s through %s)",
    primary_months / 2L, primary_start, middle_month - 1), period_totals[1, ]),
  output_counts(sprintf("Later %d months (%s through %s)",
    primary_months / 2L, middle_month, primary_end), period_totals[2, ]),
  output_estimate("Later minus earlier Yes rate", period_difference, "percentage points"),
  "",
  "Calendar month | observations | respondent-days | respondents | dates | Yes | % Yes | primary window",
  sprintf("%s | %d | %d | %d | %d | %s | %s | %s",
    format(monthly_all$month, "%Y-%m"), monthly_all$observations,
    monthly_all$respondent_days, monthly_all$respondents, monthly_all$dates,
    if_else(monthly_all$observations >= 50L & monthly_all$respondents >= 20L,
      as.character(monthly_all$yes), "omitted"),
    if_else(monthly_all$observations >= 50L & monthly_all$respondents >= 20L,
      sprintf("%.1f", 100 * monthly_all$rate), "omitted"),
    if_else(monthly_all$month %in% monthly_primary$month, "yes", "no"))
)

ggsave("visualization.png", endorsement_plot, width = 8.6, height = 5.3,
  units = "in", dpi = 180, bg = "white", device = "png")
writeLines(results, "results.txt", useBytes = TRUE)
