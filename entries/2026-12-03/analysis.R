#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(splines)
})

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
weekdays <- c("Monday", "Tuesday", "Wednesday", "Thursday", "Friday", "Saturday", "Sunday")
min_weeks <- 26L
min_weekday_answers <- 100L
min_weekday_people <- 50L
spline_df <- 16L
alpha <- 0.05
figure_items <- 4L

expected_columns <- c(
  "endorsed", "signifier", "observation_date", "hashed_respondent_id",
  "demographics_status", "age", "sex", "ethnicity", "birth_country",
  "residence_country", "nationality", "language", "student", "employment",
  "time_on_task", "approvals"
)

snapshot <- suppressWarnings(read_csv(
  data_path,
  col_types = cols(
    .default = col_character(), endorsed = col_integer(),
    observation_date = col_date(format = "%Y-%m-%d"), age = col_double()
  ),
  locale = locale(encoding = "UTF-8", tz = "UTC"),
  progress = FALSE,
  num_threads = 1L
))

stopifnot(
  identical(names(snapshot), expected_columns), nrow(problems(snapshot)) == 0L,
  nrow(snapshot) == 814116L, all(snapshot$endorsed %in% 0:1),
  !anyNA(snapshot$observation_date), max(snapshot$observation_date) == as.Date("2026-12-02"),
  !anyNA(snapshot$signifier), all(nzchar(str_trim(snapshot$signifier))),
  !anyNA(snapshot$hashed_respondent_id),
  all(str_detect(snapshot$hashed_respondent_id, "^[0-9a-f]{12}$")),
  all(snapshot$demographics_status %in% c("available", "consent_revoked", "data_expired")),
  all(is.na(as.matrix(snapshot[snapshot$demographics_status == "consent_revoked", 6:14]))),
  anyDuplicated(snapshot[c("hashed_respondent_id", "observation_date", "signifier")]) == 0L
)

answers <- snapshot |>
  transmute(
    respondent = match(hashed_respondent_id, unique(hashed_respondent_id)),
    date = observation_date,
    signifier,
    endorsed,
    weekday = wday(date, week_start = 1L),
    week = date - (weekday - 1L)
  )
demographics_status <- count(snapshot, demographics_status)
rm(snapshot)

sample_counts <- function(data) {
  tibble(
    answers = nrow(data),
    respondent_days = n_distinct(data$respondent, data$date),
    respondents = n_distinct(data$respondent),
    repeat_respondents = data |>
      distinct(respondent, date) |>
      count(respondent) |>
      summarize(total = sum(n > 1L)) |>
      pull(total),
    dates = n_distinct(data$date),
    weeks = n_distinct(data$week),
    items = n_distinct(data$signifier),
    first = min(data$date),
    last = max(data$date)
  )
}

# Coverage is determined without reference to Yes/No answers.
complete_item_weeks <- answers |>
  distinct(signifier, week, weekday) |>
  count(signifier, week, name = "days") |>
  filter(days == length(weekdays)) |>
  select(signifier, week)

weeks_per_item <- count(complete_item_weeks, signifier, name = "weeks")
comparable <- semi_join(answers, complete_item_weeks, by = c("signifier", "week"))
weekday_counts <- comparable |>
  group_by(signifier, weekday) |>
  summarize(answers = n(), respondents = n_distinct(respondent), .groups = "drop")

eligible <- weekday_counts |>
  group_by(signifier) |>
  summarize(
    min_answers = min(answers), min_respondents = min(respondents), .groups = "drop"
  ) |>
  inner_join(weeks_per_item, by = "signifier") |>
  filter(
    weeks >= min_weeks, min_answers >= min_weekday_answers,
    min_respondents >= min_weekday_people
  )

# Public output uses only vetted item labels and aggregate summaries.
stopifnot(
  nrow(eligible) >= figure_items,
  !any(str_detect(eligible$signifier, "[[:cntrl:]@]|\\b[0-9A-Fa-f]{12}\\b"))
)
analysis_data <- semi_join(comparable, eligible, by = "signifier")
item_data <- analysis_data |> group_by(signifier) |> group_split()

cluster_meat <- function(scores, cluster, residual_df) {
  sums <- rowsum(scores, cluster, reorder = FALSE)
  groups <- nrow(sums)
  correction <- (groups / (groups - 1)) * ((nrow(scores) - 1) / residual_df)
  correction * crossprod(sums)
}

fit_weekdays <- function(data, smooth_calendar = FALSE) {
  # The first column is the outcome. The other columns compare each day with Monday.
  day_indicators <- outer(data$weekday, seq_along(weekdays)[-1], `==`) * 1
  values <- cbind(data$endorsed, day_indicators)
  weeks <- unique(data$week)

  if (smooth_calendar) {
    calendar <- qr(ns(as.numeric(data$date), df = spline_df, intercept = TRUE))
    adjusted <- qr.resid(calendar, values)
    calendar_parameters <- calendar$rank
  } else {
    week_index <- match(data$week, weeks)
    week_means <- rowsum(values, week_index, reorder = FALSE) / tabulate(week_index)
    adjusted <- values - week_means[week_index, , drop = FALSE]
    calendar_parameters <- length(weeks)
  }

  x <- adjusted[, -1, drop = FALSE]
  y <- adjusted[, 1]
  bread <- chol2inv(chol(crossprod(x)))
  estimates <- drop(bread %*% crossprod(x, y))
  scores <- x * drop(y - x %*% estimates)

  # Two-way clustering counts the respondent-by-week overlap only once.
  residual_df <- nrow(data) - calendar_parameters - ncol(x)
  respondent_week <- paste(data$respondent, as.integer(data$week), sep = "/")
  meat <- cluster_meat(scores, data$respondent, residual_df) +
    cluster_meat(scores, data$week, residual_df) -
    cluster_meat(scores, respondent_week, residual_df)
  covariance <- bread %*% meat %*% bread
  inference_df <- min(n_distinct(data$respondent), length(weeks)) - 1L
  stopifnot(all(eigen(covariance, symmetric = TRUE, only.values = TRUE)$values > 0))
  wald_f <- drop(crossprod(estimates, solve(covariance, estimates))) / ncol(x)

  list(
    estimates = estimates,
    standard_errors = sqrt(diag(covariance)),
    wald_f = wald_f,
    inference_df = inference_df,
    omnibus_p = pf(wald_f, ncol(x), inference_df, lower.tail = FALSE)
  )
}

primary <- map(item_data, fit_weekdays)
sensitivity <- map(item_data, fit_weekdays, smooth_calendar = TRUE)

tests <- map(item_data, function(data) {
  tibble(
    signifier = first(data$signifier),
    weeks = n_distinct(data$week), answers = nrow(data),
    respondents = n_distinct(data$respondent), yes = sum(data$endorsed)
  )
}) |>
  list_rbind() |>
  mutate(
    wald_f = map_dbl(primary, "wald_f"), inference_df = map_int(primary, "inference_df"),
    p = map_dbl(primary, "omnibus_p"), holm_p = p.adjust(p, method = "holm"),
    spline_f = map_dbl(sensitivity, "wald_f"),
    spline_p = map_dbl(sensitivity, "omnibus_p"),
    spline_holm_p = p.adjust(spline_p, method = "holm")
  ) |>
  arrange(p, signifier)

contrast_family <- nrow(tests) * (length(weekdays) - 1L)
contrasts <- map2(item_data, primary, function(data, fit) {
  counts <- filter(weekday_counts, signifier == first(data$signifier)) |> arrange(weekday)
  critical <- qt(1 - alpha / (2 * contrast_family), fit$inference_df)
  margin <- 100 * critical * fit$standard_errors
  effect_pp <- 100 * fit$estimates
  tibble(
    signifier = counts$signifier,
    weekday = weekdays[counts$weekday],
    answers = counts$answers,
    respondents = counts$respondents,
    estimate = c(NA_real_, effect_pp),
    lower = c(NA_real_, effect_pp - margin),
    upper = c(NA_real_, effect_pp + margin)
  )
}) |> list_rbind()

figure_labels <- head(tests$signifier, figure_items)
plot_data <- contrasts |>
  filter(signifier %in% figure_labels, weekday != weekdays[1]) |>
  mutate(
    signifier = factor(signifier, levels = figure_labels),
    weekday = factor(weekday, levels = rev(weekdays[-1]), labels = rev(substr(weekdays[-1], 1, 3)))
  )

plot <- ggplot(plot_data, aes(x = estimate, y = weekday)) +
  geom_vline(xintercept = 0, colour = "#626870", linetype = "dashed", linewidth = 0.55) +
  geom_segment(aes(x = lower, xend = upper, yend = weekday), colour = "#16656C", linewidth = 0.85) +
  geom_point(colour = "#094650", size = 3) +
  facet_wrap(vars(signifier), ncol = 1) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 5), expand = expansion(mult = 0.075)) +
  labs(
    title = "Does endorsement vary by weekday?",
    subtitle = "Four signifiers with the smallest overall p-values\n95% simultaneous intervals across all Monday comparisons",
    x = "Difference from Monday (percentage points)", y = NULL
  ) +
  theme_minimal(base_size = 14, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 21, colour = "#172A36"),
    plot.subtitle = element_text(size = 12.5, colour = "#334653", margin = margin(b = 12)),
    plot.title.position = "plot",
    panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(colour = "#E0E7E9", linewidth = 0.4),
    panel.spacing.y = grid::unit(8, "pt"),
    strip.background = element_rect(fill = "#EBF1F2", colour = NA),
    strip.text = element_text(face = "bold", colour = "#172A36", hjust = 0, margin = margin(4, 7, 4, 7)),
    axis.text = element_text(colour = "#253745"),
    axis.title.x = element_text(margin = margin(t = 9)),
    plot.margin = margin(13, 15, 11, 12)
  )

ggsave("visualization.png", plot, device = ragg::agg_png, width = 6.4, height = 8.2, dpi = 192, bg = "white")

count_lines <- function(data, label) {
  totals <- sample_counts(data)
  c(
    sprintf("%s response observations = %d", label, totals$answers),
    sprintf("%s respondent-days = %d", label, totals$respondent_days),
    sprintf("%s unique respondents = %d", label, totals$respondents),
    sprintf("%s respondents on multiple dates = %d", label, totals$repeat_respondents),
    sprintf("%s observation dates = %d", label, totals$dates),
    sprintf("%s calendar weeks = %d", label, totals$weeks),
    sprintf("%s signifiers = %d", label, totals$items),
    sprintf("%s date range = %s through %s", label, totals$first, totals$last)
  )
}

test_lines <- with(tests, sprintf(
  "%s\t%d\t%d\t%d\t%d\t%.4f\t%d\t%.8g\t%.8g\t%.4f\t%.8g\t%.8g",
  signifier, weeks, answers, respondents, yes, wald_f, inference_df, p, holm_p,
  spline_f, spline_p, spline_holm_p
))
contrast_lines <- with(contrasts, sprintf(
  "%s\t%s\t%d\t%d\t%.2f\t%.2f\t%.2f",
  signifier, weekday, answers, respondents, estimate, lower, upper
))

writeLines(c(
  "Ipseity Daily weekday endorsement analysis",
  "Source = canonical Ipseity Daily snapshot (CC BY 4.0)",
  count_lines(answers, "Snapshot"),
  sprintf("Snapshot answers with demographics_status of %s = %d",
          demographics_status$demographics_status, demographics_status$n),
  "",
  "Analysis coverage",
  "Unit = one completed answer to one item on one respondent-day",
  "Comparison weeks = Monday through Sunday with answers to the same signifier on all 7 days",
  sprintf("Minimum complete weeks per signifier = %d", min_weeks),
  sprintf("Minimum answers per weekday per signifier = %d", min_weekday_answers),
  sprintf("Minimum unique respondents per weekday per signifier = %d", min_weekday_people),
  sprintf("Observed complete weeks per included signifier = %d to %d", min(tests$weeks), max(tests$weeks)),
  sprintf("Observed answers per included signifier and weekday = %d to %d", min(contrasts$answers), max(contrasts$answers)),
  sprintf("Observed unique respondents per included signifier and weekday = %d to %d", min(contrasts$respondents), max(contrasts$respondents)),
  count_lines(analysis_data, "Analyzed"),
  "",
  "Inference summary",
  "Primary = separate linear probability models with calendar-week fixed effects and weekday effects",
  sprintf("Sensitivity = same answers with a natural cubic spline for date (%d degrees of freedom)", spline_df),
  "Uncertainty = two-way clustered by respondent and calendar week with finite-sample corrections",
  "Tests = Wald F tests of equal weekday rates with 6 numerator degrees of freedom, Holm adjustment across signifiers",
  sprintf("Tested signifiers in each model = %d", nrow(tests)),
  sprintf("Significance cutoff = %.2f", alpha),
  sprintf("Primary unadjusted p-values below cutoff = %d", sum(tests$p < alpha)),
  sprintf("Primary Holm-adjusted p-values below cutoff = %d", sum(tests$holm_p < alpha)),
  sprintf("Smallest primary Holm-adjusted p-value = %.3f", min(tests$holm_p)),
  sprintf("Sensitivity unadjusted p-values below cutoff = %d", sum(tests$spline_p < alpha)),
  sprintf("Sensitivity Holm-adjusted p-values below cutoff = %d", sum(tests$spline_holm_p < alpha)),
  sprintf("Smallest sensitivity Holm-adjusted p-value = %.3f", min(tests$spline_holm_p)),
  sprintf("Signifiers below cutoff in both Holm-adjusted analyses = %d",
          sum(tests$holm_p < alpha & tests$spline_holm_p < alpha)),
  sprintf("Primary Tuesday-through-Sunday contrasts against Monday = %d", contrast_family),
  sprintf("Bonferroni simultaneous confidence level = %.0f%%", 100 * (1 - alpha)),
  sprintf("Simultaneous intervals excluding zero = %d",
          sum(contrasts$lower > 0 | contrasts$upper < 0, na.rm = TRUE)),
  sprintf("Plotted signifiers = %d", figure_items),
  sprintf("Figure order (ascending primary unadjusted p-value) = %s", paste(figure_labels, collapse = ", ")),
  "",
  "Tests by signifier",
  "signifier\tcomplete_weeks\tanswers\tunique_respondents\tyes_answers\tprimary_F\tdenominator_df\tprimary_p\tprimary_Holm_p\tspline_F\tspline_p\tspline_Holm_p",
  test_lines,
  "",
  "Weekday coverage and primary-model contrasts with Monday in percentage points",
  "signifier\tweekday\tanswers\tunique_respondents\testimate_pp\tsimultaneous_lower_pp\tsimultaneous_upper_pp",
  contrast_lines
), "results.txt", useBytes = TRUE)
