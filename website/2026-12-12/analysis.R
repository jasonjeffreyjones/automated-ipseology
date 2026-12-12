#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(Matrix)
})

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
responses <- read_csv(
  data_path,
  col_select = c(endorsed, signifier, observation_date, hashed_respondent_id),
  col_types = cols(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(format = "%Y-%m-%d"),
    hashed_respondent_id = col_character()
  ),
  na = "",
  trim_ws = FALSE
)
stopifnot(
  nrow(problems(responses)) == 0L,
  !anyNA(responses),
  all(responses$endorsed %in% c(0L, 1L)),
  all(nzchar(responses$signifier)),
  anyDuplicated(select(responses, hashed_respondent_id, observation_date, signifier)) == 0L
)

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
selection_seed <- 20261212L
set.seed(selection_seed)
signifiers <- sort(unique(responses$signifier), method = "radix")
signifier <- signifiers[sample.int(length(signifiers), size = 1L)]

answers <- responses |>
  filter(.data$signifier == .env$signifier) |>
  select(observation_date, hashed_respondent_id, endorsed)
calendar <- seq(min(responses$observation_date), max(responses$observation_date), by = "day")
respondents <- sort(unique(answers$hashed_respondent_id), method = "radix")
respondent_count <- length(respondents)
calendar_days <- length(calendar)
observed_days <- n_distinct(responses$observation_date)
answer_day <- match(answers$observation_date, calendar)
answer_respondent <- match(answers$hashed_respondent_id, respondents)
daily_n <- tabulate(answer_day, nbins = calendar_days)
daily_yes <- tabulate(answer_day[answers$endorsed == 1L], nbins = calendar_days)
answered_days <- daily_n > 0L

interval_level <- 0.95
tail_probability <- (1 - interval_level) / 2
min_answers <- 50L
min_respondents <- 20L
min_answer_dates <- 14L

# Use only response availability to select a window. The cosine taper gives
# nearby dates more weight and makes the weight approach zero at the edges.
# The effective answer count accounts for unequal weights. The distinct
# person threshold separately checks that a window is based on enough people.
window_design <- function(width) {
  half_width <- (width - 1L) %/% 2L
  centers <- seq.int(1L + half_width, calendar_days - half_width)
  offsets <- outer(centers, seq_len(calendar_days), FUN = "-")
  inside <- abs(offsets) <= half_width
  time_weights <- inside * (1 + cos(pi * offsets / (half_width + 1L))) / 2
  actual_n <- drop(inside %*% daily_n)
  total_weight <- drop(time_weights %*% daily_n)
  effective_n <- total_weight^2 / drop(time_weights^2 %*% daily_n)
  answer_dates <- drop(inside %*% answered_days)
  people <- map_int(
    centers,
    \(center) n_distinct(answer_respondent[abs(answer_day - center) <= half_width])
  )
  eligible <- actual_n >= min_answers & !is.na(effective_n) &
    effective_n >= min_answers & people >= min_respondents &
    answer_dates >= min_answer_dates
  list(
    width = width,
    time_weights = time_weights,
    total_weight = total_weight,
    summary = tibble(
      center = centers,
      date = calendar[centers],
      start_date = calendar[centers - half_width],
      end_date = calendar[centers + half_width],
      answers = actual_n,
      effective_answers = effective_n,
      respondents = people,
      answer_dates = answer_dates,
      eligible = eligible
    )
  )
}
candidate_widths <- c(29L, 57L, 91L, 121L)
candidates <- map(candidate_widths, window_design)
full_coverage <- map_lgl(candidates, \(candidate) all(candidate$summary$eligible))
# Keep the shortest span that supports every full center date. If no span
# does, use the widest candidate and keep gaps at unsupported centers.
design <- if (any(full_coverage)) {
  candidates[[which(full_coverage)[1]]]
} else {
  candidates[[length(candidates)]]
}

# Draw whole people with replacement. A person's bootstrap weight stays
# the same on all their answer dates and in both ends of the comparison.
bootstrap_seed <- 20261213L
bootstrap_replicates <- 2000L
set.seed(bootstrap_seed)
person_weights <- rmultinom(
  bootstrap_replicates,
  size = respondent_count,
  prob = rep(1, respondent_count)
)
answers_by_person <- sparseMatrix(
  i = answer_day,
  j = answer_respondent,
  x = rep(1, nrow(answers)),
  dims = c(calendar_days, respondent_count)
)
yes_by_person <- sparseMatrix(
  i = answer_day,
  j = answer_respondent,
  x = as.numeric(answers$endorsed),
  dims = c(calendar_days, respondent_count)
)
bootstrap_n <- as.matrix(answers_by_person %*% person_weights)
bootstrap_yes <- as.matrix(yes_by_person %*% person_weights)
bootstrap_interval <- function(estimates) {
  quantile(
    estimates,
    probs = c(tail_probability, 1 - tail_probability),
    na.rm = TRUE,
    names = FALSE
  )
}
overall_estimate <- mean(answers$endorsed)
overall_interval <- bootstrap_interval(colSums(bootstrap_yes) / colSums(bootstrap_n))

curve <- design$summary |>
  mutate(
    proportion = drop(design$time_weights %*% daily_yes) / design$total_weight,
    segment = cumsum(!eligible)
  )
weighted_replicates <- (design$time_weights %*% bootstrap_yes) /
  (design$time_weights %*% bootstrap_n)
curve_intervals <- t(apply(weighted_replicates, 1L, bootstrap_interval))
curve <- curve |>
  mutate(lower = curve_intervals[, 1], upper = curve_intervals[, 2])
eligible_curve <- filter(curve, eligible)

format_percent <- function(x) {
  paste0(formatC(100 * x, format = "f", digits = 1, decimal.mark = "."), "%")
}
format_points <- function(x) {
  formatC(100 * x, format = "f", digits = 1, decimal.mark = ".")
}
format_period <- function(window) {
  c(
    center_date = as.character(window$date),
    start_date = as.character(window$start_date),
    end_date = as.character(window$end_date),
    answer_dates = window$answer_dates,
    answers = window$answers,
    respondents = window$respondents,
    prevalence = format_percent(window$proportion),
    interval_lower = format_percent(window$lower),
    interval_upper = format_percent(window$upper)
  )
}

# Compare the first and last supported centers if their windows are disjoint.
comparison <- c(first_last_comparison_available = "no")
first_index <- which(curve$eligible)[1]
last_index <- tail(which(curve$eligible), 1)
if (nrow(eligible_curve) > 1L && curve$end_date[first_index] < curve$start_date[last_index]) {
  first <- format_period(curve[first_index, ])
  last <- format_period(curve[last_index, ])
  difference <- curve$proportion[last_index] - curve$proportion[first_index]
  difference_interval <- bootstrap_interval(
    weighted_replicates[last_index, ] - weighted_replicates[first_index, ]
  )
  comparison <- c(
    first_last_comparison_available = "yes",
    setNames(first, paste0("first_", names(first))),
    setNames(last, paste0("last_", names(last))),
    last_minus_first_pp = format_points(difference),
    difference_interval_lower_pp = format_points(difference_interval[1]),
    difference_interval_upper_pp = format_points(difference_interval[2])
  )
}

candidate_coverage <- map(candidates, \(candidate) {
  c(
    full_centers = nrow(candidate$summary),
    supported_centers = sum(candidate$summary$eligible)
  )
})
names(candidate_coverage) <- paste0("candidate_", candidate_widths, "_days")
results <- c(
  selection_seed = selection_seed,
  snapshot_responses = nrow(responses),
  snapshot_signifiers = length(signifiers),
  snapshot_start = as.character(calendar[1]),
  snapshot_end = as.character(calendar[calendar_days]),
  snapshot_calendar_days = calendar_days,
  snapshot_observed_days = observed_days,
  signifier = signifier,
  signifier_answer_dates = sum(answered_days),
  calendar_days_without_item_answers = sum(!answered_days),
  observed_survey_days_without_item_answers = observed_days - sum(answered_days),
  response_observations = nrow(answers),
  respondent_days = n_distinct(select(answers, hashed_respondent_id, observation_date)),
  unique_respondents = respondent_count,
  respondents_answering_on_multiple_dates = sum(tabulate(answer_respondent) > 1L),
  yes_answers = sum(answers$endorsed),
  pooled_prevalence = format_percent(overall_estimate),
  pooled_interval_lower = format_percent(overall_interval[1]),
  pooled_interval_upper = format_percent(overall_interval[2]),
  daily_answers_min = min(daily_n[answered_days]),
  daily_answers_median = median(daily_n[answered_days]),
  daily_answers_max = max(daily_n[answered_days]),
  single_answer_dates = sum(daily_n == 1L),
  dates_meeting_daily_minimum = sum(daily_n >= max(min_answers, min_respondents)),
  interval_level = format_percent(interval_level),
  bootstrap_replicates = bootstrap_replicates,
  minimum_effective_answers_per_window = min_answers,
  minimum_distinct_respondents_per_window = min_respondents,
  minimum_answer_dates_per_window = min_answer_dates,
  unlist(candidate_coverage),
  selected_window_calendar_days = design$width,
  selected_window_days_each_side = (design$width - 1L) %/% 2L,
  plotted_center_dates = nrow(eligible_curve),
  comparison
)
writeLines(paste(names(results), results, sep = " = "), "results.txt", useBytes = TRUE)

figure <- ggplot(eligible_curve, aes(date, proportion, group = segment)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#BFDAD6") +
  geom_hline(
    yintercept = overall_estimate, color = "#626670",
    linetype = "dashed", linewidth = 0.60
  ) +
  geom_line(color = "#165754", linewidth = 1.10) +
  scale_x_date(
    limits = range(calendar),
    date_breaks = "3 months",
    date_labels = "%b\n%Y",
    expand = expansion(mult = 0.02)
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25),
    expand = expansion(add = 0.03)
  ) +
  labs(
    title = str_wrap(paste0("How often did “", signifier, "” fit?"), width = 41),
    subtitle = paste0("Daily estimates pool nearby answers over ", design$width, " days"),
    x = "Center date of each window",
    y = "Estimated share answering Yes",
    caption = paste(
      "Shading shows pointwise 95% intervals.",
      "The dashed line shows the overall Yes share.",
      "The curve spans the centers of full windows.",
      "Ipseity Daily · Completed answers to this item",
      sep = "\n"
    )
  ) +
  theme_minimal(base_size = 16, base_family = "sans") +
  theme(
    plot.background = element_rect(fill = "#FCFBF8", color = NA),
    plot.title = element_text(face = "bold", size = 24, color = "#222631"),
    plot.subtitle = element_text(
      size = 15, color = "#394050", margin = margin(t = 7, b = 15)
    ),
    plot.caption = element_text(
      color = "#394050", size = 12, hjust = 0, lineheight = 1.18, margin = margin(t = 14)
    ),
    axis.title.x = element_text(size = 13, margin = margin(t = 10)),
    axis.title.y = element_text(size = 13, margin = margin(r = 9)),
    axis.text = element_text(color = "#394050", size = 12),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "#DCDDDF", linewidth = 0.35),
    plot.margin = margin(19, 24, 18, 19)
  )

ggsave("visualization.png", figure, width = 8.1, height = 5.5, dpi = 180)
