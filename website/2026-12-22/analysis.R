#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(Matrix)
  library(patchwork)
})
invisible(Sys.setlocale("LC_TIME", "C"))

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
min_day_coverage <- 0.90
min_answers <- 200L
min_people <- 100L
min_asking_days <- 15L
window_size <- 3L
resamples <- 3000L
confidence <- 0.95

schema <- c(
  "endorsed", "signifier", "observation_date", "hashed_respondent_id",
  "demographics_status", "age", "sex", "ethnicity", "birth_country",
  "residence_country", "nationality", "language", "student", "employment",
  "time_on_task", "approvals"
)
responses <- suppressWarnings(read_csv(
  data_path,
  col_types = cols(
    .default = col_skip(),
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(format = "%Y-%m-%d"),
    hashed_respondent_id = col_character(),
    demographics_status = col_character()
  ),
  trim_ws = FALSE,
  show_col_types = FALSE
))
header <- read_csv(data_path, n_max = 0L, show_col_types = FALSE)
stopifnot(
  identical(names(header), schema),
  nrow(problems(responses)) == 0L,
  nrow(responses) == 845529L,
  all(responses$endorsed %in% c(0L, 1L)),
  all(!is.na(responses$signifier) & nzchar(str_trim(responses$signifier))),
  all(!is.na(responses$observation_date)),
  max(responses$observation_date) == as.Date("2026-12-21"),
  all(str_detect(responses$hashed_respondent_id, "^[0-9a-fA-F]{12}$") %in% TRUE),
  all(responses$demographics_status %in% c("available", "consent_revoked", "data_expired")),
  !any(duplicated(responses[c("hashed_respondent_id", "observation_date", "signifier")]))
)

first_date <- min(responses$observation_date)
last_date <- max(responses$observation_date)
responses <- mutate(responses, month = floor_date(observation_date, "month"))
coverage <- responses |>
  distinct(month, observation_date) |>
  count(month, name = "observed_days") |>
  complete(month = seq(floor_date(first_date, "month"), floor_date(last_date, "month"),
                       by = "month"), fill = list(observed_days = 0L)) |>
  arrange(month) |>
  mutate(
    calendar_days = days_in_month(month),
    month_end = month + days(calendar_days - 1L),
    elapsed = month >= first_date & month_end <= last_date,
    eligible = elapsed & observed_days / calendar_days >= min_day_coverage
  )
analysis_months <- coverage$month[coverage$eligible]
month_count <- length(analysis_months)

# Choose the same signifiers for every month using answer coverage alone.
cell_coverage <- responses |>
  filter(month %in% analysis_months) |>
  group_by(month, signifier) |>
  summarise(
    answers = n(),
    people = n_distinct(hashed_respondent_id),
    asking_days = n_distinct(observation_date),
    .groups = "drop"
  )
signifiers <- cell_coverage |>
  filter(answers >= min_answers, people >= min_people, asking_days >= min_asking_days) |>
  count(signifier, name = "qualifying_months") |>
  filter(qualifying_months == month_count) |>
  pull(signifier) |>
  sort(method = "radix")
signifier_count <- length(signifiers)
stopifnot(
  signifier_count >= 3L,
  !any(str_detect(signifiers, "[[:cntrl:]@<>]|\\b[[:xdigit:]]{12}\\b"))
)
panel <- responses |>
  filter(month %in% analysis_months, signifier %in% signifiers)
panel_coverage <- cell_coverage |>
  filter(signifier %in% signifiers)

# Give each respondent equal weight within a signifier and month, even when
# they answered the item on several days. Preserve their history across cells.
cells <- expand_grid(month = analysis_months, signifier = signifiers) |>
  mutate(cell = row_number())
person_cells <- panel |>
  group_by(hashed_respondent_id, month, signifier) |>
  summarise(person_yes = mean(endorsed), .groups = "drop") |>
  left_join(cells, by = c("month", "signifier"))
people <- sort(unique(person_cells$hashed_respondent_id), method = "radix")
person_index <- match(person_cells$hashed_respondent_id, people)
dimensions <- c(length(people), nrow(cells))
person_yes <- sparseMatrix(
  i = person_index, j = person_cells$cell, x = person_cells$person_yes, dims = dimensions
)
person_answered <- sparseMatrix(
  i = person_index, j = person_cells$cell, x = 1, dims = dimensions
)
as_month_matrix <- function(rates) {
  matrix(rates, nrow = signifier_count, dimnames = list(signifiers, format(analysis_months)))
}
rates <- as_month_matrix(colSums(person_yes) / colSums(person_answered))
ranks <- apply(-rates, 2L, rank, ties.method = "average")

adjacent_end <- which(
  analysis_months[-1L] == head(analysis_months, -1L) %m+% months(1)
) + 1L
adjacent_start <- adjacent_end - 1L
rank_agreement <- function(month_ranks) {
  correlations <- cor(month_ranks)
  correlations[cbind(adjacent_start, adjacent_end)]
}
agreement <- tibble(
  previous = analysis_months[adjacent_start],
  current = analysis_months[adjacent_end],
  rho = rank_agreement(ranks)
)
median_agreement <- median(agreement$rho)
absolute_rank_moves <- abs(ranks[, adjacent_end] - ranks[, adjacent_start])

# Compare the latest eligible season with the same calendar months a year
# earlier. Average months equally so month size cannot reweight the season.
late_months <- tail(analysis_months, window_size)
early_months <- late_months %m-% years(1)
late_index <- match(late_months, analysis_months)
early_index <- match(early_months, analysis_months)
stopifnot(length(adjacent_end) > 0L, !anyNA(early_index))
early_rates <- rowMeans(rates[, early_index, drop = FALSE])
late_rates <- rowMeans(rates[, late_index, drop = FALSE])
rate_change <- late_rates - early_rates
paired_changes <- rates[, late_index, drop = FALSE] - rates[, early_index, drop = FALSE]
early_ranks <- rank(-early_rates, ties.method = "average")
late_ranks <- rank(-late_rates, ties.method = "average")
paired_rank_moves <- ranks[, early_index, drop = FALSE] - ranks[, late_index, drop = FALSE]

# Read each bootstrap column as a count of draws for each person. Both
# matrices use that person's same count across all signifiers and months.
set.seed(90817L)
bootstrap_change <- matrix(NA_real_, signifier_count, resamples)
bootstrap_rank_move <- matrix(NA_real_, signifier_count, resamples)
bootstrap_agreement <- numeric(resamples)
draw_probabilities <- rep(1 / length(people), length(people))
batch_size <- 100L
for (first in seq.int(1L, resamples, by = batch_size)) {
  draws <- first:min(first + batch_size - 1L, resamples)
  weights <- rmultinom(length(draws), size = length(people), prob = draw_probabilities)
  resampled_rates <- as.matrix(
    crossprod(person_yes, weights) / crossprod(person_answered, weights)
  )
  stopifnot(all(is.finite(resampled_rates)))

  for (draw in seq_along(draws)) {
    monthly <- as_month_matrix(resampled_rates[, draw])
    resampled_early <- rowMeans(monthly[, early_index, drop = FALSE])
    resampled_late <- rowMeans(monthly[, late_index, drop = FALSE])
    bootstrap_change[, draws[draw]] <- resampled_late - resampled_early
    bootstrap_rank_move[, draws[draw]] <- rank(-resampled_early, ties.method = "average") -
      rank(-resampled_late, ties.method = "average")
    bootstrap_agreement[draws[draw]] <- median(rank_agreement(
      apply(-monthly, 2L, rank, ties.method = "average")
    ))
  }
}

# Use the maximum standardized error across the whole panel in each draw
# for one simultaneous interval family. The rank ranges describe resamples.
bootstrap_se <- apply(bootstrap_change, 1L, sd)
stopifnot(all(bootstrap_se > 0))
standardized_error <- abs((bootstrap_change - rate_change) / bootstrap_se)
critical_value <- quantile(apply(standardized_error, 2L, max), confidence, names = FALSE)
lower <- rate_change - critical_value * bootstrap_se
upper <- rate_change + critical_value * bootstrap_se
central_probs <- c((1 - confidence) / 2, (1 + confidence) / 2)
agreement_range <- quantile(bootstrap_agreement, central_probs, names = FALSE)
rank_move_range <- apply(bootstrap_rank_move, 1L, quantile, probs = central_probs,
                         names = FALSE)

changes <- tibble(
  signifier = signifiers,
  early = 100 * early_rates,
  late = 100 * late_rates,
  change = 100 * rate_change,
  lower = 100 * lower,
  upper = 100 * upper,
  early_rank = early_ranks,
  late_rank = late_ranks,
  rank_move = early_rank - late_rank,
  rank_move_low = rank_move_range[1L, ],
  rank_move_high = rank_move_range[2L, ],
  all_rate_directions_match = rate_change != 0 &
    rowSums(sign(paired_changes) == sign(rate_change)) == window_size,
  all_rank_directions_match = rank_move != 0 &
    rowSums(sign(paired_rank_moves) == sign(rank_move)) == window_size,
  clear_interval = lower > 0 | upper < 0,
  sustained = all_rate_directions_match & clear_interval
)

fmt <- function(values, digits = 1L) {
  rounded <- round(values, digits)
  rounded[rounded == 0] <- 0
  formatC(rounded, digits = digits, format = "f", decimal.mark = ".")
}
sample_sizes <- function(data) {
  sprintf(
    "answers=%d; respondent-days=%d; unique respondents=%d; signifiers=%d",
    nrow(data), n_distinct(data$hashed_respondent_id, data$observation_date),
    n_distinct(data$hashed_respondent_id), n_distinct(data$signifier)
  )
}
window_label <- function(months) {
  paste(format(first(months), "%b"), format(last(months), "%b %Y"), sep = "–")
}
early_label <- window_label(early_months)
late_label <- window_label(late_months)
coverage_lines <- with(coverage, sprintf(
  "%s: %d of %d dates observed; %s",
  format(month, "%Y-%m"), observed_days, calendar_days,
  if_else(eligible, "included", if_else(elapsed, "low coverage", "partial calendar month"))
))
agreement_lines <- with(agreement, sprintf(
  "%s to %s: %s", format(previous, "%Y-%m"), format(current, "%Y-%m"), fmt(rho, 3L)
))
sample_lines <- c(
  paste("Full snapshot:", sample_sizes(responses)),
  paste("Fixed panel:", sample_sizes(panel)),
  paste(early_label, sample_sizes(filter(panel, month %in% early_months))),
  paste(late_label, sample_sizes(filter(panel, month %in% late_months)))
)

change_order <- order(!changes$sustained, -abs(changes$change), changes$signifier,
                      method = "radix")
table_rows <- changes[change_order, ] |>
  mutate(across(c(early, late, change, lower, upper, early_rank, late_rank, rank_move,
                  rank_move_low, rank_move_high), fmt))
paired_change_lines <- vapply(change_order, function(i) {
  paste(
    signifiers[i],
    paste(fmt(100 * paired_changes[i, ]), collapse = ", "),
    paste(fmt(paired_rank_moves[i, ]), collapse = ", "),
    sep = " | "
  )
}, character(1))

result_lines <- c(
  sprintf("Snapshot: %s through %s", first_date, last_date),
  sample_lines,
  sprintf("Fixed panel restricted to %d well-covered months, %s through %s.",
          month_count, format(min(analysis_months), "%Y-%m"),
          format(max(analysis_months), "%Y-%m")),
  sprintf("Coverage rule: elapsed month with records on at least %s%% of dates.",
          fmt(100 * min_day_coverage, 0L)),
  sprintf("Per signifier-month minimums: %d answers, %d people, %d observation dates.",
          min_answers, min_people, min_asking_days),
  sprintf("Observed per-cell minimums: %d answers, %d people, %d observation dates.",
          min(panel_coverage$answers), min(panel_coverage$people), min(panel_coverage$asking_days)),
  sprintf("Panel answers with demographics status other than available: %d.",
          sum(panel$demographics_status != "available")),
  "",
  "Month coverage",
  coverage_lines,
  "",
  sprintf("Adjacent month pairs: %d", nrow(agreement)),
  "Spearman scale: 1 is the same ordering; 0 is no rank correlation; -1 is the reverse ordering.",
  sprintf("Median adjacent rank correlation: %s", fmt(median_agreement, 3L)),
  sprintf("Observed range: %s to %s", fmt(min(agreement$rho), 3L), fmt(max(agreement$rho), 3L)),
  sprintf("Median absolute rank move across signifier-pairs: %s places",
          fmt(median(absolute_rank_moves))),
  sprintf("Rank unchanged: %s%% of signifier-pairs; unchanged or within one place: %s%%.",
          fmt(100 * mean(absolute_rank_moves == 0)), fmt(100 * mean(absolute_rank_moves <= 1))),
  sprintf("Central %s%% of %d respondent-resampled median correlations: %s to %s",
          fmt(100 * confidence, 0L), resamples, fmt(agreement_range[1L], 3L),
          fmt(agreement_range[2L], 3L)),
  agreement_lines,
  "",
  sprintf("Change contrasts: mean of %d months (%s) versus same months one year earlier (%s).",
          window_size, late_label, early_label),
  sprintf("Simultaneous %s%% intervals across all %d Yes-rate changes.",
          fmt(100 * confidence, 0L), signifier_count),
  sprintf("Sustained: simultaneous interval excludes zero and all %d paired rate changes agree in direction.",
          window_size),
  sprintf("Intervals excluding zero: %d; sustained increases: %d; sustained decreases: %d.",
          sum(changes$clear_interval), sum(changes$sustained & rate_change > 0),
          sum(changes$sustained & rate_change < 0)),
  sprintf("Same rate-change direction in every paired month: %d.",
          sum(changes$all_rate_directions_match)),
  "Ranks use season-average rates. A positive rank move is a rise. Move ranges are central resample ranges.",
  "Signifier | Early Yes % | Late Yes % | Change pp | CI low | CI high | Early rank | Late rank | Rank move | Move low | Move high | All rate directions match | All rank directions match | CI excludes zero | Sustained",
  do.call(paste, c(as.list(table_rows), sep = " | ")),
  "",
  "Same-calendar-month differences, in chronological order",
  "Signifier | Yes-rate differences in percentage points | Rank moves in places",
  paired_change_lines
)
writeLines(result_lines, "results.txt", useBytes = TRUE)

largest_rate_changes <- changes |>
  arrange(desc(abs(change)), signifier) |>
  group_by(direction = if_else(change > 0, "Increase", "Decrease")) |>
  slice_head(n = 3L) |>
  ungroup()
largest_rank_moves <- changes |>
  arrange(desc(abs(change)), signifier) |>
  slice_max(rank_move, n = 1L, with_ties = FALSE) |>
  bind_rows(changes |> arrange(desc(abs(change)), signifier) |>
              slice_min(rank_move, n = 1L, with_ties = FALSE))
plot_changes <- changes |>
  filter(signifier %in% c(largest_rate_changes$signifier, largest_rank_moves$signifier)) |>
  mutate(signifier = fct_reorder(signifier, change))

ink <- "#172e3a"
accent <- "#006766"
muted <- "#485763"
paper <- "#ffffff"
chart_theme <- theme_minimal(base_size = 15, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", color = ink, size = 17),
    plot.subtitle = element_text(color = muted, size = 13, margin = margin(b = 10)),
    axis.title = element_text(color = ink, size = 14),
    axis.text = element_text(color = muted, size = 13),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#e5e9ec", linewidth = 0.4),
    plot.margin = margin(9, 16, 11, 16)
  )

rho_floor <- floor((min(agreement$rho) - 0.003) * 100) / 100
stability_plot <- ggplot(agreement, aes(current, rho)) +
  geom_hline(yintercept = median_agreement, color = muted, linetype = "dashed", linewidth = 0.5) +
  geom_line(color = accent, linewidth = 0.8) +
  geom_point(color = accent, size = 2.7) +
  scale_x_date(
    breaks = agreement$current[seq.int(1L, nrow(agreement), by = 3L)],
    date_labels = "%b ’%y", expand = expansion(mult = c(0.03, 0.04))
  ) +
  scale_y_continuous(
    breaks = scales::breaks_pretty(n = 4L), labels = scales::label_number(accuracy = 0.001),
    limits = c(rho_floor, 1), expand = expansion(mult = c(0.01, 0.02))
  ) +
  labs(
    title = "Rank agreement between neighboring months",
    subtitle = "Each point compares the labeled month with the one before it.\nThe dashed line marks the median.",
    x = NULL, y = "Spearman rank correlation"
  ) +
  chart_theme +
  theme(panel.grid.major.x = element_blank())

change_plot <- ggplot(plot_changes, aes(x = change, y = signifier)) +
  geom_vline(xintercept = 0, color = muted, linewidth = 0.65) +
  geom_segment(
    aes(x = lower, xend = upper, yend = signifier),
    color = accent, linewidth = 0.8
  ) +
  geom_point(aes(shape = sustained), color = accent, fill = paper, size = 3.2, stroke = 1.1) +
  scale_shape_manual(values = c(`TRUE` = 19, `FALSE` = 21), guide = "none") +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 6L)) +
  labs(
    title = "Changes in Yes rates a year apart",
    subtitle = sprintf("%s vs. %s · %s%% simultaneous intervals",
                       late_label, early_label, fmt(100 * confidence, 0L)),
    x = "Change in Yes rate (percentage points)", y = NULL,
    caption = paste(
      "A solid point marks a change in the same direction in each matched",
      "month, with an interval entirely above or below zero.", sep = "\n"
    )
  ) +
  chart_theme +
  theme(
    panel.grid.major.y = element_blank(),
    plot.caption = element_text(color = muted, size = 12, hjust = 0, margin = margin(t = 9)),
    plot.caption.position = "plot"
  )

figure <- (stability_plot / change_plot) +
  plot_layout(heights = c(1, 1.22)) +
  plot_annotation(
    title = "How signifier rankings changed",
    subtitle = sprintf("Monthly Yes rates for %d frequently answered signifiers", signifier_count),
    theme = theme(
      plot.title = element_text(color = ink, face = "bold", size = 24, margin = margin(b = 5)),
      plot.subtitle = element_text(color = muted, size = 15),
      plot.margin = margin(15, 8, 8, 8)
    )
  )
ggsave("visualization.png", figure, width = 8.1, height = 8.8, dpi = 180, bg = paper)
