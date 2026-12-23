#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(tidyverse))

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
min_answers <- 10000L
min_repeat_pairs <- 200L
min_pair_dates <- 2L
bootstrap_draws <- 4000L
confidence_level <- 0.95

expected_columns <- c(
  "endorsed", "signifier", "observation_date", "hashed_respondent_id",
  "demographics_status", "age", "sex", "ethnicity", "birth_country",
  "residence_country", "nationality", "language", "student", "employment",
  "time_on_task", "approvals"
)
header <- read_csv(data_path, n_max = 0, show_col_types = FALSE)
if (!identical(names(header), expected_columns)) {
  stop("Unexpected canonical schema.")
}

# A completed row is an answer. Missing rows do not enter any denominator.
responses <- suppressWarnings(read_csv(
  data_path,
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date("%Y-%m-%d"),
    hashed_respondent_id = col_character()
  ),
  trim_ws = FALSE,
  show_col_types = FALSE
))
if (nrow(problems(responses)) > 0L || anyNA(responses) ||
    any(!responses$endorsed %in% c(0L, 1L)) ||
    any(!nzchar(str_trim(responses$signifier))) ||
    any(!str_detect(responses$hashed_respondent_id, "^[0-9a-f]{12}$"))) {
  stop("Invalid canonical response fields.")
}
if (nrow(responses) != n_distinct(
  responses$hashed_respondent_id, responses$observation_date, responses$signifier
)) {
  stop("Duplicate canonical response keys.")
}

coverage <- function(answers) {
  answers |>
    summarise(
      observations = n(),
      respondent_days = n_distinct(hashed_respondent_id, observation_date),
      respondents = n_distinct(hashed_respondent_id)
    )
}
all_coverage <- coverage(responses)
all_repeat_respondents <- responses |>
  distinct(hashed_respondent_id, observation_date) |>
  count(hashed_respondent_id, name = "dates") |>
  filter(dates >= min_pair_dates) |>
  nrow()

# Select by completed answer volume and coverage, without using Yes/No values.
frequent_items <- responses |>
  count(signifier, name = "all_answers") |>
  filter(all_answers >= min_answers)
frequent_answers <- semi_join(responses, frequent_items, by = "signifier")
repeated_keys <- frequent_answers |>
  count(signifier, hashed_respondent_id, name = "answer_dates") |>
  filter(answer_dates >= min_pair_dates)
selected_items <- repeated_keys |>
  count(signifier, name = "repeat_pairs") |>
  filter(repeat_pairs >= min_repeat_pairs) |>
  inner_join(frequent_items, by = "signifier")

if (nrow(selected_items) < 3L || any(str_detect(
  selected_items$signifier, "[[:cntrl:]@]|[[:xdigit:]]{12}"
))) {
  stop("Insufficient comparison items or an unsafe public item label.")
}

repeat_answers <- frequent_answers |>
  semi_join(selected_items, by = "signifier") |>
  semi_join(repeated_keys, by = c("signifier", "hashed_respondent_id"))
repeat_coverage <- coverage(repeat_answers)

# Each respondent contributes one outcome per eligible signifier. The first
# two recorded dates provide a check with one chance to switch for every pair.
pairs <- repeat_answers |>
  arrange(observation_date) |>
  group_by(signifier, hashed_respondent_id) |>
  summarise(
    dates_answered = n(),
    all_yes = all(endorsed == 1L),
    all_no = all(endorsed == 0L),
    switched_first_two = first(endorsed) != nth(endorsed, 2L),
    first_gap_days = as.integer(nth(observation_date, 2L) - first(observation_date)),
    .groups = "drop"
  ) |>
  mutate(switched = !all_yes & !all_no)
rates <- pairs |>
  group_by(signifier) |>
  summarise(
    repeat_answers = sum(dates_answered),
    switched_pairs = sum(switched),
    switching = mean(switched),
    always_yes = mean(all_yes),
    always_no = mean(all_no),
    first_two_switching = mean(switched_first_two),
    median_first_gap = median(first_gap_days),
    .groups = "drop"
  ) |>
  inner_join(selected_items, by = "signifier") |>
  arrange(desc(switching), signifier, .locale = "C")

# Use the same bootstrap respondent weights for every signifier. A respondent
# drawn more than once brings along all of their eligible signifier outcomes.
respondents <- sort(unique(pairs$hashed_respondent_id), method = "radix")
cells <- cbind(
  match(pairs$hashed_respondent_id, respondents),
  match(pairs$signifier, rates$signifier)
)
eligible <- matrix(0, nrow = length(respondents), ncol = nrow(rates))
changed <- eligible
eligible[cells] <- 1
changed[cells] <- as.integer(pairs$switched)

set.seed(104729L, kind = "Mersenne-Twister", normal.kind = "Inversion",
         sample.kind = "Rejection")
weights <- rmultinom(bootstrap_draws, length(respondents), rep(1, length(respondents)))
bootstrap_rates <- crossprod(weights, changed) / crossprod(weights, eligible)

# Calibrate the interval width using the largest standardized deviation in
# each draw. Apply this to all rates and, separately, all pairwise differences.
simultaneous_intervals <- function(estimates, draws) {
  standard_errors <- apply(draws, 2L, sd)
  if (any(!is.finite(standard_errors) | standard_errors <= 0)) {
    stop("A bootstrap interval has no usable variation.")
  }
  deviations <- sweep(draws, 2L, estimates, "-")
  standardized <- sweep(deviations, 2L, standard_errors, "/")
  critical <- unname(quantile(apply(abs(standardized), 1L, max), confidence_level))
  tibble(
    lower = estimates - critical * standard_errors,
    upper = estimates + critical * standard_errors
  )
}
rates <- bind_cols(rates, simultaneous_intervals(rates$switching, bootstrap_rates)) |>
  mutate(lower = pmax(0, lower), upper = pmin(1, upper))

comparisons <- combn(seq_len(nrow(rates)), 2L)
higher <- comparisons[1L, ]
lower <- comparisons[2L, ]
differences <- rates$switching[higher] - rates$switching[lower]
bootstrap_differences <- bootstrap_rates[, higher] - bootstrap_rates[, lower]
difference_intervals <- simultaneous_intervals(differences, bootstrap_differences)
extreme_comparisons <- bind_cols(
  tibble(higher = higher, lower = lower, difference = differences),
  difference_intervals |>
    rename(interval_lower = lower, interval_upper = upper)
) |>
  filter((higher == 1L & lower %in% c(2L, 3L, nrow(rates))) |
           (higher == nrow(rates) - 1L & lower == nrow(rates)))

percent_number <- function(x) sprintf("%.1f", 100 * x)
table_lines <- function(data) {
  c(paste(names(data), collapse = "\t"), do.call(paste, c(as.list(data), sep = "\t")))
}
results_table <- rates |>
  transmute(
    signifier, all_answers, repeat_answers, repeat_pairs, switched_pairs,
    switching_pct = percent_number(switching),
    stable_pct = percent_number(1 - switching),
    always_yes_pct = percent_number(always_yes),
    always_no_pct = percent_number(always_no),
    simultaneous_lower_pct = percent_number(lower),
    simultaneous_upper_pct = percent_number(upper),
    first_two_switching_pct = percent_number(first_two_switching),
    median_first_gap_days = median_first_gap
  )
comparison_table <- extreme_comparisons |>
  transmute(
    higher_switching_signifier = rates$signifier[higher],
    lower_switching_signifier = rates$signifier[lower],
    difference_points = percent_number(difference),
    simultaneous_lower_points = percent_number(interval_lower),
    simultaneous_upper_points = percent_number(interval_upper)
  )
first_two_ranks <- rates |>
  arrange(desc(first_two_switching), signifier, .locale = "C")

writeLines(c(
  "Dataset coverage",
  paste("First observation date:", min(responses$observation_date)),
  paste("Last observation date:", max(responses$observation_date)),
  paste("Response observations:", all_coverage$observations),
  paste("Respondent-days:", all_coverage$respondent_days),
  paste("Unique respondents:", all_coverage$respondents),
  paste("Repeat respondents across all signifiers:", all_repeat_respondents),
  paste("Signifiers in dataset:", n_distinct(responses$signifier)),
  "",
  "Coverage after signifier and repeat-pair selection",
  paste("Minimum completed answers per signifier:", min_answers),
  paste("Minimum repeat pairs per signifier:", min_repeat_pairs),
  paste("Minimum distinct dates per pair:", min_pair_dates),
  paste("Dates used per pair in first-two check:", min_pair_dates),
  paste("Selected signifiers:", nrow(rates)),
  paste("Eligible pairs:", nrow(pairs)),
  paste("Response observations:", repeat_coverage$observations),
  paste("Respondent-days:", repeat_coverage$respondent_days),
  paste("Unique respondents:", repeat_coverage$respondents),
  paste("Median answered dates per eligible pair:", median(pairs$dates_answered)),
  paste("Pairs with more than two dates (%):", percent_number(mean(pairs$dates_answered > 2L))),
  paste("Median days between first two answers across eligible pairs:", median(pairs$first_gap_days)),
  paste("Range of median first gaps across signifiers (days):",
        min(rates$median_first_gap), "to", max(rates$median_first_gap)),
  "",
  paste("Respondent bootstrap draws:", bootstrap_draws),
  paste("Simultaneous confidence level (%):", 100 * confidence_level),
  "Signifier estimates, in descending order of switching across all recorded answers",
  table_lines(results_table),
  "",
  paste("Highest switching using first two dates:", first_two_ranks$signifier[1L]),
  paste("Lowest switching using first two dates:", tail(first_two_ranks$signifier, 1L)),
  "",
  "Gaps between selected ranks, with intervals adjusted across all pairwise gaps",
  table_lines(comparison_table)
), "results.txt")

axis_step <- 0.10
axis_max <- min(1, ceiling(max(rates$upper) / axis_step) * axis_step)
figure <- rates |>
  mutate(signifier = factor(signifier, levels = rev(signifier))) |>
  ggplot(aes(x = switching, y = signifier)) +
  geom_segment(aes(x = lower, xend = upper, yend = signifier),
               colour = "#488181", linewidth = 0.85, lineend = "round") +
  geom_point(colour = "#153e48", size = 2.8) +
  scale_x_continuous(
    limits = c(0, axis_max), breaks = seq(0, axis_max, by = axis_step),
    labels = function(values) sprintf("%.0f%%", 100 * values),
    expand = expansion(mult = c(0.018, 0.03))
  ) +
  scale_y_discrete(
    labels = function(labels) recode(labels, "MAGA (Make America Great Again)" = "MAGA"),
    expand = expansion(add = 0.65)
  ) +
  labs(
    title = "Which signifiers saw more switching?",
    subtitle = "Respondents who gave both Yes and No to the same\nsignifier across their recorded dates",
    x = "Share of repeat pairs that switched", y = NULL,
    caption = "Dots show observed shares. Bars show simultaneous 95% intervals.\nIpseity Daily"
  ) +
  theme_minimal(base_size = 16, base_family = "sans") +
  theme(
    text = element_text(colour = "#22343b"),
    plot.title = element_text(size = 22, face = "bold", margin = margin(b = 7)),
    plot.subtitle = element_text(size = 15, lineheight = 1.05, margin = margin(b = 14)),
    plot.title.position = "plot",
    plot.caption = element_text(size = 12, hjust = 0, lineheight = 1.12, margin = margin(t = 13)),
    plot.caption.position = "plot",
    axis.text = element_text(colour = "#22343b"),
    axis.text.y = element_text(size = 15, margin = margin(r = 9)),
    axis.text.x = element_text(size = 13),
    axis.title.x = element_text(size = 15, margin = margin(t = 7)),
    panel.grid.major.x = element_line(colour = "#d5e1e2", linewidth = 0.4),
    panel.grid.major.y = element_line(colour = "#eef2f2", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    plot.margin = margin(25, 24, 23, 25)
  )

ggsave("visualization.png", figure, width = 7.3, height = 11.3, dpi = 220, bg = "white")
