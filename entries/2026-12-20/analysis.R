#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(Matrix)
})

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
expected_columns <- c(
  "endorsed", "signifier", "observation_date", "hashed_respondent_id",
  "demographics_status", "age", "sex", "ethnicity", "birth_country",
  "residence_country", "nationality", "language", "student", "employment",
  "time_on_task", "approvals"
)
header <- read_csv(data_path, n_max = 0, name_repair = "minimal", show_col_types = FALSE)
if (!identical(names(header), expected_columns)) {
  stop("The CSV header differs from the canonical schema.", call. = FALSE)
}

responses <- suppressWarnings(read_csv(
  data_path,
  col_types = cols_only(
    endorsed = col_double(),
    signifier = col_character(),
    observation_date = col_date(format = "%Y-%m-%d"),
    hashed_respondent_id = col_character()
  ),
  na = "", trim_ws = FALSE, progress = FALSE, lazy = FALSE
))
if (nrow(problems(responses)) > 0 || anyNA(responses) ||
    any(!responses$endorsed %in% c(0, 1)) ||
    any(!str_detect(responses$hashed_respondent_id, "^[[:xdigit:]]{12}$")) ||
    any(str_detect(responses$signifier, "[[:cntrl:]@]")) ||
    anyDuplicated(select(responses, hashed_respondent_id, observation_date, signifier))) {
  stop("The response fields differ from the canonical schema.", call. = FALSE)
}
if (nrow(responses) != 842129L || max(responses$observation_date) != as.Date("2026-12-19")) {
  stop("The response count or final date differs from the authorized snapshot.", call. = FALSE)
}

support <- c(respondent_days = 200, respondents = 150, smallest_expected_cell = 10)
stricter_support <- c(respondent_days = 400, respondents = 300, smallest_expected_cell = 20)
confidence_level <- 0.95
adjusted_alpha <- 0.05
extreme_threshold <- 0.90
pairs_per_direction <- 5L

signifiers <- sort(unique(responses$signifier), method = "radix")
respondent_days <- responses |>
  distinct(hashed_respondent_id, observation_date) |>
  mutate(
    day = row_number(),
    respondent = match(hashed_respondent_id, unique(hashed_respondent_id))
  )
observations <- responses |>
  inner_join(respondent_days, by = c("hashed_respondent_id", "observation_date"),
             relationship = "many-to-one") |>
  transmute(day, item = match(signifier, signifiers), endorsed)

# Each row of the matrices represents one respondent-day. Keep an answer mask
# so a missing answer contributes to none of the four cells of a pair's table.
matrix_size <- c(nrow(respondent_days), length(signifiers))
answered <- sparseMatrix(i = observations$day, j = observations$item, x = 1,
                         dims = matrix_size)
yes_observations <- filter(observations, endorsed == 1)
yes <- sparseMatrix(i = yes_observations$day, j = yes_observations$item, x = 1,
                    dims = matrix_size)
answer_matrix <- matrix(NA_real_, nrow = matrix_size[1], ncol = matrix_size[2])
answer_matrix[cbind(observations$day, observations$item)] <- observations$endorsed
answered_days <- map(seq_along(signifiers), \(item) which(!is.na(answer_matrix[, item])))

# Cross-products count joint answers and pair-specific Yes margins.
joint_n <- as.matrix(crossprod(answered))
joint_yes <- as.matrix(crossprod(yes))
yes_given_answered <- as.matrix(crossprod(yes, answered))
pair_index <- which(upper.tri(joint_n) & joint_n > 0, arr.ind = TRUE)
pairs <- tibble(
  first_item = pair_index[, 1],
  second_item = pair_index[, 2],
  respondent_days = joint_n[pair_index],
  first_yes = yes_given_answered[pair_index],
  second_yes = yes_given_answered[pair_index[, 2:1, drop = FALSE]],
  both_yes = joint_yes[pair_index]
) |>
  mutate(
    first_no = respondent_days - first_yes,
    second_no = respondent_days - second_yes,
    smallest_expected_cell = pmin(first_yes, first_no) * pmin(second_yes, second_no) /
      respondent_days,
    denominator = sqrt(first_yes * first_no * second_yes * second_no),
    phi = if_else(denominator > 0,
                  (respondent_days * both_yes - first_yes * second_yes) / denominator,
                  NA_real_)
  )

shared_days <- function(first_item, second_item) {
  days <- answered_days[[first_item]]
  days[!is.na(answer_matrix[days, second_item])]
}

correlation_inference <- function(first, second, respondent, n_respondents) {
  first <- first - mean(first)
  second <- second - mean(second)
  first <- first / sqrt(mean(first^2))
  second <- second / sqrt(mean(second^2))
  correlation <- mean(first * second)
  result <- c(phi = correlation, lower = NA_real_, upper = NA_real_, p = NA_real_)
  if (!is.finite(correlation) || abs(correlation) >= 1 - 1e-12) {
    return(result)
  }

  # The correlation influence function accounts for uncertainty in both
  # variances and the covariance. Sum contributions over each person's days.
  influence <- first * second - correlation * (first^2 + second^2) / 2
  cluster_totals <- rowsum(matrix(influence, ncol = 1), respondent, reorder = FALSE)
  df <- n_respondents - 1
  se_phi <- sqrt(n_respondents / df * sum(cluster_totals^2)) / length(first)
  if (!is.finite(se_phi) || se_phi <= 0) {
    return(result)
  }

  # Construct pointwise intervals on Fisher's scale to respect the bounds.
  z <- atanh(correlation)
  se_z <- se_phi / (1 - correlation^2)
  critical <- qt((1 + confidence_level) / 2, df)
  c(phi = correlation, lower = tanh(z - critical * se_z),
    upper = tanh(z + critical * se_z), p = 2 * pt(-abs(z / se_z), df))
}

candidates <- pairs |>
  filter(respondent_days >= support[["respondent_days"]],
         smallest_expected_cell >= support[["smallest_expected_cell"]])
pair_details <- matrix(NA_real_, nrow = nrow(candidates), ncol = 5L,
                       dimnames = list(NULL, c("respondents", "dates", "lower", "upper", "p")))
for (i in seq_len(nrow(candidates))) {
  first_item <- candidates$first_item[i]
  second_item <- candidates$second_item[i]
  days <- shared_days(first_item, second_item)
  respondent <- respondent_days$respondent[days]
  n_respondents <- n_distinct(respondent)
  pair_details[i, "respondents"] <- n_respondents
  if (n_respondents < support[["respondents"]]) {
    next
  }

  pair_details[i, "dates"] <- n_distinct(respondent_days$observation_date[days])
  inference <- correlation_inference(answer_matrix[days, first_item],
                                     answer_matrix[days, second_item],
                                     respondent, n_respondents)
  pair_details[i, c("lower", "upper", "p")] <- inference[c("lower", "upper", "p")]
}

supported <- candidates |>
  bind_cols(as_tibble(pair_details)) |>
  filter(respondents >= support[["respondents"]]) |>
  mutate(
    first = signifiers[first_item],
    second = signifiers[second_item],
    p_holm = p.adjust(p, method = "holm", n = sum(!is.na(p))),
    reliable = !is.na(p_holm) & p_holm < adjusted_alpha,
    stricter = respondent_days >= stricter_support[["respondent_days"]] &
      respondents >= stricter_support[["respondents"]] &
      smallest_expected_cell >= stricter_support[["smallest_expected_cell"]]
  ) |>
  arrange(desc(abs(phi)), first_item, second_item)

reliable_pairs <- filter(supported, reliable)
direction_leaders <- function(table) {
  bind_rows(
    table |> filter(phi > 0) |> slice_head(n = pairs_per_direction),
    table |> filter(phi < 0) |> slice_head(n = pairs_per_direction)
  )
}
leaders <- direction_leaders(supported)
stricter_leaders <- direction_leaders(filter(reliable_pairs, stricter))

# For the displayed pairs, remove each item's date-specific mean, calculated
# over the same respondents for both items, then correlate the residuals.
leaders$date_centered_phi <- map2_dbl(leaders$first_item, leaders$second_item,
                                    function(first_item, second_item) {
  days <- shared_days(first_item, second_item)
  dates <- as.integer(respondent_days$observation_date[days])
  first <- answer_matrix[days, first_item]
  second <- answer_matrix[days, second_item]
  cor(first - ave(first, dates), second - ave(second, dates))
})

summary_values <- c(
  response_observations = nrow(responses),
  respondent_days = nrow(respondent_days),
  unique_respondents = n_distinct(respondent_days$respondent),
  respondents_on_multiple_dates = sum(tabulate(respondent_days$respondent) > 1L),
  observation_dates = n_distinct(respondent_days$observation_date),
  first_date = format(min(respondent_days$observation_date)),
  last_date = format(max(respondent_days$observation_date)),
  signifiers = length(signifiers),
  possible_pairs = choose(length(signifiers), 2),
  pairs_with_shared_answers = nrow(pairs),
  paired_respondent_day_records = sum(pairs$respondent_days),
  pairs_with_estimable_phi = sum(!is.na(pairs$phi)),
  phi_minimum = -1,
  phi_null = 0,
  phi_maximum = 1,
  extreme_absolute_phi_threshold = sprintf("%.2f", extreme_threshold),
  extreme_pairs_before_screen = sum(abs(pairs$phi) >= extreme_threshold, na.rm = TRUE),
  extreme_pairs_after_screen = sum(abs(supported$phi) >= extreme_threshold),
  screen_min_respondent_days = support[["respondent_days"]],
  screen_min_respondents = support[["respondents"]],
  screen_min_smallest_expected_cell = support[["smallest_expected_cell"]],
  supported_pairs = nrow(supported),
  tested_pairs = sum(!is.na(supported$p)),
  supported_pairs_without_test = sum(is.na(supported$p)),
  pointwise_confidence_percent = 100 * confidence_level,
  holm_adjusted_alpha = adjusted_alpha,
  reliable_pairs = nrow(reliable_pairs),
  reliable_positive_pairs = sum(reliable_pairs$phi > 0),
  reliable_negative_pairs = sum(reliable_pairs$phi < 0),
  stricter_min_respondent_days = stricter_support[["respondent_days"]],
  stricter_min_respondents = stricter_support[["respondents"]],
  stricter_min_smallest_expected_cell = stricter_support[["smallest_expected_cell"]],
  stricter_supported_pairs = sum(supported$stricter),
  stricter_reliable_pairs = sum(reliable_pairs$stricter),
  stricter_reliable_positive_pairs = sum(reliable_pairs$stricter & reliable_pairs$phi > 0),
  stricter_reliable_negative_pairs = sum(reliable_pairs$stricter & reliable_pairs$phi < 0),
  leaders_per_direction = pairs_per_direction,
  max_leader_absolute_change_after_date_centering =
    sprintf("%.3f", max(abs(leaders$phi - leaders$date_centered_phi)))
)

result_table <- function(table) {
  table |>
    transmute(
      first, second, respondent_days, respondents, dates,
      phi = sprintf("%.3f", phi),
      lower = sprintf("%.3f", lower),
      upper = sprintf("%.3f", upper),
      holm_p = sprintf("%.6e", p_holm),
      stricter = if_else(stricter, "yes", "no"),
      across(any_of("date_centered_phi"), \(value) sprintf("%.3f", value))
    )
}
table_lines <- function(table) {
  c(paste(names(table), collapse = "\t"), do.call(paste, c(table, sep = "\t")))
}
writeLines(enc2utf8(c(
  "Same-day signifier associations", "",
  "Statistic\tValue", paste(names(summary_values), summary_values, sep = "\t"), "",
  "Strongest supported positive and negative correlations",
  table_lines(result_table(leaders)), "",
  "Strongest reliable positive and negative correlations under the stricter screen",
  table_lines(result_table(stricter_leaders)), "",
  "All Holm-reliable pairs, ordered by absolute correlation",
  table_lines(result_table(reliable_pairs))
)), "results.txt", useBytes = TRUE)

plot_pairs <- leaders |>
  mutate(
    pair = str_wrap(str_c(first, second, sep = " / "), width = 30),
    pair = factor(pair, levels = rev(unique(pair)))
  )

figure <- ggplot(plot_pairs, aes(y = pair)) +
  geom_hline(yintercept = sum(leaders$phi < 0) + 0.5, colour = "#d5d7d1", linewidth = 0.65) +
  geom_vline(xintercept = 0, linewidth = 0.45, colour = "#6a7880") +
  geom_errorbar(data = filter(plot_pairs, !is.na(lower), !is.na(upper)),
                aes(xmin = lower, xmax = upper), orientation = "y", width = 0.11,
                linewidth = 0.75, colour = "#245677") +
  geom_point(aes(x = phi, shape = "Pooled"), size = 2.6, colour = "#245677") +
  geom_point(aes(x = date_centered_phi, shape = "Date-centered"),
             size = 2.6, stroke = 0.85, colour = "#a44224", fill = "#faf8f3",
             position = position_nudge(y = -0.24)) +
  scale_shape_manual(NULL, values = c("Pooled" = 16, "Date-centered" = 23),
                     breaks = c("Pooled", "Date-centered")) +
  guides(shape = guide_legend(override.aes = list(colour = c("#245677", "#a44224"),
                                                 fill = "#faf8f3"))) +
  scale_x_continuous(breaks = seq(-1, 1, by = 0.5), limits = c(-1, 1)) +
  scale_y_discrete() +
  labs(
    title = "Same-day signifier associations",
    subtitle = "Strongest positive and negative pairs after screening for support",
    x = "Correlation between Yes/No answers",
    y = NULL,
    caption = paste0("Lines show 95% intervals accounting for repeat participation.\n",
                     "The interval is undefined for the perfect dad / father match.")
  ) +
  theme_minimal(base_family = "sans", base_size = 14) +
  theme(
    plot.background = element_rect(fill = "#faf8f3", colour = NA),
    plot.title.position = "plot",
    plot.title = element_text(size = 23, face = "bold", colour = "#182d39"),
    plot.subtitle = element_text(size = 12, colour = "#405361", margin = margin(b = 7)),
    plot.caption.position = "plot",
    plot.caption = element_text(size = 11, hjust = 0, colour = "#405361"),
    plot.margin = margin(15, 15, 13, 14),
    axis.text.y = element_text(size = 13, colour = "#182d39", lineheight = 0.93),
    axis.text.x = element_text(colour = "#405361"),
    axis.title.x = element_text(size = 13, colour = "#182d39", margin = margin(t = 8)),
    panel.grid.major.x = element_line(colour = "#deddd6", linewidth = 0.45),
    panel.grid.major.y = element_line(colour = "#e9e7df", linewidth = 0.38),
    panel.grid.minor = element_blank(),
    legend.position = "top",
    legend.justification = "left",
    legend.text = element_text(size = 12, colour = "#182d39"),
    legend.margin = margin(b = 3)
  )

ggsave("visualization.png", plot = figure, width = 8.4, height = 7.1, units = "in",
       dpi = 180, bg = "#faf8f3")
