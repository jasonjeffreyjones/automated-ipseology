#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(tidyverse))

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
signifiers <- c("happy", "energetic", "calm", "sad", "anxious")
confidence_level <- 0.95
critical_value <- qnorm((1 + confidence_level) / 2)

responses <- suppressWarnings(read_csv(
  data_path,
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(format = "%Y-%m-%d"),
    hashed_respondent_id = col_character()
  ),
  show_col_types = FALSE,
  progress = FALSE
))

if (
  nrow(problems(responses)) > 0L ||
    anyNA(responses) ||
    any(!responses$endorsed %in% c(0L, 1L)) ||
    any(!str_detect(responses$hashed_respondent_id, "^[0-9a-f]{12}$")) ||
    anyDuplicated(select(responses, hashed_respondent_id, observation_date, signifier)) > 0L
) {
  stop("The authorized CSV did not pass the response data checks.", call. = FALSE)
}
if (!all(signifiers %in% responses$signifier)) {
  stop("A selected signifier is missing from the authorized CSV.", call. = FALSE)
}

selected_responses <- filter(responses, signifier %in% signifiers)
respondent_days <- selected_responses |>
  pivot_wider(names_from = signifier, values_from = endorsed) |>
  mutate(all_answered = if_all(all_of(signifiers), ~ !is.na(.x)))

# Sum the contributions within each respondent before estimating the variance.
# The logit scale keeps the probability intervals within the possible range.
probability_interval <- function(estimate, contributions, correction) {
  if (estimate %in% c(0, 1)) {
    return(rep(estimate, 2L))
  }
  standard_error <- sqrt(correction * sum(contributions^2))
  logit_error <- standard_error / (estimate * (1 - estimate))
  plogis(qlogis(estimate) + c(-1, 1) * critical_value * logit_error)
}

estimate_pair <- function(row_signifier, column_signifier) {
  paired <- respondent_days |>
    transmute(
      hashed_respondent_id,
      row_answer = .data[[row_signifier]],
      column_answer = .data[[column_signifier]],
      all_answered
    ) |>
    drop_na(row_answer, column_answer)

  clusters <- paired |>
    group_by(hashed_respondent_id) |>
    summarise(
      row_yes = sum(row_answer == 1L),
      row_no = sum(row_answer == 0L),
      both_yes = sum(row_answer == 1L & column_answer == 1L),
      column_yes_with_row_no = sum(row_answer == 0L & column_answer == 1L),
      .groups = "drop"
    )

  yes_days <- sum(clusters$row_yes)
  no_days <- sum(clusters$row_no)
  yes_respondents <- sum(clusters$row_yes > 0L)
  no_respondents <- sum(clusters$row_no > 0L)
  if (min(yes_days, no_days) < 50L || min(yes_respondents, no_respondents) < 20L) {
    stop("A selected comparison has too few observations for interpretation.", call. = FALSE)
  }

  both_yes <- sum(clusters$both_yes)
  column_yes_with_row_no <- sum(clusters$column_yes_with_row_no)
  given_yes <- both_yes / yes_days
  given_no <- column_yes_with_row_no / no_days
  difference <- given_yes - given_no
  yes_contributions <- (clusters$both_yes - given_yes * clusters$row_yes) / yes_days
  no_contributions <- (clusters$column_yes_with_row_no - given_no * clusters$row_no) / no_days
  correction <- nrow(clusters) / (nrow(clusters) - 1)
  yes_interval <- probability_interval(given_yes, yes_contributions, correction)
  no_interval <- probability_interval(given_no, no_contributions, correction)
  difference_error <- sqrt(correction * sum((yes_contributions - no_contributions)^2))
  difference_interval <- difference + c(-1, 1) * critical_value * difference_error

  tibble(
    paired_days = nrow(paired),
    paired_respondents = nrow(clusters),
    yes_days,
    yes_respondents,
    both_yes,
    given_yes,
    yes_lower = yes_interval[1],
    yes_upper = yes_interval[2],
    no_days,
    no_respondents,
    column_yes_with_row_no,
    given_no,
    no_lower = no_interval[1],
    no_upper = no_interval[2],
    difference,
    difference_lower = difference_interval[1],
    difference_upper = difference_interval[2],
    phi = cor(paired$row_answer, paired$column_answer),
    complete_given_yes = mean(paired$column_answer[paired$all_answered & paired$row_answer == 1L])
  )
}

pairs <- expand_grid(row_signifier = signifiers, column_signifier = signifiers) |>
  mutate(estimates = map2(row_signifier, column_signifier, estimate_pair)) |>
  unnest(estimates)

# Use the symmetric binary correlation (phi) to set one order for both axes.
# Average linkage places signifiers with similar answers closer together.
pair_correlations <- pairs |>
  select(row_signifier, column_signifier, phi) |>
  pivot_wider(names_from = column_signifier, values_from = phi) |>
  column_to_rownames("row_signifier") |>
  as.matrix()
pair_distance <- as.dist(1 - pair_correlations)
display_order <- signifiers[hclust(pair_distance, method = "average")$order]

as_percent <- function(value) sprintf("%.1f%%", 100 * value)
as_points <- function(value) sprintf("%.1f", 100 * value)
as_percent_interval <- function(lower, upper) {
  sprintf("%s to %s", as_percent(lower), as_percent(upper))
}
as_points_interval <- function(lower, upper) {
  sprintf("%s to %s", as_points(lower), as_points(upper))
}

pairs <- pairs |>
  mutate(
    row_signifier = factor(row_signifier, levels = display_order),
    column_signifier = factor(column_signifier, levels = display_order),
    diagonal = row_signifier == column_signifier
  ) |>
  arrange(row_signifier, column_signifier)

figure_data <- pairs |>
  mutate(
    fill_probability = if_else(diagonal, NA_real_, given_yes),
    label = if_else(diagonal, "100%", as_percent(given_yes)),
    label_colour = case_when(
      diagonal ~ "#41505E",
      given_yes >= 0.64 ~ "#FFFFFF",
      TRUE ~ "#000000"
    )
  )

figure <- ggplot(figure_data, aes(column_signifier, row_signifier)) +
  geom_tile(aes(fill = fill_probability), colour = "white", linewidth = 1.25) +
  geom_text(aes(label = label, colour = label_colour), size = 5.1, fontface = "bold") +
  scale_colour_identity() +
  scale_fill_gradientn(
    colours = c("#F0F7F5", "#B3DDD7", "#559FAB", "#206779", "#133B57"),
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25),
    labels = scales::label_percent(accuracy = 1),
    na.value = "#E7EAED",
    guide = guide_colourbar(
      title = NULL, direction = "horizontal",
      barwidth = grid::unit(3.3, "in"), barheight = grid::unit(0.14, "in"),
      ticks.colour = "#34495A"
    )
  ) +
  scale_x_discrete(position = "top", expand = expansion(add = 0.5)) +
  scale_y_discrete(limits = rev(display_order), expand = expansion(add = 0.5)) +
  coord_fixed(ratio = 0.78) +
  labs(
    title = "Which feelings go together?",
    subtitle = "Estimated from same-day answers to both signifiers",
    x = "Chance of Yes to the column signifier",
    y = "Given Yes to the row signifier",
    caption = "The gray diagonal repeats the same answer."
  ) +
  theme_minimal(base_size = 14, base_family = "sans") +
  theme(
    text = element_text(colour = "#142D40"),
    panel.grid = element_blank(),
    axis.text = element_text(colour = "#142D40", face = "bold", size = 12),
    axis.text.x.top = element_text(margin = margin(b = 6)),
    axis.text.y = element_text(margin = margin(r = 6)),
    axis.title.x.top = element_text(margin = margin(b = 9), size = 12),
    axis.title.y = element_text(margin = margin(r = 9), size = 12),
    plot.title = element_text(face = "bold", size = 23, margin = margin(b = 7)),
    plot.subtitle = element_text(size = 12.5, margin = margin(b = 15)),
    plot.caption = element_text(hjust = 0, size = 10.5, margin = margin(t = 6)),
    plot.title.position = "plot",
    plot.caption.position = "plot",
    legend.position = "bottom",
    legend.margin = margin(t = 5),
    legend.text = element_text(size = 10),
    plot.margin = margin(19, 22, 15, 19)
  )

snapshot_days <- distinct(responses, hashed_respondent_id, observation_date)
all_answered_days <- filter(respondent_days, all_answered)
paired_results <- pairs |>
  mutate(
    given_yes = as_percent(given_yes),
    yes_interval = as_percent_interval(yes_lower, yes_upper),
    given_no = as_percent(given_no),
    no_interval = as_percent_interval(no_lower, no_upper),
    difference_pp = as_points(difference),
    difference_interval_pp = as_points_interval(difference_lower, difference_upper),
    phi = sprintf("%.3f", phi),
    complete_given_yes = as_percent(complete_given_yes)
  ) |>
  select(
    row_signifier, column_signifier, paired_days, paired_respondents,
    yes_days, yes_respondents, both_yes, given_yes, yes_interval,
    no_days, no_respondents, column_yes_with_row_no, given_no, no_interval,
    difference_pp, difference_interval_pp, phi, complete_given_yes
  )

result_lines <- c(
  "Ipseity Daily conditional endorsement probabilities",
  sprintf("Snapshot dates: %s through %s", min(responses$observation_date), max(responses$observation_date)),
  sprintf("Snapshot response observations: %d", nrow(responses)),
  sprintf("Snapshot respondent-days: %d", nrow(snapshot_days)),
  sprintf("Snapshot unique respondents: %d", n_distinct(snapshot_days$hashed_respondent_id)),
  sprintf("Selected signifiers: %d", length(signifiers)),
  sprintf("Selected response observations: %d", nrow(selected_responses)),
  sprintf("Respondent-days with any selected answer: %d", nrow(respondent_days)),
  sprintf("Unique respondents with any selected answer: %d", n_distinct(respondent_days$hashed_respondent_id)),
  sprintf("Respondent-days with all selected answers: %d", nrow(all_answered_days)),
  sprintf("Unique respondents with all selected answers: %d", n_distinct(all_answered_days$hashed_respondent_id)),
  sprintf("Display order (both axes): %s", paste(display_order, collapse = ", ")),
  sprintf("Interval level (pointwise, respondent-clustered): %.0f%%", 100 * confidence_level),
  sprintf(
    "Largest absolute change after requiring all selected answers (percentage points): %s",
    as_points(max(abs(pairs$complete_given_yes - pairs$given_yes)))
  ),
  "",
  "Each row describes a directed comparison among respondent-days with both answers.",
  "yes_days and no_days condition on the answer to the row signifier.",
  "given_yes and given_no are the probabilities of Yes to the column signifier.",
  "difference_pp is given_yes minus given_no, in percentage points.",
  "complete_given_yes requires all selected items to have answers on the same day.",
  "The diagonal is fixed by definition.",
  "",
  paste(names(paired_results), collapse = "\t"),
  do.call(paste, c(as.list(paired_results), sep = "\t"))
)

ggsave("visualization.png", figure, width = 7.2, height = 6.5, units = "in", dpi = 200, bg = "white")
writeLines(result_lines, "results.txt", useBytes = TRUE)
