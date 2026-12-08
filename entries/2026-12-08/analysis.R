#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(tidyverse))

minimum_pairs <- 50L
minimum_respondents <- 20L
minimum_dates <- 2L
family_confidence <- 0.95
ranked_count <- 50L
figure_count <- 10L

responses <- read_csv(
  Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz"),
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date("%Y-%m-%d"),
    hashed_respondent_id = col_character()
  ),
  show_col_types = FALSE,
  progress = FALSE,
  num_threads = 1
)
stop_for_problems(responses)
pair_key <- c("hashed_respondent_id", "observation_date")
stopifnot(
  nrow(responses) > 0L,
  !anyNA(responses),
  all(responses$endorsed %in% 0:1),
  all(str_detect(responses$hashed_respondent_id, "^[0-9a-f]{12}$")),
  all(nzchar(responses$signifier)),
  !anyDuplicated(responses[c(pair_key, "signifier")])
)

snapshot <- responses |>
  summarise(
    observations = n(),
    respondent_days = n_distinct(hashed_respondent_id, observation_date),
    respondents = n_distinct(hashed_respondent_id),
    dates = n_distinct(observation_date),
    signifiers = n_distinct(signifier),
    first_date = min(observation_date),
    last_date = max(observation_date)
  )

happy <- responses |>
  filter(signifier == "happy") |>
  select(all_of(pair_key), happy_answer = endorsed)

happy_sample <- happy |>
  summarise(
    respondent_days = n(),
    respondents = n_distinct(hashed_respondent_id),
    dates = n_distinct(observation_date),
    yes = sum(happy_answer == 1L),
    no = sum(happy_answer == 0L),
    yes_pct = 100 * mean(happy_answer)
  )

# A pair contains both observed answers from one respondent on one date.
# A signifier-date with only one happy answer group contributes no comparison.
coanswered <- responses |>
  filter(signifier != "happy") |>
  inner_join(happy, by = pair_key, relationship = "many-to-one")

comparable <- coanswered |>
  filter(any(happy_answer == 1L), any(happy_answer == 0L),
         .by = c(signifier, observation_date))

coverage <- comparable |>
  summarise(
    dates = n_distinct(observation_date),
    pairs = n(),
    respondents = n_distinct(hashed_respondent_id),
    happy_yes_pairs = sum(happy_answer == 1L),
    happy_no_pairs = sum(happy_answer == 0L),
    happy_yes_respondents = n_distinct(hashed_respondent_id[happy_answer == 1L]),
    happy_no_respondents = n_distinct(hashed_respondent_id[happy_answer == 0L]),
    .by = signifier
  )

eligible <- coverage |>
  filter(
    dates >= minimum_dates,
    happy_yes_pairs >= minimum_pairs,
    happy_no_pairs >= minimum_pairs,
    happy_yes_respondents >= minimum_respondents,
    happy_no_respondents >= minimum_respondents
  )
stopifnot(nrow(eligible) >= ranked_count)

analytic <- comparable |>
  semi_join(eligible, by = "signifier")
analytic_sample <- analytic |>
  summarise(
    pairs = n(),
    respondent_days = n_distinct(hashed_respondent_id, observation_date),
    respondents = n_distinct(hashed_respondent_id),
    dates = n_distinct(observation_date)
  )

# Use the same date weights for each group's Yes rate. The weight is
# n_yes * n_no / n, which is the within-date sum of squares of happy_answer.
# The resulting difference equals the slope from a linear probability model
# with a separate intercept for every date on which the signifier is compared.
date_rates <- analytic |>
  summarise(
    pairs = n(),
    happy_yes_pairs = sum(happy_answer == 1L),
    happy_no_pairs = sum(happy_answer == 0L),
    rate_happy_yes = mean(endorsed[happy_answer == 1L]),
    rate_happy_no = mean(endorsed[happy_answer == 0L]),
    .by = c(signifier, observation_date)
  ) |>
  mutate(weight = happy_yes_pairs * happy_no_pairs / pairs)

estimates <- date_rates |>
  summarise(
    rate_happy_yes = weighted.mean(rate_happy_yes, weight),
    rate_happy_no = weighted.mean(rate_happy_no, weight),
    happy_sum_squares = sum(weight),
    .by = signifier
  ) |>
  mutate(gap = rate_happy_yes - rate_happy_no)

# Form the regression scores after removing date means from both variables.
# Sum the scores across all dates within each person before squaring so the
# standard error allows arbitrary dependence within a respondent.
score_variance <- analytic |>
  mutate(
    happy_centered = happy_answer - mean(happy_answer),
    answer_centered = endorsed - mean(endorsed),
    .by = c(signifier, observation_date)
  ) |>
  left_join(select(estimates, signifier, gap), by = "signifier",
            relationship = "many-to-one") |>
  summarise(
    score = sum(happy_centered * (answer_centered - gap * happy_centered)),
    .by = c(signifier, hashed_respondent_id)
  ) |>
  summarise(score_sum_squares = sum(score^2), .by = signifier)

# Use the respondent-clustered sandwich variance, with finite-sample
# corrections for the number of clusters and fitted regression parameters.
# Use a Bonferroni correction to construct approximate simultaneous intervals
# over the whole eligible family before selecting the largest gaps to report.
# When all cluster scores are zero, retain the full possible gap range.
family_size <- nrow(eligible)
ranked <- eligible |>
  left_join(estimates, by = "signifier", relationship = "one-to-one") |>
  left_join(score_variance, by = "signifier", relationship = "one-to-one") |>
  mutate(
    correction = (respondents / (respondents - 1L)) *
      (pairs - 1L) / (pairs - dates - 1L),
    se = sqrt(correction * score_sum_squares) / happy_sum_squares,
    critical = qt((1 - family_confidence) / (2 * family_size),
                  df = respondents - 1L, lower.tail = FALSE),
    lower = if_else(se > 0, pmax(-1, gap - critical * se), -1),
    upper = if_else(se > 0, pmin(1, gap + critical * se), 1)
  ) |>
  arrange(desc(abs(gap)), signifier, .locale = "C") |>
  mutate(rank = row_number())
stopifnot(all(is.finite(ranked$se)))

# Convert the simultaneous gap intervals to bounds on absolute gaps and
# count how many other signifiers could outrank each reported signifier.
smallest_magnitude <- with(ranked, pmax(0, lower, -upper))
largest_magnitude <- with(ranked, pmax(abs(lower), abs(upper)))
top <- ranked |>
  slice_head(n = ranked_count) |>
  mutate(
    best_rank = map_int(rank, ~ 1L + sum(smallest_magnitude > largest_magnitude[.x])),
    worst_rank = map_int(rank, ~ sum(largest_magnitude >= smallest_magnitude[.x]))
  )

# Keep dataset labels safe to render as plain public text.
stopifnot(
  all(str_detect(top$signifier, "^[\\p{L}\\p{So}0-9][\\p{L}\\p{M}\\p{So}0-9 .,'’&/()-]*$")),
  !any(str_detect(top$signifier, regex("\\b[0-9a-f]{12}\\b", ignore_case = TRUE)))
)

figure_data <- top |>
  slice_head(n = figure_count) |>
  mutate(signifier = fct_reorder(signifier, -rank))

figure <- ggplot(figure_data, aes(y = signifier, x = 100 * gap)) +
  geom_vline(xintercept = 0, colour = "#656C73", linewidth = 0.5, linetype = "dashed") +
  geom_linerange(aes(xmin = 100 * lower, xmax = 100 * upper),
                 colour = "#367885", linewidth = 0.85) +
  geom_point(colour = "#123741", size = 3.2) +
  scale_x_continuous(
    breaks = scales::breaks_width(25),
    labels = function(x) ifelse(x == 0, "0", sprintf("%+g", x)),
    expand = expansion(mult = c(0.05, 0.08))
  ) +
  labs(
    title = "The strongest links to ‘happy’",
    subtitle = "Ten largest gaps in Yes rates on the same date\nWith simultaneous 95% intervals",
    x = "Difference in Yes rates (percentage points)\n‘Happy’ Yes minus ‘happy’ No",
    y = NULL
  ) +
  theme_minimal(base_size = 15, base_family = "sans") +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 20, colour = "#17313A"),
    plot.subtitle = element_text(size = 15, colour = "#364953",
                                 margin = margin(t = 4, b = 13)),
    axis.title.x = element_text(size = 15, colour = "#17313A", margin = margin(t = 12)),
    axis.text = element_text(size = 15, colour = "#233640"),
    axis.text.y = element_text(margin = margin(r = 9)),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(colour = "#DFE6E9", linewidth = 0.45),
    plot.margin = margin(18, 20, 16, 16)
  )

ggsave("visualization.png", figure, width = 6.1, height = 5.5, dpi = 180, bg = "white")

ranked_table <- top |>
  transmute(
    rank, signifier, dates, pairs, respondents,
    happy_yes_pairs, happy_no_pairs, happy_yes_respondents, happy_no_respondents,
    yes_pct_happy_yes = sprintf("%.1f", 100 * rate_happy_yes),
    yes_pct_happy_no = sprintf("%.1f", 100 * rate_happy_no),
    gap_pp = sprintf("%+.1f", 100 * gap),
    simultaneous_lower_pp = sprintf("%+.1f", 100 * lower),
    simultaneous_upper_pp = sprintf("%+.1f", 100 * upper),
    best_rank, worst_rank
  )

table_lines <- do.call(paste, c(as.list(ranked_table), sep = "\t"))
write_lines(c(
  "IPSEITY DAILY: SIGNIFIERS DIAGNOSTIC OF A HAPPY ENDORSEMENT",
  "",
  sprintf("Snapshot dates: %s through %s", snapshot$first_date, snapshot$last_date),
  sprintf("Snapshot observations: %d", snapshot$observations),
  sprintf("Snapshot respondent-days: %d", snapshot$respondent_days),
  sprintf("Snapshot unique respondents: %d", snapshot$respondents),
  sprintf("Snapshot observed dates: %d", snapshot$dates),
  sprintf("Snapshot distinct signifiers: %d", snapshot$signifiers),
  sprintf("Happy answers (respondent-days): %d", happy_sample$respondent_days),
  sprintf("Unique respondents answering happy: %d", happy_sample$respondents),
  sprintf("Observed dates with happy answers: %d", happy_sample$dates),
  sprintf("Happy Yes (1): %d (%.1f%%)", happy_sample$yes, happy_sample$yes_pct),
  sprintf("Happy No (0): %d", happy_sample$no),
  "",
  sprintf("Candidate signifiers excluding happy: %d", snapshot$signifiers - 1L),
  sprintf("Candidate signifiers ever coanswered with happy: %d",
          n_distinct(coanswered$signifier)),
  sprintf("Eligibility minimum paired answers in each happy group: %d", minimum_pairs),
  sprintf("Eligibility minimum unique respondents in each happy group: %d",
          minimum_respondents),
  sprintf("Eligibility minimum dates with both happy groups: %d", minimum_dates),
  sprintf("Eligible signifiers: %d", family_size),
  sprintf("Comparable pairs across eligible signifiers: %d", analytic_sample$pairs),
  sprintf("Respondent-days across eligible signifiers: %d", analytic_sample$respondent_days),
  sprintf("Unique respondents across eligible signifiers: %d", analytic_sample$respondents),
  sprintf("Observed dates across eligible signifiers: %d", analytic_sample$dates),
  "",
  "Signed gap: weighted Yes rate with happy Yes minus weighted Yes rate with happy No.",
  "Rates use common signifier-specific date weights n_yes * n_no / (n_yes + n_no).",
  "Rank: descending absolute unrounded gap, with ties sorted by signifier.",
  sprintf("Approximate simultaneous confidence level: %.0f%%", 100 * family_confidence),
  "Intervals use respondent-clustered standard errors and a Bonferroni correction.",
  sprintf("Eligible signifiers with zero score variance (bounds -100 to +100 pp): %d",
          sum(ranked$se == 0)),
  "Best and worst ranks are bounds derived from the simultaneous gap intervals.",
  sprintf("Signifiers reported: %d", ranked_count),
  sprintf("Signifiers shown in the figure: %d", figure_count),
  sprintf("Positive gaps among reported signifiers: %d", sum(top$gap > 0)),
  sprintf("Negative gaps among reported signifiers: %d", sum(top$gap < 0)),
  sprintf("Reported intervals excluding zero: %d", sum(top$lower > 0 | top$upper < 0)),
  sprintf("Eligible intervals excluding zero: %d",
          sum(ranked$lower > 0 | ranked$upper < 0)),
  "",
  paste(names(ranked_table), collapse = "\t"),
  table_lines
), "results.txt")
